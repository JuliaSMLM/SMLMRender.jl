# Every setting does what it says, every reported number is true, and failed fits do
# not stop a render. Each testset fails on 86c9fd7 (the 0.4.8-DEV these repairs were
# made on). All localizations are constructed.

using Test, SMLMRender, SMLMData, Colors, FileIO
using SMLMRender: compute_frame_offsets, colormap_lookup, get_colormap_lut,
                  physical_to_pixel_index

fit(x, y; σ=0.02, photons=1000.0, frame=1, dataset=1, id=1) =
    Emitter2DFit{Float64}(x, y, photons, 10.0, σ, σ, 50.0, 2.0; frame, dataset, id)
data(es; n=10, n_frames=100, n_datasets=1) =
    BasicSMLD(es, IdealCamera(n, n, 0.1), n_frames, n_datasets)
square(n, ps) = Image2DTarget(n, n, ps, (0.0, n * ps / 1000), (0.0, n * ps / 1000))
level(c) = max(red(c), green(c), blue(c))
lit(img) = count(c -> level(c) > 0, img)
const RED = RGB(1.0, 0.0, 0.0)
one = data([fit(0.5, 0.5)])
# A render that leaves localizations out says so, in exactly one warning
left_out(f, why=r"Left out") = @test_logs (:warn, why) f()

@testset "Settings, reported numbers and failed fits" begin

    @testset "backend reports what ran" begin
        info = @test_logs (:warn, r"CPU only") render(one; zoom=2, backend=:cuda)[2]
        @test info.backend == :cpu
        for backend in (:cpu, :auto)
            info = @test_logs render(one; zoom=2, backend)[2]
            @test info.backend == :cpu
        end
        @test_logs (:warn, r"CPU only") render([one, one]; colors=[:red, :lime], zoom=2, backend=:metal)
    end

    @testset "n_emitters_rendered counts what is in the image" begin
        row = data([fit(0.05 + 0.1k, 0.55; σ=0.005) for k in 0:9])
        failed = data([fit(0.5, 0.5), fit(0.3, 0.3; σ=Inf)])
        modes = [
            (HistogramRender(), (; colormap=:hot)), (HistogramRender(), (; color=:red)),
            (HistogramRender(), (; color_by=:photons)), (HistogramRender(), (; color_by=:id, categorical=true)),
            (GaussianRender(), (; colormap=:hot)), (GaussianRender(), (; color=:red)),
            (GaussianRender(), (; color_by=:photons)), (GaussianRender(), (; color_by=:id, categorical=true)),
            (CircleRender(), (; color=:red)), (CircleRender(), (; color_by=:photons)),
            (CircleRender(), (; color_by=:id, categorical=true)),
            (EllipseRender(), (; color=:red)), (EllipseRender(), (; color_by=:photons)),
            (EllipseRender(), (; color_by=:id, categorical=true)),
        ]
        for (strategy, kw) in modes
            @test render(row; zoom=10, roi=(1:2, :), strategy, kw...)[2].n_emitters_rendered == 2
            @test render(row; zoom=10, strategy, kw...)[2].n_emitters_rendered == 10
            # a histogram needs only the position, everything else the uncertainty
            histogram = strategy isa HistogramRender
            info = (histogram ? (f -> f()) : left_out)(() -> render(failed; zoom=10, strategy, kw...)[2])
            @test info.n_emitters_rendered == (histogram ? 2 : 1)
        end
        # beside the image by 50 standard deviations: in the window, but no light
        beside = data([fit(-0.1, 0.05; σ=0.002)])
        for normalization in (:integral, :maximum)
            (img, info) = render(beside; zoom=1, color=:red, strategy=GaussianRender(; normalization))
            @test lit(img) == 0 && info.n_emitters_rendered == 0
        end
        inside = data([fit(0.05, 0.55)])
        @test render([row, inside]; colors=[:red, :lime], strategy=HistogramRender(),
                     target=Image2DTarget(20, 100, 10.0, (0.0, 0.2), (0.0, 1.0)))[2].n_emitters_rendered == 3
    end

    @testset "render(smld, target, config) applies scale bar and filename" begin
        mktempdir() do dir
            file = joinpath(dir, "primary.png")
            config = RenderConfig(color=:red, scalebar=true, scalebar_length=0.2, filename=file)
            (img, info) = render(one, square(100, 10.0), config)
            @test info.scalebar_length_um == 0.2
            @test maximum(count(==(RGB(1.0, 1.0, 1.0)), r) for r in eachrow(img)) == 20
            @test isfile(file) && size(load(file)) == (100, 100)
        end
    end

    @testset "histogram: a localization on a pixel edge has one pixel" begin
        # Exact binary coordinates: the left edges of 8 pixels, then the image's right edge
        target = Image2DTarget(8, 1, 1000.0, (0.0, 8.0), (0.0, 1.0))
        counts(xs) = [red(c) for c in render(data([fit(x, 0.5) for x in xs]); target, color=RED,
                                             clip_percentile=nothing, strategy=HistogramRender())[1]]
        @test counts(0.0:7.0) == ones(1, 8)
        @test counts([8.0]) == [0 0 0 0 0 0 0 1]
        @test counts([-0.001, 8.001]) == zeros(1, 8)
        @test physical_to_pixel_index(3.0, 0.0, target) == (1, 4)
        @test physical_to_pixel_index(-1e17, 1e17, target) == (10^15 + 1, 1 - 10^15)

        # Edges that are not exact in binary: a localization on every camera pixel
        # edge, the field's last included, lands in the pixel that starts there
        for px in (0.065, 0.1, 0.108, 0.11, 0.16), zoom in (1, 10), T in (Float32, Float64), roi in (nothing, (33:96, 33:96))
            camera = IdealCamera(128, 128, T(px))
            columns = roi === nothing ? (1:128) : roi[1]
            xs = camera.pixel_edges_x[first(columns):(last(columns) + 1)]
            es = [Emitter2DFit{T}(x, xs[2], T(1000), T(10), T(0.02), T(0.02), T(50), T(2)) for x in xs]
            target = create_target_from_smld(BasicSMLD(es, camera, 1, 1); zoom, roi)
            found = [physical_to_pixel_index(e.x, e.y, target) for e in es]
            n = length(columns)
            @test last.(found) == [zoom * (0:(n - 1)) .+ 1; zoom * n]
            @test all(==(zoom + 1), first.(found))
        end
        # and stays off the edge when it is off by more than rounding
        fine = Image2DTarget(1000, 1, 10.0, (0.0, 10.0), (0.0, 0.01))
        @test physical_to_pixel_index(5.0 - 1e-9, 0.0, fine) == (1, 500)
    end

    @testset "line_width sets the outline's width" begin
        # Total weight of a line of width w along a circle of radius r: 2πr·w
        r = 30.0
        ink(strategy) = sum(red, render(one; target=square(100, 10.0), color=RED, strategy)[1])
        for w in (2.0, 2.5, 5.0, 10.0)
            @test ink(CircleRender(1.0, w, false, 10r)) ≈ 2π * r * w rtol = 0.02
            @test ink(EllipseRender(1.0, w, false, 10r, 10r)) ≈ 2π * r * w rtol = 0.02
        end
        # just above 1 the line has that width too, and is close to the 1-pixel line
        for w in (1.0001, 1.2, 1.5)
            @test ink(CircleRender(1.0, w, false, 10r)) ≈ 2π * r * w rtol = 0.03
        end
        @test ink(CircleRender(1.0, 1.0001, false, 10r)) ≈ ink(CircleRender(1.0, 1.0, false, 10r)) rtol = 0.07
        # below 1 the width dims the line, as before
        @test ink(CircleRender(1.0, 0.5, false, 10r)) ≈ 0.5 * ink(CircleRender(1.0, 1.0, false, 10r))
    end

    @testset "a single outline shows its field color" begin
        want = colormap_lookup(get_colormap_lut(:turbo), 0.25)
        for r_px in (0.2, 0.5, 2.0, 6.0, 20.0), w in (1.0, 3.0),
            strategy in (CircleRender(1.0, w, false, 10r_px), EllipseRender(1.0, w, false, 10r_px, 7r_px))
            img = render(one; target=square(100, 10.0), color_by=:photons, field_range=(0.0, 4000.0),
                         strategy)[1]
            @test img[argmax(level.(img))] ≈ want
        end
        # Two crossing outlines still add up
        pair = data([fit(0.45, 0.5), fit(0.55, 0.5)])
        img = render(pair; target=square(100, 10.0), color=RED, strategy=CircleRender(1.0, 1.0, false, 100.0))[1]
        @test maximum(red, img) > 1.5
    end

    @testset "fixed sizes are drawn whatever their size" begin
        wide = GaussianRender(use_localization_precision=false, fixed_sigma=1500.0)
        @test lit(render(one; zoom=2, color=RED, strategy=wide)[1]) == 400
        far = CircleRender(use_localization_precision=false, fixed_radius=12_000.0)
        @test lit(render(data([fit(-11.5, 0.5)]); zoom=2, color=RED, strategy=far)[1]) > 0
        for strategy in (GaussianRender(3.0, false, Inf, :integral), CircleRender(1.0, 1.0, false, Inf),
                         EllipseRender(1.0, 1.0, false, Inf, 20.0))
            (img, info) = left_out(() -> render(one; zoom=2, color=RED, strategy))
            @test lit(img) == 0 && info.n_emitters_rendered == 0
        end
    end

    @testset "categorical field_range" begin
        ids = data([fit(0.5, 0.5; id) for id in 3:7])
        for strategy in (HistogramRender(), GaussianRender(), CircleRender(), EllipseRender())
            info = render(ids; zoom=2, color_by=:id, categorical=true, strategy)[2]
            @test info.field_range === (3.0, 7.0)
        end
        none = data(Emitter2DFit{Float64}[])
        @test render(none; zoom=2, color_by=:id, categorical=true)[2].field_range === nothing
    end

    @testset "failed fits (infinite or NaN values) leave the rest unchanged" begin
        good = [fit(0.05k, 0.5; σ=0.01 + 0.001k, photons=100.0k, id=k) for k in 1:18]
        strategies = (HistogramRender(), GaussianRender(), CircleRender(), EllipseRender())
        colors = ((; color=:red), (; color_by=:σ_x), (; color_by=:photons), (; color_by=:id, categorical=true))

        for bad in (fit(NaN, 0.8), fit(0.3, Inf; photons=1e7), fit(-Inf, 0.3; id=99)), strategy in strategies, kw in colors
            # Not drawn, not counted, and no part in the color range
            (img, info) = left_out(() -> render(data([good; bad]); zoom=10, strategy, kw...))
            clean = render(data(good); zoom=10, strategy, kw...)
            @test img == clean[1] && info.field_range === clean[2].field_range
            @test info.n_emitters_rendered == 18
        end
        for σ in (NaN, Inf), strategy in strategies[2:4], kw in colors
            (img, info) = left_out(() -> render(data([good; fit(0.3, 0.8; σ, photons=1e7, id=99)]); zoom=10, strategy, kw...))
            clean = render(data(good); zoom=10, strategy, kw...)
            @test img == clean[1] && info.field_range === clean[2].field_range
            @test info.n_emitters_rendered == 18
        end
        for σ in (NaN, Inf)  # one localization in 19 is above the 0.99 percentile
            (img, info) = left_out(() -> render(data([good; fit(0.3, 0.8; σ)]); zoom=10, color_by=:σ_x, strategy=HistogramRender()))
            clean = render(data(good); zoom=10, color_by=:σ_x, strategy=HistogramRender())
            @test img == clean[1] && info.field_range == clean[2].field_range
        end
        # a categorical label can be NaN too; a huge position is only out of the image
        for photons in (NaN, Inf), strategy in strategies
            (img, info) = left_out(() -> render(data([good; fit(0.3, 0.8; photons)]); zoom=10, strategy, color_by=:photons, categorical=true))
            clean = render(data(good); zoom=10, strategy, color_by=:photons, categorical=true)
            @test img == clean[1] && info.field_range === clean[2].field_range === (100.0, 1800.0)
        end
        for strategy in strategies
            (img, info) = @test_logs render(data([good; fit(1e17, 0.3); fit(0.3, -1e17)]); zoom=10, strategy, color=:red)
            @test img == render(data(good); zoom=10, strategy, color=:red)[1]
            @test info.n_emitters_rendered == 18
        end
        # pixel_size mode frames the localizations that have a position
        (img, _) = left_out(() -> render(data([good; fit(NaN, 0.8)]); pixel_size=10))
        @test img == render(data(good); pixel_size=10)[1]
        # nothing to color by: a blank image
        (img, info) = left_out(() -> render(data([fit(0.5, 0.5; photons=NaN)]); zoom=10, color_by=:photons))
        @test lit(img) == 0 && info.n_emitters_rendered == 0
        # the warning gives the number and each reason once; without any there is none
        several = data([good; fit(NaN, 0.8); fit(0.3, 0.8; σ=Inf); fit(0.4, 0.8; σ=NaN); fit(0.5, 0.8; photons=Inf)])
        left_out(() -> render(several; zoom=10, color_by=:photons),
                 r"^Left out 4 of 22 localizations: 1 without a finite position, 2 with an uncertainty .*, 1 without a finite :photons$")
        @test_logs render(data(good); zoom=10, color_by=:photons)
    end

    @testset "absolute_frame counts frames without localizations" begin
        two = data([fit(0.2, 0.5; frame=60, dataset=1), fit(0.6, 0.5; frame=1, dataset=2),
                    fit(0.8, 0.5; frame=100, dataset=2)]; n_frames=100, n_datasets=2)
        @test compute_frame_offsets(two) == Dict(1 => 0, 2 => 100)
        info = render(two; zoom=2, color_by=:absolute_frame, field_clip_percentiles=nothing)[2]
        @test info.field_range == (60.0, 200.0)
        # the same frame numbers color categories
        info = render(two; zoom=2, color_by=:absolute_frame, categorical=true)[2]
        @test info.field_range === (60.0, 200.0)
        # an empty dataset between two others still took its time
        gap = data([fit(0.2, 0.5; dataset=1), fit(0.6, 0.5; dataset=3)]; n_frames=100, n_datasets=3)
        @test compute_frame_offsets(gap) == Dict(1 => 0, 3 => 200)
        # frames beyond n_frames: dataset lengths come from the data, as before, and once it says so
        long = data([fit(0.2, 0.5; frame=70, dataset=1), fit(0.6, 0.5; frame=5, dataset=2)];
                    n_frames=10, n_datasets=2)
        info = @test_logs (:warn, r"at frame 70, beyond the 10") render(long; zoom=2, color_by=:absolute_frame,
                                                                        field_clip_percentiles=nothing)[2]
        @test info.field_range == (70.0, 75.0)
    end

    @testset "no localization is drawn black when no pixel is empty" begin
        # Counts 1, 1, 1, 3 on a 2×2 image
        full = data([fit(0.05, 0.05), fit(0.15, 0.05), fit(0.05, 0.15), fit(0.15, 0.15),
                     fit(0.15, 0.15), fit(0.15, 0.15)]; n=2)
        for kw in ((; color=RED), (; color_by=:photons, field_range=(0.0, 2000.0)), (; color_by=:id, categorical=true))
            img = render(full; zoom=1, strategy=HistogramRender(), clip_percentile=1.0, kw...)[1]
            @test level(img[1, 1]) ≈ level(img[2, 2]) / 3
        end
        blob = data([fit(0.1, 0.1; σ=0.05)]; n=2)
        for kw in ((; color_by=:photons, field_range=(0.0, 2000.0)), (; color_by=:id, categorical=true))
            @test minimum(level, render(blob; zoom=2, kw...)[1]) > 0.1
        end
    end

    @testset "resolution settings without effect are named" begin
        @test_logs (:warn, r"pixel_size sets the image, so roi") render(one; pixel_size=10, roi=(1:2, :))
        @test_logs (:warn, r"zoom sets the image, so pixel_size") render(one; pixel_size=10, zoom=2)
        @test_logs (:warn, r"target sets the image, so zoom") render(one; target=square(10, 10.0), zoom=2)
        @test_logs (:warn, r"zoom sets the image, so pixel_size") render([one, one]; colors=[:red, :lime], zoom=2, pixel_size=10)
        @test_logs render(one; zoom=2, roi=(1:2, :))
        @test_logs render(one; pixel_size=10)
    end

    @testset "explicit edges must be a uniform grid" begin
        uneven = [0.0, 0.1, 0.2, 1.0]
        even = [0.0, 0.1, 0.2, 0.3]
        @test_throws ArgumentError render(one, uneven, uneven)
        @test_throws "must be increasing" render(one, reverse(even), reverse(even))
        repeated = Float32[10000, 10000, 10000.002]
        @test_throws "must be increasing" render(one, repeated, repeated)
        for edges in (even, Float32.(even), range(50.0f0, 51.0f0, length=101), collect(range(50.0f0, 51.0f0, length=101)))
            @test render(one, edges, edges)[2].output_size == (length(edges) - 1, length(edges) - 1)
        end
    end

    @testset "export_colorbar draws a bar" begin
        lut = get_colormap_lut(:turbo)
        near(c, v) = (w = colormap_lookup(lut, v); max(abs(c.r - w.r), abs(c.g - w.g), abs(c.b - w.b)) < 0.06)
        pixels(f) = RGB{Float64}.(load(f))
        mktempdir() do dir
            file = joinpath(dir, "bar.png")
            for range in ((-0.5, 0.5), (100.0, 5000.0), (0, 123456)), fontsize in (14, 30)
                export_colorbar(:turbo, range, "Label", file; fontsize)
                img = pixels(file)
                # the middle color lies across the bar, at least 14 units (28 pixels) wide
                @test maximum(count(c -> near(c, 0.5), r) for r in eachrow(img)) >= 28
                @test count(c -> near(c, 0.1), img) > 0 && count(c -> near(c, 0.9), img) > 0
            end
            export_colorbar(:turbo, (0.0, 1.0), "Label", file; orientation=:horizontal, size=(400, 40))
            @test maximum(count(c -> near(c, 0.5), r) for r in eachcol(pixels(file))) >= 28
            export_colorbar(:turbo, (0.0, 1.0), "Label", file; orientation=:horizontal)
            @test size(pixels(file)) == (160, 800)
            # the render's colors, also where Makie has others under the same name
            export_colorbar(:rainbow, (0.0, 1.0), "Label", file)
            middle = colormap_lookup(get_colormap_lut(:rainbow), 0.5)
            @test count(c -> abs(c.r - middle.r) + abs(c.g - middle.g) + abs(c.b - middle.b) < 0.05, pixels(file)) > 28
            # a size with room is kept
            export_colorbar(:turbo, (0.0, 1.0), "Label", file; size=(200, 300))
            @test size(pixels(file)) == (600, 400)
            # one value: at the middle color, as the render draws it
            for value in (5.0, 0.0, -3.0)
                export_colorbar(:turbo, (value, value), "Label", file)
                @test count(c -> near(c, 0.5), pixels(file)) > 28
            end
            # the deprecated result type
            (img, info) = render(one; zoom=2, color_by=:photons)
            result(; kw...) = RenderResult2D{eltype(img)}(img, square(20, 50.0), RenderConfig(; kw...), 0.1, 1, (0.0, 1.0))
            rm(file)
            export_colorbar(result(color_by=:photons), file)
            @test isfile(file)
            @test_throws ErrorException export_colorbar(result(color=:red), file)
            @test_throws ErrorException export_colorbar(:not_a_colormap, (0.0, 1.0), "Label", file)
        end
    end

    @testset "save_image takes any color type" begin
        mktempdir() do dir
            file = joinpath(dir, "gray.png")
            save_image(file, fill(Gray(0.5), 4, 4))
            @test all(c -> abs(gray(Gray(c)) - 0.5) < 0.01, load(file))
        end
    end
end
