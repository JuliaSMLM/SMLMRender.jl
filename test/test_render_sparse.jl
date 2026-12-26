# Pictures of few localizations, or of a few that differ from the rest. Each testset fails
# on 625cd8d (the 0.4.8-DEV these repairs were made on), but for "one value with rounding",
# which guards what worked. All localizations are constructed.

using Test, SMLMRender, SMLMData, Colors, FileIO
using SMLMRender: calculate_field_range, compute_frame_offsets, colormap_lookup, get_colormap_lut

fit(x, y; σ=0.02, σ_y=σ, photons=1000.0, frame=1, dataset=1, id=1) =
    Emitter2DFit{Float64}(x, y, photons, 10.0, σ, σ_y, 50.0, 2.0; frame, dataset, id)
data(es; n=20, n_frames=100, n_datasets=1) = BasicSMLD(es, IdealCamera(n, n, 0.1), n_frames, n_datasets)
level(c) = max(red(c), green(c), blue(c))
lit(img) = count(c -> level(c) > 0, img)
const TURBO = get_colormap_lut(:turbo)
turbo(v) = colormap_lookup(TURBO, v)
near(c, d) = max(abs(red(c) - red(d)), abs(green(c) - green(d)), abs(blue(c) - blue(d))) < 0.06

# A localization whose color_by value is a clock's (seconds since 1970)
struct Timed <: SMLMData.AbstractEmitter
    x::Float64
    y::Float64
    t::Float64
end

@testset "Few localizations, or few that differ" begin

    @testset "a field in which few localizations differ has more than one color" begin
        # 200 localizations alike and one that is not, in pixels of their own
        row(value) = data([[fit(0.05 + 0.1 * mod(k, 20), 0.05 + 0.1 * (k ÷ 20)) for k in 0:199];
                           fit(0.05, 1.95; photons=value)])
        for value in (5000.0, 10.0), strategy in (HistogramRender(), GaussianRender(), CircleRender(), EllipseRender())
            shown(; kw...) = render(row(value); zoom=5, strategy, color_by=:photons, kw...)
            img, info = @test_logs (:warn, r"percentiles of :photons are both 1000.0.* field_range sets another") shown()
            @test info.field_range == minmax(1000.0, value)
            @test img == shown(field_clip_percentiles=nothing)[1] == shown(field_range=minmax(1000.0, value))[1]
            brightest(rows) = (part = view(img, rows, :); part[argmax(level.(part))])
            hue(c) = c / level(c)
            @test !near(hue(brightest(1:50)), hue(brightest(91:100)))
        end
        # percentiles that differ are the range, and one value everywhere is no range: no warning
        ramp = data([fit(0.05k, 0.5; photons=100.0k) for k in 1:19])
        @test (@test_logs calculate_field_range(ramp, :photons, (0.25, 0.75))) == (550.0, 1450.0)
        img, info = @test_logs render(row(1000.0); zoom=5, strategy=HistogramRender(), color_by=:photons)
        @test info.field_range == (1000.0, 1000.0)
        @test img[argmax(level.(img))] ≈ turbo(0.5)
    end

    @testset "a small range of large values has its colors" begin
        t0 = 1.7e9
        clock = data([Timed(0.05 + 0.1k, 0.05, t0 + k) for k in 0:10])
        img, info = @test_logs render(clock; zoom=1, color_by=:t, field_clip_percentiles=nothing, strategy=HistogramRender())
        @test info.field_range == (t0, t0 + 10)
        for k in 0:10
            @test img[1, k + 1] ≈ turbo(k / 10)
        end
        # and so does its colorbar, down to the smallest range a render colors
        mktempdir() do dir
            file = joinpath(dir, "bar.png")
            for range in ((t0, t0 + 10), (0.3, 0.3 + 1e-9), (1.0, 1.0 + 2e-12), (t0, t0 + 0.002))
                export_colorbar(:turbo, range, "Label", file)
                bar = RGB{Float64}.(load(file))
                @test all(v -> count(c -> near(c, turbo(v)), bar) > 28, (0.1, 0.5, 0.9))
            end
        end
    end

    @testset "one value with rounding is one color" begin
        # a z of 0.35 μm as the weighted mean of groups of 2 to 100, up to 10 units in the last place apart
        means = [sum(fill(0.35 / n, n)) for n in 2:100]
        @test !allequal(means)
        flat = data([Timed(0.05 + 0.1mod(k, 20), 0.05 + 0.1(k ÷ 20), z) for (k, z) in enumerate(means)])
        img, info = @test_logs render(flat; zoom=1, color_by=:t, strategy=HistogramRender())
        @test all(c -> level(c) == 0 || c ≈ turbo(0.5), img)
    end

    @testset "pixel_size mode shows the whole of one localization" begin
        ring = [fit(1.0 + 0.01cos(a), 1.0 + 0.01sin(a)) for a in 0:0.5:6]
        outlines = (CircleRender(), CircleRender(2.0, 3.0, true, nothing), CircleRender(4.0, 1.0, true, nothing), CircleRender(fixed_radius=50),
                    EllipseRender(), EllipseRender(fixed_radius_x=10, fixed_radius_y=40))
        for es in ([fit(1.0, 1.0)], [fit(1.0, 1.0; σ=0.03, σ_y=0.005)], ring), pixel_size in (1, 3.3, 5), strategy in outlines
            img, info = @test_logs render(data(es); pixel_size, strategy, color=:red)
            @test info.n_emitters_rendered == length(es)
            # room on every side
            @test maximum(level, img) >= 1
            @test all(c -> level(c) == 0, [img[1, :]; img[end, :]; img[:, 1]; img[:, end]])
        end
        for strategy in (GaussianRender(), GaussianRender(fixed_sigma=30), GaussianRender(n_sigmas=Inf)), es in ([fit(1.0, 1.0)], ring)
            img = render(data(es); strategy, color=:red, clip_percentile=nothing, pixel_size=5)[1]
            @test 0.97 < sum(red, img) / length(es) <= 1 + 1e-9
            # and in an overlay
            img = render([data(es), data(es)]; colors=[:red, :blue], strategy, pixel_size=5, clip_percentile=nothing, normalize_each=false)[1]
            @test 0.97 < sum(blue, img) / length(es) <= 1 + 1e-9
        end
        # a failed fit alone does not ask for a huge image
        @test maximum(render(data([fit(1.0, 1.0; σ=9.0)]); pixel_size=20, strategy=CircleRender(), color=:red)[2].output_size) <= 331
        # a line: across it the image is as wide as for one localization
        line = data([fit(0.1k, 1.0) for k in 1:10])
        @test render(line; pixel_size=5)[2].output_size == (27, create_target_from_smld(line; pixel_size=5).width)
        # images of one data set fit on each other, as before
        for es in ([fit(1.0, 1.0)], ring, line.emitters)
            sizes = [render(data(es); pixel_size=5, strategy, color=:red)[2].output_size for strategy in (GaussianRender(), CircleRender(), EllipseRender(2.0, 1.0, true, nothing, nothing))]
            @test allequal(sizes)
        end
        # data wider than a localization keep the image they had, and so with one failed fit
        for width in (0.13, 0.3, 3.0)
            spread = [fit(1 + width * k / 50, 1 + width * mod(7k, 50) / 49) for k in 0:50]
            before = create_target_from_smld(data(spread); pixel_size=5)
            for strategy in (GaussianRender(), CircleRender(), EllipseRender(), HistogramRender()), es in (spread, [spread; fit(1.0, 1.0; σ=0.9)])
                @test render(data(es; n=60); pixel_size=5, strategy, color=:red)[2].output_size == (before.height, before.width)
            end
        end
    end

    @testset "a localization outside the image leaves it dark" begin
        target = Image2DTarget(10, 10, 100.0, (0.1, 1.1), (0.1, 1.1))
        for d in (0.02, 0.05, 0.09), (x, y) in ((0.1 - d, 0.55), (1.1 + d, 0.55), (0.55, 0.1 - d), (0.55, 1.1 + d)),
            normalization in (:integral, :maximum), kw in ((; colormap=:grays), (; color=:red), (; color_by=:photons))
            # 4 standard deviations and more
            img, info = render(data([fit(x, y; σ=0.005)]); target, strategy=GaussianRender(; normalization), kw...)
            @test allequal(img) && info.n_emitters_rendered == 0
        end
        # whatever its uncertainty in the other direction
        @test render(data([fit(0.08, 0.55; σ=0.005, σ_y=0.03)]); target)[2].n_emitters_rendered == 0
        # what the image does show of one beside it is drawn: 1/1000 of its brightest pixel and more
        for x in (0.0855, 0.095, 1.105, 1.1145), normalization in (:integral, :maximum)
            img, info = render(data([fit(x, 0.55; σ=0.005)]); target, strategy=GaussianRender(; normalization), color=:red)
            @test maximum(level, img) == 1 && info.n_emitters_rendered == 1
        end
    end

    @testset "absolute frames of a sparse merge" begin
        input(counts; n_datasets=length(counts)) =
            data([fit(0.5, 0.5; frame=cld(100k, n), dataset=d) for (d, n) in enumerate(counts) for k in 1:n]; n_datasets)
        # two acquisitions of two datasets each: frames 10, 120, 210, 320, stored as 10, 20, 110, 120
        a = data([fit(0.5, 0.5; frame=10), fit(0.6, 0.5; frame=20, dataset=2)]; n_datasets=2)
        both = merge_smld([a, a]; adjust_frames=true, adjust_datasets=true)
        @test_logs (:warn, r"too few localizations.*adjust_datasets=true alone") compute_frame_offsets(both)
        alone = merge_smld([a, a]; adjust_datasets=true)
        offsets = @test_logs compute_frame_offsets(alone)
        @test [e.frame + offsets[e.dataset] for e in alone.emitters] == [10, 120, 210, 320]
        # one dataset in each input is known, however few localizations; merged one after the
        # other, enough localizations tell
        for counts in ((1, 1, 1), (10, 200, 30))
            three = [input(n) for n in counts]
            merged = merge_smld(three; adjust_frames=true, adjust_datasets=true)
            @test all(==(0), values(@test_logs compute_frame_offsets(merged)))
        end
        chained = merge_smld([merge_smld([input(10), input(200)]; adjust_frames=true, adjust_datasets=true), input(30)];
                             adjust_frames=true, adjust_datasets=true)
        @test (@test_logs compute_frame_offsets(chained)) == Dict(1 => 0, 2 => 0, 3 => 0)
    end

    @testset "a negative uncertainty is no size" begin
        good = fit(0.5, 0.5)
        for bad in (fit(1.2, 1.2; σ=-0.01, σ_y=0.03), fit(1.2, 1.2; σ=0.03, σ_y=-0.01), fit(1.2, 1.2; σ=-1.0)),
            strategy in (GaussianRender(), CircleRender(), EllipseRender())
            img, info = @test_logs (:warn, r"^Left out 1 of 2 localizations: 1 with an uncertainty or size that is negative") render(
                data([good, bad]); zoom=10, strategy, color=:red)
            @test info.n_emitters_rendered == 1
            @test img == render(data([good]); zoom=10, strategy, color=:red)[1]
        end
        # a fixed size does not read them
        @test_logs render(data([fit(0.5, 0.5; σ=-1.0)]); zoom=10, strategy=CircleRender(fixed_radius=50), color=:red)
    end
end
