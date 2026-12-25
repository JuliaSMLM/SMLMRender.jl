# What a user passes is used, refused or named, and what comes back is true. Each testset
# fails on 337530f (the 0.4.8-DEV these repairs were made on). All localizations are
# constructed.

using Test, SMLMRender, SMLMData, Colors, FileIO
using SMLMRender: compute_frame_offsets

fit(x, y; σ=0.02, photons=1000.0, frame=1, dataset=1, id=1) =
    Emitter2DFit{Float64}(x, y, photons, 10.0, σ, σ, 50.0, 2.0; frame, dataset, id)
data(es; n=10, n_frames=100, n_datasets=1) =
    BasicSMLD(es, IdealCamera(n, n, 0.1), n_frames, n_datasets)
square(n, ps) = Image2DTarget(n, n, ps, (0.0, n * ps / 1000), (0.0, n * ps / 1000))
few = data([fit(0.3, 0.3; id=1), fit(0.6, 0.7; photons=3000.0, id=2)])

# Only SMLMRender loaded, and both packages loaded, as a user would
module OnlySMLMRender
using SMLMRender
pixel() = physical_to_pixel(1.0, 2.0, 0.1)
end
module BothPackages
using SMLMRender, SMLMData
pixel() = physical_to_pixel(1.0, 2.0, 0.1)
index() = physical_to_pixel_index(1.0, 2.0, 0.1)
end

# An emitter type may compute a property
struct ComputedZ <: SMLMData.AbstractEmitter
    x::Float64
    y::Float64
    photons::Float64
end
Base.getproperty(e::ComputedZ, s::Symbol) = s === :z ? getfield(e, :photons) / 1000 : getfield(e, s)
Base.propertynames(::ComputedZ) = (:x, :y, :z, :photons)

@testset "Inputs are used, refused or named" begin

    @testset "a fixed size given alone is drawn" begin
        for (short, full, other) in (
                (GaussianRender(fixed_sigma=60.0), GaussianRender(3.0, false, 60.0, :integral), GaussianRender()),
                (CircleRender(fixed_radius=200.0), CircleRender(1.0, 1.0, false, 200.0), CircleRender()),
                (EllipseRender(fixed_radius_x=200.0, fixed_radius_y=100.0),
                 EllipseRender(1.0, 1.0, false, 200.0, 100.0), EllipseRender()))
            img(s) = render(few; zoom=10, color=:red, strategy=s)[1]
            @test img(short) == img(full)
            @test img(short) != img(other)
        end
        # half an ellipse is an error, not the data's uncertainties
        @test_throws AssertionError EllipseRender(fixed_radius_x=200.0)
        # both at once: the data's uncertainties, as asked, and a warning names the other
        for f in (() -> GaussianRender(use_localization_precision=true, fixed_sigma=60.0),
                  () -> CircleRender(use_localization_precision=true, fixed_radius=200.0),
                  () -> EllipseRender(use_localization_precision=true, fixed_radius_y=100.0))
            @test (@test_logs (:warn, r"fixed_\w+(/fixed_radius_y)? has no effect") f()).use_localization_precision
        end
        @test_logs GaussianRender(), GaussianRender(3.0, true, nothing, :integral)
    end

    @testset "SMLMData's coordinate functions keep working" begin
        @test OnlySMLMRender.pixel() == (10.5, 20.5)
        @test BothPackages.pixel() == (10.5, 20.5)
        @test BothPackages.index() == (11, 21)
        # and take a render target
        target = Image2DTarget(40, 50, 100.0, (0.0, 4.0), (0.0, 5.0))
        @test all(physical_to_pixel(1.0, 2.0, target) .≈ (10.5, 20.5))
    end

    @testset "absolute_frame after merge_smld" begin
        input(x, n_datasets=1) = data([fit(x, 0.3; frame=f, dataset=d) for d in 1:n_datasets for f in (1, 100)]; n_datasets)
        range_of(smld) = render(smld; zoom=2, color_by=:absolute_frame, field_clip_percentiles=nothing)[2].field_range
        # two acquisitions of 100 frames last 200 frames, however they were merged
        for (adjust_frames, adjust_datasets) in ((false, true), (true, false), (true, true))
            merged = merge_smld([input(0.2), input(0.6)]; adjust_frames, adjust_datasets)
            @test (@test_logs range_of(merged)) == (1.0, 200.0)
        end
        # inputs of two datasets each: right without adjust_frames, named with it
        four = [input(0.2, 2), input(0.6, 2)]
        @test (@test_logs range_of(merge_smld(four; adjust_datasets=true))) == (1.0, 400.0)
        @test_logs (:warn, r"merge_smld renumbered") compute_frame_offsets(
            merge_smld(four; adjust_datasets=true, adjust_frames=true))
        # a filter keeps the merge's metadata, whatever it leaves
        merged = merge_smld([input(0.2), input(0.6)]; adjust_frames=true, adjust_datasets=true)
        @test (@test_logs range_of(filter_frames(merged, 101:200))) == (101.0, 200.0)
        @test (@test_logs range_of(filter_frames(merged, 200))) == (200.0, 200.0)
        @test_logs (:warn, r"merge_smld renumbered") compute_frame_offsets(
            @filter(merge_smld(four; adjust_datasets=true, adjust_frames=true), dataset == 3))
        # metadata written by hand does not stop a render
        odd = data(input(0.2, 2).emitters; n_datasets=2)
        odd.metadata["frame_adjustment"] = true
        odd.metadata["merged_from"] = "two files"
        @test_logs min_level=Base.CoreLogging.Error render(odd; zoom=2, color_by=:absolute_frame)
        # right, so without a warning: a list of one, and frames alone, where dataset 1 runs over 200 frames
        @test (@test_logs range_of(merge_smld(four[1:1]; adjust_datasets=true, adjust_frames=true))) == (1.0, 200.0)
        @test (@test_logs range_of(merge_smld(four; adjust_frames=true))) == (1.0, 400.0)
    end

    @testset "a target's ranges are its image's extent" begin
        for pixel_size in (100.0, 37.0, 10.0, 7.3), smld in (few, data(typeof(few.emitters)()))
            t = @test_logs create_target_from_smld(smld; pixel_size)
            @test t.x_range[2] - t.x_range[1] ≈ t.width * pixel_size / 1000
            @test t.y_range[2] - t.y_range[1] ≈ t.height * pixel_size / 1000
        end
        wide = data([fit(0.0, 0.5), fit(70.0, 0.5)])
        @test create_target_from_smld(wide; pixel_size=Float16(100)).x_range[2] ≈ 73.5 atol=0.1
        # ranges that contradict the pixels are named; up to a pixel is rounding
        @test_logs (:warn, r"x_range is \(1.0, 1.5\).* cover 1.0 μm") Image2DTarget(100, 100, 10.0, (1.0, 1.5), (1.0, 2.0))
        @test_logs (:warn, r"y_range") Image2DTarget(100, 100, 10.0, (1.0, 2.0), (1.0, 5.0))
        @test_logs Image2DTarget(101, 100, 10.0, (1.0, 2.0), (1.0, 1.991))
    end

    @testset "a covariance no localization can have is named" begin
        tilted(σ_xy) = data([Emitter2DFit{Float64}(0.5, 0.5, 1000.0, 10.0, 0.04, 0.03, 50.0, 2.0; σ_xy)])
        shape(σ_xy; kw...) = render(tilted(σ_xy); zoom=10, color=:red, kw...)[1]
        for kw in ((;), (; strategy=EllipseRender()))
            # 0.0006 μm² is a correlation of 0.5; the same as a correlation, and in nm²
            @test (@test_logs shape(0.0006; kw...)) != shape(0.0; kw...)
            for σ_xy in (0.04 * 0.03, -0.04 * 0.03, 0.5, 600.0, -600.0, NaN)
                @test (@test_logs (:warn, r"^1 of 1 localizations have a σ_xy .*μm²") shape(σ_xy; kw...)) == shape(0.0; kw...)
            end
        end
        # just impossible: the same decision at every zoom
        for zoom in (1, 3, 7, 20)
            edge, none = (@test_logs (:warn, r"σ_xy") render(tilted(0.04 * 0.03); zoom)[1]), render(tilted(0.0); zoom)[1]
            @test edge == none
        end
        for strategy in (HistogramRender(), CircleRender(), GaussianRender(fixed_sigma=20.0))
            @test_logs shape(600.0; strategy)
        end
    end

    @testset "a region is a run of camera pixels" begin
        @test render(few; zoom=10, roi=(2:5, :))[2].output_size == (100, 40)
        @test render(few; zoom=10, roi=(2, 3:3))[2].output_size == (10, 10)
        @test render(few; zoom=10, roi=(2:1:5, :))[2].output_size == (100, 40)
        # a stepped range came out at the wrong pixel size
        @test_throws "consecutive camera pixels" render(few; zoom=10, roi=(1:2:9, 1:9))
        @test_throws "consecutive camera pixels" render(few; zoom=10, roi=((2, 5), (2, 5)))
        @test_throws "consecutive camera pixels" render(few; zoom=10, roi=(:, 6:5))
        for run in ([2, 3, 4], Any[2, 3, 4], (2, 3, 4))
            @test render(few; zoom=10, roi=(run, :))[2].output_size == (100, 30)
        end
        @test_throws "consecutive camera pixels" render(few; zoom=10, roi=(1.0:5.0, :))
        for roi in ((1:11, :), (0:5, :))
            @test_throws "not within the camera's pixels 1:10" render(few; zoom=10, roi)
        end
        @test_throws ArgumentError render(few; zoom=10, roi=(1:5,))
        @test_throws ArgumentError render(few; zoom=10, roi=(1:5, 1:5, 1:5))
    end

    @testset "color settings without effect are named" begin
        shows(why; kw...) = @test_logs (:warn, why) render(few; zoom=2, kw...)
        shows(r"categorical has no effect without color_by"; categorical=true)
        shows(r"categorical has no effect without color_by"; color=:red, categorical=true)
        shows(r"field_range has no effect without color_by"; field_range=(0.0, 1.0))
        shows(r"field_range has no effect with categorical"; color_by=:id, categorical=true, field_range=(1, 2))
        shows(r"field_clip_percentiles has no effect"; field_clip_percentiles=(0.1, 0.9))
        shows(r"field_clip_percentiles has no effect beside an explicit"; color_by=:photons, field_range=(0, 5000),
              field_clip_percentiles=(0.2, 0.8))
        shows(r"99.0 clips nothing"; color=:red, clip_percentile=99)
        @test_logs (:warn, r"99 clips nothing") render([few]; colors=[:red], zoom=2, clip_percentile=99)
        for kw in ((;), (; color=:red, clip_percentile=1), (; color_by=:id, categorical=true, field_clip_percentiles=nothing),
                   (; color_by=:photons, field_range=(0, 5000), field_clip_percentiles=nothing))
            @test_logs render(few; zoom=2, kw...)
        end
    end

    @testset "saved files open elsewhere" begin
        img = render(few; zoom=5, color=RGB(1.0, 0.5, 0.25))[1]
        mktempdir() do dir
            for ext in (".png", ".tif", ".tiff", ".webp", ".PNG", ".TIF")
                file = joinpath(dir, "x" * ext)
                save_image(file, img)
                back = load(file)
                @test eltype(back) <: RGB{lowercase(ext) in (".tif", ".tiff") ? Colors.N0f16 : Colors.N0f8}
                @test all(abs(red(p) - red(q)) <= 0.5 / 255 + 1e-9 for (p, q) in zip(RGB{Float64}.(back), img))
            end
            render(few; zoom=5, filename=joinpath(dir, "y.PNG"))
            @test isfile(joinpath(dir, "y.PNG"))
            # TIFF and EXR keep an image too faint for 8 bits, such as an unscaled one
            for ext in (".tif", ".exr")
                save_image(joinpath(dir, "z" * ext), fill(RGB(0.0005, 0.0, 0.0), 4, 4))
                @test red(load(joinpath(dir, "z" * ext))[1, 1]) ≈ 0.0005 rtol=0.02
            end
        end
    end

    @testset "a scale bar never stops a render, and its length is true" begin
        # the bar's length in pixels: a white run in a render that is black but for red blobs
        bar(img) = maximum(count(==(RGB(1.0, 1.0, 1.0)), row) for row in eachrow(img))
        camera(n) = data([fit(0.05n, 0.05n)]; n)
        for position in (:br, :bl, :tr, :tl), (n, zoom, asked) in ((64, 10, nothing), (64, 10, 1.0), (64, 1, nothing),
                                                                  (64, 1, 0.25), (20, 1, nothing), (13, 1.3, nothing))
            img, info = @test_logs render(camera(n); zoom, color=:red, scalebar=true, scalebar_length=asked,
                                          scalebar_position=position)
            @test info.scalebar_length_um ≈ bar(img) * info.pixel_size_nm / 1000 rtol=0.0101
        end
        # exact lengths stay as asked
        @test render(camera(64); zoom=7, scalebar=true, scalebar_length=1.0)[2].scalebar_length_um === 1.0
        # longer than the image: shortened, and the length says so
        img, info = @test_logs (:warn, r"shortened") render(camera(64); zoom=2, color=:red, scalebar=true, scalebar_length=10)
        @test info.scalebar_length_um ≈ bar(img) * 0.05 && bar(img) == 126
        # no room: the image comes without a bar, and is saved
        none = data(typeof(few.emitters)())
        mktempdir() do dir
            for (smld, kw) in ((none, (; pixel_size=10)), (camera(10), (; pixel_size=10, strategy=HistogramRender())), (camera(10), (; zoom=4, roi=(1:1, 1:1))))
                file = joinpath(dir, "small.png")
                img, info = @test_logs (:warn, r"no room") render(smld; color=:red, scalebar=true, filename=file, kw...)
                @test info.scalebar_length_um === nothing
                @test img == render(smld; color=:red, kw...)[1]
                @test isfile(file)
                rm(file)
            end
        end
        # room, but not a pixel long
        img, info = @test_logs (:warn, r"shorter than half of a 0.1 μm pixel") render(camera(64); zoom=1, scalebar=true, scalebar_length=0.04)
        @test info.scalebar_length_um === nothing
        for scalebar_length in (0, -1.0, Inf, NaN)
            @test_throws ArgumentError render(few; zoom=10, scalebar=true, scalebar_length)
        end
        # an automatic length halfway between two digits, rounded as ScaleBar rounds it
        @test SMLMRender._auto_bar_length(0.15) == 0.1
        img = render(few; target=square(125, 48.0), color=:red, scalebar=true)[1]
        @test bar(img) == 13
        # shortened by less than 1%: still the length drawn
        img, info = @test_logs (:warn, r"shortened to 0.99") render(few; zoom=20, color=:red, scalebar=true, scalebar_length=0.995)
        @test bar(img) == 198 && info.scalebar_length_um ≈ 0.99
    end

    @testset "margin=0 keeps the outermost localizations" begin
        # a middle that rounds up used to push the first localization out of the frame
        for T in (Float64, Float32), k in 1:200
            xs = T[0.1 + 3 * mod(k * 0.6180339887 * i, 1) for i in 1:20]
            es = [Emitter2DFit{T}(x, x, T(1000), T(10), T(0.02), T(0.02), T(50), T(2)) for x in xs]
            smld = BasicSMLD(es, IdealCamera(64, 64, 0.1), 1, 1)
            target = create_target_from_smld(smld; pixel_size=10.0, margin=0)
            @test render(smld; target, strategy=HistogramRender())[2].n_emitters_rendered == 20
        end
    end

    @testset "color_by reads a computed property" begin
        smld = data([ComputedZ(0.3, 0.3, 1000.0), ComputedZ(0.6, 0.6, 3000.0)])
        info = render(smld; zoom=2, color_by=:z, strategy=HistogramRender(), field_clip_percentiles=nothing)[2]
        @test info.field_range == (1.0, 3.0)
    end

    @testset "the memory estimate covers a render" begin
        used(strategy; kw...) = (f() = render(few; target=Image2DTarget(400, 400, 2.5, (0.0, 1.0), (0.0, 1.0)), strategy, kw...); f(); @allocated f())
        for (strategy, kw) in ((GaussianRender(fixed_sigma=100.0), (; color_by=:photons)), (HistogramRender(), (; color_by=:id, categorical=true)),
                               (CircleRender(), (; color=:red)))
            bytes = SMLMRender.estimate_memory_usage(length(few.emitters), 400, 400, strategy)
            @test 0.5 * used(strategy; kw...) <= bytes <= 3 * used(strategy; kw...)
        end
        # the color range sorts a copy of the values
        values = data([fit(0.3, 0.3; photons=float(mod(7919k, 100_003))) for k in 1:100_000])
        range_only() = SMLMRender.calculate_field_range(values, :photons, (0.01, 0.99))
        range_only()
        per_localization = (SMLMRender.estimate_memory_usage(100_000, 10, 10, HistogramRender()) -
                            SMLMRender.estimate_memory_usage(0, 10, 10, HistogramRender())) / 100_000
        @test 0.4 <= per_localization * 100_000 / @allocated(range_only()) <= 1.1
    end
end
