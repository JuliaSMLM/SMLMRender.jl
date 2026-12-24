# What a user passes is used, refused or named, and what comes back is true. Each testset
# fails on 337530f (the 0.4.8-DEV these repairs were made on). All localizations are
# constructed.

using Test, SMLMRender, SMLMData, Colors, FileIO
using SMLMRender: compute_frame_offsets

fit(x, y; σ=0.02, photons=1000.0, frame=1, dataset=1, id=1) =
    Emitter2DFit{Float64}(x, y, photons, 10.0, σ, σ, 50.0, 2.0; frame, dataset, id)
data(es; n=10, n_frames=100, n_datasets=1) =
    BasicSMLD(es, IdealCamera(n, n, 0.1), n_frames, n_datasets)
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
    end

    @testset "a target's ranges are its image's extent" begin
        for pixel_size in (100.0, 37.0, 10.0, 7.3), smld in (few, data(typeof(few.emitters)()))
            t = @test_logs create_target_from_smld(smld; pixel_size)
            @test t.x_range[2] - t.x_range[1] ≈ t.width * pixel_size / 1000
            @test t.y_range[2] - t.y_range[1] ≈ t.height * pixel_size / 1000
        end
        # ranges that contradict the pixels are named; up to a pixel is rounding
        @test_logs (:warn, r"x_range is \(1.0, 1.5\).* cover 1.0 μm") Image2DTarget(100, 100, 10.0, (1.0, 1.5), (1.0, 2.0))
        @test_logs (:warn, r"y_range") Image2DTarget(100, 100, 10.0, (1.0, 2.0), (1.0, 5.0))
        @test_logs Image2DTarget(101, 100, 10.0, (1.0, 2.0), (1.0, 1.991))
    end

    @testset "a region is a run of camera pixels" begin
        @test render(few; zoom=10, roi=(2:5, :))[2].output_size == (100, 40)
        @test render(few; zoom=10, roi=(2, 3:3))[2].output_size == (10, 10)
        @test render(few; zoom=10, roi=(2:1:5, :))[2].output_size == (100, 40)
        # a stepped range came out at the wrong pixel size
        @test_throws "consecutive camera pixels" render(few; zoom=10, roi=(1:2:9, 1:9))
        for roi in ((1:11, :), (0:5, :), (:, 6:5))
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
        shows(r"99.0 clips nothing"; color=:red, clip_percentile=99)
        for kw in ((;), (; color=:red, clip_percentile=1), (; color_by=:id, categorical=true, field_clip_percentiles=nothing),
                   (; color_by=:photons, field_range=(0, 5000), field_clip_percentiles=nothing))
            @test_logs render(few; zoom=2, kw...)
        end
    end

    @testset "a TIFF holds 8-bit color" begin
        img = render(few; zoom=5, color=RGB(1.0, 0.5, 0.25))[1]
        mktempdir() do dir
            for ext in (".tif", ".tiff")
                file = joinpath(dir, "x" * ext)
                save_image(file, img)
                back = load(file)
                @test eltype(back) <: RGB{Colors.N0f8}
                @test all(abs(red(p) - red(q)) <= 0.5 / 255 + 1e-9 for (p, q) in zip(RGB{Float64}.(back), img))
            end
        end
    end
end
