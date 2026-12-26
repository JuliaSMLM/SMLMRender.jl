# Core type definitions for SMLMRender.jl

using Colors

# ============================================================================
# Rendering Strategies (Algorithm Selection)
# ============================================================================

"""
    RenderingStrategy

Abstract type for different rendering algorithms.
"""
abstract type RenderingStrategy end

"""
    Render2DStrategy <: RenderingStrategy

Abstract type for 2D rendering strategies.
"""
abstract type Render2DStrategy <: RenderingStrategy end

# A strategy draws either the data's uncertainties or a fixed size, never both.
function _warn_unused_size(use_precision::Bool, size, name::String)
    use_precision && size !== nothing &&
        @warn "use_localization_precision=true draws the data's uncertainties, so $name has no effect"
    return nothing
end

"""
    HistogramRender <: Render2DStrategy

Fast binning-based rendering. Each pixel counts the number of localizations
that fall within it. No sub-pixel accuracy, but very fast.

# Examples
```julia
strategy = HistogramRender()
(img, info) = render(smld; strategy=strategy, zoom=10)
```
"""
struct HistogramRender <: Render2DStrategy end

"""
    GaussianRender <: Render2DStrategy

Renders each localization as a 2D Gaussian blob. Provides smooth,
publication-quality images with sub-pixel accuracy. Each pixel holds the
Gaussian integrated over that pixel (not sampled at its center). Under
`normalization = :integral` (the default), each localization adds the same total
intensity wherever it falls inside a pixel, even when its sigma is a fraction of
a pixel, before the image's contrast scaling.

With `use_localization_precision = true`, a localization is drawn if its σ_x and
σ_y are between 0.001 and 1000 nm; others, such as a failed fit's infinite
uncertainties, are left out. Any finite fixed sigma is drawn. A localization centered
outside the image is drawn if a pixel of the image gets more than 1/1000 of its brightest pixel.

# Fields
- `n_sigmas::Float64`: How many standard deviations to render (default: 3.0)
- `use_localization_precision::Bool`: Use σ_x, σ_y from data (default, unless
  `fixed_sigma` is given) or fixed sigma
- `fixed_sigma::Union{Float64, Nothing}`: Fixed sigma in nm (if not using precision)
- `normalization::Symbol`: `:integral` (each localization sums to 1, apart from
  the mass beyond `n_sigmas`) or `:maximum` (each localization's brightest pixel
  is 1, wherever it falls and whatever its sigma; its total then depends on where
  it falls in a pixel, by up to about 26% at a 1-pixel sigma)

# Examples
```julia
# Use localization precision from data
strategy = GaussianRender(3.0, true, nothing, :integral)

# Use fixed 20 nm sigma
strategy = GaussianRender(fixed_sigma=20.0)
```
"""
struct GaussianRender <: Render2DStrategy
    n_sigmas::Float64
    use_localization_precision::Bool
    fixed_sigma::Union{Float64, Nothing}
    normalization::Symbol

    function GaussianRender(n_sigmas::Real, use_precision::Bool,
                           fixed_sigma::Union{Real, Nothing},
                           normalization::Symbol)
        @assert n_sigmas > 0 "n_sigmas must be positive"
        @assert normalization in (:integral, :maximum) "normalization must be :integral or :maximum"
        if !use_precision
            @assert fixed_sigma !== nothing && fixed_sigma > 0 "fixed_sigma must be positive when not using localization precision"
        end
        _warn_unused_size(use_precision, fixed_sigma, "fixed_sigma")
        new(Float64(n_sigmas), use_precision,
            fixed_sigma === nothing ? nothing : Float64(fixed_sigma),
            normalization)
    end
end

# Convenience constructor with defaults. A fixed size given alone is meant to be used.
GaussianRender(; n_sigmas=3.0, fixed_sigma=nothing,
               use_localization_precision=fixed_sigma === nothing, normalization=:integral) =
    GaussianRender(n_sigmas, use_localization_precision, fixed_sigma, normalization)

"""
    CircleRender <: Render2DStrategy

Renders each localization as a circle outline. Useful for visualizing
localization precision (circle radius = the mean of σ_x and σ_y, times
`radius_factor`).

One circle shows exactly its color; circles add where they cross, so crossings are
brighter. `clip_percentile` and an overlay's `normalize_each` do not apply. A
radius from the data is drawn between 0.1 nm and 10 μm if σ_x and σ_y are not negative;
any finite fixed radius is.
Needs `color` or `color_by`.

# Fields
- `radius_factor::Float64`: Multiply sigma by this (1.0=1σ, 2.0=2σ)
- `line_width::Float64`: Outline width in output pixels (default: 1.0); below 1
  the line dims instead of thinning
- `use_localization_precision::Bool`: Use σ_x, σ_y (default, unless `fixed_radius` is
  given) or fixed radius
- `fixed_radius::Union{Float64, Nothing}`: Fixed radius in nm, multiplied by `radius_factor`

# Examples
```julia
# 2σ circles with 1-pixel lines
strategy = CircleRender(2.0, 1.0, true, nothing)

# Fixed 20nm radius circles with thick lines
strategy = CircleRender(1.0, 2.5, false, 20.0)
```
"""
struct CircleRender <: Render2DStrategy
    radius_factor::Float64
    line_width::Float64
    use_localization_precision::Bool
    fixed_radius::Union{Float64, Nothing}

    function CircleRender(radius_factor::Real, line_width::Real,
                         use_precision::Bool, fixed_radius::Union{Real, Nothing})
        @assert radius_factor > 0 "radius_factor must be positive"
        @assert line_width > 0 "line_width must be positive"
        if !use_precision
            @assert fixed_radius !== nothing && fixed_radius > 0 "fixed_radius must be positive when not using localization precision"
        end
        _warn_unused_size(use_precision, fixed_radius, "fixed_radius")
        new(Float64(radius_factor), Float64(line_width), use_precision,
            fixed_radius === nothing ? nothing : Float64(fixed_radius))
    end
end

# Convenience constructor
CircleRender(; radius_factor=1.0, line_width=1.0, fixed_radius=nothing,
             use_localization_precision=fixed_radius === nothing) =
    CircleRender(radius_factor, line_width, use_localization_precision, fixed_radius)

"""
    EllipseRender <: Render2DStrategy

Renders each localization as the outline of its covariance ellipse: semi-axes
`radius_factor·sqrt(λ)` for the eigenvalues λ of `[σ_x² σ_xy; σ_xy σ_y²]`,
oriented along the eigenvectors. With fixed radii, an axis-aligned ellipse.
Colors, crossings and limits are as for [`CircleRender`](@ref), the limits
applying to the larger semi-axis.

# Fields
- `radius_factor::Float64`: Multiply sigma, or the fixed radii, by this (1.0=1σ, 2.0=2σ)
- `line_width::Float64`: Outline width in output pixels (default: 1.0); below 1
  the line dims instead of thinning
- `use_localization_precision::Bool`: Use σ_x, σ_y from data (default, unless the fixed
  radii are given) or fixed radii
- `fixed_radius_x::Union{Float64, Nothing}`: Fixed x-radius in nm
- `fixed_radius_y::Union{Float64, Nothing}`: Fixed y-radius in nm

# Examples
```julia
# 2σ ellipses using localization precision
strategy = EllipseRender(2.0, 1.0, true, nothing, nothing)

# Fixed 30nm x 20nm ellipses
strategy = EllipseRender(1.0, 1.5, false, 30.0, 20.0)
```
"""
struct EllipseRender <: Render2DStrategy
    radius_factor::Float64
    line_width::Float64
    use_localization_precision::Bool
    fixed_radius_x::Union{Float64, Nothing}
    fixed_radius_y::Union{Float64, Nothing}

    function EllipseRender(radius_factor::Real, line_width::Real,
                          use_precision::Bool,
                          fixed_radius_x::Union{Real, Nothing},
                          fixed_radius_y::Union{Real, Nothing})
        @assert radius_factor > 0 "radius_factor must be positive"
        @assert line_width > 0 "line_width must be positive"
        if !use_precision
            @assert fixed_radius_x !== nothing && fixed_radius_x > 0 "fixed_radius_x must be positive when not using localization precision"
            @assert fixed_radius_y !== nothing && fixed_radius_y > 0 "fixed_radius_y must be positive when not using localization precision"
        end
        _warn_unused_size(use_precision, something(fixed_radius_x, fixed_radius_y, Some(nothing)),
                          "fixed_radius_x/fixed_radius_y")
        new(Float64(radius_factor), Float64(line_width), use_precision,
            fixed_radius_x === nothing ? nothing : Float64(fixed_radius_x),
            fixed_radius_y === nothing ? nothing : Float64(fixed_radius_y))
    end
end

# Convenience constructor
EllipseRender(; radius_factor=1.0, line_width=1.0,
              fixed_radius_x=nothing, fixed_radius_y=nothing,
              use_localization_precision=fixed_radius_x === nothing && fixed_radius_y === nothing) =
    EllipseRender(radius_factor, line_width, use_localization_precision,
                  fixed_radius_x, fixed_radius_y)

# ============================================================================
# Color Mapping
# ============================================================================

"""
    ColorMapping

Abstract type for different color mapping strategies. `render` builds the mapping
from its color keywords (`colormap`, `color_by`, `categorical`, `color`); it does
not take a `ColorMapping`.
"""
abstract type ColorMapping end

"""
    IntensityColorMapping <: ColorMapping

Accumulate grayscale intensity, then apply colormap. Traditional SMLM rendering.
The colormap runs from the image's lowest intensity to the clipped highest. The lowest
is 0 as long as any pixel is empty; in an image without an empty pixel the dimmest pixel
gets the colormap's first color, or its middle color if all pixels are equal.

# Fields
- `colormap::Symbol`: ColorSchemes.jl colormap name (e.g., :inferno, :viridis)
- `clip_percentile::Float64`: Clip intensity before mapping (0.99 = top 1%)

# Examples
```julia
# render builds IntensityColorMapping(:inferno, 0.99)
(img, info) = render(smld; colormap=:inferno, clip_percentile=0.99, zoom=20)
```
"""
struct IntensityColorMapping <: ColorMapping
    colormap::Symbol
    clip_percentile::Float64

    function IntensityColorMapping(colormap::Symbol, clip_percentile::Real)
        @assert 0 < clip_percentile <= 1.0 "clip_percentile must be in (0, 1]"
        new(colormap, Float64(clip_percentile))
    end
end

IntensityColorMapping(colormap::Symbol) = IntensityColorMapping(colormap, 0.99)

"""
    FieldColorMapping <: ColorMapping

Color each localization by its field value before rendering. RGB accumulation:
where localizations overlap, their colors add. `HistogramRender` is the exception:
it colors a pixel by the mean value of the localizations in it.

# Fields
- `field::Symbol`: Field name (:z, :photons, :frame, :σ_x, etc.)
- `colormap::Symbol`: ColorSchemes.jl colormap name
- `range::Union{Tuple{Float64, Float64}, Symbol}`: Value range or :auto
- `clip_percentiles::Union{Tuple{Float64, Float64}, Nothing}`: Percentile clipping

# Examples
```julia
# Auto-range with percentile clipping: FieldColorMapping(:z, :viridis, :auto, (0.01, 0.99))
(img, info) = render(smld; color_by=:z, colormap=:viridis, zoom=20)

# Explicit range, in the field's own units
(img, info) = render(smld; color_by=:photons, colormap=:inferno, field_range=(100.0, 10000.0), zoom=20)
```
"""
struct FieldColorMapping <: ColorMapping
    field::Symbol
    colormap::Symbol
    range::Union{Tuple{Float64, Float64}, Symbol}
    clip_percentiles::Union{Tuple{Float64, Float64}, Nothing}

    function FieldColorMapping(field::Symbol, colormap::Symbol,
                              range::Union{Tuple{Real, Real}, Symbol},
                              clip_percentiles::Union{Tuple{Real, Real}, Nothing})
        if range isa Tuple
            @assert range[1] < range[2] "range must be (min, max) with min < max"
            range = (Float64(range[1]), Float64(range[2]))
        else
            @assert range == :auto "range must be a tuple or :auto"
        end

        if clip_percentiles !== nothing
            @assert 0 <= clip_percentiles[1] < clip_percentiles[2] <= 1.0 "clip_percentiles must be (low, high) with 0 ≤ low < high ≤ 1"
            clip_percentiles = (Float64(clip_percentiles[1]), Float64(clip_percentiles[2]))
        end

        new(field, colormap, range, clip_percentiles)
    end
end

"""
    ManualColorMapping <: ColorMapping

All localizations rendered in the same fixed color. Used for multi-color overlays.

# Fields
- `color::RGB{Float64}`: Fixed color for all localizations

# Examples
```julia
# render builds ManualColorMapping(RGB(1.0, 0.0, 0.0))
(img, info) = render(smld; color=:red, zoom=20)
```
"""
struct ManualColorMapping <: ColorMapping
    color::RGB{Float64}
end

"""
    GrayscaleMapping <: ColorMapping

No colormap applied. Returns grayscale image. `render` has no keyword for it; use
`colormap=:grays` for a gray image.
"""
struct GrayscaleMapping <: ColorMapping end

"""
    CategoricalColorMapping <: ColorMapping

Color localizations by integer field using categorical palette. An id of `0`
renders as gray (reserved for unclustered/background localizations); all other
values cycle through the palette when they exceed its size. Gray-like palette
entries (e.g. tab10's 8th color) are skipped for positive ids so no cluster
collides with the reserved gray. Ideal for cluster IDs, molecule IDs, etc.

# Fields
- `field::Symbol`: Integer field name (:id, :cluster_id, :molecule, etc.)
- `palette::Symbol`: ColorSchemes.jl categorical palette (:tab10, :Set1_9, :Dark2_8, etc.)

# Recommended Palettes
- `:tab10` - 10 distinct colors (most popular, Matplotlib default)
- `:Set1_9` - 9 high-saturation colors (ColorBrewer)
- `:Set2_8` - 8 pastel colors
- `:Set3_12` - 12 colors
- `:tab20` - 20 colors (10 pairs)
- `:tab20b` - 20 colors (alternative)
- `:tab20c` - 20 colors (alternative)

# Examples
```julia
# Color by cluster ID
render(smld, color_by=:id, categorical=true, zoom=20)

# Custom palette
render(smld, color_by=:id, colormap=:Set1_9, categorical=true, zoom=20)
```
"""
struct CategoricalColorMapping <: ColorMapping
    field::Symbol
    palette::Symbol

    function CategoricalColorMapping(field::Symbol, palette::Symbol=:tab10)
        new(field, palette)
    end
end

# ============================================================================
# Render Targets (What we're rendering to)
# ============================================================================

"""
    RenderTarget

Abstract type for render targets (image, volume, etc.)
"""
abstract type RenderTarget end

"""
    Image2DTarget <: RenderTarget

Specification for a 2D image render target.

# Fields
- `width::Int`: Image width in pixels
- `height::Int`: Image height in pixels
- `pixel_size::Float64`: Pixel size in nm
- `x_range::Tuple{Float64, Float64}`: Physical x-range in μm
- `y_range::Tuple{Float64, Float64}`: Physical y-range in μm

The image starts at the lower end of each range and covers `width` by `height` pixels of
`pixel_size`. A range whose upper end is more than a pixel away from that warns.
"""
struct Image2DTarget <: RenderTarget
    width::Int
    height::Int
    pixel_size::Float64  # nm per pixel
    x_range::Tuple{Float64, Float64}  # μm
    y_range::Tuple{Float64, Float64}  # μm

    function Image2DTarget(width::Int, height::Int, pixel_size::Real,
                          x_range::Tuple{Real, Real}, y_range::Tuple{Real, Real})
        @assert width > 0 && height > 0 "Dimensions must be positive"
        @assert pixel_size > 0 "pixel_size must be positive"
        @assert x_range[1] < x_range[2] && y_range[1] < y_range[2] "Invalid ranges"
        for (name, n, r) in (("x_range", width, x_range), ("y_range", height, y_range))
            covered = n * Float64(pixel_size) / 1000
            abs(Float64(r[2]) - Float64(r[1]) - covered) <= 1.001 * pixel_size / 1000 ||
                @warn "Image2DTarget: $name is $r μm, but $n pixels of $pixel_size nm cover $covered μm " *
                      "from $(r[1]) μm; the image shows those"
        end
        new(width, height, Float64(pixel_size),
            (Float64(x_range[1]), Float64(x_range[2])),
            (Float64(y_range[1]), Float64(y_range[2])))
    end
end

# ============================================================================
# Contrast Enhancement
# ============================================================================

"""
    ContrastMethod

Enumeration of contrast enhancement methods.

# Values
- `LinearContrast`: Linear scaling
- `LogContrast`: Logarithmic scaling
- `SqrtContrast`: Square root scaling
- `HistogramEqualization`: Histogram equalization
"""
@enum ContrastMethod begin
    LinearContrast
    LogContrast
    SqrtContrast
    HistogramEqualization
end

"""
    ContrastOptions

Options for contrast enhancement.

# Fields
- `method::ContrastMethod`: Enhancement method
- `clip_percentile::Float64`: Clip before enhancement (0.999 = top 0.1%)
- `gamma::Float64`: Power-law gamma adjustment (default: 1.0)
"""
struct ContrastOptions
    method::ContrastMethod
    clip_percentile::Float64
    gamma::Float64

    function ContrastOptions(method::ContrastMethod, clip_percentile::Real, gamma::Real)
        @assert 0 < clip_percentile <= 1.0 "clip_percentile must be in (0, 1]"
        @assert gamma > 0 "gamma must be positive"
        new(method, Float64(clip_percentile), Float64(gamma))
    end
end

ContrastOptions(method::ContrastMethod) = ContrastOptions(method, 0.999, 1.0)

# ============================================================================
# Render Configuration (Flat — fields match render() kwargs exactly)
# ============================================================================

"""
    RenderConfig <: AbstractSMLMConfig

Flat rendering configuration. Fields correspond 1:1 with `render()` keyword arguments.

# Fields
- `strategy::RenderingStrategy`: Rendering algorithm (default: `GaussianRender()`)
- `pixel_size::Union{Float64, Nothing}`: Pixel size in nm (data bounds mode)
- `zoom::Union{Float64, Nothing}`: Zoom factor (camera FOV mode)
- `roi::Union{Tuple, Nothing}`: Camera pixel ROI as `(x_range, y_range)`, with `zoom`
- `target::Union{Image2DTarget, Nothing}`: Explicit target specification
- `colormap::Union{Symbol, Nothing}`: Intensity-based colormap (`:inferno`, `:viridis`, etc.)
- `color_by::Union{Symbol, Nothing}`: Field for field-based coloring (`:z`, `:photons`, etc.)
- `color::Union{RGB, Symbol, Nothing}`: Manual color
- `categorical::Bool`: Use categorical palette for integer fields (default: `false`)
- `clip_percentile::Union{Float64, Nothing}`: Intensity clipping percentile (default: `0.99`). Use `nothing` for saturate mode (no normalization, values can exceed 1.0) with `color` or `color_by`; a `colormap` needs a percentile, so there `nothing` means `0.99`. Not used by `CircleRender` and `EllipseRender`.
- `field_range::Union{Tuple{Float64,Float64}, Symbol}`: Value range in the field's own units (μm for `:z`) or `:auto`
- `field_clip_percentiles::Union{Tuple{Float64,Float64}, Nothing}`: Percentile clipping (the whole range if both percentiles are the same value)
- `backend::Symbol`: Computation backend (default: `:cpu`). Every render runs on the CPU; asking for another backend warns
- `filename::Union{String, Nothing}`: Save to file if provided
- `scalebar::Bool`: Enable scale bar overlay (default: `false`)
- `scalebar_length::Union{Float64, Nothing}`: Physical length in μm (`nothing` = auto)
- `scalebar_position::Symbol`: Corner position (`:br`, `:bl`, `:tr`, `:tl`)
- `scalebar_color::Symbol`: Bar color (`:white` or `:black`)
"""
struct RenderConfig <: AbstractSMLMConfig
    strategy::RenderingStrategy
    pixel_size::Union{Float64, Nothing}
    zoom::Union{Float64, Nothing}
    roi::Union{Tuple, Nothing}
    target::Union{Image2DTarget, Nothing}
    colormap::Union{Symbol, Nothing}
    color_by::Union{Symbol, Nothing}
    color::Union{RGB, Symbol, Nothing}
    categorical::Bool
    clip_percentile::Union{Float64, Nothing}
    field_range::Union{Tuple{Float64, Float64}, Symbol}
    field_clip_percentiles::Union{Tuple{Float64, Float64}, Nothing}
    backend::Symbol
    filename::Union{String, Nothing}
    scalebar::Bool
    scalebar_length::Union{Float64, Nothing}
    scalebar_position::Symbol
    scalebar_color::Symbol
end

function RenderConfig(;
    strategy::RenderingStrategy = GaussianRender(),
    pixel_size::Union{Real, Nothing} = nothing,
    zoom::Union{Real, Nothing} = nothing,
    roi::Union{Tuple, Nothing} = nothing,
    target::Union{Image2DTarget, Nothing} = nothing,
    colormap::Union{Symbol, Nothing} = nothing,
    color_by::Union{Symbol, Nothing} = nothing,
    color::Union{RGB, Symbol, Nothing} = nothing,
    categorical::Bool = false,
    clip_percentile::Union{Real, Nothing} = 0.99,
    field_range::Union{Tuple{Real, Real}, Symbol} = :auto,
    field_clip_percentiles::Union{Tuple{Real, Real}, Nothing} = (0.01, 0.99),
    backend::Symbol = :cpu,
    filename::Union{String, Nothing} = nothing,
    scalebar::Bool = false,
    scalebar_length::Union{Real, Nothing} = nothing,
    scalebar_position::Symbol = :br,
    scalebar_color::Symbol = :white)

    RenderConfig(
        strategy,
        pixel_size === nothing ? nothing : Float64(pixel_size),
        zoom === nothing ? nothing : Float64(zoom),
        roi,
        target,
        colormap,
        color_by,
        color,
        categorical,
        clip_percentile === nothing ? nothing : Float64(clip_percentile),
        field_range isa Tuple ? (Float64(field_range[1]), Float64(field_range[2])) : field_range,
        field_clip_percentiles === nothing ? nothing :
            (Float64(field_clip_percentiles[1]), Float64(field_clip_percentiles[2])),
        backend,
        filename,
        scalebar,
        scalebar_length === nothing ? nothing : Float64(scalebar_length),
        scalebar_position,
        scalebar_color
    )
end

# ============================================================================
# Results
# ============================================================================

"""
    RenderInfo

Metadata from a render operation. Follows ecosystem convention for info structs.

# Common fields (ecosystem convention)
- `elapsed_s::Float64`: Execution time in seconds
- `backend::Symbol`: Compute backend used (always :cpu)
- `device_id::Int`: Device identifier (0 for CPU)

# Render-specific fields
- `n_emitters_rendered::Int`: Number of emitters drawn in the image: not those outside it, nor
  those that cannot be drawn (a NaN or infinite position, uncertainty or `color_by` value, or
  a negative uncertainty).
  The render warns with the number of the latter and why, and leaves them out of
  `field_range`; those outside the image count toward it
- `output_size::Tuple{Int,Int}`: (height, width) of output image
- `pixel_size_nm::Float64`: Output pixel size in nanometers
- `strategy::Symbol`: Rendering strategy used (:gaussian, :histogram, :circle, :ellipse)
- `color_mode::Symbol`: Color mapping mode (:intensity, :field, :categorical, :manual, :grayscale)
- `field_range::Union{Nothing, Tuple{Float64,Float64}}`: Range of the `color_by` values: the colorbar's range for
  field coloring; for categorical coloring the lowest and highest id, whose colors no colorbar shows
- `scalebar_length_um::Union{Nothing, Float64}`: Length in μm of the scale bar in the image, to 1% (`nothing` if none is drawn)
"""
struct RenderInfo <: AbstractSMLMInfo
    # Common fields (ecosystem convention)
    elapsed_s::Float64
    backend::Symbol
    device_id::Int

    # Render-specific fields
    n_emitters_rendered::Int
    output_size::Tuple{Int,Int}
    pixel_size_nm::Float64
    strategy::Symbol
    color_mode::Symbol
    field_range::Union{Nothing, Tuple{Float64,Float64}}
    scalebar_length_um::Union{Nothing, Float64}
end

# Helper constructor for building RenderInfo from render context
function RenderInfo(;
    elapsed_s::Float64,
    backend::Symbol,
    device_id::Int = 0,
    n_emitters_rendered::Int,
    output_size::Tuple{Int,Int},
    pixel_size_nm::Float64,
    strategy::Symbol,
    color_mode::Symbol,
    field_range::Union{Nothing, Tuple{Float64,Float64}} = nothing,
    scalebar_length_um::Union{Nothing, Float64} = nothing
)
    RenderInfo(elapsed_s, backend, device_id, n_emitters_rendered,
               output_size, pixel_size_nm, strategy, color_mode, field_range,
               scalebar_length_um)
end

"""
    RenderResult2D{T}

!!! warning "Deprecated"
    `RenderResult2D` is deprecated. Use the tuple return pattern instead:
    ```julia
    # Old API (deprecated)
    result = render(smld, zoom=20)
    img = result.image

    # New API
    (img, info) = render(smld, zoom=20)
    ```

Result of a 2D rendering operation.

# Fields
- `image::Matrix{T}`: Rendered image (T can be RGB, Float64, etc.)
- `target::Image2DTarget`: Render target specification
- `options::RenderConfig`: Rendering options used
- `render_time::Float64`: Render time in seconds
- `n_localizations::Int`: Number of localizations rendered
"""
struct RenderResult2D{T}
    image::Matrix{T}
    target::Image2DTarget
    options::RenderConfig
    render_time::Float64
    n_localizations::Int
    field_value_range::Union{Tuple{Float64, Float64}, Nothing}  # Actual field range used (for colorbar)
end

# Conversion constructor: build deprecated RenderResult2D from new tuple pattern
function RenderResult2D(image::Matrix{T}, info::RenderInfo, target::Image2DTarget, options::RenderConfig) where T
    Base.depwarn(
        "RenderResult2D is deprecated. Use tuple unpacking: `(img, info) = render(smld; ...)`",
        :RenderResult2D
    )
    RenderResult2D{T}(
        image,
        target,
        options,
        info.elapsed_s,
        info.n_emitters_rendered,
        info.field_range
    )
end
