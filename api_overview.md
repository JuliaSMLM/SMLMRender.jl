# SMLMRender.jl API Reference

High-performance rendering for Single Molecule Localization Microscopy (SMLM) data with multiple rendering algorithms and flexible color mapping.

## Exports Summary

Total exports: 26 (2 functions, 18 types, 6 utilities)

**Main Functions:** `render()` - returns `(image, info)` tuple; `api()` - returns API documentation as String

**Rendering Strategies:** `RenderingStrategy`, `Render2DStrategy`, `HistogramRender`, `GaussianRender`, `CircleRender`, `EllipseRender`

**Color Mapping:** `ColorMapping`, `IntensityColorMapping`, `FieldColorMapping`, `ManualColorMapping`, `GrayscaleMapping`, `CategoricalColorMapping`

**Render Configuration:** `RenderTarget`, `Image2DTarget`, `ContrastMethod`, `ContrastOptions`, `RenderConfig`, `RenderInfo`, `RenderResult2D` (deprecated)

**Utilities:** `create_target_from_smld`, `list_recommended_colormaps`, `save_image`, `export_colorbar`, `compose`

## Key Concepts

### Rendering Workflow

SMLMRender converts localization data into publication-quality images through a configurable pipeline:

1. **Target Specification** - Define output image dimensions and physical bounds (zoom vs pixel_size modes)
2. **Rendering Strategy** - Choose algorithm for converting localizations to pixels (Histogram, Gaussian, Circle, Ellipse)
3. **Color Mapping** - Map intensity or field values to colors (intensity-based, field-based, or manual)
4. **Result** - Get `(image, info)` tuple containing the rendered image and `RenderInfo` metadata

### Resolution Modes

**Zoom Mode:** Renders the exact camera field-of-view (FOV) with subdivided pixels. A 128×128 pixel camera with `zoom=10` produces exactly 1280×1280 output pixels covering the same physical region. Output range precisely matches camera FOV for a whole-number zoom; a fractional zoom rounds the size up, so the image extends past the FOV by less than one output pixel (the target's ranges give the extent). Output pixels are square: for a camera whose x and y pixel sizes differ, the larger one over `zoom` is the output pixel, and the other axis has fewer than `camera_pixels × zoom` pixels. Use this for faithful camera FOV representation.

**Pixel Size Mode:** Uses data bounds (min/max of localization coordinates) plus a margin, with specified pixel size in nm. Output dimensions vary based on where localizations fell. Use this for cropping to regions of interest or when camera info is unavailable.

### Coordinate System

Physical coordinates are in micrometers (μm). Pixel sizes are in nanometers (nm). Camera FOV and localization coordinates use μm, but rendering precision uses nm internally for sub-pixel accuracy.

### Rendering Strategies

**HistogramRender:** Fast binning - counts localizations per pixel. No sub-pixel accuracy. Best for quick previews or very dense data.

**GaussianRender:** Renders each localization as a 2D Gaussian blob. Provides smooth, publication-quality images with sub-pixel accuracy. Can use localization precision (σ_x, σ_y, σ_xy fields) or fixed sigma. Each pixel holds the Gaussian integrated over that pixel. Under `normalization=:integral` (the default), each localization adds the same total intensity wherever it falls inside a pixel, even for sigmas well below a pixel, before the image's contrast scaling. Under `:maximum`, its brightest pixel is 1 and its total depends on where it falls in a pixel.

**CircleRender:** Renders localization as circle outline. The radius is `radius_factor` times the mean of σ_x and σ_y, or times `fixed_radius`. One circle shows exactly its color and crossings add up; `clip_percentile` does not apply. Needs `color` or `color_by`.

**EllipseRender:** Renders localization as the outline of its covariance ellipse: semi-axes `radius_factor·sqrt(λ)` for the eigenvalues λ of `[σ_x² σ_xy; σ_xy σ_y²]`, oriented along the eigenvectors. Useful for visualizing anisotropic localization precision. Colors as for CircleRender.

### Color Mapping Strategies

**IntensityColorMapping:** Accumulate grayscale intensity, then apply colormap. Traditional SMLM rendering - bright = many localizations. Percentile clipping is computed on non-zero pixels only (important for sparse SMLM data where most pixels are background).

**FieldColorMapping:** Color each localization by its field value (z-depth, photons, frame, etc.) before rendering. Enables visualization of additional data dimensions through RGB accumulation. The histogram instead colors a pixel by the mean value of the localizations in it.

**ManualColorMapping:** All localizations rendered in same fixed color. Used for multi-channel overlays.

**GrayscaleMapping:** No colormap applied, returns grayscale intensity. No `render` keyword selects it; use `colormap=:grays`.

### Region of Interest (ROI)

When using zoom mode, you can specify an ROI as camera pixel ranges: `roi=(430:860, 1:256)` renders only that camera region. Use `:` for full range on an axis: `roi=(430:860, :)` renders x-pixels 430-860 with full y-range. A range must be consecutive pixels within the camera. ROI only applies to zoom mode, not pixel_size mode.

## Type Hierarchy

```
RenderingStrategy (abstract)
├── Render2DStrategy (abstract)
    ├── HistogramRender
    ├── GaussianRender
    ├── CircleRender
    └── EllipseRender

ColorMapping (abstract)
├── IntensityColorMapping
├── FieldColorMapping
├── ManualColorMapping
├── GrayscaleMapping
└── CategoricalColorMapping

RenderTarget (abstract)
└── Image2DTarget

ContrastMethod (enum)
├── LinearContrast
├── LogContrast
├── SqrtContrast
└── HistogramEqualization
```

## Essential Types

### Rendering Strategies

```julia
# Fast histogram binning (no sub-pixel accuracy)
struct HistogramRender <: Render2DStrategy end

# Gaussian blob rendering
struct GaussianRender <: Render2DStrategy
    n_sigmas::Float64                      # How many σ to render (default: 3.0)
    use_localization_precision::Bool       # Use σ_x, σ_y from data (default, unless fixed_sigma is given)
    fixed_sigma::Union{Float64, Nothing}   # Fixed σ in nm (if not using precision)
    normalization::Symbol                  # :integral or :maximum
end

# Circle outline rendering
struct CircleRender <: Render2DStrategy
    radius_factor::Float64                 # Multiply σ by this (1.0=1σ, 2.0=2σ)
    line_width::Float64                    # Outline width in output pixels (below 1: dimmer)
    use_localization_precision::Bool       # Use σ_x, σ_y (default, unless fixed_radius is given)
    fixed_radius::Union{Float64, Nothing}  # Fixed radius in nm
end

# Ellipse outline rendering (anisotropic precision)
struct EllipseRender <: Render2DStrategy
    radius_factor::Float64                     # Multiply sigma by this (1.0=1σ, 2.0=2σ)
    line_width::Float64                        # Outline width in output pixels (below 1: dimmer)
    use_localization_precision::Bool            # Use σ_x, σ_y (default, unless the fixed radii are given)
    fixed_radius_x::Union{Float64, Nothing}    # Fixed x-radius in nm
    fixed_radius_y::Union{Float64, Nothing}    # Fixed y-radius in nm
end
```

### Color Mappings

```julia
# Intensity-based coloring
struct IntensityColorMapping <: ColorMapping
    colormap::Symbol         # ColorSchemes.jl name (:inferno, :viridis, etc.)
    clip_percentile::Float64 # Clip intensity before mapping (0.99 = top 1%, computed on non-zero pixels only)
end

# Field-based coloring
struct FieldColorMapping <: ColorMapping
    field::Symbol                                   # Field name (:z, :photons, :frame, etc.)
    colormap::Symbol                                # ColorSchemes.jl name
    range::Union{Tuple{Float64, Float64}, Symbol}   # Value range or :auto
    clip_percentiles::Union{Tuple{Float64, Float64}, Nothing}  # Percentile clipping
end

# Fixed color
struct ManualColorMapping <: ColorMapping
    color::RGB{Float64}  # Fixed color for all localizations
end

# No colormap
struct GrayscaleMapping <: ColorMapping end

# Categorical coloring (for cluster IDs, molecule IDs)
struct CategoricalColorMapping <: ColorMapping
    field::Symbol    # Integer field (:id, :cluster_id, :molecule, etc.)
    palette::Symbol  # Categorical palette (:tab10, :Set1_9, :Dark2_8, etc.)
end
# Colors cycle when values exceed the palette's size, counted without its grays (0 is gray)
```

### Render Configuration

```julia
# Target specification
struct Image2DTarget <: RenderTarget
    width::Int                          # Image width in pixels
    height::Int                         # Image height in pixels
    pixel_size::Float64                 # Pixel size in nm
    x_range::Tuple{Float64, Float64}    # Physical x-range in μm
    y_range::Tuple{Float64, Float64}    # Physical y-range in μm
end

# Contrast enhancement options
struct ContrastOptions
    method::ContrastMethod     # Enhancement method
    clip_percentile::Float64   # Clip before enhancement (percentile of non-zero pixels)
    gamma::Float64             # Power-law gamma adjustment
end

# Flat rendering configuration (fields match render() kwargs exactly)
struct RenderConfig <: AbstractSMLMConfig
    strategy::RenderingStrategy              # default: GaussianRender()
    pixel_size::Union{Float64, Nothing}      # Pixel size in nm (data bounds mode)
    zoom::Union{Float64, Nothing}            # Zoom factor (camera FOV mode)
    roi::Union{Tuple, Nothing}               # Camera pixel ROI
    target::Union{Image2DTarget, Nothing}    # Explicit target
    colormap::Union{Symbol, Nothing}         # Intensity colormap
    color_by::Union{Symbol, Nothing}         # Field-based coloring
    color::Union{RGB, Symbol, Nothing}       # Manual color
    categorical::Bool                        # Categorical palette (default: false)
    clip_percentile::Union{Float64, Nothing}  # Intensity clipping (default: 0.99, nothing=saturate)
    field_range::Union{Tuple{Float64,Float64}, Symbol}  # :auto or explicit
    field_clip_percentiles::Union{Tuple{Float64,Float64}, Nothing}
    backend::Symbol                          # :cpu or :auto (both the CPU)
    filename::Union{String, Nothing}         # Save to file
    scalebar::Bool                           # Draw a scale bar (default: false)
    scalebar_length::Union{Float64, Nothing} # Length in μm (nothing = auto)
    scalebar_position::Symbol                # :br, :bl, :tr, :tl
    scalebar_color::Symbol                   # :white or :black
end

# Render metadata (ecosystem convention)
struct RenderInfo <: AbstractSMLMInfo
    # Common fields (ecosystem convention)
    elapsed_s::Float64       # Execution time in seconds
    backend::Symbol          # Compute backend used (always :cpu)
    device_id::Int           # Device identifier (0 for CPU)

    # Render-specific fields
    n_emitters_rendered::Int              # Emitters drawn in the image (not those outside it or without finite values)
    output_size::Tuple{Int,Int}           # (height, width) of output image
    pixel_size_nm::Float64                # Output pixel size in nanometers
    strategy::Symbol                      # :gaussian, :histogram, :circle, :ellipse
    color_mode::Symbol                    # :intensity, :field, :categorical, :manual, :grayscale
    field_range::Union{Nothing, Tuple{Float64,Float64}}  # Value range for colorbar; lowest and highest id if categorical
    scalebar_length_um::Union{Nothing, Float64}  # Scale bar length in μm
end

# DEPRECATED: Use tuple unpacking instead
# struct RenderResult2D{T} - deprecated, use (image, info) = render(...) pattern
```

## Core Functions

### Main Rendering Interface

#### `render(smld, target::Image2DTarget, config::RenderConfig) -> (Matrix{RGB{Float64}}, RenderInfo)`

Primary rendering interface using explicit target and config.

**Arguments:**
- `smld` - SMLD dataset containing emitters
- `target::Image2DTarget` - Output image specification (dimensions, pixel size, physical bounds)
- `config::RenderConfig` - Flat rendering configuration; the target replaces its `zoom`, `pixel_size`, `roi` and `target`, everything else applies

**Returns:** `(image, info)` tuple

#### `render(smld, config::RenderConfig) -> (Matrix{RGB{Float64}}, RenderInfo)`

Render using a config struct. Builds target from config fields (`zoom`, `pixel_size`, `roi`, or `target`).

**Example:**
```julia
config = RenderConfig(colormap=:inferno, zoom=20)
(img, info) = render(smld, config)
```

#### `render(smld; kwargs...) -> (Matrix{RGB{Float64}}, RenderInfo)`

Convenience interface. All keyword arguments match `RenderConfig` fields exactly. Constructs a `RenderConfig` and forwards to `render(smld, config)`.

**Resolution (choose one):**
- `zoom::Real` - Renders exact camera FOV with `camera_pixels × zoom` output (a fractional zoom rounds the size up)
- `pixel_size::Real` - Pixel size in nm, uses data bounds + margin (variable output size). Data narrower than one localization is drawn count as that wide
- `target::Image2DTarget` - Explicit target specification (advanced)

**Region of Interest:**
- `roi::Tuple` - Camera pixel ranges as `(x_range, y_range)`. Use `:` for full range. Example: `roi=(430:860, :)`. Only applies to zoom mode.

**Rendering:**
- `strategy::RenderingStrategy` - Algorithm to use (default: `GaussianRender()`)
- `backend::Symbol` - `:cpu` or `:auto`, both the CPU (default: `:cpu`); any other name warns and runs on the CPU

**Color Mapping (mutually exclusive):**
- `colormap::Symbol` - Intensity-based coloring (`:inferno`, `:hot`, `:viridis`, etc.)
- `color_by::Symbol` - Field-based coloring (`:z`, `:photons`, `:frame`, `:σ_x`, etc.)
- `color::RGB` - Manual color (e.g., `colorant"red"`)
- `categorical::Bool` - Use categorical palette for integer fields like `:id` (default: `false`)

**Options:**
- `clip_percentile::Union{Real, Nothing}` - Percentile for intensity clipping (default: 0.99). Use `nothing` for saturate mode (no normalization, values can exceed 1.0) with `color` or `color_by`; with `colormap`, `nothing` means 0.99. Not used by circles and ellipses.
- `field_range::Union{Tuple, Symbol}` - Value range for field coloring, in the field's own units (μm for `:z`), or `:auto` (default: `:auto`)
- `field_clip_percentiles::Union{Tuple, Nothing}` - Percentile clipping for fields (default: `(0.01, 0.99)`). If both percentiles are the same value and the field varies, the range is the lowest to the highest value, with a warning
- `filename::Union{String, Nothing}` - Save directly to file if provided
- `scalebar::Bool`, `scalebar_length`, `scalebar_position`, `scalebar_color` - Scale bar (length in μm, `nothing` = auto)

**Returns:** `(image, info)` tuple where `image` is `Matrix{RGB{Float64}}` and `info` is `RenderInfo`

#### `render(smld, x_edges, y_edges; kwargs...) -> (Matrix{RGB{Float64}}, RenderInfo)`

Render with explicit pixel edges (advanced usage). Output pixels are square: the edges' mean x and y spacings must agree (to 1e-4 plus the edges' own rounding; `ArgumentError` otherwise), and the larger is the output pixel, so the image covers both edge ranges.

**Arguments:**
- `smld` - SMLD dataset
- `x_edges::AbstractVector` - Pixel edges in μm (length = width + 1)
- `y_edges::AbstractVector` - Pixel edges in μm (length = height + 1)
- `kwargs...` - The strategy, color, clipping, field range, `backend` and `filename` keywords of the main form

#### `render(smlds::Vector; colors::Vector, kwargs...) -> (Matrix{RGB{Float64}}, RenderInfo)`

Multi-channel rendering via dispatch on `Vector`.

**Arguments:**
- `smlds::Vector` - Vector of SMLD datasets
- `colors::Vector` - Vector of colors (RGB, Symbol like `:red`, or String like `"green"`)
- `clip_percentile::Union{Real, Nothing}` - Per-channel intensity clipping (default: `0.99`): each channel is its own single-color render, clipped at this percentile of its non-zero pixels and scaled so the clip value is full brightness. `nothing` (saturate mode) keeps each channel's raw accumulated intensity.
- `normalize_each::Bool` - Divide each channel by its own maximum (default: `true`). With a clip percentile the channels are already scaled, so this only brightens a color whose largest component is below 1 (CSS `:green` is `(0, 0.5, 0)`). With `clip_percentile=nothing`, `true` scales each raw channel to its maximum; `false` keeps the raw values, so dense regions saturate (the classic two-color overlay; red and green give yellow).
- In `pixel_size` mode the shared frame covers the combined extent of all channels; in `zoom` mode it is the camera field of view.
- `strategy`, `zoom`, `pixel_size`, `target`, `backend`, `filename` and the scale bar keywords as in the single-channel render (no `roi`; pass a `target`)

**Returns:** `(image, info)` tuple with overlaid channels image and combined RenderInfo

### Utilities

#### `create_target_from_smld(smld; kwargs...) -> Image2DTarget`

Create render target from SMLD data.

**Arguments:**
- `smld` - SMLD dataset
- `pixel_size::Union{Real, Nothing}` - Pixel size in nm (data bounds mode)
- `zoom::Union{Real, Nothing}` - Zoom factor (camera FOV mode)
- `roi::Union{Tuple, Nothing}` - Camera pixel ROI (only with zoom)
- `margin::Real` - Fractional margin for data bounds (default: 0.05)
- `strategy::Union{RenderingStrategy, Nothing}` - With `pixel_size`, count data narrower than a localization as this strategy draws it as that wide, so that one localization is shown whole (default: `nothing`; `render` passes its own)

Either `pixel_size` or `zoom` must be specified.

#### `list_recommended_colormaps() -> Dict{Symbol, Vector{Symbol}}`

Return dictionary of recommended colormaps organized by category.

**Categories:**
- `:sequential` - For continuous data (viridis, inferno, magma, plasma, turbo, hot, cividis)
- `:diverging` - For data with meaningful center (RdBu, seismic, coolwarm)
- `:cyclic` - For periodic data (twilight, phase)
- `:perceptual` - Perceptually uniform (viridis, cividis, inferno, magma, plasma)
- `:categorical` - Palettes for `categorical=true` (tab10, Set1_9, Set2_8, Set3_12, tab20, tab20b, tab20c)

#### `compose(images...; blend=:additive) -> Matrix{RGB{Float64}}`

Composite pre-rendered images into a single image. Decouples compositing from rendering, allowing different strategies per layer.

**Arguments:**
- `images` - Two or more `Matrix{RGB{Float64}}` images (varargs or Vector) of one size, rendered onto one `target`: they are combined pixel by pixel
- `blend::Symbol` - Blend mode (default: `:additive`)
  - `:additive` — sum all layers, clamp to [0,1]
  - `:replace` — later layers overwrite earlier ones where non-black, for outline renders (CircleRender, EllipseRender). An outline's faint edge pixels overwrite too, which leaves a dark rim on a bright background.

**Returns:** `Matrix{RGB{Float64}}` composited image

**Example:**
```julia
# Gaussian background + Circle overlay with different strategies
target = create_target_from_smld(locs, zoom=20)
(bg, _) = render(locs, strategy=GaussianRender(), color=:gray, target=target)
(fg, _) = render(bagol_emitters, strategy=CircleRender(), color=:red, target=target)
combined = compose(bg, fg, blend=:replace)
```

#### `save_image(filename::String, img::Matrix{RGB}; pixel_size_nm=nothing) -> Nothing`

Save rendered image to file.

**Arguments:**
- `filename` - Output path (extension determines format: .png, .tiff, etc.)
- `img` - RGB image matrix from `render()`

**Keyword Arguments:**
- `pixel_size_nm` - Physical scale in nm per pixel, embedded in the PNG `pHYs`
  chunk so the file carries its own scale. Scalar for isotropic data, or
  `(x, y)` for independent axis scales. `nothing` (default) writes no scale.

Supports PNG, TIFF, and other formats via FileIO/ImageIO; files hold 8 bits
per color channel (TIFF 16 bits, EXR 16-bit floats). Embedded scale is
PNG-only: a non-PNG target warns and saves without it. Scales `pHYs` cannot
represent (finer than ~0.233 nm/px, coarser than 1e9 nm/px) likewise warn and
save unscaled.

`render()` passes `pixel_size_nm` automatically for `.png` targets, so a render
saved with `filename` is self-describing. Note that `pHYs` is nominally print
resolution, so a scaled PNG reports a near-zero natural print size — set explicit
widths when placing these in documents.

#### `export_colorbar(result::RenderResult2D, filename::String; kwargs...) -> Nothing`
#### `export_colorbar(colormap::Symbol, value_range::Tuple, label::String, filename::String; kwargs...) -> Nothing`

Export colorbar legend showing field value to color mapping.

**Arguments:**
- `colormap`, `value_range`, `label` - the render's colormap, its `info.field_range`, and the text beside the bar
- OR `result::RenderResult2D` (deprecated type)
- `filename` - Output file path

**Keyword Arguments:**
- `orientation::Symbol` - `:vertical` (default) or `:horizontal`
- `size::Tuple{Int,Int}` - Width, height in Makie units, 2 PNG pixels each (default: `(80, 400)`, horizontal `(400, 80)`); enlarged if too small to show the bar
- `fontsize::Int` - Label font size (default: 14)
- `tickfontsize::Int` - Tick label font size (default: 12)

A `RenderResult2D` must come from field-based coloring (`color_by=...`).

#### `api() -> String`

Return this API documentation as a plain string. Useful for LLM-assisted development.

```julia
println(SMLMRender.api())
```

## Common Workflows

### Basic Intensity Rendering

```julia
using SMLMRender

# Load data
smld = load_smite_2d(SmiteSMD("path/to", "data.mat"))

# Render with zoom=20 (20 output pixels per camera pixel)
(img, info) = render(smld, colormap=:inferno, zoom=20)

# Access metadata
println("Rendered $(info.n_emitters_rendered) emitters in $(info.elapsed_s * 1000) ms")

# Save to file
save_image("output.png", img)
```

### Field-Based Coloring

```julia
# Color by z-depth (needs 3D localizations)
smld3d = load_smite_3d(SmiteSMD("path/to", "3d_data.mat"))
(img, info) = render(smld3d, color_by=:z, colormap=:turbo, zoom=20)

# Color by photon count
(img, info) = render(smld, color_by=:photons, colormap=:viridis, zoom=20)

# Export colorbar using info.field_range
export_colorbar(:viridis, info.field_range, "Photons", "colorbar.png")
```

### Categorical Coloring (Clusters/IDs)

```julia
# Color by cluster ID - each cluster gets distinct color from palette
(img, info) = render(smld, color_by=:id, categorical=true, zoom=20)

# Custom palette (tab10 is default)
(img, info) = render(smld, color_by=:id, colormap=:Set1_9, categorical=true, zoom=20)

# Available categorical palettes (high-contrast, distinct colors):
# :tab10   - 10 colors (most popular, Matplotlib default)
# :Set1_9  - 9 high-saturation colors (ColorBrewer)
# :Set2_8  - 8 pastel colors
# :Set3_12 - 12 colors
# :tab20   - 20 colors (10 pairs)
# :tab20b  - 20 colors (alternative)
# :tab20c  - 20 colors (alternative)

# Colors cycle when cluster IDs exceed palette size
# e.g., :tab10 without its gray (kept for id 0) has 9 colors, so cluster 10 gets
# the same color as cluster 1
```

### Multi-Channel Overlay

```julia
# Two-color overlay
(img, info) = render([smld1, smld2],
             colors=[colorant"red", colorant"green"],
             zoom=20)

# Save directly
render([smld1, smld2],
       colors=[:red, :green],
       zoom=20,
       filename="overlay.png")
```

### Region of Interest Rendering

```julia
# Render ROI: camera pixels 430-860 in x, full y-range
(img, info) = render(smld,
                colormap=:inferno,
                zoom=20,
                roi=(430:860, :))

# Render specific x and y region
(img, info) = render(smld,
                colormap=:hot,
                zoom=15,
                roi=(100:200, 50:150))
```

### Different Rendering Strategies

```julia
# Histogram rendering (fast)
(img, info) = render(smld,
                strategy=HistogramRender(),
                colormap=:hot,
                zoom=10)

# Gaussian rendering with custom parameters
(img, info) = render(smld,
                strategy=GaussianRender(n_sigmas=4.0,
                                       use_localization_precision=true,
                                       fixed_sigma=nothing,
                                       normalization=:integral),
                colormap=:inferno,
                zoom=20)

# Circle rendering to visualize precision
(img, info) = render(smld,
                strategy=CircleRender(radius_factor=2.0,  # 2σ circles
                                     line_width=1.0,
                                     use_localization_precision=true,
                                     fixed_radius=nothing),
                color_by=:photons,
                colormap=:plasma,
                zoom=50)

# Ellipse rendering (anisotropic precision)
(img, info) = render(smld,
                strategy=EllipseRender(radius_factor=2.0,
                                      line_width=1.0,
                                      use_localization_precision=true,
                                      fixed_radius_x=nothing,
                                      fixed_radius_y=nothing),
                color_by=:photons,
                colormap=:inferno,
                zoom=50)
```

### Using Pixel Size Mode

```julia
# 10nm pixels, output size determined by data bounds
(img, info) = render(smld, pixel_size=10.0, colormap=:viridis)

# Adjust margin around data
target = create_target_from_smld(smld, pixel_size=5.0, margin=0.1)  # 10% margin
(img, info) = render(smld, target=target, colormap=:inferno)
```

## Complete Examples

### Example 1: Basic Workflow

```julia
using SMLMRender
using Colors

# Create test data with localization precision
camera = IdealCamera(128, 128, 0.1)  # 128×128 pixels, 0.1 μm (100 nm) pixel size
emitters = [
    Emitter2DFit{Float64}(5.0, 5.0, 1000.0, 10.0, 0.020, 0.020, 50.0, 2.0; frame=1, id=1),
    Emitter2DFit{Float64}(6.0, 6.0, 1200.0, 10.0, 0.018, 0.018, 60.0, 2.0; frame=1, id=2),
    Emitter2DFit{Float64}(7.0, 7.0, 1100.0, 10.0, 0.021, 0.021, 55.0, 2.0; frame=2, id=3)
]
smld = BasicSMLD(emitters, camera, 2, 1)

# Render with intensity colormap - returns (image, info) tuple
(img, info) = render(smld, colormap=:inferno, zoom=10)
println("Rendered $(info.n_emitters_rendered) emitters")
println("Image size: $(info.output_size)")
println("Render time: $(info.elapsed_s * 1000) ms")

# Save to file
save_image("rendered.png", img)
```

### Example 2: Field Coloring with Colorbar

```julia
using SMLMRender

# Load 3D data with z-coordinates
smld = load_smite_3d(SmiteSMD("path/to", "3d_data.mat"))

# Render colored by z-depth
(img, info) = render(smld,
                color_by=:z,
                colormap=:turbo,
                zoom=20,
                filename="depth_map.png")

# Export colorbar using the field_range from info
export_colorbar(:turbo, info.field_range, "Z-depth (μm)",
                "depth_colorbar.png",
                orientation=:vertical,
                size=(100, 400))

# Manual colorbar (if you need custom parameters)
export_colorbar(:turbo,
                (-0.5, 0.5),
                "Z-depth (μm)",
                "custom_colorbar.png")
```

### Example 3: Multi-Channel Overlay

```julia
using SMLMRender
using Colors

# Load two-color data
smld_ch1 = load_smite_2d(SmiteSMD("path/to", "channel1.mat"))
smld_ch2 = load_smite_2d(SmiteSMD("path/to", "channel2.mat"))

# Create overlay with normalization - returns tuple
(img, info) = render([smld_ch1, smld_ch2],
             colors=[colorant"red", colorant"green"],
             zoom=20,
             normalize_each=true)  # Normalize each channel independently

# Save result
save_image("overlay.png", img)

# Or use symbol names for colors
render([smld_ch1, smld_ch2],
       colors=[:magenta, :cyan],
       zoom=20,
       filename="overlay_mc.png")
```

### Example 4: ROI and Strategy Comparison

```julia
using SMLMRender

smld = load_smite_2d(SmiteSMD("path/to", "dense_data.mat"))

# Define ROI in camera pixels
roi = (400:600, 400:600)

# Compare different strategies on same ROI
(_, info_hist) = render(smld,
                         strategy=HistogramRender(),
                         colormap=:hot,
                         zoom=10,
                         roi=roi,
                         filename="roi_histogram.png")

(_, info_gauss) = render(smld,
                        strategy=GaussianRender(),
                        colormap=:inferno,
                        zoom=20,
                        roi=roi,
                        filename="roi_gaussian.png")

(_, info_circ) = render(smld,
                      strategy=CircleRender(radius_factor=1.0, line_width=1.5),
                      color=:red,
                      zoom=50,
                      roi=roi,
                      filename="roi_circles.png")

println("Histogram: $(info_hist.elapsed_s * 1000) ms")
println("Gaussian: $(info_gauss.elapsed_s * 1000) ms")
println("Circle: $(info_circ.elapsed_s * 1000) ms")
```

### Example 5: Exploring Colormaps

```julia
using SMLMRender

smld = load_smite_2d(SmiteSMD("path/to", "data.mat"))

# List available colormaps
cmaps = list_recommended_colormaps()
println("Sequential colormaps: ", cmaps[:sequential])

# Render with different sequential colormaps
for cmap in [:viridis, :inferno, :magma, :plasma, :turbo]
    render(smld,
           colormap=cmap,
           zoom=20,
           filename="render_$(cmap).png")
end

# Diverging colormaps work well for z-data centered at 0
smld3d = load_smite_3d(SmiteSMD("path/to", "3d_data.mat"))
render(smld3d,
       color_by=:z,
       colormap=:RdBu,
       field_range=(-0.3, 0.3),  # μm, as z is
       zoom=20,
       filename="z_diverging.png")
```

### Example 6: Custom Rendering Parameters

```julia
using SMLMRender
using Colors

smld = load_smite_2d(SmiteSMD("path/to", "data.mat"))

# Gaussian rendering with fixed sigma (ignore localization precision)
(img, info) = render(smld,
                strategy=GaussianRender(n_sigmas=3.0,
                                       use_localization_precision=false,
                                       fixed_sigma=20.0,  # 20nm fixed sigma
                                       normalization=:integral),
                colormap=:inferno,
                zoom=20)

# Circle rendering with fixed radius
(img, info) = render(smld,
                strategy=CircleRender(radius_factor=1.0,
                                     line_width=2.0,
                                     use_localization_precision=false,
                                     fixed_radius=15.0),  # 15nm fixed radius
                color=colorant"cyan",
                zoom=30)

# Field coloring with explicit value range (no auto-scaling)
(img, info) = render(smld,
                color_by=:photons,
                colormap=:plasma,
                field_range=(500.0, 5000.0),  # Explicit range
                field_clip_percentiles=nothing,  # No clipping
                zoom=20)
```
