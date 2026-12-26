# Main interface for SMLMRender.jl

using Colors

# ============================================================================
# Primary form: render(smld, target, config)
# ============================================================================

"""
    render(smld, target::Image2DTarget, config::RenderConfig) -> (Matrix{RGB{Float64}}, RenderInfo)

Primary rendering interface using explicit target and config. The target sets the
image, whatever `zoom`, `pixel_size`, `roi` or `target` the config holds; every other
config field applies, the scale bar and `filename` included.

# Arguments
- `smld`: SMLD dataset containing emitters
- `target::Image2DTarget`: Output image specification (dimensions, pixel size, physical bounds)
- `config::RenderConfig`: Rendering configuration

# Returns
Tuple of `(image, info)` where:
- `image::Matrix{RGB{Float64}}`: Rendered image
- `info::RenderInfo`: Metadata including timing, dimensions, and color range

# Example
```julia
target = create_target_from_smld(smld, zoom=20)
config = RenderConfig(colormap=:inferno)
(img, info) = render(smld, target, config)
```

See also: [`render(smld; kwargs...)`](@ref) for the convenience interface.
"""
function render(smld, target::Image2DTarget, config::RenderConfig)
    _check_backend(config.backend)
    _warn_ignored_color(config)
    (img, info) = _render_dispatch(smld, target, config)

    # Apply scalebar if requested
    if config.scalebar
        (img, sb_length) = _apply_scalebar(img, info; scalebar_length=config.scalebar_length,
                                           scalebar_position=config.scalebar_position,
                                           scalebar_color=config.scalebar_color)
        info = RenderInfo(elapsed_s=info.elapsed_s, backend=info.backend,
                          device_id=info.device_id, n_emitters_rendered=info.n_emitters_rendered,
                          output_size=info.output_size, pixel_size_nm=info.pixel_size_nm,
                          strategy=info.strategy, color_mode=info.color_mode,
                          field_range=info.field_range, scalebar_length_um=sb_length)
    end

    # Save to file if requested. Only offer the scale to formats that can hold
    # it — the user asked for an image, not for a warning about metadata.
    if config.filename !== nothing
        save_image(config.filename, img;
                   pixel_size_nm = _supports_embedded_scale(config.filename) ?
                                   info.pixel_size_nm : nothing)
    end

    return (img, info)
end

# ============================================================================
# Config form: render(smld, config)
# ============================================================================

"""
    render(smld, config::RenderConfig) -> (Matrix{RGB{Float64}}, RenderInfo)

Render using a `RenderConfig` struct. Builds target from config fields
(`zoom`, `pixel_size`, `roi`, or `target`), then forwards to the primary form.
"""
function render(smld, config::RenderConfig)
    _warn_ignored_resolution(config.target, config.zoom, config.pixel_size, config.roi)

    # Build target from config
    target = config.target
    if target === nothing
        @assert config.pixel_size !== nothing || config.zoom !== nothing "Must specify pixel_size, zoom, or target in RenderConfig"
        target = create_target_from_smld(smld; pixel_size=config.pixel_size, zoom=config.zoom, roi=config.roi,
                                         strategy=config.strategy)
    end

    return render(smld, target, config)
end

# ============================================================================
# Convenience form: render(smld; kwargs...)
# ============================================================================

"""
    render(smld; kwargs...)

Convenience rendering interface. All keyword arguments match `RenderConfig` fields exactly.

# Keyword Arguments

**Resolution (choose one):**
- `zoom`: Renders exact camera FOV with `camera_pixels × zoom` output.
  Example: zoom=10 with 128×128 camera → exactly 1280×1280 pixels. A fractional
  zoom rounds the size up, extending past the FOV by less than one output pixel. Output pixels
  are square; for a camera whose pixels are not, see `create_target_from_smld`.
- `pixel_size`: Pixel size in nm, uses data bounds + margin (variable output size). Data
  narrower than one localization is drawn count as that wide
- `target`: Explicit Image2DTarget (advanced)

**Region of Interest:**
- `roi`: Camera pixel ranges as `(x_range, y_range)`. Use `:` for full range.
  Example: `roi=(430:860, 1:256)` or `roi=(430:860, :)` for full y. Used with `zoom` only.

**Rendering:**
- `strategy`: RenderingStrategy (default: GaussianRender())
- `backend`: :cpu or :auto, both the CPU (default: :cpu); any other name warns and runs on the CPU

**Color Mapping (mutually exclusive):**
- `colormap`: Symbol for intensity-based coloring (e.g., :inferno, :hot, :viridis)
- `color_by`: Field symbol for field-based coloring (:z, :photons, :frame, :σ_x, etc.)
- `color`: Manual color as Symbol (:red, :cyan) or RGB
- `categorical`: Use categorical palette for integer fields like :id (default: false)

**Options:**
- `clip_percentile`: Percentile for intensity clipping (default: 0.99). `nothing` leaves
  `color` and `color_by` images unscaled; with `colormap` it means 0.99
- `field_range`: Value range in the field's own units (μm for :z) or :auto (default: :auto)
- `field_clip_percentiles`: Percentile clipping tuple (default: (0.01, 0.99)). If both
  percentiles are the same value and the field varies, the range is the lowest to the
  highest value, with a warning
- `filename`: Save directly to file if provided
- `scalebar`: Enable scale bar overlay (default: false)
- `scalebar_length`: Physical length in μm (nothing = auto), drawn to the nearest pixel;
  `info.scalebar_length_um` is the length in the image
- `scalebar_position`: Corner position (:br, :bl, :tr, :tl)
- `scalebar_color`: Bar color (:white or :black)

# Examples
```julia
# Render exact camera FOV with 20× resolution
(img, info) = render(smld, colormap=:inferno, zoom=20)

# Render ROI at 20× zoom
(img, info) = render(smld, colormap=:inferno, zoom=20, roi=(430:860, :))

# Render data bounds with 10nm pixels
(img, info) = render(smld, color_by=:z, colormap=:viridis, pixel_size=10.0)

# Manual red color
(img, info) = render(smld, color=:red, zoom=15)

# Categorical coloring for cluster IDs
(img, info) = render(smld, color_by=:id, categorical=true, zoom=20)
```
"""
function render(smld;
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

    config = RenderConfig(;
        strategy, pixel_size, zoom, roi, target,
        colormap, color_by, color, categorical,
        clip_percentile, field_range, field_clip_percentiles,
        backend, filename,
        scalebar, scalebar_length, scalebar_position, scalebar_color
    )
    return render(smld, config)
end

"""
    render(smld, x_edges, y_edges; kwargs...)

Render with explicit pixel edges (μm, uniform and increasing). The output pixels
are square: the edges' mean x and y spacings must agree (to 1e-4 plus the
rounding of the stored edges; `ArgumentError` otherwise), and the larger is the
output pixel, so the image covers every edge range. Edges that are not increasing,
or that stray from uniform spacing by more than 1% of a pixel, are an
`ArgumentError` too.

Takes the strategy, color, `clip_percentile`, `field_range`,
`field_clip_percentiles`, `backend` and `filename` keywords of
[`render(smld; kwargs...)`](@ref). For a scale bar, pass an [`Image2DTarget`](@ref)
as `target` there.
"""
function render(smld, x_edges::AbstractVector, y_edges::AbstractVector;
                strategy::RenderingStrategy = GaussianRender(),
                colormap::Union{Symbol, Nothing} = nothing,
                color_by::Union{Symbol, Nothing} = nothing,
                color::Union{RGB, Symbol, Nothing} = nothing,
                categorical::Bool = false,
                clip_percentile::Union{Real, Nothing} = 0.99,
                field_range::Union{Tuple{Real, Real}, Symbol} = :auto,
                field_clip_percentiles::Union{Tuple{Real, Real}, Nothing} = (0.01, 0.99),
                backend::Symbol = :cpu,
                filename::Union{String, Nothing} = nothing)

    # Create target from edges: one square pixel, from the mean spacings (a single
    # spacing carries the rounding of Float32 edges far from the origin), the
    # larger of x and y so the grid covers both; the ranges are the grid's extent.
    (length(x_edges) >= 2 && length(y_edges) >= 2) ||
        throw(ArgumentError("x_edges and y_edges need at least two edges each"))
    width = length(x_edges) - 1
    height = length(y_edges) - 1
    _check_uniform_edges(x_edges, "x_edges")
    _check_uniform_edges(y_edges, "y_edges")
    dx, dy, square = _mean_spacings(x_edges, y_edges)
    square || throw(ArgumentError("explicit edges need square pixels, but their mean " *
                                  "spacings are $(dx) nm in x and $(dy) nm in y"))
    pixel_size = max(dx, dy)
    x_min = Float64(x_edges[1])
    y_min = Float64(y_edges[1])
    target = Image2DTarget(width, height, pixel_size,
                           (x_min, x_min + width * pixel_size / 1000),
                           (y_min, y_min + height * pixel_size / 1000))

    return render(smld; target=target, strategy=strategy, colormap=colormap,
                 color_by=color_by, color=color, categorical=categorical,
                 clip_percentile=clip_percentile,
                 field_range=field_range, field_clip_percentiles=field_clip_percentiles,
                 backend=backend, filename=filename)
end

"""
    render_overlay(smlds::Vector, colors::Vector; kwargs...)

Render multiple datasets with different colors and overlay them.

Each dataset is rendered as its own single-color image (clipped at
`clip_percentile` and scaled to full brightness, or raw with
`clip_percentile=nothing`), optionally divided by its own maximum
(`normalize_each`), then added. The sum is cut at 1 in red, green and blue
separately, so red and green saturate to yellow. In `pixel_size` mode the frame covers
every channel's localizations; in `zoom` mode it is the first channel's camera field of view.

# Arguments
- `smlds`: Vector of SMLD datasets
- `colors`: Vector of colors (RGB or Symbol)
- Additional kwargs passed to render()

# Example
```julia
img = render_overlay([smld1, smld2],
                     [colorant"red", colorant"green"],
                     strategy=GaussianRender(),
                     zoom=20)
```
"""
function render_overlay(smlds::Vector, colors::Vector;
                       strategy::RenderingStrategy = GaussianRender(),
                       pixel_size::Union{Real, Nothing} = nothing,
                       zoom::Union{Real, Nothing} = nothing,
                       target::Union{Image2DTarget, Nothing} = nothing,
                       normalize_each::Bool = true,
                       clip_percentile::Union{Real, Nothing} = 0.99,
                       backend::Symbol = :cpu,
                       filename::Union{String, Nothing} = nothing,
                       scalebar::Bool = false,
                       scalebar_length::Union{Real, Nothing} = nothing,
                       scalebar_position::Symbol = :br,
                       scalebar_color::Symbol = :white)

    @assert length(smlds) == length(colors) "Number of datasets must match number of colors"
    @assert length(smlds) > 0 "Must provide at least one dataset"

    _check_backend(backend)
    _warn_no_clipping(clip_percentile)
    _warn_ignored_resolution(target, zoom, pixel_size, nothing)

    # Convert color symbols to RGB if needed
    rgb_colors = [c isa Symbol ? parse(Colorant, string(c)) : c for c in colors]

    # Create common target if not provided. Zoom mode covers the shared camera's
    # FOV; pixel_size mode covers the combined extent of every channel, so no
    # channel's localizations fall outside the frame.
    if target === nothing
        @assert pixel_size !== nothing || zoom !== nothing "Must specify pixel_size, zoom, or target"
        if zoom !== nothing
            target = create_target_from_smld(smlds[1]; zoom=zoom)
        else
            all_emitters = reduce(vcat, (s.emitters for s in smlds))
            target = create_target_from_smld((emitters = all_emitters,); pixel_size=pixel_size, strategy=strategy)
        end
    end

    # Render each dataset with manual color. Each channel is exactly its own
    # single-color render: clipped at clip_percentile and normalized, or raw in
    # saturate mode (clip_percentile = nothing).
    images = []
    total_emitters = 0
    t_start = time()
    for (smld, clr) in zip(smlds, rgb_colors)
        config = RenderConfig(strategy=strategy, color=RGB{Float64}(clr),
                              clip_percentile=clip_percentile, backend=backend)
        (img, info) = _render_dispatch(smld, target, config)
        push!(images, img)
        total_emitters += info.n_emitters_rendered
    end

    # Normalize each independently if requested
    # Skip normalization for outline renders (Circle/Ellipse) - they draw at full intensity
    if normalize_each && !(strategy isa CircleRender || strategy isa EllipseRender)
        for i in eachindex(images)
            images[i] = _normalize_rgb_image(images[i])
        end
    end

    # Combine additively
    combined = zeros(RGB{Float64}, size(images[1]))
    for img in images
        combined .+= img
    end

    # Cut at 1, each color component separately
    for i in eachindex(combined)
        pixel = combined[i]
        combined[i] = RGB(clamp(pixel.r, 0.0, 1.0),
                       clamp(pixel.g, 0.0, 1.0),
                       clamp(pixel.b, 0.0, 1.0))
    end

    elapsed_s = time() - t_start

    # Determine strategy symbol
    strategy_sym = _strategy_symbol(strategy)

    # Build RenderInfo for overlay
    info = RenderInfo(
        elapsed_s = elapsed_s,
        backend = :cpu,
        device_id = 0,
        n_emitters_rendered = total_emitters,
        output_size = (size(combined, 1), size(combined, 2)),
        pixel_size_nm = target.pixel_size,
        strategy = strategy_sym,
        color_mode = :manual  # Overlay uses manual colors
    )

    # Apply scalebar if requested
    if scalebar
        (combined, sb_length) = _apply_scalebar(combined, info; scalebar_length=scalebar_length,
                                                scalebar_position=scalebar_position,
                                                scalebar_color=scalebar_color)
        info = RenderInfo(elapsed_s=info.elapsed_s, backend=info.backend,
                          device_id=info.device_id, n_emitters_rendered=info.n_emitters_rendered,
                          output_size=info.output_size, pixel_size_nm=info.pixel_size_nm,
                          strategy=info.strategy, color_mode=info.color_mode,
                          field_range=info.field_range, scalebar_length_um=sb_length)
    end

    # Save to file if requested. Only offer the scale to formats that can hold
    # it — the user asked for an image, not for a warning about metadata.
    if filename !== nothing
        save_image(filename, combined;
                   pixel_size_nm = _supports_embedded_scale(filename) ?
                                   info.pixel_size_nm : nothing)
    end

    return (combined, info)
end

"""
    render(smlds::Vector; colors, kwargs...)

Multi-channel rendering via multiple dispatch.

Render multiple SMLD datasets with different colors and overlay them.
This is the Julian interface using dispatch on Vector{SMLD}.

# Arguments
- `smlds::Vector`: Vector of SMLD datasets
- `colors`: Vector of colors (RGB, Symbol, or ColorType)
- `strategy`, `zoom`, `pixel_size`, `target`, `clip_percentile`, `backend`, `filename` and the
  scale bar keywords as in the single-channel render. There is no `roi`: pass a `target`.
- `normalize_each`: Divide each channel by its own maximum (default: true); not for
  circles and ellipses

# Example
```julia
# Two-color overlay
render([smld1, smld2],
       colors = [colorant"red", colorant"green"],
       strategy = GaussianRender(),
       zoom = 20,
       filename = "overlay.png")
```
"""
function render(smlds::Vector;
                colors::Vector,
                strategy::RenderingStrategy = GaussianRender(),
                pixel_size::Union{Real, Nothing} = nothing,
                zoom::Union{Real, Nothing} = nothing,
                target::Union{Image2DTarget, Nothing} = nothing,
                normalize_each::Bool = true,
                clip_percentile::Union{Real, Nothing} = 0.99,
                backend::Symbol = :cpu,
                filename::Union{String, Nothing} = nothing,
                scalebar::Bool = false,
                scalebar_length::Union{Real, Nothing} = nothing,
                scalebar_position::Symbol = :br,
                scalebar_color::Symbol = :white)

    # Convert color names to RGB (user doesn't need to import Colors)
    rgb_colors = map(colors) do c
        if c isa String || c isa Symbol
            parse(Colorant, string(c))
        else
            c  # Already a color
        end
    end

    # Delegate to render_overlay
    return render_overlay(smlds, rgb_colors;
                         strategy=strategy,
                         pixel_size=pixel_size,
                         zoom=zoom,
                         target=target,
                         normalize_each=normalize_each,
                         clip_percentile=clip_percentile,
                         backend=backend,
                         filename=filename,
                         scalebar=scalebar,
                         scalebar_length=scalebar_length,
                         scalebar_position=scalebar_position,
                         scalebar_color=scalebar_color)
end

# ============================================================================
# Internal helper functions
# ============================================================================

# Every render runs on the CPU. Say so when another backend is asked for by name.
function _check_backend(backend::Symbol)
    backend in (:cpu, :auto) ||
        @warn "backend=:$backend is not available: SMLMRender renders on the CPU only"
    return nothing
end

# The image is set by target, else zoom (with roi), else pixel_size. Name what a
# call also gave that has no effect.
function _warn_ignored_resolution(target, zoom, pixel_size, roi)
    used = target !== nothing ? :target : zoom !== nothing ? :zoom : :pixel_size
    ignored = Symbol[]
    used === :target && zoom !== nothing && push!(ignored, :zoom)
    used !== :pixel_size && pixel_size !== nothing && push!(ignored, :pixel_size)
    used !== :zoom && roi !== nothing && push!(ignored, :roi)
    isempty(ignored) ||
        @warn "$used sets the image, so $(join(ignored, " and ")) has no effect"
    return nothing
end

# Name the color settings a config also gives that its color mode does not read.
function _warn_ignored_color(config::RenderConfig)
    by_field = config.color_by !== nothing && !config.categorical
    config.categorical && config.color_by === nothing &&
        @warn "categorical has no effect without color_by, the field that holds the categories"
    if !by_field
        why = config.color_by === nothing ? "without color_by" : "with categorical colors"
        config.field_range isa Tuple && @warn "field_range has no effect $why"
        config.field_clip_percentiles in (nothing, (0.01, 0.99)) ||
            @warn "field_clip_percentiles has no effect $why"
    elseif config.field_range isa Tuple && !(config.field_clip_percentiles in (nothing, (0.01, 0.99)))
        @warn "field_clip_percentiles has no effect beside an explicit field_range"
    end
    (config.color !== nothing || config.color_by !== nothing) && _warn_no_clipping(config.clip_percentile)
    return nothing
end

_warn_no_clipping(p) = p !== nothing && p > 1 &&
    @warn "clip_percentile is a fraction (0.99 clips the brightest 1%): $p clips nothing"

# Explicit edges become one uniform grid, so they have to be one.
function _check_uniform_edges(edges, name)
    n = length(edges) - 1
    first_edge = Float64(edges[1])
    step = (Float64(edges[end]) - first_edge) / n
    all(k -> edges[k + 1] > edges[k], firstindex(edges):(lastindex(edges) - 1)) ||
        throw(ArgumentError("$name must be increasing"))
    tol = 0.01 * step + 2 * _edge_ulp(edges)
    for (k, e) in enumerate(edges)
        abs(Float64(e) - (first_edge + (k - 1) * step)) <= tol ||
            throw(ArgumentError("$name must be uniformly spaced: edge $k is at $e μm, " *
                                "a uniform grid has it at $(first_edge + (k - 1) * step) μm"))
    end
    return nothing
end

"""
    _determine_color_mapping(config::RenderConfig) -> ColorMapping

Construct a ColorMapping object from flat config fields.
"""
function _determine_color_mapping(config::RenderConfig)
    colormap = config.colormap
    color_by = config.color_by
    color = config.color
    categorical = config.categorical
    clip_percentile = config.clip_percentile
    field_range = config.field_range
    field_clip_percentiles = config.field_clip_percentiles

    # Check for invalid combinations
    if color !== nothing && (colormap !== nothing || color_by !== nothing)
        error("color cannot be combined with colormap or color_by")
    end

    # Determine which mapping to use
    if color_by !== nothing
        if categorical
            # Categorical coloring (e.g., cluster IDs)
            palette = colormap !== nothing ? colormap : :tab10
            return CategoricalColorMapping(color_by, palette)
        else
            # Field-based coloring
            field_colormap = something(colormap, DEFAULT_FIELD_COLORMAP)
            return FieldColorMapping(color_by, field_colormap, field_range,
                                    field_clip_percentiles)
        end
    elseif colormap !== nothing
        # Intensity-based coloring (always needs a percentile for colormap normalization)
        return IntensityColorMapping(colormap, something(clip_percentile, 0.99))
    elseif color !== nothing
        # Manual color - parse Symbol to RGB if needed
        rgb = color isa Symbol ? parse(Colorant, string(color)) : color
        return ManualColorMapping(RGB{Float64}(rgb))
    else
        # Default: intensity with inferno
        return IntensityColorMapping(:inferno, something(clip_percentile, 0.99))
    end
end

"""
    _strategy_symbol(strategy::RenderingStrategy) -> Symbol

Return symbol name for a rendering strategy.
"""
function _strategy_symbol(strategy::RenderingStrategy)
    if strategy isa HistogramRender
        :histogram
    elseif strategy isa GaussianRender
        :gaussian
    elseif strategy isa CircleRender
        :circle
    elseif strategy isa EllipseRender
        :ellipse
    else
        :unknown
    end
end

"""
    _color_mode_symbol(color_mapping::ColorMapping) -> Symbol

Return symbol name for a color mapping.
"""
function _color_mode_symbol(color_mapping::ColorMapping)
    if color_mapping isa IntensityColorMapping
        :intensity
    elseif color_mapping isa FieldColorMapping
        :field
    elseif color_mapping isa CategoricalColorMapping
        :categorical
    elseif color_mapping isa ManualColorMapping
        :manual
    elseif color_mapping isa GrayscaleMapping
        :grayscale
    else
        :unknown
    end
end

"""
    _render_dispatch(smld, target, config) -> (image, info)

Dispatch to appropriate rendering function based on config.
Constructs ColorMapping from flat config fields, then renders.
"""
function _render_dispatch(smld, target::Image2DTarget, config::RenderConfig)
    t_start = time()

    # Construct color mapping from flat config fields
    color_mapping = _determine_color_mapping(config)

    strategy = config.strategy

    # Offsets come from every localization; the color range and the image from
    # those that can be drawn.
    field = color_mapping isa Union{FieldColorMapping, CategoricalColorMapping} ?
            color_mapping.field : nothing
    frame_offsets = field === :absolute_frame ? compute_frame_offsets(smld) : nothing
    drawable = (; emitters=_drawable_emitters(smld.emitters, strategy, field, frame_offsets))
    _warn_impossible_covariance(drawable.emitters, strategy)

    # Range of the color_by values, for the colors and for the colorbar
    value_range = if color_mapping isa FieldColorMapping
        color_mapping.range isa Tuple ? color_mapping.range :
            calculate_field_range(drawable, field, color_mapping.clip_percentiles;
                                  frame_offsets=frame_offsets)
    elseif color_mapping isa CategoricalColorMapping && !isempty(drawable.emitters)
        calculate_field_range(drawable, field, nothing; frame_offsets=frame_offsets)
    else
        nothing
    end

    # Dispatch on strategy type
    if strategy isa HistogramRender
        img, n_drawn = render_histogram(drawable, target, color_mapping;
                                        clip_percentile=config.clip_percentile,
                                        value_range=value_range, frame_offsets=frame_offsets)
    elseif strategy isa GaussianRender
        img, n_drawn = render_gaussian(drawable, target, strategy, color_mapping;
                                       clip_percentile=config.clip_percentile,
                                       value_range=value_range, frame_offsets=frame_offsets)
    elseif strategy isa CircleRender
        img, n_drawn = render_circle(drawable, target, strategy, color_mapping;
                                     value_range=value_range, frame_offsets=frame_offsets)
    elseif strategy isa EllipseRender
        img, n_drawn = render_ellipse(drawable, target, strategy, color_mapping;
                                      value_range=value_range, frame_offsets=frame_offsets)
    else
        error("Unsupported rendering strategy: $(typeof(strategy))")
    end

    elapsed_s = time() - t_start

    # Build RenderInfo
    info = RenderInfo(
        elapsed_s = elapsed_s,
        backend = :cpu,  # the only one there is, whatever config.backend asks for
        device_id = 0,  # CPU = 0
        n_emitters_rendered = n_drawn,
        output_size = (size(img, 1), size(img, 2)),
        pixel_size_nm = target.pixel_size,
        strategy = _strategy_symbol(strategy),
        color_mode = _color_mode_symbol(color_mapping),
        field_range = value_range
    )

    return (img, info)
end

"""
    _drawable_emitters(emitters, strategy, field, frame_offsets)

The localizations that can be drawn: a finite position, a size `strategy` draws and,
when coloring by `field`, a finite value. The others, such as failed fits with infinite
uncertainties, take no part in the image, the count or the color range; one warning
says how many were left out and why.
"""
function _drawable_emitters(emitters, strategy::RenderingStrategy, field::Union{Symbol, Nothing},
                            frame_offsets)
    n_position = n_size = n_value = 0
    keep = trues(length(emitters))
    for (k, emitter) in enumerate(emitters)
        if !_has_position(emitter)
            n_position += 1
        elseif !_has_drawable_size(emitter, strategy)
            n_size += 1
        elseif field !== nothing && !isfinite(get_field_value(emitter, field; frame_offsets=frame_offsets))
            n_value += 1
        else
            continue
        end
        keep[k] = false
    end
    all(keep) && return emitters

    reasons = String[]
    n_position > 0 && push!(reasons, "$n_position without a finite position")
    n_size > 0 && push!(reasons, "$n_size with an uncertainty or size that is negative, not finite or out of the drawn range")
    n_value > 0 && push!(reasons, "$n_value without a finite :$field")
    @warn "Left out $(count(!, keep)) of $(length(emitters)) localizations: $(join(reasons, ", "))"
    return emitters[keep]
end

# The Gaussian and the ellipse draw a localization without its σ_xy when no covariance
# matrix has it. Real fits stay clear of that; wrong units do not.
function _warn_impossible_covariance(emitters, strategy::RenderingStrategy)
    strategy isa Union{GaussianRender, EllipseRender} && strategy.use_localization_precision || return nothing
    n = count(!_has_possible_covariance, emitters)
    n > 0 && @warn "$n of $(length(emitters)) localizations have a σ_xy that is not smaller than σ_x·σ_y and are " *
                   "drawn without it. It must be a covariance in μm², not a correlation and not in nm²"
    return nothing
end

# Whether a strategy draws a localization of this size. The histogram has no size;
# the other strategies set their limits in their own files.
_has_drawable_size(emitter, ::RenderingStrategy) = true

# The span (nm) that shows a localization whole. With the data's uncertainties it is 6σ
# for the Gaussian and for outlines up to 2σ, so that their images fit on each other.
# Larger outlines and fixed ones get half a radius of room on each side. An outline of the
# data's own size counts up to the widest Gaussian's 6 μm: beyond that it is a failed fit.
_drawn_span(emitter, ::RenderingStrategy) = 0.0
function _outline_span(emitter, strategy::Union{CircleRender, EllipseRender}, radius_nm)
    strategy.use_localization_precision || return 3.0 * radius_nm
    return min(max(3.0 * radius_nm, 6000.0 * max(emitter.σ_x, emitter.σ_y)), 6000.0)
end

# An uncertainty below 0 is a file's sign for "no value"
_has_uncertainties(emitter) = emitter.σ_x >= 0 && emitter.σ_y >= 0

"""
    _apply_scalebar(img, info::RenderInfo; scalebar_length, scalebar_position, scalebar_color)

Apply a scale bar to a rendered image using ScaleBar.jl.

Returns the image and the bar's length in μm: the length asked for (or ScaleBar's own
choice, 10% of the image width to one digit) if the drawn whole pixels are within 1% of
it, else the length drawn. A bar that does not fit is shortened, and an image
without room for a bar comes back without one, with `nothing` as its length; both warn.
"""
function _apply_scalebar(img::Matrix{RGB{Float64}}, info::RenderInfo;
                         scalebar_length::Union{Real, Nothing} = nothing,
                         scalebar_position::Symbol = :br,
                         scalebar_color::Symbol = :white)
    pixel_size_um = info.pixel_size_nm / 1000.0
    height, width = size(img)
    wanted = scalebar_length === nothing ? _auto_bar_length(0.1 * width * pixel_size_um) :
                                           Float64(scalebar_length)
    0 < wanted < Inf || throw(ArgumentError("scalebar_length must be positive and finite, got $scalebar_length μm"))

    # ScaleBar stops when a bar has no pixels or no room, and cuts one that is too long
    # while reporting its full length, so its pixels are settled here: at least one pixel
    # of image around the bar, 10 where there is room.
    n_px = round(Int, min(wanted / pixel_size_um, 1e9))
    length_px = min(n_px, width - 2)
    if n_px < 1 && scalebar_length !== nothing
        @warn "A $wanted μm scale bar is shorter than half of a $pixel_size_um μm pixel, so none is drawn"
        return (img, nothing)
    elseif length_px < 1 || height < 5
        @warn "The $width×$height image has no room for a scale bar, so none is drawn"
        return (img, nothing)
    end
    n_px > length_px &&
        @warn "The $wanted μm scale bar does not fit in the image; it is shortened to $(length_px * pixel_size_um) μm"
    thickness = max(3, round(Int, 0.2 * length_px))
    thickness = min(thickness + iseven(thickness), height - 2)
    padding = clamp(min(width - length_px, height - thickness) ÷ 2, 1, 10)

    drawn = length_px * pixel_size_um
    result = ScaleBar.scalebar(img, pixel_size_um; physical_length=drawn, width=thickness, padding=padding,
                               position=scalebar_position, color=scalebar_color, units="μm")
    return (result.image, n_px == length_px && abs(drawn - wanted) <= 0.01 * wanted ? wanted : drawn)
end

# A length rounded to one digit, as ScaleBar rounds it
_auto_bar_length(x) = (m = 10^floor(log10(x)); round(x / m) * m)

"""
    _normalize_rgb_image(img::Matrix{RGB{Float64}})

Normalize RGB image to [0, 1] based on max channel value.
"""
function _normalize_rgb_image(img::Matrix{RGB{Float64}})
    max_val = maximum([maximum(c.r for c in img),
                      maximum(c.g for c in img),
                      maximum(c.b for c in img)])

    if max_val ≈ 0
        return img
    end

    return img ./ max_val
end
