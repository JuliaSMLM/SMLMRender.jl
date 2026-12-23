# Color mapping functions for SMLMRender.jl

using ColorSchemes
using Colors
using Statistics

# Colormap of color_by when none is given
const DEFAULT_FIELD_COLORMAP = :turbo

"""
    get_colormap(name::Symbol)

Get a ColorScheme by name. Validates that the colormap exists.
"""
function get_colormap(name::Symbol)
    if !haskey(colorschemes, name)
        error("Colormap :$name not found. Use ColorSchemes.colorschemes to see available colormaps.")
    end
    return colorschemes[name]
end

"""
    get_colormap_lut(name::Symbol) -> Vector{RGB{Float64}}

Get a concrete-typed color lookup table from a ColorScheme.

ColorScheme stores colors as abstract `Colorant`, causing type instability and
heap allocations in inner loops. This converts to `Vector{RGB{Float64}}` once
for allocation-free interpolation.
"""
function get_colormap_lut(name::Symbol)
    cmap = get_colormap(name)
    return RGB{Float64}[RGB{Float64}(c) for c in cmap.colors]
end

"""
    colormap_lookup(lut::Vector{RGB{Float64}}, x::Float64) -> RGB{Float64}

Linearly interpolate a concrete color LUT at position x ∈ [0, 1].
Allocation-free; suitable for inner loops.
"""
@inline function colormap_lookup(lut::Vector{RGB{Float64}}, x::Float64)
    n = length(lut)
    t = clamp(x, 0.0, 1.0) * (n - 1)
    i = floor(Int, t)
    i = clamp(i, 0, n - 2)
    frac = t - i
    @inbounds c1 = lut[i + 1]
    @inbounds c2 = lut[i + 2]
    return RGB{Float64}(
        c1.r + frac * (c2.r - c1.r),
        c1.g + frac * (c2.g - c1.g),
        c1.b + frac * (c2.b - c1.b)
    )
end

"""
    apply_intensity_colormap(intensity::Matrix{Float64}, mapping::IntensityColorMapping)

Apply intensity-based colormap to grayscale intensity image.

# Process:
1. Clip at percentile
2. Normalize to [0, 1]
3. Apply colormap

Returns Matrix{RGB{Float64}}
"""
function apply_intensity_colormap(intensity::Matrix{Float64}, mapping::IntensityColorMapping)
    # Clip + normalize + colormap in one pass to minimize allocations
    # Step 1: compute clip value (needs non-zero percentile)
    clip_val = if mapping.clip_percentile >= 1.0
        maximum(intensity)
    else
        n_nonzero = 0
        @inbounds for v in intensity
            n_nonzero += (v > 0)
        end
        if n_nonzero == 0
            0.0
        else
            nonzero = Vector{Float64}(undef, n_nonzero)
            idx = 0
            @inbounds for v in intensity
                if v > 0
                    idx += 1
                    nonzero[idx] = v
                end
            end
            quantile(nonzero, mapping.clip_percentile)
        end
    end

    # Step 2: find min/max of clipped values for normalization
    min_val = typemax(Float64)
    max_val = typemin(Float64)
    @inbounds for v in intensity
        clamped = min(v, clip_val)
        min_val = min(min_val, clamped)
        max_val = max(max_val, clamped)
    end

    # Step 3: normalize + colormap in single pass
    lut = get_colormap_lut(mapping.colormap)
    result = Matrix{RGB{Float64}}(undef, size(intensity))

    if max_val ≈ min_val
        # Uniform range: all-zero (empty / no signal) maps to the colormap's
        # zero end so the image is blank; uniform non-zero signal maps to
        # mid-colormap so it stays visible.
        fill_color = colormap_lookup(lut, iszero(max_val) ? 0.0 : 0.5)
        @inbounds for i in eachindex(result)
            result[i] = fill_color
        end
    else
        # Divide rather than multiply by the reciprocal: a positive range below
        # floatmin (tail-only Gaussian intensities) has an infinite reciprocal
        span = max_val - min_val
        @inbounds for i in eachindex(intensity)
            normalized = (min(intensity[i], clip_val) - min_val) / span
            result[i] = colormap_lookup(lut, normalized)
        end
    end

    return result
end

"""
    get_field_color(emitter, mapping::FieldColorMapping, value_range::Tuple{Float64, Float64};
                   frame_offsets=nothing)

Get RGB color for a single emitter based on its field value.

# Arguments
- `emitter`: Emitter object (must have the specified field)
- `mapping`: FieldColorMapping specification
- `value_range`: (min_val, max_val) for normalization
- `frame_offsets`: Required when `mapping.field === :absolute_frame`

Returns RGB{Float64}
"""
function get_field_color(emitter, mapping::FieldColorMapping,
                        value_range::Tuple{Float64, Float64};
                        frame_offsets=nothing,
                        lut::Union{Vector{RGB{Float64}}, Nothing}=nothing)
    # Get field value (handles computed fields like :absolute_frame)
    value = get_field_value(emitter, mapping.field; frame_offsets=frame_offsets)

    # Normalize to [0, 1]
    min_val, max_val = value_range
    if max_val ≈ min_val
        normalized = 0.5
    else
        normalized = clamp((value - min_val) / (max_val - min_val), 0.0, 1.0)
    end

    # Use pre-built LUT if provided, otherwise build one
    _lut = lut !== nothing ? lut : get_colormap_lut(mapping.colormap)
    return colormap_lookup(_lut, normalized)
end

"""
    get_emitter_color(emitter, mapping::ColorMapping; value_range=nothing)

Dispatch function to get color for a single emitter.

# Arguments
- `emitter`: Emitter object
- `mapping`: ColorMapping specification
- `value_range`: Required for FieldColorMapping, ignored otherwise (keyword argument)

Returns RGB{Float64}
"""
function get_emitter_color(emitter, mapping::ManualColorMapping; value_range=nothing)
    return mapping.color
end

function get_emitter_color(emitter, mapping::FieldColorMapping;
                          value_range::Tuple{Float64, Float64},
                          frame_offsets=nothing,
                          lut::Union{Vector{RGB{Float64}}, Nothing}=nothing)
    return get_field_color(emitter, mapping, value_range; frame_offsets=frame_offsets, lut=lut)
end

function get_emitter_color(emitter, mapping::IntensityColorMapping; value_range=nothing)
    # For intensity mapping, we don't color individual emitters
    # Return white (will be accumulated as grayscale then colored later)
    return RGB{Float64}(1.0, 1.0, 1.0)
end

function get_emitter_color(emitter, mapping::GrayscaleMapping; value_range=nothing, kwargs...)
    return RGB{Float64}(1.0, 1.0, 1.0)
end

# Color used for the reserved categorical id 0 (e.g. unclustered/background)
const CATEGORICAL_ZERO_COLOR = RGB{Float64}(0.5, 0.5, 0.5)

# A palette entry is treated as "gray-like" (and skipped for positive cluster
# ids) when its chroma is below this tolerance. This keeps clusters from being
# colored in a shade that collides with the reserved id-0 gray — e.g. tab10's
# 8th color is (0.498, 0.498, 0.498), nearly identical to CATEGORICAL_ZERO_COLOR.
const CATEGORICAL_GRAY_CHROMA_TOL = 0.1

"""
    is_gray_like(c) -> Bool

True if a color is approximately achromatic (low chroma), i.e. close to a gray.
Used to exclude palette entries that would collide with the reserved id-0 gray.
"""
function is_gray_like(c)
    rgb = RGB{Float64}(c)
    return (max(rgb.r, rgb.g, rgb.b) - min(rgb.r, rgb.g, rgb.b)) < CATEGORICAL_GRAY_CHROMA_TOL
end

"""
    categorical_palette(name::Symbol) -> Vector{RGB{Float64}}

Return the named palette with gray-like entries removed, so positive category
ids never render in a shade that collides with the reserved id-0 gray. Falls
back to the full palette if every entry is gray-like.
"""
function categorical_palette(name::Symbol)
    full = RGB{Float64}[RGB{Float64}(c) for c in get_colormap(name)]
    filtered = filter(!is_gray_like, full)
    return isempty(filtered) ? full : filtered
end

"""
    categorical_color(int_value::Integer, palette::AbstractVector)

Map an integer category to an RGB color. An id of `0` renders as gray
(`CATEGORICAL_ZERO_COLOR`), reserved for unclustered/background localizations.
All other values cycle through `palette` via modular indexing — `palette`
should already have gray-like entries removed (see [`categorical_palette`](@ref))
so no cluster collides with the reserved gray.
"""
function categorical_color(int_value::Integer, palette::AbstractVector)
    int_value == 0 && return CATEGORICAL_ZERO_COLOR
    idx = mod1(int_value, length(palette))
    return RGB{Float64}(palette[idx])
end

"""
    get_emitter_color(emitter, mapping::CategoricalColorMapping; kwargs...)

Get categorical color for emitter based on integer field value. An id of `0`
renders as gray; all other values cycle through the palette (with gray-like
entries skipped) so colors cycle for values exceeding the palette size.
"""
function get_emitter_color(emitter, mapping::CategoricalColorMapping;
                           palette::Union{AbstractVector, Nothing}=nothing,
                           frame_offsets=nothing, kwargs...)
    # Get integer field value
    value = get_field_value(emitter, mapping.field; frame_offsets=frame_offsets)
    int_value = round(Int, value)

    # Palette with gray-like entries removed (avoids cluster/noise color clash).
    # Prefer a caller-supplied palette built once per render — rebuilding it here
    # reallocates the palette for every emitter (see the render_*_categorical
    # loops, which hoist it out and pass it in, mirroring the field `lut`).
    _palette = palette !== nothing ? palette : categorical_palette(mapping.palette)

    return categorical_color(int_value, _palette)
end

# Whether a strategy can draw a localization at all, wherever the image is. Each
# strategy's render file adds its own size limits.
_has_position(emitter) = isfinite(emitter.x) && isfinite(emitter.y)
_is_drawable(emitter, ::RenderingStrategy) = _has_position(emitter)

# Offsets for :absolute_frame, nothing for a stored field
_field_offsets(smld, field::Symbol) =
    field === :absolute_frame ? compute_frame_offsets(smld) : nothing

# A NaN or infinite field value has no color: that localization is not drawn.
_has_color(emitter, field::Symbol, frame_offsets) =
    isfinite(get_field_value(emitter, field; frame_offsets=frame_offsets))

"""
    prepare_field_range(smld, mapping::FieldColorMapping, strategy=nothing)

Calculate the value range for field-based color mapping.

Handles `:auto` range and percentile clipping, over the localizations `strategy`
can draw. Also computes `frame_offsets`
when `mapping.field === :absolute_frame`.

Returns `(value_range, frame_offsets)` where `frame_offsets` is `nothing`
for regular fields or a `Dict{Int,Int}` for `:absolute_frame`.
"""
function prepare_field_range(smld, mapping::FieldColorMapping,
                             strategy::Union{RenderingStrategy, Nothing}=nothing)
    # Compute frame_offsets if needed
    frame_offsets = _field_offsets(smld, mapping.field)

    if mapping.range isa Tuple
        return (mapping.range, frame_offsets)
    else  # :auto
        range = calculate_field_range(smld, mapping.field, mapping.clip_percentiles;
                                     frame_offsets=frame_offsets, strategy=strategy)
        return (range, frame_offsets)
    end
end

"""
    blend_field_colors(values::Vector{Float64}, weights::Vector{Float64},
                      mapping::FieldColorMapping, value_range)

Blend multiple field values with weights to get average color.

Used for histogram rendering when multiple localizations fall in same pixel.

# Arguments
- `values`: Field values for localizations in pixel
- `weights`: Weights (e.g., photon counts) for each localization
- `mapping`: FieldColorMapping specification
- `value_range`: (min_val, max_val) for normalization

Returns RGB{Float64}
"""
function blend_field_colors(values::Vector{Float64}, weights::Vector{Float64},
                           mapping::FieldColorMapping, value_range::Tuple{Float64, Float64})
    # Weighted average of field values
    total_weight = sum(weights)
    if total_weight ≈ 0
        avg_value = mean(values)
    else
        avg_value = sum(values .* weights) / total_weight
    end

    # Create temporary emitter-like object with averaged field
    # This is a bit hacky but avoids code duplication
    temp = (; mapping.field => avg_value)

    # Get color for averaged value
    min_val, max_val = value_range
    if max_val ≈ min_val
        normalized = 0.5
    else
        normalized = clamp((avg_value - min_val) / (max_val - min_val), 0.0, 1.0)
    end

    lut = get_colormap_lut(mapping.colormap)
    return colormap_lookup(lut, normalized)
end

"""
    rgb_to_grayscale(rgb::RGB{Float64})

Convert RGB to grayscale using standard luminance weights.
"""
function rgb_to_grayscale(rgb::RGB{Float64})
    return 0.299 * rgb.r + 0.587 * rgb.g + 0.114 * rgb.b
end

"""
    validate_colormap(name::Symbol)

Check if a colormap name is valid. Returns true/false.
"""
function validate_colormap(name::Symbol)
    return haskey(colorschemes, name)
end

"""
    list_recommended_colormaps()

Return a dictionary of recommended colormaps organized by category.
"""
function list_recommended_colormaps()
    return Dict(
        :sequential => [:viridis, :cividis, :inferno, :magma, :plasma, :turbo, :hot],
        :diverging => [:RdBu, :seismic, :coolwarm],
        :cyclic => [:twilight, :phase],
        :perceptual => [:viridis, :cividis, :inferno, :magma, :plasma],
        :categorical => [:tab10, :Set1_9, :Set2_8, :Set3_12, :tab20, :tab20b, :tab20c]
    )
end

"""
    normalize_rgb(img::Matrix{RGB{Float64}})

Normalize RGB image to use full dynamic range while preserving hue.

This function scales all RGB values so that the maximum component
value across the entire image becomes 1.0, ensuring the image uses
the full brightness range without changing colors.

Used for field-based rendering to auto-scale like intensity-based rendering does.
"""
function normalize_rgb(img::AbstractMatrix{<:Colorant})
    # Find maximum value across all RGB components
    max_val = 0.0
    for pixel in img
        max_val = max(max_val, pixel.r, pixel.g, pixel.b)
    end

    # If image is completely black, return as-is
    if max_val ≈ 0.0
        return img
    end

    # Scale all values so max becomes 1.0
    scale_factor = 1.0 / max_val

    # Apply scaling
    result = similar(img)
    for i in eachindex(img)
        pixel = img[i]
        result[i] = RGB(pixel.r * scale_factor,
                       pixel.g * scale_factor,
                       pixel.b * scale_factor)
    end

    return result
end

"""
    apply_intensity_weighted_color(intensity, r_num, g_num, b_num; clip_percentile=0.99)

Combine intensity and color numerators using intensity-weighted color algorithm.

Computes the average color at each pixel (weighted by intensity) and modulates
by the scaled intensity for brightness, as the single-color path does.

# Algorithm:
1. Clip intensity at `clip_percentile` of non-zero pixels
2. Divide by the clip value
3. Average color: RGB = (r_num/S, g_num/S, b_num/S) where S = original intensity
4. Final: RGB * normalized_brightness

With `clip_percentile = nothing` (saturate mode) steps 1-2 are skipped and the
brightness is the raw accumulated intensity, which can exceed 1, as in the
histogram field and categorical paths.

# Arguments
- `intensity`: Total accumulated intensity (overlap count)
- `r_num`, `g_num`, `b_num`: Color numerators weighted by intensity
- `clip_percentile`: Percentile of non-zero pixels for clipping (default 0.99), or `nothing`
"""
function apply_intensity_weighted_color(intensity::Matrix{Float64},
                                       r_num::Matrix{Float64},
                                       g_num::Matrix{Float64},
                                       b_num::Matrix{Float64};
                                       clip_percentile::Union{Float64, Nothing} = 0.99)
    height, width = size(intensity)
    result = zeros(RGB{Float64}, height, width)

    # Clip and scale intensity (same as the single-color path)
    intensity_norm = clip_percentile === nothing ? intensity :
                     clip_and_scale!(copy(intensity), clip_percentile)

    for i in 1:height, j in 1:width
        S = intensity[i, j]

        # Any pixel with intensity gets its color: a fixed threshold would drop
        # real mass wherever a Gaussian spreads over many small pixels
        if S > 0
            # Compute average color (from original, unclipped intensity)
            r_avg = r_num[i, j] / S
            g_avg = g_num[i, j] / S
            b_avg = b_num[i, j] / S

            # Brightness from clipped+normalized intensity
            brightness = intensity_norm[i, j]

            # Final color: average color * brightness
            result[i, j] = RGB(r_avg * brightness,
                             g_avg * brightness,
                             b_avg * brightness)
        end
        # else: pixel stays black (no intensity)
    end

    return result
end
