# Circle outline rendering for SMLMRender.jl

using Colors

"""
    render_circle(smld, target::Image2DTarget, strategy::CircleRender,
                 color_mapping::ColorMapping)

Render SMLD data as circle outlines.

Each localization is rendered as a circle outline. Useful for visualizing
localization precision (radius = mean of σ_x and σ_y, times `radius_factor`).

# Arguments
- `smld`: SMLD dataset with .emitters field
- `target`: Image2DTarget specifying output dimensions
- `strategy`: CircleRender strategy parameters
- `color_mapping`: ColorMapping specification (ManualColorMapping or FieldColorMapping)

Returns `(image::Matrix{RGB{Float64}}, n_drawn::Int)`: `n_drawn` is the number of
localizations that put light in the image. Every localization in `smld` must be
drawable (see [`_drawable_emitters`](@ref)). `value_range` is the color range of a
`FieldColorMapping`, `frame_offsets` the offsets of `:absolute_frame`.

# Note
IntensityColorMapping is not supported for circle rendering. Use `color=` for
a single color, or `color_by=:field` with `colormap=` to color each circle
by a field value.
"""
function render_circle(smld, target::Image2DTarget, strategy::CircleRender,
                      color_mapping::ColorMapping;
                      value_range::Union{Tuple{Float64, Float64}, Nothing}=nothing,
                      frame_offsets::Union{Dict{Int, Int}, Nothing}=nothing)
    if color_mapping isa FieldColorMapping
        return render_circle_field(smld, target, strategy, color_mapping;
                                   value_range=value_range, frame_offsets=frame_offsets)
    elseif color_mapping isa ManualColorMapping
        return render_circle_manual(smld, target, strategy, color_mapping)
    elseif color_mapping isa CategoricalColorMapping
        return render_circle_categorical(smld, target, strategy, color_mapping;
                                         frame_offsets=frame_offsets)
    elseif color_mapping isa IntensityColorMapping
        error("IntensityColorMapping not supported for CircleRender. Use `color=` for single color, or `color_by=:field` with `colormap=` to color by field value.")
    else
        error("Unsupported color mapping type for circle render")
    end
end

"""
    render_circle_field(smld, target, strategy, mapping::FieldColorMapping)

Circle render with field-based coloring.
"""
function render_circle_field(smld, target::Image2DTarget,
                             strategy::CircleRender,
                             mapping::FieldColorMapping;
                             value_range::Tuple{Float64, Float64},
                             frame_offsets::Union{Dict{Int, Int}, Nothing})
    result = zeros(RGB{Float64}, target.height, target.width)
    scratch = OutlineScratch(target.height, target.width)

    # Pre-build concrete LUT once for allocation-free per-emitter lookups
    lut = get_colormap_lut(mapping.colormap)

    n_drawn = 0
    for emitter in smld.emitters
        # Get radius
        radius_nm = get_emitter_radius(emitter, strategy)

        # Get color
        color = get_emitter_color(emitter, mapping; value_range=value_range,
                                  frame_offsets=frame_offsets, lut=lut)

        # Draw circle
        n_drawn += draw_circle_outline!(result, emitter, target, radius_nm,
                                        color, strategy.line_width; scratch=scratch)
    end

    # Don't normalize - let circles saturate on overlap for bright intersections
    return result, n_drawn
end

"""
    render_circle_manual(smld, target, strategy, mapping::ManualColorMapping)

Circle render with single manual color.
"""
function render_circle_manual(smld, target::Image2DTarget,
                              strategy::CircleRender,
                              mapping::ManualColorMapping)
    result = zeros(RGB{Float64}, target.height, target.width)
    scratch = OutlineScratch(target.height, target.width)

    n_drawn = 0
    for emitter in smld.emitters
        radius_nm = get_emitter_radius(emitter, strategy)

        n_drawn += draw_circle_outline!(result, emitter, target, radius_nm,
                                        mapping.color, strategy.line_width; scratch=scratch)
    end

    return result, n_drawn
end

"""
    render_circle_categorical(smld, target, strategy, mapping::CategoricalColorMapping)

Circle render with categorical coloring for cluster/ID visualization.
"""
function render_circle_categorical(smld, target::Image2DTarget,
                                   strategy::CircleRender,
                                   mapping::CategoricalColorMapping;
                                   frame_offsets::Union{Dict{Int, Int}, Nothing})
    result = zeros(RGB{Float64}, target.height, target.width)
    scratch = OutlineScratch(target.height, target.width)

    # Build the palette once, not per emitter (see get_emitter_color).
    palette = categorical_palette(mapping.palette)

    n_drawn = 0
    for emitter in smld.emitters
        radius_nm = get_emitter_radius(emitter, strategy)

        # Get categorical color
        color = get_emitter_color(emitter, mapping; palette=palette,
                                  frame_offsets=frame_offsets)

        n_drawn += draw_circle_outline!(result, emitter, target, radius_nm,
                                        color, strategy.line_width; scratch=scratch)
    end

    return result, n_drawn
end

# A radius from the data is drawn from 0.1 nm to 10 μm. A fixed radius is the caller's
# own choice and is drawn if it is finite.
function _has_drawable_size(emitter, strategy::CircleRender)
    radius_nm = get_emitter_radius(emitter, strategy)
    return strategy.use_localization_precision ?
           _has_uncertainties(emitter) && 0.1 <= radius_nm <= 10000.0 : isfinite(radius_nm)
end

_drawn_span(emitter, strategy::CircleRender) =
    _outline_span(emitter, strategy, get_emitter_radius(emitter, strategy))

"""
    get_emitter_radius(emitter, strategy::CircleRender)

Get radius for an emitter based on strategy settings.

Returns radius in nm.
"""
function get_emitter_radius(emitter, strategy::CircleRender)
    if strategy.use_localization_precision
        # Use average of σ_x and σ_y (in μm)
        # Multiply by radius_factor and convert to nm
        avg_sigma_um = (emitter.σ_x + emitter.σ_y) / 2.0
        radius_nm = avg_sigma_um * strategy.radius_factor * 1000.0
    else
        # Use fixed radius
        radius_nm = Float64(strategy.fixed_radius::Float64) * strategy.radius_factor
    end

    return radius_nm
end

"""
    draw_circle_outline!(img::Matrix{RGB{Float64}}, emitter, target, radius_nm,
                        color, line_width)

Draw a circle outline on RGB image.

The outline is sampled at most a pixel apart; [`draw_outline!`](@ref) turns the
samples into pixels. Returns whether any pixel was drawn.
"""
function draw_circle_outline!(img::Matrix{RGB{Float64}}, emitter,
                             target::Image2DTarget,
                             radius_nm::Float64, color::RGB{Float64},
                             line_width::Float64;
                             scratch::OutlineScratch=OutlineScratch(size(img)...))
    # Convert to pixel coordinates
    center_x, center_y = physical_to_pixel(emitter.x, emitter.y, target)
    radius_pix = radius_nm / target.pixel_size
    _outline_reaches(center_x, center_y, radius_pix, line_width, target) || return false

    # Number of sample points (adaptive)
    # At least 12 points, more for larger circles
    n_points = max(12, ceil(Int, 2π * radius_pix))

    return draw_outline!(img, n_points, color, line_width, scratch) do θ
        (center_x + radius_pix * cos(θ), center_y + radius_pix * sin(θ))
    end
end
