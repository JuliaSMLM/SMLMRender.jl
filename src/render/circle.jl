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

Returns Matrix{RGB{Float64}}

# Note
IntensityColorMapping is not supported for circle rendering. Use `color=` for
a single color, or `color_by=:field` with `colormap=` to color each circle
by a field value.
"""
function render_circle(smld, target::Image2DTarget, strategy::CircleRender,
                      color_mapping::ColorMapping;
                      n_drawn::Base.RefValue{Int}=Ref(0))
    if color_mapping isa FieldColorMapping
        return render_circle_field(smld, target, strategy, color_mapping; n_drawn=n_drawn)
    elseif color_mapping isa ManualColorMapping
        return render_circle_manual(smld, target, strategy, color_mapping; n_drawn=n_drawn)
    elseif color_mapping isa CategoricalColorMapping
        return render_circle_categorical(smld, target, strategy, color_mapping; n_drawn=n_drawn)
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
                             n_drawn::Base.RefValue{Int}=Ref(0))
    result = zeros(RGB{Float64}, target.height, target.width)
    scratch = OutlineScratch(target.height, target.width)

    # Determine value range and frame_offsets (for :absolute_frame support)
    value_range, frame_offsets = prepare_field_range(smld, mapping, strategy)
    value_range = value_range::Tuple{Float64, Float64}

    # Pre-build concrete LUT once for allocation-free per-emitter lookups
    lut = get_colormap_lut(mapping.colormap)

    for emitter in smld.emitters
        # Get radius
        radius_nm = get_emitter_radius(emitter, strategy)

        _drawable_radius(strategy, radius_nm) || continue

        _has_color(emitter, mapping.field, frame_offsets) || continue

        # Get color
        color = get_emitter_color(emitter, mapping; value_range=value_range,
                                  frame_offsets=frame_offsets, lut=lut)

        # Draw circle
        n_drawn[] += draw_circle_outline!(result, emitter, target, radius_nm,
                                          color, strategy.line_width; scratch=scratch)
    end

    # Don't normalize - let circles saturate on overlap for bright intersections
    return result
end

"""
    render_circle_manual(smld, target, strategy, mapping::ManualColorMapping)

Circle render with single manual color.
"""
function render_circle_manual(smld, target::Image2DTarget,
                              strategy::CircleRender,
                              mapping::ManualColorMapping;
                              n_drawn::Base.RefValue{Int}=Ref(0))
    result = zeros(RGB{Float64}, target.height, target.width)
    scratch = OutlineScratch(target.height, target.width)

    for emitter in smld.emitters
        radius_nm = get_emitter_radius(emitter, strategy)

        _drawable_radius(strategy, radius_nm) || continue

        n_drawn[] += draw_circle_outline!(result, emitter, target, radius_nm,
                                          mapping.color, strategy.line_width; scratch=scratch)
    end

    return result
end

"""
    render_circle_categorical(smld, target, strategy, mapping::CategoricalColorMapping)

Circle render with categorical coloring for cluster/ID visualization.
"""
function render_circle_categorical(smld, target::Image2DTarget,
                                   strategy::CircleRender,
                                   mapping::CategoricalColorMapping;
                                   n_drawn::Base.RefValue{Int}=Ref(0))
    result = zeros(RGB{Float64}, target.height, target.width)
    scratch = OutlineScratch(target.height, target.width)

    # Build the palette once, not per emitter (see get_emitter_color).
    palette = categorical_palette(mapping.palette)
    frame_offsets = _field_offsets(smld, mapping.field)

    for emitter in smld.emitters
        radius_nm = get_emitter_radius(emitter, strategy)

        _drawable_radius(strategy, radius_nm) || continue

        _has_color(emitter, mapping.field, frame_offsets) || continue

        # Get categorical color
        color = get_emitter_color(emitter, mapping; palette=palette,
                                  frame_offsets=frame_offsets)

        n_drawn[] += draw_circle_outline!(result, emitter, target, radius_nm,
                                          color, strategy.line_width; scratch=scratch)
    end

    return result
end


# Whether a radius (nm) is drawn. A radius from the data must lie in 0.1 nm to
# 10 μm: a failed fit's is infinite or NaN. A fixed radius is the caller's own
# choice and is drawn if it is finite.
_drawable_radius(strategy::Union{CircleRender, EllipseRender}, radius_nm) =
    strategy.use_localization_precision ? 0.1 <= radius_nm <= 10000.0 : isfinite(radius_nm)

_is_drawable(emitter, strategy::CircleRender) =
    _has_position(emitter) && _drawable_radius(strategy, get_emitter_radius(emitter, strategy))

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

"""
    draw_circle_outline_grayscale!(img::Matrix{Float64}, emitter, target,
                                   radius_nm, line_width)

Draw a circle outline on grayscale image.
"""
function draw_circle_outline_grayscale!(img::Matrix{Float64}, emitter,
                                       target::Image2DTarget,
                                       radius_nm::Float64, line_width::Float64)
    center_x, center_y = physical_to_pixel(emitter.x, emitter.y, target)
    radius_pix = radius_nm / target.pixel_size

    n_points = max(12, ceil(Int, 2π * radius_pix))

    for i in 1:n_points
        θ = 2π * i / n_points
        x = center_x + radius_pix * cos(θ)
        y = center_y + radius_pix * sin(θ)

        # Draw anti-aliased point (grayscale version)
        draw_antialiased_point_grayscale!(img, x, y, line_width)
    end
end

"""
    draw_antialiased_point_grayscale!(img::Matrix{Float64}, x, y, thickness)

Draw an anti-aliased point on grayscale image.

Primary pixel gets full intensity, neighbors get AA fringe for smooth edges.
"""
function draw_antialiased_point_grayscale!(img::Matrix{Float64}, x::Real, y::Real,
                                          thickness::Real)
    # Get nearest pixel coordinates
    i0 = round(Int, y)
    j0 = round(Int, x)

    thickness_factor = min(1.0, thickness)

    # Primary pixel gets full intensity
    if 1 <= i0 <= size(img, 1) && 1 <= j0 <= size(img, 2)
        img[i0, j0] += thickness_factor
    end

    # AA fringe to neighbors based on sub-pixel position
    fy = y - i0  # ranges from -0.5 to 0.5
    fx = x - j0

    aa_strength = 0.3 * thickness_factor

    # Horizontal neighbors
    if abs(fx) > 0.1
        j_neighbor = fx > 0 ? j0 + 1 : j0 - 1
        if 1 <= i0 <= size(img, 1) && 1 <= j_neighbor <= size(img, 2)
            img[i0, j_neighbor] += aa_strength * abs(fx)
        end
    end

    # Vertical neighbors
    if abs(fy) > 0.1
        i_neighbor = fy > 0 ? i0 + 1 : i0 - 1
        if 1 <= i_neighbor <= size(img, 1) && 1 <= j0 <= size(img, 2)
            img[i_neighbor, j0] += aa_strength * abs(fy)
        end
    end
end
