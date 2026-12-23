# Ellipse outline rendering for SMLMRender.jl

using Colors

"""
    render_ellipse(smld, target::Image2DTarget, strategy::EllipseRender,
                  color_mapping::ColorMapping)

Render SMLD data as ellipse outlines.

Each localization is rendered as the outline of its covariance ellipse: semi-axes
`radius_factor·sqrt(λ)` for the eigenvalues λ of `[σ_x² σ_xy; σ_xy σ_y²]`,
oriented along the eigenvectors (see [`get_ellipse_params`](@ref)).

# Arguments
- `smld`: SMLD dataset with .emitters field
- `target`: Image2DTarget specifying output dimensions
- `strategy`: EllipseRender strategy parameters
- `color_mapping`: ColorMapping specification (ManualColorMapping or FieldColorMapping)

Returns Matrix{RGB{Float64}}

# Note
IntensityColorMapping is not supported for ellipse rendering. Use `color=` for
a single color, or `color_by=:field` with `colormap=` to color each ellipse
by a field value.
"""
function render_ellipse(smld, target::Image2DTarget, strategy::EllipseRender,
                       color_mapping::ColorMapping;
                       n_drawn::Base.RefValue{Int}=Ref(0))
    if color_mapping isa FieldColorMapping
        return render_ellipse_field(smld, target, strategy, color_mapping; n_drawn=n_drawn)
    elseif color_mapping isa ManualColorMapping
        return render_ellipse_manual(smld, target, strategy, color_mapping; n_drawn=n_drawn)
    elseif color_mapping isa CategoricalColorMapping
        return render_ellipse_categorical(smld, target, strategy, color_mapping; n_drawn=n_drawn)
    elseif color_mapping isa IntensityColorMapping
        error("IntensityColorMapping not supported for EllipseRender. Use `color=` for single color, or `color_by=:field` with `colormap=` to color by field value.")
    else
        error("Unsupported color mapping type for ellipse render")
    end
end

"""
    render_ellipse_field(smld, target, strategy, mapping::FieldColorMapping)

Ellipse render with field-based coloring.
"""
function render_ellipse_field(smld, target::Image2DTarget,
                              strategy::EllipseRender,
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
        # Get ellipse parameters (radii and rotation)
        radius_x_nm, radius_y_nm, θ = get_ellipse_params(emitter, strategy)

        # Skip only invisible (major axis under 0.1 nm) or absurd ellipses; a
        # near-degenerate covariance draws as a line along its major axis.
        major_nm = max(radius_x_nm, radius_y_nm)
        _drawable_radius(strategy, major_nm) || continue

        _has_color(emitter, mapping.field, frame_offsets) || continue

        # Get color
        color = get_emitter_color(emitter, mapping; value_range=value_range,
                                  frame_offsets=frame_offsets, lut=lut)

        # Draw ellipse
        n_drawn[] += draw_ellipse_outline!(result, emitter, target, radius_x_nm, radius_y_nm, θ,
                                           color, strategy.line_width; scratch=scratch)
    end

    return result
end

"""
    render_ellipse_manual(smld, target, strategy, mapping::ManualColorMapping)

Ellipse render with single manual color.
"""
function render_ellipse_manual(smld, target::Image2DTarget,
                               strategy::EllipseRender,
                               mapping::ManualColorMapping;
                               n_drawn::Base.RefValue{Int}=Ref(0))
    result = zeros(RGB{Float64}, target.height, target.width)
    scratch = OutlineScratch(target.height, target.width)

    for emitter in smld.emitters
        radius_x_nm, radius_y_nm, θ = get_ellipse_params(emitter, strategy)

        # Skip only invisible (major axis under 0.1 nm) or absurd ellipses; a
        # near-degenerate covariance draws as a line along its major axis.
        major_nm = max(radius_x_nm, radius_y_nm)
        _drawable_radius(strategy, major_nm) || continue

        n_drawn[] += draw_ellipse_outline!(result, emitter, target, radius_x_nm, radius_y_nm, θ,
                                           mapping.color, strategy.line_width; scratch=scratch)
    end

    return result
end

"""
    render_ellipse_categorical(smld, target, strategy, mapping::CategoricalColorMapping)

Ellipse render with categorical coloring for cluster/ID visualization.
"""
function render_ellipse_categorical(smld, target::Image2DTarget,
                                    strategy::EllipseRender,
                                    mapping::CategoricalColorMapping;
                                    n_drawn::Base.RefValue{Int}=Ref(0))
    result = zeros(RGB{Float64}, target.height, target.width)
    scratch = OutlineScratch(target.height, target.width)

    # Build the palette once, not per emitter (see get_emitter_color).
    palette = categorical_palette(mapping.palette)
    frame_offsets = _field_offsets(smld, mapping.field)

    for emitter in smld.emitters
        radius_x_nm, radius_y_nm, θ = get_ellipse_params(emitter, strategy)

        # Skip only invisible (major axis under 0.1 nm) or absurd ellipses; a
        # near-degenerate covariance draws as a line along its major axis.
        major_nm = max(radius_x_nm, radius_y_nm)
        _drawable_radius(strategy, major_nm) || continue

        _has_color(emitter, mapping.field, frame_offsets) || continue

        # Get categorical color
        color = get_emitter_color(emitter, mapping; palette=palette,
                                  frame_offsets=frame_offsets)

        n_drawn[] += draw_ellipse_outline!(result, emitter, target, radius_x_nm, radius_y_nm, θ,
                                           color, strategy.line_width; scratch=scratch)
    end

    return result
end


function _is_drawable(emitter, strategy::EllipseRender)
    radius_x_nm, radius_y_nm, _ = get_ellipse_params(emitter, strategy)
    return _has_position(emitter) && _drawable_radius(strategy, max(radius_x_nm, radius_y_nm))
end

"""
    get_ellipse_params(emitter, strategy::EllipseRender)

Get ellipse parameters for an emitter based on strategy settings.

Returns (radius_x_nm, radius_y_nm, rotation_angle) where rotation is in radians:
the ellipse's first semi-axis `radius_x_nm` lies along angle θ from +x and the
second, `radius_y_nm`, perpendicular to it.

With localization precision, the outline is the covariance ellipse
`p' Σ⁻¹ p = radius_factor²` of `Σ = [σ_x² σ_xy; σ_xy σ_y²]`: the semi-axes are
`radius_factor·sqrt(λ)` for the eigenvalues λ of Σ and θ is the direction of the
larger eigenvalue's eigenvector. A covariance that is not positive definite
falls back to the axis-aligned ellipse of σ_x, σ_y, as the Gaussian render does.
"""
function get_ellipse_params(emitter, strategy::EllipseRender)
    if strategy.use_localization_precision
        # Covariance in nm² (σ_x, σ_y in μm; σ_xy in μm², absent in older emitter types)
        a = (Float64(emitter.σ_x) * 1000.0)^2
        c = (Float64(emitter.σ_y) * 1000.0)^2
        b = _get_sigma_xy(emitter) * 1e6

        if b == 0.0 || !(a * c - b^2 > 0)
            λ1, λ2, θ = a, c, 0.0
        else
            mean_ac = 0.5 * (a + c)
            r = hypot(0.5 * (a - c), b)
            λ1 = mean_ac + r
            λ2 = mean_ac - r
            θ = 0.5 * atan(2.0 * b, a - c)   # direction of λ1's eigenvector
        end
        radius_x_nm = sqrt(λ1) * strategy.radius_factor
        radius_y_nm = sqrt(max(λ2, 0.0)) * strategy.radius_factor
    else
        # Use fixed radii
        radius_x_nm = Float64(strategy.fixed_radius_x::Float64) * strategy.radius_factor
        radius_y_nm = Float64(strategy.fixed_radius_y::Float64) * strategy.radius_factor
        θ = 0.0
    end

    return (radius_x_nm, radius_y_nm, θ)
end

"""
    _get_sigma_xy(emitter)

Safely get σ_xy covariance from emitter, returning 0.0 if not present.
"""
function _get_sigma_xy(emitter)
    if hasproperty(emitter, :σ_xy)
        val = getproperty(emitter, :σ_xy)
        return val === nothing ? 0.0 : Float64(val)
    else
        return 0.0
    end
end

"""
    draw_ellipse_outline!(img::Matrix{RGB{Float64}}, emitter, target,
                         radius_x_nm, radius_y_nm, θ, color, line_width)

Draw an ellipse outline on RGB image.

The outline is sampled at most a pixel apart; [`draw_outline!`](@ref) turns the
samples into pixels. Returns whether any pixel was drawn.
"""
function draw_ellipse_outline!(img::Matrix{RGB{Float64}}, emitter,
                              target::Image2DTarget,
                              radius_x_nm::Float64, radius_y_nm::Float64,
                              θ::Float64, color::RGB{Float64},
                              line_width::Float64;
                              scratch::OutlineScratch=OutlineScratch(size(img)...))
    # Convert to pixel coordinates
    center_x, center_y = physical_to_pixel(emitter.x, emitter.y, target)
    radius_x_pix = radius_x_nm / target.pixel_size
    radius_y_pix = radius_y_nm / target.pixel_size

    # Precompute rotation
    cos_θ = cos(θ)
    sin_θ = sin(θ)

    # Number of sample points (adaptive to larger radius)
    max_radius = max(radius_x_pix, radius_y_pix)
    _outline_reaches(center_x, center_y, max_radius, line_width, target) || return false
    n_points = max(16, ceil(Int, 2π * max_radius))

    return draw_outline!(img, n_points, color, line_width, scratch) do t
        # Parametric ellipse, rotated by θ about its center
        x_local = radius_x_pix * cos(t)
        y_local = radius_y_pix * sin(t)
        (center_x + x_local * cos_θ - y_local * sin_θ,
         center_y + x_local * sin_θ + y_local * cos_θ)
    end
end

"""
    draw_ellipse_outline_grayscale!(img::Matrix{Float64}, emitter, target,
                                   radius_x_nm, radius_y_nm, θ, line_width)

Draw an ellipse outline on grayscale image.
"""
function draw_ellipse_outline_grayscale!(img::Matrix{Float64}, emitter,
                                        target::Image2DTarget,
                                        radius_x_nm::Float64, radius_y_nm::Float64,
                                        θ::Float64, line_width::Float64)
    center_x, center_y = physical_to_pixel(emitter.x, emitter.y, target)
    radius_x_pix = radius_x_nm / target.pixel_size
    radius_y_pix = radius_y_nm / target.pixel_size

    cos_θ = cos(θ)
    sin_θ = sin(θ)

    max_radius = max(radius_x_pix, radius_y_pix)
    n_points = max(16, ceil(Int, 2π * max_radius))

    for i in 1:n_points
        t = 2π * i / n_points

        x_local = radius_x_pix * cos(t)
        y_local = radius_y_pix * sin(t)

        x_rot = x_local * cos_θ - y_local * sin_θ
        y_rot = x_local * sin_θ + y_local * cos_θ

        x = center_x + x_rot
        y = center_y + y_rot

        draw_antialiased_point_grayscale!(img, x, y, line_width)
    end
end
