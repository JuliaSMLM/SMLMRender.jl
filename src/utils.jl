# Utility functions for SMLMRender.jl

using Statistics
using ColorSchemes
import FileIO  # For save_image function
import CairoMakie  # For export_colorbar function

# ============================================================================
# Frame offset computation for absolute_frame support
# ============================================================================

"""
    compute_frame_offsets(smld)

Compute cumulative frame offsets per dataset for absolute frame calculation.

When rendering multiple datasets where each dataset's `frame` starts at 1,
this computes offsets so `absolute_frame = frame + offset[dataset]` gives
a continuous frame number across all datasets.

Dataset `d` starts after `(d - 1) * smld.n_frames` frames (`n_frames` is the
length of one dataset), so frames and datasets without localizations still
count. If `smld` has no `n_frames`, or a localization's frame exceeds it, each
dataset is taken to end at its last localization instead, with a warning.

After `merge_smld(...; adjust_frames=true)` of single datasets the frames already
run on from one dataset to the next, so every offset is 0. If the merged inputs
held several datasets each and `adjust_datasets` was set too, their frames cannot be
placed exactly, which warns; so does a merge with fewer than 10 localizations in a dataset
if that leaves open whether its inputs held several. This goes by `smld.metadata`, which
describes the last merge only: after merging a merged set again, or renumbering the frames
alone of inputs whose several datasets already had numbers of their own, absolute frames
can be wrong.

Returns `Dict{Int, Int}` mapping `dataset_id => frame_offset`.

# Example
```julia
# Dataset 1: frames 1-100, Dataset 2: frames 1-50
offsets = compute_frame_offsets(smld)  # {1 => 0, 2 => 100}
# Emitter in dataset 2, frame 25 → absolute_frame = 25 + 100 = 125
```
"""
function compute_frame_offsets(smld)
    # Find max frame per dataset
    max_frames = Dict{Int, Int}()
    n_in = Dict{Int, Int}()
    for e in smld.emitters
        ds = e.dataset
        max_frames[ds] = max(get(max_frames, ds, 0), e.frame)
        n_in[ds] = get(n_in, ds, 0) + 1
    end

    datasets = sort(collect(keys(max_frames)))
    if _frames_renumbered(smld)
        # Datasets renumbered too, and one for each input: the metadata alone says so,
        # whatever a filter has left of them
        both = get(smld.metadata, "dataset_adjustment", false) === true
        both && hasproperty(smld, :n_datasets) && isequal(smld.n_datasets, smld.metadata["merged_from"]) &&
            return Dict{Int, Int}(ds => 0 for ds in datasets)
        min_frames = Dict{Int, Int}()
        for e in smld.emitters
            min_frames[e.dataset] = min(get(min_frames, e.dataset, typemax(Int)), e.frame)
        end
        if length(datasets) > 1 && all(k -> max_frames[datasets[k - 1]] < min_frames[datasets[k]], 2:length(datasets))
            # Two datasets of one input overlap, so with 10 localizations in each they come out
            # in this order once in 184756 times; with fewer it happens
            minimum(values(n_in)) < 10 &&
                @warn "absolute_frame: merge_smld renumbered the frames, and too few localizations are left to tell " *
                      "whether its inputs held one dataset each. If one held several, absolute frames are too small; " *
                      "merge with adjust_datasets=true alone instead"
            return Dict{Int, Int}(ds => 0 for ds in datasets)
        end
        # With the frames alone renumbered, each dataset runs over all n_frames frames, as below
        both && datasets != [1] &&
            @warn "absolute_frame: merge_smld renumbered the frames of inputs that hold several datasets, " *
              "so absolute frames are too large; merge with adjust_datasets=true alone instead"
    end
    n_frames = hasproperty(smld, :n_frames) ? Int(smld.n_frames) : 0
    if all(<=(n_frames), values(max_frames))
        return Dict{Int, Int}(ds => (ds - 1) * n_frames for ds in datasets)
    end

    # No usable dataset length: cumulative last frames (sorted by dataset id)
    # Dataset 1 alone starts at 0 either way.
    datasets == [1] ||
        @warn "absolute_frame: a localization is at frame $(maximum(values(max_frames))), beyond the " *
              "$n_frames frames per dataset in smld.n_frames; each dataset is taken to end at its last " *
              "localization instead"
    offsets = Dict{Int, Int}()
    cumulative = 0
    for ds in datasets
        offsets[ds] = cumulative
        cumulative += max_frames[ds]
    end
    return offsets
end

# Whether SMLMData's merge_smld moved each input's frames after the earlier inputs' frames.
# It says so for a list of one too, where it moved none.
_frames_renumbered(smld) = hasproperty(smld, :metadata) && smld.metadata isa AbstractDict &&
                           get(smld.metadata, "frame_adjustment", false) === true &&
                           !isequal(get(smld.metadata, "merged_from", 1), 1)

"""
    get_field_value(emitter, field::Symbol; frame_offsets=nothing)

Get field value from emitter, handling computed fields like `:absolute_frame`.

# Arguments
- `emitter`: Emitter object
- `field`: Field name (`:z`, `:photons`, `:frame`, `:absolute_frame`, etc.)
- `frame_offsets`: Required when `field === :absolute_frame`, from `compute_frame_offsets()`

# Example
```julia
offsets = compute_frame_offsets(smld)
abs_frame = get_field_value(emitter, :absolute_frame; frame_offsets=offsets)
photons = get_field_value(emitter, :photons)
```
"""
function get_field_value(emitter, field::Symbol; frame_offsets=nothing)
    if field === :absolute_frame
        if frame_offsets === nothing
            error(":absolute_frame requires frame_offsets to be precomputed via compute_frame_offsets()")
        end
        return emitter.frame + frame_offsets[emitter.dataset]
    else
        return getproperty(emitter, field)
    end
end

"""
    physical_to_pixel(x_phys, y_phys, target::Image2DTarget)

Convert physical coordinates (μm) to continuous pixel coordinates.

Returns (x_pixel, y_pixel) where (1.0, 1.0) is the center of the top-left pixel.
"""
function physical_to_pixel(x_phys::Real, y_phys::Real, target::Image2DTarget)
    # Convert μm to nm
    x_nm = x_phys * 1000
    y_nm = y_phys * 1000

    # Get range in nm
    x_min_nm = target.x_range[1] * 1000
    y_min_nm = target.y_range[1] * 1000

    # Pixel centers are at (i-0.5)*pixel_size offset from origin
    # So pixel 1 center is at 0.5*pixel_size
    # If x_nm = 0.5*pixel_size, we want x_pixel = 1.0
    x_pixel = (x_nm - x_min_nm) / target.pixel_size + 0.5
    y_pixel = (y_nm - y_min_nm) / target.pixel_size + 0.5

    return (x_pixel, y_pixel)
end

"""
    physical_to_pixel_index(x_phys, y_phys, target::Image2DTarget)

Convert physical coordinates (μm) to integer pixel indices.

Returns (i, j), row first, where valid indices are in [1, height] × [1, width].
SMLMData's method, which takes a pixel size in place of the target, returns
(column, row). A pixel
includes its left and top edges; the last pixel of a row or column also includes
the image's right or bottom edge. A coordinate within its own rounding of an edge
(4 units in the last place of its number type) counts as on it.
"""
function physical_to_pixel_index(x_phys::Real, y_phys::Real, target::Image2DTarget)
    return (_pixel_index(y_phys, target.y_range[1], target.pixel_size, target.height),
            _pixel_index(x_phys, target.x_range[1], target.pixel_size, target.width))
end

# Index of the pixel holding `coord` (μm) on an axis of n pixels of `ps` nm that
# starts at `lo` (μm). Pixel k spans [k - 1, k) in units of pixels from the start;
# pixel n, the last, is closed. Rounding to the nearest pixel center instead would
# send edges alternately left and right (halves round to even).
function _pixel_index(coord::Real, lo::Float64, ps::Float64, n::Int)
    p = (Float64(coord) - lo) * 1000 / ps
    T = float(typeof(coord))
    tol = 4 * Float64(eps(T(max(abs(coord), abs(lo))))) * 1000 / ps + 4 * eps(p)
    edge = round(p)
    abs(p - edge) <= tol && (p = edge)
    p == n && return n
    return floor(Int, clamp(p, -1e15, 1e15)) + 1   # far outside stays outside
end

"""
    in_bounds(i, j, target::Image2DTarget)

Check if pixel indices (i, j) are within image bounds.
"""
function in_bounds(i::Int, j::Int, target::Image2DTarget)
    return 1 <= i <= target.height && 1 <= j <= target.width
end

_has_position(emitter) = isfinite(emitter.x) && isfinite(emitter.y)

"""
    create_target_from_smld(smld; pixel_size=nothing, zoom=nothing, roi=nothing, margin=0.05,
                            strategy=nothing)

Create an Image2DTarget for rendering.

When `zoom` is specified with camera data, renders the camera FOV with each
camera pixel subdivided `zoom` times (output pixel = camera pixel / zoom). When
`pixel_size` is specified, uses data bounds with margin.

# Arguments
- `smld`: SMLD dataset (must have .emitters field)
- `pixel_size`: Pixel size in nm (uses data bounds + margin)
- `zoom`: Zoom factor, positive, used at its Float64 value (a Float32 `1.1f0` is
  1.1000000238…). A whole-number zoom renders exactly the camera FOV with
  camera_pixels × zoom output pixels. A fractional zoom rounds each dimension up,
  so the image covers the FOV and extends past it by less than one output pixel;
  the target's ranges give the extent. Needs square camera pixels
  (`ArgumentError` otherwise); when Float32 edges round the x and y spacings
  slightly differently, the axis with the smaller spacing extends past its field
  by the difference.
- `roi`: Camera pixel ROI as `(x_range, y_range)`. Use `:` for full range.
  Example: `roi=(430:860, 1:256)` or `roi=(430:860, :)` for full y.
  Only used with `zoom` mode.
- `margin`: Fractional margin for data bounds mode (default: 5%)
- `strategy`: In data bounds mode, count data narrower than a localization as this
  `RenderingStrategy` draws it (6 times the median uncertainty) as that wide, so that one
  localization is shown whole. `render` passes its own; with `nothing` (default) data count
  as at least one pixel wide.

Either `pixel_size` or `zoom` must be specified.
"""
function create_target_from_smld(smld; pixel_size=nothing, zoom=nothing, roi=nothing, margin=0.05,
                                 strategy::Union{RenderingStrategy, Nothing}=nothing)
    @assert pixel_size !== nothing || zoom !== nothing "Must specify either pixel_size or zoom"

    # Mode 1: zoom specified - use the camera FOV (or ROI subset)
    if zoom !== nothing
        @assert hasfield(typeof(smld), :camera) "zoom requires smld.camera"

        camera = smld.camera
        check_square_camera_pixels(camera)

        # Determine pixel ranges (handle roi parameter)
        n_camera_px_x = length(camera.pixel_edges_x) - 1
        n_camera_px_y = length(camera.pixel_edges_y) - 1

        if roi === nothing
            # Full camera FOV
            x_range = 1:n_camera_px_x
            y_range = 1:n_camera_px_y
        else
            # ROI specified - handle Colon for full range
            length(roi) == 2 || throw(ArgumentError("roi must be (x_range, y_range), got $roi"))
            x_range = _roi_pixels(roi[1], n_camera_px_x, "x")
            y_range = _roi_pixels(roi[2], n_camera_px_y, "y")
        end

        # Get physical bounds from camera pixel edges
        # pixel_edges_x[i] is the left edge of pixel i, pixel_edges_x[i+1] is right edge
        x_min = camera.pixel_edges_x[first(x_range)]
        x_max = camera.pixel_edges_x[last(x_range) + 1]
        y_min = camera.pixel_edges_y[first(y_range)]
        y_max = camera.pixel_edges_y[last(y_range) + 1]

        # One zoom arithmetic for every entry point: zoom is used at its Float64
        # value (RenderConfig stores it so), whatever type it was passed in.
        z = Float64(zoom)
        (isfinite(z) && z > 0) || throw(ArgumentError("zoom must be positive and finite, got $zoom"))

        x_ext = Float64(x_max) - Float64(x_min)
        y_ext = Float64(y_max) - Float64(y_min)
        width, height, ps_um = _zoom_grid(length(x_range), length(y_range), x_ext, y_ext, z)
        pixel_size = ps_um * 1000
        x_max = x_min + width * ps_um
        y_max = y_min + height * ps_um

    # Mode 2: pixel_size specified - use data bounds + margin
    else
        # A localization without a finite position has no place in the frame
        placed = [e for e in smld.emitters if _has_position(e)]
        x_coords = [e.x for e in placed]
        y_coords = [e.y for e in placed]

        if isempty(x_coords)
            # No localizations → no data bounds. Center a minimal blank image at
            # the origin so render() returns a valid (blank) image instead of
            # crashing on `extrema` of an empty collection.
            x_min = x_max = y_min = y_max = 0.0
        else
            x_min, x_max = extrema(x_coords)
            y_min, y_max = extrema(y_coords)
        end

        # Floor each span at one pixel so empty / single / coincident data still
        # yields a positive-size image with a valid (min < max) range instead of
        # a zero-dimension AssertionError, and at the span a localization is drawn
        # over, so that a single outline is not outside its own image. The median:
        # a failed fit does not enlarge the image. For wider data this is a no-op
        # and the bounds below reproduce the original margin computation.
        drawn = strategy === nothing ? empty(placed) : [e for e in placed if _has_drawable_size(e, strategy)]
        least_um = isempty(drawn) ? 0.0 : median(_drawn_span(e, strategy) for e in drawn) / 1000
        x_span = max(x_max - x_min, pixel_size / 1000, least_um)
        y_span = max(y_max - y_min, pixel_size / 1000, least_um)

        # Bounds centered on the data, expanded by the fractional margin.
        x_mid = (x_min + x_max) / 2
        y_mid = (y_min + y_max) / 2
        x_min = x_mid - x_span * (0.5 + margin)
        x_max = x_mid + x_span * (0.5 + margin)
        y_min = y_mid - y_span * (0.5 + margin)
        y_max = y_mid + y_span * (0.5 + margin)
        # The middle rounds, which could put an outermost localization outside the frame
        if margin >= 0 && !isempty(x_coords)
            x_min, x_max = min(x_min, minimum(x_coords)), max(x_max, maximum(x_coords))
            y_min, y_max = min(y_min, minimum(y_coords)), max(y_max, maximum(y_coords))
        end

        # Calculate image dimensions
        width = max(1, ceil(Int, (x_max - x_min) * 1000 / pixel_size))
        height = max(1, ceil(Int, (y_max - y_min) * 1000 / pixel_size))
        # The ranges are the image's extent, a whole number of pixels
        x_max = x_min + width * Float64(pixel_size) / 1000
        y_max = y_min + height * Float64(pixel_size) / 1000
    end

    return Image2DTarget(width, height, pixel_size, (x_min, x_max), (y_min, y_max))
end

# Camera pixels of one axis of a region: all of them, one, or a run without gaps. An
# image cannot skip pixels, so a stepped range would come out at the wrong pixel size.
_roi_pixels(::Colon, n::Int, axis) = 1:n
_roi_pixels(p::Integer, n::Int, axis) = _roi_pixels(p:p, n, axis)
function _roi_pixels(r, n::Int, axis)
    (all(p -> p isa Integer, r) && !isempty(r) && collect(r) == first(r):last(r)) ||
        throw(ArgumentError("roi: the $axis range must be consecutive camera pixels such as 10:20, or :, got $r"))
    1 <= first(r) && last(r) <= n ||
        throw(ArgumentError("roi: the $axis range $r is not within the camera's pixels 1:$n"))
    return r
end

"""
    get_camera_pixel_size(camera)

Camera pixel size in nm, as `Float64`: the mean x spacing over the whole field.
The mean, not the first spacing, so that Float32 rounding of edges far from the
origin does not carry into a grid built from it.
"""
function get_camera_pixel_size(camera)
    ex = camera.pixel_edges_x
    length(ex) >= 2 || error("Cannot determine pixel size from camera")
    return (Float64(ex[end]) - Float64(ex[1])) / (length(ex) - 1) * 1000  # μm to nm
end

"""
    check_square_camera_pixels(camera)

Throw an `ArgumentError` unless the camera's x and y pixel sizes agree. Zoom mode
subdivides camera pixels into square output pixels, so a rectangular-pixel camera
would have y scaled by the x size and part of its field cut off. The sizes are
compared as mean spacings over the whole field, to 1e-4 plus the rounding of the
stored edges (one unit in the last place of an axis's largest edge, over its
pixel count), so a square Float32 camera far from the origin always passes.
"""
function check_square_camera_pixels(camera)
    ex, ey = camera.pixel_edges_x, camera.pixel_edges_y
    (length(ex) >= 2 && length(ey) >= 2) || error("Cannot determine pixel size from camera")
    dx, dy, square = _mean_spacings(ex, ey)
    square && return nothing
    throw(ArgumentError("zoom mode needs square camera pixels, but this camera's " *
                        "pixels are $(dx) nm in x and $(dy) nm in y; render with " *
                        "pixel_size= or an explicit target instead"))
end

# Mean x and y spacings of two edge vectors (μm in, nm out), and whether they
# agree to 1e-4 plus the rounding of the stored edges: one unit in the last
# place of an axis's largest edge, in the edges' own type, over its pixel count.
function _mean_spacings(ex, ey)
    nx, ny = length(ex) - 1, length(ey) - 1
    dx = (Float64(ex[end]) - Float64(ex[1])) / nx * 1000
    dy = (Float64(ey[end]) - Float64(ey[1])) / ny * 1000
    rounding = 1000 * (_edge_ulp(ex) / nx + _edge_ulp(ey) / ny)
    return dx, dy, abs(dx - dy) <= 1e-4 * max(dx, dy) + rounding
end

# Zoom-mode grid for an ROI of nx × ny camera pixels spanning x_ext × y_ext μm at
# zoom z: (width, height, output pixel in μm).
#
# - An axis whose nz = n·z is whole, to floating-point rounding (64 ulp), gets
#   exactly nz pixels; any other axis is fractional and rounds up.
# - The output pixel is the camera pixel over zoom, the camera pixel being the
#   larger mean spacing of x and y (Float32 edges far from the origin round each
#   axis's extent differently), and never less than an axis's extent over its
#   pixel count, so the grid always covers the field. Only floating-point
#   rounding of a whole axis can raise it above the camera pixel over zoom.
# - A fractional axis then gets the fewest pixels that cover its extent at that
#   pixel, so it extends past its field by less than one output pixel. A whole
#   axis extends past its field only by the difference of the x and y spacings.
function _zoom_grid(nx::Int, ny::Int, x_ext::Float64, y_ext::Float64, z::Float64)
    whole(nz) = abs(nz - round(nz)) <= 64 * eps(max(nz, 1.0))
    npix(nz) = max(1, whole(nz) ? round(Int, nz) : ceil(Int, nz))
    nzx, nzy = nx * z, ny * z
    width, height = npix(nzx), npix(nzy)
    ps = max(max(x_ext / nx, y_ext / ny) / z, x_ext / width, y_ext / height)
    whole(nzx) || (width = _covering_pixels(x_ext, ps))
    whole(nzy) || (height = _covering_pixels(y_ext, ps))
    return width, height, ps
end

# The fewest pixels of size ps whose span reaches ext, checked exactly.
function _covering_pixels(ext::Float64, ps::Float64)
    c = max(1, ceil(Int, ext / ps))
    c * ps < ext && (c += 1)
    while c > 1 && (c - 1) * ps >= ext
        c -= 1
    end
    return c
end

# One unit in the last place, in the edges' own number type, of the largest
# edge magnitude (the edges are monotonic, so it sits at an end).
_edge_ulp(e) = Float64(eps(float(max(abs(first(e)), abs(last(e))))))

"""
    calculate_field_range(smld, field::Symbol, clip_percentiles; frame_offsets=nothing)

Calculate range of field values, optionally with percentile clipping.

# Arguments
- `smld`: SMLD dataset
- `field`: Field name (`:z`, `:photons`, `:absolute_frame`, etc.)
- `clip_percentiles`: Tuple `(low, high)` for percentile clipping, or `nothing`
- `frame_offsets`: Required when `field === :absolute_frame`

Returns `(min_val, max_val)` as `Float64`, whatever the field's own number type;
`(0.0, 1.0)` without localizations. If both percentiles are the same value and the field
varies (fewer than 1% of the localizations differ, say), the range is the lowest to the
highest value, with a warning: one color would hide those that differ.
"""
function calculate_field_range(smld, field::Symbol, clip_percentiles; frame_offsets=nothing)
    # Precompute frame offsets if needed and not provided
    if field === :absolute_frame && frame_offsets === nothing
        frame_offsets = compute_frame_offsets(smld)
    end

    # No localizations → no field values to reduce over. Return a default unit
    # range so downstream colormap normalization stays valid (image is blank).
    isempty(smld.emitters) && return (0.0, 1.0)

    values = [get_field_value(e, field; frame_offsets=frame_offsets) for e in smld.emitters]

    # Integer fields (frame, id) and Float32 fits reduce in their own type;
    # every caller works in Float64.
    all_values = Float64.(extrema(values))
    clip_percentiles === nothing && return all_values
    low, high = clip_percentiles
    clipped = (Float64(quantile(values, low)), Float64(quantile(values, high)))
    if _one_value(clipped...) && !_one_value(all_values...)
        @warn "The $clip_percentiles percentiles of :$field are both $(clipped[1]), so the colors span all its values, " *
              "$(all_values[1]) to $(all_values[2]); field_range sets another range"
        return all_values
    end
    return clipped
end

"""
    clip_at_percentile(img::Matrix{T}, percentile::Real) where T<:Real

Clip image values at specified percentile of NON-ZERO pixels.

For sparse SMLM data, most pixels are zero/background. Computing percentiles
on all pixels would give misleading results. This function computes the
percentile only on pixels with signal (value > 0).

Returns the clipping value used.
"""
function clip_at_percentile(img::Matrix{T}, percentile::Real) where T<:Real
    if percentile >= 1.0
        return maximum(img)
    end

    # Count non-zero pixels and collect them without allocating via filter(vec(...))
    n_nonzero = 0
    @inbounds for v in img
        n_nonzero += (v > 0)
    end
    if n_nonzero == 0
        return zero(T)
    end

    # Collect non-zero values into pre-sized buffer
    nonzero = Vector{T}(undef, n_nonzero)
    idx = 0
    @inbounds for v in img
        if v > 0
            idx += 1
            nonzero[idx] = v
        end
    end

    clip_val = quantile(nonzero, percentile)
    @inbounds for i in eachindex(img)
        img[i] = min(img[i], clip_val)
    end
    return clip_val
end

"""
    clip_and_scale!(intensity::Matrix{Float64}, percentile::Real)

Clip at `percentile` of the non-zero pixels and divide by the clip value, in
place: the brightness of a color. Zero intensity stays 0 and everything above it
stays above 0. (A min-max scale would draw the dimmest localizations black
whenever no pixel of the image is empty.)
"""
function clip_and_scale!(intensity::Matrix{Float64}, percentile::Real)
    clip_val = clip_at_percentile(intensity, percentile)
    clip_val > 0 && (intensity ./= clip_val)
    return intensity
end

"""
    normalize_to_01(img::Matrix{T}) where T<:Real

Normalize image to [0, 1] range based on current min/max.
"""
function normalize_to_01(img::Matrix{T}) where T<:Real
    min_val = minimum(img)
    max_val = maximum(img)

    if max_val ≈ min_val
        # Uniform image: all-zero (no signal, e.g. empty input) stays blank;
        # uniform non-zero signal maps to mid-level so it stays visible.
        return fill(iszero(max_val) ? zero(T) : T(0.5), size(img))
    end

    # Divide rather than multiply by the reciprocal: a positive range below
    # floatmin (tail-only Gaussian intensities) has an infinite reciprocal
    span = max_val - min_val
    result = similar(img)
    @inbounds for i in eachindex(img)
        result[i] = (img[i] - min_val) / span
    end
    return result
end

"""
    estimate_memory_usage(n_localizations, width, height, strategy)

About how much memory in bytes a render of `width` by `height` pixels holds at once, the
image included, in the color mode that needs most. A scale bar and a saved file take one more copy of the
image each (24 bytes per pixel).
"""
function estimate_memory_usage(n_localizations::Int, width::Int, height::Int,
                               strategy::RenderingStrategy)
    # The image is 24 bytes per pixel (RGB{Float64}). Outlines need one more value per
    # pixel; the others up to four sums, the brightness, and for its percentile the lit
    # pixels, a copy to sort and the sort's working space. A color range by percentiles
    # holds the same three for the localizations' values.
    values = strategy isa Union{CircleRender, EllipseRender} ? 1 : 8
    return width * height * (24 + 8 * values) + 24 * n_localizations
end

"""
    gaussian_2d(x, y, center_x, center_y, sigma_x, sigma_y, normalization)

Evaluate 2D Gaussian at point (x, y).

# Arguments
- `x, y`: Evaluation point
- `center_x, center_y`: Gaussian center
- `sigma_x, sigma_y`: Standard deviations
- `normalization`: :integral (sum to 1) or :maximum (peak to 1)
"""
function gaussian_2d(x::Real, y::Real, center_x::Real, center_y::Real,
                    sigma_x::Real, sigma_y::Real, normalization::Symbol)
    dx = x - center_x
    dy = y - center_y

    # Precompute for efficiency
    inv_2sigma_x2 = 1.0 / (2.0 * sigma_x^2)
    inv_2sigma_y2 = 1.0 / (2.0 * sigma_y^2)

    exponent = -(dx^2 * inv_2sigma_x2 + dy^2 * inv_2sigma_y2)
    value = exp(exponent)

    if normalization == :integral
        # Normalize so integral = 1
        # Integral of 2D Gaussian = 2π σ_x σ_y
        norm_factor = 1.0 / (2π * sigma_x * sigma_y)
        return value * norm_factor
    else  # :maximum
        # Peak value = 1
        return value
    end
end

"""
    OutlineScratch(height, width)

Working space for [`draw_outline!`](@ref), reused for every outline of one image:
the current outline's weight per pixel (all zero between outlines) and the linear
indices of the pixels it touched.
"""
struct OutlineScratch
    weight::Matrix{Float64}
    touched::Vector{Int}
end
OutlineScratch(height::Int, width::Int) = OutlineScratch(zeros(Float64, height, width), Int[])

# Raise pixel (i, j)'s weight in the current outline to at least v.
@inline function _mark!(s::OutlineScratch, i::Int, j::Int, v::Float64)
    checkbounds(Bool, s.weight, i, j) || return nothing
    idx = LinearIndices(s.weight)[i, j]
    @inbounds old = s.weight[idx]
    if v > old
        old == 0.0 && push!(s.touched, idx)
        @inbounds s.weight[idx] = v
    end
    return nothing
end

# Whether an outline centered at pixel (x, y), at most `radius` pixels from there,
# can touch the image.
_outline_reaches(x, y, radius, line_width, target::Image2DTarget) =
    (m = radius + line_width + 2; -m <= x <= target.width + m && -m <= y <= target.height + m)

"""
    draw_outline!(point, img, n_points, color, line_width, scratch) -> Bool

Add one closed outline to `img`. `point(t)` gives the outline's pixel coordinates
`(x, y)` at parameter `t ∈ (0, 2π]`; `n_points` samples must lie at most one pixel
apart. Returns whether any pixel of the image was drawn.

An outline adds its color to a pixel once, however many samples fall in it, so a
single outline shows exactly `color`; separate outlines add where they cross.

Up to a `line_width` of 1, the pixel nearest the outline gets that weight and its
neighbors a faint fringe. Above 1, every pixel within half the width of the
outline is drawn, with a one-pixel soft edge.
"""
function draw_outline!(point::F, img::Matrix{RGB{Float64}}, n_points::Int,
                       color::RGB{Float64}, line_width::Float64,
                       scratch::OutlineScratch) where {F}
    reach = line_width / 2 + 0.5
    # A wide line is a union of discs. Closer steps keep its edge smooth, the more so
    # the thinner it is.
    n = line_width <= 1 ? n_points : line_width < 2 ? 4 * n_points : 2 * n_points
    for k in 1:n
        x, y = point(2π * k / n)

        if line_width > 1
            for j in ceil(Int, x - reach):floor(Int, x + reach),
                i in ceil(Int, y - reach):floor(Int, y + reach)
                _mark!(scratch, i, j, clamp(reach - hypot(j - x, i - y), 0.0, 1.0))
            end
        else
            i0 = round(Int, y)
            j0 = round(Int, x)
            _mark!(scratch, i0, j0, line_width)

            # Fringe on the neighbor the sample leans toward
            fx = x - j0
            fy = y - i0
            abs(fx) > 0.1 && _mark!(scratch, i0, j0 + (fx > 0 ? 1 : -1), 0.3 * line_width * abs(fx))
            abs(fy) > 0.1 && _mark!(scratch, i0 + (fy > 0 ? 1 : -1), j0, 0.3 * line_width * abs(fy))
        end
    end

    drawn = !isempty(scratch.touched)
    @inbounds for idx in scratch.touched
        img[idx] += color * scratch.weight[idx]
        scratch.weight[idx] = 0.0
    end
    empty!(scratch.touched)
    return drawn
end

"""
    compose(images::Matrix{RGB{Float64}}...; blend=:additive)
    compose(images::Vector{Matrix{RGB{Float64}}}; blend=:additive)

Composite pre-rendered images into a single image.

Useful when layers are rendered with different strategies (e.g., Gaussian
background + Circle overlay) and need to be combined. The images are combined pixel by
pixel, whatever area each shows, so render all of them onto one `target`.

# Blend modes
- `:additive` — sum all layers, clamp to [0,1] (default)
- `:replace` — later layers overwrite earlier ones where non-black.
  Suited to outline renders (CircleRender, EllipseRender). An outline's faint
  edge pixels overwrite too, so on a bright background it gets a dark rim;
  `:additive` gives none. The result is clamped to [0,1] too.

# Examples
```julia
# Gaussian locs as background, BaGoL circles on top, on one target
target = create_target_from_smld(locs, zoom=20)
(bg, _) = render(locs, strategy=GaussianRender(), color=:gray, target=target)
(fg, _) = render(bagol, strategy=CircleRender(), color=:red, target=target)
combined = compose(bg, fg, blend=:replace)
```
"""
function compose(images::Matrix{RGB{Float64}}...; blend::Symbol=:additive)
    return compose(collect(images); blend=blend)
end

function compose(images::Vector{Matrix{RGB{Float64}}}; blend::Symbol=:additive)
    @assert !isempty(images) "Must provide at least one image"
    @assert blend in (:additive, :replace) "blend must be :additive or :replace"

    sz = size(images[1])
    for img in images
        @assert size(img) == sz "All images must have the same dimensions"
    end

    combined = zeros(RGB{Float64}, sz)

    if blend == :additive
        for img in images
            combined .+= img
        end
    else  # :replace
        for img in images
            @inbounds for i in eachindex(combined)
                px = img[i]
                if px.r > 0 || px.g > 0 || px.b > 0
                    combined[i] = px
                end
            end
        end
    end

    # Clamp to [0, 1]
    @inbounds for i in eachindex(combined)
        px = combined[i]
        combined[i] = RGB(clamp(px.r, 0.0, 1.0),
                          clamp(px.g, 0.0, 1.0),
                          clamp(px.b, 0.0, 1.0))
    end

    return combined
end

"""
    _supports_embedded_scale(filename) -> Bool

Whether `filename`'s format can carry a physical scale we know how to write.
Only PNG can: the scale rides in its `pHYs` chunk.
"""
_supports_embedded_scale(filename::String) = lowercase(splitext(filename)[2]) == ".png"

"""
    _scale_to_dpi(pixel_size_nm) -> dpi, or `nothing` if unrepresentable

Convert a pixel size in nanometers to the dots-per-inch value that `PNGFiles`
stores in the PNG `pHYs` chunk as pixels-per-meter.

A scalar gives isotropic scale; a `(x, y)` tuple gives independent axis scales
(`pHYs` carries x and y separately, which is what an anisotropic xz/yz
projection needs).

`pHYs` holds pixels-per-meter in a `UInt32`, so scales outside that field's
range cannot be written. Returns `nothing` for those rather than handing
`PNGFiles` a value it will fail to convert — an unwritable scale must not cost
the caller the image.
"""
function _scale_to_dpi(pixel_size_nm::Real)
    @assert pixel_size_nm > 0 && isfinite(pixel_size_nm) "pixel_size_nm must be positive and finite, got $pixel_size_nm"
    # nm/px -> px/m is 1e9 / nm; dpi is px/m * 0.0254
    ppu = round(1e9 / pixel_size_nm)
    # Below 1 the field would round to zero, which reads back as an infinite
    # scale; above typemax it does not fit at all.
    (ppu < 1 || ppu > typemax(UInt32)) && return nothing
    return 0.0254 * (1e9 / pixel_size_nm)
end

function _scale_to_dpi(pixel_size_nm::Tuple{<:Real,<:Real})
    dpi_x = _scale_to_dpi(pixel_size_nm[1])
    dpi_y = _scale_to_dpi(pixel_size_nm[2])
    (dpi_x === nothing || dpi_y === nothing) && return nothing
    return (dpi_x, dpi_y)
end

"""
    save_image(filename::String, img::Matrix{RGB}; pixel_size_nm=nothing)

Save rendered image directly to file.

Supports PNG, TIFF, and other formats via FileIO/ImageIO, at 8 bits per color channel
(TIFF: 16 bits, EXR: 16-bit floats).
JPEG smears the color of single bright pixels; use PNG for sparse images.
The image is saved with proper orientation for SMLM visualization.

# Arguments
- `filename`: Output file path (extension determines format)
- `img`: RGB image matrix from render()

# Keyword Arguments
- `pixel_size_nm`: Physical scale in nm per pixel, embedded in the PNG `pHYs`
  chunk so the saved file carries its own scale and a consumer can recover
  nm-per-pixel from the image alone. Pass a scalar for isotropic data, or
  `(x, y)` for independent axis scales. `nothing` (default) writes no scale.

  `pHYs` is a **PNG-only** field. Other formats accept no scale kwarg at all, so
  a non-PNG target warns and saves without scale rather than failing the write.

  It stores pixels-per-meter in a `UInt32`, so scales it cannot represent — finer
  than ~0.233 nm/px, or coarser than 1e9 nm/px — warn and save without scale
  rather than costing you the image.

!!! note "This repurposes the print-resolution field"
    `pHYs` is nominally an image's print resolution, and that is how LaTeX, Word
    and browsers read it. Microscopy scales map to enormous DPI — 10 nm/px is
    2.54e6 DPI — so a PNG saved with a scale reports a near-zero natural print
    size. Set an explicit width when placing these in documents
    (`\\includegraphics[width=...]`) rather than relying on natural sizing.

    This is deliberate: `pHYs` is the only standard PNG field for physical
    scale, and carrying nm-per-pixel is worth more here than a meaningful print
    size.

# Example
```julia
(img, info) = render(smld, zoom=10)
save_image("output.png", img; pixel_size_nm=info.pixel_size_nm)
```
"""
function save_image(filename::String, img::AbstractMatrix{<:Colorant};
                    pixel_size_nm::Union{Nothing,Real,Tuple{<:Real,<:Real}} = nothing)
    # Clamp RGB values to [0,1] to avoid overflow errors
    # TODO: Fix this in rendering functions instead
    img_clamped = map(img) do pixel
        c = RGB{Float64}(pixel)
        RGB(clamp(c.r, 0.0, 1.0),
            clamp(c.g, 0.0, 1.0),
            clamp(c.b, 0.0, 1.0))
    end

    # TIFF would keep the 64-bit floats, which common programs cannot open; 16 bits keep
    # faint images. PNG and JPEG hold 8 bits, and WebP takes no more. EXR is for floats.
    ext = splitext(filename)[2]
    if lowercase(ext) in (".tif", ".tiff")
        img_clamped = RGB{Colors.N0f16}.(img_clamped)
    elseif lowercase(ext) != ".exr"
        img_clamped = RGB{Colors.N0f8}.(img_clamped)
    end

    # FileIO knows extensions in lower case only
    file = filename
    if ext != lowercase(ext)
        format = FileIO.formatname(FileIO.query("image" * lowercase(ext); checkfile=false))
        file = FileIO.File{FileIO.DataFormat{format}}(filename)
    end

    # Physical scale rides in the PNG pHYs chunk. Only PNG accepts the `dpi`
    # kwarg — TIFF/JPEG throw a MethodError on it — so gate on the extension.
    # Every branch below still writes the image: a scale we cannot record must
    # not cost the caller their render.
    if pixel_size_nm === nothing
        FileIO.save(file, img_clamped)
    elseif !_supports_embedded_scale(filename)
        @warn "Physical scale is embedded via the PNG pHYs chunk; \
               $(splitext(filename)[2]) carries no scale." filename
        FileIO.save(file, img_clamped)
    else
        dpi = _scale_to_dpi(pixel_size_nm)
        if dpi === nothing
            @warn "pixel_size_nm=$(pixel_size_nm) is outside the range the PNG pHYs \
                   chunk can represent (pixels-per-meter must fit a UInt32); \
                   saving without scale." filename
            FileIO.save(file, img_clamped)
        else
            FileIO.save(file, img_clamped; dpi=dpi)
        end
    end

    return nothing
end

"""
    export_colorbar(colormap::Symbol, value_range::Tuple, label::String, filename::String; kwargs...)
    export_colorbar(result::RenderResult2D, filename::String; kwargs...)

Export a colorbar legend showing the field value to color mapping.

# Arguments
- `colormap`, `value_range`, `label`: the colormap of the render, its
  `info.field_range`, and the text beside the bar. Not for a categorical render:
  its colors go by id, not along a range
- OR `result::RenderResult2D` (deprecated type): a field-colored render's result
- `filename`: Output file path

# Keyword Arguments
- `orientation::Symbol`: :vertical (default) or :horizontal
- `size::Tuple{Int,Int}`: (width, height) of the figure in Makie units, default
  (80, 400), or (400, 80) for a horizontal bar; a PNG has two pixels per unit. A figure too small to show the bar
  beside its tick labels is enlarged.
- `fontsize::Int`: Label font size, default 14
- `tickfontsize::Int`: Tick label font size, default 12

If both ends of `value_range` are equal (every localization has the same value),
the bar spans a small range around that value, which sits at the middle color, as
in the render.

# Examples
```julia
(img, info) = render(smld, color_by=:z, colormap=:turbo, zoom=20)
export_colorbar(:turbo, info.field_range, "Z-depth (μm)", "colorbar.png")
```
"""
function export_colorbar(result::RenderResult2D, filename::String; kwargs...)
    options = result.options
    if options.color_by === nothing || options.categorical
        error("Colorbar export only supported for field-based coloring (use color_by=...)")
    end

    value_range = result.field_value_range
    if value_range === nothing
        error("No field value range available in result")
    end

    colormap = something(options.colormap, DEFAULT_FIELD_COLORMAP)
    return export_colorbar(colormap, value_range, string(options.color_by), filename; kwargs...)
end

function export_colorbar(colormap::Symbol, value_range::Tuple{Real, Real},
                        label::String, filename::String;
                        orientation::Symbol = :vertical,
                        size::Tuple{Int,Int} = orientation == :horizontal ? (400, 80) : (80, 400),
                        fontsize::Int = 14,
                        tickfontsize::Int = 12)
    # The render's own colors: Makie has other colors under some of the same names
    colors = get_colormap_lut(colormap)

    lo, hi = Float64(value_range[1]), Float64(value_range[2])
    if _one_value(lo, hi)
        pad = lo == 0 ? 0.5 : 0.1 * abs(lo)
        lo, hi = lo - pad, hi + pad
    end
    values = range(lo, hi, length=100)
    # Makie colors in Float32, where a small range of large values is one number
    shades = range(0, 1, length=100)

    # Room around the axis for half a tick label
    margin = 8
    fig = CairoMakie.Figure(size=size, backgroundcolor=:white, figure_padding=margin)

    if orientation == :vertical
        ax = CairoMakie.Axis(fig[1, 1],
            ylabel = label,
            ylabelsize = fontsize,
            yticklabelsize = tickfontsize
        )
        CairoMakie.heatmap!(ax, [0, 1], values, reshape(shades, 1, :), colormap=colors)
        CairoMakie.hidedecorations!(ax, label=false, ticklabels=false, ticks=false)
        CairoMakie.hidexdecorations!(ax)
    else
        ax = CairoMakie.Axis(fig[1, 1],
            xlabel = label,
            xlabelsize = fontsize,
            xticklabelsize = tickfontsize
        )
        CairoMakie.heatmap!(ax, values, [0, 1], reshape(shades, :, 1), colormap=colors)
        CairoMakie.hidedecorations!(ax, label=false, ticklabels=false, ticks=false)
        CairoMakie.hideydecorations!(ax)
    end

    # The labels take their room first; without enough left the bar would shrink
    # to a line, so enlarge the figure to keep it MIN_COLORBAR_THICKNESS thick.
    CairoMakie.Makie.update_state_before_display!(fig)
    protrusions = ax.layoutobservables.protrusions[]
    if orientation == :vertical
        needed = ceil(Int, protrusions.left + protrusions.right + 2margin + MIN_COLORBAR_THICKNESS)
        size[1] < needed && CairoMakie.resize!(fig, needed, size[2])
    else
        needed = ceil(Int, protrusions.bottom + protrusions.top + 2margin + MIN_COLORBAR_THICKNESS)
        size[2] < needed && CairoMakie.resize!(fig, size[1], needed)
    end

    CairoMakie.save(filename, fig)

    return nothing
end

# Thinnest bar export_colorbar draws, in Makie units
const MIN_COLORBAR_THICKNESS = 16
