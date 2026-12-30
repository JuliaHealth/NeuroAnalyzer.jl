# extrapolation of topographical maps (plot_topo()), as in MNE-Python (plot_topomap(...;
# extrapolate)): extra points beyond the channels, with the mean value of their neighbouring
# channels (Delaunay triangulation), are added before the interpolation; the map is clipped to
# the head circle (:head, :box) or to the convex hull of the channels, extended by the median
# distance between neighbouring channels (:local)
const _TOPO_EXTRAPOLATE = [:local, :head, :box]

# point inside a polygon (vertices in order, not closed); ray casting
function _in_polygon(px::Real, py::Real, poly::Vector{Tuple{Float64, Float64}})::Bool
    inside = false
    n = length(poly)
    j = n
    for i = 1:n
        xi, yi = poly[i]
        xj, yj = poly[j]
        if (yi > py) != (yj > py) && px < (xj - xi) * (py - yi) / (yj - yi) + xi
            inside = !inside
        end
        j = i
    end
    return inside
end

"""
    _topo_extrapolate(s, loc_x, loc_y, extrapolate)

Extra points of the extrapolation of a topographical map and the clipping region.

- `:local`: points on the convex hull of the channels, pushed outwards from their centroid by the spacing of the channels (the median length of the edges of their Delaunay triangulation), spaced by that distance; the map is clipped to the hull pushed outwards by half of the spacing
- `:head`: points on a circle outside the head circle (1.1 × its radius + the spacing of the channels), so that the values at the edge of the head are not pinned to them; the map is clipped to the head circle (radius 1, or slightly beyond the channels if they lie outside it)
- `:box`: the corners of a box extending the range of the channels by that range on each side (the map is not forced towards the values at the head circle); the map is clipped to the head circle

The value of each extra point is the mean of the channels connected to it in the Delaunay triangulation of the channels and the extra points (extra points without neighbouring channels: the mean of the other extra points). Channels at the same position (e.g. pairs of gradiometers) are triangulated once.

# Returns

Named tuple:

- `x::Vector{Float64}`, `y::Vector{Float64}`, `s::Vector{Float64}`: channels and extra points
- `radius::Float64`: radius of the clipping circle (`:head`, `:box`)
- `polygon::Vector{Tuple{Float64, Float64}}`: clipping polygon (`:local`; empty otherwise)
"""
function _topo_extrapolate(
    s::AbstractVector{<:Real},
    loc_x::AbstractVector{<:Real},
    loc_y::AbstractVector{<:Real},
    extrapolate::Symbol,
)::@NamedTuple{
    x::Vector{Float64},
    y::Vector{Float64},
    s::Vector{Float64},
    radius::Float64,
    polygon::Vector{Tuple{Float64, Float64}},
}
    _check_var(extrapolate, _TOPO_EXTRAPOLATE, "extrapolate")
    x = Float64.(loc_x)
    y = Float64.(loc_y)
    v = Float64.(s)
    # unique positions and the channels at each of them
    # + 0.0: -0.0 and 0.0 are the same position
    key = collect(zip(round.(x; digits = 9) .+ 0.0, round.(y; digits = 9) .+ 0.0))
    up = unique(key)
    at = [findall(==(p), key) for p in up]
    nu = length(up)
    # head circle (radius 1): electrodes on or inside it (e.g. AF9, Nz on the rim) are clipped
    # at the head outline; electrodes outside it (e.g. MEG sensors): 1% beyond the outermost
    rmax = maximum(hypot.(x, y))
    radius = rmax <= 1 + 1e-6 ? 1.0 : 1.01 * rmax
    polygon = Tuple{Float64, Float64}[]
    nu >= 3 || return (x = x, y = y, s = v, radius = radius, polygon = polygon)

    # spacing of the channels: median length of the edges of their Delaunay triangulation
    tri0 = DelaunayTriangulation.triangulate(up)
    el = [
        hypot(up[a][1] - up[b][1], up[a][2] - up[b][2]) for
        (a, b) in DelaunayTriangulation.each_solid_edge(tri0)
    ]
    dist = median(el)

    extra = Tuple{Float64, Float64}[]
    if extrapolate === :box
        (xmin, xmax), (ymin, ymax) = extrema(first.(up)), extrema(last.(up))
        dx, dy = xmax - xmin, ymax - ymin
        extra = [
            (xmin - dx, ymin - dy),
            (xmin - dx, ymax + dy),
            (xmax + dx, ymin - dy),
            (xmax + dx, ymax + dy),
        ]
    elseif extrapolate === :head
        # outside the head circle, so that the values at the edge of the head are not pinned
        re = 1.1 * radius + dist
        n = max(12, round(Int64, 2π / asin(min(dist / radius, 1))))
        extra = [(re * cos(a), re * sin(a)) for a in range(0, 2π; length = n + 1)[1:n]]
    else
        # convex hull of the channels, pushed outwards from their centroid: the extra points by
        # the spacing of the channels, the mask by half of it
        c = (sum(first.(up)) / nu, sum(last.(up)) / nu)
        ch = DelaunayTriangulation.convex_hull(up)
        hv = DelaunayTriangulation.get_vertices(ch)[1:(end - 1)]
        push_out(i, d) = begin
            px, py = up[i]
            r = hypot(px - c[1], py - c[2])
            r > 0 ? (px + d * (px - c[1]) / r, py + d * (py - c[2]) / r) : (px, py)
        end
        hull = [push_out(i, dist) for i in hv]
        polygon = [push_out(i, dist / 2) for i in hv]
        # mask ordered by the angle around its center
        mc = (sum(first.(polygon)) / length(polygon), sum(last.(polygon)) / length(polygon))
        sort!(polygon; by = p -> atan(p[2] - mc[2], p[1] - mc[1]))
        # extra points along the extended hull, spaced by the spacing of the channels
        for k in eachindex(hull)
            a, b = hull[k], hull[mod1(k + 1, length(hull))]
            m = max(1, round(Int64, hypot(b[1] - a[1], b[2] - a[2]) / dist))
            for t = 0:(m - 1)
                push!(extra, (a[1] + (b[1] - a[1]) * t / m, a[2] + (b[2] - a[2]) * t / m))
            end
        end
    end

    # values of the extra points: mean of the neighbouring channels
    tri = DelaunayTriangulation.triangulate(vcat(up, extra))
    ve = fill(NaN, length(extra))
    for k in eachindex(extra)
        nb = [j for j in DelaunayTriangulation.get_neighbours(tri, nu + k) if 1 <= j <= nu]
        isempty(nb) && continue
        ve[k] = sum(sum(v[at[j]]) / length(at[j]) for j in nb) / length(nb)
    end
    used = .!isnan.(ve)
    any(used) || (ve .= sum(v) / length(v))
    ve[.!used] .= sum(ve[used]) / max(count(used), 1)

    return (
        x = vcat(x, first.(extra)),
        y = vcat(y, last.(extra)),
        s = vcat(v, ve),
        radius = radius,
        polygon = polygon,
    )
end

# polygon pushed outwards from its center by d (vertices)
function _topo_polygon_out(
    poly::Vector{Tuple{Float64, Float64}},
    d::Real,
)::Vector{Tuple{Float64, Float64}}
    isempty(poly) && return poly
    c = (sum(first.(poly)) / length(poly), sum(last.(poly)) / length(poly))
    return map(poly) do (x, y)
        r = hypot(x - c[1], y - c[2])
        return r > 0 ? (x + d * (x - c[1]) / r, y + d * (y - c[2]) / r) : (x, y)
    end
end

"""
    _topo_grad_pairs(locs, v, grad; <keyword arguments>)

Combine the planar gradiometers at the same position (the two orthogonal sensors of a pair, e.g. `MEG 0112` and `MEG 0113`) for a topographical map, which can show only one value at each position. If there are no such pairs (magnetometers, axial gradiometers, sensors of one orientation), nothing is changed; if there are, single gradiometers (the other sensor was not selected or was deleted) are processed in the same way as the pairs.

# Arguments

- `locs::DataFrame`: locations of the channels
- `v::AbstractVecOrMat{<:Real}`: values, one row per row of `locs`
- `grad::AbstractVector{Bool}`: which rows are gradiometers
- `method::Symbol=:rms`: `:rms` (root mean square) or `:mean`

# Returns

Named tuple containing:

- `locs::DataFrame`: locations, one row per position; the pairs are named after both sensors, e.g. `MEG 011x`
- `values::VecOrMat{Float64}`: values, one row per position
- `rows::Vector{Vector{Int64}}`: rows of the input `locs` at each position
"""
function _topo_grad_pairs(
    locs::DataFrame,
    v::AbstractVecOrMat{<:Real},
    grad::AbstractVector{Bool};
    method::Symbol = :rms,
)::@NamedTuple{
    locs::DataFrame,
    values::VecOrMat{Float64},
    rows::Vector{Vector{Int64}},
}
    _check_var(method, [:rms, :mean], "gmethod")
    n = DataFrames.nrow(locs)
    p = Matrix{Float64}(locs[!, [:loc_x, :loc_y, :loc_z]])
    r = sqrt.(vec(sum(abs2, p; dims = 2)))
    # the same position: within 0.5% of the size of the helmet (< 1 mm; neighbouring pairs are
    # over 20 mm apart)
    tol = 0.005 * maximum(r; init = 0.0)

    rows = Vector{Int64}[]
    used = falses(n)
    for i = 1:n
        used[i] && continue
        g = [i]
        # (all coordinates equal to 0: no position)
        if grad[i] && r[i] > 0
            append!(
                g,
                (
                    j for j in (i + 1):n if grad[j] && !used[j] &&
                    LinearAlgebra.norm(view(p, i, :) .- view(p, j, :)) <= tol
                ),
            )
        end
        used[g] .= true
        push!(rows, g)
    end
    all(g -> length(g) == 1, rows) && return (locs = locs, values = Float64.(v), rows = rows)

    out = zeros(length(rows), size(v, 2))
    for (i, g) in enumerate(rows), j in axes(v, 2)
        x = view(v, g, j)
        out[i, j] = !grad[g[1]] || method === :mean ? mean(x) : sqrt(mean(abs2, x))
    end
    l = locs[first.(rows), :]
    l[!, :label] = [_grad_pair_label(string.(locs[g, :label])) for g in rows]

    return (locs = l, values = v isa AbstractVector ? out[:, 1] : out, rows = rows)
end

# name of the sensors of one position: "MEG 0112", "MEG 0113" → "MEG 011x"
function _grad_pair_label(l::Vector{String})::String
    length(l) == 1 && return l[1]
    pre = chop.(l)
    return allequal(pre) ? "$(pre[1])x" : join(l, "/")
end

# magnetometers and gradiometers cannot be shown in one map: different quantities and units,
# in most helmets at the same positions
function _check_topo_meg(types::AbstractVector{String})::Nothing
    "mag" in types && "grad" in types && throw(
        ArgumentError(
            "Magnetometers and gradiometers cannot be shown in one map; select one type (ch = \"mag\" or ch = \"grad\").",
        ),
    )
    return nothing
end

"""
    _topo_values(obj, ch, tpos)

Values of the channels at several time points of a topographical map.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Vector{Int64}`: channel numbers
- `tpos::AbstractVector{<:Real}`: time points in seconds; ERP/ERF objects: relative to the event in the averaged waveform (epoch 1), otherwise from the start of the recording (over all epochs)

# Returns

Named tuple containing:

- `values::Matrix{Float64}`: values, shape (channels, time points)
- `t::Vector{Float64}`: times of the samples in seconds
"""
function _topo_values(
    obj::NA.NEURO,
    ch::Vector{Int64},
    tpos::AbstractVector{<:Real},
)::@NamedTuple{values::Matrix{Float64}, t::Vector{Float64}}
    erp_type = datatype(obj) in ("erp", "erf")
    tp = erp_type ? obj.epoch_time : obj.time_pts
    all(t -> tp[1] <= t <= tp[end], tpos) ||
        throw(ArgumentError("tpos must be in [$(tp[1]), $(tp[end])]."))
    x = erp_type ? obj.data[:, :, 1] : reshape(obj.data, size(obj.data, 1), :)
    idx = [vsearch(t, tp) for t in tpos]
    return (values = x[ch, idx], t = tp[idx])
end

"""
    _topo_crange(obj, ch, v; <keyword arguments>)

Common color range of several topographical maps: the range of the values of the channels.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Vector{Int64}`: channel numbers
- `v::AbstractVecOrMat{<:Real}`: values, shape (channels, maps), or a vector of time points in seconds, see `_topo_values()`
- `gmethod::Symbol=:rms`: how the pairs of planar gradiometers are combined, see `_topo_grad_pairs()`
- `exclude_bad_channels::Bool=false`: if `true`, bad channels (and pairs with a bad gradiometer) are not used
"""
function _topo_crange(
    obj::NA.NEURO,
    ch::Vector{Int64},
    v::AbstractMatrix{<:Real};
    gmethod::Symbol = :rms,
    exclude_bad_channels::Bool = false,
)::Tuple{Float64, Float64}
    bad = Bool.(obj.header.recording[:bad_channel][ch])
    is_grad = obj.header.recording[:channel_type][ch] .== "grad"
    if any(is_grad)
        # range of the combined values of the gradiometer pairs
        l = Base.filter(:label => in(Set(labels(obj)[ch])), _locs_unit(obj.locs))
        r = [findfirst(==(n), labels(obj)[ch]) for n in l[!, :label]]
        pairs = _topo_grad_pairs(l, v[r, :], is_grad[r]; method = gmethod)
        v = pairs.values
        bad = [any(bad[r[g]]) for g in pairs.rows]
    end
    exclude_bad_channels && !all(bad) && (v = v[.!bad, :])
    lo, hi = extrema(v)
    return lo < hi ? (lo, hi) : (lo - 1, hi + 1)
end

_topo_crange(obj::NA.NEURO, ch::Vector{Int64}, tpos::AbstractVector{<:Real}; kwargs...) =
    _topo_crange(obj, ch, _topo_values(obj, ch, tpos).values; kwargs...)

# title of a frame of an animation: the time with a fixed number of digits (the text does not
# move), after the title given by the user; no title: ""
function _topo_frame_title(title::String, t::Real)::String
    isempty(title) && return ""
    s = _cb_label(t, 3) * " s"
    return title == "default" ? s : "$title: $s"
end
