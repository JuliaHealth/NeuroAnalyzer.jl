# geometry of pairs of closed triangle meshes (surfaces of BEM models): vertices inside the other
# mesh, crossing triangles, distances
#
# The triangles of a mesh are sorted into the cells of a regular grid of the xy plane, so that a
# vertical ray or an edge is compared only with the triangles of the same cells.

struct _TriGrid
    x0::Float64
    y0::Float64
    h::Float64                      # cell size
    nx::Int64
    ny::Int64
    cells::Matrix{Vector{Int64}}    # triangles whose bounding box overlaps the cell
end

_vtx(v::AbstractMatrix{<:Real}, i::Integer)::NTuple{3, Float64} =
    @inbounds (v[i, 1], v[i, 2], v[i, 3])

function _TriGrid(v::AbstractMatrix{<:Real}, f::AbstractMatrix{<:Integer})
    x0, x1 = extrema(@view(v[:, 1]))
    y0, y1 = extrema(@view(v[:, 2]))
    # about one triangle per cell and layer of the surface
    n = clamp(ceil(Int64, sqrt(size(f, 1) / 2)), 1, 500)
    h = max(x1 - x0, y1 - y0) / n
    h > 0 || (h = 1.0)
    nx, ny = floor(Int64, (x1 - x0) / h) + 1, floor(Int64, (y1 - y0) / h) + 1
    cells = [Int64[] for _ = 1:nx, _ = 1:ny]
    for t in axes(f, 1)
        a, b, c = _vtx(v, f[t, 1]), _vtx(v, f[t, 2]), _vtx(v, f[t, 3])
        i1, i2 = floor.(Int64, (extrema((a[1], b[1], c[1])) .- x0) ./ h) .+ 1
        j1, j2 = floor.(Int64, (extrema((a[2], b[2], c[2])) .- y0) ./ h) .+ 1
        for j = j1:min(j2, ny), i = i1:min(i2, nx)
            push!(cells[i, j], t)
        end
    end
    return _TriGrid(x0, y0, h, nx, ny, cells)
end

# is the point inside the closed mesh: odd number of triangles above it (vertical ray)
function _grid_inside(
    p::NTuple{3, Float64},
    v::AbstractMatrix{<:Real},
    f::AbstractMatrix{<:Integer},
    g::_TriGrid,
)::Bool
    # shifted by a negligible distance, so that the ray does not pass through edges and vertices
    x, y = p[1] + 1.2345e-7 * g.h, p[2] + 0.7654e-7 * g.h
    i, j = floor(Int64, (x - g.x0) / g.h) + 1, floor(Int64, (y - g.y0) / g.h) + 1
    (1 <= i <= g.nx && 1 <= j <= g.ny) || return false
    inside = false
    @inbounds for t in g.cells[i, j]
        a, b, c = _vtx(v, f[t, 1]), _vtx(v, f[t, 2]), _vtx(v, f[t, 3])
        # barycentric coordinates (× 2 × area of the projected triangle)
        wa = (b[1] - x) * (c[2] - y) - (c[1] - x) * (b[2] - y)
        wb = (c[1] - x) * (a[2] - y) - (a[1] - x) * (c[2] - y)
        wc = (a[1] - x) * (b[2] - y) - (b[1] - x) * (a[2] - y)
        ((wa > 0 && wb > 0 && wc > 0) || (wa < 0 && wb < 0 && wc < 0)) || continue
        (wa * a[3] + wb * b[3] + wc * c[3]) / (wa + wb + wc) > p[3] && (inside = !inside)
    end
    return inside
end

# does the segment p-q cross (or touch) the triangle a, b, c
function _segment_tri(p::T, q::T, a::T, b::T, c::T)::Bool where {T <: NTuple{3, Float64}}
    n = _cross3(b .- a, c .- a)
    sp, sq = _dot3(n, p .- a), _dot3(n, q .- a)
    (sp * sq > 0 || (sp == 0 && sq == 0)) && return false
    d = q .- p
    w1 = _dot3(d, _cross3(a .- p, b .- p))
    w2 = _dot3(d, _cross3(b .- p, c .- p))
    w3 = _dot3(d, _cross3(c .- p, a .- p))
    return (w1 >= 0 && w2 >= 0 && w3 >= 0) || (w1 <= 0 && w2 <= 0 && w3 <= 0)
end

# does any edge of the mesh v1, f1 cross a triangle of the mesh v2, f2 (grid g2)
function _edges_cross(
    v1::AbstractMatrix{<:Real},
    f1::AbstractMatrix{<:Integer},
    v2::AbstractMatrix{<:Real},
    f2::AbstractMatrix{<:Integer},
    g2::_TriGrid,
)::Bool
    found = Threads.Atomic{Bool}(false)
    Threads.@threads for t in axes(f1, 1)
        found[] && continue
        for (k, l) in ((1, 2), (2, 3), (3, 1))
            i, j = f1[t, k], f1[t, l]
            # each edge belongs to two triangles in opposite directions: once
            i < j || continue
            p, q = _vtx(v1, i), _vtx(v1, j)
            i1, i2 = floor.(Int64, (minmax(p[1], q[1]) .- g2.x0) ./ g2.h) .+ 1
            j1, j2 = floor.(Int64, (minmax(p[2], q[2]) .- g2.y0) ./ g2.h) .+ 1
            for cj = max(j1, 1):min(j2, g2.ny),
                ci = max(i1, 1):min(i2, g2.nx),
                u in g2.cells[ci, cj]

                if _segment_tri(
                    p,
                    q,
                    _vtx(v2, f2[u, 1]),
                    _vtx(v2, f2[u, 2]),
                    _vtx(v2, f2[u, 3]),
                )
                    found[] = true
                    break
                end
            end
        end
    end
    return found[]
end

# vertices of `inner` that are outside `outer`, and whether `inner` is completely inside `outer`
# (no vertices outside and no crossing triangles)
function _surface_nested(
    inner::NA.SURFACE,
    outer::NA.SURFACE,
)::@NamedTuple{nested::Bool, outside::BitVector}
    g = _TriGrid(outer.vertices, outer.faces)
    out = zeros(Bool, size(inner.vertices, 1))
    Threads.@threads for i in eachindex(out)
        out[i] = !_grid_inside(_vtx(inner.vertices, i), outer.vertices, outer.faces, g)
    end
    nested =
        !any(out) &&
        !_edges_cross(inner.vertices, inner.faces, outer.vertices, outer.faces, g) &&
        !_edges_cross(
            outer.vertices, outer.faces, inner.vertices, inner.faces,
            _TriGrid(inner.vertices, inner.faces),
        )
    return (nested = nested, outside = BitVector(out))
end

# point of the triangle a, b, c closest to p (Ericson, Real-Time Collision Detection, 5.1.5)
function _closest_on_tri(p::T, a::T, b::T, c::T)::T where {T <: NTuple{3, Float64}}
    ab, ac, ap = b .- a, c .- a, p .- a
    d1, d2 = _dot3(ab, ap), _dot3(ac, ap)
    d1 <= 0 && d2 <= 0 && return a
    bp = p .- b
    d3, d4 = _dot3(ab, bp), _dot3(ac, bp)
    d3 >= 0 && d4 <= d3 && return b
    vc = d1 * d4 - d3 * d2
    vc <= 0 && d1 >= 0 && d3 <= 0 && return a .+ (d1 / (d1 - d3)) .* ab
    cp = p .- c
    d5, d6 = _dot3(ab, cp), _dot3(ac, cp)
    d6 >= 0 && d5 <= d6 && return c
    vb = d5 * d2 - d1 * d6
    vb <= 0 && d2 >= 0 && d6 <= 0 && return a .+ (d2 / (d2 - d6)) .* ac
    va = d3 * d6 - d5 * d4
    va <= 0 && d4 - d3 >= 0 && d5 - d6 >= 0 &&
        return b .+ ((d4 - d3) / ((d4 - d3) + (d5 - d6))) .* (c .- b)
    s = va + vb + vc
    return a .+ (vb / s) .* ab .+ (vc / s) .* ac
end

# distance of the points `idx` of p to a closed mesh, negative inside it, and the closest triangle
function _signed_dist(
    p::AbstractMatrix{<:Real},
    idx::AbstractVector{<:Integer},
    v::AbstractMatrix{<:Real},
    f::AbstractMatrix{<:Integer},
    g::_TriGrid,
)::Tuple{Vector{Float64}, Vector{Int64}}
    d = zeros(length(idx))
    tri = zeros(Int64, length(idx))
    tv = [(_vtx(v, f[t, 1]), _vtx(v, f[t, 2]), _vtx(v, f[t, 3])) for t in axes(f, 1)]
    Threads.@threads for k in eachindex(idx)
        x = _vtx(p, idx[k])
        best, bt = Inf, 0
        for (t, (a, b, c)) in enumerate(tv)
            r = x .- _closest_on_tri(x, a, b, c)
            m = _dot3(r, r)
            m < best && ((best, bt) = (m, t))
        end
        d[k] = _grid_inside(x, v, f, g) ? -sqrt(best) : sqrt(best)
        tri[k] = bt
    end
    return d, tri
end
