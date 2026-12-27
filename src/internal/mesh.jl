# signed volume enclosed by a triangle mesh, about the centroid of its vertices (positive:
# counter-clockwise winding seen from outside, normals pointing outwards; for nearly closed
# surfaces, e.g. a decimated cortex, the sign is still meaningful)
function _mesh_signed_volume(
    v::AbstractMatrix{<:Real},
    f::AbstractMatrix{<:Integer},
)::Float64
    c = vec(sum(v; dims = 1)) ./ size(v, 1)
    s = 0.0
    @inbounds for i in axes(f, 1)
        a1, a2, a3 = v[f[i, 1], 1] - c[1], v[f[i, 1], 2] - c[2], v[f[i, 1], 3] - c[3]
        b1, b2, b3 = v[f[i, 2], 1] - c[1], v[f[i, 2], 2] - c[2], v[f[i, 2], 3] - c[3]
        d1, d2, d3 = v[f[i, 3], 1] - c[1], v[f[i, 3], 2] - c[2], v[f[i, 3], 3] - c[3]
        s += a1 * (b2 * d3 - b3 * d2) + a2 * (b3 * d1 - b1 * d3) + a3 * (b1 * d2 - b2 * d1)
    end
    return s / 6
end

# triangles with the winding reversed if the normals point inwards (negative signed volume);
# returns the faces and whether they were reversed
function _mesh_outward(
    v::AbstractMatrix{<:Real},
    f::AbstractMatrix{<:Integer},
)::Tuple{Matrix{Int64}, Bool}
    _mesh_signed_volume(v, f) < 0 && return Int64.(f[:, [1, 3, 2]]), true
    return Int64.(f), false
end

# ALS coordinates (x towards the nose, y to the left: CTF/Brainstorm SCS, BTi/4D) rotated to
# the NeuroAnalyzer orientation RAS (x to the right, y towards the nose)
_als2ras(p::AbstractMatrix{<:Real})::Matrix{Float64} = hcat(-p[:, 2], p[:, 1], p[:, 3])
