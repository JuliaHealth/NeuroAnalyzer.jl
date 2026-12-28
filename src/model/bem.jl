export bem_decimate
export bem_repair
export bem_solve

# names of the surfaces of a BEM model for messages
function _bem_names(surfaces::Vector{NA.SURFACE})::Vector{String}
    default =
        length(surfaces) == 3 ? ["inner skull", "outer skull", "scalp"] :
        ["surface $i" for i in eachindex(surfaces)]
    return [
        replace(string(get(s.header, :surface, d)), "_" => " ") for
        (s, d) in zip(surfaces, default)
    ]
end

# pairs of successive surfaces that cross: messages (empty: each surface is inside the next one)
function _bem_crossings(surfaces::Vector{NA.SURFACE})::Vector{String}
    n = _bem_names(surfaces)
    msg = String[]
    for i = 1:(length(surfaces) - 1)
        r = _surface_nested(surfaces[i], surfaces[i + 1])
        r.nested && continue
        p = round(100 * count(r.outside) / length(r.outside); digits = 2)
        push!(
            msg,
            "$(n[i]) crosses $(n[i + 1]) ($(count(r.outside)) of its vertices, $p%, are outside)",
        )
    end
    return msg
end

# warning for imported models with crossing surfaces
function _bem_warn_crossings(bem::NA.BEM)::Nothing
    msg = _bem_crossings(bem.surfaces)
    isempty(msg) || _warn(
        "The surfaces cross: $(join(msg, "; ")). The model cannot be used for forward solutions: check the surfaces on the MRI, repair them with bem_repair().",
    )
    return nothing
end

"""
    bem_repair(bem; <keyword arguments>)

Repair a boundary element model with crossing or too close surfaces, e.g. the skull and scalp surfaces of the FreeSurfer watershed algorithm.

The innermost surface (inner skull) is not changed. The vertices of the next surface that are inside it or closer than `mindist` are moved outwards, away from the center of the inner skull, until they are `mindist` from it; then the scalp is compared in the same way with the repaired outer skull. The other vertices and the triangles are not changed. The number of the moved vertices and the largest shift are reported.

`Warning:` the repair makes the model valid, not anatomically correct: where the surfaces were moved, the thickness of the skull or scalp is `mindist`, not the real one. Check the repaired surfaces on the MRI (e.g. with `plot_slices()`), particularly if many vertices were moved.

# Arguments

- `bem::NeuroAnalyzer.BEM`: model, e.g. from `import_bem()`
- `mindist::Real=2.0`: minimum distance (mm) of the vertices of a surface to the surface inside it

# Returns

- `NeuroAnalyzer.BEM`: repaired model, without a solution if any vertex was moved (`bem_solve()`); number of the moved vertices of each surface and the largest shifts (mm) in `header[:repair]`

# See also

`bem_decimate()`, `bem_solve()`, `import_bem()`
"""
function bem_repair(bem::NA.BEM; mindist::Real = 2.0)::NA.BEM
    (isfinite(mindist) && mindist > 0) || throw(ArgumentError("mindist must be > 0."))
    names = _bem_names(bem.surfaces)
    surfs = deepcopy(bem.surfaces)
    c = Tuple(sum(surfs[1].vertices; dims = 1) ./ size(surfs[1].vertices, 1))
    moved = zeros(Int64, length(surfs))
    shift = zeros(length(surfs))
    for i = 2:length(surfs)
        v = _bem_push_out(surfs[i], surfs[i - 1], c, Float64(mindist), names[i])
        d = sqrt.(vec(sum((v .- surfs[i].vertices) .^ 2; dims = 2)))
        moved[i] = count(>(0), d)
        shift[i] = maximum(d)
        moved[i] == 0 && continue
        surfs[i].vertices = v
        # normals saved with the vertices are no longer valid
        delete!(surfs[i].values, :normals)
        p = round(100 * moved[i] / length(d); digits = 1)
        _info(
            "$(names[i]): $(moved[i]) vertices ($p%) moved outwards, by up to $(round(shift[i]; digits = 1)) mm",
        )
    end
    if all(==(0), moved)
        _info(
            "The surfaces do not cross and are at least $mindist mm apart: nothing to repair",
        )
        return deepcopy(bem)
    end
    header = copy(bem.header)
    header[:repair] = (mindist = Float64(mindist), moved = moved, max_shift = shift)
    header[:solver] = nothing
    return NA.BEM(
        surfs, copy(bem.conductivity), zeros(0, 0), :linear, bem.frame, header,
        [bem.history; "bem_repair(BEM, mindist=$mindist)"],
    )
end

# vertices of `outer` moved away from the point c until they are at least `mindist` from `inner`
function _bem_push_out(
    outer::NA.SURFACE,
    inner::NA.SURFACE,
    c::NTuple{3, Float64},
    mindist::Float64,
    name::String,
)::Matrix{Float64}
    v = copy(outer.vertices)
    g = _TriGrid(inner.vertices, inner.faces)
    all_inner = collect(axes(inner.vertices, 1))
    # the distance grows by at most the shift, so the vertices approach the limit from below
    push!_out(k, s) = begin
        u = _vtx(v, k) .- c
        u = u ./ sqrt(_dot3(u, u))
        for d = 1:3
            v[k, d] += s * u[d]
        end
    end
    for _ = 1:20
        idx = collect(axes(v, 1))
        for _ = 1:200
            d, _ = _signed_dist(v, idx, inner.vertices, inner.faces, g)
            low = findall(<(mindist - 0.01), d)
            isempty(low) && (idx = Int64[]; break)
            idx = idx[low]
            for (k, s) in zip(idx, d[low])
                push!_out(k, mindist - s)
            end
        end
        isempty(idx) || break
        # large flat triangles may still cut the inner surface between their vertices
        go = _TriGrid(v, outer.faces)
        d, tri = _signed_dist(inner.vertices, all_inner, v, outer.faces, go)
        s = zeros(size(v, 1))
        for i in eachindex(d)
            d[i] > -mindist / 2 || continue
            for k in outer.faces[tri[i], :]
                s[k] = max(s[k], mindist / 2 + d[i])
            end
        end
        if all(==(0), s)
            srf = NA.SURFACE(v, outer.faces; frame = outer.frame)
            _surface_nested(inner, srf).nested && return v
            break
        end
        for k in findall(>(0), s)
            push!_out(k, s[k] + 0.01)
        end
    end
    return throw(
        ArgumentError(
            "The $name surface cannot be repaired: its shape is too different from the surface inside it.",
        ),
    )
end

# coarser mesh of a mesh made by dividing each triangle into 4 (e.g. a subdivided icosahedron): the
# vertices of the coarser mesh (indices) and its triangles, whatever the order of the vertices and
# triangles; nothing: not such a mesh
function _mesh_unsubdivide(
    f::AbstractMatrix{<:Integer},
    nv::Int64,
)::Union{Nothing, Tuple{Vector{Int64}, Matrix{Int64}}}
    (size(f, 1) % 4 == 0 && size(f, 1) >= 16) || return nothing
    # third vertex of the triangle to the left of each directed edge
    opp = Dict{Tuple{Int64, Int64}, Int64}()
    deg = zeros(Int64, nv)
    for t in eachrow(f)
        for k = 1:3
            opp[(t[k], t[mod1(k + 1, 3)])] = t[mod1(k + 2, 3)]
            deg[t[k]] += 1
        end
    end
    # vertices added by the division (midpoints of the edges) have 6 neighbors
    start = findfirst(!=(6), deg)
    isnothing(start) && return nothing
    kind = zeros(Int8, nv)          # 1: vertex of the coarser mesh, 2: midpoint
    kind[start] = 1
    todo = [start]
    nb = Dict{Int64, Vector{Int64}}()
    for (a, b) in keys(opp)
        push!(get!(nb, a, Int64[]), b)
    end
    while !isempty(todo)
        a = pop!(todo)
        for m in nb[a]
            (kind[m] == 1 || deg[m] != 6) && return nothing
            kind[m] = 2
            # the other end of the edge: opposite to a among the 6 neighbors of m
            b = a
            for _ = 1:3
                b = opp[(m, b)]
            end
            kind[b] == 2 && return nothing
            kind[b] == 0 && (kind[b] = 1; push!(todo, b))
        end
    end
    all(!=(0), kind) || return nothing
    keep = findall(==(1), kind)
    new = zeros(Int64, nv)
    new[keep] = eachindex(keep)
    # each triangle of three midpoints is the middle of a coarser triangle
    tris = [
        Int64[new[opp[(t[mod1(k + 1, 3)], t[k])]] for k = 1:3] for
        t in eachrow(f) if all(==(2), kind[t])
    ]
    length(tris) == size(f, 1) ÷ 4 || return nothing
    return keep, permutedims(reduce(hcat, tris))
end

"""
    bem_decimate(bem; <keyword arguments>)

Reduce the number of triangles of the surfaces of a boundary element model, so that its solution (`bem_solve()`) needs less memory and time: the size of the solution matrix is the number of all vertices squared.

The surfaces must be subdivided meshes (each triangle divided into 4, one or more times), such as the surfaces of the FreeSurfer watershed algorithm (subdivided icosahedrons with 20480 or 5120 triangles). Every step back leaves 1/4 of the triangles and keeps the positions of the remaining vertices.

| triangles per surface | vertices per surface | solution of 3 surfaces |
| --------------------- | -------------------- | ---------------------- |
| 20480                 | 10242                | 7.6 GB                 |
| 5120                  | 2562                 | 0.5 GB                 |
| 1280                  | 642                  | 0.03 GB                |

Coarser surfaces may cross even if the original ones do not (`bem_repair()`).

# Arguments

- `bem::NeuroAnalyzer.BEM`: model, e.g. from `import_bem()`
- `triangles::Int64=5120`: largest number of triangles of a surface; surfaces that have no more triangles are not changed

# Returns

- `NeuroAnalyzer.BEM`: without a solution if any surface was changed

# See also

`bem_repair()`, `bem_solve()`, `import_bem()`
"""
function bem_decimate(bem::NA.BEM; triangles::Int64 = 5120)::NA.BEM
    triangles >= 20 || throw(ArgumentError("triangles must be ≥ 20."))
    names = _bem_names(bem.surfaces)
    surfs = NA.SURFACE[]
    for (s, n) in zip(bem.surfaces, names)
        keep, f = collect(axes(s.vertices, 1)), s.faces
        while size(f, 1) > triangles
            r = _mesh_unsubdivide(f, length(keep))
            isnothing(r) && throw(
                ArgumentError(
                    "The $n surface ($(size(s.faces, 1)) triangles) cannot be reduced to $triangles triangles: " *
                    (
                        size(f, 1) == size(s.faces, 1) ?
                        "it is not a subdivided mesh." :
                        "the coarsest possible has $(size(f, 1))."
                    ),
                ),
            )
            keep, f = keep[r[1]], r[2]
        end
        if length(keep) == size(s.vertices, 1)
            push!(surfs, deepcopy(s))
            continue
        end
        _info("$n: $(size(s.faces, 1)) → $(size(f, 1)) triangles")
        push!(
            surfs,
            NA.SURFACE(
                s.vertices[keep, :],
                f;
                # normals of the original triangles are not those of the coarser ones
                values = Dict{Symbol, Matrix{Float64}}(
                    k => x[keep, :] for (k, x) in s.values if k !== :normals
                ),
                frame = s.frame,
                header = copy(s.header),
            ),
        )
    end
    all(size(a.faces) == size(b.faces) for (a, b) in zip(surfs, bem.surfaces)) &&
        return deepcopy(bem)
    header = copy(bem.header)
    header[:solver] = nothing
    return NA.BEM(
        surfs, copy(bem.conductivity), zeros(0, 0), :linear, bem.frame, header,
        [bem.history; "bem_decimate(BEM, triangles=$triangles)"],
    )
end

"""
    bem_solve(bem)

Calculate the solution of a boundary element model of the head, required by the forward solutions (`forward_eeg()`, `forward()`) and by dipole fitting (`dipole_fit()`).

The potential on the surfaces is linear within each triangle and the equations are solved at the vertices (linear collocation): integrals over the triangles in closed form (de Munck 1992), deflation of the matrix (the potential is defined up to a constant). In 3-layer models with a poorly conducting skull (conductivity of the skull up to 1/10 of that of the brain), the isolated skull approach (Hämäläinen & Sarvas 1989) is used: without it, the potentials on the scalp would be inaccurate.

The solution depends only on the surfaces and the conductivities, so it is calculated once for each subject; it can be saved with `export_bem()` (`*-bem-sol.fif`) and loaded with `import_bem()`. Time and memory grow with the size of the model: 3 surfaces of 5120 triangles need about 1.5 GB of memory and usually less than a minute. Use `bem_decimate()` for larger surfaces.

# Arguments

- `bem::NeuroAnalyzer.BEM`: model with 1 (inner skull, MEG only) or 3 layers (inner skull, outer skull, scalp) that do not cross (`import_bem()`, `bem_repair()`)

# Returns

- `NeuroAnalyzer.BEM`: the same model with its solution (vertices × vertices of all surfaces)

# See also

`bem_decimate()`, `bem_repair()`, `import_bem()`, `forward()`, `forward_eeg()`

# References

1. de Munck JC. A linear discretization of the volume conductor boundary integral equation using analytically integrated elements. IEEE Trans Biomed Eng. 1992;39(9):986-990
2. Hämäläinen MS, Sarvas J. Realistic conductivity geometry model of the human head for interpretation of neuromagnetic data. IEEE Trans Biomed Eng. 1989;36(2):165-171
"""
function bem_solve(bem::NA.BEM)::NA.BEM
    length(bem.surfaces) in (1, 3) || throw(ArgumentError("bem must have 1 or 3 layers."))
    msg = _bem_crossings(bem.surfaces)
    isempty(msg) ||
        throw(ArgumentError("The surfaces cross: $(join(msg, "; ")). Use bem_repair()."))
    nv = [size(s.vertices, 1) for s in bem.surfaces]
    n = sum(nv)
    # the matrix, its transposed copy and the work space of the inversion
    gb = 3 * 8 * n^2 / 1024^3
    gb < Sys.total_memory() / 1024^3 || throw(
        ArgumentError(
            "The solution ($n × $n) needs about $(round(Int64, gb)) GB of memory, use bem_decimate().",
        ),
    )

    σ = bem.conductivity
    σ_out = [σ[2:end]; 0.0]
    γ = (σ .- σ_out)' ./ (σ .+ σ_out)
    sol = _bem_invert!(_bem_coefficients(bem.surfaces), γ, nv)

    # isolated skull approach
    if length(nv) == 3 && σ[2] / σ[1] <= _BEM_IP_LIMIT
        β = σ[2] / σ[1]
        # inner skull alone, surrounded by an insulator
        sol0 = _bem_invert!(_bem_coefficients(bem.surfaces[1:1]), ones(1, 1), nv[1:1])
        r = 1:nv[1]
        sol[:, r] .-= 2 .* (sol[:, r] * sol0)
        sol[r, r] .+= (1 + β) / β .* sol0
        sol .*= β
    end

    header = copy(bem.header)
    header[:solver] = "NeuroAnalyzer"
    _info("BEM solution: $(length(nv)) layer$(length(nv) == 1 ? "" : "s"), $n × $n")
    return NA.BEM(
        deepcopy(bem.surfaces), copy(σ), sol, :linear, bem.frame, header,
        [bem.history; "bem_solve(BEM)"],
    )
end

# largest ratio of the conductivities of the skull and the brain solved with the isolated skull approach
const _BEM_IP_LIMIT = 0.1

# (I + deflation - γ ⊙ C / 2π)⁻¹ for the coefficients C of the surfaces with nv vertices; C is overwritten
function _bem_invert!(
    C::Matrix{Float64},
    γ::AbstractMatrix{Float64},
    nv::Vector{Int64},
)::Matrix{Float64}
    off = cumsum([0; nv])
    for j in eachindex(nv), i in eachindex(nv)
        b = @view C[(off[i] + 1):off[i + 1], (off[j] + 1):off[j + 1]]
        b .= 1 / off[end] .- b .* (γ[i, j] / 2π)
    end
    for i in axes(C, 1)
        C[i, i] += 1
    end
    return LinearAlgebra.inv!(LinearAlgebra.lu!(C))
end

# coefficients of the linear collocation: solid angles of the triangles seen from the vertices (rows),
# weighted by the linear basis function of each vertex (columns); all surfaces, innermost first
function _bem_coefficients(surfaces::Vector{NA.SURFACE})::Matrix{Float64}
    nv = [size(s.vertices, 1) for s in surfaces]
    off = cumsum([0; nv])
    # transposed: each thread writes its own columns
    Ct = zeros(off[end], off[end])
    for (j, sj) in enumerate(surfaces)
        f = sj.faces
        tris = [
            (
                _vtx(sj.vertices, f[t, 1]),
                _vtx(sj.vertices, f[t, 2]),
                _vtx(sj.vertices, f[t, 3]),
            ) for t in axes(f, 1)
        ]
        ntri = zeros(Int64, nv[j])
        foreach(k -> ntri[k] += 1, f)
        for (i, si) in enumerate(surfaces)
            Threads.@threads for p = 1:nv[i]
                col = @view Ct[(off[j] + 1):off[j + 1], off[i] + p]
                _bem_row!(col, _vtx(si.vertices, p), tris, f, i == j ? p : 0)
                # triangles of the vertex itself: the missing part of the solid angle (2π from the
                # surface), half to the vertex, the rest to its neighbors
                if i == j
                    miss = 2π - sum(col)
                    col[p] = miss / 2
                    m = miss / (4 * ntri[p])
                    for t in axes(f, 1)
                        (f[t, 1] == p || f[t, 2] == p || f[t, 3] == p) || continue
                        for k = 1:3
                            f[t, k] == p || (col[f[t, k]] += m)
                        end
                    end
                end
            end
        end
    end
    return permutedims(Ct)
end

# coefficients of one vertex x: potentials at x of the double layers of all triangles; triangles
# containing the vertex `own` are omitted
function _bem_row!(
    row::AbstractVector{Float64},
    x::NTuple{3, Float64},
    tris::Vector{NTuple{3, NTuple{3, Float64}}},
    f::Matrix{Int64},
    own::Int64,
)::Nothing
    @inbounds for t in eachindex(tris)
        i1, i2, i3 = f[t, 1], f[t, 2], f[t, 3]
        (i1 == own || i2 == own || i3 == own) && continue
        a, b, c = tris[t]
        n = _cross3(b .- a, c .- a)             # length: 2 × area
        n2 = _dot3(n, n)
        v1, v2, v3 = a .- x, b .- x, c .- x
        l1, l2, l3 = sqrt(_dot3(v1, v1)), sqrt(_dot3(v2, v2)), sqrt(_dot3(v3, v3))
        det = _dot3(_cross3(v1, v2), v3)
        # half of the solid angle
        ω = atan(
            det,
            l1 * l2 * l3 + _dot3(v1, v2) * l3 + _dot3(v1, v3) * l2 + _dot3(v2, v3) * l1,
        )
        # vertex in the plane of the triangle: no contribution
        abs(ω) < π / 1e6 && continue
        β1, β2, β3 =
            _bem_edge(v1, l1, v2, l2), _bem_edge(v2, l2, v3, l3), _bem_edge(v3, l3, v1, l1)
        o = (β3 - β1) .* v1 .+ (β1 - β2) .* v2 .+ (β2 - β3) .* v3
        row[i1] += (2 * ω * _dot3(_cross3(v2, v3), n) - det * _dot3(v3 .- v2, o)) / n2
        row[i2] += (2 * ω * _dot3(_cross3(v3, v1), n) - det * _dot3(v1 .- v3, o)) / n2
        row[i3] += (2 * ω * _dot3(_cross3(v1, v2), n) - det * _dot3(v2 .- v1, o)) / n2
    end
    return nothing
end

# integral of 1/distance along the edge from r1 to r2 (relative to the point), divided by its length
function _bem_edge(
    r1::T,
    l1::Float64,
    r2::T,
    l2::Float64,
)::Float64 where {T <: NTuple{3, Float64}}
    e = r2 .- r1
    s = sqrt(_dot3(e, e))
    return log((l1 * s + _dot3(r1, e)) / (l2 * s + _dot3(r2, e))) / s
end
