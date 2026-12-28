export stc_surface

"""
    stc_surface(stc, srf; <keyword arguments>)

Map a source estimate of a cortical source space onto the full surface of the hemisphere (e.g. `?h.white`, `?h.pial`, `?h.inflated` of the subject: about 155000 vertices) and return a copy of the surface with the values in `values[name]` (vertices × components: 1 for scalar, 3 for vector source estimates).

The sources of a cortical source space are vertices of the surfaces of the subject (`stc.src.vertices`: vertex numbers of `?h.white`, the same for all surfaces of the hemisphere: white, pial, inflated). Their values are spread to the other vertices of the surface:

- `smooth > 0`: smoothing over the surface: at each step, every vertex with at least one neighbor with a value (itself included) gets the mean of the values of these neighbors; vertices not reached after `smooth` steps are 0
- `smooth = :nearest`: each vertex gets the value of its nearest source along the edges of the surface (number of edges; vertices at the same distance from two sources may get either value)
- `smooth = 0`: values at the sources only, the other vertices are 0

The values are not interpolated in time: `t` selects one time point.

# Arguments

- `stc::NeuroAnalyzer.SOURCEESTIMATE`: source estimate of a cortical source space (`apply_inverse()`, `import_stc()`)
- `srf::NeuroAnalyzer.SURFACE`: full surface of the hemisphere (vertex numbers as `stc.src.vertices`)
- `space::Union{Nothing, Symbol}=nothing`: space of the source estimate (e.g. `:lh`, `:rh`); `nothing`: the hemisphere of the surface (`header[:hemisphere]` of `import_inflated()`, or the file name `lh.*`, `rh.*`), or the only cortical space of `stc`
- `t::Int64=1`: time point (index of `stc.time`)
- `smooth::Union{Int64, Symbol}=10`: number of smoothing steps, `:nearest` (nearest source) or 0 (sources only)
- `name::Symbol=:stc`: key of the values in `values`

# Returns

- `NeuroAnalyzer.SURFACE`

    stc_surface(stc, srfs; <keyword arguments>)

Map a source estimate onto several surfaces, `srfs[i]` being the surface of the `i`-th cortical space of `stc` (e.g. `[lh, rh]`); keyword arguments as above (without `space`). Use `merge_surfaces()` to draw them together.

# Returns

- `Vector{NeuroAnalyzer.SURFACE}`

# See also

`apply_inverse()`, `plot_surface()`, `plot_stc()`

# Examples

```julia
srf = import_surf("lh.inflated")
srf = stc_surface(stc, srf; t = 10)
plot_surface(srf; values = :stc, gui = false)
```
"""
function stc_surface(
    stc::NA.SOURCEESTIMATE,
    srf::NA.SURFACE;
    space::Union{Nothing, Symbol} = nothing,
    t::Int64 = 1,
    smooth::Union{Int64, Symbol} = 10,
    name::Symbol = :stc,
)::NA.SURFACE
    # validate
    _in(t, (1, length(stc.time)), "t")
    m, s, k = _stc_surface_mat(stc, srf, space, smooth)
    srf_new = deepcopy(srf)
    srf_new.values[name] = Matrix(m * stc.data[s, :, t])
    srf_new.header[:stc] = Dict{Symbol, Any}(
        :space => stc.src.spaces[k],
        :time => stc.time[t],
        :measure => stc.measure,
        :units => stc.units,
        :smooth => smooth,
    )
    push!(
        srf_new.history,
        "stc_surface(STC, SURFACE; space=:$(stc.src.spaces[k]), t=$t, smooth=$(repr(smooth)), name=:$name)",
    )

    return srf_new
end

function stc_surface(
    stc::NA.SOURCEESTIMATE,
    srfs::AbstractVector{NA.SURFACE};
    t::Int64 = 1,
    smooth::Union{Int64, Symbol} = 10,
    name::Symbol = :stc,
)::Vector{NA.SURFACE}
    cortical = findall(==(:surface), stc.src.kind)
    length(srfs) == length(cortical) || throw(
        ArgumentError(
            "Give one surface per cortical space of stc ($(join(":" .* string.(stc.src.spaces[cortical]), ", "))); $(length(srfs)) given.",
        ),
    )
    return [
        stc_surface(
            stc,
            srf;
            space = stc.src.spaces[k],
            t = t,
            smooth = smooth,
            name = name,
        )
        for (srf, k) in zip(srfs, cortical)
    ]
end

# vertices × sources of the space of the surface (sparse), the sources of that space (rows of
# stc.data) and the space (index of stc.src.spaces)
function _stc_surface_mat(
    stc::NA.SOURCEESTIMATE,
    srf::NA.SURFACE,
    space::Union{Nothing, Symbol},
    smooth::Union{Int64, Symbol},
)::Tuple{SparseArrays.SparseMatrixCSC{Float64, Int64}, Vector{Int64}, Int64}
    (smooth === :nearest || (smooth isa Int64 && smooth >= 0)) ||
        throw(ArgumentError("smooth must be ≥ 0 or :nearest."))
    cortical = findall(==(:surface), stc.src.kind)
    isempty(cortical) && throw(ArgumentError("stc has no cortical (surface) source space."))
    k = _stc_space(stc, srf, space, cortical)
    s = findall(==(k), stc.src.space)
    nv = size(srf.vertices, 1)
    v = stc.src.vertices[s]
    maximum(v) <= nv || throw(
        ArgumentError(
            "The surface has $nv vertices, the sources of space :$(stc.src.spaces[k]) vertex numbers up to $(maximum(v)): use the surface of the source space (e.g. ?h.white, ?h.pial, ?h.inflated of the subject).",
        ),
    )
    m = if smooth === :nearest
        _stc_nearest_mat(srf.faces, nv, v)
    elseif smooth == 0
        SparseArrays.sparse(v, 1:length(v), 1.0, nv, length(v))
    else
        _stc_smooth_mat(srf.faces, nv, v, smooth)
    end
    return m, s, k
end

# space of stc (index) of the surface: given, hemisphere of the surface, or the only one
function _stc_space(
    stc::NA.SOURCEESTIMATE,
    srf::NA.SURFACE,
    space::Union{Nothing, Symbol},
    cortical::Vector{Int64},
)::Int64
    names = stc.src.spaces[cortical]
    if isnothing(space)
        hemi = get(srf.header, :hemisphere, "")
        if isempty(hemi)
            f = basename(string(get(srf.header, :file_name, "")))
            hemi = startswith(f, "lh.") ? "lh" : startswith(f, "rh.") ? "rh" : ""
        end
        if !isempty(hemi) && Symbol(hemi) in names
            space = Symbol(hemi)
        elseif length(cortical) == 1
            return cortical[1]
        else
            throw(
                ArgumentError(
                    "Give the space of the surface (space): one of $(join(":" .* string.(names), ", ")).",
                ),
            )
        end
    end
    k = findfirst(==(space), stc.src.spaces)
    (!isnothing(k) && k in cortical) ||
        throw(
            ArgumentError(
                "space must be one of $(join(":" .* string.(names), ", ")) (cortical spaces of stc).",
            ),
        )
    return k
end

# smoothing of MNE-Python (_surf_upsampling_mat): vertices × sources (sparse); e: edges of the
# mesh with the vertices themselves; at each step the vertices with values are averaged over
# their neighbors with values
function _stc_smooth_mat(
    faces::AbstractMatrix{<:Integer},
    nv::Int64,
    v::AbstractVector{<:Integer},
    steps::Int64,
)::SparseArrays.SparseMatrixCSC{Float64, Int64}
    e = _stc_edges(faces, nv)
    ns = length(v)
    # values at the used vertices (rows: used vertices in increasing order) × sources
    used = sort(unique(v))
    length(used) == ns || throw(ArgumentError("The sources must be different vertices."))
    # row r: vertex used[r] = v[p[r]], the source p[r]
    p = sortperm(v)
    mat = SparseArrays.sparse(1:ns, p, 1.0, ns, ns)
    for _ = 1:steps
        e_use = e[:, used]
        cnt = vec(sum(e_use; dims = 2))
        new = findall(>(0), cnt)
        mat = SparseArrays.spdiagm(0 => 1 ./ cnt[new]) * e_use[new, :] * mat
        used = new
    end
    return SparseArrays.sparse(used, 1:length(used), 1.0, nv, length(used)) * mat
end

# mesh edges with the vertices themselves (sparse, symmetric, ones)
function _stc_edges(
    faces::AbstractMatrix{<:Integer},
    nv::Int64,
)::SparseArrays.SparseMatrixCSC{Float64, Int64}
    f1, f2, f3 = faces[:, 1], faces[:, 2], faces[:, 3]
    return SparseArrays.sparse(
        vcat(f1, f2, f3, f2, f3, f1, 1:nv),
        vcat(f2, f3, f1, f1, f2, f3, 1:nv),
        1.0,
        nv,
        nv,
        (a, b) -> 1.0,
    )
end

# nearest source of each vertex along the edges of the mesh (breadth-first search from all
# sources, in increasing vertex order, as the Dijkstra search of MNE-Python with unit
# weights): vertices × sources (sparse); vertices not connected to a source are 0
function _stc_nearest_mat(
    faces::AbstractMatrix{<:Integer},
    nv::Int64,
    v::AbstractVector{<:Integer},
)::SparseArrays.SparseMatrixCSC{Float64, Int64}
    e = _stc_edges(faces, nv)
    near = zeros(Int64, nv)
    queue = Vector{Int64}(undef, nv)
    head, tail = 1, 0
    for j in sortperm(v)
        near[v[j]] == 0 || continue
        near[v[j]] = j
        tail += 1
        queue[tail] = v[j]
    end
    rv = SparseArrays.rowvals(e)
    while head <= tail
        i = queue[head]
        head += 1
        for r in SparseArrays.nzrange(e, i)
            n = rv[r]
            near[n] == 0 || continue
            near[n] = near[i]
            tail += 1
            queue[tail] = n
        end
    end
    reached = findall(>(0), near)
    return SparseArrays.sparse(reached, near[reached], 1.0, nv, length(v))
end
