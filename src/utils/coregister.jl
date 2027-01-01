export coregister
export coreg_error
export locs_project
export locs_project!

# products of 3D vectors given as tuples: no allocations in loops over triangles
_dot3(a::NTuple{3, <:Real}, b::NTuple{3, <:Real}) = a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
_cross3(a::NTuple{3, <:Real}, b::NTuple{3, <:Real}) =
    (a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3], a[1] * b[2] - a[2] * b[1])

# landmarks used for the coregistration
const _COREG_FIDUCIALS = ("nasion", "lpa", "rpa")

"""
    coregister(scalp, lm_mri, dig; <keyword arguments>)

Coregister the digitized head (EEG/MEG measurement, head frame) with the MRI of the subject: find the transform from the head frame to the frame of the MRI surfaces (usually `:tkr`, MRI surface RAS).

1. Fiducials: the digitized landmarks (nasion, LPA, RPA) are fitted to the landmarks of the MRI (`import_landmarks()`, e.g. `*-fiducials.fif`), weighted by `weights`.
2. Iterative closest point (ICP): the head shape points (`kinds`: HPI coils, EEG electrodes, extra points) are fitted to the closest points of the scalp surface, together with the landmarks (fitted to the landmarks of the MRI, `fid_match = :matched`, or to the closest points of the scalp, `fid_match = :nearest`), until the transform changes by less than `tol`.
3. Optionally (`omit`), head shape points farther than `omit` mm from the scalp are omitted (e.g. points on the hair or the nose bridge, moved digitizer) and ICP is repeated.

The head shape points are matched to the closest points of the scalp triangles and ICP is run until it converges.

The transform is rigid (rotation and translation), or with `scale = true` includes a uniform scaling (to fit a template head, e.g. `fsaverage`, to the head of the subject). It maps head coordinates to MRI coordinates; its inverse (`inv(T)`) moves the MRI surfaces, BEM and source spaces to the head frame (`surface_transform()`). The fit can be checked with `coreg_error()`.

# Arguments

- `scalp::NeuroAnalyzer.SURFACE`: scalp surface of the MRI (e.g. `outer_skin.surf`, the scalp of a BEM model, `scalp_surface()`); a dense surface gives a more accurate fit
- `lm_mri::DataFrame`: landmarks in the frame of `scalp` (`import_landmarks()`)
- `dig::DataFrame`: digitized points in the head frame (`import_dig()`)
- `kinds::Vector{String}=["hpi", "eeg", "extra"]`: kinds of the digitized points used as the head shape
- `weights::Dict{String, <:Real}=Dict("nasion" => 10, "lpa" => 1, "rpa" => 1)`: weights of the landmarks (head shape points: weight 1)
- `fid_match::Symbol=:matched`: target of the landmarks during ICP: `:matched` (landmarks of the MRI; they keep the head from rotating along the scalp) or `:nearest` (closest point of the scalp; if the landmarks of the MRI are not reliable)
- `scale::Bool=false`: fit a uniform scaling as well
- `omit::Union{Nothing, Real}=nothing`: omit head shape points farther than `omit` mm from the scalp after the first fit
- `iterations::Int64=50`: maximum number of ICP iterations
- `tol::Real=1e-3`: convergence: change of the transform (mm) between iterations

# Returns

- `Matrix{Float64}`: 4×4 affine transform (mm → mm) from the head frame to the frame of `scalp`

# See also

`coreg_error()`, `head_frame()`, `import_dig()`, `scalp_surface()`, `export_trans()`

# Examples

```julia
scalp = import_surf("lh.seghead"; tkr = true)
lm = import_landmarks("fiducials.fif")
dig = import_dig("raw.fif")
T = coregister(scalp, lm, dig)
coreg_error(scalp, dig, T)
```
"""
function coregister(
    scalp::NA.SURFACE,
    lm_mri::DataFrame,
    dig::DataFrame;
    kinds::Vector{String} = ["hpi", "eeg", "extra"],
    weights::Dict{String, <:Real} = Dict("nasion" => 10, "lpa" => 1, "rpa" => 1),
    fid_match::Symbol = :matched,
    scale::Bool = false,
    omit::Union{Nothing, Real} = nothing,
    iterations::Int64 = 50,
    tol::Real = 1e-3,
)::Matrix{Float64}
    # validate
    all(c -> c in names(lm_mri), ("label", "x", "y", "z")) ||
        throw(
            ArgumentError(
                "lm_mri must have the columns label, x, y, z (import_landmarks()).",
            ),
        )
    all(c -> c in names(dig), ("label", "kind", "x", "y", "z")) ||
        throw(
            ArgumentError("dig must have the columns label, kind, x, y, z (import_dig())."),
        )
    landmarks_frame(lm_mri) === scalp.frame ||
        throw(
            ArgumentError(
                "lm_mri (:$(landmarks_frame(lm_mri))) and scalp (:$(scalp.frame)) must be in the same frame.",
            ),
        )
    landmarks_frame(dig) === :head ||
        throw(ArgumentError("dig must be in the head frame (:$(landmarks_frame(dig)))."))
    iterations > 0 || throw(ArgumentError("iterations must be > 0."))
    _check_var(fid_match, [:nearest, :matched], "fid_match")
    isnothing(omit) || omit > 0 || throw(ArgumentError("omit must be > 0."))

    # landmarks present in both, with their weights
    fid = [
        l for l in _COREG_FIDUCIALS if
        l in lm_mri.label && l in dig.label && get(weights, l, 0) > 0
    ]
    length(fid) == 3 ||
        throw(
            ArgumentError(
                "nasion, LPA and RPA (with weights > 0) must be present in lm_mri and dig.",
            ),
        )
    fp = _coreg_xyz(dig, fid)
    fq = _coreg_xyz(lm_mri, fid)
    fw = Float64[weights[l] for l in fid]

    # head shape points
    hsp = _coreg_xyz(dig, dig.label[in(kinds).(dig.kind)])
    size(hsp, 1) >= 3 ||
        throw(ArgumentError("dig must have at least 3 head shape points of kinds $kinds."))

    # 1. fiducials
    T = _coreg_fit(fp, fq, fw; scale = scale)
    # 2. ICP (3. omit distant points and repeat)
    adj = _coreg_adjacency(scalp)
    T = _coreg_icp(
        T,
        hsp,
        fp,
        fq,
        fw,
        scalp,
        adj;
        fid_match = fid_match,
        scale = scale,
        iterations = iterations,
        tol = tol,
    )
    if !isnothing(omit)
        d = _coreg_dist(_apply_transform(T, hsp), scalp, adj)
        keep = d .<= omit
        _info(
            "$(count(!, keep)) of $(length(d)) head shape points farther than $omit mm from the scalp omitted",
        )
        count(keep) >= 3 || throw(
            ArgumentError("fewer than 3 head shape points within $omit mm of the scalp."),
        )
        T = _coreg_icp(
            T,
            hsp[keep, :],
            fp,
            fq,
            fw,
            scalp,
            adj;
            fid_match = fid_match,
            scale = scale,
            iterations = iterations,
            tol = tol,
        )
    end
    d = _coreg_dist(_apply_transform(T, hsp), scalp, adj)
    _info(
        "Head shape points to the scalp: mean $(round(sum(d) / length(d); digits = 2)) mm, " *
        "median $(round(sort(d)[(length(d) + 1) ÷ 2]; digits = 2)) mm, max $(round(maximum(d); digits = 2)) mm",
    )
    return T
end

"""
    coreg_error(scalp, dig, T; <keyword arguments>)

Distances of the digitized points, transformed with `T` (`coregister()`, `import_trans()`), to the scalp surface: the fit of a coregistration.

# Arguments

- `scalp::NeuroAnalyzer.SURFACE`: scalp surface of the MRI
- `dig::DataFrame`: digitized points in the head frame (`import_dig()`)
- `T::AbstractMatrix{<:Real}`: 4×4 transform (mm) from the head frame to the frame of `scalp`
- `kinds::Vector{String}=["cardinal", "hpi", "eeg", "extra"]`: kinds of the points

# Returns

- `DataFrame`: columns `:label`, `:kind`, `:distance` (mm, to the closest point of the scalp)

# See also

`coregister()`, `import_dig()`
"""
function coreg_error(
    scalp::NA.SURFACE,
    dig::DataFrame,
    T::AbstractMatrix{<:Real};
    kinds::Vector{String} = ["cardinal", "hpi", "eeg", "extra"],
)::DataFrame
    (size(T) == (4, 4) && all(isfinite, T) && T[4, :] == [0, 0, 0, 1]) ||
        throw(ArgumentError("T must be a 4×4 affine transform (last row [0 0 0 1])."))
    d = dig[in(kinds).(dig.kind), :]
    DataFrames.nrow(d) > 0 || throw(ArgumentError("dig has no points of kinds $kinds."))
    p = _apply_transform(T, Float64.(Matrix(d[:, [:x, :y, :z]])))
    return DataFrame(
        :label => d.label,
        :kind => d.kind,
        :distance => _coreg_dist(p, scalp, _coreg_adjacency(scalp)),
    )
end

# coordinates (n × 3) of the labelled points, in the order of `labels`
function _coreg_xyz(
    df::DataFrame,
    labels::AbstractVector{<:AbstractString},
)::Matrix{Float64}
    idx = [findfirst(==(l), df.label) for l in labels]
    return Float64.(Matrix(df[idx, [:x, :y, :z]]))
end

# weighted least-squares transform mapping p onto q (Kabsch; with uniform scaling: Umeyama)
function _coreg_fit(
    p::AbstractMatrix{<:Real},
    q::AbstractMatrix{<:Real},
    w::AbstractVector{<:Real};
    scale::Bool = false,
)::Matrix{Float64}
    w = w ./ sum(w)
    mp = vec(sum(p .* w; dims = 1))
    mq = vec(sum(q .* w; dims = 1))
    P = p .- mp'
    Q = q .- mq'
    H = P' * (Q .* w)
    F = LinearAlgebra.svd(H)
    d = sign(LinearAlgebra.det(F.V * F.U'))
    D = LinearAlgebra.Diagonal([1.0, 1.0, d == 0 ? 1.0 : d])
    R = F.V * D * F.U'
    s =
        scale ? sum(F.S .* LinearAlgebra.diag(D)) / sum(w .* vec(sum(P .^ 2; dims = 2))) :
        1.0
    t = mq .- s .* (R * mp)
    return [s .* R t; 0 0 0 1]
end

# ICP: head shape points → closest points of the scalp, with the landmarks
function _coreg_icp(
    T::Matrix{Float64},
    hsp::Matrix{Float64},
    fp::Matrix{Float64},
    fq::Matrix{Float64},
    fw::Vector{Float64},
    scalp::NA.SURFACE,
    adj::Vector{Vector{Int64}};
    fid_match::Symbol,
    scale::Bool,
    iterations::Int64,
    tol::Real,
)::Matrix{Float64}
    p = [hsp; fp]
    w = [ones(size(hsp, 1)); fw]
    for _ = 1:iterations
        q = _coreg_closest(_apply_transform(T, hsp), scalp, adj)
        # landmarks: closest points of the scalp or the landmarks of the MRI
        qf =
            fid_match === :nearest ? _coreg_closest(_apply_transform(T, fp), scalp, adj) :
            fq
        T_new = _coreg_fit(p, [q; qf], w; scale = scale)
        # change: largest displacement of the head shape points
        ch = maximum(
            LinearAlgebra.norm.(
                eachrow(_apply_transform(T_new, hsp) .- _apply_transform(T, hsp)),
            ),
        )
        T = T_new
        ch < tol && break
    end
    return T
end

# triangles of each vertex
function _coreg_adjacency(srf::NA.SURFACE)::Vector{Vector{Int64}}
    adj = [Int64[] for _ = 1:size(srf.vertices, 1)]
    for (i, f) in enumerate(eachrow(srf.faces)), v in f
        push!(adj[v], i)
    end
    return adj
end

# index of the vertex nearest to the point `p` and its squared distance
function _nearest_vertex(
    v::AbstractMatrix{<:Real},
    p::AbstractVector{<:Real},
)::Tuple{Int64, Float64}
    k, best = 1, Inf
    p1, p2, p3 = p[1], p[2], p[3]
    @inbounds for i in axes(v, 1)
        d = (v[i, 1] - p1)^2 + (v[i, 2] - p2)^2 + (v[i, 3] - p3)^2
        d < best && (best = d; k = i)
    end
    return k, best
end

# closest points of the surface: projection on the triangles of the nearest vertex
function _coreg_closest(
    p::AbstractMatrix{<:Real},
    srf::NA.SURFACE,
    adj::Vector{Vector{Int64}},
)::Matrix{Float64}
    v = srf.vertices
    q = zeros(size(p, 1), 3)
    Threads.@threads for i in axes(p, 1)
        x = p[i, :]
        k = _nearest_vertex(v, x)[1]
        best = v[k, :]
        bd = sum((best .- x) .^ 2)
        for t in adj[k]
            f = srf.faces[t, :]
            c = _closest_point_triangle(x, v[f[1], :], v[f[2], :], v[f[3], :])
            dc = sum((c .- x) .^ 2)
            dc < bd && (best = c; bd = dc)
        end
        q[i, :] = best
    end
    return q
end

_coreg_dist(
    p::AbstractMatrix{<:Real},
    srf::NA.SURFACE,
    adj::Vector{Vector{Int64}},
)::Vector{Float64} =
    LinearAlgebra.norm.(eachrow(p .- _coreg_closest(p, srf, adj)))

# closest point of triangle abc to point p
_closest_point_triangle(
    p::AbstractVector{<:Real},
    a::AbstractVector{<:Real},
    b::AbstractVector{<:Real},
    c::AbstractVector{<:Real},
)::Vector{Float64} = collect(
    _closest_on_tri(
        ntuple.(
            (
                k -> Float64(p[k]),
                k -> Float64(a[k]),
                k -> Float64(b[k]),
                k -> Float64(c[k]),
            ),
            3,
        )...,
    ),
)

"""
    locs_project(locs, scalp, T; <keyword arguments>)

Project channel locations (e.g. EEG electrodes of a template montage, or digitized positions) onto the scalp surface of an MRI. The locations are transformed with `T` to the frame of `scalp`, projected and transformed back, so they keep their frame and unit.

- `:closest`: closest point of the scalp
- `:radial`: intersection of the scalp with the line from the center of the scalp through the location (keeps the arrangement of template montages)

Typical transforms: `coregister()` (digitized positions, head frame → MRI) or `inv(head_frame(lm_mri))` (template positions in the head frame of their landmarks, e.g. `standard_1005.elc` moved with `locs_transform(locs, head_frame(lm_elc))`, → MRI of the subject, using the landmarks of the MRI).

# Arguments

- `locs::DataFrame`: channel locations
- `scalp::NeuroAnalyzer.SURFACE`: scalp surface (e.g. `outer_skin.surf`, the scalp of a BEM model)
- `T::AbstractMatrix{<:Real}`: 4×4 transform (mm) from the frame of the locations to the frame of `scalp`
- `method::Symbol=:closest`: `:closest` or `:radial`
- `labels::Union{Nothing, Vector{String}}=nothing`: labels of the channels to project; `nothing`: all channels with a position
- `unit::Union{Nothing, String}=nothing`: unit of the locations: `"m"`, `"cm"` or `"mm"`; `nothing`: guessed from the size of the head (see `locs_coord()`)

# Returns

- `DataFrame`
"""
function locs_project(
    locs::DataFrame,
    scalp::NA.SURFACE,
    T::AbstractMatrix{<:Real};
    method::Symbol = :closest,
    labels::Union{Nothing, Vector{String}} = nothing,
    unit::Union{Nothing, String} = nothing,
)::DataFrame
    _check_transform(T)
    _check_var(method, [:closest, :radial], "method")
    u = isnothing(unit) ? _locs_guess_unit(locs) : unit
    _check_var(u, ["m", "cm", "mm"], "unit")
    s = u == "m" ? 1000.0 : u == "cm" ? 10.0 : 1.0
    xyz = Float64.(Matrix(locs[:, [:loc_x, :loc_y, :loc_z]]))
    sel = [!all(iszero, r) for r in eachrow(xyz)]
    isnothing(labels) || (sel .&= in(labels).(String.(locs[!, :label])))
    any(sel) || throw(ArgumentError("No channels with a position to project."))

    # → frame of the scalp (mm), project, → back
    p = _apply_transform(T, s .* xyz[sel, :])
    q = if method === :closest
        _coreg_closest(p, scalp, _coreg_adjacency(scalp))
    else
        c = vec(sum(scalp.vertices; dims = 1)) ./ size(scalp.vertices, 1)
        _surface_radial(p, c, scalp)
    end
    d = LinearAlgebra.norm.(eachrow(q .- p))
    _info(
        "$(count(sel)) channels projected onto the scalp ($method): mean distance " *
        "$(round(sum(d) / length(d); digits = 2)) mm, max $(round(maximum(d); digits = 2)) mm",
    )
    xyz[sel, :] = _apply_transform(inv(Matrix{Float64}(T)), q) ./ s
    locs_new = deepcopy(locs)
    locs_new[!, :loc_x] = xyz[:, 1]
    locs_new[!, :loc_y] = xyz[:, 2]
    locs_new[!, :loc_z] = xyz[:, 3]
    _locs_convert!(locs_new; from = :cart, to = [:sph, :pol])
    _locs_remove_nans!(locs_new)
    return locs_new
end

"""
    locs_project!(obj, scalp, T; <keyword arguments>)

Project the locations of the EEG channels of `obj` onto the scalp surface of an MRI in-place. The unit and coordinate system of the locations are kept (`locs_coord()`).

- `:closest`: closest point of the scalp
- `:radial`: intersection of the scalp with the line from the center of the scalp through the location (keeps the arrangement of template montages)

Typical transforms: `coregister()` (digitized positions, head frame → MRI) or `inv(head_frame(lm_mri))` (template positions in the head frame of their landmarks, e.g. `standard_1005.elc` moved with `locs_transform(locs, head_frame(lm_elc))`, → MRI of the subject, using the landmarks of the MRI).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: modified in-place
- `scalp::NeuroAnalyzer.SURFACE`: scalp surface
- `T::AbstractMatrix{<:Real}`: 4×4 transform (mm) from the frame of the locations to the frame of `scalp`
- `method::Symbol=:closest`: `:closest` or `:radial`

# Returns

- `Nothing`

# See also

`coregister()`, `head_frame()`, `locs_transform()`
"""
function locs_project!(
    obj::NA.NEURO,
    scalp::NA.SURFACE,
    T::AbstractMatrix{<:Real};
    method::Symbol = :closest,
)::Nothing
    DataFrames.nrow(obj.locs) > 0 || throw(ArgumentError("OBJ has no channel locations."))
    c = locs_coord(obj)
    isempty(c.unit) &&
        throw(
            ArgumentError(
                "The unit of the channel locations is unknown; set it with edit!(obj, :locs; unit = unit).",
            ),
        )
    eeg = get_channel(obj; type = "eeg")
    isempty(eeg) && throw(ArgumentError("OBJ has no EEG channels."))
    obj.locs[!, :] =
        locs_project(obj.locs, scalp, T; method = method, labels = eeg, unit = c.unit)[!, :]
    _history!(obj, "locs_project!", (; T = T, method = method))
    return nothing
end

"""
    locs_project(obj, scalp, T; <keyword arguments>)

Return a copy of `obj` with the locations of the EEG channels projected onto the scalp surface of an MRI. The unit and coordinate system of the locations are kept (`locs_coord()`).

- `:closest`: closest point of the scalp
- `:radial`: intersection of the scalp with the line from the center of the scalp through the location (keeps the arrangement of template montages)

Typical transforms: `coregister()` (digitized positions, head frame → MRI) or `inv(head_frame(lm_mri))` (template positions in the head frame of their landmarks, e.g. `standard_1005.elc` moved with `locs_transform(locs, head_frame(lm_elc))`, → MRI of the subject, using the landmarks of the MRI).

# Arguments

- `obj::NeuroAnalyzer.NEURO`
- `scalp::NeuroAnalyzer.SURFACE`: scalp surface
- `T::AbstractMatrix{<:Real}`: 4×4 transform (mm) from the frame of the locations to the frame of `scalp`
- `method::Symbol=:closest`: `:closest` or `:radial`

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`coregister()`, `head_frame()`, `locs_transform()`
"""
function locs_project(
    obj::NA.NEURO,
    scalp::NA.SURFACE,
    T::AbstractMatrix{<:Real};
    method::Symbol = :closest,
)::NA.NEURO
    obj_new = deepcopy(obj)
    locs_project!(obj_new, scalp, T; method = method)
    return obj_new
end

# intersection of a closed surface with the rays from c through the points p (farthest
# intersection; Möller-Trumbore); points without an intersection are kept
function _surface_radial(
    p::AbstractMatrix{<:Real},
    c::AbstractVector{<:Real},
    srf::NA.SURFACE,
)::Matrix{Float64}
    v = srf.vertices
    q = Matrix{Float64}(p)
    Threads.@threads for i in axes(p, 1)
        d = p[i, :] .- c
        LinearAlgebra.norm(d) > 0 || continue
        d ./= LinearAlgebra.norm(d)
        best = -Inf
        d1, d2, d3 = d
        @inbounds for j in axes(srf.faces, 1)
            f1, f2, f3 = srf.faces[j, 1], srf.faces[j, 2], srf.faces[j, 3]
            a = (v[f1, 1], v[f1, 2], v[f1, 3])
            e1 = (v[f2, 1] - a[1], v[f2, 2] - a[2], v[f2, 3] - a[3])
            e2 = (v[f3, 1] - a[1], v[f3, 2] - a[2], v[f3, 3] - a[3])
            h = _cross3((d1, d2, d3), e2)
            det = _dot3(e1, h)
            abs(det) < 1e-12 && continue
            s = (c[1] - a[1], c[2] - a[2], c[3] - a[3])
            u = _dot3(s, h) / det
            (u < 0 || u > 1) && continue
            qv = _cross3(s, e1)
            w = _dot3((d1, d2, d3), qv) / det
            (w < 0 || u + w > 1) && continue
            t = _dot3(e2, qv) / det
            t > best && (best = t)
        end
        isfinite(best) && best > 0 && (q[i, :] = c .+ best .* d)
    end
    return q
end
