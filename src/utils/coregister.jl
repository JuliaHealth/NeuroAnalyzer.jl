export coregister
export coreg_error

# landmarks used for the coregistration
const _COREG_FIDUCIALS = ("nasion", "lpa", "rpa")

"""
    coregister(scalp, lm_mri, dig; <keyword arguments>)

Coregister the digitized head (EEG/MEG measurement, head frame) with the MRI of the subject: find the transform from the head frame to the frame of the MRI surfaces (usually `:tkr`, MRI surface RAS), as `mne coreg`.

1. Fiducials: the digitized landmarks (nasion, LPA, RPA) are fitted to the landmarks of the MRI (`import_landmarks()`, e.g. `*-fiducials.fif`), weighted by `weights`.
2. Iterative closest point (ICP): the head shape points (`kinds`: HPI coils, EEG electrodes, extra points) are fitted to the closest points of the scalp surface, together with the landmarks (fitted to the closest points of the scalp, `fid_match = :nearest`, as in MNE-Python, or to the landmarks of the MRI, `fid_match = :matched`), until the transform changes by less than `tol`.
3. Optionally (`omit`), head shape points farther than `omit` mm from the scalp are omitted (e.g. points on the hair or the nose bridge, moved digitizer) and ICP is repeated.

The head shape points are matched to the closest points of the scalp triangles and ICP is run until it converges; MNE-Python matches the closest vertices and stops when the changes are below 0.2 mm and 0.2°, so its transform can differ by a few mm along the scalp (with a slightly larger distance to the scalp; with the same matching and number of iterations, the transforms agree within about 1 mm).

The transform is rigid (rotation and translation), or with `scale = true` includes a uniform scaling (to fit a template head, e.g. `fsaverage`, to the head of the subject). It maps head coordinates to MRI coordinates; its inverse (`inv(T)`) moves the MRI surfaces, BEM and source spaces to the head frame (`surface_transform()`). The fit can be checked with `coreg_error()`.

# Arguments

- `scalp::NeuroAnalyzer.SURFACE`: scalp surface of the MRI (e.g. `outer_skin.surf`, the scalp of a BEM model, `scalp_surface()`); a dense surface gives a more accurate fit
- `lm_mri::DataFrame`: landmarks in the frame of `scalp` (`import_landmarks()`)
- `dig::DataFrame`: digitized points in the head frame (`import_dig()`)
- `kinds::Vector{String}=["hpi", "eeg", "extra"]`: kinds of the digitized points used as the head shape
- `weights::Dict{String, <:Real}=Dict("nasion" => 10, "lpa" => 1, "rpa" => 1)`: weights of the landmarks (head shape points: weight 1), as in MNE-Python
- `fid_match::Symbol=:nearest`: target of the landmarks during ICP: `:nearest` (closest point of the scalp) or `:matched` (landmarks of the MRI)
- `scale::Bool=false`: fit a uniform scaling as well
- `omit::Union{Nothing, Real}=nothing`: omit head shape points farther than `omit` mm from the scalp after the first fit
- `iterations::Int64=50`: maximum number of ICP iterations
- `tol::Real=1e-3`: convergence: change of the transform (mm) between iterations

# Returns

- `Matrix{Float64}`: 4×4 affine transform (mm → mm) from the head frame to the frame of `scalp`
"""
function coregister(
    scalp::NeuroAnalyzer.SURFACE,
    lm_mri::DataFrame,
    dig::DataFrame;
    kinds::Vector{String} = ["hpi", "eeg", "extra"],
    weights::Dict{String, <:Real} = Dict("nasion" => 10, "lpa" => 1, "rpa" => 1),
    fid_match::Symbol = :nearest,
    scale::Bool = false,
    omit::Union{Nothing, Real} = nothing,
    iterations::Int64 = 50,
    tol::Real = 1e-3,
)::Matrix{Float64}
    # validate
    all(c -> c in names(lm_mri), ("label", "x", "y", "z")) ||
        throw(ArgumentError("lm_mri must have the columns label, x, y, z (import_landmarks())."))
    all(c -> c in names(dig), ("label", "kind", "x", "y", "z")) ||
        throw(ArgumentError("dig must have the columns label, kind, x, y, z (import_dig())."))
    landmarks_frame(lm_mri) === scalp.frame ||
        throw(ArgumentError("lm_mri (:$(landmarks_frame(lm_mri))) and scalp (:$(scalp.frame)) must be in the same frame."))
    landmarks_frame(dig) === :head ||
        throw(ArgumentError("dig must be in the head frame (:$(landmarks_frame(dig)))."))
    iterations > 0 || throw(ArgumentError("iterations must be > 0."))
    _check_var(fid_match, [:nearest, :matched], "fid_match")
    isnothing(omit) || omit > 0 || throw(ArgumentError("omit must be > 0."))

    # landmarks present in both, with their weights
    fid = [l for l in _COREG_FIDUCIALS if l in lm_mri.label && l in dig.label && get(weights, l, 0) > 0]
    length(fid) == 3 ||
        throw(ArgumentError("nasion, LPA and RPA (with weights > 0) must be present in lm_mri and dig."))
    fp = _coreg_xyz(dig, fid)
    fq = _coreg_xyz(lm_mri, fid)
    fw = Float64[weights[l] for l in fid]

    # head shape points
    hsp = _coreg_xyz(dig, dig.label[in(kinds).(dig.kind)])
    size(hsp, 1) >= 3 || throw(ArgumentError("dig must have at least 3 head shape points of kinds $kinds."))

    # 1. fiducials
    T = _coreg_fit(fp, fq, fw; scale = scale)
    # 2. ICP (3. omit distant points and repeat)
    adj = _coreg_adjacency(scalp)
    T = _coreg_icp(T, hsp, fp, fq, fw, scalp, adj; fid_match = fid_match, scale = scale, iterations = iterations, tol = tol)
    if !isnothing(omit)
        d = _coreg_dist(_apply_transform(T, hsp), scalp, adj)
        keep = d .<= omit
        _info("$(count(!, keep)) of $(length(d)) head shape points farther than $omit mm from the scalp omitted")
        count(keep) >= 3 || throw(ArgumentError("fewer than 3 head shape points within $omit mm of the scalp."))
        T = _coreg_icp(T, hsp[keep, :], fp, fq, fw, scalp, adj; fid_match = fid_match, scale = scale, iterations = iterations, tol = tol)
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

Distances of the digitized points, transformed with `T` (`coregister()`, `import_trans()`), to the scalp surface: the fit of a coregistration (MNE-Python: `compute_dig_mri_distances()`).

# Arguments

- `scalp::NeuroAnalyzer.SURFACE`: scalp surface of the MRI
- `dig::DataFrame`: digitized points in the head frame (`import_dig()`)
- `T::AbstractMatrix{<:Real}`: 4×4 transform (mm) from the head frame to the frame of `scalp`
- `kinds::Vector{String}=["cardinal", "hpi", "eeg", "extra"]`: kinds of the points

# Returns

- `DataFrame`: columns `:label`, `:kind`, `:distance` (mm, to the closest point of the scalp)
"""
function coreg_error(
    scalp::NeuroAnalyzer.SURFACE,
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
function _coreg_xyz(df::DataFrame, labels::AbstractVector{<:AbstractString})::Matrix{Float64}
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
    s = scale ? sum(F.S .* LinearAlgebra.diag(D)) / sum(w .* vec(sum(P .^ 2; dims = 2))) : 1.0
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
    scalp::NeuroAnalyzer.SURFACE,
    adj::Vector{Vector{Int64}};
    fid_match::Symbol,
    scale::Bool,
    iterations::Int64,
    tol::Real,
)::Matrix{Float64}
    p = [hsp; fp]
    w = [ones(size(hsp, 1)); fw]
    for _ in 1:iterations
        q = _coreg_closest(_apply_transform(T, hsp), scalp, adj)
        # landmarks: closest points of the scalp or the landmarks of the MRI
        qf = fid_match === :nearest ? _coreg_closest(_apply_transform(T, fp), scalp, adj) : fq
        T_new = _coreg_fit(p, [q; qf], w; scale = scale)
        # change: largest displacement of the head shape points
        ch = maximum(LinearAlgebra.norm.(eachrow(_apply_transform(T_new, hsp) .- _apply_transform(T, hsp))))
        T = T_new
        ch < tol && break
    end
    return T
end

# triangles of each vertex
function _coreg_adjacency(srf::NeuroAnalyzer.SURFACE)::Vector{Vector{Int64}}
    adj = [Int64[] for _ in 1:size(srf.vertices, 1)]
    for (i, f) in enumerate(eachrow(srf.faces)), v in f
        push!(adj[v], i)
    end
    return adj
end

# closest points of the surface: projection on the triangles of the nearest vertex
function _coreg_closest(
    p::AbstractMatrix{<:Real},
    srf::NeuroAnalyzer.SURFACE,
    adj::Vector{Vector{Int64}},
)::Matrix{Float64}
    v = srf.vertices
    q = zeros(size(p, 1), 3)
    Threads.@threads for i in axes(p, 1)
        x = p[i, :]
        k = argmin(vec(sum((v .- x') .^ 2; dims = 2)))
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

_coreg_dist(p::AbstractMatrix{<:Real}, srf::NeuroAnalyzer.SURFACE, adj::Vector{Vector{Int64}})::Vector{Float64} =
    LinearAlgebra.norm.(eachrow(p .- _coreg_closest(p, srf, adj)))

# closest point of triangle abc to point p (Ericson, Real-Time Collision Detection, 5.1.5)
function _closest_point_triangle(
    p::AbstractVector{<:Real},
    a::AbstractVector{<:Real},
    b::AbstractVector{<:Real},
    c::AbstractVector{<:Real},
)::Vector{Float64}
    ab = b .- a
    ac = c .- a
    ap = p .- a
    d1 = LinearAlgebra.dot(ab, ap)
    d2 = LinearAlgebra.dot(ac, ap)
    (d1 <= 0 && d2 <= 0) && return Float64.(a)
    bp = p .- b
    d3 = LinearAlgebra.dot(ab, bp)
    d4 = LinearAlgebra.dot(ac, bp)
    (d3 >= 0 && d4 <= d3) && return Float64.(b)
    vc = d1 * d4 - d3 * d2
    (vc <= 0 && d1 >= 0 && d3 <= 0) && return a .+ (d1 / (d1 - d3)) .* ab
    cp = p .- c
    d5 = LinearAlgebra.dot(ab, cp)
    d6 = LinearAlgebra.dot(ac, cp)
    (d6 >= 0 && d5 <= d6) && return Float64.(c)
    vb = d5 * d2 - d1 * d6
    (vb <= 0 && d2 >= 0 && d6 <= 0) && return a .+ (d2 / (d2 - d6)) .* ac
    va = d3 * d6 - d5 * d4
    (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0) &&
        return b .+ ((d4 - d3) / ((d4 - d3) + (d5 - d6))) .* (c .- b)
    den = 1 / (va + vb + vc)
    return a .+ ab .* (vb * den) .+ ac .* (vc * den)
end
