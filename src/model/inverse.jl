export inverse_operator
export apply_inverse

"""
    inverse_operator(fwd, nc; <keyword arguments>)

Compute the inverse operator of the minimum-norm methods (MNE, dSPM, sLORETA) from a forward solution and a noise covariance. The source estimates are computed with `apply_inverse()`.

1. Orientation: `fixed = true`: one dipole per source along the normal of the cortex; otherwise three dipoles per source: with `loose` < 1, along the local surface frame of each source (two tangential directions and the normal) with the tangential components weighted by `loose` (orientation prior); `loose = 1`: free orientation (x, y, z of the frame of the forward solution). Volume source spaces have no normals: `loose = 1` (free orientation) only.
2. Depth weighting (`depth` > 0): the sources are weighted by `(1 / ‖Gₖ‖²)^depth` (squared spectral norm of the lead field of each source; gradiometers only, otherwise magnetometers, otherwise EEG), limited to `limit`² times the weight of the most superficial source, to reduce the bias of the minimum-norm estimate towards superficial sources.
3. Whitening: the lead field is whitened (`whitener()`: projectors `proj`, EEG average reference, rank of the noise covariance); EEG channels are always average-referenced.
4. Source covariance: depth weighting × orientation prior, scaled so that the trace of the whitened and weighted lead field `W G R Gᵀ Wᵀ` equals the rank of the noise covariance.
5. SVD of the whitened and weighted lead field `W G R^(1/2) = U diag(s) Vᵀ`.

The channels are those of the forward solution and the noise covariance (`ch`), without the bad channels of the forward solution (`fwd.header[:bads]`) and of the noise covariance (`nc.header[:bads]`). The forward solution is in SI units, the noise covariance and the data in the units of NeuroAnalyzer (μV, fT, fT/cm); the estimates are in A·m.

# Arguments

- `fwd::NeuroAnalyzer.FORWARD`: forward solution (`forward()`, `import_fwd()`), free orientation (a fixed-orientation forward solution gives a fixed-orientation inverse operator)
- `nc::NeuroAnalyzer.NOISECOV`: noise covariance (`noise_cov()`, `import_cov()`)
- `ch::Union{Nothing, Vector{String}}=nothing`: channels; `nothing`: all good channels of `fwd` that are in `nc`
- `proj::Union{Nothing, AbstractMatrix{<:Real}}=nothing`: projector (channels × channels, in the order of `ch` and the units of the data), e.g. SSP projectors
- `loose::Real=0.2`: weight of the tangential components (0–1; 0: fixed orientation, 1: free orientation); `1` for volume and discrete source spaces without normals
- `depth::Real=0.8`: exponent of the depth weighting (0: none)
- `fixed::Bool=false`: fixed orientation (along the normals; same as `loose = 0`)
- `limit::Real=10.0`: upper bound of the depth weighting (ratio of the weights of the deepest and the most superficial source: `limit`²)
- `rank::Union{Nothing, AbstractDict}=nothing`: rank of the noise covariance of each channel group (`whitener()`)
- `use_cps::Bool=true`: use the normals of the cortical patches (`fwd.src.header[:patch_normals]`, source spaces with patch information, `import_src()`) for the fixed orientations and the local surface frames; otherwise (or without patch information) the normals of the sources

# Returns

- `NeuroAnalyzer.INVERSE`

# See also

`forward()`, `forward_eeg()`, `apply_inverse()`, `noise_cov()`, `export_inv()`

# Examples

```julia
fwd = import_fwd("fwd.fif")
nc = noise_cov(meg; ch = "meg", seg = (-0.2, 0))
inv = inverse_operator(fwd, nc)
stc = apply_inverse(inv, erf; method = :dspm)
```
"""
function inverse_operator(
    fwd::NA.FORWARD,
    nc::NA.NOISECOV;
    ch::Union{Nothing, Vector{String}} = nothing,
    proj::Union{Nothing, AbstractMatrix{<:Real}} = nothing,
    loose::Real = 0.2,
    depth::Real = 0.8,
    fixed::Bool = false,
    limit::Real = 10.0,
    rank::Union{Nothing, AbstractDict} = nothing,
    use_cps::Bool = true,
)::NA.INVERSE
    # validate
    0 <= loose <= 1 || throw(ArgumentError("loose must be in [0, 1]."))
    depth >= 0 || throw(ArgumentError("depth must be ≥ 0."))
    limit > 1 || throw(ArgumentError("limit must be > 1."))
    (fixed || loose == 0 || fwd.orientation === :fixed) && (fixed = true; loose = 0.0)
    src = fwd.src
    nsrc = size(src.pos, 1)
    has_nn = [k in (:surface, :discrete) for k in src.kind][src.space]
    if loose < 1 && !all(has_nn)
        throw(
            ArgumentError(
                "loose < 1 and fixed orientations need source spaces with normals (surface, discrete); use loose = 1 for volume source spaces.",
            ),
        )
    end

    # channels: forward solution ∩ noise covariance, without bad channels
    bads = union(
        String.(get(fwd.header, :bads, String[])),
        String.(get(nc.header, :bads, String[])),
    )
    if isnothing(ch)
        ch = [l for l in fwd.labels if l in nc.labels && !(l in bads)]
    else
        missing_ch = setdiff(ch, fwd.labels) ∪ setdiff(ch, nc.labels)
        isempty(missing_ch) ||
            throw(
                ArgumentError(
                    "Channels not in the forward solution or the noise covariance: $(join(missing_ch, ", ")).",
                ),
            )
    end
    isempty(ch) && throw(
        ArgumentError("No channels in both the forward solution and the noise covariance."),
    )
    isnothing(proj) || size(proj) == (length(ch), length(ch)) ||
        throw(ArgumentError("proj must be $(length(ch)) × $(length(ch)) (channels of ch)."))
    rows = [findfirst(==(l), fwd.labels) for l in ch]
    types = fwd.channel_type[rows]
    G = fwd.gain[rows, :]

    # depth prior (SI lead field of one channel type, as MNE-Python), per source
    w_depth = ones(nsrc)
    if depth > 0
        sel = findall(==("grad"), types)
        isempty(sel) && (sel = findall(==("mag"), types))
        isempty(sel) && (sel = findall(==("eeg"), types))
        isempty(sel) && (sel = collect(eachindex(types)))
        Gd = G[sel, :]
        d = if fwd.orientation === :free
            # squared spectral norm of the 3 columns of each source
            [LinearAlgebra.opnorm(Gd[:, (3k - 2):(3k)])^2 for k = 1:nsrc]
        else
            vec(sum(abs2, Gd; dims = 1))
        end
        w = 1 ./ d
        ws = sort(w)
        lim = ws[end]
        if ws[end] > limit^2 * ws[1]
            lim = ws[findfirst(>(limit^2 * ws[1]), ws)]
        end
        w_depth = min.(w ./ lim, 1) .^ depth
    end

    # orientation: fixed (normals), loose (local surface frame), free (x, y, z)
    nn = _src_normals(src, use_cps)
    if fixed
        source_nn = Matrix{Float64}(nn)
        Gs =
            fwd.orientation === :fixed ? G :
            reduce(hcat, [G[:, (3k - 2):(3k)] * nn[k, :] for k = 1:nsrc])
        prior = w_depth
    elseif loose < 1
        source_nn = zeros(3 * nsrc, 3)
        Gs = similar(G)
        for k = 1:nsrc
            R = _normal_orth(nn[k, :])
            source_nn[(3k - 2):(3k), :] = R
            Gs[:, (3k - 2):(3k)] = G[:, (3k - 2):(3k)] * R'
        end
        prior = repeat(w_depth; inner = 3) .* repeat([loose, loose, 1.0], nsrc)
    else
        source_nn = repeat(Matrix{Float64}(LinearAlgebra.I, 3, 3), nsrc)
        Gs = G
        prior = repeat(w_depth; inner = 3)
    end

    # whitened lead field (NeuroAnalyzer units of the data), source covariance, SVD
    scale = _fwd_to_na(fwd)[rows]
    nc_ch = nc
    wt = whitener(nc_ch; ch = ch, proj = proj, avg_ref = true, rank = rank)
    Gw = wt.W * (Gs .* scale)
    source_std = sqrt.(prior)
    Gw = Gw .* source_std'
    n_nzero = size(wt.W, 1)
    sc = sqrt(n_nzero / sum(abs2, Gw))
    source_std .*= sc
    Gw .*= sc
    F = LinearAlgebra.svd(Gw)

    idx = [findfirst(==(l), nc.labels) for l in ch]
    noise = NA.NOISECOV(
        nc.cov[idx, idx],
        copy(ch),
        nc.channel_type[idx],
        nc.units[idx],
        nc.nfree,
        nc.method,
        nc.shrinkage,
        nc.reg,
        copy(nc.header),
        copy(nc.history),
    )
    orientation = fixed ? :fixed : :free
    _info(
        "Inverse operator: $(length(ch)) channels, $nsrc sources, " *
        (fixed ? "fixed" : loose < 1 ? "loose ($loose)" : "free") * " orientation, " *
        "depth $(depth), rank $n_nzero",
    )
    header = Dict{Symbol, Any}(
        :methods => [
            m for (m, t) in (("MEG", ("mag", "grad")), ("EEG", ("eeg",))) if
            any(in(t), types)
        ],
        :depth_prior =>
            depth > 0 ? (fixed ? w_depth : repeat(w_depth; inner = 3)) : nothing,
        :orient_prior => fixed ? nothing : repeat([loose, loose, 1.0], nsrc),
        :proj => isnothing(proj) ? nothing : Matrix{Float64}(proj),
        :rank => n_nzero,
        :n_nzero => n_nzero,
        :noise_rank => wt.rank,
        :limit => Float64(limit),
        :mri_head_t => get(fwd.header, :mri_head_t, nothing),
        :dev_head_t => get(fwd.header, :dev_head_t, nothing),
        :ch_info => haskey(fwd.header, :ch_info) ? fwd.header[:ch_info][rows] : nothing,
        :use_cps => use_cps && haskey(src.header, :patch_normals),
        :units => "A·m",
    )
    return NA.INVERSE(
        copy(ch),
        types,
        src,
        orientation,
        Float64(loose),
        Float64(depth),
        source_nn,
        source_std .^ 2,
        wt.W,
        Matrix(F.U'),
        F.S,
        Matrix(F.V),
        noise,
        fwd.frame,
        header,
        [
            "inverse_operator(FWD, NC; loose = $loose, depth = $depth, fixed = $fixed, limit = $limit, use_cps = $use_cps)",
        ],
    )
end

# normals of the sources: of the cortical patches (use_cps, patch information) or of the sources
_src_normals(src::NA.SOURCESPACE, use_cps::Bool)::Matrix{Float64} =
    use_cps && haskey(src.header, :patch_normals) &&
    size(src.header[:patch_normals]) == size(src.normals) ?
    Matrix{Float64}(src.header[:patch_normals]) : Matrix{Float64}(src.normals)

# orthonormal local frame of a source with the normal nn (as _normal_orth() of MNE-Python):
# rows: two tangential directions and the normal
function _normal_orth(nn::AbstractVector{<:Real})::Matrix{Float64}
    n = nn ./ LinearAlgebra.norm(nn)
    e = LinearAlgebra.eigen(
        LinearAlgebra.Symmetric(Matrix{Float64}(LinearAlgebra.I, 3, 3) .- n * n'),
    )
    u = e.vectors[:, [3, 2, 1]]
    s = sign(LinearAlgebra.dot(n, u[:, 3]))
    u = u .* (s == 0 ? 1 : s)
    return permutedims(u)
end

"""
    apply_inverse(inv, obj; <keyword arguments>)

Apply an inverse operator (`inverse_operator()`, `import_inv()`) to EEG/MEG data and return the source estimate.

- `:mne`: minimum-norm estimate, `K = R^(1/2) V diag(s / (s² + λ)) Uᵀ W` (current, A·m)
- `:dspm`: dynamic statistical parametric map: the MNE divided by its noise standard deviation at each source (noise-normalized, unitless)
- `:sloreta`: standardized low-resolution electromagnetic tomography: the MNE divided by the square root of its resolution (unitless)
- `:eloreta`: exact low-resolution electromagnetic tomography: a minimum-norm estimate with source weights fitted iteratively (up to `eloreta_iter` iterations, until the relative change of the weights is < `eloreta_eps`) so that the resolution is the same at all sources, without depth weighting (A·m); free and loose orientations: a 3 × 3 weight matrix per source, or one weight for its three components (`force_equal = true`); the weights depend on `λ` and are stored in the inverse operator for later calls

`λ` is the regularization parameter, `1 / SNR²` for the expected signal-to-noise ratio (amplitude) of the data: 1/9 (SNR = 3) for averaged responses, 1 (SNR = 1) for single epochs and continuous data.

The noise covariance of an average of `nave` epochs is the noise covariance of single epochs divided by `nave`: the dSPM and sLORETA values increase with the square root of `nave` (the MNE does not depend on it). For averaged data (`average_epochs()`: the average is epoch 1), `nave` is the number of averaged epochs.

Orientations of free and loose inverse operators (`pick_ori`):

- `nothing`: the amplitude of the three components at each source (unsigned)
- `:normal`: the component along the normal of the cortex (signed; surface source spaces only)
- `:vector`: the three components (x, y, z of the frame of the inverse operator; vector source estimate)

# Arguments

- `inv::NeuroAnalyzer.INVERSE`
- `obj::NeuroAnalyzer.NEURO`: data with all channels of the inverse operator (`inv.labels`), in μV (EEG), fT (magnetometers, axial gradiometers), fT/cm (planar gradiometers)
- `method::Symbol=:dspm`: `:mne`, `:dspm`, `:sloreta` or `:eloreta`
- `λ::Real=1/9`: regularization (`1 / SNR²`)
- `pick_ori::Union{Nothing, Symbol}=nothing`: `nothing`, `:normal` or `:vector`
- `ep::Union{Int64, AbstractVector{<:Integer}, Symbol}=1`: epoch, several epochs (e.g. `2:nepochs(obj)`) or `:all`; continuous data: 1
- `seg::Union{Nothing, Tuple{Real, Real}}=nothing`: time window (s, of the epoch time `obj.epoch_time`), e.g. a part of a continuous recording; `nothing`: whole epochs
- `nave::Union{Nothing, Int64}=nothing`: number of averaged epochs (all epochs of `ep`); `nothing`: `nepochs(obj) - 1` for averaged data (`average_epochs()`, epoch 1), otherwise 1
- `eloreta_iter::Int64=20`: maximum number of iterations of eLORETA
- `eloreta_eps::Real=1e-6`: convergence of eLORETA (relative change of the weights)
- `force_equal::Bool=false`: eLORETA: one weight for the three components of each source

# Returns

- `Union{NeuroAnalyzer.SOURCEESTIMATE, Vector{NeuroAnalyzer.SOURCEESTIMATE}}`: one source estimate (`ep`: one epoch) or one per epoch (`ep`: several epochs, `:all`), with the time of the epoch (`obj.epoch_time`, within `seg`)

# Notes

The inverse kernel is computed once and applied to all epochs. Single epochs and continuous data have a lower signal-to-noise ratio than averages: use `λ = 1`. Source estimates of long recordings are large (sources × time points; e.g. 8000 sources × 600 s at 1000 Hz: 38 GB): use `seg` to estimate time windows, or downsample the data first (`resample()`).

# See also

`inverse_operator()`, `import_inv()`, `plot_stc()`, `stc_surface()`

# Examples

```julia
inv = import_inv("inv.fif")
stc = apply_inverse(inv, erf; method = :dspm, seg = (0, 0.3))
plot_stc(stc, import_surf("lh.inflated"); gui = false)
```
"""
function apply_inverse(
    inv::NA.INVERSE,
    obj::NA.NEURO;
    method::Symbol = :dspm,
    λ::Real = 1 / 9,
    pick_ori::Union{Nothing, Symbol} = nothing,
    ep::Union{Int64, AbstractVector{<:Integer}, Symbol} = 1,
    seg::Union{Nothing, Tuple{Real, Real}} = nothing,
    nave::Union{Nothing, Int64} = nothing,
    eloreta_iter::Int64 = 20,
    eloreta_eps::Real = 1e-6,
    force_equal::Bool = false,
)::Union{NA.SOURCEESTIMATE, Vector{NA.SOURCEESTIMATE}}
    # validate
    if ep isa Symbol
        ep === :all ||
            throw(ArgumentError("ep must be an epoch number, a vector of epochs or :all."))
        eps_ = collect(1:nepochs(obj))
    else
        eps_ = collect(Int64, vcat(ep))
        isempty(eps_) && throw(ArgumentError("ep must not be empty."))
    end
    _check_epochs(obj, eps_)
    idx = [findfirst(==(l), labels(obj)) for l in inv.labels]
    any(isnothing, idx) &&
        throw(
            ArgumentError(
                "Channels of the inverse operator not in OBJ: $(join(inv.labels[isnothing.(idx)], ", ")).",
            ),
        )
    t = obj.epoch_time
    tidx = if isnothing(seg)
        collect(eachindex(t))
    else
        seg[1] < seg[2] || throw(ArgumentError("seg[1] must be < seg[2]."))
        findall(x -> seg[1] <= x <= seg[2], t)
    end
    isempty(tidx) &&
        throw(ArgumentError("No samples in seg $seg (epoch time $(t[1])-$(t[end]) s)."))
    !isnothing(nave) && nave < 1 && throw(ArgumentError("nave must be ≥ 1."))
    dt = get(obj.header.recording, :data_type, "")
    nave_ep(e) =
        !isnothing(nave) ? nave :
        (dt in ("erp", "erf") && e == 1 && nepochs(obj) > 1) ? nepochs(obj) - 1 : 1

    # kernel: once for all epochs
    kern = _inverse_kernel(
        inv;
        method = method,
        λ = λ,
        pick_ori = pick_ori,
        eloreta_iter = eloreta_iter,
        eloreta_eps = eloreta_eps,
        force_equal = force_equal,
    )
    el =
        method === :eloreta ?
        ", eloreta_iter = $eloreta_iter, eloreta_eps = $eloreta_eps, force_equal = $force_equal" :
        ""
    stcs = NA.SOURCEESTIMATE[]
    for e in eps_
        stc = _apply_kernel(kern, inv, view(obj.data, idx, tidx, e), t[tidx], nave_ep(e))
        stc.header[:epoch] = e
        push!(
            stc.history,
            "apply_inverse(INV, OBJ; method = :$method, λ = $λ, pick_ori = $(repr(pick_ori)), ep = $e, seg = $seg, nave = $(nave_ep(e))$el)",
        )
        push!(stcs, stc)
    end
    length(eps_) > 1 &&
        _info("Source estimates: $(length(eps_)) epochs, $(length(tidx)) time points")

    return ep isa Integer ? stcs[1] : stcs
end

# source estimate of data (channels of the inverse operator × time points, NeuroAnalyzer units)
function _apply_inverse(
    inv::NA.INVERSE,
    data::AbstractMatrix{<:Real},
    time::AbstractVector{<:Real};
    method::Symbol = :dspm,
    λ::Real = 1 / 9,
    pick_ori::Union{Nothing, Symbol} = nothing,
    nave::Int64 = 1,
    eloreta_iter::Int64 = 20,
    eloreta_eps::Real = 1e-6,
    force_equal::Bool = false,
)::NA.SOURCEESTIMATE
    kern = _inverse_kernel(
        inv;
        method = method,
        λ = λ,
        pick_ori = pick_ori,
        eloreta_iter = eloreta_iter,
        eloreta_eps = eloreta_eps,
        force_equal = force_equal,
    )
    return _apply_kernel(kern, inv, data, time, nave)
end

# inverse kernel K (rows: columns of the sources, or normal components; columns: channels) and
# the noise normalization of each source for nave = 1 (dSPM, sLORETA; `nothing` otherwise):
# computed once, applied to any number of epochs and time windows
function _inverse_kernel(
    inv::NA.INVERSE;
    method::Symbol = :dspm,
    λ::Real = 1 / 9,
    pick_ori::Union{Nothing, Symbol} = nothing,
    eloreta_iter::Int64 = 20,
    eloreta_eps::Real = 1e-6,
    force_equal::Bool = false,
)
    # validate
    _check_var(method, [:mne, :dspm, :sloreta, :eloreta], "method")
    eloreta_iter >= 1 || throw(ArgumentError("eloreta_iter must be ≥ 1."))
    eloreta_eps > 0 || throw(ArgumentError("eloreta_eps must be > 0."))
    λ > 0 || throw(ArgumentError("λ must be > 0."))
    free = inv.orientation === :free
    isnothing(pick_ori) || pick_ori in (:normal, :vector) ||
        throw(ArgumentError("pick_ori must be nothing, :normal or :vector."))
    !free && !isnothing(pick_ori) &&
        throw(
            ArgumentError(
                "pick_ori = :$pick_ori needs a free or loose orientation inverse operator.",
            ),
        )
    src = inv.src
    nsrc = size(src.pos, 1)
    if pick_ori === :normal
        all(==(:surface), src.kind) ||
            throw(ArgumentError("pick_ori = :normal needs surface source spaces."))
    end

    # eLORETA: SVD of the weighted lead field, eigen leads weighted by R^(1/2)
    if method === :eloreta
        fields, s, leads =
            _eloreta(inv, Float64(λ), eloreta_iter, Float64(eloreta_eps), force_equal)
        w_leads = ones(size(leads, 1))
    else
        fields, s, leads = inv.eigen_fields, inv.sing, inv.eigen_leads
        w_leads = sqrt.(inv.source_cov)
    end
    nz = min(length(s), get(inv.header, :rank, length(s)))
    reginv = [i <= nz && s[i] > 0 ? s[i] / (s[i]^2 + λ) : 0.0 for i in eachindex(s)]
    source_nn = inv.source_nn
    # free orientation in x, y, z: rotated to the local surface frame for the normal component
    # (as MNE-Python)
    if pick_ori === :normal && isapprox(
        source_nn,
        repeat(Matrix{Float64}(LinearAlgebra.I, 3, 3), nsrc);
        atol = 1e-6,
    )
        leads = copy(leads)
        source_nn = copy(source_nn)
        nn = _src_normals(src, true)
        for k = 1:nsrc
            R = _normal_orth(nn[k, :])
            r = (3k - 2):(3k)
            leads[r, :] = R * leads[r, :]
            source_nn[r, :] = R
        end
    end
    trans = (fields .* reginv) * inv.whitener
    K = w_leads .* (leads * trans)
    pick_ori === :normal && (K = K[3:3:end, :])

    # noise normalization (dSPM, sLORETA), per source, for nave = 1
    noisenorm = nothing
    if method in (:dspm, :sloreta)
        weight = method === :dspm ? reginv : reginv .* sqrt.(1 .+ s .^ 2 ./ λ)
        nn2 =
            vec(sum(abs2, (sqrt.(inv.source_cov) .* inv.eigen_leads) .* weight'; dims = 2))
        free && (nn2 = vec(sum(reshape(nn2, 3, nsrc); dims = 1)))
        noisenorm = 1 ./ sqrt.(nn2)
    end
    return (
        K = K,
        noisenorm = noisenorm,
        source_nn = source_nn,
        free = free,
        method = method,
        λ = Float64(λ),
        pick_ori = pick_ori,
    )
end

# source estimate of data with a kernel of _inverse_kernel(); noise covariance of the average / nave
function _apply_kernel(
    kern::NamedTuple,
    inv::NA.INVERSE,
    data::AbstractMatrix{<:Real},
    time::AbstractVector{<:Real},
    nave::Int64,
)::NA.SOURCEESTIMATE
    nave >= 1 || throw(ArgumentError("nave must be ≥ 1."))
    size(data, 1) == length(inv.labels) ||
        throw(
            ArgumentError(
                "data must have one row per channel of the inverse operator ($(length(inv.labels))).",
            ),
        )
    size(data, 2) == length(time) ||
        throw(ArgumentError("data must have one column per time point."))
    src = inv.src
    nsrc = size(src.pos, 1)
    free, pick_ori, method = kern.free, kern.pick_ori, kern.method
    sol = kern.K * Float64.(data)
    noisenorm = isnothing(kern.noisenorm) ? nothing : sqrt(nave) .* kern.noisenorm

    if free && isnothing(pick_ori)
        sol = sqrt.(dropdims(sum(reshape(sol .^ 2, 3, nsrc, :); dims = 1); dims = 1))
        isnothing(noisenorm) || (sol .*= noisenorm)
        data_out = reshape(sol, nsrc, 1, :)
    elseif pick_ori === :vector
        # components → x, y, z: sum of the components along their orientations
        v = reshape(sol, 3, nsrc, :)
        data_out = zeros(nsrc, 3, size(sol, 2))
        for k = 1:nsrc
            data_out[k, :, :] = kern.source_nn[(3k - 2):(3k), :]' * v[:, k, :]
        end
        isnothing(noisenorm) || (data_out .*= noisenorm)
    else
        isnothing(noisenorm) || (sol .*= noisenorm)
        data_out = reshape(sol, nsrc, 1, :)
    end

    measure =
        method === :mne ? (free && isnothing(pick_ori) ? :amplitude : :current) : method
    curr = method in (:mne, :eloreta)
    stc = NA.SOURCEESTIMATE(
        data_out,
        src,
        collect(Float64, time);
        measure = measure,
        units = curr ? "A·m" : "",
    )
    stc.header[:method] = method
    stc.header[:lambda2] = kern.λ
    stc.header[:nave] = nave
    stc.header[:pick_ori] = pick_ori
    return stc
end

# eLORETA (as _compute_eloreta() of MNE-Python, after Pascual-Marqui 2011 and the implementation
# of G. Nolte): weights R of the sources fitted iteratively on the whitened lead field G with the
# orientation prior and without the depth prior; returns the SVD of G R^(1/2) (eigen fields,
# singular values) and the eigen leads weighted by R^(1/2); cached in inv.header[:eloreta]
function _eloreta(
    inv::NA.INVERSE,
    λ::Float64,
    max_iter::Int64,
    eps::Float64,
    force_equal::Bool,
)::Tuple{Matrix{Float64}, Vector{Float64}, Matrix{Float64}}
    cache = get!(inv.header, :eloreta, Dict{Any, Any}())
    key = (λ, max_iter, eps, force_equal)
    haskey(cache, key) && return cache[key]

    # whitened lead field (components × columns) with the orientation prior
    G = (permutedims(inv.eigen_fields) .* inv.sing') * permutedims(inv.eigen_leads)
    G ./= sqrt.(inv.source_cov)'
    op = get(inv.header, :orient_prior, nothing)
    source_std = isnothing(op) ? ones(size(G, 2)) : sqrt.(Float64.(op))
    G .*= source_std'
    nsrc = size(inv.src.pos, 1)
    no = size(G, 2) ÷ nsrc
    no in (1, 3) || throw(ArgumentError("inv: $(size(G, 2)) columns for $nsrc sources."))
    # rank of the noise covariance (compute_rank_inverse() of MNE-Python)
    n_nzero = get(inv.header, :n_nzero, size(inv.whitener, 1))
    blocks = no == 3 && !force_equal
    # weights: diagonal (vector) or 3 × 3 per source (nsrc × 3 × 3)
    R_prior =
        blocks ?
        [source_std[3k - 3 + i] * source_std[3k - 3 + j] for k = 1:nsrc, i = 1:3, j = 1:3] :
        source_std .^ 2
    R =
        blocks ? [Float64(i == j) for _ = 1:nsrc, i = 1:3, j = 1:3] .* R_prior :
        copy(R_prior)
    Gb(k) = view(G, :, (3k - 2):(3k))
    function normalize!(R)
        GRG = if blocks
            # G R Gᵀ with R block diagonal: G × (R_k G_kᵀ stacked)
            RGt = similar(G, size(G, 2), size(G, 1))
            for k = 1:nsrc
                RGt[(3k - 2):(3k), :] = R[k, :, :] * Gb(k)'
            end
            G * RGt
        else
            (G .* R') * G'
        end
        c = LinearAlgebra.tr(GRG) / n_nzero
        R ./= c
        return GRG ./ c
    end
    GRG = normalize!(R)
    converged = false
    for _ = 1:max_iter
        F = LinearAlgebra.eigen(LinearAlgebra.Symmetric(GRG))
        sv = abs.(F.values)
        idx = sortperm(sv; rev = true)[1:min(n_nzero, length(sv))]
        sv = [x > 0 ? 1 / (x + λ) : 0.0 for x in sv[idx]]
        U = F.vectors[:, idx]
        N = (U .* sv') * U'
        R_last = copy(R)
        if no == 1
            R .= 1 ./ sqrt.(vec(sum((N * G) .* G; dims = 1)))
        else
            NG = N * G
            for k = 1:nsrc
                M = Gb(k)' * NG[:, (3k - 2):(3k)]
                if force_equal
                    _, sm = _sqrtm_sym(M; inv = true)
                    R[(3k - 2):(3k)] .= 1 / (sum(sm) / 3)
                else
                    R[k, :, :] = first(_sqrtm_sym(M; inv = true))
                end
            end
        end
        R .*= R_prior
        GRG = normalize!(R)
        if LinearAlgebra.norm(vec(R) .- vec(R_last)) / LinearAlgebra.norm(vec(R_last)) < eps
            converged = true
            break
        end
    end
    converged ||
        _warn("eLORETA weights did not converge in $max_iter iterations (eps = $eps).")

    # without the orientation prior; normalized; SVD of G R^(1/2)
    G ./= source_std'
    normalize!(R)
    Rs = similar(R)
    if blocks
        for k = 1:nsrc
            Rs[k, :, :] = first(_sqrtm_sym(R[k, :, :]))
        end
    else
        Rs .= sqrt.(R)
    end
    # X × R^(1/2) (block diagonal or diagonal)
    rmul =
        blocks ? (X -> reduce(hcat, [X[:, (3k - 2):(3k)] * Rs[k, :, :] for k = 1:nsrc])) :
        (X -> X .* Rs')
    F = LinearAlgebra.svd(rmul(G))
    out = (Matrix(F.U'), F.S, permutedims(rmul(Matrix(F.Vt))))
    cache[key] = out
    return out
end

# square root (or inverse square root) of a symmetric positive semi-definite matrix and the square
# roots of its eigenvalues (as sqrtm_sym() of MNE-Python: eigenvalues ≤ rcond × the largest: 0)
function _sqrtm_sym(
    A::AbstractMatrix{<:Real};
    inv::Bool = false,
    rcond::Float64 = 1e-7,
)::Tuple{Matrix{Float64}, Vector{Float64}}
    F = LinearAlgebra.eigen(LinearAlgebra.Symmetric(Matrix{Float64}(A)))
    s = copy(F.values)
    lim = s[end] * rcond
    s[s .<= lim] .= inv ? Inf : 0.0
    s = sqrt.(s)
    u = inv ? 1 ./ s : s
    return (F.vectors .* u') * F.vectors', s
end
