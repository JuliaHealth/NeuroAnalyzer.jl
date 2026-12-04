export inverse_operator
export apply_inverse

"""
    inverse_operator(fwd, nc; <keyword arguments>)

Compute the inverse operator of the minimum-norm methods (MNE, dSPM, sLORETA) from a forward solution and a noise covariance, as `make_inverse_operator()` of MNE-Python. The source estimates are computed with `apply_inverse()`.

1. Orientation: `fixed = true`: one dipole per source along the normal of the cortex; otherwise three dipoles per source: with `loose` < 1, along the local surface frame of each source (two tangential directions and the normal, as `convert_forward_solution(surf_ori = true)` of MNE-Python) with the tangential components weighted by `loose` (orientation prior); `loose = 1`: free orientation (x, y, z of the frame of the forward solution). Volume source spaces have no normals: `loose = 1` (free orientation) only.
2. Depth weighting (`depth` > 0): the sources are weighted by `(1 / ‖Gₖ‖²)^depth` (squared spectral norm of the lead field of each source; gradiometers only, otherwise magnetometers, otherwise EEG), limited to `limit`² times the weight of the most superficial source, to reduce the bias of the minimum-norm estimate towards superficial sources (as MNE-Python: `limit = 10`, `limit_depth_chs = true`, `combine_xyz = "spectral"`).
3. Whitening: the lead field is whitened (`whitener()`: projectors `proj`, EEG average reference, rank of the noise covariance); EEG channels are always average-referenced (as MNE-Python requires the average reference projector).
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
- `use_cps::Bool=true`: use the normals of the cortical patches (`fwd.src.header[:patch_normals]`, source spaces with patch information, `import_src()`) for the fixed orientations and the local surface frames, as MNE-Python; otherwise (or without patch information) the normals of the sources

# Returns

- `NeuroAnalyzer.INVERSE`
"""
function inverse_operator(
    fwd::NeuroAnalyzer.FORWARD,
    nc::NeuroAnalyzer.NOISECOV;
    ch::Union{Nothing, Vector{String}} = nothing,
    proj::Union{Nothing, AbstractMatrix{<:Real}} = nothing,
    loose::Real = 0.2,
    depth::Real = 0.8,
    fixed::Bool = false,
    limit::Real = 10.0,
    rank::Union{Nothing, AbstractDict} = nothing,
    use_cps::Bool = true,
)::NeuroAnalyzer.INVERSE
    # validate
    0 <= loose <= 1 || throw(ArgumentError("loose must be in [0, 1]."))
    depth >= 0 || throw(ArgumentError("depth must be ≥ 0."))
    limit > 1 || throw(ArgumentError("limit must be > 1."))
    (fixed || loose == 0 || fwd.orientation === :fixed) && (fixed = true; loose = 0.0)
    src = fwd.src
    nsrc = size(src.pos, 1)
    has_nn = [k in (:surface, :discrete) for k in src.kind][src.space]
    if loose < 1 && !all(has_nn)
        throw(ArgumentError("loose < 1 and fixed orientations need source spaces with normals (surface, discrete); use loose = 1 for volume source spaces."))
    end

    # channels: forward solution ∩ noise covariance, without bad channels
    bads = union(String.(get(fwd.header, :bads, String[])), String.(get(nc.header, :bads, String[])))
    if isnothing(ch)
        ch = [l for l in fwd.labels if l in nc.labels && !(l in bads)]
    else
        missing_ch = setdiff(ch, fwd.labels) ∪ setdiff(ch, nc.labels)
        isempty(missing_ch) ||
            throw(ArgumentError("Channels not in the forward solution or the noise covariance: $(join(missing_ch, ", "))."))
    end
    isempty(ch) && throw(ArgumentError("No channels in both the forward solution and the noise covariance."))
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
            [LinearAlgebra.opnorm(Gd[:, (3k - 2):(3k)])^2 for k in 1:nsrc]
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
        Gs = fwd.orientation === :fixed ? G :
            reduce(hcat, [G[:, (3k - 2):(3k)] * nn[k, :] for k in 1:nsrc])
        prior = w_depth
    elseif loose < 1
        source_nn = zeros(3 * nsrc, 3)
        Gs = similar(G)
        for k in 1:nsrc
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
    scale = [_FWD_TO_NA[t] for t in types]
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
    noise = NeuroAnalyzer.NOISECOV(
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
        :methods => [m for (m, t) in (("MEG", ("mag", "grad")), ("EEG", ("eeg",))) if any(in(t), types)],
        :depth_prior => depth > 0 ? (fixed ? w_depth : repeat(w_depth; inner = 3)) : nothing,
        :orient_prior => fixed ? nothing : repeat([loose, loose, 1.0], nsrc),
        :proj => isnothing(proj) ? nothing : Matrix{Float64}(proj),
        :rank => n_nzero,
        :noise_rank => wt.rank,
        :limit => Float64(limit),
        :mri_head_t => get(fwd.header, :mri_head_t, nothing),
        :dev_head_t => get(fwd.header, :dev_head_t, nothing),
        :ch_info => haskey(fwd.header, :ch_info) ? fwd.header[:ch_info][rows] : nothing,
        :use_cps => use_cps && haskey(src.header, :patch_normals),
        :units => "A·m",
    )
    return NeuroAnalyzer.INVERSE(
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
        ["inverse_operator(FWD, NC; loose = $loose, depth = $depth, fixed = $fixed, limit = $limit, use_cps = $use_cps)"],
    )
end

# normals of the sources: of the cortical patches (use_cps, patch information) or of the sources
_src_normals(src::NeuroAnalyzer.SOURCESPACE, use_cps::Bool)::Matrix{Float64} =
    use_cps && haskey(src.header, :patch_normals) && size(src.header[:patch_normals]) == size(src.normals) ?
    Matrix{Float64}(src.header[:patch_normals]) : Matrix{Float64}(src.normals)

# orthonormal local frame of a source with the normal nn (as _normal_orth() of MNE-Python):
# rows: two tangential directions and the normal
function _normal_orth(nn::AbstractVector{<:Real})::Matrix{Float64}
    n = nn ./ LinearAlgebra.norm(nn)
    e = LinearAlgebra.eigen(LinearAlgebra.Symmetric(Matrix{Float64}(LinearAlgebra.I, 3, 3) .- n * n'))
    u = e.vectors[:, [3, 2, 1]]
    s = sign(LinearAlgebra.dot(n, u[:, 3]))
    u = u .* (s == 0 ? 1 : s)
    return permutedims(u)
end

"""
    apply_inverse(inv, obj; <keyword arguments>)

Apply an inverse operator (`inverse_operator()`, `import_inv()`) to EEG/MEG data and return the source estimate, as `apply_inverse()` of MNE-Python.

- `:mne`: minimum-norm estimate, `K = R^(1/2) V diag(s / (s² + λ)) Uᵀ W` (current, A·m)
- `:dspm`: dynamic statistical parametric map: the MNE divided by its noise standard deviation at each source (noise-normalized, unitless)
- `:sloreta`: standardized low-resolution electromagnetic tomography: the MNE divided by the square root of its resolution (unitless)

`λ` is the regularization parameter (`lambda2` of MNE-Python), `1 / SNR²` for the expected signal-to-noise ratio (amplitude) of the data: 1/9 (SNR = 3) for averaged responses, 1 (SNR = 1) for single epochs and continuous data.

The noise covariance of an average of `nave` epochs is the noise covariance of single epochs divided by `nave`: the dSPM and sLORETA values increase with the square root of `nave` (the MNE does not depend on it). For averaged data (`average_epochs()`: the average is epoch 1), `nave` is the number of averaged epochs.

Orientations of free and loose inverse operators (`pick_ori`):

- `nothing`: the amplitude of the three components at each source (unsigned)
- `:normal`: the component along the normal of the cortex (signed; surface source spaces only)
- `:vector`: the three components (x, y, z of the frame of the inverse operator; vector source estimate)

# Arguments

- `inv::NeuroAnalyzer.INVERSE`
- `obj::NeuroAnalyzer.NEURO`: data with all channels of the inverse operator (`inv.labels`), in μV (EEG), fT (magnetometers), fT/cm (gradiometers)
- `method::Symbol=:dspm`: `:mne`, `:dspm` or `:sloreta`
- `λ::Real=1/9`: regularization (`1 / SNR²`)
- `pick_ori::Union{Nothing, Symbol}=nothing`: `nothing`, `:normal` or `:vector`
- `ep::Int64=1`: epoch
- `nave::Union{Nothing, Int64}=nothing`: number of averaged epochs; `nothing`: `nepochs(obj) - 1` for averaged data (`average_epochs()`, epoch 1), otherwise 1

# Returns

- `NeuroAnalyzer.SOURCEESTIMATE`: time of the epoch (`obj.epoch_time`)
"""
function apply_inverse(
    inv::NeuroAnalyzer.INVERSE,
    obj::NeuroAnalyzer.NEURO;
    method::Symbol = :dspm,
    λ::Real = 1 / 9,
    pick_ori::Union{Nothing, Symbol} = nothing,
    ep::Int64 = 1,
    nave::Union{Nothing, Int64} = nothing,
)::NeuroAnalyzer.SOURCEESTIMATE
    _check_epochs(obj, ep)
    idx = [findfirst(==(l), labels(obj)) for l in inv.labels]
    any(isnothing, idx) &&
        throw(ArgumentError("Channels of the inverse operator not in OBJ: $(join(inv.labels[isnothing.(idx)], ", "))."))
    if isnothing(nave)
        dt = get(obj.header.recording, :data_type, "")
        nave = (dt in ("erp", "erf") && ep == 1 && nepochs(obj) > 1) ? nepochs(obj) - 1 : 1
    end
    stc = _apply_inverse(inv, obj.data[idx, :, ep], obj.epoch_time; method = method, λ = λ, pick_ori = pick_ori, nave = nave)
    push!(stc.history, "apply_inverse(INV, OBJ; method = :$method, λ = $λ, pick_ori = $(repr(pick_ori)), ep = $ep, nave = $nave)")
    return stc
end

# source estimate of data (channels of the inverse operator × time points, NeuroAnalyzer units)
function _apply_inverse(
    inv::NeuroAnalyzer.INVERSE,
    data::AbstractMatrix{<:Real},
    time::AbstractVector{<:Real};
    method::Symbol = :dspm,
    λ::Real = 1 / 9,
    pick_ori::Union{Nothing, Symbol} = nothing,
    nave::Int64 = 1,
)::NeuroAnalyzer.SOURCEESTIMATE
    # validate
    _check_var(method, [:mne, :dspm, :sloreta], "method")
    λ > 0 || throw(ArgumentError("λ must be > 0."))
    nave >= 1 || throw(ArgumentError("nave must be ≥ 1."))
    size(data, 1) == length(inv.labels) ||
        throw(ArgumentError("data must have one row per channel of the inverse operator ($(length(inv.labels)))."))
    size(data, 2) == length(time) || throw(ArgumentError("data must have one column per time point."))
    free = inv.orientation === :free
    isnothing(pick_ori) || pick_ori in (:normal, :vector) ||
        throw(ArgumentError("pick_ori must be nothing, :normal or :vector."))
    !free && !isnothing(pick_ori) &&
        throw(ArgumentError("pick_ori = :$pick_ori needs a free or loose orientation inverse operator."))
    src = inv.src
    nsrc = size(src.pos, 1)
    if pick_ori === :normal
        all(==(:surface), src.kind) ||
            throw(ArgumentError("pick_ori = :normal needs surface source spaces."))
    end

    s = inv.sing
    reginv = [x > 0 ? x / (x^2 + λ) : 0.0 for x in s]
    leads = inv.eigen_leads
    source_nn = inv.source_nn
    # free orientation in x, y, z: rotated to the local surface frame for the normal component
    # (as MNE-Python)
    if pick_ori === :normal && isapprox(source_nn, repeat(Matrix{Float64}(LinearAlgebra.I, 3, 3), nsrc); atol = 1e-6)
        leads = copy(leads)
        source_nn = copy(source_nn)
        nn = _src_normals(src, true)
        for k in 1:nsrc
            R = _normal_orth(nn[k, :])
            r = (3k - 2):(3k)
            leads[r, :] = R * leads[r, :]
            source_nn[r, :] = R
        end
    end
    trans = (inv.eigen_fields .* reginv) * inv.whitener
    K = sqrt.(inv.source_cov) .* (leads * trans)
    pick_ori === :normal && (K = K[3:3:end, :])
    sol = K * Float64.(data)

    # noise normalization (dSPM, sLORETA), per source; noise covariance of the average / nave
    noisenorm = nothing
    if method !== :mne
        weight = method === :dspm ? reginv : reginv .* sqrt.(1 .+ s .^ 2 ./ λ)
        nn2 = vec(sum(abs2, (sqrt.(inv.source_cov) .* inv.eigen_leads) .* weight'; dims = 2))
        free && (nn2 = vec(sum(reshape(nn2, 3, nsrc); dims = 1)))
        noisenorm = sqrt(nave) ./ sqrt.(nn2)
    end

    if free && isnothing(pick_ori)
        sol = sqrt.(dropdims(sum(reshape(sol .^ 2, 3, nsrc, :); dims = 1); dims = 1))
        isnothing(noisenorm) || (sol .*= noisenorm)
        data_out = reshape(sol, nsrc, 1, :)
    elseif pick_ori === :vector
        # components → x, y, z: sum of the components along their orientations
        v = reshape(sol, 3, nsrc, :)
        data_out = zeros(nsrc, 3, size(sol, 2))
        for k in 1:nsrc
            data_out[k, :, :] = source_nn[(3k - 2):(3k), :]' * v[:, k, :]
        end
        isnothing(noisenorm) || (data_out .*= noisenorm)
    else
        isnothing(noisenorm) || (sol .*= noisenorm)
        data_out = reshape(sol, nsrc, 1, :)
    end

    measure = method === :mne ? (free && isnothing(pick_ori) ? :amplitude : :current) : method
    stc = NeuroAnalyzer.SOURCEESTIMATE(
        data_out,
        src,
        time;
        measure = measure,
        units = method === :mne ? "A·m" : "",
    )
    stc.header[:method] = method
    stc.header[:lambda2] = Float64(λ)
    stc.header[:nave] = nave
    stc.header[:pick_ori] = pick_ori
    return stc
end
