export whitener

"""
    whitener(nc; <keyword arguments>)

Compute the whitener of a noise covariance (`noise_cov()`, `import_cov()`): the matrix that converts the data and the lead field of the channels `ch` to units of the noise standard deviation, so that channels of different types and units (EEG, magnetometers, gradiometers) can be combined (dipole fitting, minimum-norm estimates, beamformers).

1. Projectors: the EEG average reference (`avg_ref`) and `proj` (e.g. SSP projectors) are applied to the covariance: `C = P Σ Pᵀ`; the projected directions have no noise and are removed from the whitened data (rank reduction).
2. Channel groups: the MEG channels (`"meg"`: magnetometers and gradiometers, in NeuroAnalyzer units fT and fT/cm, which have similar magnitudes) and the EEG channels (`"eeg"`) are whitened separately (covariances between the groups are ignored); with `combine_meg = false`, magnetometers (`"mag"`) and gradiometers (`"grad"`) are whitened separately as well, except for Maxwell-filtered data (SSS mixes them) and projectors (`proj`) combining them.
3. Rank of each group: given (`rank`), or the number of eigenvalues of the group larger than `tol` × the largest; for Maxwell-filtered data (`nc.header[:sss]`, set by `noise_cov()` after `maxwell_filter()`), the MEG rank is at most the number of SSS components (`nc.header[:sss_rank]`; regularization of the covariance (`reg`) hides the reduced rank).
4. Whitener: `W = Λ^(-1/2) Uᵀ P`, with the eigenvalues `Λ` and eigenvectors `U` of each group kept (rank).

The whitened data are `W * data` (rows of `data`: the channels of `ch`); the same `W` is applied to the lead field (in the units of the data).

# Arguments

- `nc::NeuroAnalyzer.NOISECOV`: noise covariance (with all channels of `ch`)
- `ch::Vector{String}=nc.labels`: channels, in the order of the rows of the data
- `proj::Union{Nothing, AbstractMatrix{<:Real}}=nothing`: projector (channels × channels, in the order of `ch`), e.g. the SSP projectors of the recording (`generate_ssp_projectors()`)
- `avg_ref::Bool=false`: the EEG channels are average-referenced (applied before `proj`)
- `combine_meg::Bool=true`: whiten magnetometers and gradiometers together; `false`: separately (their covariance is ignored)
- `rank::Union{Nothing, AbstractDict}=nothing`: rank of each group (e.g. `Dict("eeg" => 59, "meg" => 72)`); groups not given are estimated
- `tol::Real=1e-10`: relative tolerance of the rank estimation (eigenvalues)

# Returns

Named tuple:

- `W::Matrix{Float64}`: whitener: components × channels (the rank of all groups × `length(ch)`)
- `rank::Dict{String, Int64}`: rank of each group
- `group::Vector{String}`: group of each component (row of `W`)
- `labels::Vector{String}`: channels (columns of `W`)

# See also

`noise_cov()`, `inverse_operator()`

# Examples

```julia
e = epoch(eeg; marker_value = "s70", offset = 0.2, ep_len = 1)
nc = noise_cov(e; ch = "eeg", seg = (-0.2, 0), method = :ledoit_wolf)
w = whitener(nc)
w.rank
```
"""
function whitener(
    nc::NA.NOISECOV;
    ch::Vector{String} = nc.labels,
    proj::Union{Nothing, AbstractMatrix{<:Real}} = nothing,
    avg_ref::Bool = false,
    combine_meg::Bool = true,
    rank::Union{Nothing, AbstractDict} = nothing,
    tol::Real = 1e-10,
)::@NamedTuple{
    W::Matrix{Float64},
    rank::Dict{String, Int64},
    group::Vector{String},
    labels::Vector{String},
}
    # validate
    nch = length(ch)
    nch > 0 || throw(ArgumentError("ch must not be empty."))
    allunique(ch) || throw(ArgumentError("ch must be unique."))
    idx = [findfirst(==(l), nc.labels) for l in ch]
    any(isnothing, idx) &&
        throw(
            ArgumentError(
                "Channels not in the noise covariance: $(join(ch[isnothing.(idx)], ", ")).",
            ),
        )
    isnothing(proj) || size(proj) == (nch, nch) ||
        throw(ArgumentError("proj must be $nch × $nch (channels of ch)."))
    0 < tol < 1 || throw(ArgumentError("tol must be in (0, 1)."))
    types = nc.channel_type[idx]

    # projector: average reference of the EEG, then proj
    P = Matrix{Float64}(LinearAlgebra.I, nch, nch)
    ie = findall(==("eeg"), types)
    avg_ref && length(ie) > 1 && (P[ie, ie] .-= 1 / length(ie))
    isnothing(proj) || (P = Float64.(proj) * P)
    C = P * nc.cov[idx, idx] * P'

    # groups: MEG (mag and grad: together, or separately unless SSS or projectors mix them), EEG
    gname = copy(types)
    im, ig = findall(==("mag"), types), findall(==("grad"), types)
    # (round-off of projectors, e.g. 1e-18, is not mixing)
    mixed =
        !isempty(im) && !isempty(ig) &&
        max(maximum(abs, P[im, ig]), maximum(abs, P[ig, im])) > 1e-8 * maximum(abs, P)
    sss = get(nc.header, :sss, false)
    (combine_meg || mixed || sss) && (gname[[im; ig]] .= "meg")
    groups = unique(gname)
    isnothing(rank) || all(in(groups), keys(rank)) ||
        throw(
            ArgumentError(
                "rank has groups not in the channels: $(join(setdiff(keys(rank), groups), ", ")) (groups: $(join(groups, ", "))).",
            ),
        )

    rows = Matrix{Float64}[]
    rk = Dict{String, Int64}()
    group = String[]
    for g in groups
        i = findall(==(g), gname)
        e = LinearAlgebra.eigen(LinearAlgebra.Symmetric(C[i, i]))
        # largest eigenvalues first
        o = sortperm(e.values; rev = true)
        vals, vecs = e.values[o], e.vectors[:, o]
        r = if !isnothing(rank) && haskey(rank, g)
            Int64(rank[g])
        else
            r_est = vals[1] > 0 ? count(>(tol * vals[1]), vals) : 0
            # SSS: at most the number of SSS components
            if g == "meg" && sss && haskey(nc.header, :sss_rank)
                r_est = min(r_est, Int64(nc.header[:sss_rank]))
            end
            r_est
        end
        0 <= r <= length(i) ||
            throw(ArgumentError("rank of $g must be in [0, $(length(i))]."))
        r > 0 && any(<=(0), vals[1:r]) &&
            throw(
                ArgumentError(
                    "rank of $g ($r) is larger than the number of positive eigenvalues.",
                ),
            )
        rk[g] = r
        r == 0 && continue
        w = zeros(r, nch)
        w[:, i] = (vecs[:, 1:r] ./ sqrt.(vals[1:r])')'
        push!(rows, w)
        append!(group, fill(g, r))
    end
    isempty(rows) &&
        throw(ArgumentError("The noise covariance has rank 0 for the channels of ch."))
    W = reduce(vcat, rows) * P
    return (W = W, rank = rk, group = group, labels = copy(ch))
end
