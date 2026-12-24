export msci95

"""
    _msci95(s; <keyword arguments>)

Calculate mean, standard error and 95% CI for a 1-D signal vector.

Two methods:

`:normal` – analytical CI using the normal approximation: CI = mean ± 1.96 * (std / √N)
`:boot` – empirical CI from n*length(s) bootstrap resamples: CI = [2.5th percentile, 97.5th percentile] of bootstrap means

# Arguments

- `s::AbstractVector`: signal vector
- `n::Int64=3`: bootstrap resampling factor (total resamples = `n * length(s)`)
- `method::Symbol=:normal`: `:normal` (analytical) or `:boot` (bootstrap)
- `rng::AbstractRNG=Random.default_rng()`: random number generator of the bootstrap (e.g. `Random.Xoshiro(1)` for reproducible results)

# Returns

Named tuple:

- `sm::Float64`: mean
- `se::Float64`: standard error
- `ll::Float64`: lower 95% CI
- `ul::Float64`: upper 95% CI
"""
function _msci95(
    s::AbstractVector;
    n::Int64 = 3,
    method::Symbol = :normal,
    rng::AbstractRNG = Random.default_rng(),
)::@NamedTuple{
    sm::Float64,
    se::Float64,
    ll::Float64,
    ul::Float64,
}
    # validate
    _check_var(method, [:normal, :boot], "method")
    n >= 1 || throw(ArgumentError("n must be ≥ 1."))

    if method === :normal
        sm = mean(s)
        se = std(s) / sqrt(length(s))
        ul = sm + 1.96 * se
        ll = sm - 1.96 * se

    else
        n_boot = length(s) * n
        s_tmp1 = zeros(n_boot)
        # one seed per resample: the result does not depend on the number of threads
        seeds = rand(rng, UInt64, n_boot)

        @inbounds Threads.@threads for idx1 = 1:n_boot
            s_tmp2 = zeros(length(s))
            sample_idx = rand(Random.Xoshiro(seeds[idx1]), 1:length(s), length(s))
            @inbounds for idx2 in eachindex(s)
                s_tmp2[idx2] = s[sample_idx[idx2]]
            end
            s_tmp1[idx1] = mean(s_tmp2)
        end

        sm = mean(s_tmp1)
        # bootstrap standard error: standard deviation of the bootstrap means
        se = std(s_tmp1)
        ll = quantile(s_tmp1, 0.025)
        ul = quantile(s_tmp1, 0.975)
    end

    return (; sm, se, ll, ul)
end

"""
    _msci95(s; <keyword arguments>)

Calculate mean, standard error and 95% CI across rows.

Two methods:

`:normal` – analytical CI using the normal approximation: CI = mean ± 1.96 * (std / √N)
`:boot` – empirical CI from n*length(s) bootstrap resamples: CI = [2.5th percentile, 97.5th percentile] of bootstrap means

# Arguments

- `s::AbstractMatrix`: signal matrix (channels/trials, samples)
- `n::Int64=3`: bootstrap resampling factor
- `method::Symbol=:normal`: `:normal` (analytical) or `:boot` (bootstrap)
- `rng::AbstractRNG=Random.default_rng()`: random number generator of the bootstrap (e.g. `Random.Xoshiro(1)` for reproducible results)

# Returns

Named tuple:

- `sm::Vector{Float64}`: column-wise mean
- `se::Vector{Float64}`: column-wise standard error
- `ll::Vector{Float64}`: lower 95% CI per sample
- `ul::Vector{Float64}`: upper 95% CI per sample
"""
function _msci95(
    s::AbstractMatrix;
    n::Int64 = 3,
    method::Symbol = :normal,
    rng::AbstractRNG = Random.default_rng(),
)::@NamedTuple{
    sm::Vector{Float64},
    se::Vector{Float64},
    ll::Vector{Float64},
    ul::Vector{Float64},
}
    # validate
    _check_var(method, [:normal, :boot], "method")
    n >= 1 || throw(ArgumentError("n must be ≥ 1."))

    if method === :normal
        sm = dropdims(mean(s; dims = 1); dims = 1)
        se = dropdims(std(s; dims = 1); dims = 1) ./ sqrt(size(s, 1))
        ul = sm .+ 1.96 .* se
        ll = sm .- 1.96 .* se

    elseif method === :boot
        n_boot = size(s, 1) * n
        s_tmp1 = zeros(n_boot, size(s, 2))
        # one seed per resample: the result does not depend on the number of threads
        seeds = rand(rng, UInt64, n_boot)

        @inbounds Threads.@threads for idx1 = 1:n_boot
            s_tmp2 = zeros(size(s))
            sample_idx = rand(Random.Xoshiro(seeds[idx1]), axes(s, 1), size(s, 1))
            @inbounds for idx2 in axes(s, 1)
                s_tmp2[idx2, :] = s[sample_idx[idx2], :]
            end
            s_tmp1[idx1, :] = mean(s_tmp2, dims = 1)
        end

        sm = dropdims(mean(s_tmp1; dims = 1); dims = 1)
        # bootstrap standard error: standard deviation of the bootstrap means
        se = dropdims(std(s_tmp1; dims = 1); dims = 1)
        ll = [quantile(@view(s_tmp1[:, idx]), 0.025) for idx in axes(s_tmp1, 2)]
        ul = [quantile(@view(s_tmp1[:, idx]), 0.975) for idx in axes(s_tmp1, 2)]
    end

    return (; sm, se, ll, ul)
end

"""
    _msci95(s; <keyword arguments>)

Calculate mean, standard error and 95% CI for a 3-D signal array.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `n::Int64=3`: bootstrap resampling factor
- `method::Symbol=:normal`: `:normal` (analytical) or `:boot` (bootstrap)
- `rng::AbstractRNG=Random.default_rng()`: random number generator of the bootstrap (e.g. `Random.Xoshiro(1)` for reproducible results)

# Returns

Named tuple:

- `sm::Matrix{Float64}`: mean, shape (epochs, samples)
- `se::Matrix{Float64}`: standard error, shape (epochs, samples)
- `ll::Matrix{Float64}`: lower 95% CI, shape (epochs, samples)
- `ul::Matrix{Float64}`: upper 95% CI, shape (epochs, samples)
"""
function _msci95(
    s::AbstractArray;
    n::Int64 = 3,
    method::Symbol = :normal,
    rng::AbstractRNG = Random.default_rng(),
)::@NamedTuple{
    sm::Matrix{Float64},
    se::Matrix{Float64},
    ll::Matrix{Float64},
    ul::Matrix{Float64},
}
    # validate
    _check_var(method, [:normal, :boot], "method")

    # epoch lengths
    ep_len = size(s, 2)
    # number of epochs
    ep_n = size(s, 3)

    # pre-allocate outputs
    sm = zeros(ep_n, ep_len)
    se = zeros(ep_n, ep_len)
    ul = zeros(ep_n, ep_len)
    ll = zeros(ep_n, ep_len)

    # calculate over epochs
    for ep_idx = 1:ep_n
        msci_data = _msci95(@view(s[:, :, ep_idx]); n = n, method = method, rng = rng)
        sm[ep_idx, :] = msci_data.sm
        se[ep_idx, :] = msci_data.se
        ll[ep_idx, :] = msci_data.ll
        ul[ep_idx, :] = msci_data.ul
    end

    return (; sm, se, ll, ul)
end

"""
    _msci95(s1, s2)

Calculate mean difference, standard error and 95% CI between two vectors.

# Arguments

- `s1::AbstractVector`: signal vector
- `s2::AbstractVector`: signal vector

# Returns

Named tuple:

- `sm::Float64`: mean
- `se::Float64`: pooled standard error
- `ll::Float64`: lower 95% CI
- `ul::Float64`: upper 95% CI
"""
function _msci95(
    s1::AbstractVector,
    s2::AbstractVector,
)::@NamedTuple{
    sm::Float64,
    se::Float64,
    ll::Float64,
    ul::Float64,
}
    # validate
    length(s1) == length(s2) || throw(ArgumentError("s1 and s2 must have the same length."))

    sm = mean(s1) - mean(s2)
    s1_se = std(s1) / sqrt(length(s1))
    s2_se = std(s2) / sqrt(length(s2))
    se = sqrt(s1_se^2 + s2_se^2)
    ll = sm - 1.96 * se
    ul = sm + 1.96 * se

    return (; sm, se, ll, ul)
end

"""
    _msci95(s1, s2)

Calculate mean difference, standard error and 95% CI per channel and epoch for a 3-D signal array.

# Arguments

- `s1::AbstractArray`: signal array, shape (channels, samples, epochs)
- `s2::AbstractArray`: signal array, shape (channels, samples, epochs)

# Returns

Named tuple:

- `sm::Matrix{Float64}`: mean difference, shape (channels, epochs)
- `se::Matrix{Float64}`: pooled SE, shape (channels, epochs)
- `ll::Matrix{Float64}`: lower 95% CI, shape (channels, epochs)
- `ul::Matrix{Float64}`: upper 95% CI, shape (channels, epochs)
"""
function _msci95(
    s1::AbstractArray,
    s2::AbstractArray,
)::@NamedTuple{
    sm::Matrix{Float64},
    se::Matrix{Float64},
    ll::Matrix{Float64},
    ul::Matrix{Float64},
}
    # validate
    size(s1) == size(s2) || throw(ArgumentError("s1 and s2 must have the same size."))

    # number of channels
    ch_n = size(s1, 1)
    # number of epochs
    ep_n = size(s1, 3)

    # pre-allocate outputs
    sm = zeros(ch_n, ep_n)
    se = zeros(ch_n, ep_n)
    ll = zeros(ch_n, ep_n)
    ul = zeros(ch_n, ep_n)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        result = _msci95(
            @view(s1[ch_idx, :, ep_idx]),
            @view(s2[ch_idx, :, ep_idx]),
        )
        sm[ch_idx, ep_idx] = result.sm
        se[ch_idx, ep_idx] = result.se
        ll[ch_idx, ep_idx] = result.ll
        ul[ch_idx, ep_idx] = result.ul
    end

    return (; sm, se, ll, ul)
end

"""
    msci95(obj; <keyword arguments>)

Calculate mean, standard error and 95% CI for a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)
- `n::Int64=3`: bootstrap resampling factor
- `method::Symbol=:normal`: `:normal` (analytical) or `:boot` (bootstrap)
- `rng::AbstractRNG=Random.default_rng()`: random number generator of the bootstrap (e.g. `Random.Xoshiro(1)` for reproducible results)

# Returns

Named tuple:

- `sm::Matrix{Float64}`: mean
- `se::Matrix{Float64}`: standard error
- `ll::Matrix{Float64}`: lower 95% CI
- `ul::Matrix{Float64}`: upper 95% CI
"""
function msci95(
    obj::NeuroAnalyzer.NEURO;
    ch::Union{String, Vector{String}, Regex},
    n::Int64 = 3,
    method::Symbol = :normal,
    rng::AbstractRNG = Random.default_rng(),
    exclude_bad_channels::Bool = NeuroAnalyzer.exclude_bad_channels,
)::@NamedTuple{
    sm::Matrix{Float64},
    se::Matrix{Float64},
    ll::Matrix{Float64},
    ul::Matrix{Float64},
}
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    return NeuroAnalyzer._msci95(
        @view(obj.data[ch, :, :]);
        n = n,
        method = method,
        rng = rng,
    )
end

"""
    msci95(obj1, obj2; <keyword arguments>)

Calculate mean difference, standard error and 95% CI between two NEURO objects.

# Arguments

- `obj1::NeuroAnalyzer.NEURO`: input NEURO object
- `obj2:NeuroAnalyzer.NEURO`: input NEURO object
- `ch1::Union{String, Vector{String}, Regex}`: channel name(s) in `obj1`
- `ch2::Union{String, Vector{String}, Regex}`: channel name(s) in `obj2`
- `ep1::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj1`; `:all`: all epochs
- `ep2::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj2`; `:all`: all epochs
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true` and both objects are continuous, the samples in bad segments of either object (markers of type `"BAD"` of all channels or of the selected channels) are removed from both signals, so that the samples stay paired (default: the `exclude_bad_segments` preference, see `set_exclude_bad_segments()`)

# Returns

Named tuple:

- `sm::Matrix{Float64}`: mean difference, shape (channels, epochs)
- `se::Matrix{Float64}`: pooled SE, shape (channels, epochs)
- `ll::Matrix{Float64}`: lower 95% CI bound, shape (channels, epochs)
- `ul::Matrix{Float64}`: upper 95% CI bound, shape (channels, epochs)
"""
function msci95(
    obj1::NeuroAnalyzer.NEURO,
    obj2::NeuroAnalyzer.NEURO;
    ch1::Union{String, Vector{String}, Regex},
    ch2::Union{String, Vector{String}, Regex},
    ep1::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    ep2::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    exclude_bad_channels::Bool = NeuroAnalyzer.exclude_bad_channels,
    exclude_bad_segments::Bool = NeuroAnalyzer.exclude_bad_segments,
)::@NamedTuple{
    sm::Matrix{Float64},
    se::Matrix{Float64},
    ll::Matrix{Float64},
    ul::Matrix{Float64},
}
    ep1 = _ep(obj1, ep1)
    ep2 = _ep(obj2, ep2)
    # resolve the channel pairs (user order kept, bad pairs removed)
    ch1, ch2 = _ch_pairs(obj1, ch1, obj2, ch2, exclude_bad_channels)
    isempty(ch1) && throw(ArgumentError("No channels selected."))
    isempty(ch2) && throw(ArgumentError("No channels selected."))
    _check_channels(ch1, ch2)

    # validate epoch indices and ensure both objects have matching epoch structure
    _check_epochs(obj1, ep1)
    _check_epochs(obj2, ep2)
    # normalize scalar epoch arguments to vectors so indexing is uniform
    ep1 = _n2v(ep1)
    ep2 = _n2v(ep2)
    _check_epochs(ep1, ep2)
    epoch_len(obj1) == epoch_len(obj2) ||
        throw(ArgumentError("OBJ1 and OBJ2 must have the same epoch lengths."))

    s1, s2 = _seg_data(obj1, ch1, ep1, obj2, ch2, ep2, exclude_bad_segments)
    return NeuroAnalyzer._msci95(s1, s2)
end
