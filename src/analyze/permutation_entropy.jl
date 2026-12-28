export permutation_entropy

"""
    _permutation_entropy(s; <keyword arguments>)

Calculate permutation entropy for a 1-D signal vector (see `permutation_entropy()`).

# Arguments

- `s::AbstractVector`: signal vector
- `m::Int64=3`: order: number of samples of a pattern (2 to 7)
- `tau::Int64=1`: delay between the samples of a pattern, in samples; larger delays describe slower activity
- `norm::Bool=true`: if `true`, divide by the largest possible entropy, log₂(`m!`): values from 0 to 1; otherwise the entropy is in bits

# Returns

- `Float64`: permutation entropy
"""
function _permutation_entropy(
    s::AbstractVector;
    m::Int64 = 3,
    tau::Int64 = 1,
    norm::Bool = true,
)::Float64
    # validate
    _check_permutation_entropy(length(s), m, tau)

    # equal values are ordered by time (the default of ComplexityMeasures orders them at
    # random: the result would not be reproducible)
    p = ComplexityMeasures.probabilities(OrdinalPatterns{m}(tau, isless), s)
    e = _shannon_bits(p)

    return norm ? e / log2(factorial(m)) : e
end

"""
    _permutation_entropy(s; <keyword arguments>)

Calculate permutation entropy for a 3-D signal array (see `permutation_entropy()`).

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `m::Int64=3`: order: number of samples of a pattern (2 to 7)
- `tau::Int64=1`: delay between the samples of a pattern, in samples; larger delays describe slower activity
- `norm::Bool=true`: if `true`, divide by the largest possible entropy, log₂(`m!`): values from 0 to 1; otherwise the entropy is in bits

# Returns

- `Matrix{Float64}`: permutation entropy, shape (channels, epochs)
"""
function _permutation_entropy(
    s::AbstractArray;
    m::Int64 = 3,
    tau::Int64 = 1,
    norm::Bool = true,
)::Matrix{Float64}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)
    _check_permutation_entropy(size(s, 2), m, tau)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    # pre-allocate output
    e = zeros(ch_n, ep_n)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        e[ch_idx, ep_idx] =
            _permutation_entropy(@view(s[ch_idx, :, ep_idx]); m = m, tau = tau, norm = norm)
    end

    return e
end

"""
    permutation_entropy(obj; <keyword arguments>)

Calculate permutation entropy.

Permutation entropy is the Shannon entropy of the ordinal patterns of the signal: each sequence of `m` samples, `tau` samples apart, is replaced by the order of its values, and the entropy of the relative frequencies of the patterns is calculated. It is low for regular signals (few patterns) and highest for white noise (all `m!` patterns equally frequent). Only the order of the values is used, so the result does not depend on the amplitude of the signal and is little affected by outliers and slow drifts.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `m::Int64=3`: order: number of samples of a pattern (2 to 7)
- `tau::Int64=1`: delay between the samples of a pattern, in samples; larger delays describe slower activity
- `norm::Bool=true`: if `true`, divide by the largest possible entropy, log₂(`m!`): values from 0 to 1; otherwise the entropy is in bits
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true`, bad segments (markers of type `"BAD"` of all channels or of the selected channels) of a continuous signal are not used: their samples are removed and the remaining parts are joined (default: the `exclude_bad_segments` preference, see `set_exclude_bad_segments()`)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

- `Matrix{Float64}`: permutation entropy, shape (channels, epochs)

# Notes

The signal should be much longer than `m!` samples (e.g. at least 5 × `m!`), otherwise not all patterns can occur and the entropy is underestimated. Equal values are ordered by time.

With a high sampling rate and `tau = 1`, neighboring samples of a low-pass filtered signal are similar, so mostly rising and falling patterns occur: the result depends on the sampling rate and on the low-pass filter. Compare only signals with the same sampling rate and filters.

# See also

`approximate_entropy()`, `multiscale_entropy()`, `spectral_entropy()`, `entropy()`, `negentropy()`

# References

1. Bandt C, Pompe B. Permutation entropy: a natural complexity measure for time series. Phys Rev Lett. 2002;88(17):174102.
2. Olofsen E, Sleigh JW, Dahan A. Permutation entropy of the electroencephalogram: a measure of anaesthetic drug effect. Br J Anaesth. 2008;101(6):810-821.
"""
function permutation_entropy(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    m::Int64 = 3,
    tau::Int64 = 1,
    norm::Bool = true,
    exclude_bad_channels::Bool = NA.exclude_bad_channels,
    exclude_bad_segments::Bool = NA.exclude_bad_segments,
)::Matrix{Float64}
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    return _permutation_entropy(
        _seg_data(obj, ch, exclude_bad_segments);
        m = m,
        tau = tau,
        norm = norm,
    )
end

# Shannon entropy of the probabilities `p`, in bits (0 log 0 = 0)
_shannon_bits(p)::Float64 = max(0.0, -sum(x -> x > 0 ? x * log2(x) : 0.0, p))

# check the arguments of `permutation_entropy()`; `n`: number of samples
function _check_permutation_entropy(n::Int64, m::Int64, tau::Int64)::Nothing
    2 <= m <= 7 || throw(ArgumentError("m must be in [2, 7]."))
    tau >= 1 || throw(ArgumentError("tau must be ≥ 1."))
    n > (m - 1) * tau ||
        throw(ArgumentError("Signal must have more than $((m - 1) * tau) samples."))
    return nothing
end
