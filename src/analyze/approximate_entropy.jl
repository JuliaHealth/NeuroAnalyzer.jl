export approximate_entropy

"""
    _approximate_entropy(s; <keyword arguments>)

Calculate approximate entropy (ApEn) for a 1-D signal vector (see `approximate_entropy()`).

# Arguments

- `s::AbstractVector`: signal vector
- `m::Int64=2`: length of the compared sequences (≥ 2)
- `r::Real=0.2`: tolerance, as a fraction of the standard deviation of the signal (of each channel and epoch)

# Returns

- `Float64`: approximate entropy (nats)
"""
function _approximate_entropy(
    s::AbstractVector;
    m::Int64 = 2,
    r::Real = 0.2,
)::Float64
    # validate
    _check_approximate_entropy(length(s), m, r)

    # flat signal: all sequences are the same
    sd = std(s)
    sd == 0 && return 0.0

    x = Vector{Float64}(s)
    return _apen_phi(x, r * sd, Val(m)) - _apen_phi(x, r * sd, Val(m + 1))
end

# mean logarithm of the fraction of sequences of K samples within `r` of each sequence (itself
# included)
function _apen_phi(x::Vector{Float64}, r::Float64, ::Val{K})::Float64 where {K}
    n = length(x) - K + 1
    e, p = _sorted_sequences(x, n, K)
    c = ones(Int64, n)
    j2 = 1
    @inbounds for i = 1:(n - 1)
        while j2 < n && e[j2 + 1, 1] - e[i, 1] <= r
            j2 += 1
        end
        ei = ntuple(k -> e[i, k], Val(K))
        ci = 0
        @simd for j = (i + 1):j2
            # the first samples are within r
            m = mapreduce(
                k -> k == 1 || abs(e[j, k] - ei[k]) <= r,
                &,
                ntuple(identity, Val(K)),
            )
            ci += m
            c[j] += m
        end
        c[i] += ci
    end
    c[p] = c[:]
    return sum(k -> log(k / n), c) / n
end

"""
    _approximate_entropy(s; <keyword arguments>)

Calculate approximate entropy (ApEn) for a 3-D signal array (see `approximate_entropy()`).

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `m::Int64=2`: length of the compared sequences (≥ 2)
- `r::Real=0.2`: tolerance, as a fraction of the standard deviation of the signal (of each channel and epoch)

# Returns

- `Matrix{Float64}`: approximate entropy (nats), shape (channels, epochs)
"""
function _approximate_entropy(
    s::AbstractArray;
    m::Int64 = 2,
    r::Real = 0.2,
)::Matrix{Float64}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)
    _check_approximate_entropy(size(s, 2), m, r)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    # pre-allocate output
    e = zeros(ch_n, ep_n)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        e[ch_idx, ep_idx] = _approximate_entropy(@view(s[ch_idx, :, ep_idx]); m = m, r = r)
    end

    return e
end

"""
    approximate_entropy(obj; <keyword arguments>)

Calculate approximate entropy (ApEn).

Approximate entropy describes the regularity of the signal: the logarithmic likelihood that sequences of `m` samples that are similar (all differences within the tolerance) remain similar when extended by one sample. Low values: regular, predictable signal; high values: irregular signal.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `m::Int64=2`: length of the compared sequences (≥ 2)
- `r::Real=0.2`: tolerance, as a fraction of the standard deviation of the signal (of each channel and epoch)
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true`, bad segments (markers of type `"BAD"` of all channels or of the selected channels) of a continuous signal are not used: their samples are removed and the remaining parts are joined (default: the `exclude_bad_segments` preference, see `set_exclude_bad_segments()`)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

- `Matrix{Float64}`: approximate entropy (nats), shape (channels, epochs)

# Notes

Each sequence is also compared with itself, so approximate entropy is always defined, but it is biased towards regularity and depends on the length of the signal: compare only signals of the same length. Sample entropy (`entropy()`, `multiscale_entropy()`) does not count self-matches and depends less on the length.

All pairs of sequences are compared: the calculation is slow for long signals (e.g. minutes of a continuous recording); divide them into epochs.

# See also

`multiscale_entropy()`, `permutation_entropy()`, `spectral_entropy()`, `entropy()`, `negentropy()`

# References

1. Pincus SM. Approximate entropy as a measure of system complexity. Proc Natl Acad Sci U S A. 1991;88(6):2297-2301.
2. Richman JS, Moorman JR. Physiological time-series analysis using approximate entropy and sample entropy. Am J Physiol Heart Circ Physiol. 2000;278(6):H2039-H2049.
"""
function approximate_entropy(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    m::Int64 = 2,
    r::Real = 0.2,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    exclude_bad_segments::Bool = _exclude_bad_segments(),
)::Matrix{Float64}
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    return _approximate_entropy(_seg_data(obj, ch, exclude_bad_segments); m = m, r = r)
end

# check the arguments of `approximate_entropy()`; `n`: number of samples
function _check_approximate_entropy(n::Int64, m::Int64, r::Real)::Nothing
    m >= 2 || throw(ArgumentError("m must be ≥ 2."))
    r > 0 || throw(ArgumentError("r must be > 0."))
    n > m + 1 || throw(ArgumentError("Signal must have more than $(m + 1) samples."))
    return nothing
end
