export multiscale_entropy

"""
    _multiscale_entropy(s; <keyword arguments>)

Calculate multiscale entropy (MSE) for a 1-D signal vector (see `multiscale_entropy()`).

# Arguments

- `s::AbstractVector`: signal vector
- `m::Int64=2`: length of the compared sequences (≥ 1)
- `r::Real=0.2`: tolerance, as a fraction of the standard deviation of the original signal (of each channel and epoch); the same tolerance is used at all scales
- `scales::AbstractVector{Int64}=1:20`: scales: numbers of consecutive samples averaged

# Returns

- `Vector{Float64}`: sample entropy at each scale (nats; `NaN` if undefined)
"""
function _multiscale_entropy(
    s::AbstractVector;
    m::Int64 = 2,
    r::Real = 0.2,
    scales::AbstractVector{Int64} = 1:20,
)::Vector{Float64}
    # validate
    _check_multiscale_entropy(length(s), m, r, scales)

    # flat signal: all sequences are the same
    sd = std(s)
    sd == 0 && return zeros(length(scales))

    # the tolerance is that of the original signal
    return [_sample_entropy(_coarse_grain(s, k), m, r * sd) for k in scales]
end

# means of consecutive non-overlapping windows of `k` samples (an incomplete last window is
# not used)
_coarse_grain(s::AbstractVector, k::Int64)::Vector{Float64} =
    [mean(@view(s[((i - 1) * k + 1):(i * k)])) for i = 1:(length(s) ÷ k)]

"""
    _multiscale_entropy(s; <keyword arguments>)

Calculate multiscale entropy (MSE) for a 3-D signal array (see `multiscale_entropy()`).

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `m::Int64=2`: length of the compared sequences (≥ 1)
- `r::Real=0.2`: tolerance, as a fraction of the standard deviation of the original signal (of each channel and epoch); the same tolerance is used at all scales
- `scales::AbstractVector{Int64}=1:20`: scales: numbers of consecutive samples averaged

# Returns

- `Array{Float64, 3}`: sample entropy, shape (channels, scales, epochs)
"""
function _multiscale_entropy(
    s::AbstractArray;
    m::Int64 = 2,
    r::Real = 0.2,
    scales::AbstractVector{Int64} = 1:20,
)::Array{Float64, 3}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)
    _check_multiscale_entropy(size(s, 2), m, r, scales)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    # pre-allocate output
    e = zeros(ch_n, length(scales), ep_n)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        e[ch_idx, :, ep_idx] =
            _multiscale_entropy(@view(s[ch_idx, :, ep_idx]); m = m, r = r, scales = scales)
    end

    return e
end

"""
    multiscale_entropy(obj; <keyword arguments>)

Calculate multiscale entropy (MSE).

Multiscale entropy is the sample entropy of the signal at several time scales: at scale `k` the signal is coarse-grained (means of consecutive, non-overlapping windows of `k` samples) before the sample entropy is calculated. White noise is irregular only at the shortest scales (the entropy decreases with the scale), while signals with long-range correlations (e.g. 1/f noise) remain irregular at all scales.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `m::Int64=2`: length of the compared sequences (≥ 1)
- `r::Real=0.2`: tolerance, as a fraction of the standard deviation of the original signal (of each channel and epoch); the same tolerance is used at all scales
- `scales::AbstractVector{Int64}=1:20`: scales: numbers of consecutive samples averaged
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true`, bad segments (markers of type `"BAD"` of all channels or of the selected channels) of a continuous signal are not used: their samples are removed and the remaining parts are joined (default: the `exclude_bad_segments` preference, see `set_exclude_bad_segments()`)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

Named tuple:

- `mse::Array{Float64, 3}`: sample entropy (nats), shape (channels, scales, epochs); `NaN` if undefined (no sequences of `m` or `m + 1` samples match; see `entropy()`)
- `scales::Vector{Int64}`: scales
- `t::Vector{Float64}`: scales in milliseconds (duration of the averaged windows)

# Notes

- The coarse-grained signal at scale `k` has `k` times fewer samples: a warning is given if fewer than 100 samples remain at the largest scale (at least 10ᵐ to 20ᵐ samples are recommended).
- The scales are in samples, so they depend on the sampling rate: compare signals with the same sampling rate and filters.
- All pairs of sequences are compared: the calculation is slow for long signals (e.g. minutes of a continuous recording); divide them into epochs.

# See also

`approximate_entropy()`, `permutation_entropy()`, `spectral_entropy()`, `entropy()`, `negentropy()`

# Examples

```julia
e = epoch(eeg; ep_len = 10)
m = multiscale_entropy(e; ch = "Fz")
```

# References

1. Costa M, Goldberger AL, Peng CK. Multiscale entropy analysis of complex physiologic time series. Phys Rev Lett. 2002;89(6):068102.
2. Costa M, Goldberger AL, Peng CK. Multiscale entropy analysis of biological signals. Phys Rev E Stat Nonlin Soft Matter Phys. 2005;71(2):021906.
"""
function multiscale_entropy(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    m::Int64 = 2,
    r::Real = 0.2,
    scales::AbstractVector{Int64} = 1:20,
    exclude_bad_channels::Bool = NA.exclude_bad_channels,
    exclude_bad_segments::Bool = NA.exclude_bad_segments,
)::@NamedTuple{
    mse::Array{Float64, 3},
    scales::Vector{Int64},
    t::Vector{Float64},
}
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    s = _seg_data(obj, ch, exclude_bad_segments)
    mse = _multiscale_entropy(s; m = m, r = r, scales = scales)
    n = size(s, 2) ÷ maximum(scales)
    n < 100 && _warn(
        "Only $n samples remain at the scale $(maximum(scales)): the sample entropy is unreliable; use longer epochs or smaller scales.",
    )

    return (; mse, scales = collect(scales), t = scales ./ sr(obj) .* 1000)
end

# check the arguments of `multiscale_entropy()`; `n`: number of samples
function _check_multiscale_entropy(
    n::Int64,
    m::Int64,
    r::Real,
    scales::AbstractVector{Int64},
)::Nothing
    m >= 1 || throw(ArgumentError("m must be ≥ 1."))
    r > 0 || throw(ArgumentError("r must be > 0."))
    isempty(scales) && throw(ArgumentError("scales must not be empty."))
    minimum(scales) >= 1 || throw(ArgumentError("scales must be ≥ 1."))
    n ÷ maximum(scales) > m + 1 || throw(
        ArgumentError(
            "Signal ($(n) samples) is too short for the scale $(maximum(scales)).",
        ),
    )
    return nothing
end
