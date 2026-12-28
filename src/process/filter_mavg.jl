export filter_mavg
export filter_mavg!

"""
    _filter_mavg(s; <keyword arguments>)

Filter a signal using a weighted moving average with an optional threshold.

Samples within the threshold band `[mean(s) − t×std(s), mean(s) + t×std(s)]` are left unchanged; only outliers outside that band are replaced by the local weighted mean. When `t = 0` (default) every sample is filtered.

# Arguments

- `s::AbstractVector`: signal vector
- `k::Int64=8`: half-window length; full window is `N = 2k + 1` samples; for a desired normalized cutoff `F = f/fs` of the (unweighted) moving average, `N ≈ sqrt(0.196202 + F^2) / F`, i.e. `k = round(Int, (N - 1) / 2)`; must satisfy `1 ≤ k < length(s)`
- `t::Real=0`: threshold multiplier (≥ 0); `t = 0` filters all samples
- `ww::AbstractVector=ones(2k+1)`: weighting window of length `2k + 1`; the weighted mean is `sum(w .* s) / sum(w)`

# Returns

- `Vector{Float64}`: filtered signal of the same length as `s`

# References

1. https://dsp.stackexchange.com/questions/9966/what-is-the-cutoff-frequency-of-a-moving-average-filter
"""
function _filter_mavg(
    s::AbstractVector;
    k::Int64 = 8,
    t::Real = 0,
    ww::AbstractVector = ones(2 * k + 1),
)::Vector{Float64}
    # check k
    _in(k, (1, length(s) - 1), "k")
    # check weighting window
    length(ww) == 2 * k + 1 ||
        throw(ArgumentError("length(ww) must be 2k + 1 ($(2k + 1))."))

    # cache threshold bounds once
    s_mean = mean(s)
    s_std = std(s)
    lo = s_mean - t * s_std
    hi = s_mean + t * s_std

    # unfiltered samples stay at their original value
    s_filtered = Vector{Float64}(s)

    # centered window [idx-k … idx+k], truncated at the signal edges (with the matching
    # part of the weighting window)
    n = length(s)
    @inbounds for idx = 1:n
        (t <= 0 || s[idx] < lo || s[idx] > hi) || continue
        i1 = max(1, idx - k)
        i2 = min(n, idx + k)
        x, w = 0.0, 0.0
        @simd for i = i1:i2
            x += s[i] * ww[i - idx + k + 1]
            w += ww[i - idx + k + 1]
        end
        s_filtered[idx] = x / w
    end

    return s_filtered
end

"""
    _filter_mavg(s; <keyword arguments>)

Apply a weighted moving average filter to every channel × epoch slice of a 3-D signal array.

# Arguments

- `s::AbstractArray`: 3-D signal array, shape (channels, samples, epochs)
- `k::Int64=8`: half-window length; full window is `N = 2k + 1` samples; for a desired normalized cutoff `F = f/fs` of the (unweighted) moving average, `N ≈ sqrt(0.196202 + F^2) / F`, i.e. `k = round(Int, (N - 1) / 2)`; must satisfy `1 ≤ k < length(s)`
- `t::Real=0`: threshold multiplier (≥ 0). `t = 0` filters all samples
- `ww::AbstractVector=ones(2k+1)`: weighting window of length `2k + 1`; the weighted mean is `sum(w .* s) / sum(w)`

# Returns

- `Array{Float64, 3}`: filtered array of the same shape as `s`
"""
function _filter_mavg(
    s::AbstractArray;
    k::Int64 = 8,
    t::Real = 0,
    ww::AbstractVector = ones(2 * k + 1),
)::Array{Float64, 3}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    # pre-allocate output
    s_filtered = similar(s, Float64)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        s_filtered[ch_idx, :, ep_idx] =
            _filter_mavg(@view(s[ch_idx, :, ep_idx]), k = k, t = t, ww = ww)
    end

    return s_filtered
end

"""
    filter_mavg(obj; <keyword arguments>)

Apply a weighted moving average filter to selected channels of a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `k::Int64=8`: half-window length; full window is `N = 2k + 1` samples; for a desired normalized cutoff `F = f/fs` of the (unweighted) moving average, `N ≈ sqrt(0.196202 + F^2) / F`, i.e. `k = round(Int, (N - 1) / 2)`; must satisfy `1 ≤ k < length(s)`
- `t::Real=0`: threshold multiplier (≥ 0). `t = 0` filters all samples
- `ww::AbstractVector=ones(2k+1)`: weighting window of length `2k + 1`; the weighted mean is `sum(w .* s) / sum(w)`

# Returns

- `NeuroAnalyzer.NEURO`: new object with filtered channels

# See also

`filter_mmed()`, `filter_sg()`, `filter_poly()`

# Examples

```julia
eeg = filter_mavg(eeg; ch = "eeg", k = 4)
```
"""
function filter_mavg(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    k::Int64 = 8,
    t::Real = 0,
    ww::AbstractVector = ones(2 * k + 1),
)::NA.NEURO
    obj_new = deepcopy(obj)
    filter_mavg!(obj_new; ch = ch, k = k, t = t, ww = ww)

    return obj_new
end

"""
    filter_mavg!(obj; <keyword arguments>)

Apply a weighted moving average filter in-place to selected channels of a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `k::Int64=8`: half-window length; full window is `N = 2k + 1` samples; for a desired normalized cutoff `F = f/fs` of the (unweighted) moving average, `N ≈ sqrt(0.196202 + F^2) / F`, i.e. `k = round(Int, (N - 1) / 2)`; must satisfy `1 ≤ k < length(s)`
- `t::Real=0`: threshold multiplier (≥ 0). `t = 0` filters all samples
- `ww::AbstractVector=ones(2k+1)`: weighting window of length `2k + 1`; the weighted mean is `sum(w .* s) / sum(w)`

# Returns

- `Nothing`

# See also

`filter_mmed()`, `filter_sg()`, `filter_poly()`

# Examples

```julia
filter_mavg!(eeg; ch = "eeg", k = 4)
```
"""
function filter_mavg!(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    k::Int64 = 8,
    t::Real = 0,
    ww::AbstractVector = ones(2 * k + 1),
)::Nothing
    # resolve channel names to integer indices
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    # sampling rate
    fs = sr(obj)

    # window length
    wlen = 2 * k + 1
    _info("Window length: $wlen samples")
    _info("Approximate cutoff: $(round(0.442947 / sqrt(wlen^2 - 1) * fs, digits = 2)) Hz")
    for z = 1:4
        _info("Zero $z at: $(round(z * fs / wlen, digits = 2)) Hz")
    end

    obj.data[ch, :, :] = _filter_mavg(
        @view(obj.data[ch, :, :]); k = k, t = t, ww = ww,
    )
    _history!(obj, "filter_mavg", (; ch, k, t, ww))

    return nothing
end
