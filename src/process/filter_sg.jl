export filter_sg
export filter_sg!

"""
    _filter_sg(s; <keyword arguments>)

Filter a signal using a Savitzky-Golay smoothing filter.

Fits a polynomial of degree `order` to successive overlapping windows of `window` samples using least squares, then uses the fitted polynomial to replace each sample. Preserves peak heights and widths better than a simple moving average.

# Arguments

- `s::AbstractVector`: signal vector; must have at least `window` elements
- `order::Int64=6`: polynomial degree; must satisfy `2 ≤ order < window`
- `window::Int64=11`: filter window length (number of coefficients); must be odd and satisfy `1 ≤ window ≤ length(s)`

# Returns

- `Vector{Float64}`: filtered signal of the same length as `s`
"""
function _filter_sg(
    s::AbstractVector;
    order::Int64 = 6,
    window::Int64 = 11,
)::Vector{Float64}
    # validate
    (window >= 1 && window <= length(s)) ||
        throw(ArgumentError("window must be in [1, $(length(s))]."))
    isodd(window) || throw(ArgumentError("window must be odd."))
    order >= 2 || throw(ArgumentError("order must be ≥ 2."))
    order < window || throw(ArgumentError("order must be < window ($window)."))

    return savitzky_golay(s, window, order).y
end

"""
    _filter_sg(s; <keyword arguments>)

Apply a Savitzky-Golay filter to every channel × epoch slice of a 3-D signal array.

# Arguments

- `s::AbstractArray`: 3-D signal array, shape (channels, samples, epochs)
- `order::Int64=6`: polynomial degree; must satisfy `2 ≤ order < window`
- `window::Int64=11`: filter window length (number of coefficients); must be odd and satisfy `1 ≤ window ≤ size(s, 2)`

# Returns

- `Array{Float64, 3}`: filtered array of the same shape as `s`
"""
function _filter_sg(
    s::AbstractArray;
    order::Int64 = 6,
    window::Int64 = 11,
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
            _filter_sg(@view(s[ch_idx, :, ep_idx]); order = order, window = window)
    end

    return s_filtered
end

"""
    filter_sg(obj; <keyword arguments>)

Apply a Savitzky-Golay filter to selected channels of a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `order::Int64=6`: polynomial degree; must satisfy `2 ≤ order < window`
- `window::Int64=11`: filter window length (number of coefficients); must be odd and satisfy `1 ≤ window ≤ epoch_len(obj)`

# Returns

- `NeuroAnalyzer.NEURO`: new object with filtered channels

# See also

`filter_poly()`, `filter_mavg()`, `filter_mmed()`

# Examples

```julia
eeg = filter_sg(eeg; ch = "eeg", order = 4, window = 15)
```
"""
function filter_sg(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    order::Int64 = 6,
    window::Int64 = 11,
)::NA.NEURO
    obj_new = deepcopy(obj)
    filter_sg!(obj_new; ch = ch, order = order, window = window)

    return obj_new
end

"""
    filter_sg!(obj; <keyword arguments>)

Apply a Savitzky-Golay filter in-place to selected channels of a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `order::Int64=6`: polynomial degree; must satisfy `2 ≤ order < window`
- `window::Int64=11`: filter window length (number of coefficients); must be odd and satisfy `1 ≤ window ≤ epoch_len(obj)`

# Returns

- `Nothing`

# See also

`filter_poly()`, `filter_mavg()`, `filter_mmed()`

# Examples

```julia
filter_sg!(eeg; ch = "eeg", order = 4, window = 15)
```
"""
function filter_sg!(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    order::Int64 = 6,
    window::Int64 = 11,
)::Nothing
    # resolve channel names to integer indices
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    obj.data[ch, :, :] = _filter_sg(obj.data[ch, :, :]; order = order, window = window)
    _history!(obj, "filter_sg", (; ch, order, window))

    return nothing
end
