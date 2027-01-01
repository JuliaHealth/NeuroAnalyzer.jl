export covm

"""
    _covm(s; <keyword arguments>)

A single channel has no cross-channel covariance for a 1-D signal vector.

The 1×1 result is simply the signal's own variance.

# Arguments

- `s::AbstractVector`: signal vector
- `norm::Bool=false`: if `true`, normalize covariance matrix matrix

# Returns

- `Matrix{Float64}`: 1×1 covariance matrix (`[var(s)]`)
"""
function _covm(s::AbstractVector; norm::Bool = false)::Matrix{Float64}
    # 1×1 variance matrix
    cm = fill(Statistics.var(s), 1, 1)

    # normalize if requested
    norm && (cm = m_norm(cm))

    return cm
end

"""
    _covm(s1, s2; <keyword arguments>)

Calculate covariance matrix of two signals.

# Arguments

- `s1::AbstractVector`: signal vector
- `s2::AbstractVector`: signal vector
- `norm::Bool=false`: if `true`, normalize covariance matrix

# Returns

- `Matrix{Float64}`: 2×2 covariance matrix
"""
function _covm(s1::AbstractVector, s2::AbstractVector; norm::Bool = false)::Matrix{Float64}
    # validate
    length(s1) == length(s2) || throw(ArgumentError("s1 and s2 must have the same length."))

    # compute the 2×2 channels-vs-channels covariance matrix
    # hcat → n×2; cor → 2×2
    cm = Statistics.cov(hcat(s1, s2))

    # normalize if requested
    norm && (cm = m_norm(cm))

    return cm
end

"""
    _covm(s; <keyword arguments>)

Calculate covariance matrix of a matrix.

# Arguments

- `s::AbstractMatrix`: signal matrix (channels, samples)
- `norm::Bool=false`: if `true`, normalize covariance matrix

# Returns

- `Matrix{Float64}`: covariance matrix, shape `(channels, channels)`
"""
function _covm(s::AbstractMatrix; norm::Bool = false)::Matrix{Float64}
    # transpose so columns are channels
    # Statistics.cov then returns the channels × channels covariance matrix
    cm = Statistics.cov(s')

    # normalize if requested
    norm && (cm = m_norm(cm))

    return cm
end

"""
    _covm(s; <keyword arguments>)

Calculate covariance matrix for a 3-D signal array.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `norm::Bool=false`: if `true`, normalize covariance matrix

# Returns

- `Array{Float64, 3}`: covariance matrix, shape `(channels, channels, epochs)`
"""
function _covm(s::AbstractArray; norm::Bool = false)::Array{Float64, 3}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    # pre-allocate output
    cm = zeros(ch_n, ch_n, ep_n)

    # calculate over epochs
    @inbounds Threads.@threads for ep_idx = 1:ep_n
        cm[:, :, ep_idx] = _covm(@view(s[:, :, ep_idx]), norm = norm)
    end

    return cm
end

"""
    covm(obj; <keyword arguments>)

Calculate covariance matrix between all channel pairs within a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true`, bad segments (markers of type `"BAD"` of all channels or of the selected channels) of a continuous signal are not used: their samples are removed and the remaining parts are joined (default: the `exclude_bad_segments` preference, see `set_prefs()`)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)
- `norm::Bool=false`: if `true`, normalize covariance matrix

# Returns

`NeuroAnalyzer.CONNECTIVITY`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `cov::Array{Float64, 3}`: covariance matrix, shape `(channels, channels, epochs)`

# See also

`plot(connectivity)`, `corm()`, `corr()`, `cosim()`, `noise_cov()`

# Examples

```julia
e = epoch(eeg; ep_len = 10)
m = covm(e; ch = "eeg")
# epoch 1
plot(m; ep = 1)
```
"""
function covm(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    norm::Bool = false,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    exclude_bad_segments::Bool = _exclude_bad_segments(),
)::NA.CONNECTIVITY
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    cov = _covm(_seg_data(obj, ch, exclude_bad_segments); norm = norm)
    return _result(NA.CONNECTIVITY, :covm, obj, ch, (; cov); norm)
end
