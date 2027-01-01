export corm

"""
    _corm(s1, s2; <keyword arguments>)

Computes the channel × channel Pearson correlation matrix for two 1-D signal vectors.

# Arguments

- `s1::AbstractVector`: signal vector
- `s2::AbstractVector`: signal vector
- `norm::Bool = false`: normalize correlation matrix

# Returns

- `Matrix{Float64}`: 2×2 correlation matrix
"""
function _corm(s1::AbstractVector, s2::AbstractVector; norm::Bool = false)::Matrix{Float64}
    # validate
    length(s1) == length(s2) || throw(ArgumentError("s1 and s2 must have the same length."))

    # compute the 2×2 channels-vs-channels correlation matrix
    # hcat → n×2; cor → 2×2
    cm = Statistics.cor(hcat(s1, s2))

    # normalize if requested
    norm && (cm = m_norm(cm))

    return cm
end

"""
    _corm(s; <keyword arguments>)

Calculate corelation matrix of channels × time points matrix.

# Arguments

- `s::AbstractMatrix`: signal matrix (channels, samples)
- `norm::Bool=false`: normalize correlation matrix

# Returns

- `Matrix{Float64}`: correlation matrix, shape (channels × channels)
"""
function _corm(s::AbstractMatrix; norm::Bool = false)::Matrix{Float64}
    # transpose so columns are channels
    # Statistics.cor then returns the channels × channels Pearson correlation matrix
    cm = Statistics.cor(s')

    # normalize if requested
    norm && (cm = m_norm(cm))

    return cm
end

"""
    _corm(s; <keyword arguments>)

Calculate correlation matrix for a 3-D signal array.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `norm::Bool=false`: normalize correlation matrix

# Returns

- `Array{Float64, 3}`: correlation matrix for each epoch, shape (channels, channels, epochs)
"""
function _corm(s::AbstractArray; norm::Bool = false)::Array{Float64, 3}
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
        cm[:, :, ep_idx] = _corm(@view(s[:, :, ep_idx]), norm = norm)
    end

    return cm
end

"""
     corm(obj; <keyword arguments>)

Calculate correlation matrix for a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true`, bad segments (markers of type `"BAD"` of all channels or of the selected channels) of a continuous signal are not used: their samples are removed and the remaining parts are joined (default: the `exclude_bad_segments` preference, see `set_prefs()`)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)
- `norm::Bool=false`: normalize matrix

# Returns

`NeuroAnalyzer.CONNECTIVITY`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `cor::Array{Float64, 3}`: correlation matrix for each epoch, shape (channels, channels, epochs)

# See also

`plot(connectivity)`, `covm()`, `corr()`, `cosim()`, `plot_matrix()`

# Examples

```julia
e = epoch(eeg; ep_len = 10)
m = corm(e; ch = "eeg")
# epoch 1
plot(m; ep = 1)
```
"""
function corm(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    norm::Bool = false,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    exclude_bad_segments::Bool = _exclude_bad_segments(),
)::NA.CONNECTIVITY
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    cor = _corm(_seg_data(obj, ch, exclude_bad_segments); norm = norm)
    return _result(NA.CONNECTIVITY, :corm, obj, ch, (; cor); norm)
end
