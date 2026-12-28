export normpower
export normpower!

"""
    _normpower(s)

Return a signal with normalized power (amplitudes divided by the root-mean-squared value of the entire signal).

# Arguments

- `s::AbstractVector`: signal vector

# Returns

- `Vector{Float64}`
"""
function _normpower(s::AbstractVector)::Vector{Float64}
    rms = _amp(s).rms_amp
    # an all-zero signal stays unchanged
    return rms == 0 ? Vector{Float64}(s) : s ./ rms
end

"""
    _normpower(s)

Return a signal with normalized power (amplitudes divided by the root-mean-squared value of the entire signal) for a 3-D signal array.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)

# Returns

- `Array{Float64, 3}`
"""
function _normpower(s::AbstractArray)::Array{Float64, 3}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    # pre-allocate output
    s_new = similar(s, Float64)

    # calculate over channels and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        s_new[ch_idx, :, ep_idx] = _normpower(@view(s[ch_idx, :, ep_idx]))
    end

    return s_new
end

"""
    normpower(obj; <keyword arguments>)

Return a copy of `obj` with normalized power of selected channels (amplitudes divided by the root-mean-squared value of the entire signal).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# See also

`normalize()`, `standardize()`
"""
function normpower(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
)::NA.NEURO
    obj_new = deepcopy(obj)
    normpower!(obj_new; ch = ch)

    return obj_new
end

"""
    normpower!(obj; <keyword arguments>)

Normalize the power of selected channels in-place (amplitudes divided by the root-mean-squared value of the entire signal).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)

# Returns

- `Nothing`

# See also

`normalize()`, `standardize()`
"""
function normpower!(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
)::Nothing
    # resolve channel names to integer indices
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    obj.data[ch, :, :] = _normpower(obj.data[ch, :, :])
    _history!(obj, "normpower", (; ch))

    return nothing
end
