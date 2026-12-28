export add_signal
export add_signal!

"""
    _add_signal(s1, s2)

Add two equal-length signal vectors element-wise.

# Arguments

- `s1::AbstractVector`: target signal
- `s2::AbstractVector`: signal to add to `s1`; must have the same length as `s1`

# Returns

- `AbstractVector`: element-wise sum `s1 .+ s2`
"""
function _add_signal(s1::AbstractVector, s2::AbstractVector)::AbstractVector
    length(s1) == length(s2) || throw(ArgumentError("s1 and s2 must have the same length."))

    return s1 .+ s2
end

"""
    add_signal(obj; <keyword arguments>)

Add a signal vector to selected channels of a NEURO object.

The same signal `s` is added to every selected channel in every epoch. `s` must have the same length as one epoch of the signal (`epoch_len(obj)`). Channels are processed in parallel using `Threads.@threads`.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `s::AbstractVector`: signal to add; length must equal `epoch_len(obj)`

# Returns

- `NeuroAnalyzer.NEURO`: new object with `s` added to the selected channels

# See also

`replace_channel()`, `append_channel()`
"""
function add_signal(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    s::AbstractVector,
)::NA.NEURO
    obj_new = deepcopy(obj)
    add_signal!(obj_new; ch = ch, s = s)

    return obj_new
end

"""
    add_signal!(obj; <keyword arguments>)

Add a signal vector to selected channels of a NEURO object in-place.

The same signal `s` is added to every selected channel in every epoch. `s` must have the same length as one epoch of the signal (`epoch_len(obj)`). Channels are processed in parallel using `Threads.@threads`.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `s::AbstractVector`: signal to add; length must equal `epoch_len(obj)`

# Returns

- `Nothing`

# See also

`replace_channel()`, `append_channel()`
"""
function add_signal!(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    s::AbstractVector,
)::Nothing
    # validate s length against epoch length before any allocation
    length(s) == epoch_len(obj) ||
        throw(ArgumentError("Length of s must equal epoch_len(obj) ($(epoch_len(obj)))."))

    # resolve channel names to integer indices
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    # number of channels
    ch_n = length(ch)
    # number of epochs
    ep_n = nepochs(obj)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        obj.data[ch[ch_idx], :, ep_idx] =
            _add_signal(@view(obj.data[ch[ch_idx], :, ep_idx]), s)
    end

    _history!(obj, "add_signal", (; ch, s))

    return nothing
end
