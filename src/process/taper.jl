export taper
export taper!

"""
    _taper(s; <keyword arguments>)

Taper the signal.

# Arguments

- `s::AbstractVector`: signal vector
- `t::Vector{<:Real}`

# Returns

- `Vector{Float64}`
"""
function _taper(s::AbstractVector; t::Vector{<:Real})::Vector{Float64}
    # validate
    length(t) == length(s) ||
        throw(ArgumentError("Taper and signal lengths must be equal."))

    return s .* t
end

"""
    _taper(s; <keyword arguments>)

Taper a 3-D signal array.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `t::Vector{<:Real}`

# Returns

- `Array{Float64, 3}`
"""
function _taper(s::AbstractArray; t::Vector{<:Real})::Array{Float64, 3}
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
        s_new[ch_idx, :, ep_idx] = _taper(@view(s[ch_idx, :, ep_idx]), t = t)
    end

    return s_new
end

"""
    taper(obj; <keyword arguments>)

Taper the signal.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `t::Vector{<:Real}`: taper; its length must be the epoch length

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# See also

`generate_window()`, `reflect()`

# Examples

```julia
eeg = taper(eeg; ch = "eeg", t = generate_window(:hann, epoch_len(eeg)))
```
"""
function taper(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    t::Vector{<:Real},
)::NA.NEURO
    obj_new = deepcopy(obj)
    taper!(obj_new; ch = ch, t = t)

    return obj_new
end

"""
    taper!(obj; <keyword arguments>)

Taper the signal in-place.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `t::Vector{<:Real}`: taper; its length must be the epoch length

# Returns

- `Nothing`

# See also

`generate_window()`, `reflect()`

# Examples

```julia
taper!(eeg; ch = "eeg", t = generate_window(:hann, epoch_len(eeg)))
```
"""
function taper!(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    t::Vector{<:Real},
)::Nothing
    # resolve channel names to integer indices
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    obj.data[ch, :, :] = _taper(obj.data[ch, :, :]; t = t)
    _history!(obj, "taper", (; ch, t))

    return nothing
end
