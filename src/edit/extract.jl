export extract_channel
export extract_epoch
export extract_epoch!
export extract_data

"""
    extract_channel(obj; <keyword arguments>)

Extract data from a single channel as a 3-D array.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::String`: channel name; must resolve to exactly one channel

# Returns

- `Array{Float64, 3}`: shape (1, epoch_len, nepochs)

# See also

`extract_data()`, `keep_channel()`
"""
function extract_channel(obj::NA.NEURO; ch::String)::Array{Float64, 3}
    # resolve channel names to integer indices
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))
    length(ch) == 1 || throw(ArgumentError("ch must resolve to exactly one channel."))
    ch = ch[1]

    return reshape(obj.data[ch, :, :], 1, epoch_len(obj), nepochs(obj))
end

"""
    extract_epoch(obj; <keyword arguments>)

Return a new NEURO object containing only the specified epoch.

The returned object has a single epoch; time vectors are rebuilt consistently from the original epoch time axis.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ep::Int64`: epoch index

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# See also

`keep_epoch()`, `extract_data()`
"""
function extract_epoch(obj::NA.NEURO; ep::Int64)::NA.NEURO
    # the data are replaced, not modified: they do not have to be copied
    obj_new = _copy_shared(obj)
    extract_epoch!(obj_new; ep = ep)

    return _own_data!(obj_new, obj)
end

"""
    extract_epoch!(obj; <keyword arguments>)

Keep only the specified epoch in-place.

The object then has a single epoch; time vectors are rebuilt consistently from the original epoch time axis.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ep::Int64`: epoch index

# Returns

- `Nothing`

# See also

`keep_epoch()`, `extract_data()`
"""
function extract_epoch!(obj::NA.NEURO; ep::Int64)::Nothing
    # validate
    _check_epochs(obj, ep)

    obj.epochs = _epochs_table(obj)[[ep], :]
    obj.data = reshape(obj.data[:, :, ep], nchannels(obj), epoch_len(obj), 1)
    obj.time_pts, obj.epoch_time = _get_t(obj)

    # keep the markers of the extracted epoch, relative to its start
    el = epoch_len(obj)
    obj.markers = _remap_markers(
        obj.markers, sr(obj), s -> (s - 1) ÷ el + 1 == ep ? (s - 1) % el + 1 : nothing,
    )

    _history!(obj, "extract_epoch", (; ep))

    return nothing
end

"""
    extract_data(obj; <keyword arguments>)

Extract signal data for specified channels and epochs.

Optionally return the corresponding time vectors alongside the data.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `ep::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: index of epochs, default is all epochs; `:all`: all epochs
- `time::Bool=false`: if `true`, also return `obj.time_pts`
- `etime::Bool=false`: if `true`, also return `obj.epoch_time`

# Returns

- `Array{Float64, 3}`: data, shape (n_ch, epoch_len, n_ep)
- Additionally `Vector{Float64}` time points if `time=true`
- Additionally `Vector{Float64}` epoch time if `etime=true`

# See also

`extract_channel()`, `extract_epoch()`, `trtm()`

# Examples

```julia
s = extract_data(eeg; ch = "eeg")
# also the time points
s, t = extract_data(eeg; ch = ["Fz", "Cz"], time = true)
```
"""
function extract_data(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    ep::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    time::Bool = false,
    etime::Bool = false,
)::Union{
    Array{Float64, 3},
    Tuple{Array{Float64, 3}, Vector{Float64}},
    Tuple{Array{Float64, 3}, Vector{Float64}, Vector{Float64}},
}
    ep = _ep(obj, ep)
    # resolve channel names to integer indices
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    # validate
    _check_epochs(obj, ep)
    ep = _n2v(ep)

    data = obj.data[ch, :, ep]

    if !time && !etime
        return data
    elseif time && !etime
        return data, obj.time_pts
    elseif !time && etime
        return data, obj.epoch_time
    else
        return data, obj.time_pts, obj.epoch_time
    end
end
