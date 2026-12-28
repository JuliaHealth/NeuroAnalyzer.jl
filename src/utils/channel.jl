export get_channel

"""
    get_channel(obj; <keyword arguments>)

Return list of channel names of specified type or their numbers if names are specified.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}=""`: channel name or list of channel names
- `type::Union{String, Vector{String}, Symbol}=:all`: channel type(s); `:all` (or `"all"`): all channels
- `wl::Real=0`: return NIRS channels for wavelength (in nm)
- `exclude::Union{String, Vector{String}, Regex}=""`: channel name or list of channel names to exclude from the list

# Returns

- `ch::Union{Vector{String}, Vector{Int64}}`: channel names (when `ch` is not given) or channel numbers (when `ch` is given); both in the order of the channels in the object, without duplicates

# See also

`channel_cluster()`, `channel_pick()`, `labels()`, `chtypes()`

# Examples

```julia
# names of the EEG channels
get_channel(eeg; type = "eeg")
# channel numbers
get_channel(eeg; ch = ["Fz", "Cz"])
get_channel(eeg; ch = r"^F")
```
"""
function get_channel(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex} = "",
    type::Union{String, Vector{String}, Symbol} = :all,
    wl::Real = 0,
    exclude::Union{String, Vector{String}, Regex} = "",
)::Union{Vector{String}, Vector{Int64}}
    if ch != ""
        exclude = _ch_idx(obj, exclude)
        ch = _ch_idx(obj, ch)
        if isnothing(exclude)
            return sort(ch)
        else
            chs = setdiff(ch, exclude)
            return sort(chs)
        end
    end

    # return channel names
    ch = String[]
    if type isa Symbol
        type === :all || throw(
            ArgumentError(
                "type must be a channel type, a vector of channel types or :all.",
            ),
        )
        type = "all"
    end
    isa(type, String) && (type = [type])
    foreach(t -> _check_var(t, _CHANNEL_TYPES, "type"), type)

    l = labels(obj)
    if wl == 0
        if type == ["all"]
            ch = l
        else
            # channels of the requested types, in the order of the channels in the object
            ch = l[[t in type for t in obj.header.recording[:channel_type]]]
        end
    else
        _check_chtype(obj, "nirs")
        wl in obj.header.recording[:wavelengths] ||
            throw(
                ArgumentError(
                    "OBJ does not contain data for $wl wavelength. Available wavelengths: $(obj.header.recording[:wavelengths]).",
                ),
            )
        wl_idx = findfirst(isequal(wl), obj.header.recording[:wavelengths])
        for ch_idx in eachindex(obj.header.recording[:wavelength_index])
            obj.header.recording[:wavelength_index][ch_idx] == wl_idx &&
                push!(ch, l[ch_idx])
        end
    end

    exclude = exclude == "" ? Int64[] : _ch_idx(obj, exclude)
    ch = exclude == [] ? ch : setdiff(ch, labels(obj)[exclude])

    # channel names in the order of the channels in the object
    return unique(ch)
end
