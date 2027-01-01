export edit
export edit!

# keyword arguments of the elements that can be edited
const _EDIT_ARGS = (
    channels = (:ch, :name, :type, :unit, :bad, :data, :clabels, :gui),
    locs = (
        :ch, :x, :y, :z, :theta, :radius, :theta_sph, :radius_sph, :phi_sph, :system,
        :unit, :gui,
    ),
    markers = (
        :n, :value, :type, :new_value, :new_type, :start, :len, :ch, :shift,
    ),
    header = (:note, :line_frequency),
)

"""
    edit(obj)

Edit channels and their locations in the interactive editor.

Opens a GLMakie window for EEG and MEG objects: select a channel from the list or by clicking its electrode, edit its label, type, unit and coordinates, transform all locations (flip, swap X/Y, center, rotate, scale, normalize, move origin, convert between coordinate systems, generate 10-10 positions), load or save a locations file. Every location change can be undone. Coordinates are shown and edited as stored, in their original units.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object

# Returns

- `NeuroAnalyzer.NEURO`: edited copy if the changes were applied, otherwise an unchanged copy

# See also

`edit(obj, element)`, `info()`, `load_locs()`

# Examples

```julia
eeg = edit(eeg)
```
"""
function edit(obj::NA.NEURO)::NA.NEURO
    obj_new = _edit_gui(obj)
    return isnothing(obj_new) ? deepcopy(obj) : obj_new
end

"""
    edit(obj, element; <keyword arguments>)

Edit an element of a NEURO object: channels, channel locations, markers or the header.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `element::Symbol`: `:channels`, `:locs`, `:markers` or `:header`

At least one change must be given; what is not given is not changed.

Channels (`:channels`):

- `ch::Union{String, Vector{String}, Regex}`: channel(s) to edit
- `name::String`: new label (one channel only); the channel locations and the markers of the channel are renamed, too
- `type::String`: new type, e.g. `"eog"`; for MEG data the lists of magnetometers and gradiometers are updated
- `unit::String`: new unit, e.g. `"mV"` (`""`: none); the signal is not rescaled
- `bad::Bool`: if `true`, mark the channel(s) as bad, if `false`, unmark them (`ch = "bad"`: all channels marked as bad); the signal is not changed
- `data::AbstractArray`: new signal, shape (channels, epoch length, epochs); channels in the order of the object
- `clabels::Vector{String}`: new labels of all channels (unique, not empty); used without the other arguments
- `gui::Bool=false`: if `true`, open the interactive editor

Channel locations (`:locs`):

- `ch::String`: channel; must resolve to exactly one channel
- `x::Real`, `y::Real`, `z::Real`: Cartesian coordinates
- `theta::Real`, `radius::Real`: polar coordinates: angle (in degrees) and radius
- `theta_sph::Real`, `radius_sph::Real`, `phi_sph::Real`: spherical coordinates: horizontal angle (in the xy plane, with respect to the x-axis), distance from the origin and elevation (with respect to the xy plane); angles in degrees
- `system::String`: coordinate system of all locations, e.g. `"CapTrak"`, `"EEGLAB"`, `"MNI305"`, `"Other"` (BIDS names), see `locs_coord()`
- `unit::String`: unit of all locations: `"m"`, `"cm"`, `"mm"` or `""` (unknown); the coordinates are not converted
- `gui::Bool=false`: if `true`, open the interactive editor

Only the given coordinates are changed: the other coordinates of the channel can be updated with `edit(obj, :locs, :convert; from, to)`. To flip, rotate, scale, etc. all locations: `edit(obj, :locs, method)`. The coordinate system and the unit apply to the current locations: when most of the locations are changed afterwards, they are no longer used.

Markers (`:markers`); without `n`, `value` and `type` all markers are edited:

- `n::Union{Int64, Vector{Int64}, AbstractUnitRange{Int64}}`: number(s) of the markers to edit
- `value::Union{String, Vector{String}, Regex}`: value(s) of the markers to edit
- `type::Union{String, Vector{String}, Regex}`: type(s) of the markers to edit
- `new_value::Union{String, AbstractDict}`: new value; several values merged into one (e.g. the codes of all target stimuli into `"target"`), or a dictionary of old => new values (values not in the dictionary are not changed)
- `new_type::String`: new type: `"stim"`, `"response"`, `"annotation"`, `"BAD"` (bad segment), `"boundary"` (discontinuity), `"epoch"` or `"other"`
- `start::Real`: new start time in seconds (one marker only)
- `len::Real`: new duration in seconds
- `ch::Union{String, Vector{String}}`: new channel label(s); `""` (or `String[]`) means all channels
- `shift::Union{Real, AbstractDict}`: delay in seconds added to the start times (positive: markers are moved later), e.g. to correct the trigger-to-stimulus lag of the monitor or audio measured with a photodiode or microphone; one delay for all edited markers, or a dictionary of marker value => delay (e.g. different delays of visual and auditory stimuli; values are looked up before `new_value` is applied, markers with values not in the dictionary are not shifted); markers moved outside the signal are deleted (with a warning), markers ending after the signal end are shortened

Header (`:header`):

- `note::String`: note on the recording; replaces the current one (`""`: deletes it)
- `line_frequency::Real`: power line frequency in Hz (50 or 60)

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object; for the interactive editor: the edited copy if the changes were applied, otherwise an unchanged copy

# See also

`edit(obj, :locs, method)`, `info()`, `add_marker()`, `delete_marker()`, `locs_coord()`, `load_locs()`, `add_locs()`, `add_channel()`

# Examples

```julia
# channels
eeg = edit(eeg, :channels; ch = "T3", name = "T7")
eeg = edit(eeg, :channels; ch = ["A1", "A2"], type = "ref")
eeg = edit(eeg, :channels; ch = ["T3", "O2"], bad = true)
eeg = edit(eeg, :channels; ch = "Cz", data = extract_channel(eeg; ch = "Cz") .* 2)
eeg = edit(eeg, :channels; clabels = uppercase.(labels(eeg)))
# channel locations
eeg = edit(eeg, :locs; ch = "Cz", x = 0, y = 0, z = 1)
eeg = edit(eeg, :locs; system = "CapTrak", unit = "mm")
eeg = edit(eeg, :locs, :flip; axis = :x)
# markers: one marker, merging and renaming of values, latency correction
eeg = edit(eeg, :markers; n = 2, start = 45, len = 0.5)
eeg = edit(eeg, :markers; value = ["s70", "s71"], new_value = "target")
eeg = edit(eeg, :markers; new_value = Dict("start" => "on", "stop" => "off"))
eeg = edit(eeg, :markers; type = "stim", shift = 0.023)
eeg = edit(eeg, :markers; shift = Dict("on" => 0.023, "off" => 0.008))
# header
eeg = edit(eeg, :header; note = "eyes closed", line_frequency = 60)
```
"""
function edit(obj::NA.NEURO, element::Symbol; kwargs...)::NA.NEURO
    # (the editor makes its own copy)
    _edit_check(element, kwargs) && return edit(obj)
    obj_new = deepcopy(obj)
    edit!(obj_new, element; kwargs...)
    return obj_new
end

"""
    edit!(obj)

Edit channels and their locations in-place in the interactive editor.

Opens a GLMakie window for EEG and MEG objects: select a channel from the list or by clicking its electrode, edit its label, type, unit and coordinates, transform all locations (flip, swap X/Y, center, rotate, scale, normalize, move origin, convert between coordinate systems, generate 10-10 positions), load or save a locations file. Every location change can be undone. Coordinates are shown and edited as stored, in their original units. The changes are written to `obj` when *Apply* is clicked.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place

# Returns

- `Nothing`

# See also

`edit!(obj, element)`, `info()`, `load_locs()`

# Examples

```julia
edit!(eeg)
```
"""
function edit!(obj::NA.NEURO)::Nothing
    obj_new = _edit_gui(obj)
    isnothing(obj_new) && return nothing
    obj.header = obj_new.header
    obj.data = obj_new.data
    obj.locs = obj_new.locs
    obj.markers = obj_new.markers
    obj.history = obj_new.history
    return nothing
end

"""
    edit!(obj, element; <keyword arguments>)

Edit an element of a NEURO object in-place: channels, channel locations, markers or the header.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `element::Symbol`: `:channels`, `:locs`, `:markers` or `:header`

At least one change must be given; what is not given is not changed.

Channels (`:channels`):

- `ch::Union{String, Vector{String}, Regex}`: channel(s) to edit
- `name::String`: new label (one channel only); the channel locations and the markers of the channel are renamed, too
- `type::String`: new type, e.g. `"eog"`; for MEG data the lists of magnetometers and gradiometers are updated
- `unit::String`: new unit, e.g. `"mV"` (`""`: none); the signal is not rescaled
- `bad::Bool`: if `true`, mark the channel(s) as bad, if `false`, unmark them (`ch = "bad"`: all channels marked as bad); the signal is not changed
- `data::AbstractArray`: new signal, shape (channels, epoch length, epochs); channels in the order of the object
- `clabels::Vector{String}`: new labels of all channels (unique, not empty); used without the other arguments
- `gui::Bool=false`: if `true`, open the interactive editor

Channel locations (`:locs`):

- `ch::String`: channel; must resolve to exactly one channel
- `x::Real`, `y::Real`, `z::Real`: Cartesian coordinates
- `theta::Real`, `radius::Real`: polar coordinates: angle (in degrees) and radius
- `theta_sph::Real`, `radius_sph::Real`, `phi_sph::Real`: spherical coordinates: horizontal angle (in the xy plane, with respect to the x-axis), distance from the origin and elevation (with respect to the xy plane); angles in degrees
- `system::String`: coordinate system of all locations, e.g. `"CapTrak"`, `"EEGLAB"`, `"MNI305"`, `"Other"` (BIDS names), see `locs_coord()`
- `unit::String`: unit of all locations: `"m"`, `"cm"`, `"mm"` or `""` (unknown); the coordinates are not converted
- `gui::Bool=false`: if `true`, open the interactive editor

Only the given coordinates are changed: the other coordinates of the channel can be updated with `edit!(obj, :locs, :convert; from, to)`. To flip, rotate, scale, etc. all locations: `edit!(obj, :locs, method)`. The coordinate system and the unit apply to the current locations: when most of the locations are changed afterwards, they are no longer used.

Markers (`:markers`); without `n`, `value` and `type` all markers are edited:

- `n::Union{Int64, Vector{Int64}, AbstractUnitRange{Int64}}`: number(s) of the markers to edit
- `value::Union{String, Vector{String}, Regex}`: value(s) of the markers to edit
- `type::Union{String, Vector{String}, Regex}`: type(s) of the markers to edit
- `new_value::Union{String, AbstractDict}`: new value; several values merged into one (e.g. the codes of all target stimuli into `"target"`), or a dictionary of old => new values (values not in the dictionary are not changed)
- `new_type::String`: new type: `"stim"`, `"response"`, `"annotation"`, `"BAD"` (bad segment), `"boundary"` (discontinuity), `"epoch"` or `"other"`
- `start::Real`: new start time in seconds (one marker only)
- `len::Real`: new duration in seconds
- `ch::Union{String, Vector{String}}`: new channel label(s); `""` (or `String[]`) means all channels
- `shift::Union{Real, AbstractDict}`: delay in seconds added to the start times (positive: markers are moved later), e.g. to correct the trigger-to-stimulus lag of the monitor or audio measured with a photodiode or microphone; one delay for all edited markers, or a dictionary of marker value => delay (e.g. different delays of visual and auditory stimuli; values are looked up before `new_value` is applied, markers with values not in the dictionary are not shifted); markers moved outside the signal are deleted (with a warning), markers ending after the signal end are shortened

Header (`:header`):

- `note::String`: note on the recording; replaces the current one (`""`: deletes it)
- `line_frequency::Real`: power line frequency in Hz (50 or 60)

# Returns

- `Nothing`

# See also

`edit(obj, :locs, method)`, `info()`, `add_marker()`, `delete_marker()`, `locs_coord()`, `load_locs()`, `add_locs()`, `add_channel()`

# Examples

```julia
# channels
edit!(eeg, :channels; ch = "T3", name = "T7")
edit!(eeg, :channels; ch = ["A1", "A2"], type = "ref")
edit!(eeg, :channels; ch = ["T3", "O2"], bad = true)
edit!(eeg, :channels; ch = "Cz", data = extract_channel(eeg; ch = "Cz") .* 2)
edit!(eeg, :channels; clabels = uppercase.(labels(eeg)))
# channel locations
edit!(eeg, :locs; ch = "Cz", x = 0, y = 0, z = 1)
edit!(eeg, :locs; system = "CapTrak", unit = "mm")
edit!(eeg, :locs, :flip; axis = :x)
# markers: one marker, merging and renaming of values, latency correction
edit!(eeg, :markers; n = 2, start = 45, len = 0.5)
edit!(eeg, :markers; value = ["s70", "s71"], new_value = "target")
edit!(eeg, :markers; new_value = Dict("start" => "on", "stop" => "off"))
edit!(eeg, :markers; type = "stim", shift = 0.023)
edit!(eeg, :markers; shift = Dict("on" => 0.023, "off" => 0.008))
# header
edit!(eeg, :header; note = "eyes closed", line_frequency = 60)
```
"""
function edit!(obj::NA.NEURO, element::Symbol; kwargs...)::Nothing
    _edit_check(element, kwargs) && return edit!(obj)
    kw = (; (k => v for (k, v) in pairs(kwargs) if k !== :gui)...)

    # labels before renaming (history)
    ch = get(kw, :ch, nothing)
    if element in (:channels, :locs) && !isnothing(ch)
        idx = get_channel(obj; ch = ch)
        isempty(idx) && throw(ArgumentError("No channels selected."))
        l = labels(obj)[idx]
        ch = l isa String ? l : length(l) == 1 ? l[1] : l
    end

    n = if element === :channels
        _edit_channels!(obj; kw...)
    elseif element === :locs
        _edit_locs!(obj; kw...)
    elseif element === :markers
        _edit_markers!(obj; kw...)
    else
        _edit_header!(obj; kw...)
    end
    # nothing changed
    n == 0 && return nothing

    isnothing(ch) || (kw = merge(kw, (; ch)))
    return _history!(obj, "edit", kw; args = (element,))
end

# check the arguments of edit(); true: open the interactive editor
function _edit_check(element::Symbol, kwargs)::Bool
    _check_var(element, collect(keys(_EDIT_ARGS)), "element")
    ok = _EDIT_ARGS[element]
    for k in keys(kwargs)
        k in ok || throw(
            ArgumentError(
                "$k is not an argument of edit(obj, :$element); available: $(join(ok, ", ")).",
            ),
        )
    end
    get(kwargs, :gui, false) || return false
    length(kwargs) == 1 ||
        throw(ArgumentError("The other arguments cannot be used with gui = true."))
    return true
end

# The functions below return the number of edited items.

# edit channels: label, type, unit, bad channel mark, signal; labels of all channels
function _edit_channels!(
    obj::NA.NEURO;
    ch::Union{Nothing, String, Vector{String}, Regex} = nothing,
    name::Union{Nothing, String} = nothing,
    type::Union{Nothing, String} = nothing,
    unit::Union{Nothing, String} = nothing,
    bad::Union{Nothing, Bool} = nothing,
    data::Union{Nothing, AbstractArray} = nothing,
    clabels::Union{Nothing, Vector{String}} = nothing,
)::Int64
    if !isnothing(clabels)
        all(isnothing, (ch, name, type, unit, bad, data)) ||
            throw(ArgumentError("clabels cannot be used together with other arguments."))
        _set_labels!(obj, clabels)
        return length(clabels)
    end

    # validate before anything is changed
    all(isnothing, (name, type, unit, bad, data)) && throw(
        ArgumentError(
            "At least one of name, type, unit, bad, data, clabels must be given.",
        ),
    )
    isnothing(ch) &&
        throw(ArgumentError("ch must be given to edit name, type, unit, bad or data."))
    idx = get_channel(obj; ch = ch)
    if !isnothing(name)
        length(idx) == 1 ||
            throw(ArgumentError("name can be set for one channel only."))
        isempty(name) && throw(ArgumentError("name cannot be empty."))
        name in labels(obj) && name != labels(obj)[idx[1]] &&
            throw(ArgumentError("Channel \"$name\" already exists."))
    end
    if !isnothing(type)
        type = lowercase(type)
        _check_var(type, string.(_CHANNEL_TYPES), "type")
    end
    isnothing(unit) || _check_var(unit, _CHANNEL_UNITS, "unit")
    if !isnothing(data)
        _chk3d(data)
        n = (length(idx), epoch_len(obj), nepochs(obj))
        size(data) == n || throw(
            ArgumentError(
                "data size ($(join(size(data), " × "))) must be $(join(n, " × ")).",
            ),
        )
        _has_ssp(obj) && any(obj.header.recording[:ssp_channels][idx]) &&
            _warn("Channel is part of SSP projections; apply them before modifying data.")
        obj.data[idx, :, :] = data
    end

    for i in idx
        isnothing(type) || _set_channel_type!(obj, i, type)
        isnothing(unit) || (obj.header.recording[:unit][i] = unit)
        isnothing(bad) || (obj.header.recording[:bad_channel][i] = bad)
        isnothing(name) || _rename_channel!(obj, i, name)
    end
    return length(idx)
end

# edit the location of one channel; coordinate system and unit of all locations
function _edit_locs!(
    obj::NA.NEURO;
    ch::Union{Nothing, String} = nothing,
    x::Union{Nothing, Real} = nothing,
    y::Union{Nothing, Real} = nothing,
    z::Union{Nothing, Real} = nothing,
    theta::Union{Nothing, Real} = nothing,
    radius::Union{Nothing, Real} = nothing,
    theta_sph::Union{Nothing, Real} = nothing,
    radius_sph::Union{Nothing, Real} = nothing,
    phi_sph::Union{Nothing, Real} = nothing,
    system::Union{Nothing, String} = nothing,
    unit::Union{Nothing, String} = nothing,
)::Int64
    # validate before anything is changed
    xyz = (;
        loc_x = x, loc_y = y, loc_z = z, loc_theta = theta, loc_radius = radius,
        loc_theta_sph = theta_sph, loc_radius_sph = radius_sph, loc_phi_sph = phi_sph,
    )
    n_xyz = count(!isnothing, values(xyz))
    n_xyz == 0 && isnothing(system) && isnothing(unit) &&
        throw(ArgumentError("At least one coordinate, system or unit must be given."))
    isnothing(ch) == (n_xyz == 0) || throw(
        ArgumentError("ch and coordinates must be given together."),
    )
    DataFrames.nrow(obj.locs) > 0 || throw(ArgumentError("OBJ has no channel locations."))
    isnothing(unit) || _check_var(unit, collect(_LOCS_UNITS), "unit")

    if !isnothing(ch)
        lbl = labels(obj)[_single_channel(obj, ch)]
        i = _find_bylabel(obj.locs, lbl)
        i isa Int64 || throw(ArgumentError("$lbl not found in obj.locs labels."))
        for (k, v) in pairs(xyz)
            isnothing(v) || (obj.locs[i, k] = v)
        end
    end
    if !isnothing(system) || !isnothing(unit)
        c = locs_coord(obj)
        _set_locs_coord!(obj, something(system, c.system), something(unit, c.unit))
    end
    return 1
end

# edit the header: note, power line frequency
function _edit_header!(
    obj::NA.NEURO;
    note::Union{Nothing, String} = nothing,
    line_frequency::Union{Nothing, Real} = nothing,
)::Int64
    isnothing(note) && isnothing(line_frequency) &&
        throw(ArgumentError("At least one of note, line_frequency must be given."))
    isnothing(line_frequency) || line_frequency > 0 ||
        throw(ArgumentError("line_frequency must be > 0."))
    isnothing(note) || (obj.header.notes = note)
    isnothing(line_frequency) || (obj.header.recording[:line_frequency] = line_frequency)
    return 1
end
