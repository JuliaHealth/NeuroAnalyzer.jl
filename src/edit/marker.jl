export view_markers
export delete_marker
export delete_marker!
export add_marker
export add_marker!
export edit_marker
export edit_marker!
export channel2marker
export channel2marker!
export add_markers
export add_markers!

"""
    _check_marker_cols(markers)

Throw `ArgumentError` if `markers` does not start with the fixed marker columns (`type`, `start`, `length`, `value`, `channel`; `id` instead of `type` before v0.26.12); extra columns may follow.
"""
function _check_marker_cols(markers::DataFrame)::Nothing
    n = names(markers)
    k = length(_MARKER_FIXED)
    (
        length(n) >= k &&
        (n[1:k] == _MARKER_FIXED || n[1:k] == ["id"; _MARKER_FIXED[2:end]])
    ) ||
        throw(
            ArgumentError(
                "Markers DataFrame must start with columns: $(_MARKER_FIXED) (extra columns may follow); got $n.",
            ),
        )
    return nothing
end

"""
    _marker_channels(markers, clabels)

Return a copy of `markers` with the `channel` column as vectors of channel labels (`String[]`: all channels). Accepted input: vectors of labels, strings (labels separated by `;`, `""`: all channels, as written by `export_markers()`) or channel numbers (`0`: all channels). Channel labels must exist in `clabels`.
"""
function _marker_channels(markers::DataFrame, clabels::Vector{String})::DataFrame
    m = copy(markers)
    # `id` column of NeuroAnalyzer before v0.26.12
    if "id" in names(m)
        DataFrames.rename!(m, :id => :type)
        m[!, :type] = String[
            _marker_type_old(string(t), string(v)) for
            (t, v) in zip(m[!, :type], m[!, :value])
        ]
    end
    m[!, :channel] = Vector{String}[
        if c isa Integer
            0 <= c <= length(clabels) ||
                throw(
                    ArgumentError("Marker channel $c must be in [0, $(length(clabels))]."),
                )
            _mrk_ch(c, clabels)
        elseif c isa AbstractString
            _mrk_ch(String[strip(x) for x in split(c, ';') if strip(x) != ""], clabels)
        elseif c isa AbstractVector
            _mrk_ch(String.(c), clabels)
        elseif ismissing(c)
            String[]
        else
            throw(
                ArgumentError(
                    "Marker channel must be a label, a vector of labels or a channel number; got $(typeof(c)).",
                ),
            )
        end for c in markers[!, :channel]
    ]
    return m
end

"""
    view_markers(obj)

Print a formatted table of all markers (extra columns as `name=value`).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object

# Returns

- `Nothing`

# See also

`add_marker()`, `edit_marker()`, `delete_marker()`, `plot_markers()`
"""
function view_markers(obj::NA.NEURO)::Nothing
    _has_markers(obj) || throw(ArgumentError("OBJ has no markers."))

    println(
        rpad("n", 5) *
        rpad("type", 14) *
        rpad("start [s]", 12) *
        rpad("length [s]", 12) *
        rpad("value", 24) *
        rpad("channel", 1),
    )
    ex = _marker_extra_cols(obj.markers)
    for i = 1:DataFrames.nrow(obj.markers)
        println(
            rpad(string(i), 5) *
            rpad(obj.markers[i, :type], 14) *
            rpad(string(round(obj.markers[i, :start]; digits = 3)), 12) *
            rpad(string(round(obj.markers[i, :length]; digits = 3)), 12) *
            rpad("'" * obj.markers[i, :value] * "'", 24) *
            (
                isempty(obj.markers[i, :channel]) ? "all" :
                _mrk_ch_str(obj.markers[i, :channel])
            ) *
            # extra columns: name=value
            join(["  $c=$(obj.markers[i, c])" for c in ex if !ismissing(obj.markers[i, c])]),
        )
    end
    return nothing
end

"""
    delete_marker(obj; <keyword arguments>)

Delete markers: by number (`n`) or by value and/or type.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `n::Union{Nothing, Int64, Vector{Int64}, AbstractUnitRange{Int64}}=nothing`: marker number(s)
- `value::Union{Nothing, String, Vector{String}, Regex}=nothing`: marker value(s) or regex
- `type::Union{Nothing, String, Vector{String}, Regex}=nothing`: marker type(s) or regex

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# Notes

`n` cannot be combined with `value` or `type`; markers matching both `value` and `type` are deleted if both are given. At least one of `n`, `value` and `type` must be given.

# See also

`add_marker()`, `edit_marker()`, `view_markers()`

# Examples

```julia
eeg = delete_marker(eeg; n = 1)
eeg = delete_marker(eeg; value = "s70")
eeg = delete_marker(eeg; type = "annotation")
```
"""
function delete_marker(
    obj::NA.NEURO;
    n::Union{Nothing, Int64, Vector{Int64}, AbstractUnitRange{Int64}} = nothing,
    value::Union{Nothing, String, Vector{String}, Regex} = nothing,
    type::Union{Nothing, String, Vector{String}, Regex} = nothing,
)::NA.NEURO
    obj_new = deepcopy(obj)
    delete_marker!(obj_new; n = n, value = value, type = type)

    return obj_new
end

"""
    delete_marker!(obj; <keyword arguments>)

Delete markers in-place: by number (`n`) or by value and/or type.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `n::Union{Nothing, Int64, Vector{Int64}, AbstractUnitRange{Int64}}=nothing`: marker number(s)
- `value::Union{Nothing, String, Vector{String}, Regex}=nothing`: marker value(s) or regex
- `type::Union{Nothing, String, Vector{String}, Regex}=nothing`: marker type(s) or regex

# Returns

- `Nothing`

# Notes

`n` cannot be combined with `value` or `type`; markers matching both `value` and `type` are deleted if both are given. At least one of `n`, `value` and `type` must be given.

# See also

`add_marker()`, `edit_marker()`, `view_markers()`

# Examples

```julia
delete_marker!(eeg; n = 1)
delete_marker!(eeg; value = "s70")
delete_marker!(eeg; type = "annotation")
```
"""
function delete_marker!(
    obj::NA.NEURO;
    n::Union{Nothing, Int64, Vector{Int64}, AbstractUnitRange{Int64}} = nothing,
    value::Union{Nothing, String, Vector{String}, Regex} = nothing,
    type::Union{Nothing, String, Vector{String}, Regex} = nothing,
)::Nothing
    _has_markers(obj) || throw(ArgumentError("OBJ has no markers."))
    idx = _marker_idx(obj.markers, n, value, type; required = true)
    if isempty(idx)
        _warn("No markers match; nothing deleted.")
        return nothing
    end

    deleteat!(obj.markers, idx)
    isnothing(n) && _info("$(length(idx)) marker(s) deleted")

    _history!(obj, "delete_marker", (; n, value, type))

    return nothing
end

"""
    add_marker(obj; <keyword arguments>)

Append a new marker.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `type::String="stim"`: marker type: `"stim"`, `"response"`, `"annotation"`, `"BAD"` (bad segment), `"boundary"` (discontinuity), `"epoch"` or `"other"`
- `start::Real`: marker start time in seconds (must be ≥ 0 and within signal)
- `len::Real=0.0`: marker duration in seconds (must be ≥ 0)
- `value::String`: marker value
- `ch::Union{String, Vector{String}}=""`: channel label(s); `""` (or `String[]`) means the marker applies to all channels

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# See also

`add_markers()`, `edit_marker()`, `delete_marker()`, `channel2marker()`

# Examples

```julia
eeg = add_marker(eeg; start = 12.5, value = "s1")
# a period of 30 s
eeg = add_marker(eeg; type = "annotation", start = 60, len = 30, value = "eyes open")
```
"""
function add_marker(
    obj::NA.NEURO;
    type::String = "stim",
    start::Real,
    len::Real = 0.0,
    value::String,
    ch::Union{String, Vector{String}} = "",
)::NA.NEURO
    obj_new = deepcopy(obj)
    add_marker!(obj_new; type = type, start = start, len = len, value = value, ch = ch)

    return obj_new
end

"""
    add_marker!(obj; <keyword arguments>)

Add a marker in-place.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `type::String="stim"`: marker type: `"stim"`, `"response"`, `"annotation"`, `"BAD"` (bad segment), `"boundary"` (discontinuity), `"epoch"` or `"other"`
- `start::Real`: marker start time in seconds (must be ≥ 0 and within signal)
- `len::Real=0.0`: marker duration in seconds (must be ≥ 0)
- `value::String`: marker value
- `ch::Union{String, Vector{String}}=""`: channel label(s); `""` (or `String[]`) means the marker applies to all channels

# Returns

- `Nothing`

# See also

`add_markers()`, `edit_marker()`, `delete_marker()`, `channel2marker()`

# Examples

```julia
add_marker!(eeg; start = 12.5, value = "s1")
# a period of 30 s
add_marker!(eeg; type = "annotation", start = 60, len = 30, value = "eyes open")
```
"""
function add_marker!(
    obj::NA.NEURO;
    type::String = "stim",
    start::Real,
    len::Real = 0.0,
    value::String,
    ch::Union{String, Vector{String}} = "",
)::Nothing
    # validate
    start >= 0 || throw(ArgumentError("start must be ≥ 0."))
    len >= 0 || throw(ArgumentError("len must be ≥ 0."))
    start <= obj.time_pts[end] ||
        throw(ArgumentError("start must be ≤ $(obj.time_pts[end])."))
    start + len <= obj.time_pts[end] ||
        throw(ArgumentError("start + len must be ≤ $(obj.time_pts[end])."))
    # empty = marker for all channels
    mch = _mrk_ch(ch, labels(obj))

    # extra marker columns get missing
    _markers_push!(
        obj.markers,
        (
            type = type,
            start = Float64(start),
            length = Float64(len),
            value = value,
            channel = mch,
        ),
    )
    sort!(obj.markers, :start)

    _history!(obj, "add_marker", (; type, start, len, value, ch))

    return nothing
end

"""
    edit_marker(obj; <keyword arguments>)

Edit markers: change the value, type, start time, duration or channels of one or more markers, rename and merge values, or shift markers by a fixed delay.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object

Markers to edit (without `n`, `value` and `type`: all markers):

- `n::Union{Nothing, Int64, Vector{Int64}, AbstractUnitRange{Int64}}=nothing`: marker number(s)
- `value::Union{Nothing, String, Vector{String}, Regex}=nothing`: marker value(s) or regex
- `type::Union{Nothing, String, Vector{String}, Regex}=nothing`: marker type(s) or regex

Changes (at least one must be given):

- `new_value::Union{Nothing, String, AbstractDict}=nothing`: new value; several values merged into one (e.g. the codes of all target stimuli into `"target"`), or a dictionary of old => new values (values not in the dictionary are not changed)
- `new_type::Union{Nothing, String}=nothing`: new type: `"stim"`, `"response"`, `"annotation"`, `"BAD"` (bad segment), `"boundary"` (discontinuity), `"epoch"` or `"other"`
- `start::Union{Nothing, Real}=nothing`: new start time in seconds (one marker only)
- `len::Union{Nothing, Real}=nothing`: new duration in seconds
- `ch::Union{Nothing, String, Vector{String}}=nothing`: new channel label(s); `""` (or `String[]`) means all channels
- `shift::Union{Nothing, Real, AbstractDict}=nothing`: delay in seconds added to the start times (positive: markers are moved later), e.g. to correct the trigger-to-stimulus lag of the monitor or audio measured with a photodiode or microphone; one delay for all edited markers, or a dictionary of marker value => delay (e.g. different delays of visual and auditory stimuli; values are looked up before `new_value` is applied, markers with values not in the dictionary are not shifted); markers moved outside the signal are deleted (with a warning), markers ending after the signal end are shortened

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# See also

`add_marker()`, `delete_marker()`, `view_markers()`

# Examples

```julia
# one marker
eeg = edit_marker(eeg; n = 2, start = 45, len = 0.5)
# merge values
eeg = edit_marker(eeg; value = ["s70", "s71"], new_value = "target")
# rename values
eeg = edit_marker(eeg; new_value = Dict("start" => "on", "stop" => "off"))
# latency correction, also for each value
eeg = edit_marker(eeg; type = "stim", shift = 0.023)
eeg = edit_marker(eeg; shift = Dict("on" => 0.023, "off" => 0.008))
```
"""
function edit_marker(
    obj::NA.NEURO;
    n::Union{Nothing, Int64, Vector{Int64}, AbstractUnitRange{Int64}} = nothing,
    value::Union{Nothing, String, Vector{String}, Regex} = nothing,
    type::Union{Nothing, String, Vector{String}, Regex} = nothing,
    new_value::Union{Nothing, String, AbstractDict} = nothing,
    new_type::Union{Nothing, String} = nothing,
    start::Union{Nothing, Real} = nothing,
    len::Union{Nothing, Real} = nothing,
    ch::Union{Nothing, String, Vector{String}} = nothing,
    shift::Union{Nothing, Real, AbstractDict} = nothing,
)::NA.NEURO
    obj_new = deepcopy(obj)
    edit_marker!(
        obj_new;
        n = n,
        value = value,
        type = type,
        new_value = new_value,
        new_type = new_type,
        start = start,
        len = len,
        ch = ch,
        shift = shift,
    )

    return obj_new
end

"""
    edit_marker!(obj; <keyword arguments>)

Edit markers in-place: change the value, type, start time, duration or channels of one or more markers, rename and merge values, or shift markers by a fixed delay.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place

Markers to edit (without `n`, `value` and `type`: all markers):

- `n::Union{Nothing, Int64, Vector{Int64}, AbstractUnitRange{Int64}}=nothing`: marker number(s)
- `value::Union{Nothing, String, Vector{String}, Regex}=nothing`: marker value(s) or regex
- `type::Union{Nothing, String, Vector{String}, Regex}=nothing`: marker type(s) or regex

Changes (at least one must be given):

- `new_value::Union{Nothing, String, AbstractDict}=nothing`: new value; several values merged into one (e.g. the codes of all target stimuli into `"target"`), or a dictionary of old => new values (values not in the dictionary are not changed)
- `new_type::Union{Nothing, String}=nothing`: new type: `"stim"`, `"response"`, `"annotation"`, `"BAD"` (bad segment), `"boundary"` (discontinuity), `"epoch"` or `"other"`
- `start::Union{Nothing, Real}=nothing`: new start time in seconds (one marker only)
- `len::Union{Nothing, Real}=nothing`: new duration in seconds
- `ch::Union{Nothing, String, Vector{String}}=nothing`: new channel label(s); `""` (or `String[]`) means all channels
- `shift::Union{Nothing, Real, AbstractDict}=nothing`: delay in seconds added to the start times (positive: markers are moved later), e.g. to correct the trigger-to-stimulus lag of the monitor or audio measured with a photodiode or microphone; one delay for all edited markers, or a dictionary of marker value => delay (e.g. different delays of visual and auditory stimuli; values are looked up before `new_value` is applied, markers with values not in the dictionary are not shifted); markers moved outside the signal are deleted (with a warning), markers ending after the signal end are shortened

# Returns

- `Nothing`

# See also

`add_marker()`, `delete_marker()`, `view_markers()`

# Examples

```julia
# one marker
edit_marker!(eeg; n = 2, start = 45, len = 0.5)
# merge values
edit_marker!(eeg; value = ["s70", "s71"], new_value = "target")
# rename values
edit_marker!(eeg; new_value = Dict("start" => "on", "stop" => "off"))
# latency correction, also for each value
edit_marker!(eeg; type = "stim", shift = 0.023)
edit_marker!(eeg; shift = Dict("on" => 0.023, "off" => 0.008))
```
"""
function edit_marker!(
    obj::NA.NEURO;
    n::Union{Nothing, Int64, Vector{Int64}, AbstractUnitRange{Int64}} = nothing,
    value::Union{Nothing, String, Vector{String}, Regex} = nothing,
    type::Union{Nothing, String, Vector{String}, Regex} = nothing,
    new_value::Union{Nothing, String, AbstractDict} = nothing,
    new_type::Union{Nothing, String} = nothing,
    start::Union{Nothing, Real} = nothing,
    len::Union{Nothing, Real} = nothing,
    ch::Union{Nothing, String, Vector{String}} = nothing,
    shift::Union{Nothing, Real, AbstractDict} = nothing,
)::Nothing
    # validate
    _has_markers(obj) || throw(ArgumentError("OBJ has no markers."))
    all(isnothing, (new_value, new_type, start, len, ch, shift)) && throw(
        ArgumentError(
            "At least one of new_value, new_type, start, len, ch, shift must be given.",
        ),
    )
    isnothing(start) || isnothing(shift) ||
        throw(ArgumentError("start and shift cannot be used together."))
    if shift isa AbstractDict
        isempty(shift) && throw(ArgumentError("shift dictionary must not be empty."))
        all(v -> v isa Real && isfinite(v), values(shift)) ||
            throw(ArgumentError("shift dictionary values must be finite numbers."))
    else
        isnothing(shift) || isfinite(shift) || throw(ArgumentError("shift must be finite."))
    end
    t_end = obj.time_pts[end]
    isnothing(start) || 0 <= start <= t_end ||
        throw(ArgumentError("start must be in [0, $t_end]."))
    isnothing(len) || len >= 0 || throw(ArgumentError("len must be ≥ 0."))
    mch = isnothing(ch) ? nothing : _mrk_ch(ch, labels(obj))

    m = obj.markers
    idx = _marker_idx(m, n, value, type)
    isnothing(start) || length(idx) == 1 ||
        throw(
            ArgumentError(
                "start can be set for one marker only ($(length(idx)) selected).",
            ),
        )
    if !isnothing(start) || !isnothing(len)
        for i in idx
            s0 = isnothing(start) ? m[i, :start] : start
            l0 = isnothing(len) ? m[i, :length] : len
            s0 + l0 <= t_end ||
                throw(ArgumentError("start + len must be ≤ $t_end (marker $i)."))
        end
    end
    if isempty(idx)
        _warn("No markers match; nothing changed.")
        return nothing
    end

    # delays: one for all markers or per value (looked up before the values are changed)
    if shift isa AbstractDict
        ds = Dict{String, Float64}(string(k) => Float64(v) for (k, v) in shift)
        dly = [get(ds, string(m[i, :value]), 0.0) for i in idx]
        any(i -> haskey(ds, string(m[i, :value])), idx) ||
            _warn(
                "No edited marker has a value in the shift dictionary; no markers shifted.",
            )
    elseif !isnothing(shift)
        dly = fill(Float64(shift), length(idx))
    end

    # values: one new value (merging) or old => new values
    if new_value isa AbstractDict
        d = Dict{String, String}(string(k) => string(v) for (k, v) in new_value)
        for i in idx
            v = string(m[i, :value])
            haskey(d, v) && (m[i, :value] = d[v])
        end
    elseif !isnothing(new_value)
        m[idx, :value] .= new_value
    end
    isnothing(new_type) || (m[idx, :type] .= new_type)
    isnothing(start) || (m[idx[1], :start] = Float64(start))
    isnothing(len) || (m[idx, :length] .= Float64(len))
    if !isnothing(mch)
        for i in idx
            m[i, :channel] = copy(mch)
        end
    end

    # shift: markers outside the signal are deleted, markers past the end shortened
    if !isnothing(shift)
        m[idx, :start] .+= dly
        out = Base.filter(i -> m[i, :start] < 0 || m[i, :start] > t_end, idx)
        for i in setdiff(idx, out)
            m[i, :start] + m[i, :length] > t_end && (m[i, :length] = t_end - m[i, :start])
        end
        if !isempty(out)
            _warn("$(length(out)) marker(s) moved outside the signal were deleted.")
            deleteat!(m, out)
        end
    end
    sort!(m, :start)
    length(idx) > 1 && _info("$(length(idx)) markers edited")

    _history!(
        obj,
        "edit_marker",
        (; n, value, type, new_value, new_type, start, len, ch, shift),
    )

    return nothing
end

"""
    channel2marker(obj; <keyword arguments>)

Return a copy of `obj` with events detected in an event channel added as markers. An event is a period of a constant value of the channel other than its resting level: the marker starts at its first sample and has its duration. A direct change between two values (e.g. 1 → 32) is the end of one event and the start of the next one.

With `thr`, events are detected in an analog channel (e.g. photodiode, microphone, EMG): an event is a period in which the signal differs from its resting level by more than `thr`. Signals that oscillate (sound, EMG) cross the threshold many times during one event: use `min_int` to merge these crossings into one event. The onset of weak EMG bursts is easier to detect in a transformed signal, e.g. `tkeo()`.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::String`: channel name; must resolve to exactly one channel
- `v::Union{Nothing, Real, Vector{<:Real}}=nothing`: signal value(s) interpreted as events; `nothing`: all values other than the resting level
- `rest::Union{Nothing, Real}=nothing`: resting level of the channel (no event); `nothing`: 0 if the channel has this value, otherwise its most frequent value; with `thr`: the median of the signal (give `rest` if the events take more than half of the recording)
- `mask::Union{Nothing, Integer}=nothing`: bits of the trigger codes to use (e.g. `0x00ff`: the lower 8 bits); the other bits are set to 0 before the events are detected, `v` and `rest` are compared with the masked codes
- `thr::Union{Nothing, Real}=nothing`: threshold of an analog channel: distance from the resting level, in the units of the channel; cannot be used with `v` or `mask`
- `polarity::Symbol=:both`: with `thr`: events above (`:pos`), below (`:neg`) or on both sides (`:both`) of the resting level
- `min_int::Real=0`: with `thr`: minimum interval between events (s), from the end of one to the start of the next one; events closer to each other are merged
- `min_len::Real=0`: with `thr`: minimum duration of an event (s); shorter events (after merging) are ignored
- `type::String="stim"`: marker type
- `value::String=""`: value of all markers; by default the value of each marker is the amplitude of the channel during the event (e.g. `"32"`), with `thr`: the channel label

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# See also

`add_marker()`, `edit_marker()`, `delete_marker()`, `plot_markers()`

# Examples

```julia
# trigger channel: each event gets its amplitude as the value
eeg = channel2marker(eeg; ch = "TRIG")
# photodiode (analog channel)
eeg = channel2marker(eeg; ch = "PHOTO", thr = 0.5, polarity = :pos, value = "flash")
```
"""
function channel2marker(
    obj::NA.NEURO;
    ch::String,
    v::Union{Nothing, Real, Vector{<:Real}} = nothing,
    rest::Union{Nothing, Real} = nothing,
    mask::Union{Nothing, Integer} = nothing,
    thr::Union{Nothing, Real} = nothing,
    polarity::Symbol = :both,
    min_int::Real = 0,
    min_len::Real = 0,
    type::String = "stim",
    value::String = "",
)::NA.NEURO
    obj_new = deepcopy(obj)
    channel2marker!(
        obj_new; ch, v, rest, mask, thr, polarity, min_int, min_len, type, value,
    )

    return obj_new
end

"""
    channel2marker!(obj; <keyword arguments>)

Add events detected in an event channel as markers in-place. An event is a period of a constant value of the channel other than its resting level: the marker starts at its first sample and has its duration. A direct change between two values (e.g. 1 → 32) is the end of one event and the start of the next one.

With `thr`, events are detected in an analog channel (e.g. photodiode, microphone, EMG): an event is a period in which the signal differs from its resting level by more than `thr`. Signals that oscillate (sound, EMG) cross the threshold many times during one event: use `min_int` to merge these crossings into one event. The onset of weak EMG bursts is easier to detect in a transformed signal, e.g. `tkeo()`.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ch::String`: channel name; must resolve to exactly one channel
- `v::Union{Nothing, Real, Vector{<:Real}}=nothing`: signal value(s) interpreted as events; `nothing`: all values other than the resting level
- `rest::Union{Nothing, Real}=nothing`: resting level of the channel (no event); `nothing`: 0 if the channel has this value, otherwise its most frequent value; with `thr`: the median of the signal (give `rest` if the events take more than half of the recording)
- `mask::Union{Nothing, Integer}=nothing`: bits of the trigger codes to use (e.g. `0x00ff`: the lower 8 bits); the other bits are set to 0 before the events are detected, `v` and `rest` are compared with the masked codes
- `thr::Union{Nothing, Real}=nothing`: threshold of an analog channel: distance from the resting level, in the units of the channel; cannot be used with `v` or `mask`
- `polarity::Symbol=:both`: with `thr`: events above (`:pos`), below (`:neg`) or on both sides (`:both`) of the resting level
- `min_int::Real=0`: with `thr`: minimum interval between events (s), from the end of one to the start of the next one; events closer to each other are merged
- `min_len::Real=0`: with `thr`: minimum duration of an event (s); shorter events (after merging) are ignored
- `type::String="stim"`: marker type
- `value::String=""`: value of all markers; by default the value of each marker is the amplitude of the channel during the event (e.g. `"32"`), with `thr`: the channel label

# Returns

- `Nothing`

# See also

`add_marker()`, `edit_marker()`, `delete_marker()`, `plot_markers()`

# Examples

```julia
# trigger channel: each event gets its amplitude as the value
channel2marker!(eeg; ch = "TRIG")
# photodiode (analog channel)
channel2marker!(eeg; ch = "PHOTO", thr = 0.5, polarity = :pos, value = "flash")
```
"""
function channel2marker!(
    obj::NA.NEURO;
    ch::String,
    v::Union{Nothing, Real, Vector{<:Real}} = nothing,
    rest::Union{Nothing, Real} = nothing,
    mask::Union{Nothing, Integer} = nothing,
    thr::Union{Nothing, Real} = nothing,
    polarity::Symbol = :both,
    min_int::Real = 0,
    min_len::Real = 0,
    type::String = "stim",
    value::String = "",
)::Nothing
    # resolve channel names to integer indices
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))
    length(ch) == 1 || throw(ArgumentError("ch must resolve to exactly one channel."))
    ch = ch[1]
    ch_label = labels(obj)[ch]

    if isnothing(thr)
        (polarity === :both && iszero(min_int) && iszero(min_len)) ||
            throw(ArgumentError("polarity, min_int and min_len require thr."))
        ev_start, ev_len, ev_v =
            _code_events(vec(obj.data[ch, :, :]), ch_label; v, rest, mask)
        ev_value = _code_str.(ev_v)
    else
        (isnothing(v) && isnothing(mask)) ||
            throw(ArgumentError("thr cannot be used with v or mask."))
        ev_start, ev_len = _analog_events(
            vec(obj.data[ch, :, :]), ch_label; fs = sr(obj), thr, rest, polarity,
            min_int,
            min_len,
        )
        ev_value = fill(ch_label, length(ev_start))
    end

    _markers_append!(
        obj.markers,
        DataFrame(
            :type   => fill(type, length(ev_start)),
            :start  => ev_start ./ sr(obj),
            :length => ev_len ./ sr(obj),
            :value  => value == "" ? ev_value : fill(value, length(ev_start)),
            # the events apply to all channels
            :channel => [String[] for _ in ev_start],
        ),
    )
    sort!(obj.markers, :start)

    _history!(
        obj, "channel2marker",
        (;
            ch = ch_label, v, rest, mask, thr, polarity, min_int, min_len, type, value,
        ),
    )

    return nothing
end

"""
    add_markers(obj; <keyword arguments>)

Return a copy of `obj` with its marker table replaced by `markers` or, with `merge = true`, with `markers` added to it.

The provided DataFrame must start with the columns `type`, `start`, `length`, `value`, `channel` (a table with an `id` column instead of `type`, as used by NeuroAnalyzer before v0.26.12, is converted); extra columns (e.g. `trial_type`, `response_time`) may follow and are kept by all marker functions. The `channel` column holds vectors of channel labels (`String[]`: all channels); strings with labels separated by `;` (`""`: all channels, as written by `export_markers()`) and channel numbers (`0`: all channels) are converted.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `markers::DataFrame`: marker table; the times are relative to the start of the recording (use `edit_marker()` to correct a fixed delay)
- `merge::Bool=false`: if `true`, add `markers` to the markers of `obj` and sort all of them by time; otherwise replace the markers of `obj`
- `dedup::Bool=merge`: if `true`, remove duplicates from the resulting table: markers of the same type, value and channels, with the same start and length (within `tol`). The first one is kept (when merging: the marker of `obj`), its missing extra columns are filled with the values of the duplicate
- `tol::Real=0.5 / sr(obj)`: largest difference of the start and of the length of duplicates (s); default: half a sample

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# See also

`import_markers()`, `add_marker()`, `edit_marker()`, `delete_marker()`

# Examples

```julia
m = import_markers("events.tsv")
# keep the existing markers
eeg = add_markers(eeg; markers = m, merge = true)
```
"""
function add_markers(
    obj::NA.NEURO;
    markers::DataFrame,
    merge::Bool = false,
    dedup::Bool = merge,
    tol::Real = 0.5 / sr(obj),
)::NA.NEURO
    obj_new = deepcopy(obj)
    add_markers!(obj_new; markers, merge, dedup, tol)

    return obj_new
end

"""
    add_markers!(obj; <keyword arguments>)

Replace `obj`'s marker table in-place or, with `merge = true`, add `markers` to it.

The provided DataFrame must start with the columns `type`, `start`, `length`, `value`, `channel` (a table with an `id` column instead of `type`, as used by NeuroAnalyzer before v0.26.12, is converted); extra columns (e.g. `trial_type`, `response_time`) may follow and are kept by all marker functions. The `channel` column holds vectors of channel labels (`String[]`: all channels); strings with labels separated by `;` (`""`: all channels, as written by `export_markers()`) and channel numbers (`0`: all channels) are converted.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `markers::DataFrame`: marker table; the times are relative to the start of the recording (use `edit_marker()` to correct a fixed delay)
- `merge::Bool=false`: if `true`, add `markers` to the markers of `obj` and sort all of them by time; otherwise replace the markers of `obj`
- `dedup::Bool=merge`: if `true`, remove duplicates from the resulting table: markers of the same type, value and channels, with the same start and length (within `tol`). The first one is kept (when merging: the marker of `obj`), its missing extra columns are filled with the values of the duplicate
- `tol::Real=0.5 / sr(obj)`: largest difference of the start and of the length of duplicates (s); default: half a sample

# Returns

- `Nothing`

# See also

`import_markers()`, `add_marker()`, `edit_marker()`, `delete_marker()`

# Examples

```julia
m = import_markers("events.tsv")
# keep the existing markers
add_markers!(eeg; markers = m, merge = true)
```
"""
function add_markers!(
    obj::NA.NEURO;
    markers::DataFrame,
    merge::Bool = false,
    dedup::Bool = merge,
    tol::Real = 0.5 / sr(obj),
)::Nothing
    _check_marker_cols(markers)
    dedup &&
        !(isfinite(tol) && tol >= 0) &&
        throw(ArgumentError("tol must be a number ≥ 0."))

    m = _marker_channels(markers, labels(obj))
    if merge
        new = m
        m = copy(obj.markers)
        _markers_append!(m, new)
    end
    if dedup
        n = DataFrames.nrow(m)
        m = _markers_dedup(m, tol)
        _info("Duplicate markers removed: $(n - DataFrames.nrow(m))")
    end
    merge && sort!(m, :start)
    obj.markers = m

    _history!(obj, "add_markers", (; markers, merge, dedup, tol))

    return nothing
end
