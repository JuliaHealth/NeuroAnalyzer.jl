"""
    _delete_markers(markers, seg)

Return a copy of `markers` with all entries whose start time falls within `[seg[1], seg[2]]` removed.

# Arguments

- `markers::DataFrame`: markers table
- `seg::Tuple{Real, Real}`: time range `(start, stop)` in seconds (inclusive)

# Returns

- `DataFrame`: filtered copy
"""
function _delete_markers(markers::DataFrame, seg::Tuple{Real, Real})::DataFrame
    start = markers[!, :start]
    return markers[.!((start .>= seg[1]) .& (start .<= seg[2])), :]
end

"""
    _shift_markers(markers, seg)

Return a copy of `markers` with all entries whose start time is after `seg[2]` shifted back by `seg[2] - seg[1]` seconds (i.e. the duration of the removed segment).

# Arguments

- `markers::DataFrame`: marker table
- `seg::Tuple{Real, Real}`: removed time range `(start, stop)` in seconds

# Returns

- `DataFrame`: adjusted copy
"""
function _shift_markers(markers::DataFrame, seg::Tuple{Real, Real})::DataFrame
    markers_new = copy(markers)
    duration = seg[2] - seg[1]
    start = markers_new[!, :start]
    start .= ifelse.(start .> seg[2], start .- duration, start)
    return markers_new
end

"""
    _get_epoch_markers(obj)

Return a vector of time points (in seconds) marking the start of each epoch in `obj`.
"""
function _get_epoch_markers(obj::NA.NEURO)::Vector{Float64}
    return s2t.(collect(1:epoch_len(obj):(epoch_len(obj) * nepochs(obj))), sr(obj))
end

"""
    _has_markers(channel_types)

Check whether a `"mrk"` channel exists in `channel_types`.

# Arguments

- `channel_types::Vector{String}`: vector of channel type strings

# Returns

- `Tuple{Bool, Int64}`: `(has_markers, marker_channel_index)`; `marker_channel_index` is `0` if no marker channel is found
"""
function _has_markers(channel_types::Vector{String})::Tuple{Bool, Int64}
    idx = findfirst(==("mrk"), channel_types)
    isnothing(idx) && return false, 0
    return true, idx
end

"""
    _has_markers(obj)

Return `true` if `obj.markers` is non-empty.
"""
_has_markers(obj::NA.NEURO)::Bool = !isempty(obj.markers)

"""
    _a2df(annotations)

Convert a vector of raw EDF/BDF annotation strings into a standardized markers DataFrame.

Each string (the annotation channel of one data record) is parsed into time-stamped annotation lists (TALs, EDF+ specification): TALs are separated by 0x00; a TAL is `onset[0x15 duration]0x14 annotation 0x14 [annotation 0x14 …]`. Every non-empty annotation of a TAL is one event (several annotations may share an onset, and a data record may contain several TALs); empty annotations (the time-keeping TAL of each data record) are skipped.

# Arguments

- `annotations::Vector{String}`: raw annotation strings from an EDF/BDF file

# Returns

- `DataFrame` with columns `id`, `start`, `length`, `value`, `channel`

# Notes

- the marker type is `"annotation"`, or a standard type recognized in the text (e.g. `"BAD_ACQ_SKIP"`: `"BAD"`, see `_marker_type()`)
"""
function _a2df(annotations::Vector{String})::DataFrame
    a_start  = Float64[]
    a_length = Float64[]
    a_event  = String[]

    # TAL: onset (+/- number), optional 0x15 duration, 0x14, annotations terminated by 0x14
    tal_re = r"^\s*([+-]\d+(?:\.\d*)?)(?:\x15(\d*(?:\.\d*)?))?\x14(.*)$"s
    for rec in annotations, tal in eachsplit(rec, '\0'; keepempty = false)
        m = match(tal_re, tal)
        isnothing(m) && continue
        onset = parse(Float64, m.captures[1])
        dur = m.captures[2]
        dur =
            (isnothing(dur) || isempty(dur)) ? 0.0 : something(tryparse(Float64, dur), 0.0)
        for txt in split(m.captures[3], '\x14')
            txt = strip(txt)
            isempty(txt) && continue
            push!(a_start, onset)
            push!(a_length, dur)
            push!(a_event, txt)
        end
    end

    isempty(a_event) && return DataFrame(
        :type    => String[],
        :start   => Float64[],
        :length  => Float64[],
        :value   => String[],
        :channel => Vector{String}[],
    )

    # the same texts are usually repeated
    types = Dict(ev => _marker_type(ev; default = "annotation") for ev in unique(a_event))

    return DataFrame(
        :type    => [types[ev] for ev in a_event],
        :start   => a_start,
        :length  => a_length,
        :value   => a_event,
        :channel => [String[] for _ = 1:length(a_event)],
    )
end

"""
    _remap_markers(markers, fs, f)

Map markers through a transformation of sample positions.

`f(s)` receives the 1-based sample number of a marker start (in the concatenated signal, i.e. `t2s(start, fs)`) and returns its new sample number, or `nothing` to drop the marker. Marker lengths and other columns are kept.

# Returns

- `DataFrame`: remapped markers
"""
function _remap_markers(markers::DataFrame, fs::Int64, f::Function)::DataFrame
    m = copy(markers)
    s_new = map(t -> f(t2s(t, fs)), m[!, :start])
    start = m[!, :start]
    start .= ((s, t) -> isnothing(s) ? t : s2t(s, fs)).(s_new, start)
    return m[.!isnothing.(s_new), :]
end

"""
    _trim_markers(markers, fs, n, s1, s2; keep)

Markers of a continuous signal of `n` samples after the samples `s1`–`s2` are kept (`keep = true`) or removed (`keep = false`). Markers that begin in the removed part are deleted, the others are moved. Bad segments (markers of type `"BAD"`) are cut instead: the part that is still in the signal is kept, with its length, also if the bad segment begins in the removed part.

# Returns

- `DataFrame`
"""
function _trim_markers(
    markers::DataFrame,
    fs::Int64,
    n::Int64,
    s1::Int64,
    s2::Int64;
    keep::Bool,
)::DataFrame
    n_del = s2 - s1 + 1
    f = if keep
        s -> s1 <= s <= s2 ? s - s1 + 1 : nothing
    else
        s -> s < s1 ? s : (s > s2 ? s - n_del : nothing)
    end
    bad = markers[!, :type] .== "BAD"
    any(bad) || return _remap_markers(markers, fs, f)

    m = copy(markers)
    m[!, :start] = Float64.(m[!, :start])
    m[!, :length] = Float64.(m[!, :length])
    drop = Int64[]
    for i in findall(bad)
        # first and last sample of the bad segment
        b1 = t2s(m[i, :start], fs)
        b2 = max(b1, round(Int64, (m[i, :start] + m[i, :length]) * fs))
        # its parts before, in and after s1–s2 (lengths; the signal ends at n)
        n_in = max(0, min(b2, s2) - max(b1, s1) + 1)
        n_before = max(0, min(b2, s1 - 1) - b1 + 1)
        n_after = max(0, min(b2, max(n, b1)) - max(b1, s2 + 1) + 1)
        n_left = keep ? n_in : n_before + n_after
        if n_left == 0
            push!(drop, i)
            continue
        end
        # new first sample; the length changes only if a part was cut off
        m[i, :start] =
            s2t(keep ? max(b1, s1) - s1 + 1 : min(b1, s1) + max(0, b1 - s2 - 1), fs)
        n_left < b2 - b1 + 1 && (m[i, :length] = n_left / fs)
    end
    s_new = [bad[i] ? nothing : f(t2s(m[i, :start], fs)) for i in axes(m, 1)]
    for i in findall(.!bad)
        isnothing(s_new[i]) ? push!(drop, i) : (m[i, :start] = s2t(s_new[i], fs))
    end
    return m[setdiff(axes(m, 1), drop), :]
end

# ------------------------------------------------------------------------------
# marker channels: every marker holds a vector of channel labels (`channel` column,
# `Vector{String}`); an empty vector means that the marker applies to all channels

"""
    _markers_df()

Return an empty markers table (columns `type`, `start`, `length`, `value`, `channel`).
"""
_markers_df()::DataFrame = DataFrame(
    :type    => String[],
    :start   => Float64[],
    :length  => Float64[],
    :value   => String[],
    :channel => Vector{String}[],
)

"""
    _mrk_ch(idx, clabels)

Channel labels of a marker given as a channel number (`0`, or a number outside `clabels`: all channels).

# Arguments

- `idx::Integer`: channel number
- `clabels::Vector{String}`: channel labels

# Returns

- `Vector{String}`: `[clabels[idx]]`, or `String[]` (all channels)
"""
_mrk_ch(idx::Integer, clabels::Vector{String})::Vector{String} =
    idx in eachindex(clabels) ? [clabels[idx]] : String[]

"""
    _mrk_ch(ch, clabels)

Validate the channel(s) of a marker given as labels.

# Arguments

- `ch::Union{String, Vector{String}}`: channel label(s); `""` or `String[]`: all channels
- `clabels::Vector{String}`: channel labels of the object

# Returns

- `Vector{String}`: unique channel labels (`String[]`: all channels)
"""
function _mrk_ch(ch::Union{String, Vector{String}}, clabels::Vector{String})::Vector{String}
    ch = ch isa String ? (ch == "" ? String[] : [ch]) : unique(ch)
    for c in ch
        c in clabels || throw(ArgumentError("Channel $c does not exist."))
    end
    return ch
end

# string of the marker channels (for printing and CSV export)
_mrk_ch_str(ch::Vector{String})::String = isempty(ch) ? "" : join(ch, ";")

"""
    _markers_relabel!(markers, old, new)

Rename the marker channels after channel labels were changed (`old[i]` → `new[i]`).
"""
function _markers_relabel!(
    markers::DataFrame,
    old::AbstractVector{<:AbstractString},
    new::AbstractVector{<:AbstractString},
)::Nothing
    DataFrames.nrow(markers) == 0 && return nothing
    length(old) == length(new) ||
        throw(ArgumentError("old and new labels must have the same length."))
    m = Dict(String(o) => String(n) for (o, n) in zip(old, new) if o != n)
    isempty(m) && return nothing
    # new vectors are assigned: rows may share one vector object
    markers[!, :channel] =
        Vector{String}[[get(m, c, c) for c in ch] for ch in markers[!, :channel]]
    return nothing
end

"""
    _markers_delete_channels!(markers, del)

Remove deleted channels from the marker channels. A marker whose channels were all deleted is removed (otherwise its empty channel list would mean all channels); markers of all channels are kept.

# Returns

- `Int64`: number of removed markers
"""
function _markers_delete_channels!(
    markers::DataFrame,
    del::AbstractVector{<:AbstractString},
)::Int64
    (DataFrames.nrow(markers) == 0 || isempty(del)) && return 0
    del = Set(String.(del))
    drop = falses(DataFrames.nrow(markers))
    # new vectors are assigned: rows may share one vector object
    new_ch = Vector{String}[]
    for (idx, ch) in enumerate(markers[!, :channel])
        nch = String[c for c in ch if !(c in del)]
        drop[idx] = !isempty(ch) && isempty(nch)
        push!(new_ch, nch)
    end
    markers[!, :channel] = new_ch
    any(drop) && deleteat!(markers, findall(drop))
    return count(drop)
end

"""
    _markers_upgrade!(obj)

Convert the markers of an object saved by an older version of NeuroAnalyzer: the `id` column is renamed to `type` and its values are mapped to the standard marker types (see `_marker_type()`), channel numbers (`0` = all channels) are converted to channel labels.
"""
function _markers_upgrade!(obj::NA.NEURO)::Nothing
    # marker `id` (before v0.26.12): free-form → standard marker type
    if "id" in names(obj.markers) && !("type" in names(obj.markers))
        DataFrames.rename!(obj.markers, :id => :type)
        obj.markers[!, :type] = String[
            _marker_type_old(string(t), string(v)) for
            (t, v) in zip(obj.markers[!, :type], obj.markers[!, :value])
        ]
    end
    "channel" in names(obj.markers) || return nothing
    eltype(obj.markers[!, :channel]) <: AbstractVector{<:AbstractString} && return nothing
    clabels = labels(obj)
    obj.markers[!, :channel] = Vector{String}[
        _mrk_ch(Int64(c), clabels) for c in obj.markers[!, :channel]
    ]
    return nothing
end

"""
    _markers_map_channels!(markers, m)

Replace the marker channels using the map `m` (label → labels of the channels derived from it, e.g. montage channels); labels not in `m` are kept. A marker whose channels map to no channel is removed; markers of all channels are kept.

# Returns

- `Int64`: number of removed markers
"""
function _markers_map_channels!(markers::DataFrame, m::Dict{String, Vector{String}})::Int64
    DataFrames.nrow(markers) == 0 && return 0
    drop = falses(DataFrames.nrow(markers))
    new_ch = Vector{String}[]
    for (idx, ch) in enumerate(markers[!, :channel])
        nch = unique(reduce(vcat, [get(m, c, [c]) for c in ch]; init = String[]))
        drop[idx] = !isempty(ch) && isempty(nch)
        push!(new_ch, nch)
    end
    markers[!, :channel] = new_ch
    any(drop) && deleteat!(markers, findall(drop))
    return count(drop)
end

# ------------------------------------------------------------------------------
# marker types: `type` is the kind of marker, `value` its code or condition (used by `epoch()`)

"""Standard marker types (the `type` column of `obj.markers`)."""
const _MARKER_TYPES =
    ["stim", "response", "annotation", "BAD", "boundary", "epoch", "other"]

"""
    _marker_type(t; <keyword arguments>)

Map a marker type name used by a file format or another program to a standard marker type (`_MARKER_TYPES`).

| standard type | recognized names (case-insensitive) |
| ------------- | ----------------------------------- |
| `stim`        | stim, stimulus, trigger, event, mrk, marker |
| `response`    | response, resp, button, keypress |
| `annotation`  | annotation, comment, note |
| `BAD`         | BAD, BAD_*, BAD … (e.g. MNE `BAD_ACQ_SKIP`) |
| `boundary`    | boundary, new segment, EDGE, EDGE boundary, BAD boundary, deleted |
| `epoch`       | epoch |

# Arguments

- `t::AbstractString`: type name
- `default::String="other"`: type of names that are not recognized

# Returns

- `String`
"""
function _marker_type(t::AbstractString; default::String = "other")::String
    tl = lowercase(strip(t))
    tl in ("stim", "stimulus", "trigger", "event", "mrk", "marker") && return "stim"
    tl in ("response", "resp", "button", "keypress") && return "response"
    tl in ("annotation", "comment", "note") && return "annotation"
    tl in ("boundary", "new segment", "edge", "edge boundary", "bad boundary", "deleted") &&
        return "boundary"
    tl == "epoch" && return "epoch"
    occursin(r"^bad([_\s]|$)", tl) && return "BAD"
    return default
end

# marker `id` of objects saved before v0.26.12 → marker type
function _marker_type_old(id::String, value::String)::String
    # boundary markers placed by trim() (id "NA", value "DELETED")
    value == "DELETED" && return "boundary"
    t = _marker_type(id; default = "")
    isempty(t) || return t
    # numeric IDs (one per annotation text: EDF+, DigiTrack, SNIRF, NIRS) and other names
    return occursin(r"^\d+$", id) ? "stim" : "other"
end

"""
    _gdf_marker_type(code)

Standard marker type of a GDF event code (BioSig `eventcodes.txt`): artifacts (`0x0101`–`0x01FF`): `BAD`, start of a new segment (`0x7FFE`): `boundary`, user-specific events and trial/cue codes (`0x0001`–`0x00FF`, `0x0300`–`0x03FF`): `stim`, other codes (e.g. sleep stages, ECG waves): `annotation`.
"""
function _gdf_marker_type(code::UInt16)::String
    c = code & 0x7fff
    0x0101 <= c <= 0x01ff && return "BAD"
    c == 0x7ffe && return "boundary"
    (0x0001 <= c <= 0x00ff || 0x0300 <= c <= 0x03ff) && return "stim"
    return "annotation"
end

"""
    _fiff_an_desc(type, value)

Description of the MNE annotation of a marker (`export_fiff()`): the value (or the type, if the value is empty); `BAD` markers: `BAD_<value>` (unless the value starts with `BAD`), `boundary` markers: `BAD boundary` (MNE-Python treats both as bad segments).
"""
function _fiff_an_desc(type::String, value::String)::String
    type == "boundary" && return "BAD boundary"
    if type == "BAD"
        startswith(uppercase(value), "BAD") && return value
        return isempty(value) ? "BAD" : "BAD_" * value
    end
    return isempty(value) ? type : value
end

# ------------------------------------------------------------------------------
# extra marker columns: a markers table has the 5 fixed columns (`type`, `start`, `length`,
# `value`, `channel`) followed by optional extra columns (e.g. `trial_type`, `response_time`
# from BIDS events.tsv); rows added by NeuroAnalyzer get `missing` in the extra columns

# names of the fixed marker columns
const _MARKER_FIXED = ["type", "start", "length", "value", "channel"]

# names of the extra columns of a markers table
_marker_extra_cols(markers::DataFrame)::Vector{String} =
    setdiff(names(markers), _MARKER_FIXED)

"""
    _markers_push!(markers, row)

Append a marker (`NamedTuple` with the fixed columns) to `markers`; extra columns get `missing`.
"""
function _markers_push!(markers::DataFrame, row::NamedTuple)::Nothing
    push!(markers, row; cols = :subset, promote = true)
    return nothing
end

"""
    _markers_append!(markers, new)

Append the rows of `new` to `markers`; columns missing in either table get `missing`.
"""
function _markers_append!(markers::DataFrame, new::DataFrame)::Nothing
    append!(markers, new; cols = :union, promote = true)
    return nothing
end

"""
    _markers_dedup(markers, tol)

Return a copy of `markers` without duplicates: markers of the same type, value and channels (in any order), whose start and length differ by no more than `tol` (s). The first one is kept, its missing extra columns are filled with the values of the duplicate.
"""
function _markers_dedup(markers::DataFrame, tol::Real)::DataFrame
    m = copy(markers)
    n = DataFrames.nrow(m)
    extra = _marker_extra_cols(m)
    key = [
        (string(t), string(v), sort(c)) for
        (t, v, c) in zip(m[!, :type], m[!, :value], m[!, :channel])
    ]
    start, len = m[!, :start], m[!, :length]
    # rounding errors of the times
    tol += 1e-9

    # only the neighbors in time are compared
    p = sortperm(start)
    pos = invperm(p)
    keep = trues(n)
    for i = 1:n, step in (-1, 1)
        j = pos[i] + step
        while keep[i] && 1 <= j <= n && abs(start[p[j]] - start[i]) <= tol
            k = p[j]
            if k < i && keep[k] && key[k] == key[i] && abs(len[k] - len[i]) <= tol
                keep[i] = false
                for c in extra
                    ismissing(m[k, c]) && !ismissing(m[i, c]) && (m[k, c] = m[i, c])
                end
            end
            j += step
        end
    end

    return m[keep, :]
end

"""
    _bids_events(events, fs)

Markers from a BIDS `events.tsv` table.

- `start`, `length`: `onset` and `duration` (seconds), or `sample` (0-based) / `fs`
- `type`, `value`: a `trial_type` that names a marker type (e.g. `stimulus`, `response`, `BAD_…`, see `_marker_type()`) gives the type and the value is the event code (`value`); a condition (e.g. `face`) gives type `stim` and the value is the condition (used by `epoch()`); without `trial_type` the type is `stim` and the value is the event code
- `channel`: channels of the markers (labels joined by ",")
- all other columns are kept as extra columns (`value` as `bids_value`)

# Arguments

- `events::DataFrame`: events table (`n/a` read as `missing`)
- `fs::Real`: sampling rate in Hz

# Returns

- `DataFrame`: markers
"""
function _bids_events(events::DataFrame, fs::Real)::DataFrame
    n = DataFrames.nrow(events)
    cols = names(events)
    col(c, default) =
        c in cols ? [ismissing(x) ? default : x for x in events[!, c]] : fill(default, n)
    start = if "onset" in cols
        Float64.(col("onset", 0.0))
    else
        Float64.(col("sample", 0)) ./ fs
    end
    len = Float64.(col("duration", 0.0))
    tt = string.(col("trial_type", ""))
    ev = string.(col("value", ""))
    mtype = [_marker_type(t; default = "stim") for t in tt]
    mvalue = [
        (isempty(t) || _marker_type(t; default = "") != "") ? (isempty(v) ? t : v) : t
        for
        (t, v) in zip(tt, ev)
    ]
    markers = DataFrame(
        :type => mtype,
        :start => start,
        :length => len,
        :value => mvalue,
        :channel => [String[] for _ = 1:n],
    )
    for c in cols
        c in ("onset", "duration") && continue
        # channels of the markers (labels joined by ",")
        if c == "channel"
            markers.channel = [
                ismissing(x) || isempty(string(x)) ? String[] :
                String.(strip.(split(string(x), ","))) for x in events[!, c]
            ]
            continue
        end
        name = c in _MARKER_FIXED ? "bids_" * c : c
        markers[!, name] = events[!, c]
    end
    return markers
end

"""
    _marker_select(markers, value, type)

Markers with the value(s) `value` (a value, a list of values or a regular expression; `""`: all markers) and the type `type` (`""`: any type).

# Returns

- `BitVector`
"""
function _marker_select(
    markers::DataFrame,
    value::Union{String, Vector{String}, Regex},
    type::String,
)::BitVector
    v = string.(markers[!, :value])
    sel = if value isa Regex
        occursin.(value, v)
    elseif value isa Vector
        in(Set(value)).(v)
    else
        value == "" ? trues(length(v)) : v .== value
    end
    type == "" || (sel .&= markers[!, :type] .== type)
    return BitVector(sel)
end

"""
    _marker_blocks(markers, value, type, stop, n, fs)

Blocks of a continuous signal of `n` samples that begin at the markers selected by `value` and `type` (see `_marker_select()`) and end as given by `stop` (see `marker_end` of `crop()`).

# Returns

- `Tuple{Vector{Int64}, Vector{Tuple{Int64, Int64}}}`: rows of the markers and the first and last sample of each block, in the order of time
"""
function _marker_blocks(
    markers::DataFrame,
    value::Union{String, Vector{String}, Regex},
    type::String,
    stop::Union{Symbol, String, Vector{String}, Regex},
    n::Int64,
    fs::Int64,
)::Tuple{Vector{Int64}, Vector{Tuple{Int64, Int64}}}
    stop isa Symbol && _check_var(stop, [:length, :next], "marker_end")
    stop isa Union{String, Vector} && isempty(stop) &&
        throw(ArgumentError("marker_end must not be empty."))
    # samples of the markers (a marker may begin before the signal, e.g. in an edited table)
    smp = [round(Int64, t * fs) + 1 for t in markers[!, :start]]
    idx = [i for i in findall(_marker_select(markers, value, type)) if 1 <= smp[i] <= n]
    isempty(idx) && throw(ArgumentError("No markers found at which the blocks begin."))
    sort!(idx; by = i -> smp[i])
    begins = unique(smp[idx])
    ends =
        stop isa Symbol ? Int64[] : sort(smp[findall(_marker_select(markers, stop, ""))])

    # first element of the sorted vector x after the sample s
    after(x, s) = (k = searchsortedfirst(x, s + 1); k > length(x) ? nothing : x[k])
    rows, segs = Int64[], Tuple{Int64, Int64}[]
    for i in idx
        s1 = smp[i]
        next = after(begins, s1)
        # sample after the last one of the block (nothing: no end)
        s2 = if stop === :length
            s1 + round(Int64, max(markers[i, :length], 0) * fs)
        elseif stop === :next
            something(next, n + 1)
        else
            e = after(ends, s1)
            isnothing(e) || (!isnothing(next) && next < e) ? nothing : e
        end
        # (a block has at least 2 samples)
        isnothing(s2) && continue
        s2 = min(s2, n + 1)
        s2 - s1 >= 2 || continue
        push!(rows, i)
        push!(segs, (s1, s2 - 1))
    end
    why = stop === :length ? "without a duration" : "without an end"
    isempty(rows) && throw(
        ArgumentError(
            "All selected markers are $why" *
            (stop === :length ? "; use marker_end." : "."),
        ),
    )
    n_skip = length(idx) - length(rows)
    n_skip > 0 && _warn("$n_skip marker(s) $why skipped.")
    return (rows, segs)
end

"""
    _marker_idx(markers, n, value, type; required=false)

Numbers of the markers selected by number (`n`) or by value and type (`nothing`: any; a string, a vector of strings or a regex). Without any selection all markers are selected, or an error is thrown if `required`.
"""
function _marker_idx(
    markers::DataFrame,
    n::Union{Nothing, Int64, AbstractVector{Int64}},
    value::Union{Nothing, String, Vector{String}, Regex},
    type::Union{Nothing, String, Vector{String}, Regex};
    required::Bool = false,
)::Vector{Int64}
    nn = DataFrames.nrow(markers)
    if !isnothing(n)
        isnothing(value) && isnothing(type) ||
            throw(ArgumentError("n cannot be combined with value or type."))
        idx = sort(unique(n isa Integer ? [n] : collect(n)))
        isempty(idx) && throw(ArgumentError("n must not be empty."))
        for i in idx
            _in(i, (1, nn), "n")
        end
        return idx
    end
    required && isnothing(value) && isnothing(type) &&
        throw(ArgumentError("n, value or type must be given."))
    m(x, s) =
        isnothing(s) ? true : s isa Regex ? occursin(s, x) : s isa Vector ? x in s : x == s
    return Int64[
        i for i = 1:nn if
        m(string(markers[i, :value]), value) && m(string(markers[i, :type]), type)
    ]
end

"""
    _marker_conditions(markers, condition)

Condition label of each marker: the values of the marker column `condition` (`missing`: `""`), or the marker values mapped by the dictionary `condition` (values not in the dictionary are their own labels).

# Returns

- `Vector{String}`
"""
function _marker_conditions(
    markers::DataFrame,
    condition::Union{String, AbstractDict},
)::Vector{String}
    v = String[string(x) for x in markers[!, :value]]
    condition isa AbstractDict && return String[string(get(condition, x, x)) for x in v]
    condition in names(markers) || throw(
        ArgumentError(
            "Marker column $condition does not exist; available: $(join(names(markers), ", ")).",
        ),
    )
    condition == "channel" &&
        throw(ArgumentError("condition cannot be the channel column."))
    return String[ismissing(x) ? "" : string(x) for x in markers[!, condition]]
end

"""
    _mark_bad!(obj, t1, t2, ch)

Mark the segment `t1`–`t2` (seconds) as bad: add a marker of type `"BAD"` (value `"manual"`) for the channels `ch` (labels; empty: all channels). Used by the interactive signal plot (`b`).
"""
function _mark_bad!(
    obj::NA.NEURO,
    t1::Real,
    t2::Real,
    ch::Vector{String},
)::Nothing
    t2 > t1 || throw(ArgumentError("The end of the segment must be after its start."))
    add_marker!(obj; type = "BAD", start = t1, len = t2 - t1, value = "manual", ch = ch)
    return nothing
end

"""
    _unmark_bad!(obj, t1, t2)

Delete the markers of type `"BAD"` overlapping the segment `t1`–`t2` (seconds). Used by the interactive signal plot (`u`).

# Returns

- `Int64`: number of deleted markers
"""
function _unmark_bad!(obj::NA.NEURO, t1::Real, t2::Real)::Int64
    m = obj.markers
    del = findall(
        i ->
            m[i, :type] == "BAD" && m[i, :start] < t2 && m[i, :start] + m[i, :length] > t1,
        1:DataFrames.nrow(m),
    )
    isempty(del) || delete_marker!(obj; n = del)
    return length(del)
end

"""
    _boundary_gaps(markers, fs)

Discontinuities of the signal (markers of type `"boundary"`): their first samples and the lengths of the pauses in seconds (`"gap: … s"`), `NaN` if the length is not known.

# Returns

- `Dict{Int64, Float64}`
"""
function _boundary_gaps(markers::DataFrame, fs::Int64)::Dict{Int64, Float64}
    gaps = Dict{Int64, Float64}()
    for i in findall(==("boundary"), markers[!, :type])
        s = t2s(markers[i, :start], fs)
        g = match(r"^gap: (-?[\d.eE+-]+) s$", markers[i, :value])
        g = isnothing(g) ? nothing : tryparse(Float64, g[1])
        # (two markers of the same discontinuity: the known length)
        (isnothing(g) && haskey(gaps, s)) || (gaps[s] = something(g, NaN))
    end
    return gaps
end

# total length (s) of the pauses of a known length after the sample `s1`, up to the beginning of the
# sample `s2` (`gaps`: see `_boundary_gaps()`)
_gap_time(gaps::Dict{Int64, Float64}, s1::Int64, s2::Int64)::Float64 =
    sum((g for (s, g) in gaps if s1 < s <= s2 && !isnan(g)); init = 0.0)

"""
    _markers_cut(markers, cont, l, fs)

Copy of the markers of an epoched object (`l` samples per epoch), in which markers longer than their epoch are cut at its end, unless the next epoch is its continuation in the recording (`cont`, see `_epochs_cont()`).

# Returns

- `DataFrame`
"""
function _markers_cut(
    markers::DataFrame,
    cont::BitVector,
    l::Int64,
    fs::Int64,
)::DataFrame
    ep_n = length(cont)
    m = copy(markers)
    m[!, :length] = Float64.(m[!, :length])
    # last epoch of the continuous part of each epoch
    last_ep = collect(1:ep_n)
    for ep = (ep_n - 1):-1:1
        cont[ep + 1] && (last_ep[ep] = last_ep[ep + 1])
    end
    for i in axes(m, 1)
        s1 = t2s(m[i, :start], fs)
        n_left = last_ep[clamp(cld(s1, l), 1, ep_n)] * l - s1 + 1
        round(Int64, m[i, :length] * fs) > n_left && (m[i, :length] = n_left / fs)
    end
    return m
end

"""
    _bad_marker_epochs(obj, ch)

Epochs that contain a bad segment: a marker of type `"BAD"` of all channels, or of at least one of the channels `ch` (labels), overlapping the epoch (marker times are on the timeline of the concatenated epochs). A segment longer than its epoch is continued only in the next epoch of the recording (see `_markers_cut()`).

# Returns

- `Vector{Int64}`: sorted epoch numbers
"""
function _bad_marker_epochs(obj::NA.NEURO, ch::Vector{String})::Vector{Int64}
    fs = sr(obj)
    n = epoch_len(obj)
    ep_n = nepochs(obj)
    ep = Int64[]
    markers = _markers_cut(obj.markers, _epochs_cont(obj), n, fs)
    for m in eachrow(markers)
        m[:type] == "BAD" || continue
        (isempty(m[:channel]) || any(in(ch), m[:channel])) || continue
        # first and last sample of the marker (1-based), its epochs
        s1 = t2s(m[:start], fs)
        s2 = max(s1, round(Int64, (m[:start] + m[:length]) * fs))
        e1 = clamp((s1 - 1) ÷ n + 1, 1, ep_n)
        e2 = clamp((s2 - 1) ÷ n + 1, 1, ep_n)
        append!(ep, e1:e2)
    end
    return sort(unique(ep))
end

"""
    _bad_samples(obj, ch)

Samples of a continuous object covered by bad segments: markers of type `"BAD"` of all channels or of at least one of the channels `ch` (channel numbers).

# Returns

- `BitVector`: `true` for the samples in bad segments
"""
function _bad_samples(obj::NA.NEURO, ch::AbstractVector{<:Integer})::BitVector
    n = epoch_len(obj)
    fs = sr(obj)
    lbl = Set(labels(obj)[ch])
    bad = falses(n)
    for m in eachrow(obj.markers)
        m[:type] == "BAD" || continue
        (isempty(m[:channel]) || any(in(lbl), m[:channel])) || continue
        s1 = clamp(t2s(m[:start], fs), 1, n)
        s2 = clamp(max(s1, round(Int64, (m[:start] + m[:length]) * fs)), 1, n)
        bad[s1:s2] .= true
    end
    return bad
end

"""
    _seg_data(obj, ch, exclude_bad_segments)

Signal of the channels `ch` (channel numbers), shape (channels, samples, epochs). For a continuous object with `exclude_bad_segments = true`, the samples of bad segments (markers of type `"BAD"` of all channels or of any of the channels `ch`) are removed and the remaining parts are joined; epoched objects are returned unchanged (see the `reject` column of the epoch metadata).
"""
function _seg_data(
    obj::NA.NEURO,
    ch::AbstractVector{<:Integer},
    exclude_bad_segments::Bool,
)::AbstractArray{Float64, 3}
    (exclude_bad_segments && nepochs(obj) == 1) || return @view(obj.data[ch, :, :])
    bad = _bad_samples(obj, ch)
    any(bad) || return @view(obj.data[ch, :, :])
    all(bad) && throw(ArgumentError("All samples are in bad segments."))
    _info("$(round(count(bad) / sr(obj); digits = 2)) s of bad segments excluded")
    return obj.data[ch, .!bad, :]
end

"""
    _seg_data(obj1, ch1, ep1, obj2, ch2, ep2, exclude_bad_segments)

Signals of the paired channels `ch1` of `obj1` (epochs `ep1`) and `ch2` of `obj2` (epochs `ep2`), shape (channels, samples, epochs) each. For two continuous objects of the same length with `exclude_bad_segments = true`, the samples of bad segments of either object (markers of type `"BAD"` of all channels or of any of the channels `ch1` / `ch2`) are removed from both signals, so that the samples stay paired, and the remaining parts are joined.

# Returns

- `Tuple`: signals of `obj1` and `obj2`
"""
function _seg_data(
    obj1::NA.NEURO,
    ch1::AbstractVector{<:Integer},
    ep1::AbstractVector{<:Integer},
    obj2::NA.NEURO,
    ch2::AbstractVector{<:Integer},
    ep2::AbstractVector{<:Integer},
    exclude_bad_segments::Bool,
)::Tuple{AbstractArray{Float64, 3}, AbstractArray{Float64, 3}}
    s1 = @view(obj1.data[ch1, :, ep1])
    s2 = @view(obj2.data[ch2, :, ep2])
    (exclude_bad_segments && nepochs(obj1) == 1 && nepochs(obj2) == 1) || return s1, s2
    epoch_len(obj1) == epoch_len(obj2) ||
        throw(ArgumentError("OBJ1 and OBJ2 must have the same signal lengths."))
    bad = _bad_samples(obj1, ch1) .| _bad_samples(obj2, ch2)
    any(bad) || return s1, s2
    all(bad) && throw(ArgumentError("All samples are in bad segments."))
    _info("$(round(count(bad) / sr(obj1); digits = 2)) s of bad segments excluded")
    return obj1.data[ch1, .!bad, ep1], obj2.data[ch2, .!bad, ep2]
end

"""
    _seg_diff(obj, ch, exclude_bad_segments)

Differences between consecutive samples of the channels `ch` (channel numbers), shape (channels, samples - 1, epochs). For a continuous object with `exclude_bad_segments = true`, the differences involving a sample of a bad segment (markers of type `"BAD"` of all channels or of any of the channels `ch`) are removed, so that no difference spans the joint of two good parts (see `_seg_data()`).
"""
function _seg_diff(
    obj::NA.NEURO,
    ch::AbstractVector{<:Integer},
    exclude_bad_segments::Bool,
)::Array{Float64, 3}
    # differences x[t + 1] - x[t] to calculate
    t = collect(1:(epoch_len(obj) - 1))
    if exclude_bad_segments && nepochs(obj) == 1
        bad = _bad_samples(obj, ch)
        if any(bad)
            filter!(i -> !bad[i] && !bad[i + 1], t)
            isempty(t) &&
                throw(ArgumentError("No consecutive samples outside bad segments."))
        end
    end
    return _diff_samples(obj.data, ch, t)
end

# differences data[ch, t + 1, :] - data[ch, t, :]
function _diff_samples(
    data::Array{Float64, 3},
    ch::AbstractVector{<:Integer},
    t::Vector{Int64},
)::Array{Float64, 3}
    checkbounds(data, ch, :, :)
    d = Array{Float64, 3}(undef, length(ch), length(t), size(data, 3))
    Threads.@threads for idx in CartesianIndices((length(t), size(data, 3)))
        i, ep_idx = idx[1], idx[2]
        @inbounds for c in eachindex(ch)
            d[c, i, ep_idx] = data[ch[c], t[i] + 1, ep_idx] - data[ch[c], t[i], ep_idx]
        end
    end
    return d
end

"""
    _spans(good, cut)

Maximal runs of consecutive `true` samples of `good`, split additionally before every sample with `cut[i] = true`.

# Returns

- `Vector{UnitRange{Int64}}`
"""
function _spans(
    good::AbstractVector{Bool},
    cut::AbstractVector{Bool},
)::Vector{UnitRange{Int64}}
    n = length(good)
    spans = UnitRange{Int64}[]
    i = 1
    while i <= n
        if !good[i]
            i += 1
            continue
        end
        j = i
        while j < n && good[j + 1] && !cut[j + 1]
            j += 1
        end
        push!(spans, i:j)
        i = j + 1
    end
    return spans
end

"""
    _boundary_cuts(obj)

Samples at which a new continuous part of the signal begins: markers of type `"boundary"` (discontinuities, e.g. placed by `join_epochs()`).

# Returns

- `BitVector`: `true` for the first sample after each discontinuity
"""
function _boundary_cuts(obj::NA.NEURO)::BitVector
    n = epoch_len(obj)
    cut = falses(n)
    for m in eachrow(obj.markers)
        m[:type] == "boundary" || continue
        s = t2s(m[:start], sr(obj))
        1 < s <= n && (cut[s] = true)
    end
    return cut
end

"""
    _good_spans(obj, ch, exclude_bad_segments)

Good spans of a continuous signal: the continuous parts outside bad segments (markers of type `"BAD"` of all channels or of any of the channels `ch`), split also at discontinuities (markers of type `"boundary"`). Used by the spectral and lag-based analyses, which are computed within each span (no window or lag crosses a bad segment or a discontinuity) and averaged; the spans are a better alternative to joining the good parts (`_seg_data()`) for these analyses.

# Returns

- `Union{Nothing, Vector{UnitRange{Int64}}}`: sample ranges of the good spans; `nothing` if `exclude_bad_segments = false`, for epoched objects and if the whole signal is one span
"""
function _good_spans(
    obj::NA.NEURO,
    ch::AbstractVector{<:Integer},
    exclude_bad_segments::Bool,
)::Union{Nothing, Vector{UnitRange{Int64}}}
    (exclude_bad_segments && nepochs(obj) == 1) || return nothing
    bad = _bad_samples(obj, ch)
    return _good_spans(bad, _boundary_cuts(obj), sr(obj))
end

"""
    _good_spans(obj1, ch1, obj2, ch2, exclude_bad_segments)

Good spans common to two continuous objects of the same length (paired signals): samples in bad segments of either object are not used, and the spans are split at the discontinuities of both objects. See `_good_spans(obj, ch, exclude_bad_segments)`.
"""
function _good_spans(
    obj1::NA.NEURO,
    ch1::AbstractVector{<:Integer},
    obj2::NA.NEURO,
    ch2::AbstractVector{<:Integer},
    exclude_bad_segments::Bool,
)::Union{Nothing, Vector{UnitRange{Int64}}}
    (exclude_bad_segments && nepochs(obj1) == 1 && nepochs(obj2) == 1) || return nothing
    epoch_len(obj1) == epoch_len(obj2) ||
        throw(ArgumentError("OBJ1 and OBJ2 must have the same signal lengths."))
    bad = _bad_samples(obj1, ch1) .| _bad_samples(obj2, ch2)
    return _good_spans(bad, _boundary_cuts(obj1) .| _boundary_cuts(obj2), sr(obj1))
end

function _good_spans(
    bad::AbstractVector{Bool},
    cut::AbstractVector{Bool},
    fs::Int64,
)::Union{Nothing, Vector{UnitRange{Int64}}}
    all(bad) && throw(ArgumentError("All samples are in bad segments."))
    spans = _spans(.!bad, cut)
    length(spans) == 1 && spans[1] == 1:length(bad) && return nothing
    _info(
        "$(round(count(bad) / fs; digits = 2)) s of bad segments excluded, " *
        "$(length(spans)) good span(s)",
    )
    return spans
end

"""
    _boundary_markers(start, value)

Markers of type `boundary` at the times `start` (in seconds), e.g. of the gaps of an interrupted recording; `value`: a description for each of them.
"""
function _boundary_markers(start::Vector{Float64}, value::Vector{String})::DataFrame
    n = length(start)
    return DataFrame(
        :type => fill("boundary", n), :start => start, :length => zeros(n),
        :value => value, :channel => [String[] for _ = 1:n],
    )
end

# amplitude of an event channel as an event code: whole numbers without the errors of the
# scaling of the signal (e.g. 31.99998 → 32), other amplitudes with 6 significant digits
function _event_code(x::Real)::Float64
    r = round(Float64(x))
    abs(x - r) <= 1e-4 * abs(x) && return r + 0.0
    return abs(x) < 1e-9 ? 0.0 : round(Float64(x); sigdigits = 6)
end

# event code as a marker value: "32", "0.5"
_code_str(x::Float64)::String =
    isinteger(x) && abs(x) < 2.0^53 ? string(Int64(x)) : string(x)

"""
    _code_events(x, label; v, rest, mask)

Events of a trigger channel `x`: periods of a constant value other than the resting level (or of the values `v`). Returns the start (samples from 0), the length (samples) and the code of each event.
"""
function _code_events(
    x::AbstractVector{<:Real},
    label::String;
    v::Union{Nothing, Real, Vector{<:Real}} = nothing,
    rest::Union{Nothing, Real} = nothing,
    mask::Union{Nothing, Integer} = nothing,
)::Tuple{Vector{Int64}, Vector{Int64}, Vector{Float64}}
    # amplitudes of the channel
    x = _event_code.(x)

    # the bits are selected before the events are detected: a change of another bit must not
    # split an event
    if !isnothing(mask)
        mask > 0 || throw(ArgumentError("mask must be > 0."))
        all(c -> isinteger(c) && abs(c) < 2.0^53, x) || throw(
            ArgumentError(
                "mask requires whole numbers, channel $label has other values.",
            ),
        )
        # negative codes (16-bit codes read as signed numbers): two's complement
        x = Float64.(Int64.(x) .& Int64(mask))
    end

    levels = sort(unique(x))
    length(levels) > 1 || throw(ArgumentError("Channel $label does not contain events."))

    # resting level: not an event
    rest_v = if !isnothing(rest)
        _event_code(rest)
    elseif 0.0 in levels
        0.0
    else
        levels[argmax([count(==(l), x) for l in levels])]
    end

    # a direct change between two codes (1 → 32) is the end of one event and the start of the
    # next one
    edges = findall(!iszero, diff(x))
    ev_start = [0; edges]
    ev_len = diff([ev_start; length(x)])
    ev_v = x[ev_start .+ 1]
    length(edges) > length(x) / 4 && throw(
        ArgumentError(
            "Channel $label is not an event channel: its value changes in $(length(edges)) of $(length(x)) samples; for analog channels use thr.",
        ),
    )
    sel = if isnothing(v)
        ev_v .!= rest_v
    else
        codes = _event_code.(v isa Real ? [v] : v)
        for c in codes
            c in levels ||
                throw(
                    ArgumentError("Channel $label does not contain value $(_code_str(c))."),
                )
        end
        in.(ev_v, Ref(codes))
    end
    any(sel) || throw(ArgumentError("Channel $label does not contain events."))
    ev_start, ev_len, ev_v = ev_start[sel], ev_len[sel], ev_v[sel]

    isnothing(v) && _info("Resting level of channel $label: $(_code_str(rest_v))")
    u = sort(unique(ev_v))
    _info(
        "$(length(ev_v)) events added as markers; amplitudes (events): " *
        join(
            ["$(_code_str(l)) ($(count(==(l), ev_v)))" for l in first(u, 20)], ", ",
        ) * (length(u) > 20 ? ", …" : ""),
    )

    return ev_start, ev_len, ev_v
end

"""
    _analog_events(x, label; fs, thr, rest, polarity, min_int, min_len)

Events of an analog channel `x`: periods in which the signal differs from the resting level (default: median) by more than `thr`; events closer than `min_int` (s) are merged, then events shorter than `min_len` (s) are removed. Returns the start (samples from 0) and the length (samples) of each event.
"""
function _analog_events(
    x::AbstractVector{<:Real},
    label::String;
    fs::Real,
    thr::Real,
    rest::Union{Nothing, Real} = nothing,
    polarity::Symbol = :both,
    min_int::Real = 0,
    min_len::Real = 0,
)::Tuple{Vector{Int64}, Vector{Int64}}
    _check_var(polarity, [:pos, :neg, :both], "polarity")
    (isfinite(thr) && thr > 0) || throw(ArgumentError("thr must be > 0."))
    (isfinite(min_int) && min_int >= 0) || throw(ArgumentError("min_int must be ≥ 0."))
    (isfinite(min_len) && min_len >= 0) || throw(ArgumentError("min_len must be ≥ 0."))

    rest_v = if isnothing(rest)
        ok = filter(!isnan, x)
        isempty(ok) && throw(ArgumentError("Channel $label does not contain events."))
        Statistics.median(ok)
    else
        rest
    end

    # samples beyond the threshold (missing samples, NaN: no event)
    on = if polarity === :pos
        x .- rest_v .> thr
    elseif polarity === :neg
        rest_v .- x .> thr
    else
        abs.(x .- rest_v) .> thr
    end

    # first sample of each event (from 0) and of the period after it
    d = diff([false; on; false])
    ev_start = findall(==(1), d) .- 1
    ev_end = findall(==(-1), d) .- 1

    # merge events separated by less than min_int
    if length(ev_start) > 1
        gap = ev_start[2:end] .- ev_end[1:(end - 1)] .>= round(Int64, min_int * fs)
        ev_start = ev_start[[true; gap]]
        ev_end = ev_end[[gap; true]]
    end

    ev_len = ev_end .- ev_start
    sel = ev_len .>= round(Int64, min_len * fs)
    any(sel) || throw(
        ArgumentError("Channel $label does not contain events for these settings."),
    )
    ev_start, ev_len = ev_start[sel], ev_len[sel]

    _info(
        "$(length(ev_start)) events added as markers; resting level of channel $label: $(round(rest_v; sigdigits = 4)), duration of the events: $(round(minimum(ev_len) / fs; digits = 3))–$(round(maximum(ev_len) / fs; digits = 3)) s",
    )

    return ev_start, ev_len
end
