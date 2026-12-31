export bin
export assign_bins
export assign_bins!
export bin_table

"""
    bin(name, event; <keyword arguments>)

Create a rule that assigns events (markers) to a bin, i.e. an experimental condition, by the events before and after them and by the values of the marker columns. The rules are applied by `assign_bins()`.

# Arguments

- `name::String`: name of the bin; it must not contain `";"`
- `event::Union{String, Vector{String}, Regex}`: the event at time 0: marker value, list of values (any of them) or regular expression
- `prev=nothing`: events that must occur before it
- `next=nothing`: events that must occur after it
- `not_prev=nothing`: events that must not occur before it
- `not_next=nothing`: events that must not occur after it
- `cols::NamedTuple=(;)`: conditions for the marker columns of the event, all of them must be true: a value, a list of values (any of them), a regular expression, a range of numbers `(min, max)` (both limits are included) or `missing` (no value); e.g. `(; correct = true, response_time = (0.2, 0.8))` with the columns added by `match_responses()`

`prev`, `next`, `not_prev` and `not_next` are:

- an event, given as `event`: the event next to the event at time 0, e.g. `prev = "s1"`
- an event with a time window: any event in the window, e.g. `next = "r1" => (0.2, 1)`: from 0.2 to 1 s after the event at time 0; `prev = "s1" => (0, 2)`: up to 2 s before it (both limits are included)
- a tuple of them: a sequence of events in the order of time, e.g. `prev = ("s1", "s1")`; all windows are relative to the event at time 0, an event without a window must be next to its neighbour in the sequence, without other events between them

# Returns

- `NeuroAnalyzer.BIN`

# See also

`assign_bins()`, `match_responses()`, `bin_table()`

# Examples

```julia
# target after a standard stimulus
b1 = bin("target after standard", "target"; prev = "standard")
# target after at least two standard stimuli, correct response within 1 s
b2 = bin("target, correct", "target"; prev = ("standard", "standard"), next = "r1" => (0.2, 1))
# no response within 1.5 s
b3 = bin("standard, no response", "standard"; not_next = r"^r" => (0, 1.5))
# columns of the markers
b4 = bin("target, fast", "target"; cols = (; correct = true, response_time = (0.2, 0.5)))
```
"""
function bin(
    name::String,
    event::Union{String, Vector{String}, Regex};
    prev = nothing,
    next = nothing,
    not_prev = nothing,
    not_next = nothing,
    cols::NamedTuple = (;),
)::NA.BIN
    # validate
    isempty(strip(name)) && throw(ArgumentError("name must not be empty."))
    occursin(";", name) && throw(ArgumentError("name must not contain \";\"."))
    for (k, c) in pairs(cols)
        k in (:channel, :bins) &&
            throw(ArgumentError("cols cannot contain the column $k."))
        c isa Tuple && !(c isa Tuple{Real, Real} && c[1] <= c[2]) &&
            throw(ArgumentError("cols: the range of $k must be (min, max), min ≤ max."))
        c isa AbstractVector && isempty(c) &&
            throw(ArgumentError("cols: the list of values of $k must not be empty."))
    end

    return NA.BIN(
        name,
        _bin_event(event, "event"),
        _bin_seq(prev, "prev"),
        _bin_seq(next, "next"),
        _bin_seq(not_prev, "not_prev"),
        _bin_seq(not_next, "not_next"),
        cols,
    )
end

"""
    assign_bins(obj, bins; <keyword arguments>)

Return a copy of `obj` with the events (markers) assigned to bins by the rules created with `bin()`. An event can be in several bins or in none.

The names of the bins of each marker are stored in its column `bins`, separated by `";"`; previously assigned bins are replaced. `epoch()` with the argument `bins` creates the epochs of these events, and the bins can be used as conditions (`condition`) in `get_epochs()`, `average_epochs()` and in the studies.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must be continuous (1 epoch)
- `bins::Union{NeuroAnalyzer.BIN, Vector{NeuroAnalyzer.BIN}}`: rule(s)
- `marker_type::Union{String, Vector{String}}=""`: if not empty, only markers of these types are events (e.g. `["stim", "resp"]`); other markers are ignored, also as the neighbouring events

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# Notes

- Bad segments (markers of type `"BAD"`) are not events.
- Events before and after a pause in the recording (marker of type `"boundary"`) are never in the same sequence: `prev` and `next` are not found across a pause, nor are `not_prev` and `not_next`.
- An event with several responses: `next = "r1" => (0.2, 1)` is also true if a wrong key was pressed before `"r1"`; to use the first response only, see `match_responses()`.
- The results are the same as those of BINLISTER (ERPLAB), except for sequences of several events with time windows: here the events must occur in the given order, BINLISTER does not check it.

# See also

`bin()`, `match_responses()`, `epoch()`, `bin_table()`

# Examples

```julia
b = [
    bin("target after standard", "target"; prev = "standard"),
    bin("target, correct", "target"; cols = (; correct = true)),
]
eeg = assign_bins(eeg, b)
e = epoch(eeg; bins = :all, offset = 0.2, ep_len = 1)
a = average_epochs(e; condition = "target, correct")
```
"""
function assign_bins(
    obj::NA.NEURO,
    bins::Union{NA.BIN, Vector{NA.BIN}};
    marker_type::Union{String, Vector{String}} = "",
)::NA.NEURO
    obj_new = deepcopy(obj)
    assign_bins!(obj_new, bins; marker_type = marker_type)

    return obj_new
end

"""
    assign_bins!(obj, bins; <keyword arguments>)

Assign the events (markers) to bins in-place by the rules created with `bin()`. An event can be in several bins or in none.

The names of the bins of each marker are stored in its column `bins`, separated by `";"`; previously assigned bins are replaced. `epoch()` with the argument `bins` creates the epochs of these events, and the bins can be used as conditions (`condition`) in `get_epochs()`, `average_epochs()` and in the studies.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must be continuous (1 epoch); modified in-place
- `bins::Union{NeuroAnalyzer.BIN, Vector{NeuroAnalyzer.BIN}}`: rule(s)
- `marker_type::Union{String, Vector{String}}=""`: if not empty, only markers of these types are events (e.g. `["stim", "resp"]`); other markers are ignored, also as the neighbouring events

# Returns

- `Nothing`

# Notes

- Bad segments (markers of type `"BAD"`) are not events.
- Events before and after a pause in the recording (marker of type `"boundary"`) are never in the same sequence: `prev` and `next` are not found across a pause, nor are `not_prev` and `not_next`.
- An event with several responses: `next = "r1" => (0.2, 1)` is also true if a wrong key was pressed before `"r1"`; to use the first response only, see `match_responses()`.
- The results are the same as those of BINLISTER (ERPLAB), except for sequences of several events with time windows: here the events must occur in the given order, BINLISTER does not check it.

# See also

`bin()`, `match_responses()`, `epoch()`, `bin_table()`

# Examples

```julia
b = [
    bin("target after standard", "target"; prev = "standard"),
    bin("target, correct", "target"; cols = (; correct = true)),
]
assign_bins!(eeg, b)
e = epoch(eeg; bins = :all, offset = 0.2, ep_len = 1)
a = average_epochs(e; condition = "target, correct")
```
"""
function assign_bins!(
    obj::NA.NEURO,
    bins::Union{NA.BIN, Vector{NA.BIN}};
    marker_type::Union{String, Vector{String}} = "",
)::Nothing
    # validate
    nepochs(obj) == 1 ||
        throw(ArgumentError("assign_bins() must be applied to continuous object."))
    _has_markers(obj) || throw(ArgumentError("OBJ does not contain markers."))
    b = bins isa Vector ? bins : [bins]
    isempty(b) && throw(ArgumentError("No bins given."))
    allunique(x.name for x in b) ||
        throw(ArgumentError("The names of the bins must be different."))
    for x in b, k in keys(x.cols)
        string(k) in names(obj.markers) || throw(
            ArgumentError(
                "Bin $(repr(x.name)): marker column $k does not exist; available: $(join(names(obj.markers), ", ")).",
            ),
        )
    end

    types = marker_type isa Vector ? marker_type : String[marker_type]
    rows = _bin_events(obj.markers, b, filter(!isempty, types))
    x = [String[] for _ = 1:DataFrames.nrow(obj.markers)]
    for (k, r) in enumerate(rows), i in r
        push!(x[i], b[k].name)
    end
    _check_bin_names(string.(obj.markers[!, :value]), x)
    obj.markers[!, :bins] = join.(x, ";")

    for (k, r) in enumerate(rows)
        isempty(r) ? _warn("Bin $(repr(b[k].name)): no events") :
        _info("Bin $(repr(b[k].name)): $(length(r)) event$(_pl(length(r)))")
    end

    _history!(obj, "assign_bins", (; marker_type); args = (bins,))

    return nothing
end

"""
    bin_table(obj)

Numbers of events or epochs in the bins assigned by `assign_bins()`. Bins without events are not listed.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object

# Returns

- `DataFrame`: one row per bin, columns:
    - `bin::String`: name of the bin
    - `events::Int64`: number of events (continuous signal), or
    - `epochs::Int64`, `rejected::Int64`: numbers of the epochs that are not rejected and of the rejected ones (epoched signal, without the average)
    - `response_time::Float64`: median response time in seconds (`NaN`: no responses), if the table has this column (see `match_responses()`), without the rejected epochs

# See also

`assign_bins()`, `epoch()`, `epoch_conditions()`
"""
function bin_table(obj::NA.NEURO)::DataFrame
    ep = nepochs(obj) > 1 || "bins" in names(obj.epochs)
    tbl = ep ? _epochs_table(obj) : obj.markers
    _is_avg(obj) && (tbl = tbl[2:end, :])
    "bins" in names(tbl) ||
        throw(ArgumentError("OBJ has no bins, see assign_bins()."))

    bins = _bin_names(tbl)
    sel = [in.(b, _bins(tbl)) for b in bins]
    ok = ep ? .!Vector{Bool}(tbl[!, :reject]) : trues(DataFrames.nrow(tbl))
    df = DataFrame(:bin => bins)
    if ep
        df[!, :epochs] = Int64[count(s .& ok) for s in sel]
        df[!, :rejected] = Int64[count(s .& .!ok) for s in sel]
    else
        df[!, :events] = Int64[count(s) for s in sel]
    end
    if "response_time" in names(tbl) &&
       nonmissingtype(eltype(tbl[!, :response_time])) <: Real
        rt = [collect(skipmissing(tbl[s .& ok, :response_time])) for s in sel]
        df[!, :response_time] = Float64[isempty(x) ? NaN : median(x) for x in rt]
    end
    return df
end
