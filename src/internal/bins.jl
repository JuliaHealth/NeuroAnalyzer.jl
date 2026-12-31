# ------------------------------------------------------------------------------
# bins: names of the bins of an event or epoch are stored in the optional column `bins` of
# obj.markers and obj.epochs, separated by ";" (no bins: "" or missing)
# ------------------------------------------------------------------------------

_bins_split(x)::Vector{String} =
    ismissing(x) || isempty(string(x)) ? String[] : String.(split(string(x), ";"))

# names of the bins of each row of the marker or epoch table
_bins(df::DataFrame)::Vector{Vector{String}} =
    "bins" in names(df) ? _bins_split.(df[!, "bins"]) :
    [String[] for _ = 1:DataFrames.nrow(df)]

# names of all bins, in the order of their first rows
_bin_names(df::DataFrame)::Vector{String} =
    unique(reduce(vcat, _bins(df); init = String[]))

# does the text match the value, one of the values or the regular expression?
_bin_match(x::String, e::Union{String, Vector{String}, Regex})::Bool =
    e isa Regex ? occursin(e, x) : e isa Vector ? x in e : x == e

# epochs (rows of the epoch table) of the condition(s): condition label or bin
function _in_condition(
    tbl::DataFrame,
    condition::Union{String, Vector{String}, Regex},
)::BitVector
    return BitVector(
        _bin_match(string(c), condition) || any(x -> _bin_match(x, condition), b) for
        (c, b) in zip(tbl[!, :condition], _bins(tbl))
    )
end

# conditions of the epochs: the bins or, without bins, the condition labels ("": no condition)
function _conditions(tbl::DataFrame)::Vector{String}
    b = _bin_names(tbl)
    return isempty(b) ? unique(string.(tbl[!, :condition])) : b
end

"""
    _check_bin_names(label, bins)

Throw `ArgumentError` if a bin has the name of a condition label (or marker value) but contains other events: `condition` would select both.
"""
function _check_bin_names(label::Vector{String}, bins::Vector{Vector{String}})::Nothing
    for b in intersect(unique(label), reduce(vcat, bins; init = String[]))
        (label .== b) == in.(b, bins) || throw(
            ArgumentError(
                "$(repr(b)) is the name of a bin and of a condition (or marker value) with other events; rename the bin.",
            ),
        )
    end
    return nothing
end

# steps of a rule from the arguments of bin(): event, event => window or a tuple of them
_bin_seq(x, arg::String)::_BIN_SEQ =
    isnothing(x) ? _BIN_SEQ() :
    x isa Tuple ? _BIN_SEQ([_bin_step(y, arg) for y in x]) : _BIN_SEQ([_bin_step(x, arg)])

function _bin_step(x, arg::String)
    x isa Pair || return (_bin_event(x, arg), nothing)
    w = x.second
    w isa Tuple{Real, Real} && 0 <= w[1] < w[2] || throw(
        ArgumentError(
            "$arg: the time window must be (t1, t2) in seconds from the event, 0 ≤ t1 < t2; got $(repr(w)).",
        ),
    )
    return (_bin_event(x.first, arg), Float64.(w))
end

function _bin_event(x, arg::String)::_BIN_EVENT
    x isa Regex && return x
    x isa AbstractString && !isempty(x) && return String(x)
    x isa AbstractVector{<:AbstractString} && !isempty(x) && return String.(x)
    throw(
        ArgumentError(
            "$arg: an event must be a marker value, a list of values or a regular expression; got $(repr(x)).",
        ),
    )
end

# the same as Julia code (used in the history)
function _bin_code(s::_BIN_SEQ)::String
    f(x) = isnothing(x[2]) ? repr(x[1]) : "$(repr(x[1])) => $(repr(x[2]))"
    return length(s) == 1 ? f(s[1]) : "($(join(f.(s), ", ")))"
end

Base.show(io::IO, b::NA.BIN) = begin
    kw = [
        "$k = $(_bin_code(getfield(b, k)))" for
        k in (:prev, :next, :not_prev, :not_next) if !isempty(getfield(b, k))
    ]
    isempty(b.cols) || push!(kw, "cols = $(repr(b.cols))")
    print(
        io, "bin($(repr(b.name)), $(repr(b.event))",
        isempty(kw) ? "" : "; " * join(kw, ", "), ")",
    )
end

"""
    _bin_find(value, t, part, i, steps, d; <keyword arguments>)

Do the events `steps` occur one after another before (`d = -1`) or after (`d = 1`) the event `i`? The steps are given from the event outwards. A step without a time window must be the next event, a step with a time window (distance from the event `i`) can be any later event in the window.

# Arguments

- `value::Vector{String}`: values of the events in the order of time
- `t::Vector{Float64}`: their times (s)
- `part::Vector{Int64}`: part of the recording (between the pauses) of each event
- `i::Int64`: event at time 0
- `steps::_BIN_SEQ`: events to find
- `d::Int64`: direction
- `j::Int64=i`: event found in the previous step
- `k::Int64=1`: step

# Returns

- `Bool`
"""
function _bin_find(
    value::Vector{String},
    t::Vector{Float64},
    part::Vector{Int64},
    i::Int64,
    steps::_BIN_SEQ,
    d::Int64;
    j::Int64 = i,
    k::Int64 = 1,
)::Bool
    k > length(steps) && return true
    event, w = steps[k]
    # tolerance: rounding errors of the times (much less than one sample)
    tol = 1e-6
    j += d
    while 1 <= j <= length(value) && part[j] == part[i]
        dt = d * (t[j] - t[i])
        !isnothing(w) && dt > w[2] + tol && return false
        if _bin_match(value[j], event) && (isnothing(w) || dt >= w[1] - tol) &&
           _bin_find(value, t, part, i, steps, d; j = j, k = k + 1)
            return true
        end
        isnothing(w) && return false
        j += d
    end
    return false
end

# does the value `x` of a marker column fulfil the condition `c` of a bin?
function _bin_col(x, c)::Bool
    c isa AbstractVector && return any(y -> _bin_col(x, y), c)
    ismissing(c) && return ismissing(x)
    ismissing(x) && return false
    c isa Regex && return occursin(c, string(x))
    c isa Tuple && return x isa Real && c[1] <= x <= c[2]
    c isa AbstractString && return string(x) == c
    return isequal(x, c)
end

"""
    _bin_events(markers, bins, marker_type)

Events (rows of `markers`) of each bin.

# Returns

- `Vector{Vector{Int64}}`
"""
function _bin_events(
    markers::DataFrame,
    bins::Vector{NA.BIN},
    marker_type::Vector{String},
)::Vector{Vector{Int64}}
    type = string.(markers[!, :type])
    start = Float64.(markers[!, :start])
    # events in the order of time, without bad segments and pauses
    ok = .!in(("BAD", "boundary")).(type)
    isempty(marker_type) || (ok .&= in(marker_type).(type))
    rows = findall(ok)
    rows = rows[sortperm(start[rows])]
    t = start[rows]
    value = string.(markers[rows, :value])
    pauses = sort(start[type .== "boundary"])
    part = Int64[searchsortedlast(pauses, x + 1e-6) for x in t]

    return map(bins) do b
        x = Base.filter(eachindex(rows)) do i
            return _bin_match(value[i], b.event) &&
                   all(_bin_col(markers[rows[i], k], c) for (k, c) in pairs(b.cols)) &&
                   _bin_find(value, t, part, i, reverse(b.prev), -1) &&
                   _bin_find(value, t, part, i, b.next, 1) &&
                   (
                       isempty(b.not_prev) ||
                       !_bin_find(value, t, part, i, reverse(b.not_prev), -1)
                   ) &&
                   (isempty(b.not_next) || !_bin_find(value, t, part, i, b.not_next, 1))
        end
        return rows[x]
    end
end
