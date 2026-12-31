export match_responses
export match_responses!

"""
    match_responses(obj; <keyword arguments>)

Return a copy of `obj` with the stimuli paired with the responses: the first response in a time window after each stimulus is found, its value, the response time and (optionally) its correctness are stored in the extra marker columns `response`, `response_time` (seconds) and `correct` of the stimulus. `epoch()` copies them to the epoch metadata (`obj.epochs`).

Stimuli without a response have `missing` in the columns `response` and `response_time`. The columns of the other markers are not changed, so that stimuli with different time windows can be paired in several calls.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must be continuous (1 epoch)
- `stim::Union{String, Vector{String}, Regex}`: value(s) of the markers of the stimuli: one value, a list of values or a regular expression (e.g. `r"^s"`)
- `resp::Union{String, Vector{String}, Regex}`: value(s) of the markers of all responses, also the incorrect ones
- `t::Tuple{Real, Real}`: time window of the responses in seconds after the stimulus (both limits are included)
- `correct::Union{Nothing, AbstractDict}=nothing`: correct responses: a dictionary of stimulus values and response values (one or a list), e.g. `Dict("s1" => "r1", "s2" => ["r1", "r2"])`; an empty list: no response is correct (e.g. no-go stimuli). A missing response to the other stimuli is incorrect; stimuli that are not in the dictionary have `missing` in the column `correct`
- `stim_type::String=""`: if not empty, only markers of this type are stimuli (e.g. `"stim"`)
- `resp_type::String=""`: if not empty, only markers of this type are responses

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# Notes

- Each response belongs to one stimulus: a response in the time windows of several stimuli belongs to the last of them (a warning shows the number of such responses). Stimuli paired in separate calls are not compared: give all stimuli that may share responses in one call.
- Later responses to the same stimulus are ignored.
- A response after a pause in the recording (marker of type `"boundary"`) does not belong to a stimulus before it.

# See also

`epoch()`, `add_markers()`, `edit_marker()`

# Examples

```julia
eeg = match_responses(eeg; stim = ["s1", "s2"], resp = ["r1", "r2"], t = (0.2, 1.5),
    correct = Dict("s1" => "r1", "s2" => "r2"))
e = epoch(eeg; marker_value = ["s1", "s2"], offset = 0.2, ep_len = 1)
# trials with a correct response within 600 ms
ep = findall(isequal(true), e.epochs.correct .& (e.epochs.response_time .<= 0.6))
```
"""
function match_responses(
    obj::NA.NEURO;
    stim::Union{String, Vector{String}, Regex},
    resp::Union{String, Vector{String}, Regex},
    t::Tuple{Real, Real},
    correct::Union{Nothing, AbstractDict} = nothing,
    stim_type::String = "",
    resp_type::String = "",
)::NA.NEURO
    obj_new = deepcopy(obj)
    match_responses!(obj_new; stim, resp, t, correct, stim_type, resp_type)

    return obj_new
end

"""
    match_responses!(obj; <keyword arguments>)

Pair the stimuli with the responses in-place: the first response in a time window after each stimulus is found, its value, the response time and (optionally) its correctness are stored in the extra marker columns `response`, `response_time` (seconds) and `correct` of the stimulus. `epoch()` copies them to the epoch metadata (`obj.epochs`).

Stimuli without a response have `missing` in the columns `response` and `response_time`. The columns of the other markers are not changed, so that stimuli with different time windows can be paired in several calls.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must be continuous (1 epoch); modified in-place
- `stim::Union{String, Vector{String}, Regex}`: value(s) of the markers of the stimuli: one value, a list of values or a regular expression (e.g. `r"^s"`)
- `resp::Union{String, Vector{String}, Regex}`: value(s) of the markers of all responses, also the incorrect ones
- `t::Tuple{Real, Real}`: time window of the responses in seconds after the stimulus (both limits are included)
- `correct::Union{Nothing, AbstractDict}=nothing`: correct responses: a dictionary of stimulus values and response values (one or a list), e.g. `Dict("s1" => "r1", "s2" => ["r1", "r2"])`; an empty list: no response is correct (e.g. no-go stimuli). A missing response to the other stimuli is incorrect; stimuli that are not in the dictionary have `missing` in the column `correct`
- `stim_type::String=""`: if not empty, only markers of this type are stimuli (e.g. `"stim"`)
- `resp_type::String=""`: if not empty, only markers of this type are responses

# Returns

- `Nothing`

# Notes

- Each response belongs to one stimulus: a response in the time windows of several stimuli belongs to the last of them (a warning shows the number of such responses). Stimuli paired in separate calls are not compared: give all stimuli that may share responses in one call.
- Later responses to the same stimulus are ignored.
- A response after a pause in the recording (marker of type `"boundary"`) does not belong to a stimulus before it.

# See also

`epoch()`, `add_markers()`, `edit_marker()`

# Examples

```julia
match_responses!(eeg; stim = ["s1", "s2"], resp = ["r1", "r2"], t = (0.2, 1.5),
    correct = Dict("s1" => "r1", "s2" => "r2"))
e = epoch(eeg; marker_value = ["s1", "s2"], offset = 0.2, ep_len = 1)
# trials with a correct response within 600 ms
ep = findall(isequal(true), e.epochs.correct .& (e.epochs.response_time .<= 0.6))
```
"""
function match_responses!(
    obj::NA.NEURO;
    stim::Union{String, Vector{String}, Regex},
    resp::Union{String, Vector{String}, Regex},
    t::Tuple{Real, Real},
    correct::Union{Nothing, AbstractDict} = nothing,
    stim_type::String = "",
    resp_type::String = "",
)::Nothing
    # validate
    nepochs(obj) == 1 ||
        throw(ArgumentError("match_responses() must be applied to continuous object."))
    _has_markers(obj) || throw(ArgumentError("OBJ does not contain markers."))
    0 <= t[1] < t[2] || throw(ArgumentError("t must be (t1, t2), 0 ≤ t1 < t2."))
    for (v, n) in ((stim, "stim"), (resp, "resp"))
        v isa Union{String, Vector} && isempty(v) &&
            throw(ArgumentError("$n must not be empty."))
    end

    m = obj.markers
    signal = .!in(("BAD", "boundary")).(m[!, :type])
    is_stim = _marker_select(m, stim, stim_type) .& signal
    is_resp = _marker_select(m, resp, resp_type) .& signal
    any(is_stim) || throw(ArgumentError("No markers of stimuli found."))
    any(is_stim .& is_resp) &&
        throw(ArgumentError("The same marker cannot be a stimulus and a response."))
    any(is_resp) || _warn("No markers of responses found.")

    rows = findall(is_stim)
    r, n_multi = _match_responses(m, rows, findall(is_resp), t)
    n_multi > 0 && _warn(
        "$n_multi response(s) in the time windows of several stimuli belong to the last of them.",
    )

    value = string.(m[!, :value])
    found = r .> 0
    # (without the rounding error of the difference)
    rt = Union{Missing, Float64}[
        f ? round(m[k, :start] - m[i, :start]; digits = 9) : missing for
        (i, k, f) in zip(rows, r, found)
    ]
    _marker_col!(
        m, "response", rows,
        Union{Missing, String}[f ? value[k] : missing for (k, f) in zip(r, found)],
    )
    _marker_col!(m, "response_time", rows, rt)

    msg = "$(length(rows)) stimuli: $(count(found)) with a response"
    any(found) &&
        (msg *= " (median response time: $(round(median(skipmissing(rt)); digits = 3)) s)")
    if !isnothing(correct)
        d = Dict(
            string(k) =>
                v isa AbstractString ? [string(v)] : String[string(x) for x in v]
            for (k, v) in correct
        )
        miss = setdiff(value[rows], keys(d))
        isempty(miss) ||
            _warn("No correct response given for: $(join(sort(miss), ", ")).")
        ok = Union{Missing, Bool}[
            !haskey(d, value[i]) ? missing :
            f ? value[k] in d[value[i]] : isempty(d[value[i]]) for
            (i, k, f) in zip(rows, r, found)
        ]
        _marker_col!(m, "correct", rows, ok)
        msg *= ", $(count(isequal(true), ok)) correct, $(count(isequal(false), ok)) incorrect"
    end
    _info(msg)

    _history!(
        obj, "match_responses", (; stim, resp, t, correct, stim_type, resp_type),
    )

    return nothing
end

"""
    _match_responses(markers, stim, resp, t)

Pair the markers of the stimuli (rows `stim`) with the first response (rows `resp`) in the time window `t` (seconds after the stimulus). Each response belongs to the last stimulus whose window contains it; pauses (markers of type `"boundary"`) separate stimuli and responses.

# Returns

- `Tuple{Vector{Int64}, Int64}`: row of the response of each stimulus (0: no response) and the number of responses in the time windows of several stimuli
"""
function _match_responses(
    markers::DataFrame,
    stim::Vector{Int64},
    resp::Vector{Int64},
    t::Tuple{Real, Real},
)::Tuple{Vector{Int64}, Int64}
    start = Float64.(markers[!, :start])
    # tolerance: rounding errors of the times (much less than one sample)
    tol = 1e-6
    ord = sortperm(start[stim])
    t_stim = start[stim][ord]
    pauses = sort(start[markers[!, :type] .== "boundary"])

    out = zeros(Int64, length(stim))
    n_multi = 0
    for k in sort(resp; by = k -> start[k])
        # stimuli whose windows contain the response, after the last pause before it
        i_pause = searchsortedlast(pauses, start[k] + tol)
        t0 = i_pause == 0 ? -Inf : pauses[i_pause] - tol
        i1 = searchsortedfirst(t_stim, max(start[k] - t[2] - tol, t0))
        i2 = searchsortedlast(t_stim, start[k] - t[1] + tol)
        i1 <= i2 || continue
        i1 < i2 && (n_multi += 1)
        i = ord[i2]
        # (the first response)
        out[i] == 0 && (out[i] = k)
    end

    return (out, n_multi)
end

"""
    _marker_col!(markers, name, rows, x)

Set the values of the extra marker column `name` in the rows `rows`; the other rows keep their values (`missing` in a new column).
"""
function _marker_col!(
    markers::DataFrame,
    name::String,
    rows::Vector{Int64},
    x::AbstractVector,
)::Nothing
    old =
        name in names(markers) ? markers[!, name] : fill(missing, DataFrames.nrow(markers))
    y = Vector{Union{Missing, eltype(old), eltype(x)}}(old)
    y[rows] = x
    markers[!, name] = y
    return nothing
end
