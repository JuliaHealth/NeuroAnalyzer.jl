export import_bins

"""
    import_bins(file_name; <keyword arguments>)

Import the rules of bins from a bin descriptor file of ERPLAB (`.txt`, used by its BINLISTER). The rules can be applied with `assign_bins()`.

Each bin has three lines: its number, description and rule:

```
bin 1
target after standard, response within 1 s
{11}.{21}{t<200-1000>9}
```

Supported parts of the rules: sequences of events before and after the event at time 0 (the first one after the dot), lists (`{11;12}`) and ranges (`{11-15}`) of event codes, all events (`{*}`), negation (`{~11}`), time windows in milliseconds, for all events in the braces (`{t<200-1000>8;9}`) and comments (lines beginning with `#`). Reaction times (`:rt<"name">`) are ignored, use `match_responses()`; "no artifact flags" (`:f<0>`) is ignored as well, use `epoch_reject()`.

# Arguments

- `file_name::String`: name of the bin descriptor file
- `prefix::Union{Nothing, String}=nothing`: text before the event code in the marker values, e.g. `"S"`: the code 21 is the marker value `"S21"`, `"S 21"` or `"S021"`, but not `"R 21"`; `nothing`: any text without digits (e.g. `"21"`, `"S 21"` and `"R 21"`, as in ERPLAB)

# Returns

- `Vector{NeuroAnalyzer.BIN}`

# Notes

- The names of the bins are their descriptions, `";"` in them is replaced by `","`. If a description is missing, the name is `"bin 1"` etc.; if it is used by several bins, the number of the bin is added to it.
- Not supported (error): other flags of the events (`:f<…>`, `:w<…>`; use the marker columns, see `cols` of `bin()`), lists with both negated and other events, several negated events on one side of the event at time 0, if any of them has a time window.

# See also

`bin()`, `assign_bins()`, `match_responses()`, `epoch_reject()`

# Examples

```julia
b = import_bins("bins.txt")
assign_bins!(eeg, b)
e = epoch(eeg; bins = :all, offset = 0.2, ep_len = 1)
```
"""
function import_bins(
    file_name::String;
    prefix::Union{Nothing, String} = nothing,
)::Vector{NA.BIN}
    isfile(file_name) ||
        throw(ArgumentError("File $file_name cannot be loaded."))

    bins = NA.BIN[]
    names = String[]
    # number and description of the current bin
    n = 0
    name = ""
    rule = true
    rt = false
    fl = false
    for (k, l) in enumerate(eachline(file_name))
        l = strip(replace(l, '\ufeff' => ""))
        (isempty(l) || startswith(l, "#")) && continue
        m = match(r"^bin\s*(\d+)$"i, l)
        if !isnothing(m)
            rule || throw(ArgumentError("$file_name, line $k: bin $n has no rule."))
            n, name, rule = parse(Int64, m[1]), "", false
        elseif !rule && occursin(r"^[^{]*\{[^{}]*\}", l) &&
               occursin(".{", replace(l, " " => ""))
            rt |= occursin(r":rt<"i, l)
            # no artifact flags: the epochs with artifacts are rejected later
            fl |= occursin(r":fa?<0>"i, l)
            isempty(name) && (name = "bin $n")
            name in names && (name = "$name (bin $n)")
            push!(names, name)
            push!(
                bins,
                try
                    _bdf_rule(name, String(l), prefix)
                catch e
                    e isa ArgumentError || rethrow()
                    throw(ArgumentError("$file_name, line $k (bin $n): $(e.msg)"))
                end,
            )
            rule = true
        elseif !rule
            name = replace(String(l), ";" => ",", r"\s+" => " ")
        else
            throw(
                ArgumentError(
                    "$file_name, line $k: \"bin <number>\" expected; is it a bin descriptor file of ERPLAB?",
                ),
            )
        end
    end
    rule || throw(ArgumentError("$file_name: bin $n has no rule."))
    isempty(bins) && throw(ArgumentError("$file_name contains no bins."))
    fl && _warn(
        "Artifact flags of the events (:f<0>) are ignored; reject the epochs with artifacts, see epoch_reject()",
    )
    rt && _info("Reaction times (:rt) are ignored, use match_responses()")
    _info("Imported: $(length(bins)) bin$(_pl(length(bins)))")

    return bins
end

# rule of a bin descriptor file, e.g. {11}.{21}{t<200-1000>9}
function _bdf_rule(name::String, rule::String, prefix::Union{Nothing, String})::NA.BIN
    s = replace(rule, r":rt<\"[^\"]*\">"i => "", r":fa?<0>"i => "", r"\s" => "")
    m = match(r"^((?:\{[^{}]*\})*)\.(\{[^{}]*\})((?:\{[^{}]*\})*)$", s)
    isnothing(m) && throw(ArgumentError("the rule $rule is not valid."))
    seq(x) = [_bdf_events(String(b[1]), prefix) for b in eachmatch(r"\{([^{}]*)\}", x)]

    home = only(seq(m[2]))
    isnothing(home.t) ||
        throw(ArgumentError("the event at time 0 cannot have a time window."))

    # negated events: not_prev or not_next if they have a time window or are next to the event at
    # time 0 and all other events have time windows; others: an event other than the given ones
    sides = map(((seq(m[1]), true), (seq(m[3]), false))) do (steps, before)
        adjacent = before ? lastindex(steps) : 1
        neg = findall(x -> x.neg && !isnothing(x.t), steps)
        if !isempty(steps) && steps[adjacent].neg && isnothing(steps[adjacent].t) &&
           all(x -> !isnothing(x.t), steps[setdiff(eachindex(steps), adjacent)])
            push!(neg, adjacent)
        end
        length(neg) > 1 && throw(
            ArgumentError(
                "several negated events, some of them with time windows, are not supported.",
            ),
        )
        step(x, e) = isnothing(x.t) ? e : e => x.t
        yes = [
            step(x, x.neg ? x.other : x.event) for
            x in steps[setdiff(eachindex(steps), neg)]
        ]
        not = [step(x, x.event) for x in steps[neg]]
        return (isempty(yes) ? nothing : Tuple(yes), isempty(not) ? nothing : only(not))
    end

    return bin(
        name, home.neg ? home.other : home.event;
        prev = sides[1][1], not_prev = sides[1][2],
        next = sides[2][1], not_next = sides[2][2],
    )
end

# events in one pair of braces: codes, ranges, * or negated ones, with the same time window
function _bdf_events(s::String, prefix::Union{Nothing, String})::NamedTuple
    codes = Int64[]
    neg, t = Bool[], nothing
    any_event = false
    for (k, x) in enumerate(split(s, r"[;,]"; keepempty = false))
        occursin(r":[fw][ab]?<"i, x) &&
            throw(ArgumentError("flags of events ({$s}) are not supported."))
        m = match(r"^(?:t<(\d+)-(\d+)>)?(~?)(?:(\*)|(\d+)(?:-(\d+))?)$"i, x)
        isnothing(m) && throw(ArgumentError("the events {$s} are not valid."))
        # the time window is written once, before the first event, and applies to the whole list
        if !isnothing(m[1])
            k == 1 || throw(
                ArgumentError(
                    "{$s}: the time window must be given once, before the first event.",
                ),
            )
            t = (parse(Int64, m[1]), parse(Int64, m[2])) ./ 1000
        end
        push!(neg, m[3] == "~")
        if m[4] == "*"
            any_event = true
        else
            c1 = parse(Int64, m[5])
            c2 = isnothing(m[6]) ? c1 : parse(Int64, m[6])
            c1 <= c2 || throw(ArgumentError("the range of events $c1-$c2 is not valid."))
            append!(codes, c1:c2)
        end
    end
    isempty(neg) && throw(ArgumentError("no events in {$s}."))
    allequal(neg) || throw(
        ArgumentError("negated and other events in one list ({$s}) are not supported."),
    )
    any_event && neg[1] && throw(ArgumentError("{$s}: no event fulfils this rule."))

    # marker values with these codes and any other marker values
    list = join(sort(unique(codes)), "|")
    p = isnothing(prefix) ? "\\D*0*" : replace(prefix, r"([^\w\s])" => s"\\\1") * "[ 0]*"
    event = any_event ? r"" : Regex("^$p(?:$list)\$")
    return (; event, other = Regex("^(?!$p(?:$list)\$)"), neg = neg[1], t)
end
