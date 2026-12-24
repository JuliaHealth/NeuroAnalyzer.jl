# experiment files of NeuroTester (see test_load()): reading, validation, plan of the trials and
# their presentation

# version of the file format
const _TEST_FORMAT = 1
# outcomes of a response, for feedback
const _TEST_OUTCOMES = ("correct", "incorrect", "missed")
# columns of the table of trials added to those of the conditions
const _TEST_COLUMNS = ("block", "trial", "step", "onset", "response", "rt", "correct")
# fields of the experiment file
const _TEST_FIELDS = (
    top        = ("format", "experiment", "window", "stimuli", "trials", "blocks"),
    experiment = ("name", "version", "author", "description", "seed"),
    window     = ("background", "units"),
    text       = ("type", "text", "size", "color", "position"),
    image      = ("type", "file", "size", "position"),
    step       = (
    "name", "show", "duration", "frames", "keys", "correct", "end_on_response",
    "response_until", "feedback"
    ),
    block      = ("name", "trials", "conditions", "repeat", "order", "max_repeat"),
    screen     = ("name", "show", "duration", "frames", "keys", "end_on_response"),
)

# stimulus on the screen: resolved fields and the plot, created when the window is open
mutable struct _TestStimulus
    fields::Dict{String, Any}
    plot::Union{Nothing, GLMakie.AbstractPlot}
end

# step of a trial, with the values of the condition
struct _TestStep
    name::String
    stimuli::Vector{_TestStimulus}
    duration::Float64                   # seconds, Inf: until the response; NaN: `frames` is used
    frames::Int64
    keys::Vector{String}                # empty: no response is collected
    correct::Union{Missing, String}     # correct key; "": no response is correct
    end_on_response::Bool
    until::Int64                        # last step in which the response is accepted
    feedback::Dict{String, Vector{_TestStimulus}}
end

# trial of the plan
struct _TestTrial
    block::Int64                        # index of the block
    name::String                        # name of the block
    trial::Int64                        # number of the trial in the block; 0: single screen
    row::Dict{String, Any}              # condition
    steps::Vector{_TestStep}
end

_test_error(where::String, msg::String) = throw(ArgumentError("$where: $msg"))

# tables of TOML and JSON as Dict{String, Any}
_test_plain(x::AbstractDict)::Dict{String, Any} =
    Dict{String, Any}(string(k) => _test_plain(v) for (k, v) in x)
_test_plain(x::AbstractVector)::Vector{Any} = Any[_test_plain(v) for v in x]
_test_plain(x) = x

# read a TOML or JSON file
function _test_read(file_name::String)::Dict{String, Any}
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    ext = lowercase(splitext(file_name)[2])
    ext in (".toml", ".json") ||
        throw(ArgumentError("$file_name is not a TOML or JSON file."))
    d = try
        ext == ".toml" ? TOML.parsefile(file_name) : JSON.parsefile(file_name)
    catch err
        throw(ArgumentError("File $file_name cannot be parsed: $(sprint(showerror, err))"))
    end
    d isa AbstractDict || throw(ArgumentError("$file_name is not an experiment file."))
    return _test_plain(d)
end

# --- types of the fields ---

function _test_table(d::Dict{String, Any}, key::String, where::String)::Dict{String, Any}
    v = get(d, key, Dict{String, Any}())
    v isa Dict{String, Any} || _test_error(where, "\"$key\" must be a table.")
    return v
end

# misspelled fields must not be silently ignored
function _test_check_fields(d::Dict{String, Any}, allowed, where::String)::Nothing
    for k in sort!(collect(keys(d)))
        k == "trigger" &&
            _test_error(where, "triggers are not available yet; remove \"trigger\".")
        k in allowed ||
            _test_error(where, "unknown field \"$k\" (available: $(join(allowed, ", "))).")
    end
    return nothing
end

function _test_string(d::Dict{String, Any}, key::String, where::String, default = nothing)
    v = get(d, key, default)
    isnothing(v) && _test_error(where, "\"$key\" is missing.")
    v isa AbstractString || _test_error(where, "\"$key\" must be a string.")
    return String(v)
end

function _test_bool(d::Dict{String, Any}, key::String, where::String, default::Bool)::Bool
    v = get(d, key, default)
    v isa Bool || _test_error(where, "\"$key\" must be true or false.")
    return v
end

_test_isnum(v)::Bool = v isa Real && !(v isa Bool) && isfinite(v)

# a string or an array of strings
function _test_strings(v, key::String, where::String)::Vector{String}
    v isa AbstractString && return [String(v)]
    v isa AbstractVector && all(x -> x isa AbstractString, v) ||
        _test_error(where, "\"$key\" must be a string or an array of strings.")
    return String[String(x) for x in v]
end

# --- references to the columns of the conditions: "$column" ---

function _test_ref(v)::Union{Nothing, String}
    v isa AbstractString || return nothing
    m = match(r"^\$([\p{L}_][\p{L}\p{N}_]*)$", v)
    return isnothing(m) ? nothing : String(m.captures[1])
end

# replace the references by the values of the condition `row`
function _test_resolve(v, row::Dict{String, Any}, where::String)
    if v isa AbstractVector
        return Any[_test_resolve(x, row, where) for x in v]
    elseif v isa AbstractDict
        return Dict{String, Any}(k => _test_resolve(x, row, where) for (k, x) in v)
    end
    col = _test_ref(v)
    isnothing(col) && return v
    haskey(row, col) || _test_error(
        where,
        isempty(row) ? "\"\$$col\" is used, but the block has no conditions." :
        "column \"$col\" is not in the conditions (available: $(join(sort!(collect(keys(row))), ", "))).",
    )
    return row[col]
end

# --- stimuli ---

function _test_color(v, where::String)::String
    v isa AbstractString || _test_error(where, "color must be a string.")
    try
        GLMakie.to_color(String(v))
    catch
        _test_error(
            where,
            "unknown color \"$v\" (use a name, e.g. \"red\", or \"#rrggbb\").",
        )
    end
    return String(v)
end

# fields of a stimulus with the values of the condition, validated; `dir`: folder of the images
function _test_stimulus(
    def::Dict{String, Any},
    row::Dict{String, Any},
    dir::String,
    where::String,
)::Dict{String, Any}
    d = _test_resolve(def, row, where)::Dict{String, Any}
    for (k, v) in d
        ismissing(v) &&
            _test_error(where, "the value of \"$k\" is missing in the conditions.")
    end
    type = _test_string(d, "type", where)
    type in ("text", "image") ||
        _test_error(where, "unknown type \"$type\" (available: text, image).")
    _test_check_fields(d, _TEST_FIELDS[Symbol(type)], where)

    pos = get(d, "position", Any[0, 0])
    pos isa AbstractVector && length(pos) == 2 && all(_test_isnum, pos) ||
        _test_error(where, "position must be [x, y].")
    s = Dict{String, Any}("type" => type, "position" => Float64.(pos))
    if type == "text"
        haskey(d, "text") || _test_error(where, "\"text\" is missing.")
        # columns of the conditions may hold numbers
        s["text"] = string(d["text"])
        s["color"] = _test_color(get(d, "color", "white"), where)
        size = get(d, "size", nothing)
        isnothing(size) || (_test_isnum(size) && size > 0) ||
            _test_error(where, "size must be a number > 0.")
        s["size"] = isnothing(size) ? nothing : Float64(size)
    else
        file = _test_string(d, "file", where)
        s["file"] = normpath(joinpath(dir, file))
        isfile(s["file"]) || _test_error(where, "file $(s["file"]) not found.")
        size = get(d, "size", nothing)
        size isa Real && (size = Any[size])
        isnothing(size) ||
            size isa AbstractVector &&
            length(size) in (1, 2) &&
            all(x -> _test_isnum(x) && x > 0, size) ||
            _test_error(where, "size must be a width or [width, height], > 0.")
        s["size"] = isnothing(size) ? nothing : Float64.(size)
    end
    return s
end

# --- steps ---

# stimuli given by names, each combination of fields created once (`cache`)
function _test_show(
    v,
    e::EXPERIMENT,
    row::Dict{String, Any},
    cache::Dict{Any, _TestStimulus},
    where::String,
)::Vector{_TestStimulus}
    out = _TestStimulus[]
    for name in _test_strings(v, "show", where)
        haskey(e.stimuli, name) || _test_error(where, "unknown stimulus \"$name\".")
        f = _test_stimulus(
            e.stimuli[name],
            row,
            dirname(e.file_name),
            "$where, stimulus $name",
        )
        push!(out, get!(() -> _TestStimulus(f, nothing), cache, f))
    end
    return out
end

# steps of a trial with the values of the condition `row`; random durations are drawn here
function _test_steps(
    defs::Vector{Dict{String, Any}},
    e::EXPERIMENT,
    row::Dict{String, Any},
    cache::Dict{Any, _TestStimulus},
    rng::Random.AbstractRNG,
    where::String,
)::Vector{_TestStep}
    isempty(defs) && _test_error(where, "no steps.")
    names = [
        _test_string(d, "name", "$where, step $i", "step $i") for (i, d) in enumerate(defs)
    ]
    allunique(names) || _test_error(where, "names of the steps must be unique.")
    steps = _TestStep[]
    open_until = 0          # last step of the current response period
    has_correct = false     # is there a response to give feedback on?
    for (i, def) in enumerate(defs)
        wh = "$where, step $(names[i])"
        _test_check_fields(def, _TEST_FIELDS.step, wh)
        d = _test_resolve(def, row, wh)::Dict{String, Any}

        # response
        keys = lowercase.(_test_strings(get(d, "keys", Any[]), "keys", wh))
        try
            _test_check_keys(keys)
        catch err
            _test_error(wh, err.msg)
        end
        if isempty(keys)
            for k in ("correct", "end_on_response", "response_until")
                haskey(d, k) && _test_error(wh, "\"$k\" requires \"keys\".")
            end
        end
        correct = missing
        if haskey(d, "correct")
            # an empty cell: the correct response is not to press any key
            correct = ismissing(d["correct"]) ? "" : lowercase(string(d["correct"]))
            correct == "" ||
                correct in keys ||
                _test_error(wh, "the correct key \"$correct\" is not in \"keys\".")
        end
        until = 0
        if !isempty(keys)
            i > open_until || _test_error(
                wh,
                "\"keys\" are not allowed before the end of the previous response period (step $(names[open_until])).",
            )
            until = i
            if haskey(d, "response_until")
                j = findfirst(==(_test_string(d, "response_until", wh)), names)
                !isnothing(j) && j >= i ||
                    _test_error(
                        wh,
                        "\"response_until\" must be the name of this or a later step.",
                    )
                until = j
            end
            open_until = until
            has_correct = !ismissing(correct)
        end

        # duration
        haskey(d, "duration") &&
            haskey(d, "frames") &&
            _test_error(wh, "either \"duration\" or \"frames\" must be given.")
        duration, frames = NaN, 0
        if haskey(d, "duration")
            v = d["duration"]
            if v isa AbstractVector
                length(v) == 2 && all(_test_isnum, v) && 0 < v[1] <= v[2] ||
                    _test_error(
                        wh,
                        "random duration must be [shortest, longest], in seconds.",
                    )
                duration = v[1] + rand(rng) * (v[2] - v[1])
            else
                _test_isnum(v) && v > 0 ||
                    _test_error(wh, "duration must be a number > 0, in seconds.")
                duration = Float64(v)
            end
        elseif haskey(d, "frames")
            v = d["frames"]
            _test_isnum(v) && isinteger(v) && v >= 1 ||
                _test_error(wh, "frames must be a whole number ≥ 1.")
            frames = Int64(v)
        else
            isempty(keys) &&
                _test_error(wh, "\"duration\", \"frames\" or \"keys\" must be given.")
            duration = Inf
        end
        end_on_response = _test_bool(d, "end_on_response", wh, duration == Inf)
        duration == Inf &&
            !end_on_response &&
            _test_error(wh, "without a duration \"end_on_response\" must be true.")

        # feedback
        feedback = Dict{String, Vector{_TestStimulus}}()
        if haskey(d, "feedback")
            haskey(d, "show") &&
                _test_error(wh, "either \"show\" or \"feedback\" must be given.")
            isempty(keys) || _test_error(wh, "\"keys\" are not allowed with \"feedback\".")
            has_correct && i > open_until || _test_error(
                wh,
                "\"feedback\" must follow the end of a response period with \"correct\".",
            )
            fb = _test_table(d, "feedback", wh)
            _test_check_fields(fb, _TEST_OUTCOMES, "$wh, feedback")
            for (k, v) in fb
                feedback[k] = _test_show(v, e, row, cache, "$wh, feedback")
            end
        end
        push!(
            steps,
            _TestStep(
                names[i],
                _test_show(get(d, "show", Any[]), e, row, cache, wh),
                duration,
                frames,
                keys,
                correct,
                end_on_response,
                until,
                feedback,
            ),
        )
    end
    return steps
end

# --- order of the trials ---

# order of `n` conditions repeated `n_rep` times, as indices of the conditions;
# `limits`: values of a column for each condition => how many times a value may follow in a row
function _test_order(
    n::Int64,
    n_rep::Int64,
    order::String,
    limits::Vector{Pair{Vector{Any}, Int64}},
    rng::Random.AbstractRNG,
    where::String,
)::Vector{Int64}
    order == "sequential" && return repeat(1:n; outer = n_rep)
    # "random": each repetition is shuffled; "full_random": all trials are shuffled together
    pools =
        order == "random" ? [collect(1:n) for _ = 1:n_rep] : [repeat(1:n; outer = n_rep)]
    isempty(limits) && return reduce(vcat, [Random.shuffle(rng, p) for p in pools])
    # draw the trials one by one from those allowed after the previous ones; start again if
    # none is left
    for _ = 1:1000
        seq = Int64[]
        runs = zeros(Int64, length(limits))
        for pool in pools
            left = copy(pool)
            while !isempty(left)
                ok = findall(left) do i
                    return isempty(seq) || all(eachindex(limits)) do c
                        v, m = limits[c]
                        return !isequal(v[i], v[seq[end]]) || runs[c] < m
                    end
                end
                isempty(ok) && break
                j = rand(rng, ok)
                i = left[j]
                for (c, (v, _)) in enumerate(limits)
                    runs[c] = !isempty(seq) && isequal(v[i], v[seq[end]]) ? runs[c] + 1 : 1
                end
                push!(seq, i)
                deleteat!(left, j)
            end
            isempty(left) || break
        end
        length(seq) == n * n_rep && return seq
    end
    return _test_error(where, "no order of the trials fulfills \"max_repeat\".")
end

# all trials of the experiment in the order of presentation
function _test_plan(
    e::EXPERIMENT,
    rng::Random.AbstractRNG,
)::Tuple{Vector{_TestTrial}, Vector{_TestStimulus}}
    cache = Dict{Any, _TestStimulus}()
    plan = _TestTrial[]
    src = basename(e.file_name)
    for (i, b) in enumerate(e.blocks)
        name = _test_string(b, "name", "$src, block $i", "block $i")
        wh = "$src, block $name"
        if !haskey(b, "trials")
            # single screen, e.g. instructions
            for k in ("conditions", "repeat", "order", "max_repeat")
                haskey(b, k) && _test_error(wh, "\"$k\" requires \"trials\".")
            end
            _test_check_fields(b, _TEST_FIELDS.screen, wh)
            row = Dict{String, Any}()
            push!(
                plan,
                _TestTrial(i, name, 0, row, _test_steps([b], e, row, cache, rng, wh)),
            )
            continue
        end
        _test_check_fields(b, _TEST_FIELDS.block, wh)
        type = _test_string(b, "trials", wh)
        haskey(e.trials, type) || _test_error(wh, "unknown trials \"$type\".")
        n_rep = get(b, "repeat", 1)
        _test_isnum(n_rep) && isinteger(n_rep) && n_rep >= 1 ||
            _test_error(wh, "repeat must be a whole number ≥ 1.")
        order = _test_string(b, "order", wh, "sequential")
        order in ("sequential", "random", "full_random") ||
            _test_error(wh, "order must be sequential, random or full_random.")

        # conditions
        rows = [Dict{String, Any}()]
        if haskey(b, "conditions")
            df = e.conditions[b["conditions"]]
            rows = [Dict{String, Any}(names(df) .=> values(r)) for r in eachrow(df)]
        end
        limits = Pair{Vector{Any}, Int64}[]
        for (col, m) in _test_table(b, "max_repeat", wh)
            order == "sequential" &&
                _test_error(wh, "\"max_repeat\" requires a random order.")
            haskey(rows[1], col) || _test_error(wh, "max_repeat: unknown column \"$col\".")
            _test_isnum(m) && isinteger(m) && m >= 1 ||
                _test_error(wh, "max_repeat must be a whole number ≥ 1.")
            push!(limits, Any[r[col] for r in rows] => Int64(m))
        end
        seq = _test_order(length(rows), Int64(n_rep), order, limits, rng, wh)
        for (k, r) in enumerate(seq)
            steps = _test_steps(
                e.trials[type], e, rows[r], cache, rng,
                "$src, trials $type" * (length(rows) > 1 ? " (condition $r)" : ""),
            )
            push!(plan, _TestTrial(i, name, k, rows[r], steps))
        end
    end
    return (plan, collect(values(cache)))
end

# table of the trials, filled in during the test: a row for each response, one row for a trial
# without responses; `rows`: first row of each trial of the plan
function _test_trials(plan::Vector{_TestTrial})::Tuple{DataFrame, Vector{Int64}}
    idx = Tuple{Int64, String}[] # trial, step
    rows = zeros(Int64, length(plan))
    for (i, t) in enumerate(plan)
        rows[i] = length(idx) + 1
        t.trial == 0 && continue
        steps = [s.name for s in t.steps if !isempty(s.keys)]
        isempty(steps) && push!(steps, "")
        append!(idx, [(i, s) for s in steps])
    end
    df = DataFrame(;
        block = String[plan[i].name for (i, _) in idx],
        trial = Int64[plan[i].trial for (i, _) in idx],
        step  = String[s for (_, s) in idx],
    )
    for col in
        sort!(unique(reduce(vcat, [collect(keys(t.row)) for t in plan]; init = String[])))
        df[!, col] = identity.(Any[get(plan[i].row, col, missing) for (i, _) in idx])
    end
    n = length(idx)
    df[!, :onset] = Vector{Union{Missing, Float64}}(missing, n)
    df[!, :response] = Vector{Union{Missing, String}}(missing, n)
    df[!, :rt] = Vector{Union{Missing, Float64}}(missing, n)
    df[!, :correct] = Vector{Union{Missing, Bool}}(missing, n)
    return (df, rows)
end

# --- settings of the computer ---

function _test_settings(
    file_name::String,
)::@NamedTuple{
    number::Int64,
    size_cm::Union{Nothing, Vector{Float64}},
    distance_cm::Union{Nothing, Float64},
}
    d = file_name == "" ? Dict{String, Any}() : _test_read(file_name)
    wh = basename(file_name)
    _test_check_fields(d, ("monitor",), wh)
    m = _test_table(d, "monitor", wh)
    wh *= ", monitor"
    _test_check_fields(m, ("number", "size_cm", "distance_cm"), wh)
    number = get(m, "number", 0)
    _test_isnum(number) && isinteger(number) && number >= 0 ||
        _test_error(wh, "number must be a whole number ≥ 0.")
    size = get(m, "size_cm", nothing)
    isnothing(size) ||
        size isa AbstractVector &&
        length(size) == 2 && all(x -> _test_isnum(x) && x > 0, size) ||
        _test_error(wh, "size_cm must be [width, height], > 0.")
    dist = get(m, "distance_cm", nothing)
    isnothing(dist) || _test_isnum(dist) && dist > 0 ||
        _test_error(wh, "distance_cm must be a number > 0.")
    return (
        number      = Int64(number),
        size_cm     = isnothing(size) ? nothing : Float64.(size),
        distance_cm = isnothing(dist) ? nothing : Float64(dist),
    )
end

# conversion to pixels: `length(x)` for sizes, `position(x)` for distances from the center
function _test_units(
    units::String,
    px_per_cm::Float64,
    distance_cm::Union{Nothing, Float64},
)
    units == "px" && return (length = identity, position = identity)
    units == "cm" && return (length = x -> x * px_per_cm, position = x -> x * px_per_cm)
    # degrees of visual angle: sizes are centered on the line of sight
    return (
        length   = x -> 2 * distance_cm * tand(x / 2) * px_per_cm,
        position = x -> distance_cm * tand(x) * px_per_cm,
    )
end

# --- presentation ---

# create the plot of a stimulus (hidden)
function _test_plot!(
    w::TESTWINDOW,
    s::_TestStimulus,
    images::Dict{String, Any},
    units::NamedTuple,
)::Nothing
    f = s.fields
    x, y = units.position.(f["position"])
    if f["type"] == "text"
        s.plot = GLMakie.text!(
            w.scene,
            x,
            y;
            text = f["text"],
            # default: 1/20 of the height of the window
            fontsize      = isnothing(f["size"]) ? size(w.scene)[2] / 20 : units.length(f["size"]),
            color         = f["color"],
            align         = (:center, :center),
            justification = :center,
            visible       = false,
        )
    else
        img = images[f["file"]]
        h, l = size(img)
        # default: 1 pixel of the image = 1 pixel of the screen
        px = isnothing(f["size"]) ? (l, h) : units.length.(f["size"])
        length(px) == 1 && (px = (px[1], px[1] * h / l))
        # edges at whole pixels
        x0, y0 = round.((x - px[1] / 2, y - px[2] / 2))
        s.plot = GLMakie.image!(
            w.scene,
            (x0, x0 + px[1]),
            (y0, y0 + px[2]),
            rotr90(img);
            interpolate = !isnothing(f["size"]),
            visible = false,
        )
    end
    return nothing
end

# plots of the stimuli; the later ones are drawn above the earlier ones
function _test_plots(stimuli::Vector{_TestStimulus})::Vector{GLMakie.AbstractPlot}
    for (i, s) in enumerate(stimuli)
        z = Float64(i)
        GLMakie.translation(s.plot)[][3] == z || GLMakie.translate!(s.plot, 0, 0, z)
    end
    return GLMakie.AbstractPlot[s.plot for s in stimuli]
end

# present a trial and score its responses in `w.trials`, from its row `row`
function _test_run_trial!(w::TESTWINDOW, t::_TestTrial, row::Int64)::Nothing
    w.block, w.trial = t.name, t.trial
    is_trial = t.trial > 0
    has_keys = any(s -> !isempty(s.keys), t.steps)
    row -= has_keys
    asked = 0           # step that collects the response
    t_asked = 0.0       # its onset
    outcome = "missed"
    for (i, s) in enumerate(t.steps)
        stimuli =
            isempty(s.feedback) ? s.stimuli : get(s.feedback, outcome, _TestStimulus[])
        n =
            s.frames > 0 ? s.frames :
            s.duration == Inf ? typemax(Int64) : test_frames(w, s.duration)
        end_keys = s.end_on_response ? s.keys : String[]
        onset = _test_show!(Returns(nothing), w, _test_plots(stimuli), n, s.name, end_keys)
        is_trial && !has_keys && i == 1 && (w.trials[row, :onset] = onset)
        if !isempty(s.keys)
            asked, t_asked = i, onset
            row += 1
            is_trial && (w.trials[row, :onset] = onset)
        end
        if asked > 0 && i == t.steps[asked].until
            q = t.steps[asked]
            r = _test_key_row(w, q.keys, t_asked, Inf)
            if r == 0 && w.sync !== :none
                # the last frame is still on the screen; the rest of it is left to prepare the
                # next step
                _test_poll!(w, w.flips[end] + 0.6 / w.refresh_rate)
                r = _test_key_row(w, q.keys, t_asked, Inf)
            end
            key = r == 0 ? "" : w.keys.key[r]::String
            ok = ismissing(q.correct) ? missing : key == q.correct
            outcome = isequal(ok, true) ? "correct" : r == 0 ? "missed" : "incorrect"
            if is_trial
                if r > 0
                    w.trials[row, :response] = key
                    w.trials[row, :rt] = w.keys.time[r]::Float64 - t_asked
                end
                w.trials[row, :correct] = ok
            end
            asked = 0
        end
    end
    return nothing
end
