# experiment files of NeuroTester (see test_load()): reading, validation, plan of the trials and
# their presentation

# version of the file format
const _TEST_FORMAT = 1
# outcomes of a response, for feedback
const _TEST_OUTCOMES = ("correct", "incorrect", "missed")
# types of the stimuli
const _TEST_STIMULI =
    (
        "text", "image", "rectangle", "circle", "polygon", "line", "fixation",
        "grating", "gabor", "checkerboard", "noise", "dots", "movie", "sound", "choice",
        "scale",
        "input",
    )
# stimuli that collect a response: a list of options, a rating scale and a text field
const _TEST_ANSWERS = ("choice", "scale", "input")
# stimuli calculated pixel by pixel
const _TEST_PATTERNS = ("grating", "gabor", "checkerboard", "noise")
# fields of all visual stimuli, except those that collect a response
const _TEST_VISUAL = ("flicker", "flicker_wave", "flicker_phase", "opacity", "motion")
# masks and styles of the noise, as in the shader
const _TEST_MASKS = Dict("none" => Int32(0), "circle" => Int32(1), "gauss" => Int32(2))
const _TEST_NOISE = ("binary", "uniform", "gauss")
# styles of the fixation
const _TEST_FIXATIONS = ("cross", "dot", "bullseye")
# columns of the table of trials added to those of the conditions
const _TEST_COLUMNS = (
    "block", "trial", "step", "response_number", "onset", "response", "rt",
    "response_duration", "correct",
)
# fields of the experiment file
const _TEST_FIELDS = (
    top = ("format", "experiment", "window", "stimuli", "trials", "blocks"),
    experiment = ("name", "version", "author", "description", "seed"),
    window = ("background", "units", "font", "gamma_correction", "dither", "cursor"),
    text = ("type", "text", "size", "color", "font", "angle", "position"),
    image = ("type", "file", "size", "angle", "mask", "sd", "position"),
    rectangle = ("type", "size", "color", "line_color", "line_width", "angle", "position"),
    circle = ("type", "size", "color", "line_color", "line_width", "angle", "position"),
    polygon = ("type", "points", "color", "line_color", "line_width", "angle", "position"),
    line = ("type", "points", "color", "line_width", "angle", "position"),
    fixation = ("type", "style", "size", "color", "line_width", "position"),
    grating = (
        "type",
        "size",
        "spatial_frequency",
        "angle",
        "phase",
        "wave",
        "contrast",
        "colors",
        "mask",
        "sd",
        "reversal",
        "drift",
        "position",
    ),
    gabor = (
        "type",
        "size",
        "spatial_frequency",
        "angle",
        "phase",
        "contrast",
        "colors",
        "sd",
        "reversal",
        "drift",
        "position",
    ),
    checkerboard = (
        "type",
        "size",
        "check",
        "rings",
        "sectors",
        "contrast",
        "colors",
        "mask",
        "sd",
        "reversal",
        "position",
    ),
    noise = (
        "type",
        "size",
        "element",
        "style",
        "seed",
        "rate",
        "contrast",
        "colors",
        "mask",
        "sd",
        "position",
    ),
    dots = (
        "type", "number", "size", "dot_size", "color", "coherence", "direction",
        "speed", "lifetime",
        "noise", "signal", "mask", "seed", "position",
    ),
    movie = ("type", "file", "size", "loop", "angle", "mask", "sd", "position"),
    sound = (
        "type", "file", "style", "frequency", "duration", "ramp", "level", "level_spl",
        "ear",
        "modulation", "depth", "rate", "seed", "volume", "position", "delay",
    ),
    choice = (
        "type",
        "options",
        "size",
        "columns",
        "gap",
        "font",
        "font_size",
        "confirm",
        "position",
    ),
    scale = (
        "type", "range", "step", "labels", "size", "font", "font_size", "color",
        "confirm", "position",
    ),
    input = (
        "type",
        "size",
        "font",
        "font_size",
        "max_length",
        "characters",
        "confirm",
        "position",
    ),
    step = (
        "name", "show", "duration", "frames", "keys", "click", "responses", "correct",
        "end_on_response", "response_until", "feedback",
    ),
    block = ("name", "trials", "conditions", "repeat", "order", "max_repeat"),
    screen = ("name", "show", "duration", "frames", "keys", "click", "end_on_response"),
)

# step of a trial, with the values of the condition
struct _TestStep
    name::String
    stimuli::Vector{_TestStimulus}
    duration::Float64                   # seconds, Inf: until the response; NaN: `frames` is used
    frames::Int64
    n_responses::Int64                  # largest number of responses; 0: no response is collected
    keys::Vector{String}
    click::Vector{Pair{String, _TestStimulus}}  # stimuli that can be clicked
    answer::Union{Nothing, _TestStimulus}       # list of options, scale or text field
    correct::Union{Missing, Vector{String}}     # correct responses; "": no response is correct
    end_on_response::Bool
    until::Int64                        # last step in which the response is accepted
    feedback::Dict{String, Vector{_TestStimulus}}
    seed::Int64                         # of the random dots and dynamic noise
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

# color, validated: a name or "#rrggbb", or numbers from 0 to 1 (gray or [red, green, blue]), not
# limited to 256 levels
function _test_color(v, where::String)::Union{String, GLMakie.RGBf}
    v isa Real && (v = Any[v, v, v])
    if v isa AbstractVector
        length(v) == 3 && all(x -> _test_isnum(x) && 0 <= x <= 1, v) || _test_error(
            where,
            "a color given by numbers must be a level of gray or [red, green, blue], 0 to 1.",
        )
        return GLMakie.RGBf(v...)
    end
    v isa AbstractString || _test_error(where, "color must be a string or numbers.")
    try
        GLMakie.to_color(String(v))
    catch
        _test_error(
            where,
            "unknown color \"$v\" (use a name, e.g. \"red\", \"#rrggbb\" or numbers from 0 to 1).",
        )
    end
    return String(v)
end

# width or [width, height]; nothing: not given
function _test_size(d::Dict{String, Any}, where::String)::Union{Nothing, Vector{Float64}}
    v = get(d, "size", nothing)
    isnothing(v) && return nothing
    v isa Real && (v = Any[v])
    v isa AbstractVector &&
    length(v) in (1, 2) &&
    all(x -> _test_isnum(x) && x > 0, v) ||
        _test_error(where, "size must be a width or [width, height], > 0.")
    return Float64.(v)
end

# number > 0; nothing: not given
function _test_positive(
    d::Dict{String, Any},
    key::String,
    where::String,
)::Union{Nothing, Float64}
    v = get(d, key, nothing)
    isnothing(v) ||
        (_test_isnum(v) && v > 0) ||
        _test_error(where, "$key must be a number > 0.")
    return isnothing(v) ? nothing : Float64(v)
end

# number ≥ 0
function _test_nonnegative(
    d::Dict{String, Any},
    key::String,
    where::String,
    default::Float64,
)::Float64
    v = get(d, key, default)
    _test_isnum(v) && v >= 0 || _test_error(where, "$key must be a number ≥ 0.")
    return Float64(v)
end

# one of the names; `default = nothing`: required
function _test_choice(
    d::Dict{String, Any},
    key::String,
    names::Tuple,
    where::String,
    default = nothing,
)::String
    v = _test_string(d, key, where, default)
    v in names ||
        _test_error(where, "unknown $key \"$v\" (available: $(join(names, ", "))).")
    return v
end

# fields of a grating, Gabor patch, checkerboard or noise: `s`: common fields, `d`: from the file
function _test_pattern_fields!(
    s::Dict{String, Any},
    d::Dict{String, Any},
    where::String,
)::Dict{String, Any}
    type = s["type"]
    s["size"] = _test_size(d, where)
    isnothing(s["size"]) && _test_error(where, "\"size\" is missing.")
    s["style"] =
        type == "noise" ?
        _test_choice(d, "style", _TEST_NOISE, where, "binary") : ""

    c = get(d, "contrast", s["style"] == "gauss" ? 0.3 : 1)
    _test_isnum(c) && 0 <= c <= 1 || _test_error(where, "contrast must be 0 to 1.")
    s["contrast"] = Float64(c)
    colors = get(d, "colors", nothing)
    isnothing(colors) ||
        colors isa AbstractVector && length(colors) == 2 ||
        _test_error(where, "colors must be an array of 2 colors.")
    s["colors"] = isnothing(colors) ? nothing : [_test_color(x, where) for x in colors]

    s["mask"] =
        type == "gabor" ? "gauss" :
        _test_choice(d, "mask", ("none", "circle", "gauss"), where, "none")
    s["sd"] = _test_positive(d, "sd", where)
    s["mask"] == "gauss" ||
        isnothing(s["sd"]) ||
        _test_error(where, "\"sd\" requires mask = \"gauss\".")

    s["reversal"] = _test_positive(d, "reversal", where)
    isnothing(s["reversal"]) ||
        isnothing(s["flicker"]) ||
        _test_error(where, "\"reversal\" and \"flicker\" cannot be used together.")

    # size of the elements
    if type == "checkerboard" && haskey(d, "sectors")
        # radial
        for k in ("check", "mask", "sd")
            haskey(d, k) && _test_error(where, "\"$k\" cannot be used with \"sectors\".")
        end
        for k in ("sectors", "rings")
            x = get(d, k, nothing)
            isnothing(x) || _test_isnum(x) && isinteger(x) && x >= 1 ||
                _test_error(where, "$k must be a whole number ≥ 1.")
            s[k] = isnothing(x) ? nothing : Int64(x)
        end
        iseven(s["sectors"]) ||
            _test_error(where, "the number of \"sectors\" must be even.")
        s["mask"] = "circle"
        return s
    end
    haskey(d, "rings") && _test_error(where, "\"rings\" require \"sectors\".")
    s["sectors"] = nothing
    key =
        type == "checkerboard" ? "check" : type == "noise" ? "element" : "spatial_frequency"
    s[key] = _test_positive(d, key, where)
    isnothing(s[key]) && _test_error(where, "\"$key\" is missing.")
    if type in ("grating", "gabor")
        for k in ("angle", "phase")
            x = get(d, k, 0)
            _test_isnum(x) || _test_error(where, "$k must be a number, in degrees.")
            s[k] = Float64(x)
        end
        s["wave"] =
            type == "gabor" ? "sin" :
            _test_choice(d, "wave", ("sin", "square"), where, "sin")
    elseif type == "noise"
        # dynamic: different pictures in each presentation
        s["rate"] = _test_positive(d, "rate", where)
        s["seed"] = _test_seed(d, where, isnothing(s["rate"]) ? 1 : nothing)
    end
    if type in ("grating", "gabor")
        x = get(d, "drift", 0)
        _test_isnum(x) ||
            _test_error(where, "drift must be a number, in cycles per second.")
        s["drift"] = Float64(x)
        x == 0 || isnothing(s["reversal"]) ||
            _test_error(where, "\"reversal\" and \"drift\" cannot be used together.")
    end
    return s
end

# seed of random numbers; nothing: a new one in each presentation
function _test_seed(d::Dict{String, Any}, where::String, default)::Union{Nothing, Int64}
    x = get(d, "seed", default)
    isnothing(x) || _test_isnum(x) && isinteger(x) && x >= 0 ||
        _test_error(where, "seed must be a whole number ≥ 0.")
    return isnothing(x) ? nothing : Int64(x)
end

# angle in degrees
function _test_angle(d::Dict{String, Any}, key::String, where::String)::Float64
    x = get(d, key, 0)
    _test_isnum(x) || _test_error(where, "$key must be a number, in degrees.")
    return Float64(x)
end

# mask of an image or a movie and its SD
function _test_mask_fields!(
    s::Dict{String, Any},
    d::Dict{String, Any},
    where::String,
)::Nothing
    s["mask"] = _test_choice(d, "mask", ("none", "circle", "gauss"), where, "none")
    s["sd"] = _test_positive(d, "sd", where)
    s["mask"] == "gauss" || isnothing(s["sd"]) ||
        _test_error(where, "\"sd\" requires mask = \"gauss\".")
    return nothing
end

# name of a font installed in the system, or a file in the folder `dir`; nothing: the default one
function _test_font(v, dir::String, where::String)::Union{Nothing, String}
    isnothing(v) && return nothing
    v isa AbstractString || _test_error(where, "font must be a string.")
    name = String(v)
    if occursin(r"\.(ttf|otf|ttc)$"i, name)
        file = normpath(joinpath(dir, name))
        isfile(file) || _test_error(where, "font file $file not found.")
        name = file
    end
    f = try
        GLMakie.Makie.to_font(name)
    catch err
        _test_error(where, "font \"$name\" cannot be loaded: $(sprint(showerror, err))")
    end
    isfile(name) && return name
    # Makie takes the most similar font if there is no such font
    found = lowercase("$(f.family_name) $(f.style_name)")
    all(x -> occursin(x, found), split(lowercase(name), r"[\s_-]+"; keepempty = false)) ||
        _test_error(
            where,
            "font \"$name\" is not installed (the most similar: \"$(f.family_name) $(f.style_name)\").",
        )
    return name
end

# opacity, flicker and motion of a visual stimulus: `s`: checked fields, `d`: from the file
function _test_visual_fields!(
    s::Dict{String, Any},
    d::Dict{String, Any},
    where::String,
)::Nothing
    x = get(d, "opacity", 1)
    _test_isnum(x) && 0 <= x <= 1 || _test_error(where, "opacity must be 0 to 1.")
    s["opacity"] = Float64(x)

    s["flicker"] = _test_positive(d, "flicker", where)
    s["flicker_wave"] = _test_choice(d, "flicker_wave", ("square", "sin"), where, "square")
    s["flicker_phase"] = _test_angle(d, "flicker_phase", where)
    isnothing(s["flicker"]) && (haskey(d, "flicker_wave") || haskey(d, "flicker_phase")) &&
        _test_error(where, "\"flicker_wave\" and \"flicker_phase\" require \"flicker\".")
    s["flicker_wave"] == "square" && haskey(d, "flicker_phase") &&
        _test_error(where, "\"flicker_phase\" requires flicker_wave = \"sin\".")

    s["motion"] = nothing
    haskey(d, "motion") || return nothing
    m = _test_table(d, "motion", where)
    wh = "$where, motion"
    _test_check_fields(m, ("velocity", "amplitude", "frequency", "phase"), wh)
    pair = function (key)
        v = get(m, key, Any[0, 0])
        v isa AbstractVector && length(v) == 2 && all(_test_isnum, v) ||
            _test_error(wh, "$key must be [x, y].")
        return (Float64(v[1]), Float64(v[2]))
    end
    haskey(m, "velocity") || haskey(m, "amplitude") ||
        _test_error(wh, "\"velocity\" or \"amplitude\" must be given.")
    haskey(m, "amplitude") == haskey(m, "frequency") ||
        _test_error(wh, "\"amplitude\" and \"frequency\" must be given together.")
    haskey(m, "phase") && !haskey(m, "amplitude") &&
        _test_error(wh, "\"phase\" requires \"amplitude\".")
    s["motion"] = (
        velocity  = pair("velocity"),
        amplitude = pair("amplitude"),
        frequency = something(_test_positive(m, "frequency", wh), 0.0),
        phase     = deg2rad(_test_angle(m, "phase", wh)),
    )
    return nothing
end

# fields of random dots: `s`: common fields, `d`: from the file
function _test_dots_fields!(
    s::Dict{String, Any},
    d::Dict{String, Any},
    where::String,
)::Dict{String, Any}
    s["size"] = _test_size(d, where)
    isnothing(s["size"]) && _test_error(where, "\"size\" is missing.")
    n = get(d, "number", 100)
    _test_isnum(n) && isinteger(n) && 1 <= n <= 10_000 ||
        _test_error(where, "number must be a whole number, 1 to 10000.")
    s["number"] = Int64(n)
    s["dot_size"] = _test_positive(d, "dot_size", where)
    s["color"] = _test_color(get(d, "color", "white"), where)
    c = get(d, "coherence", 1)
    _test_isnum(c) && 0 <= c <= 1 || _test_error(where, "coherence must be 0 to 1.")
    s["coherence"] = Float64(c)
    s["direction"] = _test_angle(d, "direction", where)
    haskey(d, "speed") || _test_error(where, "\"speed\" is missing.")
    s["speed"] = _test_nonnegative(d, "speed", where, 0.0)
    s["lifetime"] = _test_positive(d, "lifetime", where)
    s["noise"] = _test_choice(d, "noise", ("direction", "position"), where, "direction")
    s["signal"] = _test_choice(d, "signal", ("same", "different"), where, "same")
    s["mask"] = _test_choice(d, "mask", ("circle", "none"), where, "circle")
    s["seed"] = _test_seed(d, where, nothing)
    return s
end

# color between the extremes of a pattern and half of the difference between them (R, G, B)
# Without `colors` the mean is the background and the amplitude is equal to it, so that `contrast`
# is the Michelson contrast.
function _test_pattern_colors(
    f::Dict{String, Any},
    background,
    where::String,
)::Tuple{NTuple{3, Float64}, NTuple{3, Float64}}
    rgb = function (c)
        c = GLMakie.Makie.to_color(c)
        return Float64.((c.r, c.g, c.b))
    end
    if !isnothing(f["colors"])
        a, b = rgb.(f["colors"])
        return (a .+ b) ./ 2, (a .- b) ./ 2
    end
    bg = rgb(background)
    maximum(bg) > 0 ||
        _test_error(where, "a black background has no contrast: \"colors\" are required.")
    # clipping of noise with the normal distribution is symmetric; tolerance: 2 of 256 levels
    if f["style"] != "gauss" && maximum(bg) * (1 + f["contrast"]) > 1 + 2 / 255
        _test_error(
            where,
            "contrast on this background must be ≤ $(floor(1 / maximum(bg) - 1 + 1e-6; digits = 2)) (or give \"colors\").",
        )
    end
    return bg, bg
end

# fields of a list of options, scale or text field: `s`: common fields, `d`: from the file
function _test_answer_fields!(
    s::Dict{String, Any},
    d::Dict{String, Any},
    where::String,
)::Dict{String, Any}
    type = s["type"]
    s["size"] = _test_size(d, where)
    isnothing(s["size"]) || length(s["size"]) == 2 ||
        _test_error(where, "size must be [width, height].")
    s["font_size"] = _test_positive(d, "font_size", where)
    s["font"] = get(d, "font", nothing)
    # columns of the conditions may hold numbers
    texts = function (key)
        v = get(d, key, Any[])
        v isa AbstractVector && all(x -> x isa Union{AbstractString, Real}, v) ||
            _test_error(where, "\"$key\" must be an array of strings.")
        return String[string(x) for x in v]
    end
    whole = function (key, default)
        v = get(d, key, default)
        _test_isnum(v) && isinteger(v) && v >= 1 ||
            _test_error(where, "$key must be a whole number ≥ 1.")
        return Int64(v)
    end
    if type == "choice"
        s["options"] = texts("options")
        length(s["options"]) >= 2 && allunique(s["options"]) && !("" in s["options"]) ||
            _test_error(where, "options must be an array of at least 2 different texts.")
        s["columns"] = whole("columns", length(s["options"]))
        s["columns"] <= length(s["options"]) ||
            _test_error(where, "columns must be ≤ the number of the options.")
        s["gap"] = haskey(d, "gap") ? _test_nonnegative(d, "gap", where, 0.0) : nothing
    elseif type == "scale"
        r = get(d, "range", Any[0, 100])
        r isa AbstractVector && length(r) == 2 && all(_test_isnum, r) && r[1] < r[2] ||
            _test_error(where, "range must be [lowest, highest].")
        s["range"] = Float64.(r)
        s["step"] = _test_nonnegative(d, "step", where, 0.0)
        s["step"] <= r[2] - r[1] || _test_error(where, "step must be ≤ the range.")
        s["labels"] = texts("labels")
        length(s["labels"]) == 1 && _test_error(where, "at least 2 labels are required.")
        s["color"] = _test_color(get(d, "color", "white"), where)
    else
        s["max_length"] = whole("max_length", 100)
        s["characters"] = _test_string(d, "characters", where, "")
    end
    # text of the button below; "": the first click on an option or on the scale is the response
    s["confirm"] = _test_string(d, "confirm", where, type == "scale" ? "OK" : "")
    return s
end

# fields of a stimulus with the values of the condition, validated; `dir`: folder of the files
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
    type in _TEST_STIMULI || _test_error(
        where,
        "unknown type \"$type\" (available: $(join(_TEST_STIMULI, ", "))).",
    )
    if type == "sound"
        _test_check_fields(d, _TEST_FIELDS.sound, where)
        return _test_sound_fields(d, dir, where)
    end
    is_answer = type in _TEST_ANSWERS
    _test_check_fields(
        d, (_TEST_FIELDS[Symbol(type)]..., (is_answer ? () : _TEST_VISUAL)...), where,
    )

    pos = get(d, "position", Any[0, 0])
    pos isa AbstractVector && length(pos) == 2 && all(_test_isnum, pos) ||
        _test_error(where, "position must be [x, y].")
    s = Dict{String, Any}("type" => type, "position" => Float64.(pos))
    haskey(d, "font") && (d["font"] = _test_font(d["font"], dir, where))
    is_answer && return _test_answer_fields!(s, d, where)
    _test_visual_fields!(s, d, where)
    type == "dots" && return _test_dots_fields!(s, d, where)
    type in _TEST_PATTERNS && return _test_pattern_fields!(s, d, where)
    if type == "text"
        haskey(d, "text") || _test_error(where, "\"text\" is missing.")
        # columns of the conditions may hold numbers
        s["text"] = string(d["text"])
        s["color"] = _test_color(get(d, "color", "white"), where)
        s["size"] = _test_positive(d, "size", where)
        s["font"] = get(d, "font", nothing)
        s["angle"] = _test_angle(d, "angle", where)
        return s
    elseif type in ("image", "movie")
        file = _test_string(d, "file", where)
        s["file"] = normpath(joinpath(dir, file))
        isfile(s["file"]) || _test_error(where, "file $(s["file"]) not found.")
        s["size"] = _test_size(d, where)
        s["angle"] = _test_angle(d, "angle", where)
        _test_mask_fields!(s, d, where)
        type == "movie" && (s["loop"] = _test_bool(d, "loop", where, false))
        return s
    end

    # shapes
    s["color"] = _test_color(get(d, "color", "white"), where)
    s["line_width"] = _test_positive(d, "line_width", where)
    if type == "fixation"
        s["style"] = _test_string(d, "style", where, "cross")
        s["style"] in _TEST_FIXATIONS || _test_error(
            where,
            "unknown style \"$(s["style"])\" (available: $(join(_TEST_FIXATIONS, ", "))).",
        )
        s["style"] == "dot" &&
            haskey(d, "line_width") &&
            _test_error(where, "\"line_width\" is not used by the style dot.")
        s["size"] = _test_positive(d, "size", where)
        return s
    end
    angle = get(d, "angle", 0)
    _test_isnum(angle) || _test_error(where, "angle must be a number, in degrees.")
    s["angle"] = Float64(angle)
    if type in ("polygon", "line")
        pts = get(d, "points", nothing)
        n = type == "line" ? 2 : 3
        pts isa AbstractVector &&
        length(pts) >= n &&
        all(
            p -> p isa AbstractVector && length(p) == 2 && all(_test_isnum, p),
            pts,
        ) ||
            _test_error(where, "points must be an array of at least $n points [x, y].")
        s["points"] = [Float64.(p) for p in pts]
    else
        s["size"] = _test_size(d, where)
        isnothing(s["size"]) && _test_error(where, "\"size\" is missing.")
    end
    if type != "line"
        haskey(d, "line_width") &&
            !haskey(d, "line_color") &&
            _test_error(where, "\"line_width\" requires \"line_color\".")
        s["line_color"] =
            haskey(d, "line_color") ? _test_color(d["line_color"], where) : nothing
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
        # name in the log of the sounds and clicks
        f["type"] in ("sound", _TEST_ANSWERS...) && (f["label"] = name)
        # default font of the experiment
        haskey(f, "font") && isnothing(f["font"]) && (f["font"] = e.window["font"])
        f["type"] in _TEST_PATTERNS &&
            _test_pattern_colors(f, e.window["background"], "$where, stimulus $name")
        push!(out, get!(() -> _TestStimulus(f, nothing), cache, f))
    end
    return out
end

# stimuli of a step that can be clicked, with their names; `show`: names of `stimuli`
function _test_step_click(
    d::Dict{String, Any},
    show::Vector{String},
    stimuli::Vector{_TestStimulus},
    keys::Vector{String},
    where::String,
)::Vector{Pair{String, _TestStimulus}}
    out = Pair{String, _TestStimulus}[]
    for name in unique(_test_strings(get(d, "click", Any[]), "click", where))
        i = findfirst(==(name), show)
        isnothing(i) && _test_error(where, "click: \"$name\" is not in \"show\".")
        type = stimuli[i].fields["type"]
        type in ("sound", "line", _TEST_ANSWERS...) &&
            _test_error(where, "click: \"$name\" ($type) cannot be clicked.")
        name in keys &&
            _test_error(where, "\"$name\" is both in \"click\" and in \"keys\".")
        push!(out, name => stimuli[i])
    end
    haskey(d, "click") && isempty(out) && _test_error(where, "\"click\" is empty.")
    return out
end

# stimulus of a step that collects a response; nothing: there is none
function _test_step_answer(
    d::Dict{String, Any},
    stimuli::Vector{_TestStimulus},
    where::String,
)::Union{Nothing, _TestStimulus}
    k = findall(s -> s.fields["type"] in _TEST_ANSWERS, stimuli)
    isempty(k) && return nothing
    length(k) == 1 || _test_error(
        where,
        "only one stimulus can collect a response ($(join(_TEST_ANSWERS, ", "))).",
    )
    for x in ("keys", "click")
        haskey(d, x) && _test_error(
            where, "\"$x\" is not allowed with \"$(stimuli[k[1]].fields["type"])\".",
        )
    end
    return stimuli[k[1]]
end

# correct responses of a step, one for each of its `n` responses
function _test_step_correct(
    v,
    n::Int64,
    keys::Vector{String},
    click::Vector{Pair{String, _TestStimulus}},
    answer::Union{Nothing, _TestStimulus},
    where::String,
)::Vector{String}
    if !isnothing(answer)
        type = answer.fields["type"]
        type == "scale" && _test_error(where, "\"correct\" is not allowed with \"scale\".")
        c = ismissing(v) ? "" : string(v)
        type == "choice" && c != "" && !(c in answer.fields["options"]) &&
            _test_error(where, "the correct response \"$c\" is not in \"options\".")
        return [c]
    end
    # names of the stimuli as they are, names of the keys in lower case
    name = function (x)
        x = string(x)
        x == "" || any(c -> c[1] == x, click) && return x
        x = lowercase(x)
        return x == "" || x in keys ? x : nothing
    end
    # an empty cell: the correct response is not to respond
    x = ismissing(v) ? Any[""] : v isa AbstractVector ? v : Any[v]
    # columns of the conditions: names separated by spaces
    n > 1 && length(x) == 1 && isnothing(name(x[1])) && (x = split(string(x[1])))
    length(x) == 1 && (x = fill(x[1], n))
    length(x) == n || _test_error(
        where, "\"correct\" must have one value or $n, the number of the \"responses\".",
    )
    return map(x) do c
        r = name(c)
        isnothing(r) && _test_error(
            where,
            "the correct key \"$c\" is not in \"keys\"$(isempty(click) ? "" : " or \"click\"").",
        )
        return r
    end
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
        show = _test_strings(get(d, "show", Any[]), "show", wh)
        stimuli = _test_show(show, e, row, cache, wh)
        click = _test_step_click(d, show, stimuli, keys, wh)
        answer = _test_step_answer(d, stimuli, wh)
        if isempty(keys) && isempty(click)
            for k in ("responses", "response_until")
                haskey(d, k) && _test_error(wh, "\"$k\" requires \"keys\" or \"click\".")
            end
            if isnothing(answer)
                for k in ("correct", "end_on_response")
                    haskey(d, k) && _test_error(
                        wh,
                        "\"$k\" requires \"keys\", \"click\" or a stimulus that collects a response ($(join(_TEST_ANSWERS, ", "))).",
                    )
                end
            end
        end
        n_responses = isempty(keys) && isempty(click) && isnothing(answer) ? 0 : 1
        if haskey(d, "responses")
            v = d["responses"]
            _test_isnum(v) && isinteger(v) && v >= 1 ||
                _test_error(wh, "responses must be a whole number ≥ 1.")
            n_responses = Int64(v)
        end
        correct =
            haskey(d, "correct") ?
            _test_step_correct(d["correct"], n_responses, keys, click, answer, wh) : missing
        until = 0
        if n_responses > 0
            i > open_until || _test_error(
                wh,
                "\"keys\", \"click\" and other responses are not allowed before the end of the previous response period (step $(names[open_until])).",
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
            n_responses == 0 &&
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
            haskey(d, "click") &&
                _test_error(wh, "\"click\" is not allowed with \"feedback\".")
            has_correct && i > open_until || _test_error(
                wh,
                "\"feedback\" must follow the end of a response period with \"correct\".",
            )
            fb = _test_table(d, "feedback", wh)
            _test_check_fields(fb, _TEST_OUTCOMES, "$wh, feedback")
            for (k, v) in fb
                feedback[k] = _test_show(v, e, row, cache, "$wh, feedback")
                any(s -> s.fields["type"] in _TEST_ANSWERS, feedback[k]) &&
                    _test_error(wh, "feedback cannot collect a response.")
            end
        end
        # drawn only if it is used: the order of the trials with a given seed stays the same in
        # experiments without random stimuli
        is_random = any(_test_is_random, Iterators.flatten((stimuli, values(feedback)...)))
        seed = is_random ? Int64(rand(rng, UInt32)) : 0
        push!(
            steps,
            _TestStep(
                names[i],
                stimuli,
                duration,
                frames,
                n_responses,
                keys,
                click,
                answer,
                correct,
                end_on_response,
                until,
                feedback,
                seed,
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
            steps = _test_steps([b], e, row, cache, rng, wh)
            isnothing(steps[1].answer) || _test_error(
                wh,
                "responses to a single screen are not saved: \"$(steps[1].answer.fields["type"])\" must be used in trials.",
            )
            push!(plan, _TestTrial(i, name, 0, row, steps))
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

# table of the trials, filled in during the test: a row for each response (also for those that are not
# given, if there may be more of them in a step), one row for a trial
# without responses; `rows`: first row of each trial of the plan
function _test_trials(plan::Vector{_TestTrial})::Tuple{DataFrame, Vector{Int64}}
    idx = Tuple{Int64, String, Int64}[] # trial, step, number of the response
    rows = zeros(Int64, length(plan))
    for (i, t) in enumerate(plan)
        rows[i] = length(idx) + 1
        t.trial == 0 && continue
        steps = [(i, s.name, k) for s in t.steps for k = 1:s.n_responses]
        isempty(steps) && push!(steps, (i, "", 0))
        append!(idx, steps)
    end
    df = DataFrame(;
        block = String[plan[x[1]].name for x in idx],
        trial = Int64[plan[x[1]].trial for x in idx],
        step = String[x[2] for x in idx],
        response_number = Int64[x[3] for x in idx],
    )
    for col in
        sort!(unique(reduce(vcat, [collect(keys(t.row)) for t in plan]; init = String[])))
        df[!, col] = identity.(Any[get(plan[i].row, col, missing) for (i, _, _) in idx])
    end
    n = length(idx)
    df[!, :onset] = Vector{Union{Missing, Float64}}(missing, n)
    df[!, :response] = Vector{Union{Missing, String}}(missing, n)
    df[!, :rt] = Vector{Union{Missing, Float64}}(missing, n)
    df[!, :response_duration] = Vector{Union{Missing, Float64}}(missing, n)
    df[!, :correct] = Vector{Union{Missing, Bool}}(missing, n)
    return (df, rows)
end

# --- resuming of a session (test_resume()) ---

# checksum of the table of the trials (FNV-1a, the same in all versions of Julia): the order of the
# trials and their conditions
function _test_checksum(trials::DataFrame)::String
    h = foldl(
        (h, x) -> (h ⊻ x) * 0x00000100000001b3,
        _test_csv(trials, true; bufsize = 2^22);
        init = 0xcbf29ce484222325,
    )
    return string(h; base = 16, pad = 16)
end

# unfinished session, described by any of its files
struct _TestSession
    name::String                # beginning of the names of the files, without the folder
    dir::String
    info::Dict{String, Any}
    experiment::String          # file of the experiment
    trial::Vector{Int64}        # column `trial` of the finished rows
end

function _test_session(file_name::String)::_TestSession
    base = replace(
        abspath(file_name),
        r"(_(info|trials|flips|keys|clicks|sounds|experiment|settings))?\.(csv|toml|json)$"i => "",
    )
    dir, name = splitdir(base)
    info_file = base * "_info.toml"
    isfile(info_file) || throw(ArgumentError("File $info_file not found."))
    info = _test_read(info_file)
    all(
        k -> haskey(info, k),
        ("experiment_file", "trials_checksum", "seed", "interrupted"),
    ) ||
        throw(ArgumentError("$info_file: not a session of test_run() that can be resumed."))

    # resumed twice: some of the trials would be presented again
    for f in readdir(dir)
        endswith(f, "_info.toml") || continue
        d = TOML.tryparsefile(joinpath(dir, f))
        d isa AbstractDict && get(d, "resumed_from", "") == name &&
            throw(
                ArgumentError("The session was already resumed: use $(joinpath(dir, f))."),
            )
    end

    # the experiment must be the same
    experiment = normpath(joinpath(dir, info["experiment_file"]))
    isfile(experiment) || throw(ArgumentError("Experiment file $experiment not found."))
    saved = base * "_experiment" * splitext(experiment)[2]
    isfile(saved) && read(saved) == read(experiment) || throw(
        ArgumentError(
            "$experiment is not the same as in the interrupted session ($saved): the session cannot be resumed.",
        ),
    )

    # finished rows of the trials
    trial = Int64[]
    file = base * "_trials.csv"
    if isfile(file)
        x = read(file)
        # the last row may be incomplete after a power failure
        x = x[1:something(findlast(==(UInt8('\n')), x), 0)]
        isempty(x) ||
            (trial = Int64.(CSV.read(IOBuffer(x), DataFrame; select = ["trial"]).trial))
    end
    # stopped with ESC: the last trial in the file may be unfinished
    info["interrupted"] || (trial = trial[1:min(end, info["n_finished"])])
    return _TestSession(name, dir, info, experiment, trial)
end

# trials left when the first `n` rows of the table are finished, as indices of the plan, and the
# number of rows of the trials that will not be repeated; `rows`: see _test_trials()
function _test_left(
    plan::Vector{_TestTrial},
    rows::Vector{Int64},
    n_rows::Int64,
    n::Int64,
)::Tuple{Vector{Int64}, Int64}
    last_row(i) = (i < length(plan) ? rows[i + 1] : n_rows + 1) - 1
    done = findlast(i -> plan[i].trial > 0 && last_row(i) <= n, eachindex(plan))
    isnothing(done) && return (collect(eachindex(plan)), 0)
    last_row(done) == n_rows &&
        throw(ArgumentError("All trials of the session were finished."))
    left = collect((done + 1):length(plan))
    # in the middle of a block: the screens before it (e.g. instructions) are shown again, so that
    # the trials do not start without a warning
    t = plan[left[1]].trial
    if t > 1
        i = left[1] - t
        while i >= 1 && plan[i].trial == 0
            pushfirst!(left, i)
            i -= 1
        end
    end
    return (left, last_row(done))
end

# --- settings of the computer ---

function _test_settings(
    file_name::String,
)::@NamedTuple{
    number::Int64,
    size_cm::Union{Nothing, Vector{Float64}},
    distance_cm::Union{Nothing, Float64},
    gamma::Union{Nothing, Vector{Float64}},
    sound_device::String,
    sound_latency::Float64,
    sound_output_delay::Float64,
    sound_calibration::Union{Nothing, Tuple{Float64, Float64}},
}
    d = file_name == "" ? Dict{String, Any}() : _test_read(file_name)
    wh = basename(file_name)
    _test_check_fields(d, ("monitor", "sound"), wh)
    s = _test_table(d, "sound", wh)
    _test_check_fields(
        s,
        ("device", "latency", "output_delay", "calibration"),
        "$wh, sound",
    )
    device = _test_string(s, "device", "$wh, sound", "")
    latency = _test_positive(s, "latency", "$wh, sound")
    output_delay = get(s, "output_delay", 0)
    _test_isnum(output_delay) && abs(output_delay) <= 1 ||
        _test_error("$wh, sound", "output_delay must be a number, -1 to 1, in seconds.")
    cal = get(s, "calibration", nothing)
    if !isnothing(cal)
        cal isa AbstractVector && length(cal) == 2 && all(_test_isnum, cal) &&
        cal[1] <= 0 ||
            _test_error(
                "$wh, sound",
                "calibration must be [level, spl]: level ≤ 0 of a tone, its dB SPL.",
            )
        cal = (Float64(cal[1]), Float64(cal[2]))
    end
    m = _test_table(d, "monitor", wh)
    wh *= ", monitor"
    _test_check_fields(m, ("number", "size_cm", "distance_cm", "gamma"), wh)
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
    gamma = get(m, "gamma", nothing)
    if !isnothing(gamma)
        gamma = try
            _test_check_gamma(gamma)
        catch err
            _test_error(wh, err.msg)
        end
    end
    return (
        number             = Int64(number),
        size_cm            = isnothing(size) ? nothing : Float64.(size),
        distance_cm        = isnothing(dist) ? nothing : Float64(dist),
        gamma              = gamma,
        sound_device       = device,
        sound_latency      = isnothing(latency) ? _TEST_SOUND_LATENCY : latency,
        sound_output_delay = Float64(output_delay),
        sound_calibration  = cal,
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

# outline of an ellipse, or of its sector between the angles `a` (degrees), in pixels
function _test_ellipse(
    x::Real,
    y::Real,
    rx::Real,
    ry::Real;
    a::Tuple{Real, Real} = (0, 360),
)::Vector{GLMakie.Point2f}
    # sides of about 1 px; a full ellipse is not closed twice
    n = clamp(ceil(Int64, 2 * pi * max(rx, ry) * (a[2] - a[1]) / 360), 16, 720)
    t = range(a[1], a[2]; length = n + 1)[1:(a[2] - a[1] == 360 ? n : n + 1)]
    return [GLMakie.Point2f(x + rx * cosd(i), y + ry * sind(i)) for i in t]
end

# outlines of the parts of a fixation centered at (x, y), in pixels; `size`: diameter;
# `width`: of the lines of the cross, or diameter of the central dot of the bull's eye
function _test_fixation(
    style::String,
    x::Real,
    y::Real,
    size::Real,
    width::Real,
)::Vector{Vector{GLMakie.Point2f}}
    r = size / 2
    style == "dot" && return [_test_ellipse(x, y, r, r)]
    if style == "cross"
        # edges at whole pixels: sharp, and the same width of both lines
        x, y = round(x), round(y)
        r = max(1, round(r))
        g = max(1, round(width / 2))
        c = [
            (-g, -r), (g, -r), (g, -g), (r, -g), (r, g), (g, g),
            (g, r), (-g, r), (-g, g), (-r, g), (-r, -g), (-g, -g),
        ]
        return [[GLMakie.Point2f(x + i, y + j) for (i, j) in c]]
    end
    # bull's eye with a cross hair (Thaler et al. 2013): the cross is left empty, so that the
    # background is visible also above other stimuli
    g = width / 2
    a = asind(g / r)
    parts = [_test_ellipse(x, y, g, g)]
    for (k, (i, j)) in enumerate(((1, 1), (-1, 1), (-1, -1), (1, -1)))
        q = 90 * (k - 1)
        arc = _test_ellipse(x, y, r, r; a = (q + a, q + 90 - a))
        push!(parts, pushfirst!(arc, GLMakie.Point2f(x + i * g, y + j * g)))
    end
    return parts
end

# points of a rectangle, circle, polygon or line, in pixels
function _test_points(f::Dict{String, Any}, units::NamedTuple)::Vector{GLMakie.Point2f}
    type = f["type"]
    x, y = units.position.(f["position"])
    # around (0, 0), then rotated and moved to its position
    pts = if type == "rectangle"
        a, b = units.length.(length(f["size"]) == 1 ? f["size"][[1, 1]] : f["size"]) ./ 2
        [(-a, -b), (a, -b), (a, b), (-a, b)]
    elseif type == "circle"
        a, b = units.length.(length(f["size"]) == 1 ? f["size"][[1, 1]] : f["size"]) ./ 2
        Tuple.(_test_ellipse(0, 0, a, b))
    else
        [Tuple(units.length.(p)) for p in f["points"]]
    end
    c, s = cosd(f["angle"]), sind(f["angle"])
    return [GLMakie.Point2f(x + c * a - s * b, y + s * a + c * b) for (a, b) in pts]
end

# outlines of the parts of a shape and the width of its lines, in pixels
function _test_shape_parts(
    scene::GLMakie.Scene,
    f::Dict{String, Any},
    units::NamedTuple,
)::Tuple{Vector{Vector{GLMakie.Point2f}}, Float64}
    # default width of the lines: 2 pixels
    lw = isnothing(f["line_width"]) ? 2.0 : units.length(f["line_width"])
    f["type"] == "fixation" || return ([_test_points(f, units)], lw)
    # default: 1/30 of the height of the window
    d = isnothing(f["size"]) ? size(scene)[2] / 30 : units.length(f["size"])
    if isnothing(f["line_width"])
        lw = f["style"] == "bullseye" ? d / 3 : d / 6
    end
    lw < d || throw(ArgumentError("Fixation: line_width must be < size."))
    x, y = units.position.(f["position"])
    return (_test_fixation(f["style"], x, y, d, lw), lw)
end

# picture of a shape with smoothed edges and the position of its lower left corner, for shapes that
# are partly transparent: the outline of the plots of Makie overlaps the inside, which would be visible
function _test_shape_picture(
    scene::GLMakie.Scene,
    f::Dict{String, Any},
    units::NamedTuple,
)::Tuple{Matrix{GLMakie.RGBAf}, NTuple{2, Float64}}
    parts, lw = _test_shape_parts(scene, f, units)
    is_line = f["type"] == "line"
    fill = GLMakie.to_color(f["color"])
    line =
        is_line ? fill :
        isnothing(get(f, "line_color", nothing)) ? nothing :
        GLMakie.to_color(f["line_color"])
    pts = reduce(vcat, parts)
    margin = isnothing(line) ? 1 : lw / 2 + 1
    x0, y0 = floor.(Int64, (minimum(first, pts), minimum(last, pts)) .- margin)
    x1, y1 = ceil.(Int64, (maximum(first, pts), maximum(last, pts)) .+ margin)
    img = Matrix{GLMakie.RGBAf}(undef, x1 - x0, y1 - y0)
    Threads.@threads for j in axes(img, 2)
        for i in axes(img, 1)
            x, y = x0 + i - 0.5, y0 + j - 0.5
            # distance from the edge, > 0: inside
            d = maximum(p -> _test_edge(p, x, y, !is_line), parts)
            a = is_line ? 0.0 : clamp(d + 0.5, 0, 1) * fill.alpha
            c = GLMakie.RGBf(fill.r, fill.g, fill.b)
            if !isnothing(line)
                b = clamp(lw / 2 - abs(d) + 0.5, 0, 1) * line.alpha
                o = b + a * (1 - b)
                o > 0 &&
                    (c = (GLMakie.RGBf(line.r, line.g, line.b) * b + c * (a * (1 - b))) / o)
                a = o
            end
            img[i, j] = GLMakie.RGBAf(c.r, c.g, c.b, a)
        end
    end
    return (img, (Float64(x0), Float64(y0)))
end

# distance of the point from the edges of a polygon (> 0: inside) or from a line (≤ 0)
function _test_edge(
    pts::Vector{GLMakie.Point2f},
    x::Float64,
    y::Float64,
    is_closed::Bool,
)::Float64
    d = Inf
    for i in eachindex(pts)
        i == 1 && !is_closed && continue
        x1, y1 = pts[i == 1 ? end : i - 1]
        x2, y2 = pts[i]
        l = (x2 - x1)^2 + (y2 - y1)^2
        t = l == 0 ? 0.0 : clamp(((x - x1) * (x2 - x1) + (y - y1) * (y2 - y1)) / l, 0, 1)
        d = min(d, (x - x1 - t * (x2 - x1))^2 + (y - y1 - t * (y2 - y1))^2)
    end
    return is_closed && _test_inside(pts, x, y) ? sqrt(d) : -sqrt(d)
end

# area of a stimulus that can be clicked: the shape, the ellipse of a circular mask, otherwise the
# rectangle around the stimulus
function _test_outline(
    w::TESTWINDOW,
    s::_TestStimulus,
    units::NamedTuple,
)::Vector{GLMakie.Point2f}
    f = s.fields
    f["type"] in ("rectangle", "circle", "polygon", "line") && return _test_points(f, units)
    if f["type"] == "dots"
        # the field, also without dots
        x, y = units.position.(f["position"])
        rx, ry = units.length.(length(f["size"]) == 1 ? f["size"][[1, 1]] : f["size"]) ./ 2
        return f["mask"] == "circle" ? _test_ellipse(x, y, rx, ry) :
               GLMakie.Point2f[
            (x - rx, y - ry),
            (x + rx, y - ry),
            (x + rx, y + ry),
            (x - rx, y + ry),
        ]
    end
    # coordinates of the window => from its center
    b = GLMakie.Makie.boundingbox(s.plot, :pixel)
    x, y = b.origin[1:2] .- size(w.scene) ./ 2 .+ b.widths[1:2] ./ 2
    rx, ry = b.widths[1:2] ./ 2
    f["type"] == "fixation" || get(f, "mask", "") == "circle" ?
    (return _test_ellipse(x, y, rx, ry)) :
    return GLMakie.Point2f[
        (x - rx, y - ry), (x + rx, y - ry), (x + rx, y + ry), (x - rx, y + ry),
    ]
end

# is the point inside the polygon?
function _test_inside(pts::Vector{GLMakie.Point2f}, x::Float64, y::Float64)::Bool
    is_in = false
    j = length(pts)
    for i in eachindex(pts)
        (x1, y1), (x2, y2) = pts[i], pts[j]
        (y1 > y) != (y2 > y) && x < (x2 - x1) * (y - y1) / (y2 - y1) + x1 &&
            (is_in = !is_in)
        j = i
    end
    return is_in
end

# create the plot of a shape (hidden)
function _test_shape(
    scene::GLMakie.Scene,
    f::Dict{String, Any},
    units::NamedTuple,
)::GLMakie.AbstractPlot
    type = f["type"]
    parts, lw = _test_shape_parts(scene, f, units)
    if type == "fixation"
        # the edges of the cross are sharp, the others smoothed by a thin line
        return GLMakie.poly!(
            scene,
            GLMakie.Polygon.(parts);
            color = f["color"],
            strokecolor = f["color"],
            strokewidth = f["style"] == "cross" ? 0 : 1,
            visible = false,
        )
    end

    pts = parts[1]
    type == "line" && return GLMakie.lines!(
        scene,
        pts;
        color = f["color"],
        linewidth = lw,
        visible = false,
    )
    # edges of upright rectangles at whole pixels
    is_sharp = type == "rectangle" && f["angle"] % 90 == 0
    is_sharp && (pts = [GLMakie.Point2f(round.(p)) for p in pts])
    has_line = !isnothing(f["line_color"])
    return GLMakie.poly!(
        scene,
        GLMakie.Polygon(pts);
        color = f["color"],
        # without an outline: thin line of the same color that smooths the edges
        strokecolor = has_line ? f["line_color"] : f["color"],
        strokewidth = has_line ? lw : is_sharp ? 0 : 1,
        visible = false,
    )
end

# size of a pattern: even numbers of pixels, symmetric around the center
function _test_pattern_dims(f::Dict{String, Any}, units::NamedTuple)::NTuple{2, Int64}
    px = units.length.(length(f["size"]) == 1 ? f["size"][[1, 1]] : f["size"])
    nx, ny = max.(2, 2 .* round.(Int64, px ./ 2))
    return (nx, ny)
end

# spatial frequency of a grating, cycles per pixel
function _test_pattern_frequency(f::Dict{String, Any}, units::NamedTuple)::Float64
    sf = f["spatial_frequency"] / units.length(1.0)
    sf <= 0.5 || throw(
        ArgumentError(
            "$(f["type"]): spatial_frequency must be ≤ $(round(units.length(1.0) / 2; sigdigits = 3)) on this monitor (2 pixels per cycle).",
        ),
    )
    return sf
end

# SD of the mask in pixels; `dims`: size of the stimulus
_test_mask_sd(f::Dict{String, Any}, units::NamedTuple, dims)::Float64 =
    isnothing(f["sd"]) ? minimum(dims) / 8 : units.length(f["sd"])

# picture of a grating, Gabor patch, checkerboard or noise, x × y, in pixels; the opacity is the
# mask; `reversed`: the other phase of the pattern reversal
function _test_pattern(
    f::Dict{String, Any},
    units::NamedTuple,
    background;
    reversed::Bool = false,
)::Matrix{GLMakie.RGBAf}
    type = f["type"]
    m, d = _test_pattern_colors(f, background, type)
    nx, ny = _test_pattern_dims(f, units)
    # centers of the pixels
    x, y = (1:nx) .- (nx + 1) / 2, (1:ny) .- (ny + 1) / 2

    # pattern, -1 to 1
    p = if type == "checkerboard" && !isnothing(f["sectors"])
        # radial; the first sector starts at the right horizontal line, counterclockwise
        r = [2 * hypot(i / nx, j / ny) for i in x, j in y]
        k = [
            floor(Int64, mod(atan(j / ny, i / nx), 2pi) / 2pi * f["sectors"]) for
            i in x, j in y
        ]
        n = if isnothing(f["rings"])
            # width proportional to the distance from the center, equal to that of the sectors
            [floor(Int64, log(i) / log1p(2pi / f["sectors"])) for i in r]
        else
            [floor(Int64, i * f["rings"]) for i in r]
        end
        ifelse.(iseven.(k .+ n), 1.0, -1.0)
    elseif type == "checkerboard"
        c = max(1, round(Int64, units.length(f["check"])))
        [iseven(fld(i, c) + fld(j, c)) ? 1.0 : -1.0 for i in x, j in y]
    elseif type == "noise"
        c = max(1, round(Int64, units.length(f["element"])))
        rng = Random.Xoshiro(f["seed"])
        dims = (cld(nx, c), cld(ny, c))
        v = if f["style"] == "binary"
            rand(rng, (-1.0, 1.0), dims)
        elseif f["style"] == "uniform"
            2 .* rand(rng, dims...) .- 1
        else
            # contrast: SD; not beyond the extreme colors
            clamp.(randn(rng, dims...), -1 / f["contrast"], 1 / f["contrast"])
        end
        [v[cld(i, c), cld(j, c)] for i = 1:nx, j = 1:ny]
    else
        sf = _test_pattern_frequency(f, units)
        s, c = sincosd(f["angle"])
        # 1e-9: the same sign in all pixels of an edge of the square wave
        w = [cosd(360 * sf * (i * c + j * s) + f["phase"]) for i in x, j in y]
        f["wave"] == "square" ? ifelse.(w .>= -1e-9, 1.0, -1.0) : w
    end
    p .*= reversed ? -f["contrast"] : f["contrast"]

    # mask
    a = if f["mask"] == "gauss"
        sd = isnothing(f["sd"]) ? min(nx, ny) / 8 : units.length(f["sd"])
        [exp(-(i^2 + j^2) / (2 * sd^2)) for i in x, j in y]
    elseif f["mask"] == "circle"
        # edge smoothed over 1 pixel
        r = min(nx, ny) / 2
        [clamp((1 - hypot(2 * i / nx, 2 * j / ny)) * r + 0.5, 0.0, 1.0) for i in x, j in y]
    else
        ones(nx, ny)
    end
    return [GLMakie.RGBAf(clamp.(m .+ v .* d, 0, 1)..., q) for (v, q) in zip(p, a)]
end

# frames of `n` cycles per second (`name`: flicker or reversal); an error if it is not a whole
# number: the frequency would be different or irregular
function _test_cycle(rate::Float64, freq::Float64, name::String, n_min::Int64)::Int64
    n = max(n_min, round(Int64, rate / freq))
    # tolerance: e.g. 59.94 instead of 60 Hz
    if abs(rate / (n * freq) - 1) > 0.005
        k = max(n_min, floor(Int64, rate / freq))
        f = unique(round.(rate ./ (k + 1, k); digits = 2))
        throw(
            ArgumentError(
                "$name = $freq is not possible at the refresh rate of $(round(rate; digits = 2)) Hz: a cycle must be a whole number of frames; the closest: $(join(f, ", ")).",
            ),
        )
    end
    return n
end

# control of a list of options, scale or text field, and its button, if there is one
function _test_answer_controls(
    w::TESTWINDOW,
    f::Dict{String, Any},
    units::NamedTuple,
)::Vector{TESTCONTROL}
    type = f["type"]
    position = Tuple(units.position.(f["position"]))
    # default sizes: parts of the height of the window
    h = size(w.scene)[2]
    font_size = isnothing(f["font_size"]) ? h / 36 : units.length(f["font_size"])
    dims =
        !isnothing(f["size"]) ? Tuple(units.length.(f["size"])) :
        type == "choice" ? (h / 5, h / 15) :
        type == "scale" ? (0.8 * h, h / 20) : (0.8 * h, h / 15)
    label, font = f["label"], f["font"]
    if type == "choice"
        gap = isnothing(f["gap"]) ? h / 200 : units.length(f["gap"])
        c = test_choice!(
            w, f["options"];
            label, selected = 0, position, size = dims, columns = f["columns"], gap,
            font, font_size,
        )
    elseif type == "scale"
        c = test_scale!(
            w;
            label, range = Tuple(f["range"]), step = f["step"], labels = f["labels"],
            position,
            size = dims, font, font_size, color = f["color"],
        )
    else
        c = test_input!(
            w;
            label, characters = f["characters"], max_length = f["max_length"], position,
            size = dims, font, font_size,
        )
    end
    f["confirm"] == "" && return [c]
    # below the control and the labels of the scale
    y = minimum(b -> b.origin[2], c.boxes) - 2 * font_size
    if type == "scale" && !isempty(f["labels"])
        n = maximum(l -> count('\n', l), f["labels"]) + 1
        y -= 1.5 * n * font_size
    end
    b = test_button!(
        w, f["confirm"];
        position = (position[1], y - font_size), size = (h / 6, 2 * font_size), font,
        font_size,
    )
    return [c, b]
end

# image in the window; `dims`: its size in pixels
function _test_image!(
    w::TESTWINDOW,
    img::AbstractMatrix,
    corner::NTuple{2, Real},
    dims::NTuple{2, Real};
    interpolate::Bool = false,
)::GLMakie.Image
    x, y = corner
    return GLMakie.image!(
        w.scene, (x, x + dims[1]), (y, y + dims[2]), img; interpolate, visible = false,
    )
end

# mask and opacity of an image shown with the size `dims`, in pixels
function _test_mask_image(
    img::AbstractMatrix,
    f::Dict{String, Any},
    dims::NTuple{2, Real},
    units::NamedTuple,
)::Matrix{GLMakie.RGBAf}
    nx, ny = size(img)
    sd = _test_mask_sd(f, units, dims)
    return map(CartesianIndices(img)) do k
        c = GLMakie.RGBAf(img[k])
        # from the center, in pixels of the screen
        x, y = ((k[1] - 0.5) / nx - 0.5) * dims[1], ((k[2] - 0.5) / ny - 0.5) * dims[2]
        a = if f["mask"] == "circle"
            clamp((1 - hypot(2 * x / dims[1], 2 * y / dims[2])) * minimum(dims) / 2 + 0.5, 0, 1)
        elseif f["mask"] == "gauss"
            exp(-(x^2 + y^2) / (2 * sd^2))
        else
            1
        end
        return GLMakie.RGBAf(c.r, c.g, c.b, c.alpha * a * f["opacity"])
    end
end

# create the plots of a stimulus (hidden) or the samples of a sound; `images`: content of the files
function _test_plot!(
    w::TESTWINDOW,
    s::_TestStimulus,
    images::Dict{String, Any},
    units::NamedTuple,
)::Nothing
    f = s.fields
    type = f["type"]
    if type == "sound"
        wav = haskey(f, "file") ? get(images, f["file"], nothing) : nothing
        s.sound = _test_sound(w, f, wav)
        return nothing
    elseif type in _TEST_ANSWERS
        s.controls = _test_answer_controls(w, f, units)
        return nothing
    end
    x, y = units.position.(f["position"])
    s.rate = w.refresh_rate
    m = f["motion"]
    is_moving = !isnothing(m)
    is_moving && (
        s.motion = (
            velocity  = units.length(1.0) .* m.velocity,
            amplitude = map(units.position, m.amplitude),
            frequency = m.frequency,
            phase     = m.phase,
        )
    )
    opacity = f["opacity"]
    is_sin = !isnothing(f["flicker"]) && f["flicker_wave"] == "sin"
    is_sin && (
        s.flicker = (
            _test_check_rate(s.rate, f["flicker"], "flicker"),
            deg2rad(f["flicker_phase"]),
        )
    )
    # largest opacity during the flicker
    s.color = GLMakie.RGBAf(0, 0, 0, opacity)
    angle = deg2rad(get(f, "angle", 0.0))
    is_turned = type in ("text", "image", "movie") && mod(angle, 2pi) != 0
    center = (x, y)

    if type == "text"
        c = GLMakie.to_color(f["color"])
        s.color = GLMakie.RGBAf(c.r, c.g, c.b, GLMakie.Makie.Colors.alpha(c) * opacity)
        s.plot = GLMakie.text!(
            w.scene,
            x,
            y;
            text = f["text"],
            # default: 1/20 of the height of the window
            fontsize      = isnothing(f["size"]) ? size(w.scene)[2] / 20 : units.length(f["size"]),
            font          = something(f["font"], :regular),
            color         = s.color,
            align         = (:center, :center),
            justification = :center,
            visible       = false,
        )
    elseif type in ("image", "movie")
        img = type == "movie" ? images[f["file"]].frames[1] : rotr90(images[f["file"]])
        nx, ny = size(img)
        # default: 1 pixel of the image = 1 pixel of the screen
        px = isnothing(f["size"]) ? (nx, ny) : Tuple(units.length.(f["size"]))
        length(px) == 1 && (px = (px[1], px[1] * ny / nx))
        # edges at whole pixels
        corner = round.((x - px[1] / 2, y - px[2] / 2))
        center = corner .+ px ./ 2
        interpolate = !isnothing(f["size"]) || is_moving || is_turned
        is_plain = f["mask"] == "none" && opacity == 1 && !is_sin
        if type == "movie"
            s.movie = images[f["file"]]
            s.plot = _test_image!(w, img, corner, px; interpolate)
            s.texture = w.screen.cache[objectid(s.plot)].uniforms[:image]
            is_plain || (
                s.uniforms = _test_shader!(
                    w, s.plot, px;
                    mask = _TEST_MASKS[f["mask"]],
                    mask_sd = Float32(_test_mask_sd(f, units, px)),
                    opacity = Float32(opacity),
                )
            )
        else
            if !is_plain || is_turned
                img = _test_mask_image(img, f, px, units)
                s.color = GLMakie.RGBAf(0, 0, 0, 1)
            end
            if is_turned
                # transparent border: smooth edges
                inner = img
                img = map(CartesianIndices((0:(nx + 1), 0:(ny + 1)))) do k
                    i, j = Tuple(k)
                    c = inner[clamp(i, 1, nx), clamp(j, 1, ny)]
                    is_border = i in (0, nx + 1) || j in (0, ny + 1)
                    return GLMakie.RGBAf(c.r, c.g, c.b, is_border ? 0 : c.alpha)
                end
                img = collect(img)
                d = px ./ (nx, ny)
                corner, px = corner .- d, px .+ 2 .* d
            end
            s.plot = _test_image!(w, img, corner, px; interpolate)
            is_sin && (s.uniforms = _test_shader!(w, s.plot, px))
        end
    elseif type in _TEST_PATTERNS
        dims = _test_pattern_dims(f, units)
        corner = round.((x, y) .- dims ./ 2)
        background = w.scene.backgroundcolor[]
        if get(f, "drift", 0.0) != 0 || !isnothing(get(f, "rate", nothing))
            # calculated by the graphics card
            s.plot = _test_image!(w, fill(GLMakie.RGBAf(0, 0, 0, 1), 2, 2), corner, dims)
            color_mean, color_amplitude = _test_pattern_colors(f, background, type)
            s.uniforms = _test_shader!(
                w, s.plot, dims;
                mask = _TEST_MASKS[f["mask"]],
                mask_sd = Float32(_test_mask_sd(f, units, dims)),
                opacity = Float32(opacity), color_mean = GLMakie.Vec3f(color_mean...),
                color_amplitude = GLMakie.Vec3f(color_amplitude...),
                contrast = Float32(f["contrast"]),
            )
            if type == "noise"
                s.hold = _test_cycle(s.rate, f["rate"], "rate", 1)
                isnothing(f["seed"]) || (s.seed = f["seed"])
                s.uniforms[:kind] = Int32(2)
                s.uniforms[:element] =
                    Float32(max(1, round(Int64, units.length(f["element"]))))
                s.uniforms[:noise_style] = Int32(findfirst(==(f["style"]), _TEST_NOISE) - 1)
            else
                s.drift = _test_check_rate(s.rate, f["drift"], "drift")
                s.phase = f["phase"] / 360
                s.uniforms[:kind] = Int32(1)
                s.uniforms[:is_square] = Int32(f["wave"] == "square")
                s.uniforms[:frequency] = GLMakie.Vec2f(
                    (_test_pattern_frequency(f, units) .* reverse(sincosd(f["angle"])))...,
                )
            end
        else
            picture = function (reversed)
                img = _test_pattern(f, units, background; reversed = reversed)
                opacity < 1 &&
                    (img = [GLMakie.RGBAf(c.r, c.g, c.b, c.alpha * opacity) for c in img])
                return _test_image!(w, img, corner, dims; interpolate = is_moving)
            end
            s.plot = picture(false)
            s.color = GLMakie.RGBAf(0, 0, 0, 1)
            is_sin && (s.uniforms = _test_shader!(w, s.plot, dims))
            if !isnothing(f["reversal"])
                s.period = 2 * _test_cycle(s.rate, f["reversal"], "reversal", 1)
                s.reversed = picture(true)
            end
        end
    elseif type == "dots"
        _test_plot_dots!(w, s, (x, y), units)
    elseif opacity < 1 || is_sin
        img, corner = _test_shape_picture(w.scene, f, units)
        opacity < 1 &&
            (img = [GLMakie.RGBAf(c.r, c.g, c.b, c.alpha * opacity) for c in img])
        s.plot = _test_image!(w, img, corner, size(img); interpolate = is_moving)
        s.color = GLMakie.RGBAf(0, 0, 0, 1)
        is_sin && (s.uniforms = _test_shader!(w, s.plot, size(img)))
    else
        s.plot = _test_shape(w.scene, f, units)
    end
    isnothing(f["flicker"]) || is_sin ||
        (s.period = _test_cycle(s.rate, f["flicker"], "flicker", 2))

    s.outline = _test_outline(w, s, units)
    if is_turned
        if type == "text"
            s.plot.rotation = angle
        else
            GLMakie.origin!(s.plot, center..., 0)
            GLMakie.rotate!(s.plot, angle)
        end
        c = GLMakie.Point2f(center...)
        si, co = sincos(angle)
        s.outline = map(s.outline) do p
            a, b = p - c
            return c + GLMakie.Point2f(co * a - si * b, si * a + co * b)
        end
    end
    return nothing
end

# frequency in Hz that can be shown at the refresh rate
function _test_check_rate(rate::Float64, f::Float64, name::String)::Float64
    abs(f) <= rate / 2 || throw(
        ArgumentError(
            "$name = $f is not possible at the refresh rate of $(round(rate; digits = 2)) Hz: at least 2 frames per cycle are required.",
        ),
    )
    return f
end

# create the plot of random dots
function _test_plot_dots!(
    w::TESTWINDOW,
    s::_TestStimulus,
    center::NTuple{2, Real},
    units::NamedTuple,
)::Nothing
    f = s.fields
    dims = units.length.(length(f["size"]) == 1 ? f["size"][[1, 1]] : f["size"])
    is_circle = f["mask"] == "circle"
    # the dots move in the rectangle around the ellipse
    n = round(Int64, f["number"] * (is_circle ? 4 / pi : 1))
    d = _TestDots(
        GLMakie.Point2f(center...), Tuple(dims ./ 2), is_circle,
        round(Int64, f["coherence"] * n),
        deg2rad(f["direction"]), units.length(1.0) * f["speed"] / s.rate,
        isnothing(f["lifetime"]) ? 0 : max(1, round(Int64, f["lifetime"] * s.rate)),
        f["noise"] == "position", f["signal"] == "different", fill((0.0, 0.0), n),
        zeros(n),
        zeros(Int64, n), collect(1:n), Random.Xoshiro(0), 0,
    )
    isnothing(f["seed"]) || (s.seed = f["seed"])
    _test_dots_start!(d, s.seed)
    s.dots = d
    c = GLMakie.to_color(f["color"])
    s.color = GLMakie.RGBAf(c.r, c.g, c.b, GLMakie.Makie.Colors.alpha(c) * f["opacity"])
    s.plot = GLMakie.scatter!(
        w.scene,
        _test_dots_points(d);
        marker = GLMakie.Circle,
        markersize = isnothing(f["dot_size"]) ? 3 : units.length(f["dot_size"]),
        color = s.color,
        strokewidth = 0,
        visible = false,
    )
    return nothing
end

# plots of the stimuli; the later ones are drawn above the earlier ones
function _test_plots(stimuli::Vector{_TestStimulus})::Vector{GLMakie.AbstractPlot}
    for (i, s) in enumerate(stimuli)
        z = Float64(i)
        for p in (s.plot, s.reversed)
            isnothing(p) && continue
            GLMakie.translation(p)[][3] == z || GLMakie.translate!(p, 0, 0, z)
        end
    end
    plots = GLMakie.AbstractPlot[
        p for s in stimuli for p in (s.plot, s.reversed) if !isnothing(p)
    ]
    for s in stimuli, c in s.controls
        append!(plots, c.plots)
    end
    return plots
end

_test_sounds(stimuli::Vector{_TestStimulus})::Vector{TESTSOUND} =
    TESTSOUND[s.sound for s in stimuli if !isnothing(s.sound)]

# responses of a step given since the time `from`: name and row in `w.keys`; the names of the clicked
# stimuli are written to `w.clicks`
function _test_responses!(
    w::TESTWINDOW,
    s::_TestStep,
    from::Float64,
)::Vector{Tuple{String, Int64}}
    out = Tuple{String, Int64}[]
    k = w.keys.key::Vector{String}
    t = w.keys.time::Vector{Float64}
    for i = searchsortedfirst(t, from):length(t)
        length(out) == s.n_responses && break
        if k[i] == "mouse_left" && !isempty(s.click)
            # logged at the same time
            j = searchsortedfirst(w.clicks.time::Vector{Float64}, t[i])
            if j <= nrow(w.clicks)
                x, y = w.clicks.x[j]::Float64, w.clicks.y[j]::Float64
                # the later stimuli are drawn above the earlier ones
                # moving ones: where they were at that time, or when they disappeared
                e = searchsortedlast(w.events.onset::Vector{Float64}, from)
                d = e == 0 ? NaN : w.events.duration[e]::Float64
                n = floor(Int64, min(t[i] - from, isnan(d) ? Inf : d) * w.refresh_rate)
                c = findlast(s.click) do c
                    dx, dy = _test_offset(c[2], max(0, n))
                    return _test_inside(c[2].outline, x - dx, y - dy)
                end
                if !isnothing(c)
                    w.clicks.control[j] = s.click[c][1]
                    push!(out, (s.click[c][1], i))
                    continue
                end
            end
        end
        _test_is_key(s.keys, k[i]) && push!(out, (k[i], i))
    end
    return out
end

# responses in a rehearsal: they compile the code that handles them, which would otherwise delay the
# frames after the first response
function _test_rehearse!(
    @nospecialize(react!::Function),
    w::TESTWINDOW,
    s::_TestStep,
)::Nothing
    for k in s.keys
        _test_key!(w, k == "any" ? "space" : k)
    end
    click = function (x, y)
        t = _test_time(w)
        push!(w.clicks, ("left", x, y, t, ""))
        _test_key!(w, "mouse_left", t)
        return nothing
    end
    for c in s.click
        p = sum(c[2].outline) ./ length(c[2].outline)
        click(Float64(p[1]), Float64(p[2]))
    end
    isnothing(s.answer) && return nothing
    controls = s.answer.controls
    isnothing(w.typed) || append!(w.typed, [('a', _test_time(w)), ('\b', _test_time(w))])
    for c in controls
        b = c.boxes[1]
        click(Float64.(b.origin .+ b.widths ./ 2)...)
    end
    # drawn as in the test, with the changed controls
    plots = _test_plots(s.stimuli)
    foreach(p -> p.visible = true, plots)
    react!(1)
    _test_flip!(w)
    isnothing(w.typed) || push!(w.typed, ('\r', _test_time(w)))
    # the button is enabled now
    b = controls[end].boxes[1]
    click(Float64.(b.origin .+ b.widths ./ 2)...)
    react!(2)
    _test_flip!(w)
    foreach(p -> p.visible = false, plots)
    return nothing
end

# react to the answers in a list of options, on a scale or in a text field
function _test_react_answer!(
    w::TESTWINDOW,
    controls::Vector{TESTCONTROL},
    ends::Vector{TESTCONTROL},
    s::_TestReact,
    i::Int64,
)::Nothing
    # without an answer the button does nothing
    c = controls[1]
    if length(controls) == 2
        is_ready = _test_control_value(c) != ""
        controls[2].enabled == is_ready || test_enable!(controls[2], is_ready)
    end
    _test_react!((x, y) -> nothing, w, controls, ends, s, i)
    return nothing
end

# write the responses of a step to `w.trials`, from the row `row` (0: single screen, not written);
# returns the outcome for feedback
function _test_score!(
    w::TESTWINDOW,
    s::_TestStep,
    row::Int64,
    onset::Float64,
    answer::_TestReact,
)::String
    if isnothing(s.answer)
        r = _test_responses!(w, s, onset)
        n = length(r)
        is_correct = !ismissing(s.correct)
        for i = 1:s.n_responses
            is_ok = missing
            if !ismissing(s.correct)
                is_ok = (i <= n ? r[i][1] : "") == s.correct[i]
                is_correct &= is_ok
            end
            row > 0 || continue
            q = row + i - 1
            w.trials[q, :correct] = is_ok
            i <= n || continue
            name, k = r[i]
            w.trials[q, :response] = name
            w.trials[q, :rt] = w.keys.time[k]::Float64 - onset
            h = findfirst(h -> h[2] == k, w.held)
            if isnothing(h)
                d = w.keys.duration[k]::Float64
                isnan(d) || (w.trials[q, :response_duration] = d)
            else
                # written after the release
                w.held[h] = (w.held[h][1], k, q)
            end
        end
        return is_correct ? "correct" : n == 0 ? "missed" : "incorrect"
    end

    # not confirmed: the last state of the control, without `rt`
    x = _test_control_value(s.answer.controls[1])
    is_ok =
        ismissing(s.correct) ? missing :
        lowercase(x) == lowercase(strip(s.correct[1]))
    if row > 0
        x == "" || (w.trials[row, :response] = x)
        isnothing(answer.ended) || (w.trials[row, :rt] = answer.time - onset)
        w.trials[row, :correct] = is_ok
    end
    return isequal(is_ok, true) ? "correct" : x == "" ? "missed" : "incorrect"
end

# present a trial and score its responses in `w.trials`, from its row `row`; `next`: the next trial
function _test_run_trial!(
    w::TESTWINDOW,
    t::_TestTrial,
    row::Int64,
    next::Union{Nothing, _TestTrial} = nothing,
)::Nothing
    w.block, w.trial = t.name, t.trial
    is_trial = t.trial > 0
    has_responses = any(s -> s.n_responses > 0, t.steps)
    next_row = row      # of the next response
    asked = 0           # step that collects the responses
    t_asked = 0.0       # its onset
    asked_row = 0       # row of its first response
    had_cursor = true
    outcome = "missed"
    for (i, s) in enumerate(t.steps)
        stimuli =
            isempty(s.feedback) ? s.stimuli : get(s.feedback, outcome, _TestStimulus[])
        n =
            s.frames > 0 ? s.frames :
            s.duration == Inf ? typemax(Int64) : test_frames(w, s.duration)
        # sounds of the next step; those of feedback are not known yet: `stimuli` is empty
        next_sounds =
            i < length(t.steps) ? _test_sounds(t.steps[i + 1].stimuli) :
            isnothing(next) ? TESTSOUND[] : _test_sounds(next.steps[1].stimuli)

        _test_seed!(stimuli, s.seed)

        # responses
        uses_mouse = !isempty(s.click) || !isnothing(s.answer)
        uses_mouse && w.sync !== :none && (had_cursor = _test_cursor!(w, true))
        answer = _TestReact()
        controls = isnothing(s.answer) ? TESTCONTROL[] : s.answer.controls
        # the last one: the button, if there is one; a text field is confirmed also with ENTER
        ends = TESTCONTROL[c for c in controls if c.type === :input || c === controls[end]]
        foreach(_test_control_clear!, controls)
        # step with the stimuli that can be clicked now: this one or, until the end of the response
        # period, an earlier one
        clicked =
            !isempty(s.click) ? s :
            asked > 0 && !isempty(t.steps[asked].click) ? t.steps[asked] : nothing
        t_clicked = t_asked
        react! = function (k)
            _test_animate!(stimuli, k)
            isempty(controls) || _test_react_answer!(w, controls, ends, answer, k)
            # name the clicked stimuli before the clicks are saved
            isnothing(clicked) || k == 0 && clicked === s ||
                _test_responses!(
                    w, clicked,
                    clicked === s ? w.events[end, :onset]::Float64 : t_clicked,
                )
            return nothing
        end
        is_over = function (onset)
            s.end_on_response || return false
            isnothing(s.answer) || return !isnothing(answer.ended)
            return length(_test_responses!(w, s, onset)) == s.n_responses
        end
        onset = _test_show!(
            react!, w, _test_plots(stimuli), n, s.name, is_over, _test_sounds(stimuli),
            next_sounds,
        )
        if w.sync === :none && s.n_responses > 0
            _test_rehearse!(react!, w, s)
            is_over(onset)
        end

        is_trial && !has_responses && i == 1 && (w.trials[row, :onset] = onset)
        if s.n_responses > 0
            asked, t_asked = i, onset
            if is_trial
                asked_row = next_row
                next_row += s.n_responses
                w.trials[asked_row:(next_row - 1), :onset] .= onset
            end
        end
        if asked > 0 && i == t.steps[asked].until
            q = t.steps[asked]
            is_complete =
                isnothing(q.answer) ?
                length(_test_responses!(w, q, t_asked)) == q.n_responses :
                !isnothing(answer.ended)
            if !is_complete && w.sync !== :none
                # the last frame is still on the screen; the rest of it is left to prepare the
                # next step
                _test_poll!(w, w.flips[end] + 0.6 / w.refresh_rate)
                isempty(controls) || react!(1)
            end
            outcome = _test_score!(w, q, asked_row, t_asked, answer)
            w.typed = nothing
            asked = 0
            (!isempty(q.click) || !isnothing(q.answer)) && w.sync !== :none &&
                _test_cursor!(w, had_cursor)
        end
    end
    # its rows can be saved; not a rehearsal
    is_trial && w.sync !== :none &&
        (w.header[:n_finished] = has_responses ? next_row - 1 : row)
    return nothing
end

# wait until the keys of the last responses are released, so that their durations are known
function _test_wait_release!(w::TESTWINDOW; longest::Float64 = 1.0)::Nothing
    any(h -> h[3] > 0, w.held) || return nothing
    # ends the last stimulus
    t = _test_flip_check!(w)
    while _test_time(w) - t < longest && any(h -> h[3] > 0, w.held)
        w.aborted && break
        _test_poll!(w, _test_time(w) + 0.005)
    end
    return nothing
end
