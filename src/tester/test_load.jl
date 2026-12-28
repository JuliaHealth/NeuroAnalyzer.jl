export test_load
export test_trials

"""
    test_load(file_name)

Load an experiment from a TOML or JSON file and check it, without opening a window: fields, stimuli, image, movie, sound and font files, keys and conditions of all trials.

The file describes what is shown (`stimuli`), how a trial proceeds (`trials`: steps presented one after another) and the course of the session (`blocks`). The conditions of the trials are in CSV files. The properties of the computer (monitor) are in a separate file, `settings.toml` (see `test_run()`).

# Arguments

- `file_name::String`: `.toml` file, or `.json` file of the same structure

# Returns

- `e::NeuroAnalyzer.EXPERIMENT`

# File format

```toml
format = 1                      # version of the file format

[experiment]
name = "Stroop"                 # required; also: version, author, description
seed = 1234                     # optional, see below

[window]
background = "gray50"
units = "deg"                   # of sizes and positions: px (default), cm, deg (visual angle)
font = "Arial"                  # optional: default font of all texts
gamma_correction = false        # optional, see below
dither = false                  # optional, see below
cursor = false                  # optional: show the cursor of the mouse

[stimuli.fixation]
type = "text"
text = "+"
size = 1.0

[stimuli.word]
type = "text"
text = "\$word"                  # column of the conditions
color = "\$color"
size = 2.0

[stimuli.welcome]
type = "text"
text = "Press the key of the ink color.\\nSPACE: start"

[trials.stroop]
steps = [
    { name = "fixation", show = "fixation", duration = 0.5 },
    { name = "target", show = "word", duration = 2.0, keys = ["r", "g"], correct = "\$key", end_on_response = true },
    { name = "iti", duration = [0.8, 1.2] },
]

[[blocks]]
name = "instructions"
show = "welcome"
keys = ["space"]

[[blocks]]
name = "main"
trials = "stroop"
conditions = "stroop.csv"
repeat = 20
order = "random"
max_repeat = { condition = 3 }
```

`stroop.csv`:

```
condition,word,color,key
congruent,RED,red,r
incongruent,RED,green,g
```

A value `"\$column"` anywhere in the stimuli and steps is replaced by the value of this column for the current trial. Names of files (images, movies, sounds, fonts, conditions) are relative to the folder of the experiment file.

With `gamma_correction = true` (default: `false`) the luminance is proportional to the values of the colors, e.g. for gratings and contrasts; the experiment then runs only on a computer with the `gamma` of the monitor in `settings.toml`. It applies to all stimuli and to the background; photographs look too bright and pale (see `test_window()`). With `dither = true` (default: `false`) more than 256 levels of luminance are available, for low contrasts (e.g. below 0.05); use it together with `gamma_correction`.

Colors are given by names, as `"#rrggbb"`, or as numbers from 0 to 1: a level of gray, e.g. `0.503`, or `[red, green, blue]`; numbers are not limited to 256 levels.

Stimuli (`[stimuli.<name>]`), `position = [x, y]` from the center of the screen (default: the center):

- `type = "text"`: `text`, `size` (font size; default: 1/20 of the height of the window), `color` (default: white), `font` (name of an installed font, e.g. `"DejaVu Serif Bold"`, or a `.ttf` or `.otf` file; default: `font` of the window), `angle` (degrees, counterclockwise)
- `type = "image"`: `file`, `size` (width or `[width, height]`; default: 1 pixel of the image is 1 pixel of the screen), `angle` (degrees, counterclockwise), `mask` (`"none"` (default), `"circle"` (or ellipse) or `"gauss"`, with `sd`)
- `type = "movie"`: `file` (any format read by FFmpeg), `loop` (default: `false`, the last frame stays on the screen), and the fields of the image. The whole movie is read into the memory before the test (3 bytes per pixel and frame). Its frames follow the time since the onset, so its frame rate should be the refresh rate divided by a whole number (e.g. 30 at 60 Hz). Its sound is not played: save it as a WAV file and show it together with the movie as a sound with `delay = 0`
- `type = "fixation"`: `style`: `"cross"` (default), `"dot"` or `"bullseye"` (bull's eye with a cross hair, the most stable fixation in Thaler et al. 2013, sizes 0.6 and 0.2 degrees), `size` (default: 1/30 of the height of the window), `line_width` (lines of the cross, default: 1/6 of the size; central dot and cross hair of the bull's eye, default: 1/3 of the size), `color` (default: white)
- `type = "rectangle"`, `type = "circle"`: `size` (width or `[width, height]`, for a circle: diameter), `color` (default: white; `"transparent"`: outline only), `line_color` (outline, default: none), `line_width` (default: 2 pixels; the line is centered on the edge), `angle` (degrees, counterclockwise)
- `type = "polygon"`: `points = [[x, y], ...]` (relative to `position`, at least 3), `color`, `line_color`, `line_width`, `angle`
- `type = "line"`: `points = [[x, y], ...]` (at least 2), `color`, `line_width`, `angle`
- `type = "grating"`: `size` (width or `[width, height]`), `spatial_frequency` (cycles per unit of size, e.g. per degree), `angle` (degrees, counterclockwise; default: 0, vertical bars), `phase` (degrees; default: 0, a bright bar in the center), `wave` (`"sin"` (default) or `"square"`), `contrast`, `colors`, `mask`, `reversal`, `drift` (cycles per second, the bars move in the direction of `angle`, with a negative value in the opposite one; at most half of the refresh rate; not together with `reversal`)
- `type = "gabor"`: a sinusoidal grating with a Gaussian mask; fields of the grating without `wave` and `mask`
- `type = "checkerboard"`: `size`, `check` (width of a check, rounded to whole pixels; four checks meet in the center), `contrast`, `colors`, `mask`, `reversal`; a radial (dartboard) one: instead of `check` and `mask`: `sectors` (their number, even) and `rings` (their number; default: the width of the rings increases with the distance from the center, so that the checks have similar proportions)
- `type = "sound"`: a WAV file (`file`) or a calculated sound (`style`: `"tone"` (default), `"white"`, `"pink"` or `"click"`), with the fields `frequency`, `duration`, `ramp`, `level`, `level_spl`, `ear`, `volume` (a number or `[left, right]`), `position` (`[x, y]` around the head), `delay`, `modulation`, `depth`, `rate` and `seed`, described in `test_sound!()`; e.g. `{ type = "sound", frequency = 1000, duration = 0.1, level = -20 }`. Without `flicker`
- `type = "choice"`: a list of options, one of which is chosen with the mouse (e.g. a Likert scale): `options` (array of texts), `size` (`[width, height]` of an option; default: 1/5 and 1/15 of the height of the window), `columns` (options in a row; default: all), `gap`, `font`, `font_size`, `confirm` (text of a button below that confirms the choice; default: none, the first click is the response)
- `type = "scale"`: a rating scale, e.g. a visual analogue scale (VAS): `range = [lowest, highest]` (default: `[0, 100]`), `step` (default: 0, continuous), `labels` (texts at equal distances from the left to the right end, at least 2), `size` (`[length, height]`; default: 0.8 and 1/20 of the height of the window), `font`, `font_size`, `color`, `confirm` (default: `"OK"`; `""`: the first click is the response); the marker appears at the first click and can be dragged
- `type = "input"`: a text field: `size`, `font`, `font_size`, `max_length` (characters, default: 100), `characters` (letters other than English that will probably be typed, see `test_input!()`), `confirm` (default: none); confirmed with `ENTER`
- `type = "noise"`: `size`, `element` (width of an element, rounded to whole pixels), `style` (`"binary"` (default), `"uniform"` or `"gauss"`), `seed` (default: 1; the same seed gives the same picture, for different ones use a column of the conditions), `contrast`, `colors`, `mask`, `rate` (dynamic noise: new pictures per second, the refresh rate divided by a whole number)
- `type = "dots"`: random-dot kinematogram: `number` (mean number of visible dots, default: 100), `size` (of the field, width or `[width, height]`), `dot_size` (default: 3 pixels), `color` (default: white), `coherence` (0 to 1, default: 1: part of the dots that move in `direction`), `direction` (degrees, counterclockwise; default: 0, to the right), `speed` (units of size per second), `lifetime` (seconds, then the dot appears at a new place; default: no limit), `noise` (the other dots: `"direction"` (default): each moves in its own random direction, `"position"`: at a new random place in each frame), `signal` (`"same"` (default): the same dots are coherent all the time, `"different"`: selected again in each frame), `mask` (`"circle"` (default, or ellipse) or `"none"`), `seed`

Fields of the gratings, checkerboards and noise:

- `contrast`: 0 to 1 (default: 1), Michelson contrast around the background color, which should be gray; for `style = "gauss"`: SD divided by the mean (RMS contrast, default: 0.3; values beyond the range are clipped). It is the contrast of the luminance only with `gamma_correction = true`
- `colors`: two colors of the extremes (at contrast 1) instead of the contrast around the background, e.g. `["red", "green"]`
- `mask`: `"none"` (default), `"circle"` (or ellipse) or `"gauss"`, with `sd` (default: 1/8 of the smaller size)
- `reversal`: pattern reversal: number of reversals per second, e.g. 2 for the standard pattern-reversal VEP (1 cycle per second); the k-th reversal is `k / reversal` s after the onset

All visual stimuli except `"choice"`, `"scale"` and `"input"` can have `flicker`: frequency in Hz of switching the stimulus on and off (on for half of the cycle; with an odd number of frames one frame longer), e.g. for SSVEP. A cycle of the flicker and the time between the reversals must be a whole number of frames, e.g. 30, 20, 15, 12, 10, 8.57 or 7.5 Hz at 60 Hz; other values are an error. With `flicker_wave = "sin"` the opacity changes sinusoidally between 0 and `opacity`, and any frequency up to half of the refresh rate is possible; `flicker_phase` (degrees; default: 0, half of the opacity at the onset, increasing). With the square wave, the actual frequency is the measured refresh rate (`w.refresh_rate`) divided by this number. Flicker and reversals start again in each step.

The same stimuli can also have:

- `opacity`: 0 (invisible) to 1 (default)
- `motion`: a table with `velocity = [x, y]` (units per second) and/or a sinusoidal movement: `amplitude = [x, y]`, `frequency` (Hz) and `phase` (degrees; default: 0), e.g. `motion = { velocity = [5, 0] }` or `motion = { amplitude = [8, 0], frequency = 0.4 }`; it is added to `position` and starts again in each step. The area that can be clicked moves with the stimulus

Changes in time depend on the time since the onset: after a dropped frame the stimulus is where it should be. Random dots and dynamic noise without `seed` are different in each presentation (but the same in each run of an experiment with a `seed`); to show the same ones again, use `seed`, e.g. a column of the conditions.

`Warning:` flickering and reversing patterns, particularly at 3-30 Hz with high contrast, can trigger seizures in persons with photosensitive epilepsy.

Sounds are given in `show` of a step, alone or together with visual stimuli. They start 2 × latency (`[sound]` in `settings.toml`, see `test_run()`) after the onset of the step, always the same time, or `delay` seconds after it (`delay = 0`: exactly together with the picture, see `test_sound!()`), and are played to their end, also when the step ends earlier. Response times are measured from the onset of the step: subtract this delay (`onset` in `_sounds.csv`) for responses to sounds.

Steps (`steps` of `[trials.<name>]`):

- `name`: name in the log
- `show`: name of the stimulus or an array of names (the later ones are drawn above the earlier ones); none: empty screen
- `duration`: seconds, or `[shortest, longest]` for a random duration (uniform distribution); rounded to frames
- `frames`: duration in frames of the monitor, instead of `duration`
- `keys`: accepted keys (e.g. `"a"`, `"1"`, `"space"`, `"left"`, `"right"`, see `test_response()`; `"any"`: all keys) or buttons of the mouse (`"mouse_left"`, `"mouse_right"`, `"mouse_middle"`); the first one pressed after the onset of the step is the response. Without `duration` and `frames` the step lasts until the response
- `click`: names of the stimuli in `show` that can be clicked (left button of the mouse); the name of the first clicked one is the response. The area is the shape itself, for texts, pictures and patterns the rectangle around them; if they overlap, the later one is clicked. The cursor is shown until the end of the response period, also after the stimuli disappear (`response_until`). It can be used together with `keys`, e.g. `"space"`: none of them
- `responses`: largest number of responses (`keys` and `click`) collected in the step (default: 1), e.g. for sequences and tapping; each has its own row in `w.trials`
- `correct`: correct response: a key, the name of a stimulus, an option of `"choice"` or the text typed in `"input"` (lower and upper case are not distinguished); an empty cell in the conditions: the correct response is not to press any key (e.g. NoGo trials). With `responses`: an array with one value for each of them, or a string with the names separated by spaces, e.g. `"1 3 2"` in a column of the conditions; a single value: the same for all of them
- `end_on_response`: end the step at the (last) response (default: `false` for steps with a duration)
- `response_until`: name of the last step in which the response is accepted (default: this step)
- `feedback`: instead of `show`: stimuli depending on the last response, `{ correct = ..., incorrect = ..., missed = ... }`; with `responses` the outcome is correct if all of them are correct

A step that shows a stimulus `"choice"`, `"scale"` or `"input"` (one of them) collects its value as the response; `keys` and `click` are not allowed in such a step and `duration` is not required. If the step ends before the response is confirmed, its current value is saved without the response time.

Blocks (`[[blocks]]`), presented in the order of the file:

- a single screen, e.g. instructions or a break: the fields of a step (without `correct`); its responses are not saved in `w.trials`
- `trials`: name of the trials; `conditions`: CSV file, one trial for each row; `repeat`: number of repetitions of the conditions (default: 1); `order`: `"sequential"` (default), `"random"` (shuffled within each repetition) or `"full_random"` (all trials shuffled together); `max_repeat`: how many times in a row the same value of a column may occur, e.g. `{ condition = 3 }`

With `seed` the order of the trials and the random durations are the same for each participant; without it they are different in each run. The seed is saved in the log.

# See also

`test_trials()`, `test_run()`, `test_resume()`
"""
function test_load(file_name::String)::NA.EXPERIMENT
    file_name = abspath(file_name)
    d = _test_read(file_name)
    src = basename(file_name)

    haskey(d, "format") ||
        _test_error(src, "\"format\" is missing (format = $_TEST_FORMAT).")
    d["format"] == _TEST_FORMAT ||
        _test_error(src, "unsupported format $(d["format"]) (available: $_TEST_FORMAT).")
    _test_check_fields(d, _TEST_FIELDS.top, src)

    ex = _test_table(d, "experiment", src)
    _test_check_fields(ex, _TEST_FIELDS.experiment, "$src, experiment")
    name = _test_string(ex, "name", "$src, experiment")
    seed = get(ex, "seed", nothing)
    isnothing(seed) || (_test_isnum(seed) && isinteger(seed) && seed >= 0) ||
        _test_error("$src, experiment", "seed must be a whole number ≥ 0.")
    header = Dict{String, Any}(k => v for (k, v) in ex if !(k in ("name", "seed")))
    header["format"] = _TEST_FORMAT

    win = _test_table(d, "window", src)
    _test_check_fields(win, _TEST_FIELDS.window, "$src, window")
    window = Dict{String, Any}(
        "background" => _test_color(get(win, "background", "gray50"), "$src, window"),
        "units"      => _test_string(win, "units", "$src, window", "px"),
        "font"       => _test_font(get(win, "font", nothing), dirname(file_name), "$src, window"),
    )
    window["units"] in ("px", "cm", "deg") ||
        _test_error("$src, window", "units must be px, cm or deg.")
    for k in ("gamma_correction", "dither", "cursor")
        window[k] = get(win, k, false)
        window[k] isa Bool || _test_error("$src, window", "$k must be true or false.")
    end

    st = _test_table(d, "stimuli", src)
    stimuli = Dict{String, Dict{String, Any}}(
        k => _test_table(st, k, "$src, stimuli") for k in keys(st)
    )

    tr = _test_table(d, "trials", src)
    trials = Dict{String, Vector{Dict{String, Any}}}()
    for k in keys(tr)
        t = _test_table(tr, k, "$src, trials")
        _test_check_fields(t, ("steps",), "$src, trials $k")
        steps = get(t, "steps", nothing)
        steps isa AbstractVector && all(s -> s isa Dict{String, Any}, steps) ||
            _test_error("$src, trials $k", "\"steps\" must be an array of tables.")
        trials[k] = Dict{String, Any}[s for s in steps]
    end

    bl = get(d, "blocks", Any[])
    bl isa AbstractVector && all(b -> b isa Dict{String, Any}, bl) ||
        _test_error(src, "\"blocks\" must be an array of tables ([[blocks]]).")
    isempty(bl) && _test_error(src, "no blocks.")

    # tables of conditions
    conditions = Dict{String, DataFrame}()
    for (i, b) in enumerate(bl)
        haskey(b, "conditions") || continue
        wh = "$src, block $(get(b, "name", i))"
        f = _test_string(b, "conditions", wh)
        haskey(conditions, f) && continue
        path = joinpath(dirname(file_name), f)
        isfile(path) || _test_error(wh, "file $path not found.")
        df = CSV.read(path, DataFrame; stringtype = String, stripwhitespace = true)
        nrow(df) > 0 || _test_error(wh, "$f has no rows.")
        for c in names(df)
            c in _TEST_COLUMNS &&
                _test_error(
                    wh,
                    "$f: the name of the column \"$c\" is reserved for the log.",
                )
        end
        conditions[f] = df
    end

    e = EXPERIMENT(
        name,
        file_name,
        header,
        isnothing(seed) ? nothing : Int64(seed),
        window,
        stimuli,
        trials,
        Dict{String, Any}[b for b in bl],
        conditions,
    )

    # check all trials
    plan, _ = _test_plan(e, Random.Xoshiro(0))
    isempty(plan) && _test_error(src, "no trials.")
    used = Set(get(b, "trials", "") for b in e.blocks)
    for k in sort!(collect(keys(trials)))
        k in used || _warn("$src: trials \"$k\" are not used in any block.")
    end
    return e
end

"""
    test_trials(e; <keyword arguments>)

List the trials of an experiment in the order of presentation, e.g. to check the randomization, without running it.

# Arguments

- `e::NeuroAnalyzer.EXPERIMENT`: see `test_load()`
- `seed::Union{Nothing, Int64}=e.seed`: random seed; `nothing`: a new one

# Returns

- `df::DataFrame`: block, number of the trial in the block, step with the response, number of the response in this step, columns of the conditions, and the columns filled in by `test_run()`: `onset`, `response`, `rt`, `response_duration`, `correct`

# See also

`test_load()`, `test_run()`, `test_resume()`
"""
function test_trials(
    e::NA.EXPERIMENT;
    seed::Union{Nothing, Int64} = e.seed,
)::DataFrame
    rng = isnothing(seed) ? Random.Xoshiro() : Random.Xoshiro(seed)
    return _test_trials(_test_plan(e, rng)[1])[1]
end
