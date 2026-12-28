export test_run
export test_resume

"""
    test_run(file_name; <keyword arguments>)
    test_run(e; <keyword arguments>)

Run an experiment described in a TOML or JSON file (format: see `test_load()`).

The experiment is checked before the window opens. All stimuli are created and the trials rehearsed before the first block (the screen is empty for several seconds). `ESC` stops the experiment; the data collected so far are saved. They are also saved during the experiment, after each trial, so that a crash or a power failure loses only the current trial (see `test_window()`). A session that was stopped or interrupted is continued with `test_resume()`. Presentation and timing: see `test_window()`.

# Arguments

- `file_name::String` or `e::NeuroAnalyzer.EXPERIMENT`: experiment
- `subject::String=""`, `session::String=""`: identifiers used in the names of the files (letters and digits)
- `settings::String=""`: settings of the computer, see below; default: `settings.toml` in the folder of the experiment, if there is one
- `seed::Union{Nothing, Int64}=e.seed`: random seed of the order of the trials and of the random durations; `nothing`: a new one
- `out_dir::String=""`: folder for the data; default: `data` in the folder of the experiment (created if necessary)
- `save::Bool=true`: save the data
- `fullscreen::Bool=true`, `size::Tuple{Int64, Int64}=(1200, 800)`, `visible::Bool=true`: see `test_window()`

# Returns

- `w::NeuroAnalyzer.TESTWINDOW`: `w.trials` (trials with the conditions, onset of the step with the response, response, response time and how long the key was held down in s, accuracy), `w.events` (all steps: onsets, durations, dropped frames), `w.keys` (pressed keys), `w.aborted`

# Settings

`settings.toml` describes the computer, so that the experiment can be used without changes on another one:

```toml
[monitor]
number = 0                  # 0: primary monitor
size_cm = [51.9, 32.4]      # visible area; default: reported by the monitor
distance_cm = 60            # from the eyes to the screen; required for units = "deg"
gamma = 2.2                 # or [red, green, blue], see test_gamma(); required for gamma_correction = true

[sound]                     # see test_sound!()
device = ""                 # name of the sound output; default: the default output of the system
latency = $_TEST_SOUND_LATENCY              # in seconds
output_delay = 0.0          # measured delay of the output (sound card, headphones), in seconds
calibration = [-20, 74.5]   # level of a tone and its measured dB SPL; required for level_spl
```

# Files

The names start with `sub-<subject>_ses-<session>_task-<name>_<date and time>` (a new set of files for each run):

- `_trials.csv`: trials and responses
- `.csv`, `_flips.csv`, `_keys.csv`, `_clicks.csv`, `_sounds.csv`, `_info.toml`: see `test_window()`
- `_experiment.toml` (or `.json`), `_settings.toml`: copies of the input files

# See also

`test_load()`, `test_trials()`, `test_resume()`

# Examples

```julia
w = test_run("stroop.toml"; subject = "01", session = "1")
w.trials
```
"""
function test_run(
    e::NA.EXPERIMENT;
    subject::String = "",
    session::String = "",
    settings::String = "",
    seed::Union{Nothing, Int64} = e.seed,
    out_dir::String = "",
    save::Bool = true,
    fullscreen::Bool = true,
    size::Tuple{Int64, Int64} = (1200, 800),
    visible::Bool = true,
)::NA.TESTWINDOW
    return _test_run(
        e, nothing; subject, session, settings, seed, out_dir, save, fullscreen, size,
        visible,
    )
end

test_run(file_name::String; kwargs...)::NA.TESTWINDOW =
    test_run(test_load(file_name); kwargs...)

"""
    test_resume(file_name; <keyword arguments>)

Continue a session of `test_run()` that was interrupted by a crash or a power failure, stopped with `ESC` or by an error.

The trials that were finished are not repeated; the others are presented in the same order as planned (the seed is saved with the data). The trial that was not finished is presented again from its beginning. If the session stopped in the middle of a block, the screens before this block (e.g. instructions) are shown again.

The remaining trials are saved in a new set of files in the same folder; those of the interrupted session are not changed. The numbers of the trials continue, the times are counted from the opening of the new window. `_info.toml` has the name of the interrupted session (`resumed_from`) and the number of rows of `_trials.csv` finished before (`resumed_rows`). A resumed session can be interrupted and resumed again (use its files, not those of the first one).

The session cannot be resumed (an error, before the window opens) if the experiment or the conditions were changed, if all trials were finished, or if it was already resumed.

# Arguments

- `file_name::String`: any file of the interrupted session, e.g. `_info.toml`
- `settings::String=""`: settings of the computer, see `test_run()`; default: those of the interrupted session
- `fullscreen::Bool=true`, `size::Tuple{Int64, Int64}=(1200, 800)`, `visible::Bool=true`: see `test_window()`

# Returns

- `w::NeuroAnalyzer.TESTWINDOW`: see `test_run()`; only the trials presented now

# See also

`test_load()`, `test_trials()`, `test_run()`

# Examples

```julia
using CSV, DataFrames
w = test_resume("data/sub-01_ses-1_task-Stroop_20270110T101500_info.toml")
# all trials of the session
first_part = CSV.read("data/sub-01_ses-1_task-Stroop_20270110T101500_trials.csv", DataFrame)
trials = vcat(first_part[1:w.header[:resumed_rows], :], w.trials)
```
"""
function test_resume(
    file_name::String;
    settings::String = "",
    fullscreen::Bool = true,
    size::Tuple{Int64, Int64} = (1200, 800),
    visible::Bool = true,
)::NA.TESTWINDOW
    s = _test_session(file_name)
    if settings == ""
        settings = joinpath(s.dir, s.name * "_settings.toml")
        isfile(settings) || (settings = "")
    end
    return _test_run(
        test_load(s.experiment), s;
        subject = s.info["subject"], session = s.info["session"], settings,
        seed = s.info["seed"], out_dir = s.dir, save = true, fullscreen, size, visible,
    )
end

# run an experiment or the rest of an interrupted session
function _test_run(
    e::EXPERIMENT,
    resumed::Union{Nothing, _TestSession};
    subject::String,
    session::String,
    settings::String,
    seed::Union{Nothing, Int64},
    out_dir::String,
    save::Bool,
    fullscreen::Bool,
    size::Tuple{Int64, Int64},
    visible::Bool,
)::TESTWINDOW
    for (k, v) in ("subject" => subject, "session" => session)
        occursin(r"^[A-Za-z0-9]*$", v) ||
            throw(ArgumentError("$k must contain letters and digits only."))
    end
    dir = dirname(e.file_name)
    if settings == ""
        settings = joinpath(dir, "settings.toml")
        isfile(settings) || (settings = "")
    end
    cfg = _test_settings(settings)
    units = e.window["units"]
    units == "deg" && isnothing(cfg.distance_cm) &&
        throw(
            ArgumentError(
                "units = \"deg\" require distance_cm of the monitor in settings.toml.",
            ),
        )

    is_gamma = e.window["gamma_correction"]
    is_gamma && isnothing(cfg.gamma) &&
        throw(
            ArgumentError(
                "gamma_correction = true requires gamma of the monitor in settings.toml.",
            ),
        )

    # everything that can fail is done before the window opens
    isnothing(seed) && (seed = Int64(rand(Random.RandomDevice(), UInt32)))
    plan, stimuli = _test_plan(e, Random.Xoshiro(seed))
    trials, rows = _test_trials(plan)
    checksum = _test_checksum(trials)
    left = collect(eachindex(plan))
    n_before = 0 # rows finished before the session was interrupted
    if !isnothing(resumed)
        # rows finished even earlier, if this is not the first interruption
        k = get(resumed.info, "resumed_rows", 0)
        n = k + length(resumed.trial)
        checksum == resumed.info["trials_checksum"] &&
        n <= nrow(trials) && trials.trial[(k + 1):n] == resumed.trial || throw(
            ArgumentError(
                "The trials are not the same as in the interrupted session (conditions or data changed, or another version of Julia): the session cannot be resumed.",
            ),
        )
        left, n_before = _test_left(plan, rows, nrow(trials), n)
        trials = trials[(n_before + 1):end, :]
        rows .-= n_before
    end
    images = Dict{String, Any}() # and sounds
    for s in stimuli
        if s.fields["type"] == "sound" && haskey(s.fields, "file")
            get!(() -> _test_sound_load(s.fields["file"]), images, s.fields["file"])
        end
        s.fields["type"] == "sound" && _test_sound_level(
            s.fields, cfg.sound_calibration,
            get(images, get(s.fields, "file", ""), nothing),
        )
        s.fields["type"] in ("image", "movie") || continue
        f = s.fields["file"]
        haskey(images, f) && continue
        if s.fields["type"] == "movie"
            images[f] = _test_movie_load(f)
            continue
        end
        images[f] = try
            FileIO.load(f)
        catch err
            throw(ArgumentError("File $f cannot be loaded: $(sprint(showerror, err))"))
        end
        images[f] isa AbstractMatrix || throw(ArgumentError("$f is not an image."))
    end

    # files
    file_name = ""
    if save
        out_dir == "" && (out_dir = joinpath(dir, "data"))
        mkpath(out_dir)
        base =
            (subject == "" ? "" : "sub-$(subject)_") *
            (session == "" ? "" : "ses-$(session)_") *
            "task-$(replace(e.name, r"[^\p{L}\p{N}]" => ""))_" *
            Dates.format(Dates.now(), "yyyymmddTHHMMSS")
        file_name = joinpath(out_dir, base * ".csv")
    end

    w = test_window(;
        file_name          = file_name,
        fullscreen         = fullscreen,
        size               = size,
        monitor            = cfg.number,
        bg                 = e.window["background"],
        gamma              = is_gamma ? cfg.gamma : nothing,
        dither             = e.window["dither"],
        cursor             = e.window["cursor"],
        sound_device       = cfg.sound_device,
        sound_latency      = cfg.sound_latency,
        sound_output_delay = cfg.sound_output_delay,
        sound_calibration  = cfg.sound_calibration,
        visible            = visible,
    )
    try
        if save
            cp(
                e.file_name,
                joinpath(out_dir, base * "_experiment" * splitext(e.file_name)[2]),
            )
            settings == "" || cp(settings, joinpath(out_dir, base * "_settings.toml"))
        end

        # size of a pixel; hidden window: 96 dpi
        px_per_cm = 96 / 2.54
        if visible
            cm = isnothing(cfg.size_cm) ? w.header[:monitor_size_mm] ./ 10 : cfg.size_cm
            if cm[1] > 0
                px_per_cm = w.header[:monitor_size_px][1] / cm[1]
            elseif units != "px"
                throw(
                    ArgumentError(
                        "The monitor does not report its size: size_cm is required in settings.toml.",
                    ),
                )
            end
        end
        w.header[:experiment] = e.name
        w.header[:subject] = subject
        w.header[:session] = session
        w.header[:seed] = seed
        w.header[:units] = units
        w.header[:px_per_cm] = px_per_cm
        isnothing(cfg.distance_cm) || (w.header[:distance_cm] = cfg.distance_cm)
        # used by test_resume()
        save && (w.header[:experiment_file] = relpath(e.file_name, abspath(out_dir)))
        w.header[:trials_checksum] = checksum
        w.header[:n_finished] = 0
        if !isnothing(resumed)
            w.header[:resumed_from] = resumed.name
            w.header[:resumed_rows] = n_before
        end

        save && _test_log_info(w; interrupted = true)

        conv = _test_units(units, px_per_cm, cfg.distance_cm)
        for s in stimuli
            _test_plot!(w, s, images, conv)
        end

        # rehearse the first trial of each block; its responses are written to a copy
        w.trials = copy(trials)
        first_trials = unique(i -> plan[i].block, left)
        try
            test_prepare!(w) do w
                for i in first_trials
                    _test_run_trial!(w, plan[i], rows[i], get(plan, i + 1, nothing))
                end
            end
        finally
            # also after an error: the rehearsal must not be saved as data
            w.trials = trials
        end
        # the screen is still empty
        _test_log_add!(w, :trials)

        for (k, i) in enumerate(left)
            next = k < length(left) ? plan[left[k + 1]] : nothing
            _test_run_trial!(w, plan[i], rows[i], next)
        end
        _test_wait_release!(w)
    catch err
        err isa _TestAborted || rethrow()
    finally
        test_close!(w)
    end
    w.aborted && _info("The test was aborted by the user")
    save && _info("Data saved in $(joinpath(out_dir, base))*")
    save && w.aborted &&
        _info(
            "To continue the session: test_resume($(repr(joinpath(out_dir, base * "_info.toml"))))",
        )
    return w
end
