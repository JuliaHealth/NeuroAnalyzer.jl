export ftt

"""
    _ftt_taps(press, release)

Tap onsets and durations from press / release times (seconds since the start of the trial or interval). A final press without a release (still pressed at the end of the window) is dropped.

# Returns

- `Int64`: number of taps
- `Vector{Float64}`: tap onsets [ms]
- `Vector{Float64}`: tap durations [ms]
"""
function _ftt_taps(
    press::Vector{Float64},
    release::Vector{Float64},
)::Tuple{Int64, Vector{Float64}, Vector{Float64}}
    n = min(length(press), length(release))
    return n, press[1:n] .* 1000, (release[1:n] .- press[1:n]) .* 1000
end

# results of the completed trials / intervals as returned by ftt()
function _ftt_result(
    tr_press::Vector{Vector{Float64}},
    tr_rel::Vector{Vector{Float64}},
    int_press::Vector{Vector{Float64}},
    int_rel::Vector{Vector{Float64}},
    n::Int64,
)::@NamedTuple{
    taps::Vector{Int64},
    tap_t::Vector{Vector{Float64}},
    tap_d::Vector{Vector{Float64}},
    taps_int::Vector{Int64},
    tap_t_int::Vector{Vector{Float64}},
    tap_d_int::Vector{Vector{Float64}},
}
    tr = [_ftt_taps(tr_press[idx], tr_rel[idx]) for idx = 1:n]
    it = [_ftt_taps(int_press[idx], int_rel[idx]) for idx = 1:n]
    return (
        taps = Int64[r[1] for r in tr],
        tap_t = Vector{Float64}[r[2] for r in tr],
        tap_d = Vector{Float64}[r[3] for r in tr],
        taps_int = Int64[r[1] for r in it],
        tap_t_int = Vector{Float64}[r[2] for r in it],
        tap_d_int = Vector{Float64}[r[3] for r in it],
    )
end

function _ftt_check(
    duration::Int64,
    trials::Int64,
    interval::Int64,
    gpio::Int64,
    port_name::String,
)::Nothing
    duration > 0 || throw(ArgumentError("duration must be > 0."))
    trials > 0 || throw(ArgumentError("trials must be > 0."))
    interval >= 0 || throw(ArgumentError("interval must be ≥ 0."))
    port_name != "" && gpio == -1 &&
        throw(ArgumentError("gpio must be specified when port_name is set."))
    port_name == "" && gpio != -1 &&
        throw(ArgumentError("port_name must be specified when gpio is set."))
    return nothing
end

# taps made in a period of `len` seconds from `t0`: press / release times from the start of the
# period; a tap still pressed at its end is dropped. `press`, `rel`: the whole test, one release for
# each press, except for the last one
function _ftt_period(
    press::Vector{Float64},
    rel::Vector{Float64},
    t0::Float64,
    len::Real,
)::Tuple{Vector{Float64}, Vector{Float64}}
    idx = [i for i in eachindex(rel) if press[i] >= t0 && rel[i] < t0 + len]
    return press[idx] .- t0, rel[idx] .- t0
end

# run the test in a window opened with test_window()
# `t_trial`, `t_int`: filled with the onsets of the completed trials and intervals;
# `press`, `rel`: filled with the times of the taps, in s from the opening of the window;
# `button!(t, press, rel)`: reads the button at the time `t`; nothing: SPACEBAR
function _ftt_run!(
    w::TESTWINDOW,
    t_trial::Vector{Float64},
    t_int::Vector{Float64},
    press::Vector{Float64},
    rel::Vector{Float64};
    duration::Real,
    trials::Int64,
    interval::Real,
    button!::Union{Nothing, Function} = nothing,
    beep::Function = _beep,
)::Nothing
    if isnothing(button!)
        # the engine logs presses only; auto-repeat of a held key is a different action
        GLMakie.on(GLMakie.events(w.scene).keyboardbutton) do e
            e.key == GLMakie.Keyboard.space || return GLMakie.Consume(false)
            is_down = length(press) > length(rel)
            e.action == GLMakie.Keyboard.press && !is_down && push!(press, _test_time(w))
            e.action == GLMakie.Keyboard.release && is_down && push!(rel, _test_time(w))
            return GLMakie.Consume(false)
        end
    else
        w.input = () -> button!(_test_time(w), press, rel)
    end

    # 600 × 600 px images above two lines of text, centered together (see the window size in ftt())
    picture(f) = GLMakie.image!(
        w.scene,
        (-300, 300),
        (-235, 365),
        rotr90(FileIO.load(joinpath(res_path, f)));
        interpolate = false,
        visible = false,
    )
    tap = picture("finger_click.png")
    rest = picture("finger_noclick.png")
    line(y, size) = GLMakie.text!(
        w.scene,
        0,
        y;
        text = " ",
        fontsize = size,
        color = :black,
        align = (:center, :center),
    )
    title = line(-285, 40)
    note = line(-345, 28)

    test_prepare!(w) do w
        title.text = "Trial"
        return test_show!(w, tap; frames = 2)
    end

    key = isnothing(button!) ? "SPACEBAR" : "BUTTON"
    title.text = "Finger Tapping Test"
    note.text = "Press the $key to start"
    rest.visible = true
    t = test_flip!(w)
    n = length(press)
    # the experimenter may also start the test with the keyboard
    while length(press) == n && _test_key_row(w, ["space"], t, Inf) == 0
        test_flip!(w)
    end
    note.text = "The test will start after a beep"
    test_show!(w; duration = 1, label = "start")

    # show a picture for `len` seconds; returns its onset
    function period(picture, len, label)
        # taps made during the beep, when nothing is read, get times before the onset
        _test_poll!(w, _test_time(w))
        rest.visible = false
        t0 = test_show!(w, picture; duration = len, label = label)
        rest.visible = true
        test_flip!(w)
        # the duration in frames may be shorter by a part of a frame
        _test_poll!(w, t0 + len)
        return t0
    end

    for idx = 1:trials
        w.trial = idx
        title.text = "Trial $idx of $trials"
        note.text = "Tap the $key as fast as possible"
        test_flip!(w)
        beep()
        t0 = period(tap, duration, "trial")
        if interval > 0
            title.text = "Interval $idx of $trials"
            note.text = "Do not tap"
            test_flip!(w)
            beep()
            push!(t_int, period(rest, interval, "interval"))
        else
            beep()
        end
        push!(t_trial, t0)
    end
    return nothing
end

# =============================================================================

"""
    ftt(; <keyword arguments>)

Perform the **Finger Tapping Test (FTT)** in GUI mode.

The subject taps a key as fast as possible during each *trial* window, and intentionally suppresses tapping during each *interval* window. Both active and suppressed taps are recorded.

The test is shown in the window of NeuroTester (see `test_window()`): by default full screen, `ESC` stops the test. It is started by the first tap; each trial and interval starts after a beep. When run for the first time in a Julia session, the window is empty for several seconds before the test is ready.

**Input devices (in priority order):**

1. Serial port - a button of a board (e.g. Raspberry Pi Pico or Arduino) connected via USB (`gpio` and `port_name` set).
2. Keyboard - the `SPACEBAR` key (default; also when the serial port is not available).

# Arguments

- `duration::Int64=20`: single trial duration in seconds; must be > 0
- `trials::Int64=2`: number of trials; must be > 0
- `interval::Int64=2`: rest interval after each trial in seconds (set to `0` to omit rest intervals)
- `gpio::Int64=-1`: GPIO pin of the board the button is wired to (e.g. `gpio=28`); **required** when `port_name` is set
- `port_name::String=""`: serial port path (e.g. `"/dev/ttyACM0"`); leave empty (`""`) to use the keyboard
- `fullscreen::Bool=true`: full screen; `false`: a window of 700 × 800 pixels
- `monitor::Int64=0`: number of the monitor (0: primary monitor)

# Returns

A `NamedTuple` with fields:

| Field        | Type                      | Description                            |
|--------------|---------------------------|----------------------------------------|
| `taps`       | `Vector{Int64}`           | tap count per trial                    |
| `tap_t`      | `Vector{Vector{Float64}}` | tap onset times [ms] per trial         |
| `tap_d`      | `Vector{Vector{Float64}}` | tap durations [ms] per trial           |
| `taps_int`   | `Vector{Int64}`           | tap count per interval                 |
| `tap_t_int`  | `Vector{Vector{Float64}}` | tap onset times [ms] per interval      |
| `tap_d_int`  | `Vector{Vector{Float64}}` | tap durations [ms] per interval        |

All times are relative to the **start of their respective trial or interval** (the appearance of its picture on the screen). If the test is stopped with `ESC` or by closing the window, only the completed trials are returned.

# See also

`ftt_analyze()`

# Examples

```julia
t = ftt(; duration = 5, trials = 2, interval = 2)
ftt_analyze(t)
```
"""
function ftt(;
    duration::Int64 = 20,
    trials::Int64 = 2,
    interval::Int64 = 2,
    gpio::Int64 = -1,
    port_name::String = "",
    fullscreen::Bool = true,
    monitor::Int64 = 0,
)::@NamedTuple{
    taps::Vector{Int64},
    tap_t::Vector{Vector{Float64}},
    tap_d::Vector{Vector{Float64}},
    taps_int::Vector{Int64},
    tap_t_int::Vector{Vector{Float64}},
    tap_d_int::Vector{Vector{Float64}},
}
    _ftt_check(duration, trials, interval, gpio, port_name)

    # input device; the serial port stays open for the whole test
    sp = nothing
    button! = nothing
    if port_name != ""
        sp = _serial_try_open(port_name)
        isnothing(sp) || (
            button! =
                (t, p, r) -> _serial_button!(
                    sp,
                    gpio,
                    time() - t, # opening of the window
                    p,
                    r,
                    length(p) > length(r),
                )
        )
        isnothing(sp) && _info("Keyboard SPACEBAR will be used")
    end

    # times in s from the opening of the window
    t_trial, t_int, press, rel = Float64[], Float64[], Float64[], Float64[]
    try
        test_window(;
            fullscreen = fullscreen,
            size = (700, 800),
            monitor = monitor,
            bg = :white,
        ) do w
            return _ftt_run!(
                w,
                t_trial,
                t_int,
                press,
                rel;
                duration = duration,
                trials = trials,
                interval = interval,
                button! = button!,
            )
        end
    finally
        isnothing(sp) || _serial_close(sp)
    end

    n_done = length(t_trial)
    n_done < trials && _info("Test interrupted: $n_done of $trials trials completed")

    tr = [_ftt_period(press, rel, t, duration) for t in t_trial]
    it =
        interval > 0 ? [_ftt_period(press, rel, t, interval) for t in t_int[1:n_done]] :
        [(Float64[], Float64[]) for _ = 1:n_done]
    return _ftt_result(first.(tr), last.(tr), first.(it), last.(it), n_done)
end
