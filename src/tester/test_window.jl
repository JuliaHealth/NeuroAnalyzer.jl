export test_window
export test_close!
export test_flip!
export test_show!
export test_prepare!
export test_response
export test_responses
export test_frames
export test_time
export test_timing

"""
    test_window(; <keyword arguments>)
    test_window(f; <keyword arguments>)

Open a window for presenting visual stimuli synchronized with the vertical refresh of the monitor.

By default the window is full screen (the monitor is taken over by the window, above panels and notifications) with the mouse cursor hidden. The refresh rate of the monitor is measured when the window opens (about 3 s). The stimuli are Makie plots added to `w.scene`, in pixels, with the origin at the center of the screen; add them with `visible = false` before the presentation and show them with `test_show!()`.

`ESC` (or closing the window) aborts the test: the log is saved, the window is closed and the script is stopped. With the method `test_window(f; ...)` (`do` block), the window is always closed and the log always saved: at the end of the block, after `ESC` (the program continues after the block) and after an error in the block (the error is then rethrown). Without the `do` block, `ESC` throws an error from the function that shows the next frame, and the window is closed with `test_close!()`.

# Arguments

- `f::Function`: test, `f(w)`
- `file_name::String=""`: CSV file for the log of the presented stimuli; the times of all flips are written to `<name>_flips.csv`, the pressed keys to `<name>_keys.csv`, the clicks of the mouse to `<name>_clicks.csv` and the played sounds to `<name>_sounds.csv` (if there are any) and the settings (monitor, refresh rate, date, whether the test was aborted) to `<name>_info.toml`; empty: the log is not saved. The files are written during the test, see below
- `overwrite::Bool=false`: overwrite existing log files
- `fullscreen::Bool=true`: full screen; `false`: a window of the size `size`, for developing a test
- `size::Tuple{Int64, Int64}=(1200, 800)`: size of the window in pixels (if not full screen)
- `monitor::Int64=0`: number of the monitor (0: primary monitor)
- `bg=:gray50`: background color
- `gamma::Union{Nothing, Real, AbstractVector{<:Real}}=nothing`: gamma correction: exponent of the monitor, one for all colors or `[red, green, blue]`, measured with a photometer (see `test_gamma()`); the luminance is then proportional to the values of the colors, e.g. `:gray50` is half of the luminance of white; `nothing`: no correction
- `dither::Bool=false`: more than 256 levels of luminance, for low contrasts, see below
- `cursor::Bool=false`: show the mouse cursor; clicks are logged also when it is hidden
- `sound_device::String=""`: name of the sound output, see `test_sound!()`; empty: the default output of the system
- `sound_latency::Real=$_TEST_SOUND_LATENCY`: latency of the sound in seconds, see `test_sound!()`
- `sound_output_delay::Real=0`: measured delay of the sound output (sound card, headphones) in seconds: how much later than the picture a sound with `delay = 0` is heard; the sounds are requested earlier by this time and the onsets in the log are corrected, see `test_sound!()`
- `sound_calibration::Union{Nothing, Tuple{Real, Real}}=nothing`: `(level, spl)`: level of a tone and its sound pressure level in dB SPL measured with a sound level meter, for sounds with `level_spl`, see `test_sound!()`
- `visible::Bool=true`: `false`: hidden window with a simulated refresh, for testing scripts without a display; not full screen

# Returns

- `w::NeuroAnalyzer.TESTWINDOW`: window and the log: `w.events` (block and trial (`w.block` and `w.trial` at the onset, set by the test), label, onset and duration in s, number of frames, dropped frames), `w.keys` (all pressed keys and mouse buttons, their times and durations: how long they were held down, `NaN`: not released), `w.clicks` (clicks of the mouse: button, position in pixels from the center, time, clicked control), `w.sounds` (played sounds: block, trial, label, onset and duration in s, volume of the left and right channel), `w.flips` (times of all flips in s), `w.dropped` (refreshes missed before each flip), `w.refresh_rate` (Hz), `w.aborted`; times are in seconds from the opening of the window

# Notes

- `w.sync` is the source of the flip times. `:oml`: reported by the display system (Linux with X11 or XWayland and a graphics driver with `GLX_OML_sync_control`); `:present`: reported by the X server (Present extension) for other drivers that use it; `:swap`: the time when the driver returned from the flip, which may be before the picture is shown; `:timer`: the display is not synchronized, frames are timed by the clock (do not use for an experiment). The rate of the flips measured when the window was opened (Hz) and the shortest, median and longest interval between them (ms) are saved as `flip_rate` and `flip_intervals_ms` in `<name>_info.toml`; `:timer` is used if the rate is more than 1.5 times that of the monitor. `flips_ahead_ms` in the same file: how much too early the flips are logged, at least (ms), measured with frames delayed on purpose when the window is opened; if it is more than a quarter of a frame, there is a warning (`:present` and `:swap`): the response times are then too long.
- The times are those of the flip, not of the light: the delay of the monitor (scan-out from the top to the bottom of the screen, processing, response of the pixels) is constant for a given monitor and must be measured with a photodiode.
- While the window is minimized, the test is paused; the pause is logged as dropped frames. With X11, a window covered by another one is not detected.
- The log is saved during the test: when `w.block` or `w.trial` changes and at least every second, the finished rows are added to the files, so that a crash of Julia or a power failure loses only the current trial (up to about 1 s of the data). The files are written in the background: the presentation does not wait for the disk. When the window is closed, they are replaced by complete ones. `interrupted = true` in `<name>_info.toml`: the program ended without closing the window; the stimulus that was on the screen and the sounds that were still played (and those after them) are then missing.
- Anti-aliasing of the edges is off, so that images and gratings are shown without modification.
- The power saving of the monitor (dimming, switching off) is blocked while the window is open, on Linux with KDE Plasma or GNOME; the settings of the system are not changed. If this is not possible, there is a warning in full screen (Linux with X11); on Windows and macOS turn it off before the test. A monitor that is already asleep is an error (Linux; with X11 the program `xset` is required). Turn off also the automatic lock of the screen.
- Recordings that are running (`recorder()`) get markers at the onset of the stimuli with a label and of the sounds (type `"stim"`) and at the presses of the keys (type `"response"`).
- Gamma correction applies to everything in the window, including the background. Photographs are already encoded for a monitor without the correction: with it they look too bright and pale.
- The monitor receives 8 bits per channel. Without dithering, a grating with a contrast of 0.01 has only 3 levels of gray, and with gamma correction some neighboring levels become identical (for `gamma = 2.2`, 184 of the 256 levels of 8-bit colors remain different). With `dither = true` each pixel is rounded up or down at random, independently in each frame, so that its mean luminance is correct (noisy-bit method, Allard and Faubert 2008). The noise has at most 1 level and is normally invisible; levels that can be shown exactly have no noise. Use colors that are not limited to 8 bits, e.g. `RGBf(0.503, 0.503, 0.503)`.

# See also

`test_close!()`, `test_show!()`, `test_timing()`

# Examples

```julia
using GLMakie
w = test_window(; file_name = "test.csv") do w
    cross = text!(w.scene, 0, 0; text = "+", fontsize = 80, align = (:center, :center), visible = false)
    square = poly!(w.scene, Rect(-100, -100, 200, 200); color = :white, visible = false)
    trial = function (w)
        test_show!(w, cross; duration = 0.5, label = "fixation")
        test_show!(w, square; duration = 0.1, label = "square")
        test_show!(w; duration = 1.0)
    end
    test_prepare!(trial, w)
    for _ = 1:10
        trial(w)
    end
end
w.events
```
"""
function test_window(;
    file_name::String = "",
    overwrite::Bool = false,
    fullscreen::Bool = true,
    size::Tuple{Int64, Int64} = (1200, 800),
    monitor::Int64 = 0,
    bg = :gray50,
    gamma::Union{Nothing, Real, AbstractVector{<:Real}} = nothing,
    dither::Bool = false,
    cursor::Bool = false,
    sound_device::String = "",
    sound_latency::Real = _TEST_SOUND_LATENCY,
    sound_output_delay::Real = 0,
    sound_calibration::Union{Nothing, Tuple{Real, Real}} = nothing,
    visible::Bool = true,
)::NA.TESTWINDOW
    G = GLMakie.GLFW

    # validate before the window opens: a test must not fail when its log is saved
    if file_name != ""
        isdir(dirname(abspath(file_name))) ||
            throw(ArgumentError("Folder $(dirname(abspath(file_name))) does not exist."))
        for f in _test_log_files(file_name)
            isfile(f) && !overwrite &&
                throw(
                    ArgumentError(
                        "File $f already exists; use overwrite=true to overwrite.",
                    ),
                )
        end
    end
    all(size .> 0) || throw(ArgumentError("size must be > 0."))
    monitor >= 0 || throw(ArgumentError("monitor must be ≥ 0."))
    0 < sound_latency <= 1 || throw(ArgumentError("sound_latency must be > 0 and ≤ 1."))
    abs(sound_output_delay) <= 1 ||
        throw(ArgumentError("sound_output_delay must be in [-1, 1] s."))
    isnothing(sound_calibration) ||
        all(isfinite, sound_calibration) && sound_calibration[1] <= 0 ||
        throw(ArgumentError("sound_calibration must be (level ≤ 0, dB SPL)."))
    isnothing(gamma) || (gamma = _test_check_gamma(gamma))

    # monitor and its current video mode
    nominal = 60.0
    header = Dict{Symbol, Any}(:date => string(Dates.now()), :os => string(Sys.KERNEL))
    if visible
        monitors = G.GetMonitors()
        isempty(monitors) && throw(ArgumentError("No monitor is available."))
        monitor <= length(monitors) ||
            throw(ArgumentError("monitor must be ≤ $(length(monitors))."))
        mon = monitor == 0 ? G.GetPrimaryMonitor() : monitors[monitor]
        mode = G.GetVideoMode(mon)
        mode.refreshrate > 0 && (nominal = Float64(mode.refreshrate))
        fullscreen && (size = (Int64(mode.width), Int64(mode.height)))
        mm = G.GetMonitorPhysicalSize(mon)
        header[:monitor] = G.GetMonitorName(mon)
        _test_check_asleep(String(header[:monitor]))
        header[:monitor_size_px] = [Int64(mode.width), Int64(mode.height)]
        header[:monitor_size_mm] = [Int64(mm.width), Int64(mm.height)]
    else
        fullscreen = false
    end
    header[:nominal_refresh_rate] = nominal
    header[:fullscreen] = fullscreen
    isnothing(gamma) || (header[:gamma] = gamma)
    header[:dither] = dither
    header[:sound_device] = sound_device
    header[:sound_latency] = Float64(sound_latency)
    header[:sound_output_delay] = Float64(sound_output_delay)
    isnothing(sound_calibration) ||
        (header[:sound_calibration] = collect(Float64, sound_calibration))

    # 1 unit of the scene = 1 pixel of the screen
    scene = GLMakie.Scene(;
        size = size,
        backgroundcolor = bg,
        camera = GLMakie.campixel!,
    )
    # origin at the center, also after the window is resized
    GLMakie.on(GLMakie.viewport(scene); update = true) do a
        s = GLMakie.widths(a)
        GLMakie.translate!(scene, s[1] / 2, s[2] / 2, 0)
        return nothing
    end

    # fxaa = false: post-processing would modify the pixels of the stimuli
    screen = GLMakie.Screen(;
        start_renderloop = false,
        visible          = visible,
        vsync            = true,
        render_on_demand = false,
        fxaa             = false,
        ssao             = false,
        scalefactor      = 1.0,
        px_per_unit      = 1.0,
        decorated        = !fullscreen,
        focus_on_show    = true,
        title            = "NeuroTester",
    )

    w = TESTWINDOW(
        screen,
        scene,
        nominal,
        :timer,
        time_ns(),
        Float64[],
        Int64[],
        _test_events(),
        _test_keys(),
        _test_clicks(),
        _test_sounds(),
        DataFrame(),
        "",
        0,
        0,
        false,
        "", # set after the warm-up: nothing to save before
        header,
        nothing,
        nothing,
        GLMakie.AbstractPlot[],
        nothing,
        Tuple{String, Int64, Int64}[],
        nothing,
        IdDict{Any, Any}(),
        nothing,
    )

    try
        visible && _test_block_power!(w, fullscreen)
        display(screen, scene)
        win = GLMakie.to_native(screen)
        isnothing(gamma) && !dither ||
            _test_output!(w, isnothing(gamma) ? ones(3) : gamma, dither)

        # ESC or closing the window: the next flip stops the test
        GLMakie.on(GLMakie.events(scene).keyboardbutton; priority = typemax(Int)) do e
            _test_keyboard!(w, e)
            return GLMakie.Consume(false)
        end
        GLMakie.on(GLMakie.events(scene).mousebutton; priority = typemax(Int)) do e
            _test_button!(w, e)
            return GLMakie.Consume(false)
        end
        # characters: of the layout of the keyboard set in the system
        GLMakie.on(GLMakie.events(scene).unicode_input; priority = typemax(Int)) do c
            _test_type!(w, c)
            return GLMakie.Consume(false)
        end
        GLMakie.on(GLMakie.events(scene).window_open) do is_open
            # not when the window is closed by test_close!()
            is_open || isnothing(w.screen) || (w.aborted = true)
            return nothing
        end

        if fullscreen
            # stay on the monitor when another window (e.g. on a second monitor) gets the focus
            G.SetWindowAttrib(win, G.AUTO_ICONIFY, false)
            G.SetWindowMonitor(win, mon, 0, 0, mode.width, mode.height, mode.refreshrate)
            # the window manager resizes the window asynchronously
            t = time()
            while time() - t < 2
                GLMakie.pollevents(screen, GLMakie.Makie.BackendTick)
                s = G.GetFramebufferSize(win)
                (s.width, s.height) == size && Base.size(scene) == size && break
                Libc.systemsleep(0.01)
            end
        end
        if visible
            cursor || G.SetInputMode(win, G.CURSOR, G.CURSOR_HIDDEN)
            s = G.GetFramebufferSize(win)
            (Int64(s.width), Int64(s.height)) == Base.size(scene) || _warn(
                "The window has $(s.width) × $(s.height) pixels, the scene $(join(Base.size(scene), " × ")): stimuli will be scaled.",
            )
            GLMakie.gl_switch_context!(win)
            G.SwapInterval(1)
            w.sync = :swap
            if _test_has_oml()
                header[:oml_wait] = G.GetProcAddress("glXWaitForSbcOML")
                header[:oml_get] = G.GetProcAddress("glXGetSyncValuesOML")
                C_NULL in (header[:oml_wait], header[:oml_get]) || (w.sync = :oml)
            end
            p = w.sync === :swap ? _test_present(win) : nothing
            if !isnothing(p)
                header[:present] = p
                if _test_present_works(w)
                    w.sync = :present
                else
                    _test_present_close!(p)
                    delete!(header, :present)
                end
            end
        end
        header[:size_px] = collect(Base.size(scene))

        _test_measure!(w, nominal)
        if visible && G.GetWindowAttrib(win, G.FOCUSED) == 0
            ccall(
                (:glfwFocusWindow, GLMakie.GLFW.libglfw),
                Cvoid,
                (GLMakie.GLFW.Window,),
                win,
            )
            _test_poll!(w, _test_time(w) + 0.2)
            G.GetWindowAttrib(win, G.FOCUSED) == 0 && _warn(
                "The test window does not have the keyboard focus: click it, or the keys are not received.",
            )
        end
        # compile the functions used during the presentation, also those of the keyboard and mouse
        # and those of GLMakie called by GLFW: otherwise the first pressed key is logged 30 ms late
        w.typed = Tuple{Char, Float64}[]
        for (set!, args) in (
            (G.SetMouseButtonCallback, (G.MOUSE_BUTTON_LEFT, G.PRESS, Int32(0))),
            (G.SetMouseButtonCallback, (G.MOUSE_BUTTON_LEFT, G.RELEASE, Int32(0))),
            (G.SetCharCallback, (' ',)),
            (G.SetKeyCallback, (G.KEY_SPACE, Int32(0), G.PRESS, Int32(0))),
            (G.SetKeyCallback, (G.KEY_SPACE, Int32(0), G.RELEASE, Int32(0))),
        )
            callback = set!(win, nothing) # returns the current one
            callback(win, args...)
            set!(win, callback)
        end
        w.typed = nothing
        for _ = 1:2
            w.aborted || test_show!(w; frames = 3, end_keys = ["space"])
        end
        # also those that add markers to a recording
        r = _recorder(_nill; fs = 1, nch = 1)
        _test_key!(w, "space", 0.0)
        push!(w.sounds, ("", 0, "", 0.0, 0.0, 1.0, 1.0))
        _test_mark!(w, _TestMarked(0, 0, 0, Int64[]), [r])
        _test_mark!(w)
        empty!(w.sounds)
        if file_name != "" && !w.aborted
            # also those that save the log, with a row in each table
            w.file_name = file_name
            _test_log_open!(w)
            push!(w.sounds, ("", 0, "", 0.0, 0.0, 1.0, 1.0))
            w.trial = 1
            _test_log!(w)
            _test_flip!(w)
            isnothing(w.log) || foreach(wait, w.log.tasks)
            _test_log!(w)
            w.trial = 0
        end
        _test_reset!(w)
        w.t0 = time_ns()
        w.marked = _TestMarked(0, 0, 0, Int64[])
        header[:date] = string(Dates.now())
        w.file_name = file_name
        if file_name != ""
            _test_log_open!(w) # empty files
            _test_log_info(w; interrupted = true)
        end
        GC.gc()
    catch
        # do not leave a full-screen window behind
        w.screen = nothing
        _test_log_close!(w)
        _test_unblock_power!(w)
        GLMakie.destroy!(screen)
        rethrow()
    end

    _info(
        "Test window: $(join(Base.size(scene), " × ")) px, refresh rate: $(round(w.refresh_rate; digits = 2)) Hz, flip times: $(w.sync)",
    )
    return w
end

function test_window(f::Function; kwargs...)::NA.TESTWINDOW
    w = test_window(; kwargs...)
    try
        f(w)
    catch err
        err isa _TestAborted || rethrow()
    finally
        test_close!(w)
    end
    w.aborted && _info("The test was aborted by the user")
    return w
end

"""
    test_close!(w)

Close the test window and save its log (if `file_name` was given to `test_window()`). The last stimulus stays on the screen for its full duration; sounds are stopped. Does nothing if the window is already closed.

# Arguments

- `w::NeuroAnalyzer.TESTWINDOW`

# Returns

- `Nothing`

# See also

`test_window()`, `test_show!()`, `test_timing()`
"""
function test_close!(w::NA.TESTWINDOW)::Nothing
    isnothing(w.screen) && return nothing
    try
        # end the last stimulus
        if w.pending > 0 && isopen(w.screen)
            _test_flip!(w)
        elseif w.pending > 0
            w.events[w.pending, :duration] = _test_time(w) - w.events[w.pending, :onset]
        end
    finally
        screen = w.screen
        w.screen = nothing
        _test_unblock_power!(w)
        haskey(w.header, :present) && _test_present_close!(pop!(w.header, :present))
        try
            _test_sound_close!(w)
            _test_mark!(w)
        finally
            try
                GLMakie.destroy!(screen)
            finally
                # trials that were not started (the test was aborted)
                ncol(w.trials) > 0 && filter!(:onset => !ismissing, w.trials)
                w.file_name != "" && _test_save(w)
            end
        end
    end
    return nothing
end

"""
    test_flip!(w)

Draw the current state of the scene and show it at the next vertical refresh of the monitor (flip). The function returns when the new frame is on the screen.

Use it to control every frame; `test_show!()` shows stimuli for a given time.

# Arguments

- `w::NeuroAnalyzer.TESTWINDOW`

# Returns

- `t::Float64`: time of the flip, in seconds from the opening of the window

# See also

`test_show!()`, `test_time()`, `test_frames()`

# Examples

```julia
w = test_window()
s = test_stimulus!(w, :text; text = "+")
s.visible = true
t = test_flip!(w)   # time of the flip
test_close!(w)
```
"""
function test_flip!(w::NA.TESTWINDOW)::Float64
    _test_check_open(w)
    return _test_flip_check!(w)
end

"""
    test_show!(w, stimuli...; <keyword arguments>)
    test_show!(f, w, stimuli...; <keyword arguments>)

Show stimuli for a given time and log them in `w.events`.

The stimuli appear at the next vertical refresh. The function returns during their last frame, so that the stimuli of the next `test_show!()` replace them exactly after their duration; calculations between two calls that take longer than the rest of the frame (e.g. 16.7 ms at 60 Hz) prolong the first stimulus, which is logged as dropped frames. If frames are dropped during the presentation, the remaining ones are skipped to keep the duration.

# Arguments

- `f::Function`: function called before each frame, `f(i)`, where `i` is the number of refreshes since the onset (0: first frame), e.g. to change the color or the position of a stimulus
- `w::NeuroAnalyzer.TESTWINDOW`
- `stimuli`: Makie plots in `w.scene`, made visible for this time; none: empty screen (or only the plots that are always visible)
- `duration::Union{Nothing, Real}=nothing`: duration in seconds, rounded to a whole number of frames (see `test_frames()`)
- `frames::Union{Nothing, Int64}=nothing`: duration in frames, instead of `duration`
- `label::String`: name of the event in the log; default: `"stimulus"`, without stimuli `"blank"`
- `sound::Union{NeuroAnalyzer.TESTSOUND, Vector{NeuroAnalyzer.TESTSOUND}}`: sounds created with `test_sound!()`; they start 2 × latency of the sound after the onset of the stimuli (the same time in each trial, see `test_sound!()`), or at the time given by their `delay`, and are played to their end, also when the presentation ends earlier
- `next_sound`: sounds that will be given to the next `test_show!()`; required only for sounds with a `delay` shorter than 2 × latency (e.g. `delay = 0`), which must be requested before the onset of their stimuli; without it (or if this presentation is too short or ended by a key) the last picture before them stays on the screen longer by the time that the sounds need (3 frames at 60 Hz)
- `end_keys::Vector{String}=String[]`: end the presentation when one of these keys is pressed (names of the keys: see `test_response()`); with `duration = Inf` the stimuli are shown until the key is pressed (`frames` is 0 in the log)

# Returns

- `t::Float64`: onset of the stimuli, in seconds from the opening of the window

# See also

`test_sound!()`, `test_play!()`, `test_stop!()`, `test_window()`, `test_close!()`, `test_timing()`, `test_stimulus!()`, `test_response()`, `test_flip!()`

# Examples

```julia
# square flickering at 1/4 of the refresh rate (15 Hz at 60 Hz) for 2 s
test_show!(w, square; duration = 2, label = "flicker") do i
    square.color = mod(i, 4) < 2 ? :white : :black
end
```
"""
function test_show!(
    @nospecialize(f::Function),
    w::NA.TESTWINDOW,
    @nospecialize(stimuli::GLMakie.AbstractPlot...);
    duration::Union{Nothing, Real} = nothing,
    frames::Union{Nothing, Int64} = nothing,
    label::String = isempty(stimuli) ? "blank" : "stimulus",
    sound::Union{TESTSOUND, Vector{TESTSOUND}} = TESTSOUND[],
    next_sound::Union{TESTSOUND, Vector{TESTSOUND}} = TESTSOUND[],
    end_keys::Vector{String} = String[],
)::Float64
    _test_check_open(w)
    xor(isnothing(duration), isnothing(frames)) ||
        throw(ArgumentError("Either duration or frames must be given."))
    _test_check_keys(end_keys)
    n = if isnothing(frames)
        # until a key is pressed
        duration == Inf && !isempty(end_keys) ? typemax(Int64) : test_frames(w, duration)
    else
        frames
    end
    n >= 1 || throw(ArgumentError("frames must be ≥ 1."))

    sounds = sound isa TESTSOUND ? [sound] : sound
    next = next_sound isa TESTSOUND ? [next_sound] : next_sound
    foreach(s -> _test_check_sound(w, s), [sounds; next])
    is_over(onset) = !isempty(end_keys) && _test_key_row(w, end_keys, onset, Inf) > 0
    return _test_show!(
        f, w, collect(GLMakie.AbstractPlot, stimuli), n, label, is_over, sounds, next,
    )
end

function test_show!(
    w::NA.TESTWINDOW,
    @nospecialize(stimuli::GLMakie.AbstractPlot...);
    kwargs...,
)::Float64
    return test_show!(Returns(nothing), w, stimuli...; kwargs...)
end

"""
    test_prepare!(w)
    test_prepare!(f, w)

Prepare the presentation, without changing the screen: draw all stimuli of the scene once, so that their first presentation is not delayed by compiling the code and loading the data to the graphics card, and rehearse the function `f`.

The first run of any Julia code is slow (it is compiled), which drops frames in the first trial. Use the second method to run the code of a trial (each kind of trial once) before the test: it is executed at full speed, its frames are drawn but not shown, its sounds are not played and its events are not logged. Then the screen is repeated for 10 frames, so that the timing of the first trial is stable: start the trial immediately after `test_prepare!()`.

Call it when all stimuli have been added to `w.scene`, before the first trial, and again after adding new ones.

# Arguments

- `f::Function`: code to rehearse, `f(w)`
- `w::NeuroAnalyzer.TESTWINDOW`

# Returns

- `Nothing`

# See also

`test_show!()`, `test_stimulus!()`

# Examples

```julia
function trial(w, cross, square)
    test_show!(w, cross; duration = 0.5, label = "fixation")
    test_show!(w, square; duration = 0.1, label = "square")
end
test_prepare!(w) do w
    trial(w, cross, square)
end
```
"""
function test_prepare!(f::Function, w::NA.TESTWINDOW)::Nothing
    _test_check_open(w)
    # the current state of the scene stays on the screen during the rehearsal
    is_shown = w.pending > 0
    is_shown && _test_flip_check!(w)
    plots = copy(w.scene.plots)
    was_visible = Bool[p.visible[] for p in plots]
    sync = w.sync
    n_flips = length(w.flips)
    n_events = nrow(w.events)
    n_keys = nrow(w.keys)
    n_clicks = nrow(w.clicks)
    block, trial = w.block, w.trial
    # keys and clicks since the beginning of the rehearsal
    forget! = function ()
        n_keys < nrow(w.keys) && deleteat!(w.keys, (n_keys + 1):nrow(w.keys))
        filter!(h -> h[2] <= n_keys, w.held)
        w.typed = nothing
        n_clicks < nrow(w.clicks) &&
            deleteat!(w.clicks, (n_clicks + 1):nrow(w.clicks))
        return nothing
    end
    w.sync = :none
    try
        # the back buffer is drawn again before the next flip
        for p in plots
            p.visible = true
        end
        _test_flip!(w)
        for (p, v) in zip(plots, was_visible)
            p.visible = v
        end
        _test_flip!(w)
        f(w)
        # saving of the trials: their columns are different in each experiment
        isnothing(w.log) || ncol(w.trials) == 0 ||
            _test_csv(_test_log_table(w, :trials, 1:min(1, nrow(w.trials))), false)
    finally
        # remove the rehearsal from the log
        w.sync = sync
        resize!(w.flips, n_flips)
        resize!(w.dropped, n_flips)
        deleteat!(w.events, (n_events + 1):nrow(w.events))
        forget!()
        w.block, w.trial = block, trial
        w.pending = 0
        empty!(w.shown)
        isnothing(w.audio) || _test_sound_forget!(w.audio)
        for (p, v) in zip(plots, was_visible)
            p.visible = v
        end
    end
    # tasks of other packages (timers) that waited during the rehearsal: now rather than in the first
    # trial
    sleep(0.001)
    # collect the garbage now rather than during the presentation
    GC.gc()
    _test_sound_settle!(w)
    # only if it is known what is on the screen: nothing yet or the scene shown above
    is_empty = isempty(w.flips)
    w.sync !== :timer && (is_empty || is_shown) && _test_settle!(w, is_empty)
    # keys pressed in the meantime still wait in the queue of the system: without this they would be
    # taken for the response to the first stimulus
    _test_input!(w)
    forget!()
    isnothing(w.marked) || (w.marked.keys = nrow(w.keys))
    return nothing
end

test_prepare!(w::NA.TESTWINDOW)::Nothing = test_prepare!(Returns(nothing), w)

"""
    test_response(w; <keyword arguments>)

First key pressed in a period of time.

The keyboard is read continuously while the test waits for the next frame, so that the times of the keys are not rounded to frames (`w.sync = :swap`: it is not read during the last 40% of each frame). The delay of the keyboard itself (from several to tens of milliseconds, depending on the model) is included.

# Arguments

- `w::NeuroAnalyzer.TESTWINDOW`
- `keys::Vector{String}=["any"]`: accepted keys; other keys are ignored. Names: `"a"`–`"z"`, `"0"`–`"9"`, `"space"`, `"enter"`, `"left"`, `"right"`, `"up"`, `"down"`, `"page_up"`, `"page_down"`, `"home"`, `"end"`, `"tab"`, `"backspace"`, `"f1"`–`"f12"`, `"left_shift"`, `"right_shift"`, `"left_control"`, `"right_control"`, `"kp_0"`–`"kp_9"` and `"kp_enter"` (numeric keypad), etc., always in lower case (`ESC` stops the test); `"any"`: any key; buttons of the mouse: `"mouse_left"`, `"mouse_right"` and `"mouse_middle"` (not included in `"any"`; positions of the clicks: `test_click()`). Letters are the positions of the keys on the US keyboard, e.g. `"y"` is the key Z of the German keyboard
- `from::Real=0`: start of the period (e.g. the onset returned by `test_show!()`), seconds from the opening of the window
- `to::Real=Inf`: end of the period

# Returns

- `r::Union{Nothing, @NamedTuple{key::String, rt::Float64, duration::Float64}}`: key, response time from `from` in seconds, and how long the key was held down, in seconds (`NaN`: it has not been released yet); `nothing` if no key was pressed

All keys pressed in this period: `test_responses()`.

# See also

`test_responses()`, `test_click()`

# Examples

```julia
t = test_show!(w, square; duration = 2, end_keys = ["left", "right"])
r = test_response(w; keys = ["left", "right"], from = t)
```
"""
function test_response(
    w::NA.TESTWINDOW;
    keys::Vector{String} = ["any"],
    from::Real = 0,
    to::Real = Inf,
)::Union{Nothing, @NamedTuple{key::String, rt::Float64, duration::Float64}}
    _test_check_keys(keys)
    i = _test_key_row(w, keys, Float64(from), Float64(to))
    i == 0 && return nothing
    return (key = w.keys.key[i], rt = w.keys.time[i] - from, duration = w.keys.duration[i])
end

"""
    test_responses(w; <keyword arguments>)

All keys pressed in a period of time, e.g. in tapping tasks or when the participant reproduces a sequence.

# Arguments

- `w::NeuroAnalyzer.TESTWINDOW`
- `keys::Vector{String}=["any"]`: accepted keys, see `test_response()`
- `from::Real=0`: start of the period (e.g. the onset returned by `test_show!()`), seconds from the opening of the window
- `to::Real=Inf`: end of the period

# Returns

- `df::DataFrame`: a row for each pressed key: `key`, `rt` (time from `from`) and `duration` (how long it was held down; `NaN`: it has not been released yet), in seconds

# See also

`test_response()`, `test_click()`

# Examples

```julia
t = test_show!(w, go; duration = 10)
taps = test_responses(w; keys = ["space"], from = t)
```
"""
function test_responses(
    w::NA.TESTWINDOW;
    keys::Vector{String} = ["any"],
    from::Real = 0,
    to::Real = Inf,
)::DataFrame
    _test_check_keys(keys)
    rows = findall(
        r -> from <= r.time < to && _test_is_key(keys, r.key), eachrow(w.keys),
    )
    df = w.keys[rows, :]
    df.time .-= from
    return DataFrames.rename!(df, :time => :rt)
end

"""
    test_frames(w, duration)

Number of frames closest to a duration at the measured refresh rate (at least 1). The duration on the screen is `test_frames(w, duration) / w.refresh_rate`, e.g. at 60 Hz stimuli can be shown for 16.7, 33.3, 50 ms, etc.

# Arguments

- `w::NeuroAnalyzer.TESTWINDOW`
- `duration::Real`: duration in seconds

# Returns

- `n::Int64`

# See also

`test_show!()`
"""
function test_frames(w::NA.TESTWINDOW, duration::Real)::Int64
    isfinite(duration) && duration > 0 || throw(ArgumentError("duration must be > 0."))
    return max(1, round(Int64, duration * w.refresh_rate))
end

"""
    test_time(w)

Current time on the clock of the test window, to compare with the times of flips.

# Arguments

- `w::NeuroAnalyzer.TESTWINDOW`

# Returns

- `t::Float64`: seconds from the opening of the window

# See also

`test_flip!()`
"""
test_time(w::NA.TESTWINDOW)::Float64 = _test_time(w)

"""
    test_timing(w)

Summarize the timing of a test: how regular the flips were and how many refreshes were missed. The intervals include the time between presentations (e.g. preparing the next trial).

# Arguments

- `w::NeuroAnalyzer.TESTWINDOW`: also after the window was closed

# Returns

Named tuple:

- `refresh_rate::Float64`: measured refresh rate in Hz
- `sync::Symbol`: source of the flip times (see `test_window()`)
- `n_flips::Int64`: number of flips
- `n_dropped::Int64`: number of missed refreshes
- `m::Float64`: mean interval between flips without dropped frames, in ms
- `sd::Float64`: standard deviation of these intervals, in ms
- `max::Float64`: longest interval between flips, in ms

# See also

`test_window()`, `test_close!()`, `test_show!()`, `test_flip!()`, `test_frames()`
"""
function test_timing(
    w::NA.TESTWINDOW,
)::@NamedTuple{
    refresh_rate::Float64,
    sync::Symbol,
    n_flips::Int64,
    n_dropped::Int64,
    m::Float64,
    sd::Float64,
    max::Float64,
}
    d = diff(w.flips) .* 1000
    ok = d[w.dropped[2:end] .== 0]
    return (
        refresh_rate = w.refresh_rate,
        sync         = w.sync,
        n_flips      = length(w.flips),
        n_dropped    = sum(w.dropped),
        m            = isempty(ok) ? NaN : mean(ok),
        sd           = length(ok) < 2 ? NaN : std(ok),
        max          = isempty(d) ? NaN : maximum(d),
    )
end
