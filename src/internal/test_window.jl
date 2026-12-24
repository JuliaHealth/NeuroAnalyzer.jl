# presentation engine of NeuroTester: rendering, flips and their time stamps (see test_window())
#
# The window is a GLMakie screen without the GLMakie render loop: every frame is drawn and flipped
# here, so that the program knows which refresh shows it.

# the test was aborted by the user (ESC or closing the window)
struct _TestAborted <: Exception end
Base.showerror(io::IO, ::_TestAborted) = print(io, "The test was aborted by the user.")

# events table of a new window
_test_events()::DataFrame = DataFrame(;
    block    = String[],
    trial    = Int64[],
    label    = String[],
    onset    = Float64[],
    duration = Float64[],
    frames   = Int64[],
    dropped  = Int64[],
)

# seconds from the opening of the window
_test_time(w::TESTWINDOW)::Float64 = (time_ns() - w.t0) / 1e9

_test_check_open(w::TESTWINDOW)::Nothing =
    isnothing(w.screen) ? throw(ArgumentError("The test window is closed.")) : nothing

# files of the log
function _test_log_files(
    file_name::String,
)::@NamedTuple{
    events::String,
    flips::String,
    keys::String,
    trials::String,
    info::String,
}
    base = replace(file_name, r"\.csv$"i => "")
    return (
        events = file_name,
        flips  = base * "_flips.csv",
        keys   = base * "_keys.csv",
        trials = base * "_trials.csv",
        info   = base * "_info.toml",
    )
end

# names of the keys: those of Makie, digits without the underscore
_test_key_name(k::GLMakie.Keyboard.Button)::String = replace(string(k), r"^_(?=\d)" => "")

# check the names of response keys; "any": all keys
function _test_check_keys(keys::Vector{String})::Nothing
    valid = _test_key_name.(collect(instances(GLMakie.Keyboard.Button)))
    for k in keys
        k == "escape" && throw(ArgumentError("The key \"escape\" stops the test."))
        k == "any" || (k in valid && k != "unknown") ||
            throw(
                ArgumentError(
                    "Unknown key \"$k\"; keys are named e.g. \"a\", \"1\", \"space\", \"enter\", \"left\", \"kp_1\" (lower case).",
                ),
            )
    end
    return nothing
end

# log a pressed key
function _test_key!(w::TESTWINDOW, key::String)::Nothing
    push!(w.keys, (key, _test_time(w)))
    return nothing
end

# row of the first of `keys` pressed at or after `from` and before `to`; 0: none
function _test_key_row(
    w::TESTWINDOW,
    keys::Vector{String},
    from::Float64,
    to::Float64,
)::Int64
    k = w.keys.key::Vector{String}
    t = w.keys.time::Vector{Float64}
    for i = searchsortedfirst(t, from):length(t)
        t[i] < to || break
        ("any" in keys || k[i] in keys) && return i
    end
    return 0
end

# read the keyboard until the time `t`
function _test_poll!(w::TESTWINDOW, t::Float64)::Nothing
    while true
        GLMakie.GLFW.PollEvents()
        left = t - _test_time(w)
        left > 0 || break
        left > 0.0005 && Libc.systemsleep(0.0003)
    end
    return nothing
end

# time of the last flip reported by the X server (GLX_OML_sync_control), in s, and the number of
# completed flips; time is NaN if not available
# `wait = true`: wait until all requested flips are completed
function _test_oml(w::TESTWINDOW; wait::Bool)::Tuple{Float64, Int64}
    win = GLMakie.to_native(w.screen)
    dpy = ccall((:glfwGetX11Display, GLMakie.GLFW.libglfw), Ptr{Cvoid}, ())
    drw = ccall(
        (:glfwGetGLXWindow, GLMakie.GLFW.libglfw),
        Culong,
        (GLMakie.GLFW.Window,),
        win,
    )
    ust = Ref{Int64}(0) # time of the flip, μs, the clock of time_ns() on Linux
    # refresh counter; not used: under XWayland it counts the flips, not the refreshes
    msc = Ref{Int64}(0)
    sbc = Ref{Int64}(0)
    ok = if wait
        fptr = w.header[:oml_wait]::Ptr{Cvoid}
        ccall(
            fptr,
            Cint,
            (Ptr{Cvoid}, Culong, Int64, Ref{Int64}, Ref{Int64}, Ref{Int64}),
            dpy, drw, 0, ust, msc, sbc,
        )
    else
        fptr = w.header[:oml_get]::Ptr{Cvoid}
        ccall(
            fptr,
            Cint,
            (Ptr{Cvoid}, Culong, Ref{Int64}, Ref{Int64}, Ref{Int64}),
            dpy, drw, ust, msc, sbc,
        )
    end
    t = ok == 1 && ust[] > 0 ? (ust[] * 1000 - Int64(w.t0)) / 1e9 : NaN
    return (t, sbc[])
end

# request a flip and read the keyboard until it is completed; returns its time
# While the window is not visible (minimized, covered, on another desktop) flips are not completed:
# the test is paused, but can be aborted. Blocking functions must not be called then.
function _test_flip_oml!(w::TESTWINDOW)::Float64
    _, n = _test_oml(w; wait = false)
    GLMakie.GLFW.SwapBuffers(GLMakie.to_native(w.screen))
    start = _test_time(w)
    paused = false
    while !w.aborted
        GLMakie.GLFW.PollEvents()
        _, k = _test_oml(w; wait = false)
        k > n && return _test_oml(w; wait = true)[1]
        if !paused && _test_time(w) - start > 0.5
            paused = true
            _warn("The test window is not visible: the test is paused.")
        end
        Libc.systemsleep(paused ? 0.01 : 0.0003)
    end
    return _test_time(w)
end

# can the flip times be read from the X server?
function _test_has_oml()::Bool
    Sys.islinux() || return false
    G = GLMakie.GLFW
    return G.GetPlatform() == G.PLATFORM_X11 && G.ExtensionSupported("GLX_OML_sync_control")
end

# without vertical synchronization: wait for the next refresh of a simulated display
function _test_flip_timer!(w::TESTWINDOW)::Float64
    isempty(w.flips) && return _test_time(w)
    ifi = 1 / w.refresh_rate
    n = max(1, ceil(Int64, (_test_time(w) - w.flips[end]) / ifi))
    t = w.flips[end] + n * ifi
    _test_poll!(w, t)
    return _test_time(w)
end

# draw the scene to the back buffer
function _test_render(w::TESTWINDOW)::Nothing
    GLMakie.poll_updates(w.screen)
    GLMakie.render_frame(w.screen)
    return nothing
end

# draw the scene, show it at the next refresh, log the flip; returns its time
# `poll = false`: do not wait before the flip (measurement of the refresh rate)
function _test_flip!(w::TESTWINDOW; poll::Bool = true)::Float64
    # the driver blocks until the flip: read the keyboard for a part of the frame before it
    poll && w.sync === :swap && !isempty(w.flips) &&
        _test_poll!(w, w.flips[end] + 0.6 / w.refresh_rate)
    _test_render(w)
    if w.sync === :none
        # rehearsal (test_prepare!()): nothing is shown
        GLMakie.glFinish()
        t = _test_time(w)
    elseif w.sync === :timer
        w.screen.config.visible && GLMakie.GLFW.SwapBuffers(GLMakie.to_native(w.screen))
        GLMakie.glFinish()
        t = _test_flip_timer!(w)
    else
        t = NaN
        if w.sync === :oml
            t = _test_flip_oml!(w)
        else
            GLMakie.GLFW.SwapBuffers(GLMakie.to_native(w.screen))
        end
        if isnan(t)
            # the time when the driver has finished the frame
            GLMakie.glFinish()
            t = _test_time(w)
        end
    end

    # refreshes without a new frame since the last flip
    n = isempty(w.flips) ? 0 :
        max(0, round(Int64, (t - w.flips[end]) * w.refresh_rate) - 1)
    push!(w.flips, t)
    push!(w.dropped, n)

    # this flip replaces the last presented stimulus
    if w.pending > 0
        w.events[w.pending, :duration] = t - w.events[w.pending, :onset]
        w.events[w.pending, :dropped] += n
        w.pending = 0
    end

    # keyboard and window events
    GLMakie.pollevents(w.screen, GLMakie.Makie.RegularRenderTick)
    return t
end

# flip and stop the test if it was aborted
function _test_flip_check!(w::TESTWINDOW)::Float64
    # a rehearsal is not logged: the test stops at the first flip after it
    w.sync === :none && return _test_flip!(w)
    t = w.aborted ? NaN : _test_flip!(w)
    if w.aborted
        # the interrupted event ends when the window is closed
        nrow(w.events) > 0 && isnan(w.events[end, :duration]) &&
            (w.pending = nrow(w.events))
        test_close!(w)
        throw(_TestAborted())
    end
    return t
end

# show stimuli for `n` frames or until one of `end_keys` is pressed (n = typemax(Int64): no limit); not specialized: nothing to compile for each combination of
# stimuli, which would delay its first onset
function _test_show!(
    @nospecialize(f::Function),
    w::TESTWINDOW,
    stimuli::Vector{GLMakie.AbstractPlot},
    n::Int64,
    label::String,
    end_keys::Vector{String} = String[],
)::Float64
    frames = n == typemax(Int64) ? 0 : n
    # nobody presses the keys in a rehearsal
    w.sync === :none && frames == 0 && (n = 2)
    was_visible = Bool[s.visible[] for s in stimuli]
    onset = NaN
    try
        for s in stimuli
            s.visible = true
        end
        f(0)
        onset = _test_flip_check!(w)
        push!(w.events, (w.block, w.trial, label, onset, NaN, frames, 0))
        i = 0 # refreshes since the onset
        while i + 1 < n
            isempty(end_keys) || _test_key_row(w, end_keys, onset, Inf) == 0 || break
            f(i + 1)
            _test_flip_check!(w)
            i += 1 + w.dropped[end]
            w.events[end, :dropped] += w.dropped[end]
        end
    finally
        # hidden at the next flip, which ends the event
        for (s, v) in zip(stimuli, was_visible)
            s.visible = v
        end
        isnan(onset) || isnothing(w.screen) || (w.pending = nrow(w.events))
    end
    return onset
end

# refresh rate: least-squares line through the times of the flips against the number of the
# refresh (intervals may span more than one refresh), little affected by single delayed times
function _test_refresh_rate(t::Vector{Float64})::Float64
    d = diff(t)
    m = median(d)
    m > 0 || return Inf
    n = cumsum([0; max.(1, round.(Int64, d ./ m))])
    return var(n) / cov(n, t)
end

# select the source of the flip times and measure the refresh rate; `nominal`: Hz, of the video mode
function _test_measure!(w::TESTWINDOW, nominal::Float64; n::Int64 = 120)::Nothing
    w.refresh_rate = nominal
    if w.sync !== :timer
        # let the window manager finish the transition to full screen
        for _ = 1:30
            _test_flip!(w; poll = false)
        end
        # the times of the X server must be on the clock of time_ns()
        if w.sync === :oml
            t, _ = _test_oml(w; wait = true)
            (isnan(t) || abs(_test_time(w) - t) > 1) && (w.sync = :swap)
        end
        t = [_test_flip!(w; poll = false) for _ = 1:n]
        rate = _test_refresh_rate(t)
        if rate > 1.5 * nominal
            _warn(
                "Flips are not synchronized with the display (vertical synchronization is off?); frames are timed by the clock at $nominal Hz.",
            )
            w.sync = :timer
        else
            abs(rate / nominal - 1) > 0.05 && _warn(
                "Measured refresh rate ($(round(rate; digits = 2)) Hz) differs from that of the video mode ($nominal Hz).",
            )
            w.refresh_rate = rate
        end
    end
    return nothing
end

# clear the log (after the warm-up)
function _test_reset!(w::TESTWINDOW)::Nothing
    empty!(w.flips)
    empty!(w.dropped)
    empty!(w.events)
    empty!(w.keys)
    w.pending = 0
    return nothing
end

# write the log
function _test_save(w::TESTWINDOW)::Nothing
    f = _test_log_files(w.file_name)
    CSV.write(f.events, w.events)
    CSV.write(
        f.flips,
        DataFrame(; flip = eachindex(w.flips), time = w.flips, dropped = w.dropped),
    )
    CSV.write(f.keys, w.keys)
    ncol(w.trials) > 0 && CSV.write(f.trials, w.trials)
    info = Dict{String, Any}(string(k) => v for (k, v) in w.header if !(v isa Ptr))
    info["refresh_rate"] = w.refresh_rate
    info["sync"] = string(w.sync)
    info["aborted"] = w.aborted
    info["n_flips"] = length(w.flips)
    info["n_dropped"] = sum(w.dropped)
    open(f.info, "w") do io
        return TOML.print(io, info; sorted = true)
    end
    return nothing
end
