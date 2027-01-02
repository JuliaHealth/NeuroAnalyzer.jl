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

# pressed keys, mouse clicks and sounds of a new window
_test_keys()::DataFrame =
    DataFrame(; key = String[], time = Float64[], duration = Float64[])
_test_clicks()::DataFrame = DataFrame(;
    button  = String[],
    x       = Float64[],
    y       = Float64[],
    time    = Float64[],
    control = String[],
)
_test_sounds()::DataFrame = DataFrame(;
    block    = String[],
    trial    = Int64[],
    label    = String[],
    onset    = Float64[],
    duration = Float64[],
    left     = Float64[],
    right    = Float64[],
)

# seconds from the opening of the window
_test_time(w::TESTWINDOW)::Float64 = (time_ns() - w.t0) / 1e9

_test_check_open(w::TESTWINDOW)::Nothing =
    isnothing(w.screen) ? throw(ArgumentError("The test window is closed.")) : nothing

# names of the keys: those of Makie without the underscore (digits, "_end")
_test_key_name(k::GLMakie.Keyboard.Button)::String = replace(string(k), r"^_" => "")

# names of the mouse buttons among the keys
const _TEST_MOUSE = ("mouse_left", "mouse_right", "mouse_middle")

# check the names of response keys; "any": all keys
function _test_check_keys(keys::Vector{String})::Nothing
    valid = _test_key_name.(collect(instances(GLMakie.Keyboard.Button)))
    for k in keys
        k == "escape" && throw(ArgumentError("The key \"escape\" stops the test."))
        k == "any" || k in _TEST_MOUSE || (k in valid && k != "unknown") ||
            throw(
                ArgumentError(
                    "Unknown key \"$k\"; keys are named e.g. \"a\", \"1\", \"space\", \"enter\", \"left\", \"kp_1\" (lower case), buttons of the mouse: \"mouse_left\", \"mouse_right\", \"mouse_middle\".",
                ),
            )
    end
    return nothing
end

# log a pressed key; its duration (NaN) is known after its release
function _test_key!(w::TESTWINDOW, key::String, t::Float64 = _test_time(w))::Nothing
    push!(w.keys, (key, t, NaN))
    return nothing
end

# the key of the last row of `w.keys` is held down
function _test_hold!(w::TESTWINDOW)::Nothing
    push!(w.held, (w.keys.key[end]::String, nrow(w.keys), 0))
    return nothing
end

# log the release of a key: its duration, also in the trial with this response
function _test_release!(w::TESTWINDOW, key::String)::Nothing
    i = findlast(h -> h[1] == key, w.held)
    isnothing(i) && return nothing # pressed before the window opened
    _, row, trial = w.held[i]
    deleteat!(w.held, i)
    d = _test_time(w) - w.keys.time[row]::Float64
    w.keys[row, :duration] = d
    if trial > 0
        w.trials[trial, :response_duration] = d
        # save this trial after the next flip
        isnothing(w.log) || ((w.log::_TestLog).time = -Inf)
    end
    return nothing
end

# a character typed in a text field; '\b': backspace, '\r': enter
function _test_type!(w::TESTWINDOW, c::Char)::Nothing
    isnothing(w.typed) || push!(w.typed, (c, _test_time(w)))
    return nothing
end

# event of the keyboard
function _test_keyboard!(w::TESTWINDOW, e::GLMakie.Makie.KeyEvent)::Nothing
    K = GLMakie.Keyboard
    if e.action == K.release
        _test_release!(w, _test_key_name(e.key))
        return nothing
    end
    if e.action == K.press
        if e.key == K.escape
            w.aborted = true
            return nothing
        end
        _test_key!(w, _test_key_name(e.key))
        _test_hold!(w)
        e.key in (K.enter, K.kp_enter) && _test_type!(w, '\r')
    end
    # also when it is held down
    e.key == K.backspace && _test_type!(w, '\b')
    return nothing
end

# is the key one of `keys`? "any": the keyboard only
_test_is_key(keys::Vector{String}, key::String)::Bool =
    key in keys || ("any" in keys && !startswith(key, "mouse_"))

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
        _test_is_key(keys, k[i]) && return i
    end
    return 0
end

# position of the cursor in pixels from the center of the window
function _test_mouse(w::TESTWINDOW)::Tuple{Float64, Float64}
    # Makie reads the position once per frame; a hidden window has no cursor
    x, y =
        w.screen.config.visible ?
        GLMakie.correct_mouse(
            w.screen,
            values(GLMakie.GLFW.GetCursorPos(GLMakie.to_native(w.screen)))...,
        ) : GLMakie.events(w.scene).mouseposition[]
    s = size(w.scene)
    return (x - s[1] / 2, y - s[2] / 2)
end

# log a pressed button of the mouse
function _test_click!(w::TESTWINDOW, button::GLMakie.Mouse.Button)::Nothing
    t = _test_time(w)
    # "left", "right", "middle", "4", ...
    name = replace(string(button), "button_" => "")
    x, y = _test_mouse(w)
    push!(w.clicks, (name, x, y, t, ""))
    _test_key!(w, "mouse_" * name, t)
    _test_hold!(w)
    return nothing
end

# event of the buttons of the mouse
function _test_button!(w::TESTWINDOW, e::GLMakie.Makie.MouseButtonEvent)::Nothing
    if e.action == GLMakie.Mouse.press
        _test_click!(w, e.button)
    elseif e.action == GLMakie.Mouse.release
        _test_release!(w, "mouse_" * replace(string(e.button), "button_" => ""))
    end
    return nothing
end

# read the keyboard and the other input device, if there is one; called every 0.3 ms while the test
# waits, so `w.input` must not block
function _test_input!(w::TESTWINDOW)::Nothing
    GLMakie.GLFW.PollEvents()
    isnothing(w.input) || w.input()
    return nothing
end

# read the keyboard until the time `t`
function _test_poll!(w::TESTWINDOW, t::Float64)::Nothing
    while true
        _test_input!(w)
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

# read the keyboard until the requested flip is completed; false: the test was aborted
# While the window is not visible (minimized, covered, on another desktop) flips are not completed:
# the test is paused, but can be aborted. Blocking functions must not be called then.
function _test_wait_flip!(completed::Function, w::TESTWINDOW)::Bool
    start = _test_time(w)
    paused = false
    while !w.aborted
        _test_input!(w)
        completed() && return true
        if !paused && _test_time(w) - start > 0.5
            paused = true
            _warn("The test window is not visible: the test is paused.")
        end
        Libc.systemsleep(paused ? 0.01 : 0.0003)
    end
    return false
end

# request a flip and wait until it is completed; returns its time
function _test_flip_oml!(w::TESTWINDOW)::Float64
    _, n = _test_oml(w; wait = false)
    GLMakie.GLFW.SwapBuffers(GLMakie.to_native(w.screen))
    _test_wait_flip!(() -> _test_oml(w; wait = false)[2] > n, w) || return _test_time(w)
    return _test_oml(w; wait = true)[1]
end

# Flip times reported by the X server to any program that asks for them (Present extension), for
# graphics drivers without GLX_OML_sync_control (NVIDIA). The driver must send its pictures with this
# extension: this is checked when the window is opened.
mutable struct _TestPresent
    connection::Ptr{Cvoid} # own connection to the X server; C_NULL: closed
    window::UInt32         # X window
    requested::Int64       # requested flips
    n::Int64               # completed flips
    ust::UInt64            # time of the last one, μs, the clock of time_ns() on Linux
end

# ask for the times of the flips; nothing: not available
function _test_present(win::GLMakie.GLFW.Window)::Union{Nothing, _TestPresent}
    Sys.islinux() && Xorg_libxcb_jll.is_available() || return nothing
    G = GLMakie.GLFW
    G.GetPlatform() == G.PLATFORM_X11 || return nothing
    id = ccall(
        (:glfwGetX11Window, GLMakie.GLFW.libglfw),
        Culong,
        (GLMakie.GLFW.Window,),
        win,
    )
    xcb = Xorg_libxcb_jll.libxcb_handle
    present = Xorg_libxcb_jll.libxcb_present_handle
    c = ccall(
        Libc.Libdl.dlsym(xcb, :xcb_connect),
        Ptr{Cvoid},
        (Ptr{Cvoid}, Ptr{Cvoid}),
        C_NULL,
        C_NULL,
    )
    p = _TestPresent(c, UInt32(id), 0, 0, 0)
    finalizer(_test_present_close!, p)
    # does the server have the extension?
    extension = ccall(
        Libc.Libdl.dlsym(xcb, :xcb_get_extension_data),
        Ptr{UInt8},
        (Ptr{Cvoid}, Ptr{Cvoid}),
        c, Libc.Libdl.dlsym(present, :xcb_present_id),
    )
    # byte 8 of the answer: present
    if _test_present_error(p) || extension == C_NULL || unsafe_load(extension, 9) == 0
        _test_present_close!(p)
        return nothing
    end
    event = ccall(Libc.Libdl.dlsym(xcb, :xcb_generate_id), UInt32, (Ptr{Cvoid},), c)
    ccall(
        Libc.Libdl.dlsym(present, :xcb_present_select_input),
        Cuint,
        (Ptr{Cvoid}, UInt32, UInt32, UInt32),
        c, event, p.window, 2, # XCB_PRESENT_EVENT_MASK_COMPLETE_NOTIFY
    )
    ccall(Libc.Libdl.dlsym(xcb, :xcb_flush), Cint, (Ptr{Cvoid},), c)
    return p
end

_test_present_error(p::_TestPresent)::Bool =
    ccall(
        Libc.Libdl.dlsym(Xorg_libxcb_jll.libxcb_handle, :xcb_connection_has_error),
        Cint,
        (Ptr{Cvoid},),
        p.connection,
    ) != 0

function _test_present_close!(p::_TestPresent)::Nothing
    p.connection == C_NULL && return nothing
    xcb = Xorg_libxcb_jll.libxcb_handle
    ccall(Libc.Libdl.dlsym(xcb, :xcb_disconnect), Cvoid, (Ptr{Cvoid},), p.connection)
    p.connection = C_NULL
    return nothing
end

# read the messages of the X server, without waiting; returns the number of completed flips
function _test_present_read!(p::_TestPresent)::Int64
    poll = Libc.Libdl.dlsym(Xorg_libxcb_jll.libxcb_handle, :xcb_poll_for_event)
    while true
        e = ccall(poll, Ptr{UInt8}, (Ptr{Cvoid},), p.connection)
        e == C_NULL && return p.n
        # xcb_present_complete_notify_event_t: type of the event (35: of an extension), type within
        # the extension (1: completed), kind (0: picture) and time
        if unsafe_load(e, 1) & 0x7f == 35 &&
           unsafe_load(Ptr{UInt16}(e + 8)) == 1 && unsafe_load(e, 11) == 0
            p.n += 1
            p.ust = unsafe_load(Ptr{UInt64}(e + 24))
        end
        Libc.free(e)
    end
end

# time of the last completed flip, in s
_test_present_time(w::TESTWINDOW)::Float64 =
    (Int64((w.header[:present]::_TestPresent).ust) * 1000 - Int64(w.t0)) / 1e9

# does the X server report the flips of this window? they must be completed one after another
function _test_present_works(w::TESTWINDOW; n::Int64 = 5)::Bool
    p = w.header[:present]::_TestPresent
    # the number of requested flips must agree with that of completed ones, or all flips would be logged
    # one frame too early: pictures shown by GLMakie when the window was opened are completed only now
    resync! = function ()
        Libc.systemsleep(0.1)
        p.requested = _test_present_read!(p)
        return nothing
    end
    resync!()
    for _ = 1:n
        GLMakie.render_frame(w.screen)
        p.requested += 1
        GLMakie.GLFW.SwapBuffers(GLMakie.to_native(w.screen))
        # the first flips may wait until the window is shown
        start = _test_time(w)
        while _test_present_read!(p) < p.requested
            _test_time(w) - start > 0.5 && return false
            GLMakie.GLFW.PollEvents()
            Libc.systemsleep(0.0003)
        end
        # the times must be on the clock of time_ns()
        abs(_test_time(w) - _test_present_time(w)) < 1 || return false
    end
    resync!()
    return true
end

# request a flip and wait until it is completed; returns its time
function _test_flip_present!(w::TESTWINDOW)::Float64
    p = w.header[:present]::_TestPresent
    # all flips are counted: a message that comes late is not taken for that of the next flip
    p.requested = max(p.requested, _test_present_read!(p)) + 1
    GLMakie.GLFW.SwapBuffers(GLMakie.to_native(w.screen))
    _test_wait_flip!(() -> _test_present_read!(p) >= p.requested, w) || return _test_time(w)
    return _test_present_time(w)
end

# Flip without the times of the display system. The driver may return before the picture is shown; the
# next one cannot be drawn until then, so a single pixel of it is drawn and waited for.
function _test_flip_swap!(w::TESTWINDOW)::Float64
    GLMakie.GLFW.SwapBuffers(GLMakie.to_native(w.screen))
    if Sys.islinux()
        GLMakie.glBindFramebuffer(GLMakie.GL_FRAMEBUFFER, 0)
        GLMakie.glEnable(GLMakie.GL_SCISSOR_TEST)
        GLMakie.glScissor(0, 0, 1, 1)
        GLMakie.glClear(GLMakie.GL_COLOR_BUFFER_BIT)
        GLMakie.glDisable(GLMakie.GL_SCISSOR_TEST)
    end
    GLMakie.glFinish()
    return _test_time(w)
end

# pause the test while the window is minimized: with X11 the flips go on, so that stimuli that
# nobody could see would be logged as shown
function _test_wait_shown!(w::TESTWINDOW)::Nothing
    w.screen.config.visible || return nothing
    G = GLMakie.GLFW
    win = GLMakie.to_native(w.screen)
    G.GetWindowAttrib(win, G.ICONIFIED) == 1 || return nothing
    _warn("The test window is not visible: the test is paused.")
    while !w.aborted && G.GetWindowAttrib(win, G.ICONIFIED) == 1
        G.PollEvents()
        Libc.systemsleep(0.01)
    end
    return nothing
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

# --- power saving of the monitor ---

# is the monitor (name of its connector) switched off by the power saving? nothing: not known, e.g.
# a virtual display; used only with Wayland: the X server has other names of the connectors
# "enabled" is not used: a sleeping monitor is reported as disabled
function _test_monitor_asleep(
    name::String;
    dir::String = "/sys/class/drm",
)::Union{Nothing, Bool}
    isdir(dir) || return nothing
    asleep = nothing
    for d in readdir(dir)
        # card0-DP-1; with several graphics cards the name may be repeated
        replace(d, r"^card\d+-" => "") == name || continue
        try
            readchomp(joinpath(dir, d, "status")) == "connected" || continue
            readchomp(joinpath(dir, d, "dpms")) == "On" && return false
            asleep = true
        catch
            continue
        end
    end
    return asleep
end

# The functions below return the time without input after which the monitor is dimmed or switched
# off, in s; Inf: never or not known, NaN: the default time of the desktop

# KDE Plasma: contents of powerdevilrc; `profile`: AC, Battery or LowBattery
function _test_idle_kde(txt::String, profile::String)::Float64
    d = Dict{String, String}()
    section = ""
    for l in strip.(split(txt, '\n'))
        if startswith(l, "[")
            section = l
        elseif section == "[$profile][Display]" && contains(l, "=")
            k, v = split(l, "="; limit = 2)
            d[k] = v
        end
    end
    t = Inf
    for k in ("DimDisplay", "TurnOffDisplay")
        # both are on by default
        get(d, k * "WhenIdle", "true") == "false" && continue
        x = something(tryparse(Float64, get(d, k * "IdleTimeoutSec", "NaN")), NaN)
        x <= 0 && continue
        t = isnan(x) ? (isinf(t) ? NaN : t) : isnan(t) ? x : min(t, x)
    end
    return t
end

# GNOME: output of gsettings, e.g. "uint32 300"; 0: never
function _test_idle_gnome(txt::String)::Float64
    m = match(r"(\d+)\s*$", txt)
    t = isnothing(m) ? 0.0 : parse(Float64, m[1])
    return t > 0 ? t : Inf
end

# X11: output of xset q; 0: never
function _test_idle_x11(txt::String)::Float64
    contains(txt, "DPMS is Enabled") || return Inf
    t = [parse(Float64, m[1]) for m in eachmatch(r"(?:Standby|Suspend|Off):\s*(\d+)", txt)]
    filter!(>(0), t)
    return minimum(t; init = Inf)
end

# output of a program; empty: it is not available or failed
function _test_read(c::Cmd)::String
    try
        return read(pipeline(c; stderr = devnull), String)
    catch
        return ""
    end
end

# settings of the desktop
function _test_idle()::Float64
    Sys.islinux() || return Inf
    desktop = uppercase(get(ENV, "XDG_CURRENT_DESKTOP", ""))
    if contains(desktop, "KDE")
        cfg = get(ENV, "XDG_CONFIG_HOME", joinpath(homedir(), ".config"))
        f = joinpath(cfg, "powerdevilrc")
        p = "org.kde.Solid.PowerManagement"
        m = match(
            r"\"(\w+)\"",
            _test_read(
                `busctl --user call $p /org/kde/Solid/PowerManagement $p currentProfile`,
            ),
        )
        return _test_idle_kde(
            isfile(f) ? read(f, String) : "",
            isnothing(m) ? "AC" : String(m[1]),
        )
    elseif contains(desktop, "GNOME")
        return _test_idle_gnome(
            _test_read(`gsettings get org.gnome.desktop.session idle-delay`),
        )
    end
    return _test_idle_x11(_test_read(`xset q`))
end

# X11: output of xset q (all monitors sleep together); false also if it is not known
_test_asleep_x11(txt::String)::Bool =
    occursin(r"Monitor is (?:in )?(?:Off|Standby|Suspend)", txt)

# error if the monitor sleeps, before the window opens
# Wayland: GLFW would wait for the window to be shown, without end and without reading the keyboard;
# X11: the test would run on a dark screen, with a perfect timing in the log
function _test_check_asleep(name::String)::Nothing
    asleep = if haskey(ENV, "WAYLAND_DISPLAY")
        _test_monitor_asleep(name) === true
    elseif Sys.islinux()
        _test_asleep_x11(_test_read(`xset q`))
    else
        false
    end
    asleep && throw(
        ArgumentError(
            "The monitor $name is switched off by the power saving: wake it up before the test.",
        ),
    )
    return nothing
end

# program that blocks the power saving of the monitor as long as `cat` runs; nothing: none is known
# for this desktop
function _test_block_cmd(desktop::String)::Union{Nothing, Cmd}
    contains(uppercase(desktop), "KDE") &&
        return `systemd-inhibit --what=idle --who=NeuroTester --why="Test in progress" --mode=block cat`
    contains(uppercase(desktop), "GNOME") &&
        return `gnome-session-inhibit --inhibit idle --app-id NeuroTester --reason "Test in progress" cat`
    return nothing
end

# block the power saving of the monitor; nothing: not possible
# `cat` ends when the pipe is closed: by _test_unblock_power!(), or by the system when Julia ends
# in any way, so that the block never outlives the test. The settings of the user are not changed.
function _test_block_power()::Union{Nothing, Base.Process}
    Sys.islinux() || return nothing
    cmd = _test_block_cmd(get(ENV, "XDG_CURRENT_DESKTOP", ""))
    isnothing(cmd) && return nothing
    p = try
        # detach: not stopped by Ctrl-C in the terminal
        open(pipeline(Cmd(cmd; detach = true); stdout = devnull, stderr = devnull), "w")
    catch
        return nothing # not installed
    end
    # the program ends at once if the block is refused
    timedwait(() -> process_exited(p), 0.3; pollint = 0.05) === :ok && return nothing
    return p
end

# start the block; if it is not possible, warn (`is_test`) about the settings of the desktop
function _test_block_power!(w::TESTWINDOW, is_test::Bool)::Nothing
    p = _test_block_power()
    w.header[:power_saving_blocked] = !isnothing(p)
    if !isnothing(p)
        w.header[:power_block] = p
        return nothing
    end
    is_test || return nothing
    t = _test_idle()
    t == Inf && return nothing
    after = isnan(t) ? "some time" : "$(round(Int64, t)) s"
    _warn(
        "Power saving is on: the monitor is dimmed or switched off after $after without input. Turn it off in the settings of the system before an experiment.",
    )
    return nothing
end

# end the block
function _test_unblock_power!(w::TESTWINDOW)::Nothing
    p = pop!(w.header, :power_block, nothing)
    isnothing(p) || close(p)
    return nothing
end

# exponents of the R, G and B channels
function _test_check_gamma(gamma)::Vector{Float64}
    g = gamma isa Real ? fill(gamma, 3) : gamma
    g isa AbstractVector &&
    length(g) == 3 &&
    all(x -> x isa Real && !(x isa Bool) && isfinite(x) && 0.5 <= x <= 5, g) ||
        throw(ArgumentError("gamma must be a number or [red, green, blue], 0.5 to 5."))
    return Float64.(g)
end

const _TEST_OUTPUT_SHADER = """
{{GLSL_VERSION}}

uniform sampler2D color_texture;
uniform vec3 inv_gamma;
uniform int dither;
uniform int frame;
out vec4 fragment_color;

// random numbers without a visible structure in space and time: pcg3d (Jarzynski and Olano 2020)
uint random(uvec3 v)
{
    v = v * 1664525u + 1013904223u;
    v.x += v.y * v.z;
    v.y += v.z * v.x;
    v.z += v.x * v.y;
    v ^= v >> 16u;
    v.x += v.y * v.z;
    return v.x;
}

void main(void)
{
    vec3 color = texelFetch(color_texture, ivec2(gl_FragCoord.xy), 0).rgb;
    vec3 v = 255.0 * pow(color, inv_gamma);
    float r = 0.5;
    if (dither == 1) {
        // the same number for all channels: gray stays gray; not exactly 0 to 1: levels that
        // need no dithering are not changed by the rounding errors
        r = 0.002 + 0.996 * float(random(uvec3(gl_FragCoord.xy, frame))) / 4294967295.0;
    }
    fragment_color = vec4(floor(v + r) / 255.0, 1.0);
}
"""

# gamma correction and dithering: the picture is drawn with 16 instead of 8 bits per channel and the
# last step of the drawing (copying it to the window) is replaced by one that converts the colors
# The gamma table of the graphics card is not used: it is not available on Wayland, applies to the
# whole desktop and would stay changed after a crash.
function _test_output!(w::TESTWINDOW, gamma::Vector{Float64}, dither::Bool)::Nothing
    GLA = GLMakie.GLAbstraction
    screen = w.screen
    cache = screen.shader_cache
    fb = screen.framebuffer
    GLMakie.gl_switch_context!(GLMakie.to_native(screen))

    # picture with 16 bits
    picture = GLA.Texture(
        cache.context,
        GLMakie.RGBA{GLMakie.N0f16},
        size(fb);
        minfilter = :nearest,
        x_repeat = :clamp_to_edge,
    )
    GLMakie.glBindFramebuffer(GLMakie.GL_FRAMEBUFFER, fb.id)
    GLMakie.attach_framebuffer(picture, GLMakie.GL_COLOR_ATTACHMENT0)
    GLMakie.check_framebuffer()
    fb.buffers[:color] = picture

    # as GLMakie.to_screen_postprocessor(), with another shader
    shader = GLA.LazyShader(
        cache,
        GLMakie.loadshader("postprocessing/fullscreen.vert"),
        GLMakie.ShaderSource(
            GLMakie.GL_FRAGMENT_SHADER,
            _TEST_OUTPUT_SHADER,
            "neurotester_output.frag",
        ),
    )
    data = Dict{Symbol, Any}(
        :color_texture => picture,
        :inv_gamma     => GLMakie.Vec3f(1 ./ gamma),
        :dither        => Int32(dither),
        :frame         => Int32(0),
    )
    pass = GLA.RenderObject(
        data,
        shader,
        GLMakie.PostprocessPrerender(),
        nothing,
        cache.context,
    )
    pass.postrenderfunction = () -> GLMakie.draw_fullscreen(pass.vertexarray.id)
    frame = Int32(0)
    render = function (screen)
        GLMakie.glBindFramebuffer(GLMakie.GL_FRAMEBUFFER, 0)
        GLMakie.glViewport(0, 0, GLMakie.makie_window_size(screen)...)
        GLMakie.glClear(GLMakie.GL_COLOR_BUFFER_BIT)
        # new noise in each frame
        frame = mod(frame, Int32(2^30)) + Int32(1)
        pass[:frame] = frame
        GLA.render(pass)
        return nothing
    end
    old = screen.postprocessors[end]
    # the constructor is that of the replaced step: GLMakie keeps the new one
    screen.postprocessors[end] =
        GLMakie.PostProcessor(GLA.RenderObject[pass], render, old.constructor)
    # frees also the 8-bit picture
    GLMakie.destroy!(old)
    return nothing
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
    w.sync === :none || _test_wait_shown!(w)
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
        t =
            w.sync === :oml ? _test_flip_oml!(w) :
            w.sync === :present ? _test_flip_present!(w) : _test_flip_swap!(w)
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
        empty!(w.shown)
    end

    _test_sound_log!(w)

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
    _test_log!(w)
    _test_mark!(w)
    return t
end

# rows of the log already written as markers to the recordings that are running (recorder())
mutable struct _TestMarked
    events::Int64
    keys::Int64
    sounds::Int64
    waiting::Vector{Int64} # sounds whose onset is not known yet
end

# add new stimuli, keys and sounds of the log to the recordings; both use the clock time_ns()
function _test_mark!(w::TESTWINDOW)::Nothing
    isnothing(w.marked) && return nothing
    # the lock is held only for a moment, when a recording starts or ends
    recs = lock(() -> copy(_RECORDERS), _RECORDERS_LOCK)
    _test_mark!(w, w.marked::_TestMarked, recs)
    return nothing
end

function _test_mark!(w::TESTWINDOW, m::_TestMarked, recs::Vector{RECORDER})::Nothing
    mark(type, value, t) =
        for r in recs
            _rec_marker!(r, type, value, t + (Int64(w.t0) - Int64(r.t0)) / 1e9)
        end
    onset = w.events.onset::Vector{Float64}
    label = w.events.label::Vector{String}
    for i = (m.events + 1):length(onset)
        label[i] == "" || mark("stim", label[i], onset[i])
    end
    m.events = length(onset)
    t = w.keys.time::Vector{Float64}
    key = w.keys.key::Vector{String}
    for i = (m.keys + 1):length(t)
        mark("response", key[i], t[i])
    end
    m.keys = length(t)
    onset = w.sounds.onset::Vector{Float64}
    label = w.sounds.label::Vector{String}
    append!(m.waiting, (m.sounds + 1):length(onset))
    m.sounds = length(onset)
    filter!(m.waiting) do i
        isnan(onset[i]) && return true
        mark("stim", label[i], onset[i])
        return false
    end
    return nothing
end

# show stimuli for `n` frames (typemax(Int64): no limit) or until `is_over(onset)` is true, checked
# before each frame; `sounds` start at a constant time after the onset (or at their `delay`); `next`: sounds of
# the next presentation, requested before its onset if necessary
# not specialized: nothing to compile for each combination of stimuli, which would delay its first
# onset
function _test_show!(
    @nospecialize(f::Function),
    w::TESTWINDOW,
    stimuli::Vector{GLMakie.AbstractPlot},
    n::Int64,
    label::String,
    @nospecialize(is_over::Function),
    sounds::Vector{TESTSOUND} = TESTSOUND[],
    next::Vector{TESTSOUND} = TESTSOUND[],
)::Float64
    # sounds that start less than the latency after the onset must have been requested before it
    early = _test_sound_early(w, sounds)
    is_requested = _test_sound_requested!(w, early)
    isempty(early) || is_requested || _test_sound_hold!(w, early)
    next = _test_sound_early(w, next)
    lead = isempty(next) ? 0 : _test_sound_lead(w, next)

    # stimuli created with test_stimulus!() that change in time
    animated = _test_animated!(w, stimuli)
    isempty(animated) ||
        (
            stimuli = [
                stimuli;
                GLMakie.AbstractPlot[
                    s.reversed for s in animated if !isnothing(s.reversed)
                ]
            ]
        )

    frames = n == typemax(Int64) ? 0 : n
    # nobody responds in a rehearsal
    w.sync === :none && frames == 0 && (n = 2)
    was_visible = Bool[s.visible[] for s in stimuli]
    onset = NaN
    try
        for s in stimuli
            s.visible = true
        end
        _test_animate!(animated, 0)
        f(0)
        onset = _test_flip_check!(w)
        isempty(early) || _test_sound_shown!(w, onset)
        for s in sounds
            s in early || _test_play_with!(w, s, onset)
        end
        push!(w.events, (w.block, w.trial, label, onset, NaN, frames, 0))
        i = 0 # refreshes since the onset
        requested = false # sounds of the next presentation: its onset cannot be changed any more
        while true
            # one frame earlier than necessary, in case that a frame is dropped
            if lead > 0 && !requested && lead <= n - i <= lead + 1
                _test_sound_next!(w, next, n - i)
                requested = true
            end
            i + 1 < n || break
            !requested && is_over(onset)::Bool && break
            _test_animate!(animated, i + 1)
            f(i + 1)
            _test_flip_check!(w)
            i += 1 + w.dropped[end]
            w.events[end, :dropped] += w.dropped[end]
        end
    finally
        w.shown = GLMakie.AbstractPlot[
            s for (s, v) in zip(stimuli, was_visible) if !v && s.visible[]
        ]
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
        # saved with the log: why the display is regarded as (not) synchronized
        d = 1000 .* diff(t)
        w.header[:flip_rate] = round(rate; digits = 3)
        w.header[:flip_intervals_ms] =
            round.([minimum(d), median(d), maximum(d)]; digits = 3)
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
        if w.sync !== :timer
            t = _test_ahead!(w)
            w.header[:flips_ahead_ms] = round(1000 * t; digits = 3)
            # :oml with XWayland: not yet checked on a real monitor, only saved
            w.sync !== :oml && t > 0.25 / w.refresh_rate &&
                _warn(
                    "The flips are logged before the picture is shown (by at least $(round(Int64, 1000 * t)) ms): response times will be too long, do not measure them in this display mode.",
                )
        end
    end
    return nothing
end

# How much too early are the flips logged, at least (s)? After a delayed frame the pictures cannot be
# shown faster than one per refresh: if the flips are logged faster, the driver returns from them
# before the pictures are shown.
function _test_ahead!(w::TESTWINDOW; n::Int64 = 12, repeats::Int64 = 3)::Float64
    return median(map(1:repeats) do _
        Libc.systemsleep(2.4 / w.refresh_rate)
        from = _test_flip!(w; poll = false)
        for _ = 1:n
            _test_flip!(w; poll = false)
        end
        return from + n / w.refresh_rate - w.flips[end]
    end)
end

# Repeat the screen for several frames before the first trial, without logging them. After a pause
# without flips the queue of frames of the desktop is empty and the driver does not wait until the
# flip: the first intervals are too short (native Wayland, 60 Hz: 3 intervals of 11 to 12 ms), and so
# would be the logged duration of the first stimulus.
# `is_empty`: nothing has been shown yet: all plots are hidden, as in the first trial they could be
# seen before their logged onset
function _test_settle!(w::TESTWINDOW, is_empty::Bool; n::Int64 = 10)::Nothing
    plots = is_empty ? copy(w.scene.plots) : GLMakie.AbstractPlot[]
    was_visible = Bool[p.visible[] for p in plots]
    n_flips = length(w.flips)
    try
        for p in plots
            p.visible = false
        end
        for _ = 1:n
            w.aborted && break
            _test_flip!(w)
        end
    finally
        for (p, v) in zip(plots, was_visible)
            p.visible = v
        end
        resize!(w.flips, n_flips)
        resize!(w.dropped, n_flips)
    end
    return nothing
end

# clear the log (after the warm-up)
function _test_reset!(w::TESTWINDOW)::Nothing
    empty!(w.flips)
    empty!(w.dropped)
    empty!(w.events)
    empty!(w.keys)
    empty!(w.clicks)
    empty!(w.sounds)
    empty!(w.held)
    w.typed = nothing
    w.pending = 0
    return nothing
end
