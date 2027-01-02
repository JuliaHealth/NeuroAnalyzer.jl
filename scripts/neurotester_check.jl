#!/usr/bin/env julia

# Check of the system for NeuroTester: details of the computer, desktop, graphics card and monitor,
# and the timing of the stimuli in all display modes. The results are saved to files, for comparing
# computers, graphics cards, drivers and desktops. Linux, macOS and Windows.
#
# Usage: julia scripts/neurotester_check.jl [options]
#
#   --quick            shorter tests (about 1.5 instead of 2 min for each display mode; less reliable)
#   --monitor=N        number of the monitor (default: the primary one)
#   --output=FOLDER    folder for the results (default: scripts/neurotester_check in a copy of the
#                      repository, otherwise neurotester_check in the current folder)
#   --performance      switch the computer to the performance power profile during the tests (Linux
#                      with power-profiles-daemon, Windows); the previous one is restored
#   --yes              start without waiting for Enter
#
# Tested version of NeuroAnalyzer: a script in a copy of the git repository tests this copy (its packages
# are installed if necessary), otherwise the version installed in the active environment. To choose the
# environment: julia --project=FOLDER scripts/neurotester_check.jl
#
# Comparison of the saved results (Markdown table, printed), without running any tests:
#
#   julia scripts/neurotester_check.jl --compare RESULTS1 RESULTS2 ...
#
# Page of the website with the tested systems (neuroanalyzer.org/neurotester-systems.qmd, the folder
# neuroanalyzer.org is next to NeuroAnalyzer.jl); default: all results in scripts/neurotester_check:
#
#   julia scripts/neurotester_check.jl --website [RESULTS1 RESULTS2 ...]
#
# RESULTS: folder with the results or its .zip archive. Archives sent by other people are safe to
# use: only report.toml is read, nothing is unpacked, and its texts are cleaned.
#
# Display modes, each in full screen and in a window:
#   Linux, Wayland session     XWayland (default of NeuroTester) and native Wayland
#   Linux, X11 session         X11
#   macOS, Windows             the only one of the system
# To test all modes on Linux run the script twice, in a Wayland and in an X11 session.
#
# Tests:
#   trials     series of short stimuli: dropped frames, errors of the durations
#   steady     moving stimulus: dropped frames, variability of the interval between flips
#   late       frames delayed on purpose: are the dropped frames detected?
#   sound      silent sounds with the stimuli: latency, interruptions (full screen only)
#   gamma      as `steady`, with gamma correction and dithering (full screen only)
#   trace      native Wayland: how long after the logged flip the picture is shown (from the
#              messages exchanged with the desktop)
#
# Output, in <folder>/<system>_<desktop>_<graphics card>_<date>/:
#   report.md                  readable report
#   report.toml                the same data, for --compare
#   <mode>_<window>.csv        presented stimuli; also <mode>_<window>_gamma and wayland_trace
#   <mode>_<window>_flips.csv  times of all flips; _sounds.csv: played sounds
#   <mode>_<window>_info.toml  settings of the window
# and <folder>/<system>_<desktop>_<graphics card>_<date>.zip: archive of this folder, for sharing (see
# the link shown at the end of the tests).
# The names of the user and computer, serial numbers and pressed keys are not saved.
#
# Power saving: the script checks the settings (time after which the monitor is switched off, power
# profile, battery), wakes up the monitor if it sleeps, and blocks its dimming and sleep until the end
# of the tests. The settings are not changed: the block ends with the script, also if it crashes.
#
# During the tests do not use the keyboard and mouse and close other programs. ESC stops the tests.
# The times are those reported by the system: the delay of the monitor can be measured only with a
# photodiode.

using Pkg: Pkg
using Dates
using Statistics
using TOML
using p7zip_jll: p7zip

const CHILD = !isempty(ARGS) && ARGS[1] == "--child"
CHILD && @eval using NeuroAnalyzer
CHILD && @eval const NA = NeuroAnalyzer

# version of the format of report.toml
const FORMAT = 1
# size of the window that is not full screen, px
const WINDOW_SIZE = (1200, 800)
# number of the frames delayed on purpose and the delay, in frames
const N_LATE = 5
const LATE_DELAY = 2.4
# longest time of the tests of one mode, s; longer: the window does not respond and is closed
const TIME_LIMIT = 180
# memory needed for each Julia process, bytes
const MEMORY = 4e9
# where the results can be shared: the choice of the templates of issues
const ISSUES = "https://codeberg.org/AdamWysokinski/NeuroAnalyzer.jl/issues/new/choose"
const ISSUES_GITHUB = "https://github.com/JuliaHealth/NeuroAnalyzer.jl/issues/new/choose"
# largest report.toml read from an archive, bytes
const REPORT_LIMIT = 10^6
# results in a copy of the repository
const RESULTS = joinpath(@__DIR__, "neurotester_check")

# ------------------------------------------------------------------------------
# presentation of the stimuli, in a separate process for each display mode
# ------------------------------------------------------------------------------

# the log of the window is written during the tests, so the results are not lost if it hangs; they
# are calculated later, by the main process (calculations here would delay the frames)
function present(
    name::String,
    full::Bool,
    quick::Bool,
    monitor::Int,
    dir::String,
    trace::Bool,
)
    GLM = NA.GLMakie
    G = GLM.GLFW
    # before the tests: it reads all files of the package
    versions = revisions()
    # loaded in all processes at the same time, but only one window is open at a time
    touch(joinpath(dir, name * ".ready"))
    while !isfile(joinpath(dir, name * ".go"))
        isdir(dir) || return nothing # the main process has ended
        sleep(0.1)
    end

    stimuli(w) = (
        GLM.text!(
            w.scene,
            0,
            0;
            text = "+",
            fontsize = 80,
            align = (:center, :center),
            visible = false,
        ),
        GLM.poly!(w.scene, GLM.Rect(-100, -100, 200, 200); color = :white, visible = false),
    )
    function trials(w, cross, square, n)
        for i = 1:n
            w.trial = i
            test_show!(w, cross; duration = 0.25, label = "cross")
            test_show!(w, square; duration = 0.1, label = "square")
            test_show!(w; duration = 0.15)
        end
        w.trial = 0
        return nothing
    end
    # one cycle of the movement takes 2 s
    function steady(w, square, duration)
        test_show!(w, square; duration = duration, label = "moving") do i
            return GLM.translate!(square, 200 * sin(pi * i / w.refresh_rate), 0, 0)
        end
        # back to the center for the other tests, also after the rehearsal
        GLM.translate!(square, 0, 0, 0)
        return nothing
    end
    function late(w, cross, delay)
        step = test_frames(w, 0.5)
        return test_show!(w, cross; frames = (N_LATE + 1) * step, label = "late") do i
            return i > 0 && i % step == 0 && delay > 0 && Libc.systemsleep(delay)
        end
    end
    function run!(f, w, block)
        w.block = block
        f()
        # ends the last stimulus
        test_flip!(w)
        w.block = ""
        return nothing
    end

    # --- first window ---

    start = time()
    w = test_window(;
        file_name = joinpath(dir, name * ".csv"),
        overwrite = true,
        fullscreen = full,
        size = WINDOW_SIZE,
        monitor = monitor,
    )
    opened = time() - start
    try
        win = GLM.to_native(w.screen)
        fb = G.GetFramebufferSize(win)
        ws = G.GetWindowSize(win)
        scale = G.GetWindowContentScale(win)
        gl(x) = unsafe_string(GLM.glGetString(x))
        d = Dict{String, Any}(
            versions...,
            "glmakie" => string(pkgversion(GLM)),
            "glfw" => string(G.GetVersion()),
            "gl_vendor" => gl(GLM.GL_VENDOR),
            "gl_renderer" => gl(GLM.GL_RENDERER),
            "gl_version" => gl(GLM.GL_VERSION),
            "platform" =>
                replace(lowercase(string(G.GetPlatform())), "platform_" => ""),
            "open_time" => opened,
            "framebuffer" => [Int(fb.width), Int(fb.height)],
            "window" => [Int(ws.width), Int(ws.height)],
            "scale" => Float64(scale[1]),
            "focused" => G.GetWindowAttrib(win, G.FOCUSED) == 1,
        )
        if Sys.islinux()
            # Inf: never or not known, NaN: the default time of the desktop
            t = NA._test_idle()
            d["monitor_off_after"] =
                isnan(t) ? "default time of the desktop" :
                isinf(t) ? "never or not known" : "$(round(Int, t)) s"
        end
        open(
            io -> TOML.print(io, d; sorted = true),
            joinpath(dir, name * "_details.toml"),
            "w",
        )

        cross, square = stimuli(w)
        test_prepare!(w) do w
            trials(w, cross, square, 1)
            steady(w, square, 0.1)
            return late(w, cross, 0)
        end
        test_flip!(w)
        if trace
            run!(() -> steady(w, square, 4), w, "trace")
        else
            n = quick ? 10 : full ? 30 : 20
            run!(() -> trials(w, cross, square, n), w, "trials")
            run!(() -> steady(w, square, quick ? 4 : full ? 15 : 8), w, "steady")
            run!(() -> late(w, cross, LATE_DELAY / w.refresh_rate), w, "late")
        end
        if full && !trace
            # the last test: the sound output is not open during the other ones
            s = try
                test_sound!(w; frequency = 1000, duration = 0.05, volume = 0, label = "silent")
            catch err
                write(joinpath(dir, name * "_sound_error.txt"), message(err))
                nothing
            end
            if !isnothing(s)
                play() = foreach(1:(quick ? 5 : 10)) do _
                    return test_show!(w, cross; duration = 0.3, sound = s, label = "sound")
                end
                test_prepare!(w -> play(), w)
                run!(play, w, "sound")
            end
        end
    finally
        test_close!(w)
    end
    full && !trace || return nothing

    # --- second window ---

    w = test_window(;
        file_name = joinpath(dir, name * "_gamma.csv"),
        overwrite = true,
        monitor = monitor,
        gamma = 2.2,
        dither = true,
    )
    try
        _, square = stimuli(w)
        test_prepare!(w -> steady(w, square, 0.1), w)
        test_flip!(w)
        run!(() -> steady(w, square, quick ? 3 : 8), w, "gamma")
    finally
        test_close!(w)
    end
    return nothing
end

# commit of a git repository; empty: not known
function commit(root::String)::String
    c = output(`git -C $root rev-parse HEAD`)
    c == "" && return ""
    changed = output(`git -C $root status --porcelain -- src Project.toml`) != ""
    return first(c, 8) * (changed ? ", with uncommitted changes" : "")
end

# commit of a package installed by Pkg, which does not save it: the one with the same files (git tree)
# in the repositories downloaded by Pkg; not found: hash of the tree (`git log --format="%h %T"`)
function installed_commit(root::String)::String
    tree = try
        bytes2hex(Pkg.GitTools.tree_hash(root))
    catch
        return ""
    end
    for depot in DEPOT_PATH
        clones = joinpath(depot, "clones")
        for d in (isdir(clones) ? readdir(clones; join = true) : String[])
            isdir(d) || continue
            for l in eachsplit(output(`git --git-dir=$d log --all --format="%H %T"`), '\n')
                endswith(l, " " * tree) && return String(first(l, 8))
            end
        end
    end
    return "tree " * first(tree, 8)
end

# is it a folder of the git repository of NeuroAnalyzer?
is_repository(root::String)::Bool =
    ispath(joinpath(root, ".git")) &&
    field(contents(joinpath(root, "Project.toml")), "name") == "NeuroAnalyzer"

# version and revision of NeuroAnalyzer in a folder
function revision(root::String)::String
    c = ispath(joinpath(root, ".git")) ? commit(root) : installed_commit(root)
    return field(contents(joinpath(root, "Project.toml")), "version") *
           (c == "" ? "" : " ($c)")
end

# revision of the tested NeuroAnalyzer, and of this script if it is from another copy (the results may
# be wrong if their versions differ)
function revisions()::Dict{String, Any}
    root = pkgdir(NA)
    d = Dict{String, Any}("neuroanalyzer" => revision(root))
    copy = dirname(@__DIR__)
    if realpath(copy) != realpath(root)
        # the script may be also in a folder that is not a copy of the repository
        c = is_repository(copy) ? commit(copy) : ""
        d["script"] =
            "from another copy of NeuroAnalyzer (" * (c == "" ? "revision not known" : c) *
            ")"
    end
    return d
end

# text of an error, without the name of the user in the paths
message(err)::String = replace(sprint(showerror, err), homedir() => "~")

function child(args)::Nothing
    name, full, quick, monitor, dir, trace = args
    try
        present(
            name,
            full == "true",
            quick == "true",
            parse(Int, monitor),
            dir,
            trace == "true",
        )
    catch err
        write(joinpath(dir, name * "_error.txt"), message(err))
        exit(1)
    end
    return nothing
end

# ------------------------------------------------------------------------------
# details of the system
# ------------------------------------------------------------------------------

# output of a program; empty: it is not available or failed
function output(c::Cmd)::String
    try
        return strip(read(pipeline(c; stderr = devnull, stdin = devnull), String))
    catch
        return ""
    end
end

# contents of a file; empty: it cannot be read
function contents(f::String)::String
    try
        return strip(read(f, String))
    catch
        return ""
    end
end

# value of a line "key: value" or "key=value"
function field(txt::AbstractString, key::String)::String
    m = match(Regex("^\\s*\\Q$key\\E\\s*[:=]\\s*\"?(.*?)\"?\\s*\$", "mi"), txt)
    return isnothing(m) ? "" : String(m[1])
end

session()::String =
    haskey(ENV, "WAYLAND_DISPLAY") ? "wayland" : haskey(ENV, "DISPLAY") ? "x11" : ""

function system_linux!(d::Dict{String, Any})::Nothing
    d["os"] = field(contents("/etc/os-release"), "PRETTY_NAME")
    d["kernel"] = output(`uname -r`)
    d["session"] = session()
    desktop = get(ENV, "XDG_CURRENT_DESKTOP", "")
    version = if contains(uppercase(desktop), "KDE")
        output(`plasmashell --version`)
    elseif contains(uppercase(desktop), "GNOME")
        output(`gnome-shell --version`)
    else
        ""
    end
    d["desktop"] = version == "" ? desktop : version
    # address, class: name [vendor:device] (revision); the numbers identify the model
    gpus = [
        replace(l, r"^\S+\s+[^:]*:\s*" => "", r"\s*\(prog-if.*?\)" => "") for
        l in split(output(`lspci -nn`), '\n') if
        occursin(r"VGA|3D controller|Display controller", l)
    ]
    d["gpu"] = String.(gpus)
    drivers = String[]
    drm = "/sys/class/drm"
    for c in (isdir(drm) ? readdir(drm) : String[])
        link = joinpath(drm, c, "device", "driver")
        occursin(r"^card\d+$", c) && ispath(link) &&
            push!(drivers, basename(realpath(link)))
    end
    d["gpu_driver"] = unique(drivers)
    m = match(r"Kernel Module.*?\s(\d+(?:\.\d+)+)", contents("/proc/driver/nvidia/version"))
    isnothing(m) || (d["nvidia_driver"] = String(m[1]))
    d["cpu_governor"] = contents("/sys/devices/system/cpu/cpu0/cpufreq/scaling_governor")
    d["power_profile"] = output(`powerprofilesctl get`)
    supply = "/sys/class/power_supply"
    mains = [
        contents(joinpath(supply, p, "online")) for
        p in (isdir(supply) ? readdir(supply) : String[]) if
        contents(joinpath(supply, p, "type")) == "Mains"
    ]
    d["on_battery"] = !isempty(mains) && all(==("0"), mains)
    d["sound_server"] = field(output(`pactl info`), "Server Name")
    # KDE Plasma: variable refresh rate, HDR
    txt = replace(output(`kscreen-doctor -o`), r"\e\[[0-9;]*m" => "")
    for (k, name) in (("vrr", "Vrr"), ("hdr", "HDR"))
        x = [String(m[1]) for m in eachmatch(Regex("^\\s*$name:\\s*(.*?)\\s*\$", "m"), txt)]
        isempty(x) || (d[k] = join(x, ", "))
    end
    return nothing
end

function system_apple!(d::Dict{String, Any})::Nothing
    d["os"] = "macOS " * output(`sw_vers -productVersion`)
    d["desktop"] = "Aqua"
    txt = output(`system_profiler SPDisplaysDataType`)
    d["gpu"] = [String(m[1]) for m in eachmatch(r"^\s*Chipset Model:\s*(.*?)\s*$"m, txt)]
    # only these lines: the others include serial numbers
    d["displays"] = [
        String(strip(m.match)) for
        m in eachmatch(r"^\s*(Resolution|UI Looks like|Display Type|Mirror):.*$"m, txt)
    ]
    d["on_battery"] = contains(output(`pmset -g batt`), "Battery Power")
    txt = output(`pmset -g`)
    m = match(r"^\s*displaysleep\s+(\d+)"m, txt)
    isnothing(m) || (d["monitor_off_after"] = m[1] == "0" ? "never" : "$(m[1]) min")
    occursin(r"^\s*(lowpowermode|powermode)\s+1"m, txt) &&
        (d["power_profile"] = "low power mode")
    return nothing
end

function system_windows!(d::Dict{String, Any})::Nothing
    ps(x) = replace(output(`powershell -NoProfile -NonInteractive -Command $x`), "\r" => "")
    d["os"] = ps(
        "\$o = Get-CimInstance Win32_OperatingSystem; \$o.Caption + ' ' + \$o.Version",
    )
    d["desktop"] = "Windows"
    d["gpu"] = String.(
        split(
            ps("Get-CimInstance Win32_VideoController | ForEach-Object { \$_.Name }"),
            '\n';
            keepempty = false,
        ),
    )
    d["gpu_driver"] = String.(
        split(
            ps(
                "Get-CimInstance Win32_VideoController | ForEach-Object { \$_.DriverVersion }",
            ),
            '\n';
            keepempty = false,
        ),
    )
    m = match(r"\((.*)\)\s*$", output(`powercfg /getactivescheme`))
    isnothing(m) || (d["power_profile"] = String(m[1]))
    # the last two numbers: time in s with the mains and with the battery
    x = [
        m.match for m in eachmatch(
            r"0x[0-9a-fA-F]{8}",
            output(`powercfg /query SCHEME_CURRENT SUB_VIDEO VIDEOIDLE`),
        )
    ]
    if length(x) >= 2
        t = parse(Int, x[end - 1])
        d["monitor_off_after"] = t == 0 ? "never" : "$t s"
    end
    # 1: on battery, 2: mains; no output: no battery
    d["on_battery"] = ps("(Get-CimInstance Win32_Battery).BatteryStatus") == "1"
    return nothing
end

function system_details()::Dict{String, Any}
    d = Dict{String, Any}(
        "arch" => string(Sys.ARCH),
        "cpu" => strip(Sys.cpu_info()[1].model),
        "cpu_threads" => Sys.CPU_THREADS,
        "memory_gb" => round(Int, Sys.total_memory() / 2^30),
        "julia" => string(VERSION),
        "gpu" => String[],
        "desktop" => "",
    )
    # average number of running processes in the last minute, before the tests (Windows: always 0)
    Sys.iswindows() || (d["load"] = round(Sys.loadavg()[1]; digits = 2))
    if Sys.islinux()
        system_linux!(d)
    elseif Sys.isapple()
        system_apple!(d)
    elseif Sys.iswindows()
        system_windows!(d)
    else
        d["os"] = string(Sys.KERNEL)
    end
    return filter!(x -> !(x[2] isa AbstractString && isempty(x[2])), d)
end

# ------------------------------------------------------------------------------
# power saving and sleep of the monitor
# ------------------------------------------------------------------------------

# Run a program that holds a block or a power profile as long as `cat` runs; nothing: not possible.
# `cat` ends when its input is closed: by release!(), or by the system when this script ends in any
# way.
function hold(cmd::Cmd)::Union{Nothing, Base.Process}
    p = try
        open(pipeline(Cmd(cmd; detach = true); stdout = devnull, stderr = devnull), "w")
    catch
        return nothing # not installed
    end
    # refused
    timedwait(() -> process_exited(p), 0.5; pollint = 0.05) === :ok && return nothing
    return p
end

# do all monitors sleep? (macOS and Windows: not known, false)
function monitor_asleep()::Bool
    Sys.islinux() || return false
    session() == "x11" &&
        return occursin(r"Monitor is (?:in )?(?:Off|Standby|Suspend)", output(`xset q`))
    drm = "/sys/class/drm"
    state = [
        contents(joinpath(drm, c, "dpms")) for
        c in (isdir(drm) ? readdir(drm) : String[]) if
        occursin(r"^card\d+-", c) && contents(joinpath(drm, c, "status")) == "connected"
    ]
    return !isempty(state) && !any(==("On"), state)
end

# returns whether the monitor is on
function wake_monitor()::Bool
    if Sys.isapple()
        # as if the user was active
        output(`caffeinate -u -t 1`)
        return true
    elseif Sys.iswindows()
        # movement of the mouse by 1 px and back
        for dy in (1, -1)
            @ccall "user32".mouse_event(
                1::UInt32,
                0::UInt32,
                (dy % UInt32)::UInt32,
                0::UInt32,
                0::UInt,
            )::Cvoid
        end
        return true
    end
    monitor_asleep() || return true
    println("The monitor sleeps, waking it up..")
    if session() == "x11"
        output(`xset dpms force on`)
    else
        output(`kscreen-doctor --dpms on`) # KDE Plasma
        # GNOME
        output(
            `busctl --user set-property org.gnome.Mutter.DisplayConfig /org/gnome/Mutter/DisplayConfig org.gnome.Mutter.DisplayConfig PowerSaveMode i 0`,
        )
    end
    timedwait(() -> !monitor_asleep(), 10; pollint = 0.5) === :ok || return false
    # the monitor needs some time to show the picture
    sleep(3)
    return true
end

# is the screen locked? (not known: false)
function screen_locked()::Bool
    Sys.islinux() || return false
    id = get(ENV, "XDG_SESSION_ID", "auto")
    return output(`loginctl show-session $id --property=LockedHint --value`) == "yes"
end

# Block dimming and sleep of the monitor; returns the function that ends the block, and its name
# (empty: not possible)
function block_sleep()::Tuple{Function, String}
    if Sys.isapple()
        # ends also when this process ends
        p = try
            run(
                pipeline(
                    `caffeinate -d -i -w $(getpid())`;
                    stdout = devnull,
                    stderr = devnull,
                );
                wait = false,
            )
        catch
            return Returns(nothing), ""
        end
        return () -> kill(p), "caffeinate"
    elseif Sys.iswindows()
        # ES_CONTINUOUS | ES_DISPLAY_REQUIRED | ES_SYSTEM_REQUIRED; valid until this process ends
        set(x) = @ccall "kernel32".SetThreadExecutionState(x::UInt32)::UInt32
        return set(0x80000003) == 0 ? (Returns(nothing), "") :
               (() -> set(0x80000000), "SetThreadExecutionState")
    end
    Sys.islinux() || return Returns(nothing), ""
    desktop = uppercase(get(ENV, "XDG_CURRENT_DESKTOP", ""))
    why = "Test in progress"
    if contains(desktop, "GNOME")
        p = hold(
            `gnome-session-inhibit --inhibit idle --app-id NeuroTester --reason $why cat`,
        )
        isnothing(p) || return () -> close(p), "gnome-session-inhibit"
    elseif contains(desktop, "KDE")
        p = hold(
            `systemd-inhibit --what=idle --who=NeuroTester --why=$why --mode=block cat`,
        )
        isnothing(p) || return () -> close(p), "systemd-inhibit"
    end
    if session() == "x11" && !isnothing(Sys.which("xset"))
        # other desktops: as if a key was pressed; the monitor cannot be dimmed after less than 1 min
        timer = Timer(_ -> output(`xset s reset`), 0; interval = 50)
        return () -> close(timer), "xset"
    end
    return Returns(nothing), ""
end

# Switch to the performance power profile; returns the function that restores the previous one and
# whether the profile was changed
function performance_profile()::Tuple{Function, Bool}
    if Sys.islinux()
        p = hold(
            `powerprofilesctl launch --profile performance --reason Test --appid NeuroTester cat`,
        )
        return isnothing(p) ? (Returns(nothing), false) : (() -> close(p), true)
    elseif Sys.iswindows()
        m = match(
            r"[0-9a-fA-F]{8}(-[0-9a-fA-F]{4}){3}-[0-9a-fA-F]{12}",
            output(`powercfg /getactivescheme`),
        )
        isnothing(m) && return Returns(nothing), false
        previous = String(m.match)
        # alias of the high performance profile; it does not exist on some computers
        ok = success(
            pipeline(
                ignorestatus(`powercfg /setactive SCHEME_MIN`);
                stdout = devnull,
                stderr = devnull,
            ),
        )
        return () -> output(`powercfg /setactive $previous`), ok
    end
    return Returns(nothing), false
end

# ------------------------------------------------------------------------------
# results, calculated from the logs of the windows
# ------------------------------------------------------------------------------

# columns of a CSV file (texts without commas) => values
function read_csv(f::String)::Dict{String, Vector{String}}
    isfile(f) || return Dict{String, Vector{String}}()
    rows = [strip.(split(l, ','), '"') for l in eachline(f) if !isempty(l)]
    isempty(rows) && return Dict{String, Vector{String}}()
    n = length(rows[1])
    # the last row may be incomplete if the window was closed by force
    data = filter(r -> length(r) == n, rows[2:end])
    return Dict(String(rows[1][i]) => String[r[i] for r in data] for i = 1:n)
end

numbers(x::Vector{String})::Vector{Float64} =
    [something(tryparse(Float64, v), NaN) for v in x]
rounded(x::Real)::Float64 = round(Float64(x); digits = 3)

# timing of one test (block of the log); nothing: not performed
function timing(dir::String, name::String, block::String, rate::Float64)
    ev = read_csv(joinpath(dir, name * ".csv"))
    fl = read_csv(joinpath(dir, name * "_flips.csv"))
    (haskey(ev, "block") && haskey(fl, "time")) || return nothing
    onset, duration = numbers(ev["onset"]), numbers(ev["duration"])
    frames = numbers(ev["frames"])
    rows = findall(i -> ev["block"][i] == block && isfinite(duration[i]), eachindex(onset))
    isempty(rows) && return nothing
    t, dropped = numbers(fl["time"]), numbers(fl["dropped"])
    margin = 0.25 / rate
    from, to = onset[rows[1]] + margin, onset[rows[end]] + duration[rows[end]] + margin
    idx = [i for i in eachindex(t) if i > 1 && from < t[i] < to]
    d = [(t[i] - t[i - 1]) * 1000 for i in idx]
    ok = d[dropped[idx] .== 0]
    err = (duration[rows] .- frames[rows] ./ rate) .* 1000
    r = Dict{String, Any}(
        "flips" => length(idx),
        "dropped" => Int(sum(dropped[idx]; init = 0.0)),
        "interruptions" => count(>(0), dropped[idx]),
        "interval_mean" => isempty(ok) ? NaN : rounded(mean(ok)),
        "interval_sd" => length(ok) < 2 ? NaN : rounded(std(ok)),
        "interval_max" => isempty(d) ? NaN : rounded(maximum(d)),
        "stimuli" => length(rows),
        "duration_error_sd" => length(err) < 2 ? NaN : rounded(std(err)),
        "duration_error_max" => rounded(maximum(abs, err)),
    )
    if block == "late"
        # other frames may be late too: was a refresh missed when the frame was delayed on purpose?
        # by the number of the frame, not by its time: the frames after a delayed one may come faster
        step = frames[rows[1]] / (N_LATE + 1)
        last = cumsum(1 .+ dropped[idx])
        r["detected"] = count(1:N_LATE) do k
            i = findfirst(>=(k * step), last)
            return !isnothing(i) && dropped[idx[i]] > 0
        end
        # after a delayed frame the pictures cannot be shown faster than one per refresh: if more flips
        # are logged, their times are too early, at least by this time (ms)
        n = 12
        x = [
            (t[i] + n / rate - t[i + n]) * 1000 for
            i in idx if
            dropped[i] > 0 && i + n <= idx[end] && all(==(0), dropped[(i + 1):(i + n)])
        ]
        isempty(x) || (r["ahead"] = rounded(median(x)))
    end
    return r
end

# delays between the onsets of the stimuli and of their sounds
function sound_results(dir::String, name::String, info::Dict{String, Any})
    r = Dict{String, Any}()
    error_file = joinpath(dir, name * "_sound_error.txt")
    isfile(error_file) && (r["error"] = contents(error_file))
    haskey(info, "sound_rate") || return r
    r["latency_ms"] = rounded(1000 * info["sound_latency"])
    r["rate"] = Float64(info["sound_rate"])
    r["gaps"] = get(info, "sound_gaps", -1)
    # other names are not saved: they may include the name of the user
    device = get(info, "sound_device", "")
    card = match(r"\((hw:\d+,\d+)\)$", device)
    if device in ("default", "pulse", "pipewire")
        r["device"] = device
    elseif !isnothing(card)
        r["device"] = "sound card $(card[1])"
    end
    ev = read_csv(joinpath(dir, name * ".csv"))
    s = read_csv(joinpath(dir, name * "_sounds.csv"))
    (haskey(ev, "block") && haskey(s, "onset")) || return r
    on = numbers(ev["onset"])[ev["block"] .== "sound"]
    so = numbers(s["onset"])
    r["played"] = length(so)
    if length(on) == length(so) > 1
        d = (so .- on) .* 1000
        r["delay_mean"], r["delay_sd"] = rounded(mean(d)), rounded(std(d))
    end
    return r
end

# Time from sending a frame to the desktop (just before the logged flip) to the answer of the desktop
# that it was shown; NaN: not known, e.g. the graphics driver uses other messages.
# WAYLAND_DEBUG: [time in ms] ... wl_surface#1.frame(new id wl_callback#2), wl_surface#1.commit(),
# wl_callback#2.done(...)
function trace_delay(file::String)::Float64
    isfile(file) || return NaN
    requested = ""
    sent = Dict{String, Float64}()
    delays = Float64[]
    for l in eachline(file)
        m = match(r"^\[\s*(\d+\.\d+)\]\s*(.*)", l)
        isnothing(m) && continue
        t, txt = parse(Float64, m[1]), m[2]
        f = match(r"wl_surface[#@]\d+\.frame\(new id wl_callback[#@](\d+)\)", txt)
        if !isnothing(f)
            requested = String(f[1])
        elseif requested != "" && occursin(r"wl_surface[#@]\d+\.commit", txt)
            sent[requested] = t
            requested = ""
        else
            c = match(r"wl_callback[#@](\d+)\.done", txt)
            isnothing(c) || !haskey(sent, c[1]) ||
                push!(delays, t - pop!(sent, String(c[1])))
        end
    end
    # the presentation of the stimuli, without closing of the window
    length(delays) < 60 && return NaN
    return rounded(median(delays[max(1, end - 105):(end - 5)]))
end

# sizes of the picture offered by the connected monitors (Linux); empty: not known
function monitor_modes()::Vector{Vector{Int}}
    modes = Vector{Int}[]
    drm = "/sys/class/drm"
    for c in (isdir(drm) ? readdir(drm; join = true) : String[])
        contents(joinpath(c, "status")) == "connected" || continue
        for m in eachmatch(r"^(\d+)x(\d+)"m, contents(joinpath(c, "modes")))
            push!(modes, parse.(Int, [m[1], m[2]]))
        end
    end
    return unique(modes)
end

# results of a display mode; `status`: ok, aborted, not responding or failed
function results(r, dir::String, status::String)::Dict{String, Any}
    d = Dict{String, Any}("mode" => r.mode, "fullscreen" => r.full, "status" => status)
    error_file = joinpath(dir, r.name * "_error.txt")
    isfile(error_file) && (d["error"] = contents(error_file))
    function read_toml(f)
        x = isfile(f) ? TOML.tryparsefile(f) : nothing
        return x isa Dict ? x : Dict{String, Any}() # missing or incomplete
    end
    info = read_toml(joinpath(dir, r.name * "_info.toml"))
    get(info, "aborted", false) && (d["status"] = "aborted")
    details = read_toml(joinpath(dir, r.name * "_details.toml"))
    for k in
        ("platform", "open_time", "framebuffer", "window", "scale", "focused", "gl_vendor",
        "gl_renderer", "gl_version", "neuroanalyzer", "script", "glmakie", "glfw",
        "monitor_off_after")
        haskey(details, k) && (d[k] = details[k])
    end
    haskey(d, "open_time") && (d["open_time"] = rounded(d["open_time"]))
    for k in ("sync", "refresh_rate", "nominal_refresh_rate", "flip_rate",
        "flip_intervals_ms", "monitor", "monitor_size_px", "monitor_size_mm", "size_px",
        "power_saving_blocked")
        haskey(info, k) && (d[k] = info[k])
    end
    # with XWayland and a scaled desktop the size differs from that of the monitor (or a rotated one)
    modes = monitor_modes()
    if haskey(d, "monitor_size_px") && !isempty(modes)
        s = d["monitor_size_px"]
        d["resized"] = !(s in modes || reverse(s) in modes)
    end
    haskey(info, "refresh_rate") || return d
    d["refresh_rate"] = rounded(info["refresh_rate"])
    for b in ("trials", "steady", "late")
        x = timing(dir, r.name, b, Float64(info["refresh_rate"]))
        isnothing(x) || (d[b] = x)
    end
    s = sound_results(dir, r.name, info)
    isempty(s) || (d["sound"] = s)
    g = read_toml(joinpath(dir, r.name * "_gamma_info.toml"))
    if haskey(g, "refresh_rate")
        x = timing(dir, r.name * "_gamma", "gamma", Float64(g["refresh_rate"]))
        isnothing(x) || (d["gamma"] = x)
        get(g, "aborted", false) && (d["status"] = "aborted")
    end
    return d
end

# are the times of the flips those of the display? otherwise they are those of the clock of the
# computer: always regular, whatever the monitor shows
synchronized(d::Dict)::Bool = get(d, "sync", "") != "timer"

# problems found in a display mode
function problems(d::Dict{String, Any})::Vector{String}
    p = String[]
    d["status"] == "ok" ||
        push!(
            p,
            "tests not completed ($(d["status"]))" *
            (haskey(d, "error") ? ": $(d["error"])" : ""),
        )
    get(d, "monitor_slept", false) &&
        push!(p, "the monitor was switched off during the tests")
    sync = synchronized(d)
    if !sync
        rate =
            haskey(d, "flip_rate") ?
            " ($(d["flip_rate"]) flips per second, monitor: $(d["nominal_refresh_rate"]) Hz)" :
            ""
        push!(
            p,
            "the flips are not synchronized with the monitor$rate: do not use this mode for experiments",
        )
    end
    if haskey(d, "framebuffer")
        expected =
            d["fullscreen"] ? get(d, "monitor_size_px", d["framebuffer"]) :
            collect(WINDOW_SIZE)
        d["framebuffer"] == expected || push!(
            p,
            "size of the window: $(join(d["framebuffer"], " × ")) px instead of $(join(expected, " × ")) px",
        )
        d["focused"] || push!(p, "the window did not have the keyboard focus")
    end
    get(d, "resized", false) && push!(
        p,
        "the picture ($(join(d["monitor_size_px"], " × ")) px) is resized by the desktop, its pixels are not those of the monitor: set the scale of the desktop to 100%",
    )
    # never report a test without results as a good one
    if d["status"] == "ok"
        for b in (
            d["fullscreen"] ? ("trials", "steady", "late", "sound", "gamma") :
            ("trials", "steady", "late")
        )
            haskey(d, b) || push!(p, "$b: no results")
        end
    end
    frame = 1000 / get(d, "refresh_rate", 60.0)
    if haskey(d, "refresh_rate") &&
       abs(d["refresh_rate"] / d["nominal_refresh_rate"] - 1) > 0.05
        push!(
            p,
            "measured refresh rate ($(d["refresh_rate"]) Hz) differs from that of the video mode ($(d["nominal_refresh_rate"]) Hz)",
        )
    end
    for b in ("trials", "steady", "gamma")
        n = haskey(d, b) ? d[b]["dropped"] : 0
        n > 0 && push!(
            p,
            "$b: $n $(sync ? "dropped" : "late") frame(s) of $(d[b]["flips"] + n)",
        )
    end
    if sync && haskey(d, "trials") && d["trials"]["dropped"] == 0 &&
       d["trials"]["duration_error_max"] > frame / 2
        push!(
            p,
            "trials: durations of the stimuli wrong by up to $(d["trials"]["duration_error_max"]) ms",
        )
    end
    n = haskey(d, "late") ? get(d["late"], "detected", N_LATE) : N_LATE
    n < N_LATE &&
        push!(p, "late: only $n of $N_LATE frames delayed on purpose were detected")
    x = get(d, "shown_after", NaN)
    x > frame / 2 && push!(
        p,
        "the picture is shown about $(round(x; digits = 1)) ms after the logged flip: the response times are too long, do not use this mode for experiments",
    )
    # XWayland with the times of the driver (NVIDIA): in older reports this was not calculated
    early = get(get(d, "late", Dict()), "ahead", NaN)
    isnan(early) && d["mode"] == "xwayland" && get(d, "sync", "") == "swap" &&
        (early = frame / 2)
    isnan(x) && early > frame / 4 &&
        push!(
            p,
            "the flips are logged too early, probably by one frame or more: the response times are too long, do not use this mode for experiments",
        )
    if haskey(d, "sound")
        s = d["sound"]
        haskey(s, "error") && push!(p, "sound: $(s["error"])")
        startswith(get(s, "device", ""), "sound card") && push!(
            p,
            "sound: the sound server is not used ($(s["device"])), the sounds may be played by another output than the one set in the system",
        )
        get(s, "gaps", 0) > 0 && push!(p, "sound: interrupted $(s["gaps"]) time(s)")
    end
    return p
end

# ------------------------------------------------------------------------------
# report and comparison
# ------------------------------------------------------------------------------

const MODES = ("x11", "xwayland", "wayland", "macos", "windows")
const MODE_NAMES = Dict(
    "x11" => "X11", "xwayland" => "XWayland", "wayland" => "native Wayland",
    "macos" => "macOS",
    "windows" => "Windows",
)

cell(x)::String =
    x isa AbstractVector{<:Integer} ? join(x, " × ") :
    x isa AbstractVector ? join(x, ", ") : x isa Bool ? (x ? "yes" : "no") : string(x)
function cell(d::Dict, keys::String...)::String
    for k in keys[1:(end - 1)]
        d = get(d, k, nothing)
        d isa Dict || return "–"
    end
    x = get(d, keys[end], nothing)
    return isnothing(x) || (x isa Real && isnan(x)) ? "–" : cell(x)
end

# text without control characters, e.g. those that change the terminal
clean(x::AbstractString)::String = replace(x, r"\p{C}+" => " ")

# text that is shown as it is on the website: Quarto executes code and commands in `` and {}
function plain(x::AbstractString)::String
    x = replace(clean(x), r"[`{}<>$]" => "")
    x = replace(x, r"([\\*_\[\]|#~^@!])" => s"\\\1")
    return length(x) > 300 ? first(x, 300) * "…" : x
end

function print_table(io::IO, head::Vector{String}, rows::Vector{Vector{String}})::Nothing
    esc(x) = replace(clean(x), "|" => "\\|")
    println(io, "| ", join(esc.(head), " | "), " |")
    println(io, "|", repeat(":--|", length(head)))
    foreach(r -> println(io, "| ", join(esc.(r), " | "), " |"), rows)
    println(io)
    return nothing
end

# name of the graphics card that shows the stimuli, with the chip if it is known:
#   "AMD Radeon Pro W7500 (radeonsi, navi33, ...)"      AMD Radeon Pro W7500 (Navi 33)
#   "AMD Radeon Graphics (radeonsi, renoir, ...)"       AMD Radeon Graphics (Renoir, Ryzen 5 PRO 4650U)
#   "Mesa Intel(R) UHD Graphics 620 (KBL GT2)"          Intel UHD Graphics 620 (KBL GT2)
#   "NVIDIA GeForce RTX 3060/PCIe/SSE2"                 NVIDIA GeForce RTX 3060
function gpu_name(system::Dict)::String
    x = replace(cell(system, "gl_renderer"), r"\((R|TM|C)\)"i => "", r"/PCIe.*$" => "")
    x == "–" && return cell(system, "gpu")
    # OpenGL through Vulkan: the name of the card is in the brackets
    startswith(x, "zink") && return x
    contains(x, "Intel") && return replace(x, r"^Mesa\s+(DRI\s+)?" => "")
    name = String(replace(x, r"\s*\(.*$" => ""))
    details = String[]
    m = match(r"^AMD.*?\((?:radeonsi, )?(\w+), ", x)
    if !isnothing(m)
        chip = lowercase(m[1])
        occursin(r"^(?!gfx)[a-z]+\d*$", chip) &&
            (chip = replace(uppercasefirst(chip), r"(?<=[a-z])(?=\d)" => " "))
        push!(details, chip)
    end
    # all integrated cards have the same name: the model is given by the processor
    cpu = match(r"^(?:AMD )?(.*?)\s+(?:with|w/)\s.*Radeon", cell(system, "cpu"))
    name == "AMD Radeon Graphics" && !isnothing(cpu) && push!(details, cpu[1])
    return isempty(details) ? name : "$name ($(join(details, ", ")))"
end

# a column for each system
function compare(io::IO, reports::Vector{Dict{String, Any}})::Nothing
    names = length(reports) == 1 ? [""] : ["System $i" for i in eachindex(reports)]
    # rows without a value in any of the systems are left out
    function table(title, rows)
        x = [[label; [f(r) for r in reports]] for (label, f) in rows]
        filter!(r -> any(!=("–"), r[2:end]), x)
        isempty(x) || print_table(io, [title; names], x)
        return nothing
    end

    println(io, "## System\n")
    table(
        "",
        Pair{String, Any}[
            label =>
                (r -> key == "gpu_name" ? gpu_name(r["system"]) : cell(r, "system", key))
            for (label, key) in (
                "Operating system" => "os", "Kernel" => "kernel", "Architecture" => "arch",
                "Desktop" => "desktop", "Session" => "session",
                "Graphics card used" => "gpu_name", "Graphics cards" => "gpu",
                "Kernel driver / version" => "gpu_driver",
                "NVIDIA driver" => "nvidia_driver",
                "OpenGL renderer" => "gl_renderer", "OpenGL version" => "gl_version",
                "Displays" => "displays", "Variable refresh rate" => "vrr", "HDR" => "hdr",
                "Processor" => "cpu", "Processor threads" => "cpu_threads",
                "Memory (GB)" => "memory_gb",
                "Load before the tests" => "load", "CPU governor" => "cpu_governor",
                "Power profile" => "power_profile",
                "Performance profile in the tests" => "performance",
                "On battery" => "on_battery",
                "Monitor switched off after" => "monitor_off_after",
                "Sleep of the monitor blocked by" => "sleep_blocked",
                "Sound server" => "sound_server", "Julia" => "julia",
                "NeuroAnalyzer" => "neuroanalyzer", "Script" => "script",
                "GLMakie" => "glmakie", "GLFW" => "glfw",
            )
        ],
    )
    table("", ["Date" => (r -> cell(r, "date")), "Short tests" => (r -> cell(r, "quick"))])

    metrics = (
        "Problems" => ("n_problems",), "Status" => ("status",),
        "Source of the flip times" => ("sync",),
        "Refresh rate (Hz)" => ("refresh_rate",),
        "Measured flips per second" => ("flip_rate",),
        "Intervals then: shortest, median, longest (ms)" => ("flip_intervals_ms",),
        "Monitor (px)" => ("monitor_size_px",), "Window (px)" => ("framebuffer",),
        "Scale" => ("scale",), "Keyboard focus" => ("focused",),
        "Power saving blocked" => ("power_saving_blocked",),
        "Opening of the window (s)" => ("open_time",),
        "Trials: dropped frames" => ("trials", "dropped"),
        "Trials: SD of the interval (ms)" => ("trials", "interval_sd"),
        "Trials: error of the duration, SD (ms)" => ("trials", "duration_error_sd"),
        "Trials: error of the duration, max. (ms)" => ("trials", "duration_error_max"),
        "Steady: dropped frames" => ("steady", "dropped"),
        "Steady: SD of the interval (ms)" => ("steady", "interval_sd"),
        "Steady: longest interval (ms)" => ("steady", "interval_max"),
        "Late: detected, of $N_LATE" => ("late", "detected"),
        "Late: flips logged too early, at least (ms)" => ("late", "ahead"),
        "Gamma: dropped frames" => ("gamma", "dropped"),
        "Gamma: SD of the interval (ms)" => ("gamma", "interval_sd"),
        "Picture shown after the logged flip (ms)" => ("shown_after",),
        "Sound: output" => ("sound", "device"),
        "Sound: latency (ms)" => ("sound", "latency_ms"),
        "Sound: SD of the delay (ms)" => ("sound", "delay_sd"),
        "Sound: interruptions" => ("sound", "gaps"),
    )
    # the times of the clock of the computer are left out, they say nothing about the monitor
    timed(r, name, k) =
        synchronized(get(r["test"], name, Dict())) ||
        !(k[1] in ("trials", "steady", "late", "gamma"))
    for mode in MODES, window in ("full", "window")
        name = "$(mode)_$window"
        any(r -> haskey(r["test"], name), reports) || continue
        println(
            io,
            "## ",
            MODE_NAMES[mode],
            window == "full" ? ", full screen\n" : ", window\n",
        )
        table(
            "",
            Pair{String, Any}[
                label => (r -> timed(r, name, k) ? cell(r["test"], name, k...) : "–") for
                (label, k) in metrics
            ],
        )
        for (i, r) in enumerate(reports)
            p = haskey(r["test"], name) ? r["test"][name]["problems"] : String[]
            isempty(p) && continue
            println(io, "Problems", names[i] == "" ? "" : " ($(names[i]))", ":\n")
            foreach(x -> println(io, "- ", clean(x)), p)
            println(io)
        end
    end
    for (i, r) in enumerate(reports)
        isempty(r["not_tested"]) && continue
        println(io, "Not tested", names[i] == "" ? "" : " ($(names[i]))", ":\n")
        foreach(x -> println(io, "- ", clean(x)), r["not_tested"])
        println(io)
    end
    return nothing
end

# report.toml from an archive; nothing is written to the disk
function read_archive(f::String)::String
    p = open(pipeline(`$(p7zip()) e -so -r $(abspath(f)) report.toml`; stderr = devnull))
    x = read(p, REPORT_LIMIT + 1)
    process_running(p) && kill(p)
    close(p)
    length(x) > REPORT_LIMIT && error("report.toml is too large")
    return String(x)
end

# `path`: folder with the results, its archive or report.toml
function load_report(path::String)::Dict{String, Any}
    ispath(path) || error("not found")
    d = TOML.tryparse(
        endswith(lowercase(path), ".zip") ? read_archive(path) :
        contents(isdir(path) ? joinpath(path, "report.toml") : path),
    )
    d isa Dict && haskey(d, "format") || error("no results of this script (report.toml)")
    d["format"] == FORMAT || error("saved by another version of this script")
    # the problems are found again: the file may have been edited or saved by an older script
    for (k, x) in d["test"]
        occursin(r"^[a-z0-9]+_(full|window)$", k) || error("unknown test")
        # older reports counted all late frames of this test
        late = get(x, "late", nothing)
        late isa Dict && !haskey(late, "detected") && late["interruptions"] <= N_LATE &&
            (late["detected"] = late["interruptions"])
        x["problems"] = problems(x)
        x["n_problems"] = length(x["problems"])
    end
    d["system"]::Dict, d["not_tested"]::Vector
    return d
end

# reports that can be read, with their names; a folder and its archive are the same results
function load_reports(paths::Vector{String})
    name(p) = replace(basename(rstrip(p, ['/', '\\'])), r"\.zip$"i => "")
    out = Pair{String, Dict{String, Any}}[]
    for p in unique(name, sort(paths; by = p -> !isdir(p)))
        try
            push!(out, name(p) => load_report(p))
        catch err
            println(stderr, "Warning: $p was skipped: ", clean(first(message(err), 200)))
        end
    end
    isempty(out) && usage_error("no results.")
    # in the order of the arguments
    return sort!(out; by = x -> findfirst(p -> name(p) == x[1], paths))
end

# page of the website: a row for each system and display mode in full screen
function website(io::IO, reports::Vector{Dict{String, Any}})::Nothing
    rows = Vector{String}[]
    for r in reports, mode in MODES
        t = get(r["test"], mode * "_full", nothing)
        t isa Dict || continue
        s = r["system"]
        m = match(r"(Mesa|NVIDIA|Metal).*", cell(s, "gl_version"))
        p = t["problems"]
        push!(
            rows,
            plain.([
                cell(s, "os"),
                replace(cell(s, "desktop"), "plasmashell" => "KDE Plasma"),
                gpu_name(s),
                isnothing(m) ? cell(s, "gl_version") : String(m.match),
                MODE_NAMES[mode],
                cell(t, "refresh_rate"),
                cell(t, "sync"),
                synchronized(t) ? cell(t, "trials", "dropped") : "–",
                synchronized(t) ? cell(t, "trials", "duration_error_max") : "–",
                (isempty(p) ? "none" : join(p, "; ")) *
                (r["quick"] == true ? " (short tests)" : ""),
                first(cell(r, "date"), 10),
            ]),
        )
    end
    sort!(rows)
    println(
        io,
        """
        # NeuroTester: Tested Systems

        Results of the script `scripts/neurotester_check.jl` on the computers of the users, in full screen. To add your computer see [Checking the Computer](tutorials/neurotester-running.html#checking-the-computer).

        `Note:` the times are those reported by the system. The delay of the monitor is not included: it can be measured only with a photodiode. The same graphics card may work differently with another monitor, driver or desktop, so check also your own computer.
        """,
    )
    println(
        io,
        "| System | Desktop | Graphics card | Driver | Display mode | Refresh rate (Hz) | Flip times | Dropped frames | Largest error of the duration (ms) | Problems | Date |",
    )
    println(io, "|", repeat(":--|", 11))
    foreach(r -> println(io, "| ", join(r, " | "), " |"), rows)
    println(
        io,
        """

        - **Display mode**: on Linux with Wayland NeuroTester runs through XWayland by default
        - **Flip times**: source of the times: `oml`, `present`: display system, `swap`: graphics driver (less exact), `timer`: the display is not synchronized; the refresh rate is then that of the video mode, and the dropped frames and errors of the duration are not known
        - **Dropped frames**, **largest error of the duration**: in a series of short stimuli (100 to 250 ms)""",
    )
    return nothing
end

# ------------------------------------------------------------------------------
# main process
# ------------------------------------------------------------------------------

function usage_error(msg::String)
    println(stderr, "Error: $msg\nUsage: see the beginning of $(basename(@__FILE__)).")
    return exit(1)
end

function options(args)
    quick, yes, performance, monitor, out = false, false, false, 0, ""
    for a in args
        if a == "--quick"
            quick = true
        elseif a == "--yes"
            yes = true
        elseif a == "--performance"
            performance = true
        elseif startswith(a, "--monitor=")
            monitor = something(tryparse(Int, split(a, "="; limit = 2)[2]), -1)
            monitor >= 1 || usage_error("--monitor must be a number ≥ 1.")
        elseif startswith(a, "--output=")
            out = String(split(a, "="; limit = 2)[2])
            out == "" && usage_error("--output must be a folder.")
        else
            usage_error("unknown option $a.")
        end
    end
    return (; quick, yes, performance, monitor, out)
end

# display modes of this session: name, JULIA_GLFW_PLATFORM (nothing: the only one of the system);
# and those that cannot be tested in it
function display_modes()
    Sys.isapple() && return ["macos" => nothing], String[]
    Sys.iswindows() && return ["windows" => nothing], String[]
    s = session()
    if s == "wayland"
        modes = Pair{String, Any}["wayland" => "wayland"]
        skipped = [
            "X11: log in to an X11 session (if this desktop has one) and run the script again",
        ]
        if haskey(ENV, "DISPLAY")
            pushfirst!(modes, "xwayland" => "x11")
        else
            pushfirst!(
                skipped,
                "XWayland: not available in this session (it is not running)",
            )
        end
        return modes, skipped
    elseif s == "x11"
        return Pair{String, Any}["x11" => "x11"],
        [
            "XWayland and native Wayland: log in to a Wayland session and run the script again",
        ]
    end
    return usage_error("no graphical session (WAYLAND_DISPLAY and DISPLAY are not set).")
end

# environment with NeuroAnalyzer: the one chosen by the user (--project, JULIA_PROJECT), the copy of the
# repository with this script or the active one
function project()::String
    root = dirname(@__DIR__)
    chosen = Base.JLOptions().project != C_NULL || haskey(ENV, "JULIA_PROJECT")
    !chosen && is_repository(root) && return root
    return isnothing(Base.identify_package("NeuroAnalyzer")) ? root : Base.active_project()
end

# prepare the environment of the tests and show the version that will be tested
function prepare_project()::Nothing
    root = dirname(@__DIR__)
    if project() == root
        code = "import Pkg; Pkg.instantiate()"
        success(
            pipeline(
                `$(Base.julia_cmd()) --startup-file=no --project=$root -e $code`;
                stdout,
                stderr,
            ),
        ) ||
            usage_error(
                "packages of $root cannot be installed; try: julia --project=$root -e 'import Pkg; Pkg.resolve(); Pkg.instantiate()'",
            )
    else
        f = Base.locate_package(Base.identify_package("NeuroAnalyzer"))
        isnothing(f) && usage_error("NeuroAnalyzer is not installed in $(project()).")
        root = dirname(dirname(f))
    end
    println("NeuroAnalyzer: ", revision(root), ", ", root)
    return nothing
end

function start(r, dir::String, opt)::Base.Process
    log = joinpath(dir, r.name * ".log")
    # the same number of threads on all computers
    threads = min(4, Sys.CPU_THREADS)
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(project()) --threads=$threads $(@__FILE__) --child $(r.name) $(r.full) $(opt.quick) $(opt.monitor) $dir $(r.trace)`
    env = Pair{String, Any}["WAYLAND_DEBUG" => r.trace ? "1" : nothing]
    isnothing(r.glfw) || push!(env, "JULIA_GLFW_PLATFORM" => r.glfw)
    return run(
        pipeline(addenv(cmd, env...); stdin = devnull, stdout = log, stderr = log);
        wait = false,
    )
end

# open the window of a loaded process and wait for the end of its tests
function test(p::Base.Process, r, dir::String)::String
    ready = joinpath(dir, r.name * ".ready")
    while !isfile(ready)
        process_running(p) || return "failed"
        sleep(0.1)
    end
    touch(joinpath(dir, r.name * ".go"))
    if timedwait(() -> process_exited(p), TIME_LIMIT; pollint = 0.2) === :timed_out
        # SIGTERM may be ignored by a process that waits for the graphics driver
        kill(p, Base.SIGKILL)
        wait(p)
        return "not responding"
    end
    return success(p) ? "ok" : "failed"
end

function output_folder(out::String)::String
    out == "" || return mkpath(abspath(out))
    # not in the folder of a package installed by Pkg: the results would be lost with its update
    return mkpath(
        ispath(joinpath(dirname(@__DIR__), ".git")) ? RESULTS :
        joinpath(pwd(), "neurotester_check"),
    )
end

# archive of the folder with the results, for sharing; empty: failed
function archive(folder::String)::String
    f = folder * ".zip"
    cmd = Cmd(`$(p7zip()) a -tzip $f $(basename(folder))`; dir = dirname(folder))
    try
        run(pipeline(cmd; stdout = devnull, stderr = devnull))
        return f
    catch
        return ""
    end
end

function main(args)::Nothing
    if !isempty(args) && args[1] == "--compare"
        length(args) > 1 || usage_error("--compare: no results.")
        reports = load_reports(args[2:end])
        foreach(((i, r),) -> println("System $i: ", clean(r[1]), "  "), enumerate(reports))
        println()
        compare(stdout, last.(reports))
        return nothing
    elseif !isempty(args) && args[1] == "--website"
        site = joinpath(dirname(dirname(@__DIR__)), "neuroanalyzer.org")
        isdir(site) || usage_error("--website: folder $site not found.")
        paths = args[2:end]
        isempty(paths) && isdir(RESULTS) && (paths = readdir(RESULTS; join = true))
        reports = load_reports(paths)
        f = joinpath(site, "neurotester-systems.qmd")
        open(io -> website(io, last.(reports)), f, "w")
        println("$(length(reports)) system(s), written: $f")
        return nothing
    end

    opt = options(args)
    modes, not_tested = display_modes()
    runs = [
        (
            name = "$(m)_$(full ? "full" : "window")",
            mode = m,
            glfw = g,
            full = full,
            trace = false,
        )
        for full in (true, false) for (m, g) in modes
    ]
    for (m, g) in modes
        m == "wayland" && push!(
            runs,
            (name = "wayland_trace", mode = m, glfw = g, full = true, trace = true),
        )
    end
    prepare_project()
    system = system_details()
    folder = output_folder(opt.out)

    println(
        "NeuroTester check: ",
        get(system, "os", ""),
        ", ",
        system["desktop"],
        ", ",
        join(system["gpu"], ", "),
    )
    println(
        "Display modes: ",
        join((MODE_NAMES[m] for (m, _) in modes), ", "),
        " (full screen and window)",
    )
    get(system, "on_battery", false) &&
        println("Warning: the computer runs on battery, which may slow it down.")
    get(system, "power_profile", "") in ("power-saver", "low power mode") &&
        println(
            "Warning: the computer is in the power saving mode ($(system["power_profile"])), which may slow it down.",
        )
    get(system, "load", 0.0) > Sys.CPU_THREADS / 4 &&
        println("Warning: other programs are running (load $(system["load"])).")
    println(
        "Windows with moving stimuli will cover the screen for about ",
        ceil(Int, (opt.quick ? 1.5 : 2) * length(modes)),
        " min.",
    )
    println("Do not use the keyboard and mouse until the end; ESC stops the tests.")
    if !opt.yes && stdin isa Base.TTY
        print("Press Enter to start, Ctrl-C to cancel: ")
        readline()
    end

    screen_locked() &&
        usage_error("the screen is locked: unlock it and run the script again.")
    wake_monitor() || usage_error(
        "the monitor sleeps and cannot be woken up: move the mouse and run the script again.",
    )

    # Ctrl-C: close also the windows
    Base.exit_on_sigint(false)
    done = Dict{String, Any}()
    procs = Dict{String, Base.Process}()
    # not next to the results: the logs in it include the pressed keys
    dir = mktempdir()
    unblock, method = block_sleep()
    system["sleep_blocked"] = method == "" ? "not blocked" : method
    method == "" && println(
        "Warning: sleep of the monitor cannot be blocked on this desktop: turn it off in the settings of the system.",
    )
    restore, changed = opt.performance ? performance_profile() : (Returns(nothing), false)
    system["performance"] = changed
    opt.performance && !changed &&
        println("Warning: the power profile cannot be changed on this system.")
    try
        # all processes are loaded at the same time, so that this does not disturb the tests
        together = Sys.free_memory() > MEMORY * length(runs)
        println("Loading NeuroAnalyzer (the first time it takes several minutes)..")
        together && foreach(r -> procs[r.name] = start(r, dir, opt), runs)
        together &&
            while any(
                r ->
                    process_running(procs[r.name]) &&
                    !isfile(joinpath(dir, r.name * ".ready")),
                runs,
            )
                sleep(0.1)
            end
        for r in runs
            println(
                "Testing: ",
                MODE_NAMES[r.mode],
                r.trace ? ", messages of the desktop" :
                r.full ? ", full screen" : ", window",
            )
            together || (procs[r.name] = start(r, dir, opt))
            wake_monitor() || println("Warning: the monitor sleeps.")
            status = test(procs[r.name], r, dir)
            d = results(r, dir, status)
            # it does not wake up on its own
            monitor_asleep() && (d["monitor_slept"] = true)
            if r.trace
                full = done["wayland_full"]
                x = trace_delay(joinpath(dir, r.name * ".log"))
                isnan(x) || (full["shown_after"] = x)
                status == "ok" && isnan(x) &&
                    push!(
                        not_tested,
                        "native Wayland: time when the picture is shown (no messages about it from the graphics driver)",
                    )
                status == "ok" || push!(
                    not_tested,
                    "native Wayland: time when the picture is shown (test $(d["status"]))",
                )
            else
                done[r.name] = d
            end
            if d["status"] == "aborted"
                push!(not_tested, "the tests were stopped with ESC in $(r.name)")
                break
            end
        end
    catch err
        err isa InterruptException || rethrow()
        println("Stopped, no results were saved.")
        return nothing
    finally
        foreach(p -> process_running(p) && kill(p, Base.SIGKILL), values(procs))
        foreach(wait, values(procs))
        restore()
        unblock()
    end

    for d in values(done)
        d["problems"] = problems(d)
        d["n_problems"] = length(d["problems"])
        # the same in all windows
        for k in
            ("gl_vendor", "gl_renderer", "gl_version", "neuroanalyzer", "script", "glmakie",
            "glfw", "monitor_off_after")
            haskey(d, k) && (system[k] = pop!(d, k))
        end
    end
    report = Dict{String, Any}(
        "format" => FORMAT,
        "date" => Dates.format(now(), "yyyy-mm-dd HH:MM"),
        "quick" => opt.quick,
        "system" => system,
        "test" => done,
        "not_tested" => not_tested,
    )

    # name of the folder: system, session, graphics card, date
    vendor = lowercase(join([get(system, "gl_vendor", ""); system["gpu"]], " "))
    gpu = [
        n for (n, re) in (
            "nvidia" => r"nvidia",
            "amd" => r"\bamd\b|\bati\b",
            "intel" => r"intel",
            "apple" => r"apple",
        ) if occursin(re, vendor)
    ]
    parts = [
        Sys.isapple() ? "macos" : lowercase(string(Sys.KERNEL)),
        Sys.islinux() ?
        first(split(lowercase(get(ENV, "XDG_CURRENT_DESKTOP", "desktop")), ':')) * "-" *
        session() : "",
        join(gpu, "-"),
        Dates.format(now(), "yyyymmdd-HHMMSS"),
    ]
    out = mkpath(
        joinpath(folder, replace(join(filter(!isempty, parts), "_"), r"[^\w-]" => "-")),
    )
    for f in readdir(dir)
        # without the pressed keys and mouse clicks
        endswith(f, ".csv") && !occursin(r"_(keys|clicks)\.csv$", f) &&
            cp(joinpath(dir, f), joinpath(out, f))
        # the name of the sound device may include the name of the user
        if endswith(f, "_info.toml")
            d = TOML.parsefile(joinpath(dir, f))
            delete!(d, "sound_device")
            # includes the pauses between the tests; those during the tests are in the report
            delete!(d, "n_dropped")
            open(io -> TOML.print(io, d; sorted = true), joinpath(out, f), "w")
        end
    end
    open(io -> TOML.print(io, report; sorted = true), joinpath(out, "report.toml"), "w")
    open(joinpath(out, "report.md"), "w") do io
        println(io, "# NeuroTester check\n")
        compare(io, [report])
        return println(
            io,
            "The times are those reported by the system; the delay of the monitor was not measured (it requires a photodiode).",
        )
    end

    println()
    for r in runs
        haskey(done, r.name) || continue
        p = done[r.name]["problems"]
        println(
            MODE_NAMES[r.mode],
            r.full ? ", full screen: " : ", window: ",
            isempty(p) ? "no problems found" : "",
        )
        foreach(x -> println("  - ", x), p)
    end
    foreach(x -> println("Not tested: ", x), not_tested)
    zip = archive(out)
    println("\nResults: $out")
    println(
        "\nShare them, so that other users know how NeuroTester works on such a computer:",
    )
    println(
        "  1. Open $ISSUES (or $ISSUES_GITHUB) and choose \"NeuroTester check results\".",
    )
    println(
        "  2. Paste the contents of report.md and attach ",
        zip == "" ? "the files of this folder." : "the archive $zip",
    )
    println("The issues are public: look through report.md first.")
    return nothing
end

CHILD ? child(ARGS[2:end]) : main(ARGS)
