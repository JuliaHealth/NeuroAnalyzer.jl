#!/usr/bin/env julia

# Runs all tests of the package on any computer (Linux, macOS, Windows), does not stop on errors, and
# saves the results to one archive, which can be analyzed on another computer.
#
# Usage: julia scripts/neuroanalyzer_tests.jl [FILES] [options]
#
#   FILES              only these files of the test folder, e.g. io nwb (default: all)
#   --jobs=N           number of files tested at the same time (default: limited by the number of CPU
#                      threads and by the free memory)
#   --threads=N        number of Julia and BLAS threads of each process (default: 4)
#   --time-limit=MIN   longest time of a single statement of the tests (default: 20 min); after this
#                      time it is considered hung
#   --testfiles=FOLDER use the test files from this folder, do not download them
#   --output=FOLDER    folder for the results (default: scripts/neuroanalyzer_tests in a copy of the
#                      repository, otherwise neuroanalyzer_tests in the current folder)
#
# Only Julia 1.11 or newer and a copy of the repository are required. The packages are installed in a
# temporary environment (in the versions of Manifest.toml, if there is one for this Julia version,
# otherwise in the newest allowed ones); the project is not changed. The first run also downloads
# about 1.5 GB of test files. Windows are opened during the tests: on a computer without a display run
# the script with xvfb-run -a -s "-screen 0 1920x1080x24"; 18 tests of the colors sent to the monitor
# (tester.jl, gamma correction and dithering) fail there, because its windows cannot be read. Disable
# the sleep of the computer for the time of the tests.
#
# Differences from `Pkg.test()`, which stops testing a file at its first problem:
#   - each statement of a test file is run separately; after a failed test or an error the next
#     statement is run
#   - if Julia crashes or hangs, the file is started again without the statement that caused it
#   - problems that may be only a consequence of an earlier error (the statement uses a variable that
#     could not be calculated) are marked
#
# Output, in <folder>/<system>_julia-<version>_<date>/ and in the archive <the same name>.zip:
#   report.md     readable report: system, results of the files, all problems
#   report.toml   the same data, also times of all sections of the tests and versions of the packages
#   logs/         complete output of the installation and of each test file
# The path of the home folder and the names of the user and computer (longer than 3 characters) are
# removed.
#
# The exit code is 0 if there were no problems, otherwise 1.

# in a module: the test files are run in Main, where their names must not collide with the ones used here
module NATests

using Dates
using Random
using TOML
using Test
using p7zip_jll: p7zip

# version of the format of report.toml
const FORMAT = 1
const ROOT = dirname(@__DIR__)
const TESTS = joinpath(ROOT, "test")
const ISSUES = "https://codeberg.org/AdamWysokinski/NeuroAnalyzer.jl/issues"
# the slowest files are started first, so that no slow file is left for the end
const SLOWEST = ["io", "plots", "study", "analyze", "utils", "process"]
# memory required for each process, GB
const MEMORY = 4
# how many times a file is started again after a crash
const RESTARTS = 5
# time for closing the process after its last test, s
const EXIT_LIMIT = 120
# problems saved for one statement (a loop may give thousands of them)
const PROBLEMS_LIMIT = 5
# longest text of a problem and largest log, characters
const TEXT_LIMIT = 6000
const LOG_LIMIT = 5 * 10^6

# ------------------------------------------------------------------------------
# texts
# ------------------------------------------------------------------------------

# removes colors, control characters, overwritten lines of progress bars and private names
function clean(txt::AbstractString)::String
    txt = replace(String(txt), r"\e\[[0-9;?]*[A-Za-z]" => "", "\r\n" => "\n")
    txt = join((last(split(rstrip(l, '\r'), '\r')) for l in split(txt, '\n')), '\n')
    txt = filter(c -> isvalid(c) && (!iscntrl(c) || c in "\n\t"), txt)
    # Windows: the path of the temporary folder may include a short name of the user
    dirs = [ROOT => "<NeuroAnalyzer>", homedir() => "~"]
    Sys.iswindows() && insert!(dirs, 2, tempdir() => "<temp>")
    for (d, x) in dirs
        length(d) > 1 || continue
        txt = replace(
            txt,
            d => x,
            replace(d, "\\" => "\\\\") => x,
            replace(d, "\\" => "/") => x,
        )
    end
    for name in (get(ENV, "USER", ""), get(ENV, "USERNAME", ""), gethostname())
        # short names could be parts of the results
        length(name) > 3 && (txt = replace(txt, Regex("\\b\\Q$name\\E\\b") => "<name>"))
    end
    return txt
end

function shorten(txt::AbstractString, n::Int = TEXT_LIMIT)::String
    length(txt) <= n && return txt
    return first(txt, n ÷ 2) * "\n[…]\n" * last(txt, n ÷ 2)
end

# without the part of the stack trace that belongs to this script
function trace(txt::AbstractString)::String
    lines = split(txt, '\n')
    i = findfirst(contains(r"^\s*\[\d+\] top-level scope"), lines)
    isnothing(i) || (lines = lines[1:min(i + 1, end)])
    return join((shorten(l, 600) for l in lines), '\n')
end

# output of a program; empty: it is not available or failed
function output(c::Cmd)::String
    try
        return strip(read(pipeline(c; stderr = devnull, stdin = devnull), String))
    catch
        return ""
    end
end

# ------------------------------------------------------------------------------
# tests of one file, in a separate process
# ------------------------------------------------------------------------------

# test set that only collects the results
mutable struct Recorder <: Test.AbstractTestSet
    passed::Int
    broken::Int
    problems::Vector{Any}
end
Recorder(::AbstractString; kwargs...) = Recorder(0, 0, [])
Test.record(ts::Recorder, r::Test.Pass) = (ts.passed += 1; r)
Test.record(ts::Recorder, r::Test.Broken) = (ts.broken += 1; r)
Test.record(ts::Recorder, r::Test.Result) = (push!(ts.problems, r); r)
function Test.record(ts::Recorder, r::Recorder)
    ts.passed += r.passed
    ts.broken += r.broken
    append!(ts.problems, r.problems)
    return r
end
function Test.record(ts::Recorder, r::Test.DefaultTestSet)
    ts.passed += r.n_passed
    foreach(x -> Test.record(ts, x), r.results)
    return r
end
function Test.finish(ts::Recorder; kwargs...)
    Test.get_testset_depth() > 0 && Test.record(Test.get_testset(), ts)
    return ts
end

# name of the variable or function in x, x::T, x.y, x[i], x(...), x(...) where T
root_name(x::Symbol) = x
root_name(x::Expr) =
    x.head in (:(::), :., :ref, :call, :where, :curly, :<:) && !isempty(x.args) ?
    root_name(x.args[1]) : nothing
root_name(_) = nothing

# variables and functions set by a statement
targets(_) = Symbol[]
function targets(ex::Expr)::Vector{Symbol}
    h, a = ex.head, ex.args
    names(x) =
        x isa Expr && x.head in (:tuple, :parameters) ?
        reduce(vcat, map(names, x.args); init = Symbol[]) :
        filter(!isnothing, [root_name(x)])
    if h === :(=)
        return Symbol[names(a[1]); targets(a[2])]
    elseif h === :function || h === :macro
        return names(a[1])
    elseif h === :struct
        return names(a[2])
    elseif h in (:const, :global, :toplevel, :block, :if, :macrocall)
        return reduce(vcat, map(targets, a); init = Symbol[])
    elseif h === :call && endswith(string(a[1]), "!")
        # f!(x, ...) changes x
        x = filter(x -> !(x isa Expr && x.head === :parameters), a[2:end])
        return isempty(x) ? Symbol[] : names(x[1])
    elseif endswith(string(h), "=") && !(h in (:(==), :(!=), :(<=), :(>=))) &&
           length(a) == 2
        # x += 1
        return names(a[1])
    end
    return Symbol[]
end

# all names used by a statement
uses!(s::Set{Symbol}, _) = s
uses!(s::Set{Symbol}, x::Symbol) = push!(s, x)
function uses!(s::Set{Symbol}, ex::Expr)
    # names of keyword arguments and variables that are only set are not used
    skip = ex.head === :kw || (ex.head === :(=) && ex.args[1] isa Symbol) ? 1 : 0
    if ex.head === :(=) && ex.args[1] isa Expr && ex.args[1].head === :tuple
        skip = 1
    end
    foreach(x -> uses!(s, x), ex.args[(skip + 1):end])
    return s
end

# statements of a file: (line, expression)
function statements(file::String)
    x = Tuple{Int, Any}[]
    line = 1
    for ex in Meta.parseall(read(file, String); filename = file).args
        ex isa LineNumberNode ? (line = ex.line) : push!(x, (line, ex))
    end
    return x
end

# title of the section: @info "Test: ..."
function title(ex)
    ex isa Expr && ex.head === :macrocall && ex.args[1] === Symbol("@info") ||
        return nothing
    return ex.args[end] isa String ? replace(ex.args[end], r"^Test:\s*" => "") : nothing
end

# `progress`: what was run, one line for the start and one for the end of each statement: after a
# crash the last one shows its cause; `from`: the statements up to this one were tested before the
# crash, they are repeated without saving the results
function run_statements(
    file::String,
    progress::String,
    problems::String,
    from::Int,
    skipped::Vector{Int},
)
    ts = Test.get_testset()
    source = readlines(file)
    all = statements(file)
    # variables that could not be calculated, with the line of the error
    lost = Dict{Symbol, Int}()
    section = ""
    for (i, (line, ex)) in enumerate(all)
        section = something(title(ex), section)
        note(x...) = open(io -> println(io, join(x, '\t')), progress, "a")
        note("start", i, line, length(all), section)
        ts.passed, ts.broken = 0, 0
        empty!(ts.problems)
        # does the statement depend on an earlier error?
        cause = maximum(
            (lost[x] for x in uses!(Set{Symbol}(), ex) if haskey(lost, x));
            init = 0,
        )
        failed = i in skipped
        t = time()
        if !failed
            try
                Core.eval(Main, Expr(:toplevel, LineNumberNode(line, Symbol(file)), ex))
            catch err
                failed = true
                push!(ts.problems, trace(sprint(showerror, err, catch_backtrace())))
            end
        end
        t = time() - t
        for x in targets(ex)
            if failed || cause > 0
                lost[x] = cause > 0 ? cause : line
            else
                delete!(lost, x)
            end
        end
        if i <= from
            note("end", i, 0, 0, 0, 0)
            continue
        end
        next = i < length(all) ? all[i + 1][1] : length(source) + 1
        code = join(source[line:max(line, min(next - 1, line + 19))], '\n')
        for r in Iterators.take(ts.problems, PROBLEMS_LIMIT)
            at =
                r isa String || isnothing(r.source) || String(r.source.file) != file ?
                line : r.source.line
            d = Dict{String, Any}(
                "kind" =>
                    r isa Test.Fail ? "failed test" :
                    r isa Test.Error ? "error in a test" :
                    r isa String ? "error" : "failed test",
                "line" => at,
                "section" => section,
                "code" => clean(rstrip(replace(code, r"(\n\s*(#.*)?)+$" => ""))),
                "text" => shorten(clean(r isa String ? r : trace(sprint(show, r)))),
            )
            cause > 0 && (d["cause"] = cause)
            println("\n>>> PROBLEM, $(basename(file)):$at, $(d["kind"])\n$(d["text"])\n<<<")
            txt = sprint(io -> TOML.print(io, Dict("problem" => [d]); sorted = true))
            open(io -> println(io, txt), problems, "a")
        end
        note("end", i, t, ts.passed, ts.broken, length(ts.problems))
        flush(stdout)
        flush(stderr)
    end
    open(io -> println(io, "done"), progress, "a")
    return nothing
end

function child(args)::Nothing
    file, testfiles, progress, problems, from, skipped, threads = args
    Core.eval(Main, :(using NeuroAnalyzer, Test))
    Core.eval(Main, :(const NA = NeuroAnalyzer))
    Core.eval(Main, :(global testfiles_path = $testfiles))
    # as many BLAS threads as Julia threads: several processes run at the same time
    n = parse(Int, threads)
    Core.eval(Main, :(NeuroAnalyzer.LinearAlgebra.BLAS.set_num_threads($n)))
    k = parse.(Int, split(skipped, ','; keepempty = false))
    @testset Recorder "tests" begin
        run_statements(file, progress, problems, parse(Int, from), k)
    end
    return nothing
end

# can the package be loaded? also details known only after loading it
function probe(file::String)::Nothing
    na = Base.require(Main, :NeuroAnalyzer)
    d = Dict{String, Any}()
    Base.invokelatest() do
        blas = na.LinearAlgebra.BLAS.get_config().loaded_libs
        d["blas"] = join(unique(basename(x.libname) for x in blas), ", ")
        # without OpenGL all tests with plots fail
        try
            GLM = na.GLMakie
            screen = GLM.Screen(; visible = false)
            GLM.GLFW.MakeContextCurrent(GLM.to_native(screen))
            d["opengl"] = join(
                (
                    unsafe_string(GLM.glGetString(x)) for
                    x in (GLM.GL_RENDERER, GLM.GL_VERSION)
                ),
                ", ",
            )
            close(screen)
        catch err
            d["opengl"] = "not available: " * shorten(clean(sprint(showerror, err)), 500)
        end
    end
    open(io -> TOML.print(io, d), file, "w")
    return nothing
end

# ------------------------------------------------------------------------------
# details of the system
# ------------------------------------------------------------------------------

function system_details()::Dict{String, Any}
    d = Dict{String, Any}(
        "julia" => string(VERSION),
        "machine" => Sys.MACHINE,
        "cpu" => strip(Sys.cpu_info()[1].model),
        "cpu_threads" => Sys.CPU_THREADS,
        "memory_gb" => round(Sys.total_memory() / 2^30; digits = 1),
        "free_memory_gb" => round(Sys.free_memory() / 2^30; digits = 1),
        # tests may depend on the decimal separator and the names of the months
        "locale" => join(
            (
                "$k=$(ENV[k])" for
                k in ("LANG", "LC_ALL", "LC_NUMERIC", "LC_TIME") if haskey(ENV, k)
            ),
            ", ",
        ),
        "neuroanalyzer" =>
            string(TOML.parsefile(joinpath(ROOT, "Project.toml"))["version"]),
    )
    # difference from UTC, h
    h = round(Dates.value(now() - now(UTC)) / 3.6e6; digits = 2)
    d["time_zone"] = h < 0 ? "UTC$h" : "UTC+$h"
    if ispath(joinpath(ROOT, ".git"))
        d["commit"] = output(`git -C $ROOT rev-parse --short HEAD`)
        x = split(
            output(`git -C $ROOT status --porcelain --untracked-files=no`),
            '\n';
            keepempty = false,
        )
        d["changed_files"] = length(x)
    end
    if Sys.islinux()
        m = match(
            r"^PRETTY_NAME=\"?(.*?)\"?$"m,
            isfile("/etc/os-release") ? read("/etc/os-release", String) : "",
        )
        d["os"] = isnothing(m) ? "Linux" : String(m[1])
        d["kernel"] = output(`uname -r`)
        d["display"] =
            haskey(ENV, "WAYLAND_DISPLAY") ? "Wayland" :
            haskey(ENV, "DISPLAY") ? "X11" : "none"
        gpus = filter(
            contains(r"VGA|3D controller|Display controller"),
            split(output(`lspci`), '\n'),
        )
        d["gpu"] = join((replace(x, r"^\S+\s+[^:]*:\s*" => "") for x in gpus), ", ")
    elseif Sys.isapple()
        d["os"] = "macOS " * output(`sw_vers -productVersion`)
        txt = output(`system_profiler SPDisplaysDataType`)
        d["gpu"] =
            join((m[1] for m in eachmatch(r"^\s*Chipset Model:\s*(.*?)\s*$"m, txt)), ", ")
    elseif Sys.iswindows()
        ps(x) =
            replace(output(`powershell -NoProfile -NonInteractive -Command $x`), "\r" => "")
        d["os"] = ps(
            "\$o = Get-CimInstance Win32_OperatingSystem; \$o.Caption + ' ' + \$o.Version",
        )
        d["gpu"] = replace(
            ps("Get-CimInstance Win32_VideoController | ForEach-Object { \$_.Name }"),
            "\n" => ", ",
        )
    else
        d["os"] = string(Sys.KERNEL)
    end
    return Dict{String, Any}(k => v isa AbstractString ? clean(v) : v for (k, v) in d)
end

# ------------------------------------------------------------------------------
# main process
# ------------------------------------------------------------------------------

function usage_error(msg::String)
    println(stderr, msg, "\nSee the beginning of ", @__FILE__, " for the options.")
    return exit(2)
end

function options(args)
    opt = Dict{String, String}()
    files = [splitext(f)[1] for f in readdir(TESTS) if endswith(f, ".jl")]
    filter!(!in(("runtests", "testfiles")), files)
    selected = String[]
    for a in args
        m = match(r"^--(jobs|threads|time-limit|testfiles|output)=(.+)$", a)
        if !isnothing(m)
            opt[m[1]] = m[2]
        elseif startswith(a, "-")
            usage_error("Unknown option: $a")
        else
            f = replace(a, r"\.jl$" => "")
            f in files ||
                usage_error("No such test file: $a; available: $(join(files, ", ")).")
            push!(selected, f)
        end
    end
    function number(name, default)
        n = tryparse(Int, get(opt, name, string(default)))
        (isnothing(n) || n < 1) && usage_error("--$name must be an integer ≥ 1.")
        return n
    end
    isempty(selected) || filter!(in(selected), files)
    sort!(files; by = f -> something(findfirst(==(f), SLOWEST), length(SLOWEST) + 1))
    threads = number("threads", min(4, Sys.CPU_THREADS))
    # macOS: the memory used for the cache of files is not included in the free memory
    memory = Sys.isapple() ? Sys.total_memory() / 2 : Sys.free_memory()
    jobs = max(1, min(Sys.CPU_THREADS ÷ threads, floor(Int, memory / 2^30 / MEMORY)))
    testfiles = get(opt, "testfiles", "")
    testfiles == "" || isdir(testfiles) ||
        usage_error("--testfiles: folder $testfiles not found.")
    return (;
        files,
        threads,
        jobs = min(number("jobs", jobs), length(files)),
        limit = 60 * number("time-limit", 20),
        testfiles = testfiles == "" ? "" : abspath(testfiles),
        output = get(opt, "output", ""),
    )
end

# run a program, show its output and save it to a file
function run_shown(cmd::Cmd, log::String)::Bool
    out = Pipe()
    p = run(
        pipeline(ignorestatus(cmd); stdin = devnull, stdout = out, stderr = out);
        wait = false,
    )
    close(out.in)
    open(log, "a") do io
        for l in eachline(out)
            println(l)
            # visible at once also if the output is saved to a file
            flush(stdout)
            println(io, l)
        end
    end
    wait(p)
    return success(p)
end

# temporary environment: NeuroAnalyzer from this folder and all its dependencies, used by the tests
function install(tmp::String, log::String)::Tuple{String, Bool}
    env = mkpath(joinpath(tmp, "environment"))
    project = TOML.parsefile(joinpath(ROOT, "Project.toml"))
    open(
        io -> TOML.print(io, Dict("deps" => project["deps"])),
        joinpath(env, "Project.toml"),
        "w",
    )
    manifest = joinpath(ROOT, "Manifest.toml")
    if isfile(manifest)
        v = tryparse(VersionNumber, get(TOML.parsefile(manifest), "julia_version", ""))
        if !isnothing(v) && (v.major, v.minor) == (VERSION.major, VERSION.minor)
            cp(manifest, joinpath(env, "Manifest.toml"))
        end
    end
    code = """
    using Pkg
    Pkg.develop(; path = $(repr(ROOT)))
    Pkg.instantiate()
    Pkg.precompile()
    Pkg.status(; mode = PKGMODE_MANIFEST)
    """
    ok = run_shown(`$(Base.julia_cmd()) --startup-file=no --project=$env -e $code`, log)
    return env, ok
end

# versions of the installed packages
function packages(env::String)::Dict{String, Any}
    f = joinpath(env, "Manifest.toml")
    isfile(f) || return Dict{String, Any}()
    deps = get(TOML.parsefile(f), "deps", Dict())
    return Dict{String, Any}(
        k => x[1]["version"] for (k, x) in deps if haskey(x[1], "version")
    )
end

# folder with the test files, and the error if they could not be downloaded
function test_files()::Tuple{String, String}
    path, msg = "", ""
    for i = 1:3
        m = Module(:TestFiles)
        try
            Base.include(m, joinpath(TESTS, "testfiles.jl"))
            msg = ""
        catch err
            msg = shorten(clean(sprint(showerror, err)))
            println("The test files could not be downloaded (attempt $i of 3):\n", msg)
        end
        Base.invokelatest() do
            return isdefined(m, :testfiles_path) &&
                   (path = String(getglobal(m, :testfiles_path)))
        end
        msg == "" && break
        i < 3 && sleep(10)
    end
    return path == "" ? mktempdir() : path, msg
end

# load path of the processes with the tests: only the temporary environment, not the ones of the user
search_path(dirs...) = join([dirs...; "@stdlib"], Sys.iswindows() ? ";" : ":")

function start(
    file::String,
    dir::String,
    env::String,
    testfiles::String,
    attempt::Int,
    from::Int,
    skipped::Vector{Int},
    threads::Int,
)
    # own project of the process: settings changed by the tests (`set_verbose()` etc.) are saved
    # there; [extras], not [deps]: NeuroAnalyzer itself is loaded from the environment
    project = mkpath(joinpath(dir, "project_$attempt"))
    uuid = TOML.parsefile(joinpath(ROOT, "Project.toml"))["uuid"]
    write(joinpath(project, "Project.toml"), "[extras]\nNeuroAnalyzer = \"$uuid\"\n")
    args = [
        joinpath(TESTS, "$file.jl"),
        testfiles,
        joinpath(dir, "progress_$attempt"),
        joinpath(dir, "problems.toml"),
        string(from),
        join(skipped, ','),
        string(threads),
    ]
    cmd = `$(Base.julia_cmd()) --startup-file=no --color=no --threads=$threads --project=$project $(@__FILE__) --child $args`
    cmd = addenv(cmd, "JULIA_LOAD_PATH" => search_path(project, env))
    # files written by the tests to the current directory do not get into the repository
    cmd = Cmd(cmd; dir = mkpath(joinpath(dir, "work_$attempt")), ignorestatus = true)
    log = open(joinpath(dir, "log"), "a")
    println(log, "=== $file.jl, start $attempt ===")
    flush(log)
    p = run(pipeline(cmd; stdin = devnull, stdout = log, stderr = log); wait = false)
    close(log)
    return p
end

# complete lines of the file with the progress
function read_progress(f::String)
    isfile(f) || return Vector{SubString{String}}[]
    txt = read(f, String)
    return [
        split(l, '\t') for
        l in split(txt[1:something(findlast('\n', txt), 0)], '\n'; keepempty = false)
    ]
end

# wait for the process; the reason if it did not end by itself
function wait_for(p::Base.Process, progress::String, limit::Int)::String
    n, t = -1, time()
    while process_running(p)
        sleep(0.5)
        x = isfile(progress) ? filesize(progress) : 0
        x == n || ((n, t) = (x, time()))
        time() - t > min(limit, EXIT_LIMIT) || continue
        # after the last test only the process has to be closed
        x = read_progress(progress)
        done = !isempty(x) && x[end][1] == "done"
        if done || time() - t > limit
            # SIGKILL: after SIGTERM a process with GLMakie windows may hang
            kill(p, Base.SIGKILL)
            wait(p)
            return "no response for $(round(Int, time() - t)) s, stopped"
        end
    end
    return ""
end

function test_file(
    file::String,
    tmp::String,
    env::String,
    testfiles::String,
    opt,
    processes,
)::Dict{String, Any}
    dir = mkpath(joinpath(tmp, file))
    skipped, extra = Int[], Dict{String, Any}[]
    from, status = 0, "complete"
    t = time()
    for attempt = 1:(RESTARTS + 1)
        progress = joinpath(dir, "progress_$attempt")
        p = start(file, dir, env, testfiles, attempt, from, skipped, opt.threads)
        processes[file] = (p, progress)
        reason = wait_for(p, progress, opt.limit)
        delete!(processes, file)
        x = read_progress(progress)
        done = !isempty(x) && x[end][1] == "done"
        done && success(p) && break
        if reason == ""
            reason =
                p.termsignal > 0 ? "Julia crashed (signal $(p.termsignal))" :
                "Julia ended (exit code $(p.exitcode))"
        end
        # only of the last start
        lines = readlines(joinpath(dir, "log"))
        lines = lines[something(findlast(startswith("=== $file.jl, start"), lines), 1):end]
        lines = clean(join(last(lines, 60), '\n'))
        d = Dict{String, Any}("kind" => "crash", "line" => 0, "section" => "", "code" => "")
        d["text"] = shorten("$reason\n\nEnd of the log:\n$lines")
        push!(extra, d)
        if done
            d["section"] = "closing Julia after the last test"
            break
        elseif isempty(x)
            d["section"] = "start of the tests"
            status = "not started"
            break
        end
        s = x[findlast(r -> r[1] == "start", x)]
        k = parse(Int, s[2])
        d["line"], d["section"] = parse(Int, s[3]), String(s[5])
        d["code"] = clean(
            strip(
                string(
                    Base.remove_linenums!(statements(joinpath(TESTS, "$file.jl"))[k][2]),
                ),
            ),
        )
        push!(skipped, k)
        from = max(from, k)
        if attempt > RESTARTS
            status = "incomplete (too many crashes), last line: $(s[3])"
        else
            println("$file.jl:$(s[3]): $reason; testing the rest of the file")
        end
    end
    t = time() - t

    # results of all starts; the repeated statements have no results
    sections = Dict{String, Any}[]
    n = Dict("passed" => 0, "broken" => 0, "problems" => length(extra))
    for a = 1:(RESTARTS + 1)
        name, line = "", 0
        for r in read_progress(joinpath(dir, "progress_$a"))
            if r[1] == "start"
                name, line = String(r[5]), parse(Int, r[3])
            elseif r[1] == "end"
                s, passed, broken, problems = parse(Float64, r[3]), parse.(Int, r[4:6])...
                if isempty(sections) || sections[end]["name"] != name
                    push!(
                        sections,
                        Dict(
                            "name" => name,
                            "line" => line,
                            "time" => 0.0,
                            "passed" => 0,
                            "problems" => 0,
                        ),
                    )
                end
                x = sections[end]
                x["time"] = round(x["time"] + s; digits = 3)
                x["passed"] += passed
                x["problems"] += problems
                n["passed"] += passed
                n["broken"] += broken
                n["problems"] += problems
            end
        end
    end
    f = joinpath(dir, "problems.toml")
    saved = isfile(f) ? TOML.tryparsefile(f) : Dict("problem" => [])
    if !(saved isa Dict)
        # interrupted by a crash; the problems are also in the log
        saved = Dict("problem" => [])
        push!(
            extra,
            Dict(
                "kind" => "report",
                "line" => 0,
                "section" => "",
                "code" => "",
                "text" => "The list of problems is damaged, see the log.",
            ),
        )
    end
    problems = sort([saved["problem"]; extra]; by = x -> x["line"])
    return Dict{String, Any}(
        "status" => status,
        "time" => round(t; digits = 1),
        "passed" => n["passed"],
        "broken" => n["broken"],
        # also the ones that were not saved, see PROBLEMS_LIMIT
        "n_problems" => n["problems"],
        "n_consequences" => count(x -> haskey(x, "cause"), problems),
        "problem" => problems,
        "section" => [x for x in sections if x["name"] != ""],
    )
end

cell(x)::String = replace(string(x), "|" => "\\|", "\n" => " ")

# block of code; longer fence than any in the text
function block(io::IO, txt::AbstractString)
    n = maximum((length(m.match) for m in eachmatch(r"`+", txt)); init = 2)
    fence = "`"^max(3, n + 1)
    return println(io, fence, "\n", rstrip(txt), "\n", fence, "\n")
end

function write_report(folder::String, d::Dict{String, Any})::Nothing
    open(io -> TOML.print(io, d; sorted = true), joinpath(folder, "report.toml"), "w")
    open(joinpath(folder, "report.md"), "w") do io
        println(io, "# NeuroAnalyzer tests\n")
        println(io, "| | |\n|:---|:---|")
        println(io, "| date | ", d["date"], " |")
        foreach(
            k -> println(
                io,
                "| ",
                replace(k, "_" => " "),
                " | ",
                cell(d["system"][k]),
                " |",
            ),
            sort(collect(keys(d["system"]))),
        )
        println(
            io,
            "| settings | $(d["jobs"]) files at a time, $(d["threads"]) threads each |\n",
        )
        foreach(
            x -> (println(io, "**$(x["title"])**\n"); block(io, x["text"])),
            d["setup_problem"],
        )

        println(io, "## Results\n")
        println(
            io,
            "| file | passed | problems | possible consequences of earlier ones | time, s | status |",
        )
        println(io, "|:---|---:|---:|---:|---:|:---|")
        files = sort(collect(d["file"]); by = first)
        for (f, r) in files
            println(
                io,
                "| $f.jl | $(r["passed"]) | $(r["n_problems"]) | $(r["n_consequences"]) | $(round(Int, r["time"])) | $(r["status"]) |",
            )
        end
        total(k) = sum(r[k] for (_, r) in files; init = 0)
        println(
            io,
            "| **total** | $(total("passed")) | $(total("n_problems")) | $(total("n_consequences")) | | |\n",
        )
        isempty(d["not_tested"]) || println(
            io,
            "Not tested (interrupted or not finished yet): ",
            join(d["not_tested"], ", "),
            "\n",
        )

        for (f, r) in files
            isempty(r["problem"]) && continue
            println(io, "## $f.jl\n")
            for x in r["problem"]
                println(io, "### $f.jl:$(x["line"]), $(x["kind"])\n")
                x["section"] == "" || println(io, "Section: ", x["section"], "\n")
                haskey(x, "cause") && println(
                    io,
                    "May be a consequence of the problem in line $(x["cause"]).\n",
                )
                x["code"] == "" || block(io, x["code"])
                block(io, x["text"])
            end
            n = r["n_problems"] - length(r["problem"])
            n > 0 && println(io, "Not listed: $n more problems of the same statements.\n")
        end
    end
    return nothing
end

function save_log(from::String, to::String)::Nothing
    isfile(from) || return nothing
    write(to, shorten(clean(read(from, String)), LOG_LIMIT))
    return nothing
end

# archive of the folder with the results; empty: failed
function archive(folder::String)::String
    f = folder * ".zip"
    try
        run(
            pipeline(
                Cmd(`$(p7zip()) a -tzip $f $(basename(folder))`; dir = dirname(folder));
                stdout = devnull,
                stderr = devnull,
            ),
        )
        return f
    catch
        return ""
    end
end

function main(args)::Int
    VERSION >= v"1.11" || usage_error("Julia 1.11 or newer is required.")
    opt = options(args)
    system = system_details()
    out = if opt.output != ""
        abspath(opt.output)
    elseif ispath(joinpath(ROOT, ".git"))
        joinpath(@__DIR__, "neuroanalyzer_tests")
    else
        # not in the folder of a package installed by Pkg: the results would be lost with its update
        joinpath(pwd(), "neuroanalyzer_tests")
    end
    os =
        Sys.islinux() ? "linux" :
        Sys.isapple() ? "macos" :
        Sys.iswindows() ? "windows" : lowercase(string(Sys.KERNEL))
    folder = joinpath(
        out,
        "$(os)-$(Sys.ARCH)_julia-$(VERSION)_$(Dates.format(now(), "yyyymmdd-HHMMSS"))",
    )
    logs = mkpath(joinpath(folder, "logs"))
    d = Dict{String, Any}(
        "format" => FORMAT,
        "date" => Dates.format(now(), "yyyy-mm-dd HH:MM"),
        "system" => system,
        "packages" => Dict{String, Any}(),
        "jobs" => opt.jobs,
        "threads" => opt.threads,
        "file" => Dict{String, Any}(),
        "setup_problem" => Dict{String, Any}[],
        "not_tested" => copy(opt.files),
    )
    setup_problem(title, text) =
        push!(d["setup_problem"], Dict("title" => title, "text" => text))
    println("Results: $folder\n")
    get(system, "display", "") == "none" && println(
        "There is no display: tests with plots will fail. Run the script with xvfb-run.\n",
    )

    tmp = mktempdir()
    # no process is left running when the script is interrupted
    processes = Dict{String, Tuple{Base.Process, String}}()
    stopped = Ref(false)
    atexit() do
        stopped[] = true
        return foreach(((p, _),) -> kill(p, Base.SIGKILL), values(processes))
    end

    println("Installing the packages; the first time it may take more than 10 minutes")
    log = joinpath(tmp, "installation")
    env, ok = install(tmp, log)
    d["packages"] = packages(env)
    details = joinpath(tmp, "details.toml")
    if ok
        cmd = `$(Base.julia_cmd()) --startup-file=no --color=no --project=$env $(@__FILE__) --probe $details`
        ok = run_shown(addenv(cmd, "JULIA_LOAD_PATH" => search_path(env)), log)
    end
    save_log(log, joinpath(logs, "installation.log"))
    if ok
        merge!(system, TOML.parsefile(details))
    else
        txt = join(last(readlines(joinpath(logs, "installation.log")), 100), '\n')
        setup_problem(
            "NeuroAnalyzer could not be installed or loaded, no tests were run",
            shorten(txt),
        )
    end

    if ok
        testfiles = opt.testfiles
        if testfiles == ""
            println("\nPreparing the test files; the first time about 1.5 GB is downloaded")
            testfiles, msg = test_files()
            msg == "" || setup_problem(
                "Not all test files could be downloaded, many tests fail for this reason",
                msg,
            )
        end
        write_report(folder, d)
        println(
            "\nTesting $(length(opt.files)) files, $(opt.jobs) at a time, $(opt.threads) threads each",
        )
        # what is being tested
        timer = Timer(120; interval = 120) do _
            x = map(sort(collect(processes); by = first)) do (f, (_, progress))
                r = filter(r -> r[1] == "start", read_progress(progress))
                return isempty(r) ? f :
                       "$f $(100 * parse(Int, r[end][2]) ÷ parse(Int, r[end][4]))%"
            end
            isempty(x) || println("  running: ", join(x, ", "))
            return flush(stdout)
        end
        asyncmap(opt.files; ntasks = opt.jobs) do file
            stopped[] && return nothing
            r = try
                test_file(file, tmp, env, testfiles, opt, processes)
            catch err
                # an error of this script must not stop the other tests
                txt = shorten(clean(sprint(showerror, err, catch_backtrace())))
                x = Dict{String, Any}(
                    "kind" => "error of the test script",
                    "line" => 0,
                    "section" => "",
                    "code" => "",
                    "text" => txt,
                )
                Dict{String, Any}(
                    "status" => "failed",
                    "time" => 0.0,
                    "passed" => 0,
                    "broken" => 0,
                    "n_problems" => 1,
                    "n_consequences" => 0,
                    "problem" => [x],
                    "section" => [],
                )
            end
            save_log(joinpath(tmp, file, "log"), joinpath(logs, "$file.log"))
            d["file"][file] = r
            filter!(!=(file), d["not_tested"])
            # after each file: nothing is lost if the script is interrupted
            write_report(folder, d)
            n = r["n_problems"]
            println(
                "$file.jl: $(r["passed"]) tests passed, ",
                n == 0 ? "no problems" : "PROBLEMS: $n",
                " ($(round(Int, r["time"])) s)",
            )
            flush(stdout)
            return nothing
        end
        close(timer)
    end
    write_report(folder, d)

    n = sum(r["n_problems"] for r in values(d["file"]); init = length(d["setup_problem"]))
    println(
        "\n",
        n == 0 ? "No problems were found." : "Problems: $n",
        "\nReport: $(joinpath(folder, "report.md"))",
    )
    f = archive(folder)
    if f == ""
        println(
            "The archive could not be created; to share the results send the whole folder.",
        )
    else
        println(
            "Archive with all results: $f\n\nTo share the results send this file or attach it to an issue (issues are public):\n$ISSUES",
        )
    end
    return n == 0 ? 0 : 1
end

end # module

if !isempty(ARGS) && ARGS[1] == "--child"
    NATests.child(ARGS[2:end])
elseif !isempty(ARGS) && ARGS[1] == "--probe"
    NATests.probe(ARGS[2])
else
    exit(NATests.main(ARGS))
end
