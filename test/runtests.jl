# Runs the test files in parallel, each in its own Julia process.
#
# Run all tests: `Pkg.test()`, only some files: `Pkg.test(; test_args = ["io", "nwb"])`, or without
# Pkg: `julia --project test/runtests.jl io nwb`
#
# Environment variables:
# - NA_TEST_JOBS: number of files tested at the same time (default: limited by the number of CPU
#   threads and by the free memory)
# - NA_TEST_THREADS: number of Julia and BLAS threads of each process (default: 4)
#
# All *.jl files of this directory are tested, except for this one and testfiles.jl. The output of
# each file is saved to a log, which is shown (its end) only if the tests failed; in each file the
# tests stop at the first failure, the other files are not affected.

using NeuroAnalyzer # precompiled here, before the processes are started
using Test

include("testfiles.jl")

# the slowest files are started first, so that no slow file is left for the end
const RT_SLOWEST = ["io", "plots", "study", "analyze", "utils", "process"]
# free memory required for each process (GB); measured: 2.6 on average, up to 6 in a single process
const RT_MEMORY = 4

function rt_setting(name::String, default::Int)
    n = tryparse(Int, get(ENV, name, string(default)))
    (isnothing(n) || n < 1) && throw(ArgumentError("$name must be an integer ≥ 1."))
    return n
end

function rt_files(selected::Vector{String})
    files = [splitext(f)[1] for f in readdir(@__DIR__) if endswith(f, ".jl")]
    filter!(!in(("runtests", "testfiles")), files)
    selected = [replace(f, r"\.jl$" => "") for f in selected]
    unknown = setdiff(selected, files)
    isempty(unknown) || throw(
        ArgumentError(
            "No such test files: $(join(unknown, ", ")); available: $(join(files, ", ")).",
        ),
    )
    isempty(selected) || filter!(in(selected), files)
    return sort(
        files;
        by = f -> something(findfirst(==(f), RT_SLOWEST), length(RT_SLOWEST) + 1),
    )
end

# start one test file and wait for it
function rt_run(
    file::String;
    dir::String,
    threads::Int,
    processes::Dict{String, Base.Process},
)
    # own project of the process, before the project of the tests: settings changed by the tests
    # (`set_verbose()` etc.) are saved there, not in the preferences read by the other processes;
    # [extras], not [deps]: NeuroAnalyzer itself is loaded from the project of the tests
    project = mkpath(joinpath(dir, file, "project"))
    write(
        joinpath(project, "Project.toml"),
        "[extras]\nNeuroAnalyzer = \"$(Base.PkgId(NeuroAnalyzer).uuid)\"\n",
    )
    load_path = join([project; Base.load_path()], Sys.iswindows() ? ";" : ":")
    # as many BLAS threads as Julia threads: several processes run at the same time
    # the test files do not have to load NeuroAnalyzer and Test, nor define NA
    code = """
    using NeuroAnalyzer, Test
    const NA = NeuroAnalyzer
    NeuroAnalyzer.LinearAlgebra.BLAS.set_num_threads($threads)
    # windows of the interactive plots are not shown
    NeuroAnalyzer.GLMakie.activate!(; visible = false)
    global testfiles_path = $(repr(testfiles_path))
    @testset $(repr(file * ".jl")) failfast=true begin
        include($(repr(joinpath(@__DIR__, file * ".jl"))))
    end
    """
    cmd = `$(Base.julia_cmd()) --startup-file=no --threads=$threads --project=$project -e $code`
    cmd = addenv(cmd, "JULIA_LOAD_PATH" => load_path)
    # files written by the tests to the current directory do not get into the repository
    cmd = Cmd(cmd; dir = mkpath(joinpath(dir, file, "work")), ignorestatus = true)
    log = joinpath(dir, "$file.log")
    @info "Running $file.jl tests"
    t = time()
    processes[file] =
        run(pipeline(cmd; stdin = devnull, stdout = log, stderr = log); wait = false)
    wait(processes[file])
    ok = success(processes[file])
    delete!(processes, file)
    s = round(Int, time() - t)
    if ok
        @info "$file.jl: passed ($s s)"
    else
        @error "$file.jl: FAILED ($s s)"
        println(stderr, join(last(readlines(log), 100), "\n"))
    end
    return ok
end

function rt_main()
    files = rt_files(ARGS)
    threads = rt_setting("NA_TEST_THREADS", 4)
    jobs = min(Sys.CPU_THREADS ÷ threads, floor(Int, Sys.free_memory() / 2^30 / RT_MEMORY))
    jobs = min(rt_setting("NA_TEST_JOBS", max(1, jobs)), length(files))
    dir = mktempdir(; cleanup = false)
    processes = Dict{String, Base.Process}()
    # no process is left running when the tests are interrupted (SIGKILL: after SIGTERM a process with
    # GLMakie windows may hang) and no other one is started
    stopped = Ref(false)
    atexit() do
        stopped[] = true
        return foreach(p -> kill(p, Base.SIGKILL), values(processes))
    end
    @info "Testing $(length(files)) files, $jobs at a time, $threads threads each"
    # the files are tested inside the test set, so that its time is the total time of the tests
    @testset "NeuroAnalyzer.jl" begin
        passed = asyncmap(files; ntasks = jobs) do file
            return !stopped[] && rt_run(file; dir, threads, processes)
        end
        all(passed) ? rm(dir; recursive = true) : @info "Logs of the tests: $dir"
        @testset "$file.jl" for (file, ok) in zip(files, passed)
            @test ok
        end
    end
end

rt_main()
