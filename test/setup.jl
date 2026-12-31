const load_preference = NA.Preferences.load_preference

# capture what f() prints to stdout
function capture_out(f)
    mktemp() do path, io
        redirect_stdout(io) do
            return f()
        end
        flush(io)
        return read(path, String)
    end
end

@info "Test: messages"
v0, c0 = NA.verbose, NA.colors
NA.verbose = true
NA.colors = false
@test capture_out(() -> NA._info("abc")) == "[ Info: abc\n"
@test capture_out(() -> NA._warn("abc")) == "[ Warning: abc\n"
@test capture_out(() -> NA._error("abc")) == "[ Error: abc\n"
@test capture_out(() -> NA._deprecated("f")) ==
      "[ Warning: Function f() is deprecated.\n"
@test capture_out(() -> NA._deprecated("f", "g")) ==
      "[ Warning: Function f() is deprecated, please use g() instead.\n"
@test occursin("Work In Progress", capture_out(() -> NA._wip()))
@test capture_out(() -> NA._msg("X", :red, "y")) ==
      "[ X: y\n"
NA.colors = true
@test occursin("abc", capture_out(() -> NA._info("abc")))
# verbose = false: nothing is printed
NA.verbose = false
@test capture_out(() -> NA._info("abc")) == ""
NA.verbose, NA.colors = v0, c0
# logging on/off
NA._log_off()
@test NA.Logging.min_enabled_level(NA.Logging.current_logger()) >
      NA.Logging.Warn ||
      (@test_logs @warn("hidden"); true)
NA._log_on()

@info "Test: version() / info()"
@test version() ==
      "$(NA._VER.major).$(NA._VER.minor).$(NA._VER.patch)"
out = capture_out(info)
@test occursin("NeuroAnalyzer: $(NA._VER)", out)
@test occursin("Imported packages:", out)
@test occursin("DSP", out)
@test occursin("OS: $(NA._sys_os())", out)
@test occursin("CPU: $(NA._sys_cpu())", out)
@test occursin("GPU: $(NA._sys_gpu())", out)
@test occursin(string(Sys.ARCH), NA._sys_os())
@test NA._sys_read("/no/such/file") == ""
@test NA._sys_output(`no_such_program`) == ""
@test NA._sys_gpus_linux("/no/such/folder") == String[]
pci_ids = """
# comment
1002  Advanced Micro Devices, Inc. [AMD/ATI]
\t1636  Renoir [Radeon Vega Series / Radeon Vega Mobile Series]
\t7489  Navi 33 [Radeon Pro W7500]
\t\t1002 0e0d  Subsystem
10de  NVIDIA Corporation
\t2504  GA106 [GeForce RTX 3060 Lite Hash Rate]
1af4  Red Hat, Inc.
\t1050  Virtio 1.0 GPU
C 03  Display controller
\t7489  not a device
"""
pci_names(ids) = NA._pci_names(IOBuffer(pci_ids), ids)
@test pci_names(["1002:7489", "10de:2504"]) == Dict(
    "1002:7489" => "AMD Radeon Pro W7500 (Navi 33)",
    "10de:2504" => "NVIDIA GeForce RTX 3060 Lite Hash Rate (GA106)",
)
@test pci_names(["1af4:1050"]) == Dict("1af4:1050" => "Red Hat, Inc. Virtio 1.0 GPU")
@test isempty(pci_names(["1002:ffff", "8086:0001"]))
# the texts of macOS and Windows are the same on all systems
@test NA._sys_os_apple(
    "<key>ProductName</key>\n\t<string>macOS</string>\n\t<key>ProductVersion</key>\n\t<string>15.2</string>",
) == "macOS 15.2"
@test NA._sys_os_apple("") == "macOS"
@test startswith(NA._sys_os_windows(v"10.0.26100"), "Windows 11 (build 26100")
@test startswith(NA._sys_os_windows(v"10.0.19045"), "Windows 10 (build 19045")
@test NA._sys_gpus_apple(
    "Graphics/Displays:\n\n    Intel UHD Graphics 630:\n\n      Chipset Model: Intel UHD Graphics 630\n      Type: GPU\n\n      Chipset Model: AMD Radeon Pro 5300M\n",
) == ["Intel UHD Graphics 630", "AMD Radeon Pro 5300M"]
@test NA._sys_gpus_windows(
    "\r\nHKEY_LOCAL_MACHINE\\SYSTEM\\0000\r\n    DriverDesc    REG_SZ    NVIDIA GeForce RTX 3060\r\n\r\nHKEY_LOCAL_MACHINE\\SYSTEM\\0001\r\n    DriverDesc    REG_SZ    NVIDIA GeForce RTX 3060\r\n\r\nHKEY_LOCAL_MACHINE\\SYSTEM\\0002\r\n    DriverDesc    REG_SZ    Intel(R) UHD Graphics 770\r\n\r\nEnd of search: 3 match(es) found.\r\n",
) == ["NVIDIA GeForce RTX 3060", "Intel(R) UHD Graphics 770"]
@test isempty(NA._sys_gpus_windows(""))
@test occursin("Threads:", capture_out(NA._print_settings))
@test capture_out(NA._print_thread_warnings) isa String
# all dependencies are listed, also those whose names are not imported
let s = capture_out(NA._print_package_versions)
    @test all(occursin(Regex(" $p \\d+\\.\\d+"), s) for p in ("CSV", "FFTW", "HDF5", "libportaudio_jll"))
end

@info "Test: set_prefs()"
# settings are stored as preferences: set and restore
pb0, vb0, eb0, cl0 = NA.progress_bar,
NA.verbose,
NA.exclude_bad_channels,
NA.colors
set_prefs(; progress_bar = !pb0)
@test NA.progress_bar == !pb0
@test load_preference(NA, "progress_bar") == !pb0
set_prefs(; verbose = !vb0)
@test NA.verbose == !vb0
set_prefs(; exclude_bad_channels = !eb0)
@test NA.exclude_bad_channels == !eb0
set_prefs(; colors = !cl0)
@test NA.colors == !cl0
@test load_preference(NA, "colors") == !cl0
set_prefs(; progress_bar = pb0, verbose = vb0, exclude_bad_channels = eb0, colors = cl0)
@test (
    NA.progress_bar,
    NA.verbose,
    NA.exclude_bad_channels,
    NA.colors,
) == (pb0, vb0, eb0, cl0)
@test load_preference(NA, "verbose") == vb0
# the other preferences are not changed
let es0 = NA.exclude_bad_segments
    set_prefs(; exclude_bad_segments = !es0)
    @test NA.exclude_bad_segments == load_preference(NA, "exclude_bad_segments") == !es0
    @test (NA.progress_bar, NA.verbose, NA.exclude_bad_channels, NA.colors) ==
          (pb0, vb0, eb0, cl0)
    set_prefs(; exclude_bad_segments = es0)
    set_prefs()
    @test NA.exclude_bad_segments == es0
end

@info "Test: with_prefs()"
let prefs() = (
        NA._progress_bar(), NA._verbose(), NA._exclude_bad_channels(),
        NA._exclude_bad_segments(), NA._colors(),
    ), session() = (
        NA.progress_bar, NA.verbose, NA.exclude_bad_channels, NA.exclude_bad_segments,
        NA.colors,
    ), p0 = session()
    @test prefs() == p0
    # each preference, only in the function; the session is not changed
    names = (:progress_bar, :verbose, :exclude_bad_channels, :exclude_bad_segments, :colors)
    for (i, n) in enumerate(names)
        p = with_prefs(() -> (prefs(), session()); (n => !p0[i],)...)
        @test p == (Tuple(j == i ? !p0[j] : p0[j] for j = 1:5), p0)
    end
    @test prefs() == session() == p0
    # returned value, no arguments, nested calls, errors
    @test with_prefs(() -> 5) == 5 && with_prefs(prefs) == p0
    r = with_prefs(; verbose = false, colors = false) do
        a = with_prefs(() -> (NA._verbose(), NA._colors()); verbose = true)
        return a, NA._verbose()
    end
    @test r == ((true, false), false)
    @test_throws ErrorException with_prefs(() -> error("x"); verbose = !p0[2])
    @test prefs() == p0
    # priority over the value of the session, which can be changed meanwhile
    v = NA.verbose
    r = with_prefs(; verbose = false) do
        NA.verbose = true
        return NA._verbose()
    end
    @test r == false && NA._verbose() == true
    NA.verbose = v
    # used in the threads and tasks started by the function
    r = with_prefs(; progress_bar = !p0[1]) do
        x = zeros(Bool, 100)
        Threads.@threads for i = 1:100
            x[i] = NA._progress_bar()
        end
        return x, fetch(Threads.@spawn NA._progress_bar())
    end
    @test all(==(!p0[1]), r[1]) && r[2] == !p0[1]
    # tasks running at the same time do not affect each other (each waits until all have started)
    n = 8
    started = Threads.Atomic{Int64}(0)
    tasks = map(1:n) do i
        Threads.@spawn with_prefs(; verbose = isodd(i)) do
            Threads.atomic_add!(started, 1)
            timedwait(() -> started[] == n, 60; pollint = 0.001)
            return NA._verbose()
        end
    end
    @test fetch.(tasks) == isodd.(1:n)
    @test prefs() == p0
    # messages and the defaults of the functions
    msg(f) = capture_out(() -> f(() -> NA._info("abc")))
    @test msg(f -> with_prefs(f; verbose = false)) == msg(NA._silent) == ""
    @test msg(f -> with_prefs(f; verbose = true, colors = false)) == "[ Info: abc\n"
    r = with_prefs(() -> capture_out(NA._print_settings); exclude_bad_channels = true)
    @test occursin("Exclude bad channels: true", r)
    o = create_object(; data_type = "eeg")
    create_data!(o; data = randn(3, 1000, 1), fs = 100, type = "eeg")
    o.header.recording[:bad_channel][2] = true
    f() = size(band_power(o; ch = "eeg", flim = (8, 13)), 1)
    @test with_prefs(f; exclude_bad_channels = true) == 2
    @test with_prefs(f; exclude_bad_channels = false) == 3
    # types: the preferences are read in many functions
    @test all(g -> (@inferred(g()); true), (
        NA._progress_bar, NA._verbose, NA._exclude_bad_channels, NA._exclude_bad_segments,
        NA._colors,
    ))
end

@info "Test: plugins"
# git messages and the "method overwritten" warnings of repeated plugin reloads are expected: silenced
quiet(f) = redirect_stdio(f; stdout = devnull, stderr = devnull)
# a temporary plugins folder (the user's plugins are not touched)
pp0 = NA.plugins_path
tmp = mktempdir()
NA.plugins_path = tmp
mkpath(joinpath(tmp, "naplugin", "src"))
write(joinpath(tmp, "naplugin", "src", "naplugin.jl"), "test_plugin_fn() = 42\n")
NA.plugins_reload()
@test NA.test_plugin_fn() == 42
@test occursin("1. naplugin", capture_out(plugins_list))
# install from a .tar.gz archive
arch = joinpath(mktempdir(), "naplugin2.tar.gz")
src2 = mktempdir()
mkpath(joinpath(src2, "naplugin2", "src"))
write(joinpath(src2, "naplugin2", "src", "naplugin2.jl"), "test_plugin_fn2() = 43\n")
run(Cmd(`tar -czf $arch naplugin2`; dir = src2))
quiet(() -> plugins_install(arch))
@test isdir(joinpath(tmp, "naplugin2"))
@test NA.test_plugin_fn2() == 43
# installed again: the existing files are overwritten
write(joinpath(tmp, "naplugin2", "src", "naplugin2.jl"), "test_plugin_fn2() = 0\n")
quiet(() -> plugins_install(arch))
@test NA.test_plugin_fn2() == 43
@test_throws ArgumentError NA._install_from_archive(
    joinpath(tmp, "naplugin2.rar"),
)
write(joinpath(tmp, "x.rar"), "x")
@test_throws ArgumentError NA._install_from_archive(joinpath(tmp, "x.rar"))
# install from a git repository (a local one: no network)
repo = joinpath(mktempdir(), "naplugin3")
mkpath(joinpath(repo, "src"))
write(joinpath(repo, "src", "naplugin3.jl"), "test_plugin_fn3() = 44\n")
run(`$(NA.git()) -C $repo init -q`)
run(`$(NA.git()) -C $repo -c user.name=t -c user.email=t@t add .`)
run(`$(NA.git()) -C $repo -c user.name=t -c user.email=t@t commit -qm init`)
quiet(() -> NA._install_from_remote(repo))
@test isfile(joinpath(tmp, "naplugin3", "src", "naplugin3.jl"))
@test_throws ErrorException quiet(
    () -> NA._install_from_remote(joinpath(tmp, "no_such_repo")),
)
# a git plugin is updated (git pull)
@test quiet(() -> NA._update_plugin(joinpath(tmp, "naplugin3"))) === nothing
# update: plugins that are not git repositories are skipped
@test quiet(plugins_update) === nothing
@test quiet(() -> NA._update_plugin(joinpath(tmp, "naplugin"))) === nothing
@test_throws ArgumentError plugins_update("no_such_plugin")
# remove
quiet(() -> plugins_remove("naplugin2"))
@test !isdir(joinpath(tmp, "naplugin2"))
@test_throws ArgumentError plugins_remove("no_such_plugin")
NA.plugins_path = joinpath(tmp, "no_such_folder")
@test_throws ArgumentError plugins_list()
@test_throws ArgumentError plugins_reload()
# the bundled test plugin (plugins/test_plugin): self-test on a synthetic 10 Hz sine
NA.plugins_path = joinpath(@__DIR__, "..", "plugins")
quiet(NA.plugins_reload)
@test NA.test_plugin()
@test NA._test_plugin_zcr([1.0, -1.0, 1.0, -1.0]; fs = 4) == 3.0
@test_throws ArgumentError NA._test_plugin_zcr([1.0]; fs = 10)
@test_throws ArgumentError NA._test_plugin_zcr([1.0, -1.0]; fs = 0)
NA.plugins_path = pp0
rm(tmp; recursive = true)

@info "Test: BLAS threads"
let B = NA.BLAS, n0 = NA.BLAS.get_num_threads(),
    vars = ("OPENBLAS_NUM_THREADS", "GOTO_NUM_THREADS", "OMP_NUM_THREADS")
    # at most 8; a lower number is kept
    withenv((v => nothing for v in vars)...) do
        for (n, m) in ((9, 8), (8, 8), (2, 2))
            B.set_num_threads(n)
            NA._blas_init()
            @test B.get_num_threads() == m
        end
    end
    # set by the user
    withenv("OPENBLAS_NUM_THREADS" => "9") do
        B.set_num_threads(9)
        NA._blas_init()
        @test B.get_num_threads() == 9
    end
    # one BLAS thread in threaded loops, restored afterwards, also after an error and by nested calls
    B.set_num_threads(3)
    m = Threads.nthreads() == 1 ? 3 : 1
    @test NA._blas_serial(B.get_num_threads) == m
    @test NA._blas_serial(() -> (NA._blas_serial(() -> 0); B.get_num_threads())) == m
    @test_throws ErrorException NA._blas_serial(() -> error("x"))
    @test B.get_num_threads() == 3
    # overlapping calls: the first one ends while the second one is running
    a_in, a_out, b_in, b_out = (Channel{Nothing}(1) for _ = 1:4)
    a = Threads.@spawn NA._blas_serial(() -> (put!(a_in, nothing); take!(a_out)))
    take!(a_in)
    b = Threads.@spawn NA._blas_serial(() -> (put!(b_in, nothing); take!(b_out)))
    take!(b_in)
    put!(a_out, nothing)
    wait(a)
    @test B.get_num_threads() == m
    put!(b_out, nothing)
    wait(b)
    @test B.get_num_threads() == 3
    B.set_num_threads(n0)
end

true
