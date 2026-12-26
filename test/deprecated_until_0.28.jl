using GLMakie

# value of f() and the messages it shows
function shown(f::Function)
    file = tempname()
    value = open(io -> redirect_stdout(f, io), file, "w")
    return value, read(file, String)
end

# the messages are shown also if they are turned off in the preferences
NA.verbose = true

# old names, until version 0.28 (this file is deleted with src/deprecated/until_0.28.jl)
if NA._VER < v"0.28-"
    @info "Test: reorder_channel()"
    eeg = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
    order = ["Cz", "Fp1"]
    e_new = reorder_channels(eeg; order = order, keep_rest = false)
    e_old, msg = shown(() -> reorder_channel(eeg; order = order, keep_rest = false))
    @test e_old.data == e_new.data && labels(e_old) == labels(e_new)
    @test occursin("reorder_channel() is deprecated, please use reorder_channels()", msg)
    e_old = deepcopy(eeg)
    r, msg = shown(() -> reorder_channel!(e_old; order = order, keep_rest = false))
    @test isnothing(r) && e_old.data == e_new.data
    @test occursin("please use reorder_channels!()", msg)

    @info "Test: plot_dipole2d(), plot_dipole3d()"
    d = NA.DIPOLE((0, 0, 0.5), (1, 0, 0))
    p, msg = shown(() -> plot_dipole2d(d; t = 1))
    @test p isa GLMakie.Figure && occursin("please use plot_dipole()", msg)
    p, msg = shown(() -> plot_dipole3d(d; t = 1, project = false))
    @test p isa GLMakie.Figure && occursin("please use plot_dipole()", msg)

    @info "Test: iftt(), itpt(), iedar()"
    # arguments are passed to the new functions, which check them before the test window is opened
    _, msg = shown(() -> @test_throws ArgumentError iftt(; duration = 0))
    @test occursin("please use ftt()", msg)
    _, msg = shown(() -> @test_throws ArgumentError itpt(; duration = 0))
    @test occursin("please use tpt()", msg)
    _, msg = shown(() -> @test_throws ArgumentError iedar(; duration = 0))
    @test occursin("please use eda()", msg)
else
    @test !isdefined(NA, :reorder_channel)
end
