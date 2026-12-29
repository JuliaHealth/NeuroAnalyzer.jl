# value of f() and the messages it shows
function shown(f::Function)
    file = tempname()
    value = open(io -> redirect_stdout(f, io), file, "w")
    return value, read(file, String)
end

# the messages are shown also if they are turned off in the preferences
NA.verbose = true

# old names, until version 0.30 (this file is deleted with src/deprecated/until_0.30.jl)
if NA._VER < v"0.30-"
    eeg = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
    e1 = crop(eeg; seg = (0, 10))
    e2 = crop(eeg; seg = (20, 30))

    @info "Test: add_label(), append_epoch(), join_epoch()"
    clabels = "x" .* labels(e1)
    for (f_old, f_new, args, kwargs) in (
        (add_label, add_labels, (), (; clabels)),
        (append_epoch, append_epochs, (e2, e2), (;)),
        (join_epoch, join_epochs, (e2,), (;)),
    )
        e_new = f_new(e1, args...; kwargs...)
        e_old, msg = shown(() -> f_old(e1, args...; kwargs...))
        @test e_old.data == e_new.data && labels(e_old) == labels(e_new)
        @test e_old.markers == e_new.markers && e_old.history == e_new.history
        @test occursin("$f_old() is deprecated, please use $f_new()", msg)
        # in-place
        f_old!, f_new! = getfield.(Ref(NA), Symbol.((f_old, f_new), "!"))
        e_old = deepcopy(e1)
        r, msg = shown(() -> f_old!(e_old, args...; kwargs...))
        @test isnothing(r) && e_old.data == e_new.data && labels(e_old) == labels(e_new)
        @test occursin("$f_old!() is deprecated, please use $f_new!()", msg)
    end

    @info "Test: view_marker()"
    add_marker!(e1; start = 1, value = "a")
    _, msg_new = shown(() -> view_markers(e1))
    r, msg = shown(() -> view_marker(e1))
    @test isnothing(r) && endswith(msg, msg_new) && !isempty(msg_new)
    @test occursin("please use view_markers()", msg)
else
    @test !isdefined(NA, :join_epoch)
end
