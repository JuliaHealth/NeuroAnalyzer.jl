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

    @info "Test: erp_peaks(), erp_gfp(), erp_gfp_norm()"
    a = average_epochs(epoch(e1; ep_len = 2))
    for (f_old, f_new, x, kwargs) in (
        (erp_peaks, avg_peaks, a, (;)),
        (erp_gfp, avg_gfp, a, (; ch = "eeg")),
        (erp_gfp_norm, avg_gfp_norm, a.data[:, :, 1], (;)),
    )
        r, msg = shown(() -> f_old(x; kwargs...))
        @test r == f_new(x; kwargs...)
        @test occursin("$f_old() is deprecated, please use $f_new()", msg)
    end

    @info "Test: amp_at(), avgamp_at(), maxamp_at(), minamp_at(), erp_auc()"
    for (f_old, col, t) in (
        (amp_at, :mean, 0.5), (avgamp_at, :mean, (0.2, 1)), (maxamp_at, :max, (0.2, 1)),
        (minamp_at, :min, (0.2, 1)),
    )
        for obj in (a, e1)
            r, msg = shown(() -> f_old(obj; t))
            m = avg_measures(obj; ep = :all, t, exclude_bad_channels = false)
            @test r ≈ reshape(m[!, col], nchannels(obj), nepochs(obj))
            @test occursin("$f_old() is deprecated, please use avg_measures()", msg)
        end
    end
    m = avg_measures(a; ch = "eeg", t = (0, 1))
    for (type, col) in ((:all, :auc), (:pos, :auc_pos), (:neg, :auc_neg))
        r, msg = shown(() -> erp_auc(a; ch = "eeg", seg = (0, 1), type))
        @test r ≈ m[!, col]
        @test occursin("erp_auc() is deprecated, please use avg_measures()", msg)
    end
    @test_throws ArgumentError amp_at(a; t = 9)
    @test_throws ArgumentError avgamp_at(a; t = (0, 9))
    @test_throws "at least 2 samples" erp_auc(a; ch = "eeg", seg = (0, 0.0001))
    @test_throws ArgumentError erp_auc(epoch(e1; ep_len = 2); ch = "eeg")

    @info "Test: plot_erp(), plot_erp_stack(), plot_erp_topo()"
    fig, msg = shown(() -> plot_erp(a; ch = "Fp1", gui = false))
    @test !isnothing(fig) && occursin("please use plot_avg()", msg)
    for (f_old, f_new) in (
        (plot_erp_stack, plot_avg_stack), (plot_erp_topo, plot_avg_topo),
        (plot_study_erp, plot_study_avg), (study_erp, study_avg),
        (study_average, study_averages), (plot_mep_stack, plot_avg_stack),
    )
        _, msg = shown(() -> try
            f_old()
        catch e
            e isa MethodError && e.f === f_new
        end)
        @test occursin("$f_old() is deprecated, please use $f_new()", msg)
    end

    @info "Test: mep_peaks(), plot_mep()"
    mep = average_epochs(import_duomag(joinpath(testfiles_path, "mep", "mep-duomag.m")))
    r, msg = shown(() -> mep_peaks(mep))
    m = avg_measures(mep; t = (mep.epoch_time[1775], mep.epoch_time[end]))
    @test mep.epoch_time[r] == [m.t_max m.t_min]
    @test occursin("mep_peaks() is deprecated, please use avg_measures()", msg)
    @test_throws ArgumentError mep_peaks(a)
    fig, msg = shown(() -> plot_mep(mep; ch = "MEP"))
    @test !isnothing(fig) && occursin("please use plot_avg()", msg)
else
    @test !isdefined(NA, :join_epoch)
end
