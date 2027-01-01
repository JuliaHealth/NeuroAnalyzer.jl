using DataFrames
using Random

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

    @info "Test: append_epoch(), join_epoch()"
    for (f_old, f_new, args, kwargs) in (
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

    @info "Test: functions replaced by a method argument"
    let
        x, m = [1.0, 2.0, 4.0, 9.0], [1.0 2.0 4.0; 3.0 5.0 9.0]
        for f in NA._NORMALIZE_METHODS
            f === :none && continue
            f_old = getfield(NA, Symbol(:normalize_, f))
            y, msg = shown(() -> f_old(x))
            @test y == normalize(x, f)
            @test occursin("normalize_$f() is deprecated", msg)
            @test occursin("please use normalize(s, :$f)", msg)
            @test shown(() -> f_old(m; bych = true))[1] == normalize(m, f; bych = true)
        end
        @test shown(() -> normalize_minmax(x, 5))[1] == normalize(x, :minmax; n = 5)
        x = randn(Random.Xoshiro(1), 1024)
        for (f, kwargs) in
            ((:mean, (; window = 4)), (:var, (; window = 4)), (:hilbert, (;)))
            f_old = getfield(NA, Symbol(:stationarity_, f))
            y, msg = shown(() -> f_old(x; kwargs...))
            @test y == stationarity(x; method = f, kwargs...)
            @test occursin("please use stationarity(s; method = :$f)", msg)
        end
        for (f_old, f) in ((mwpsd, :mw), (ghpsd, :gh))
            y, msg = shown(() -> f_old(x; fs = 256))
            @test y.p == psd(x; fs = 256, method = f).p
            @test occursin("please use psd(s; fs = fs, method = :$f)", msg)
        end
        for f in
            ("ced", "locs", "csd", "elc", "tsv", "sfp", "geo", "mat", "txt", "dat", "asc")
            file = joinpath(testfiles_path, "locs", "locs.$f")
            y, msg = shown(() -> getfield(NA, Symbol(:import_locs_, f))(file))
            @test y == import_locs(file)
            @test occursin("import_locs_$f() is deprecated, please use import_locs()", msg)
        end
    end

    @info "Test: add_markers(), delete_pair(), trim(; keep), locs_details(), view_note()"
    let
        mrk = DataFrame(
            :type => "stim", :start => [1.0, 2.0], :length => 0.0, :value => ["a", "b"],
            :channel => [String[], String[]],
        )
        e_m = add_marker(e1, mrk[2:2, :])
        for (merge, new) in ((false, "; replace = true"), (true, ""))
            y, msg = shown(() -> add_markers(e_m; markers = mrk, merge))
            @test y.markers == add_marker(e_m, mrk; replace = !merge).markers
            @test occursin("please use add_marker(obj, markers$new) instead", msg)
            y = deepcopy(e_m)
            @test isnothing(shown(() -> add_markers!(y; markers = mrk, merge))[1])
            @test y.markers == add_marker(e_m, mrk; replace = !merge).markers
        end
        n = import_nirs(joinpath(testfiles_path, "nirs", "fnirs-test-nirs.nirs"))
        n_new = delete_channel(n; pair = "S1_D2")
        y, msg = shown(() -> delete_pair(n; pair = "S1_D2"))
        @test labels(y) == labels(n_new) && y.history == n_new.history
        @test occursin("please use delete_channel(obj; pair = pair) instead", msg)
        @test isnothing(shown(() -> delete_pair!(n; pair = "S1_D2"))[1])
        @test labels(n) == labels(n_new)
        y, msg = shown(() -> trim(e1; seg = (1, 2), keep = true))
        @test y.data == crop(e1; seg = (1, 2)).data && occursin("please use crop(", msg)
        e_l = load_locs(
            e1;
            file_name = joinpath(testfiles_path, "locs", "standard-10-20-cap19-elmiko.ced"),
        )
        y, msg = shown(() -> locs_details(e_l; ch = "Fp1", out = false))
        l = info(e_l, :locs; ch = "Fp1", df = true)
        @test y.label == "Fp1" &&
              (y.x, y.theta_pl, y.phi_sph) ==
              (l.loc_x[1], l.loc_theta[1], l.loc_phi_sph[1])
        @test occursin("please use info(obj, :locs; ch = ch) instead", msg)
        y, msg = shown(() -> view_note(edit(e1, :header; note = "a")))
        @test y == "a" && occursin("please use obj.header.notes instead", msg)
    end

    @info "Test: reference_*(), *interpolate_channel(), denoise_*(), filter_*()"
    let
        e = epoch(
            load_locs(
                e1;
                file_name = joinpath(
                    testfiles_path, "locs", "standard-10-20-cap19-elmiko.ced",
                ),
            );
            ep_len = 2,
        )
        for (f, f_old, method, kw) in (
            (:reference, :reference_avg, :avg, (;)),
            (:reference, :reference_ce, :ce, (; ch = "Cz")),
            (:reference, :reference_a, :a, (; type = :i)),
            (:reference, :reference_plap, :plap, (; nn = 3)),
            (:reference, :reference_slap, :slap, (;)),
            (:reference, :reference_rest, :rest, (; ndip = 100)),
            (:reference, :reference_custom, :custom, (; ref_list = ["Fp1-F3"])),
            (:interpolate_channel, :sphinterpolate_channel, :sph, (; ch = "Cz")),
            (:interpolate_channel, :plinterpolate_channel, :pl, (; ch = "Cz")),
            (:interpolate_channel, :lrinterpolate_channel, :lr, (; ch = "Cz", ep = 1)),
            (
                :interpolate_channel, :mlinterpolate_channel, :ml,
                (; ch = "Cz", ep = 1, model = (x, y, x_new) -> x_new[:, 1]),
            ),
            (:denoise, :denoise_fft, :fft, (; ch = "Cz")),
            (:denoise, :denoise_cwd, :cwd, (; ch = "Cz", nf = 50)),
            (:denoise, :denoise_dwd, :dwd, (; ch = "Cz")),
            (:denoise, :denoise_wien, :wien, (; ch = "eeg")),
            (:smooth, :filter_mavg, :mavg, (; ch = "Cz", k = 2)),
            (:smooth, :filter_mmed, :mmed, (; ch = "Cz", k = 2)),
            (:smooth, :filter_sg, :sg, (; ch = "Cz")),
            (:smooth, :filter_poly, :poly, (; ch = "Cz")),
        )
            e_new = getfield(NA, f)(e; method, kw...)
            e_old, msg = shown(() -> getfield(NA, f_old)(e; kw...))
            @test e_old.data == e_new.data && e_old.history == e_new.history
            @test occursin(
                "$f_old() is deprecated, please use $f(obj; method = :$method)",
                msg,
            )
            e_old = deepcopy(e)
            @test isnothing(shown(() -> getfield(NA, Symbol(f_old, "!"))(e_old; kw...))[1])
            @test e_old.data == e_new.data
        end
        # argument without any effect
        @test shown(() -> reference_a(e; med = true))[1].data ==
              reference(e; method = :a).data
    end

    @info "Test: *env(), *env_mean(), *env_median()"
    let e = epoch(e1; ep_len = 2)
        for (f, type) in ((:tenv, :amp), (:penv, :pow), (:senv, :spec), (:henv, :hilbert))
            y, msg = shown(() -> getfield(NA, f)(e; ch = "Cz", d = 16))
            @test y == envelope(e; ch = "Cz", type, d = 16)
            @test occursin(
                "$f() is deprecated, please use envelope(obj; type = :$type)",
                msg,
            )
            for average in (:mean, :median)
                y, msg = shown(
                    () -> getfield(NA, Symbol(f, :_, average))(e; ch = "Cz", dims = 2),
                )
                @test y == envelope(e; ch = "Cz", type, average, dims = 2)
                @test occursin("envelope(obj; type = :$type, average = :$average)", msg)
            end
        end
    end

    @info "Test: locs_*() replaced by edit(locs, method)"
    let l = import_locs(joinpath(testfiles_path, "locs", "standard-10-20-cap19-elmiko.ced"))
        l.loc_x[1] = 0.5
        # old name, method, its arguments set by the old name, other arguments
        for (f_old, method, args, kw) in (
            [
                (Symbol("locs_$(a)2$b"), :convert, (; from = a, to = b), (;)) for
                a in (:cart, :sph, :pol) for b in (:cart, :sph, :pol) if a !== b
            ]...,
            [
                (Symbol(:locs_flip, axis), :flip, (; axis), (; polar = false)) for
                axis in (:x, :y, :z)
            ]...,
            [
                (Symbol(:locs_rot, axis), :rotate, (; axis), (; a = 20)) for
                axis in (:x, :y, :z)
            ]...,
            (:locs_convert, :convert, (;), (; from = :cart, to = [:sph, :pol])),
            (:locs_flip, :flip, (;), (; axis = :x)),
            (:locs_rotate, :rotate, (;), (; axis = :z, a = 20)),
            (:locs_swapxy, :swapxy, (;), (; polar = false)),
            (:locs_scale, :scale, (;), (; r = 2)),
            (:locs_normalize, :normalize, (;), (;)),
            (:locs_center, :center, (;), (;)),
            (:locs_generate, :generate, (;), (;)),
            (:locs_origin, :shift, (;), (; x = 0.1, z = 0.2)),
        )
            y_new = edit(l, method; args..., kw...)
            y, msg = shown(() -> getfield(NA, f_old)(l; kw...))
            @test isequal(y, y_new)
            @test occursin("$f_old() is deprecated, please use edit(locs, :$method", msg)
            y = deepcopy(l)
            r, msg = shown(() -> getfield(NA, Symbol(f_old, "!"))(y; kw...))
            @test isnothing(r)
            @test isequal(y, y_new)
            @test occursin(
                "$(f_old)!() is deprecated, please use edit!(locs, :$method",
                msg,
            )
        end

        e = deepcopy(e1)
        e.locs = l
        y, msg = shown(() -> locs_generate(e))
        @test isequal(y.locs, edit(l, :generate))
        @test occursin("please use edit(obj, :locs, :generate)", msg)
        y = deepcopy(e)
        @test isnothing(shown(() -> locs_generate!(y))[1])
        @test isequal(y.locs, edit(l, :generate))
        y = deepcopy(e)
        @test isnothing(shown(() -> locs_origin!(y; z = 1))[1])
        @test isequal(y.locs, edit(l, :shift; z = 1))
        @test y.history[end] == "edit(obj, :locs, :shift; z=1)"
    end

    @info "Test: set_verbose(), etc."
    for k in (
        :progress_bar, :verbose, :colors, :exclude_bad_channels, :exclude_bad_segments,
    )
        v0 = getfield(NA, k)
        _, msg = shown(() -> getfield(NA, Symbol(:set_, k))(!v0))
        @test getfield(NA, k) == !v0
        @test occursin("set_$k() is deprecated, please use set_prefs(; $k = value)", msg)
        set_prefs(; k => v0)
        @test getfield(NA, k) == v0
    end

    @info "Test: functions replaced by edit()"
    e_l = load_locs(
        e1;
        file_name = joinpath(testfiles_path, "locs", "standard-10-20-cap19-elmiko.ced"),
    )
    add_marker!(e_l; start = 1, value = "a")
    for (f_old, element, args_old, args_new) in (
        (:add_label, :channels, (; clabels = "x" .* labels(e1)), nothing),
        (:rename_channel, :channels, (; ch = "Fp1", name = "a"), nothing),
        (:set_channel_type, :channels, (; ch = "Fp1", type = "eog"), nothing),
        (:edit_channel, :channels, (; ch = "Fp1", field = :label, value = "a"),
            (; ch = "Fp1", name = "a")),
        (:edit_channel, :channels, (; ch = "Fp1", field = :channel_type, value = "eog"),
            (; ch = "Fp1", type = "eog")),
        (:edit_marker, :markers, (; n = 1, new_value = "b"), nothing),
        (:edit_locs, :locs, (; ch = "Fp1", x = 0.5), nothing),
        (:edit_locs, :channels, (; ch = "Fp1", type = "eog"), nothing),
        (:set_locs_coord, :locs, (; system = "Other", unit = "mm"), nothing),
        (:add_note, :header, (; note = "a"), nothing),
        (:delete_note, :header, (;), (; note = "")),
    )
        e_new = edit(e_l, element; something(args_new, args_old)...)
        for b in ("", "!")
            f = getfield(NA, Symbol(f_old, b))
            e_old = deepcopy(e_l)
            r, msg = shown(() -> f(e_old; args_old...))
            b == "" && (e_old = r)
            @test occursin("$f_old$b() is deprecated, please use edit$b(obj, :", msg)
            @test e_old.history == e_new.history && e_old.markers == e_new.markers
            @test e_old.locs == e_new.locs && e_old.header.notes == e_new.header.notes
            @test isequal(e_old.header.recording, e_new.header.recording)
        end
    end
    d = rand(1, epoch_len(e1), 1)
    kw = (; data = d, label = "X", type = "eeg", unit = "μV")
    e_x = add_channel(e1; kw...)
    for (f_old, new, args, kw_old, f_new) in (
        (:append_channel, "add_channel", (), kw, o -> add_channel(o; kw...)),
        (:append_channel, "add_channel", (e_x,), (; ch = "X"),
            o -> add_channel(o, e_x; ch = "X")),
        (:insert_channel, "add_channel", (), (; kw..., pos = 2),
            o -> add_channel(o; kw..., pos = 2)),
        (:replace_channel, "edit", (), (; ch = "Fp1", s = d),
            o -> edit(o, :channels; ch = "Fp1", data = d)),
    )
        e_new = f_new(e1)
        for b in ("", "!")
            f = getfield(NA, Symbol(f_old, b))
            e_old = deepcopy(e1)
            r, msg = shown(() -> f(e_old, args...; kw_old...))
            b == "" && (e_old = r)
            @test occursin("$f_old$b() is deprecated, please use $new$b(", msg)
            @test e_old.data == e_new.data && e_old.history == e_new.history
        end
    end
    # position, name and type in one call
    e_old, _ = shown(() -> edit_locs(e_l; ch = "Fp1", x = 0.5, name = "a", type = "eog"))
    @test labels(e_old)[1] == "a" && channel_type(e_old; ch = "a") == "eog"
    @test e_old.locs[findfirst(==("a"), e_old.locs.label), :loc_x] == 0.5
    # no editor window is opened
    shown() do
        @test_throws ArgumentError edit_locs(e_l; x = 1.0)
        @test_throws ArgumentError edit_locs!(e_l; name = "x")
        @test_throws ArgumentError edit_channel(e_l; ch = "Fp1", field = :unit, value = "V")
    end

    @info "Test: view_marker(), header(), view_header(), channel_info(), describe()"
    add_marker!(e1; start = 1, value = "a")
    for (f_old, new, args) in (
        (view_marker, "info(obj, :markers; full = true)", (:markers, true)),
        (NA.header, "info(obj, :header)", (:header, false)),
        (view_header, "info(obj, :header)", (:header, false)),
        (NA.describe, "info(obj, :stats)", (:stats, false)),
    )
        _, msg_new = shown(() -> info(e1, args[1]; full = args[2]))
        r, msg = shown(() -> f_old(e1))
        @test isnothing(r) && endswith(msg, msg_new) && !isempty(msg_new)
        @test occursin("$(nameof(f_old))() is deprecated, please use $new", msg)
    end
    r, msg = shown(() -> channel_info(e1; ch = "Fp1", pr = false))
    @test r == " ch: 1    label: Fp1      type: EEG      unit: μV       bad: false"
    @test occursin("please use info(obj, :channels; ch = ch)", msg)
    @test occursin("label: Fp1", shown(() -> channel_info(e1; ch = "Fp1"))[2])
    r, msg = shown(() -> to_df(e1))
    @test r == info(e1, :data; df = true) && occursin("info(obj, :data; df = true)", msg)
    r, _ = shown(() -> NA.describe(e1; df = true))
    @test r.mean == round.(info(e1, :stats; df = true).mean; digits = 2)
    @test names(r) == ["ch", "label", "type", "unit", "range", "mean", "sd", "min", "Q1",
        "median", "Q3", "max"]

    @info "Test: channel_stats(), epoch_stats(), summary()"
    e = epoch(e1; ep_len = 2)
    for (f_old, by, c) in ((channel_stats, :both, "c_"), (epoch_stats, :epoch, "e_"))
        r, msg = shown(() -> f_old(e))
        @test occursin("please use info(obj, :stats; by = :$by, df = true)", msg)
        s = info(e, :stats; by, df = true)
        @test string.(collect(keys(r))) ==
              c .* ["mean", "median", "std", "var", "kurt", "skew", "mean_diff",
            "median_diff", "max_dif", "dev_mean"]
        for (k, new) in (
            "mean" => s.mean, "median" => s.median, "std" => s.sd, "var" => s.sd .^ 2,
            "kurt" => s.kurtosis, "skew" => s.skewness, "max_dif" => s.range,
        )
            @test isapprox(vec(r[Symbol(c * k)]), new; nans = true)
        end
    end
    r, msg = shown(() -> summary([1, 2, 3], [2, 3]; g = ["a", "b"]))
    @test r.n == [3, 2] && occursin("please use summary_stats()", msg)
    # Base.summary(x) and summary(io, x) are unchanged
    @test summary([1, 2]) == sprint(summary, [1, 2]) == "2-element Vector{Int64}"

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
    @test !isnothing(fig) && occursin("please use plot(obj)", msg)
    for (f_old, f_new) in (
        (plot_erp_stack, plot_avg_stack), (plot_erp_topo, plot_avg_topo),
        (study_erp, study_avg),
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
    @test !isnothing(fig) && occursin("please use plot(obj)", msg)

    @info "Test: plots of the structures, replaced by plot()"
    # the old names pass all arguments to the functions called by plot()
    for (f_old, s) in (
        (plot_cont, "plot(obj)"), (plot_ep, "plot(obj)"), (plot_slices, "plot(mri)"),
        (plot_volume, "plot(mri; type = :volume)"), (plot_surface, "plot(srf)"),
        (plot_dipole, "plot(dipole)"), (plot_stc, "plot(stc, srf)"),
        (plot_study_erp, "plot(study, :avg)"),
        [
            (getfield(NA, Symbol(:plot_study_, k)), "plot(study, :$k") for k in
            (:avg, :psd, :topo, :tf, :itpc, :erds, :values, :covariate, :avg_measures)
        ]...,
    )
        r, msg = shown(() -> try
            f_old(; x = 1)
        catch e
            e isa MethodError && any(x -> occursin("_plot_", string(x)), (e.f, e.args...))
        end)
        @test r && occursin("$f_old() is deprecated, please use $s", msg)
    end
    for (f, obj, s) in (
        (plot_cont, e1, "plot(obj)"), (plot_ep, epoch(e1; ep_len = 2), "plot(obj)"),
        (plot_avg, a, "plot(obj)"), (plot_avg, [a, a], "plot(obj)"),
    )
        fig, msg = shown(() -> f(obj; ch = "Fp1", gui = false))
        @test fig isa NA.GLMakie.Figure && occursin("please use $s", msg)
    end
    mri = NA.MRI(rand(8, 8, 8))
    @test shown(() -> plot_slices(mri; gui = false))[1] isa NA.GLMakie.Figure
    root = mktempdir()
    save_neuro(e1; file_name = joinpath(root, "e1.hdf"))
    st_o = study_create(["e1.hdf"]; root = root)
    fig, msg = shown(() -> plot_study_overview(st_o; gui = false))
    @test fig isa NA.GLMakie.Figure && occursin("please use plot(study, :overview)", msg)

    @info "Test: plots of the measures and of the elements of an object, replaced by plot()"
    e_o = epoch(e1; ep_len = 2)
    load_locs!(
        e_o;
        file_name = joinpath(testfiles_path, "locs", "standard-10-20-cap19-elmiko.ced"),
    )
    add_marker!(e_o; type = "stim", start = 1, len = 0, value = "x")
    a_o = average_epochs(e_o)
    k1, k2 = (; ch = "Cz"), (; ch1 = "Fz", ch2 = "Cz")
    for (f, obj, kw, s) in (
        (plot_psd, e1, k1, "plot(psd(obj; ch))"),
        (
            plot_psd, e_o, (; k1..., ep = 2, ref = :alpha, method = :mt),
            "plot(psd_rel(obj; ch))",
        ),
        (plot_phs, e_o, (; k1..., ep = 1), "plot(phs(obj; ch))"),
        (plot_spectrogram, e1, (; k1..., seg = (1, 4)), "plot(spectrogram(obj; ch))"),
        (plot_coherence, e_o, (; k2..., type = :imcoh), "plot(coherence(obj, obj; ch1, ch2))"),
        (plot_granger, e_o, (; ch = ["Fz", "Cz"], order = 2), "plot(granger(obj; ch))"),
        (plot_acf, e_o, k1, "plot(acor(obj; ch); markers = [:acw50, :acw0])"),
        (plot_xac, e_o, (; ch1 = "Cz", type = :cov), "plot(acov(obj; ch))"),
        (plot_xac, e_o, (; k2..., ep = 2), "plot(xcor(obj, obj; ch1, ch2))"),
        (
            plot_erds, e_o, (; k1..., bl = (0, 0.5), flim = (8, 13)),
            "plot(erds(obj; ch, bl, flim))",
        ),
        (
            plot_erds, e_o, (; k1..., bl = (0, 0.5), flim = (4, 30), type = :tf),
            "plot(erds_tf(obj; ch, bl, flim))",
        ),
        (plot_itpc, e_o, (; k1..., t = 1), "plot(itpc(obj; ch, t))"),
        (
            plot_itpc, e_o, (; k1..., type = :frq, f = 10, flim = (5, 20), z = true),
            "plot(itpc_spec(obj; ch))",
        ),
        (plot_eros, a_o, k1, "plot(eros(obj; ch))"),
        (
            plot_pac, e_o, (; k1..., flo = (4, 8), fhi = (20, 40), ep = 1, title = "x"),
            "plot(pac(obj; ch, flo, fhi))",
        ),
        (plot_erop, a_o, k1, "plot(erop(obj; ch))"),
        (plot_locs, e_o, (; ch = "eeg"), "plot(obj, :locs)"),
        (plot_locs3d, e_o, (; ch = "eeg"), "plot(obj, :locs3d)"),
        (plot_topo, e_o, (; ch = "eeg", tpos = 1), "plot(obj, :topo)"),
        (plot_topo3d, e_o, (; ch = "eeg", tpos = 1), "plot(obj, :topo3d)"),
    )
        fig, msg = shown(() -> f(obj; kw..., gui = false))
        @test fig isa NA.GLMakie.Figure
        @test occursin("Function $f(obj) is deprecated, please use $s instead", msg)
    end
    fig, msg = shown(() -> plot_markers(e_o))
    @test fig isa NA.GLMakie.Figure && occursin("please use plot(obj, :markers)", msg)
    # errors of the old arguments
    for (f, kw) in (
        (plot_erds, (; k1..., bl = (0, 1))), (plot_erds, (; k1..., bl = (0, 1), type = :x)),
        (plot_itpc, k1), (plot_itpc, (; k1..., type = :frq)),
        (plot_itpc, (; k1..., type = :line)), (plot_xac, (; ch1 = "Cz", type = :x)),
        (plot_acf, (; k1..., l = 0)), (plot_psd, k1),
    )
        @test_throws ArgumentError shown(() -> f(e_o; kw...))
    end

    @info "Test: vch()"
    e_v = epoch(e1; ep_len = 2)
    v, msg = shown(() -> vch(e_v; f = "Fp1 - Fp2"))
    @test v == extract_channel(add_channel(e_v, "X" => "Fp1 - Fp2"); ch = "X")
    @test occursin("vch() is deprecated, please use add_channel(obj, \"label\" => f)", msg)
    @test_throws ArgumentError vch(e_v; f = "Fp1 - Xyz")

    @info "Test: cluster_perm()"
    x = randn(Xoshiro(1), 10, 2, 30)
    r = mass_perm(x; nperm = 50, rng = Xoshiro(2))
    c, msg = shown(() -> cluster_perm(x; nperm = 50, rng = Xoshiro(2)))
    @test c.null == r.null && c.clusters == r.clusters && isequal(c.p_cluster, r.p_adj)
    @test occursin("cluster_perm() is deprecated, please use mass_perm(", msg)
else
    @test !isdefined(NA, :join_epoch)
end
