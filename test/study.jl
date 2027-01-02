using DataFrames
using Statistics
using GLMakie
using Random

# study files: 4 subjects (groups p and c), subject 01 with 2 sessions; epochs of
# conditions "a" and "b"; channel Fp2 is bad in subject 03
root = mktempdir()
e = epoch(import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf")); ep_len = 2)
keep_channel!(e; ch = ["Fp1", "Fp2", "Cz", "O1"])
keep_epoch!(e; ep = 1:20)
e.epochs.condition = [isodd(i) ? "a" : "b" for i = 1:nepochs(e)]
files = String[]
for (s, ses, gain) in (("01", "1", 1), ("01", "2", 3), ("02", "1", 2), ("03", "1", 4),
    ("04", "1", 5))
    local o, f
    o = deepcopy(e)
    o.data .*= gain
    s == "03" && (o.header.recording[:bad_channel][2] = true)
    f = "sub-$(s)_ses-$(ses)_eeg.hdf"
    save_neuro(o; file_name = joinpath(root, f))
    push!(files, f)
end

@info "Test: study_create()"
st = study_create(files; group = ["p", "p", "c", "p", "c"], root = root,
    covariates = (; age = [30, 30, 40, 50, 60]), name = "test", notes = "n")
@test st isa NA.STUDY && st.notes == "n"
@test st.design.subject == ["01", "01", "02", "03", "04"]
@test st.design.session == ["1", "2", "1", "1", "1"]
@test propertynames(st.design) == [:subject, :session, :group, :file, :include, :age]
@test all(st.design.include)
@test study_files(st) == joinpath.(root, files)
@test occursin("subjects: 4, sessions: 2", sprint(show, MIME("text/plain"), st))
@test occursin("groups: p (2), c (2)", sprint(show, MIME("text/plain"), st))
# defaults without BIDS names: subject = file name, session "1", group "all"
cp(joinpath(root, files[1]), joinpath(root, "x.hdf"))
s1 = study_create(["x.hdf"]; root = root)
@test (s1.design.subject[1], s1.design.session[1], s1.design.group[1]) == ("x", "1", "all")
# subject information in the headers (e.g. EEGLAB datasets): used without BIDS names
for (k, (id, ses, grp)) in enumerate((("S01", "1", "patient"), ("S02", "2", "control")))
    local o
    o = deepcopy(e)
    o.header.subject[:id] = id
    o.header.subject[:group] = grp
    o.header.recording[:session] = ses
    save_neuro(o; file_name = joinpath(root, "hdr$k.hdf"))
end
s1 = study_create(["hdr1.hdf", "hdr2.hdf"]; root = root)
@test s1.design.subject == ["S01", "S02"]
@test s1.design.session == ["1", "2"]
@test s1.design.group == ["patient", "control"]
s1 = study_create(["hdr1.hdf", "hdr2.hdf"]; root = root, group = ["a", "b"])
@test s1.design.group == ["a", "b"] && s1.design.subject == ["S01", "S02"]
# header fields of a file (empty: none or not readable)
@test NA._study_file_ids(joinpath(root, "hdr1.hdf")) ==
      (; id = "S01", session = "1", group = "patient")
@test NA._study_file_ids(joinpath(root, "nofile.hdf")) ==
      (; id = "", session = "", group = "")
@test_throws ArgumentError study_create(["nofile.hdf"]; root = root)
@test_throws ArgumentError study_create([files[1], files[1]]; root = root)
@test_throws ArgumentError study_create(files; root = root, subject = fill("01", 5))
@test_throws ArgumentError study_create(files; root = root, group = ["p"])
@test_throws ArgumentError study_create(files; root = root, covariates = (; group = 1:5))
# from a design table
d = DataFrame(:subject => ["01", "02"], :session => [1, 1], :group => ["p", "c"],
    :file => files[[1, 3]])
s2 = study_create(d; root = root)
@test s2.design.session == ["1", "1"] && all(s2.design.include)
@test_throws ArgumentError study_create(select(d, Not(:file)); root = root)

@info "Test: study_check()"
c = study_check(st)
@test all(c.ok) && c.sr == fill(sr(e), 5) && c.conditions[1] == "a, b"
o = deepcopy(e)
reorder_channels!(o; order = ["Cz", "Fp1", "Fp2", "O1"])
save_neuro(o; file_name = joinpath(root, "sub-05_eeg.hdf"))
o = resample(e; new_sr = 128)
save_neuro(o; file_name = joinpath(root, "sub-06_eeg.hdf"))
s3 = study_create([files[1], "sub-05_eeg.hdf", "sub-06_eeg.hdf"]; root = root)
c = study_check(s3)
@test c.ok == [true, false, false]
@test occursin("reorder_channels()", c.issue[2])
@test occursin("resample()", c.issue[3])
@test_throws ArgumentError study_measure!(s3, :avg; ch = "all")
# continuous recordings of different lengths are compatible, epochs of different
# lengths are not
c1 = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
save_neuro(crop(c1; seg = (0, 100));
    file_name = joinpath(root, "c1.hdf"))
save_neuro(crop(c1; seg = (0, 200));
    file_name = joinpath(root, "c2.hdf"))
save_neuro(epoch(c1; ep_len = 2); file_name = joinpath(root, "c3.hdf"))
save_neuro(epoch(c1; ep_len = 3); file_name = joinpath(root, "c4.hdf"))
@test all(study_check(study_create(["c1.hdf", "c2.hdf"]; root = root)).ok)
c = study_check(study_create(["c3.hdf", "c4.hdf"]; root = root))
@test c.ok == [true, false] && occursin("epoch()", c.issue[2])

@info "Test: study_apply!()"
hp!(obj) = NA.filter!(obj; ch = "all", fprototype = :butterworth, ftype = :hp,
    cutoff = 1, order = 4)
s4 = deepcopy(st)
r = study_apply!(s4, hp!; out_dir = "derivatives")
@test all(r.ok)
@test s4.design.file == joinpath.("derivatives", files)
@test all(isfile, study_files(s4))
o = load_neuro(study_files(s4)[1])
@test startswith(o.history[end], "filter(obj; ch=\"all\", fprototype=:butterworth")
@test o.data ≈ NA.filter(e; ch = "all", fprototype = :butterworth,
    ftype = :hp, cutoff = 1, order = 4).data
@test occursin("study_apply!(study, hp!", s4.history[end])
# existing output files
@test_throws ArgumentError study_apply!(deepcopy(st), hp!; out_dir = "derivatives")
# output folder = input folder
@test_throws ArgumentError study_apply!(deepcopy(st), hp!; out_dir = root, overwrite = true)
# a function returning a new object
s5 = deepcopy(st)
r = study_apply!(s5, obj -> keep_channel(obj; ch = ["Fp1", "Cz"]); out_dir = "d2")
@test all(r.ok)
@test nchannels(load_neuro(study_files(s5)[2])) == 2
s5 = deepcopy(st)
# an error in one recording (the first one, gain 1)
r = study_apply!(s5, obj -> obj.data[1, 1, 1] == e.data[1, 1, 1] ? error("first") : obj;
    out_dir = "d3")
@test r.ok == [false, true, true, true, true]
@test occursin("first", r.error[1])
@test s5.design.file[1] == files[1] && s5.design.file[2] == joinpath("d3", files[2])
# recordings processed in parallel: the same results, settings are restored
par_f(obj) = (hp!(obj); obj.data[1, 1, 1] == 0 ? error("zero") : obj)
par_set = (NA.verbose, NA.progress_bar)
par_1, par_3 = deepcopy(st), deepcopy(st)
r1 = study_apply!(par_1, par_f; out_dir = "par1")
r3 = study_apply!(par_3, par_f; out_dir = "par3", ntasks = 3)
@test r1.ok == r3.ok && r1.error == r3.error && r1.subject == r3.subject
@test r3.file == joinpath.("par3", files)
@test all(
    load_neuro(a).data == load_neuro(b).data for
    (a, b) in zip(study_files(par_1), study_files(par_3))
)
@test par_set == (NA.verbose, NA.progress_bar)
# the function is called without messages and progress bars, or with the preferences of the user
par_p = Channel{NTuple{3, Bool}}(100)
par_g(obj) =
    (put!(par_p, (NA._verbose(), NA._progress_bar(), NA._exclude_bad_channels())); obj)
r = with_prefs(; exclude_bad_channels = true) do
    return study_apply!(deepcopy(st), par_g; out_dir = "par_p", ntasks = 3)
end
@test all(r.ok) && Base.n_avail(par_p) == length(files)
@test all(==((false, false, true)), [take!(par_p) for _ in files])
# at most ntasks recordings at the same time; an error in one recording
par_n, par_max = Threads.Atomic{Int64}(0), Threads.Atomic{Int64}(0)
r3 = study_apply!(deepcopy(st),
    function (obj)
        Threads.atomic_max!(par_max, Threads.atomic_add!(par_n, 1) + 1)
        sleep(0.2)
        Threads.atomic_sub!(par_n, 1)
        return obj.data[1, 1, 1] == e.data[1, 1, 1] ? error("first") : obj
    end; out_dir = "par4", ntasks = 2)
@test par_max[] == 2
@test r3.ok == [false, true, true, true, true] && occursin("first", r3.error[1])
@test_throws ArgumentError study_apply!(deepcopy(st), hp!; out_dir = "par5", ntasks = 0)
# excluded recordings are not processed
s5 = deepcopy(st)
s5.design.include[5] = false
r = study_apply!(s5, hp!; out_dir = "d4")
@test DataFrames.nrow(r) == 4 && s5.design.file[5] == files[5]

@info "Test: study_interpolate!()"
# continuous recordings with channel positions: 01: T4 marked bad; 02: O2 missing;
# 03: C3 listed in the bad_channels column
ec = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
load_locs!(
    ec;
    file_name = joinpath(testfiles_path, "locs", "standard-10-20-cap19-elmiko.ced"),
)
ec = crop(ec; seg = (0, 30))
NA.filter!(ec; ch = "all", fprototype = :butterworth, ftype = :hp, cutoff = 1,
    order = 4)
root_p = mktempdir()
files_p = String[]
for s in ("01", "02", "03")
    local o, f
    o = deepcopy(ec)
    s == "01" && (o.header.recording[:bad_channel][get_channel(o; ch = "T4")] .= true)
    s == "02" && delete_channel!(o; ch = "O2")
    f = "sub-$s.hdf"
    save_neuro(o; file_name = joinpath(root_p, f))
    push!(files_p, f)
end
sp = study_create(files_p; root = root_p)
sp.design.bad_channels = ["", "", "C3"]
r = study_interpolate!(sp; out_dir = "interp", add_missing = true)
@test all(r.ok)
@test r.interpolated == ["T4", "", "C3"]
@test r.added == ["", "O2", ""]
@test sp.design.file == joinpath.("interp", files_p)
os = load_neuro.(study_files(sp))
# the same channels in the same order (EEG channels in the reference order), no bad channels
@test all(o -> labels(o) == labels(os[1]), os)
@test sort(labels(os[1])) == sort(labels(ec))
@test all(o -> !any(o.header.recording[:bad_channel]), os)
# the interpolated channels follow the true signal, the others are unchanged
tr_cor(o, c) = NA.cor(o.data[get_channel(o; ch = c)[1], :, 1],
    ec.data[get_channel(ec; ch = c)[1], :, 1])
@test tr_cor(os[1], "T4") > 0.9
@test tr_cor(os[2], "O2") > 0.9
@test tr_cor(os[3], "C3") > 0.9
@test os[1].data[get_channel(os[1]; ch = "Fp1"), :, :] ==
      ec.data[get_channel(ec; ch = "Fp1"), :, :]
@test occursin("study_interpolate!(study; out_dir = \"interp\"", sp.history[end])
# only the marked channels, without adding the missing ones
sq = study_create(files_p; root = root_p)
r = study_interpolate!(sq; out_dir = "interp2", marked = false)
@test r.interpolated == ["", "", ""]
@test nchannels(load_neuro(study_files(sq)[2])) == nchannels(ec) - 1
# automatic detection (a flat channel)
sq = study_create(files_p[3:3]; root = root_p)
o = load_neuro(study_files(sq)[1])
o.data[get_channel(o; ch = "T3"), :, :] .= 0
save_neuro(o; file_name = joinpath(root_p, "sub-03.hdf"), overwrite = true)
r = study_interpolate!(sq; out_dir = "interp3", detect = :flat)
@test r.interpolated == ["T3"]
@test_throws ArgumentError study_interpolate!(study_create(files_p; root = root_p);
    out_dir = "interp4", locs = ec.locs)
sq = study_create(files_p[1:1]; root = root_p)
sq.design.bad_channels = ["Xx"]
r = study_interpolate!(sq; out_dir = "interp5")
@test !r.ok[1] && occursin("Xx", r.error[1])

@info "Test: study_ica!(), study_ica(), study_ica_select!(), study_ica_remove!()"
r = study_ica!(sp; eog = "Fp1", r = 0.5)
@test all(r.ok)
# the rank of the signal: one channel interpolated in each recording
@test r.n == fill(count(==("eeg"), ec.header.recording[:channel_type]) - 1, 3)
@test all(isfile, joinpath.(root_p, sp.design.ica_file))
@test sp.design.ica_remove == sp.design.ica_auto
x = study_ica(sp; subject = "02")
@test x.obj isa NA.NEURO
@test size(x.ic) == (r.n[2], signal_len(ec))
@test x.remove == x.auto
# the stored decomposition reproduces the components of ica_decompose()
d = ica_decompose(x.obj; ch = x.ch, n = r.n[2], exclude_bad_channels = false)
@test x.ic ≈ d.ic
@test x.ic_mw ≈ d.ic_mw
study_ica_select!(sp; subject = "03", ic_idx = [3, 1, 3])
@test sp.design.ica_remove[3] == "1, 3"
@test_throws ArgumentError study_ica_select!(sp; subject = "03", ic_idx = 100)
@test_throws ArgumentError study_ica_select!(sp; subject = "99", ic_idx = 1)
study_ica_select!(sp; subject = "01", ic_idx = Int64[])
x3 = study_ica(sp; subject = "03")
o3 = ica_remove(x3.obj; ch = x3.ch, ic = x3.ic, ic_mw = x3.ic_mw, ic_idx = [1, 3],
    exclude_bad_channels = false)
r = study_ica_remove!(sp; out_dir = "clean")
@test all(r.ok)
@test r.removed == ["", sp.design.ica_auto[2], "1, 3"]
@test load_neuro(study_files(sp)[3]).data ≈ o3.data
# no components: unchanged
@test load_neuro(study_files(sp)[1]).data == os[1].data
@test occursin("study_ica_remove!", sp.history[end])
# the decompositions belong to the previous files: their signal has changed
r = study_ica_remove!(deepcopy(sp); out_dir = "clean2")
@test !r.ok[3] && occursin("changed", r.error[3])
# another version of the same recordings (filtered): check_signal = false
sf = deepcopy(sp)
study_apply!(sf,
    obj -> NA.filter!(obj; ch = "all", fprototype = :butterworth,
        ftype = :lp, cutoff = 40, order = 4); out_dir = "lp")
@test !study_ica_remove!(deepcopy(sf); out_dir = "clean3").ok[3]
r = study_ica_remove!(sf; out_dir = "clean4", check_signal = false)
@test all(r.ok)
@test_throws ArgumentError study_ica_remove!(
    study_create(files_p; root = root_p);
    out_dir = "x",
)
sq = study_create(files_p[1:1]; root = root_p)
r = study_ica!(sq; n = 100, out_dir = "ica2")
@test !r.ok[1] && occursin("rank", r.error[1])
# the decomposition of the continuous recordings applied to their epochs
se = study_create(files_p; root = root_p)
@test all(study_ica!(se; out_dir = "ica3", eog = "Fp1", r = 0.5).ok)
study_ica_select!(se; subject = "02", ic_idx = [2])
study_apply!(se, obj -> epoch(obj; ep_len = 2); out_dir = "epochs")
ep_se = load_neuro(study_files(se)[2])
@test !study_ica_remove!(deepcopy(se); out_dir = "clean6").ok[2]
@test all(study_ica_remove!(se; out_dir = "clean5", check_signal = false).ok)
cl_se = load_neuro(study_files(se)[2])
@test nepochs(cl_se) == nepochs(ep_se) && !(cl_se.data ≈ ep_se.data)
# epoched recordings: the epochs are joined, the components are returned for each epoch
sq = study_create(files[1:1]; root = root)
r = study_ica!(sq; out_dir = "ica3", auto = false)
@test r.ok[1] && r.n[1] == 4
x = study_ica(sq; subject = "01")
@test size(x.ic) == (4, epoch_len(e), nepochs(e))
@test x.ic ≈ ica_decompose(e; ch = x.ch, n = 4).ic
study_ica_select!(sq; subject = "01", ic_idx = 2)
o3 = ica_remove(e; ch = x.ch, ic = x.ic, ic_mw = x.ic_mw, ic_idx = 2)
@test study_ica_remove!(sq; out_dir = "clean3").ok[1]
@test load_neuro(study_files(sq)[1]).data ≈ o3.data

@info "Test: study_import_ica!()"
# EEGLAB dataset with 25 components of 30 channels, component 2 marked for rejection:
# continuous, epoched and not imported from a .set file
root_si = mktempdir()
f_si = joinpath(testfiles_path, "eeg", "eeg-test-ica.set")
o_si = import_set(f_si)
save_neuro(o_si; file_name = joinpath(root_si, "sub-01.hdf"))
save_neuro(epoch(o_si; ep_len = 2); file_name = joinpath(root_si, "sub-02.hdf"))
save_neuro(ec; file_name = joinpath(root_si, "sub-03.hdf"))
s_si = study_create(["sub-01.hdf", "sub-02.hdf", "sub-03.hdf"]; root = root_si)
@test !any(study_import_ica!(deepcopy(s_si)).ok) # no .set files in the study folder
r = study_import_ica!(s_si; set_dir = dirname(f_si))
@test r.ok == [true, true, false] && occursin("not imported from a .set", r.error[3])
@test r.n == [25, 25, 0] && r.ica_remove == ["2", "2", ""] && r.set_file[1] == f_si
@test s_si.design.ica_auto == ["", "", ""] && s_si.design.ica_file[3] == ""
@test occursin("study_import_ica!(study", s_si.history[end])
d_si = import_set_ica(o_si; file_name = f_si)
x = study_ica(s_si; subject = "01")
@test x.ch == d_si.ch && x.ic_mw == d_si.ic_mw && x.ic_var ≈ d_si.ic_var && x.remove == [2]
# the components of a study are calculated from the demeaned signal
@test x.ic ≈ d_si.ic .- mean(d_si.ic; dims = 2)
@test size(study_ica(s_si; subject = "02").ic) == (25, 256, 15)
s_si.design.include[3] = false
@test all(study_ica_remove!(s_si; out_dir = "clean").ok)
c_si = ica_remove(o_si; ch = d_si.ch, ic = x.ic, ic_mw = d_si.ic_mw, ic_idx = 2)
@test load_neuro(study_files(s_si)[1]).data ≈ c_si.data
@test size(load_neuro(study_files(s_si)[2]).data) == (32, 256, 15)
# existing files are not overwritten; files given by the user
@test_throws ArgumentError study_import_ica!(study_create(["sub-01.hdf"]; root = root_si))
s_si = study_create(["sub-01.hdf", "sub-02.hdf"]; root = root_si)
@test_throws ArgumentError study_import_ica!(s_si; set_files = [f_si], out_dir = "ica2")
r = study_import_ica!(s_si; set_files = [f_si, "none.set"], out_dir = "ica2")
@test r.ok == [true, false] && occursin("not found", r.error[2])
@test_throws ArgumentError study_import_ica!(
    s_si;
    set_files = [f_si, f_si],
    set_dir = root_si,
    out_dir = "ica4",
)
@test_throws ArgumentError study_import_ica!(s_si; set_dir = "none", out_dir = "ica4")
# .set files in the study folder (with subfolders); several files of the same name
mkpath(joinpath(root_si, "set"))
cp(f_si, joinpath(root_si, "set", basename(f_si)))
r = study_import_ica!(s_si; out_dir = "ica5")
@test all(r.ok) && r.set_file[1] == joinpath(root_si, "set", basename(f_si))
cp(f_si, joinpath(root_si, basename(f_si)))
r = study_import_ica!(s_si; out_dir = "ica6")
@test !any(r.ok) && occursin("Several", r.error[1])
@test all(study_import_ica!(s_si; set_dir = "set", out_dir = "ica6").ok)
# BIDS dataset: the .set files are in the dataset folder, the study in its derivatives
root_sb = mktempdir()
mkpath(joinpath(root_sb, "sub-01", "eeg"))
cp(f_si, joinpath(root_sb, "sub-01", "eeg", "sub-01_task-attention_eeg.set"))
write(
    joinpath(root_sb, "dataset_description.json"),
    "{\"Name\": \"ica\", \"BIDSVersion\": \"1.9.0\"}",
)
s_sb = study_bids(root_sb)
r = study_import_ica!(s_sb)
@test r.ok == [true] && r.n == [25] && r.ica_remove == ["2"]
@test all(study_ica_remove!(s_sb; out_dir = "clean").ok)

@info "Test: study_measure!()"
study_measure!(st, :avg; ch = "all")
m = st.measures[:avg]
# printed text of info(x)
function info_text(x; kwargs...)
    file = tempname()
    open(io -> redirect_stdout(() -> info(x; kwargs...), io), file, "w")
    return read(file, String)
end
out = info_text(st)
@test occursin("avg: EEG, 4 channels, 5 recordings, conditions: a, b", out)
@test occursin(r"\n p +1 +2 +2 +2 *\n", out) && occursin("study_measure!(study, :avg", out)
@test !occursin(files[1], out) && occursin(files[1], info_text(st; full = true))
@test size(m.data) == (5, 2, 4, epoch_len(e))
@test m.conditions == ["a", "b"] && m.labels == labels(e) && m.n_epochs == fill(10, 5, 2)
@test m.t == e.epoch_time && m.data_type == "eeg" && m.files == files
ea = dropdims(mean(e.data[:, :, 1:2:20]; dims = 3); dims = 3)
@test m.data[1, 1, :, :] ≈ ea
@test m.data[3, 1, :, :] ≈ 2 .* ea
eb = dropdims(mean(e.data[:, :, 2:2:20]; dims = 3); dims = 3)
@test m.data[1, 2, :, :] ≈ eb
# bad channel: NaN
@test all(isnan, m.data[4, :, 2, :]) && !any(isnan, m.data[4, :, [1, 3, 4], :])
# cached: not recomputed
nh = length(st.history)
study_measure!(st, :avg; ch = "all")
@test length(st.history) == nh
study_measure!(st, :avg; ch = "all", force = true)
@test length(st.history) == nh + 1
# changed file: recomputed
touch(joinpath(root, files[5]))
study_measure!(st, :avg; ch = "all")
@test length(st.history) == nh + 2
# rejected epochs are not used
o = load_neuro(joinpath(root, files[3]))
o.epochs.reject[1] = true
save_neuro(o; file_name = joinpath(root, files[3]), overwrite = true)
study_measure!(st, :avg; ch = "all")
@test st.measures[:avg].n_epochs[3, :] == [9, 10]
@test st.measures[:avg].data[3, 1, :, :] ≈
      2 .* dropdims(mean(e.data[:, :, 3:2:20]; dims = 3); dims = 3)
# baseline, condition, channels
s6 = deepcopy(st)
study_measure!(s6, :avg; ch = ["Cz", "Fp1"], condition = "b", bl = (0, 0.5))
m = s6.measures[:avg]
@test m.conditions == ["b"] && m.labels == ["Fp1", "Cz"]
b2 = vsearch(0.5, e.epoch_time)
@test all(abs.(mean(m.data[1, 1, :, 1:b2]; dims = 2)) .< 1e-10)
@test_throws ArgumentError study_measure!(s6, :avg; ch = "all", condition = "x")
@test_throws ArgumentError study_measure!(s6, :psd; ch = "all", db = true)
@test_throws ArgumentError study_measure!(s6, :psd; ch = "all", bl = (0, 0.5))
@test_throws ArgumentError study_measure!(s6, :avg; ch = "all", method = :mt)
@test_throws ArgumentError study_measure!(s6, :xyz; ch = "all")
# spectra and time-frequency power (linear units)
study_measure!(st, :psd; ch = "all", flim = (0, 40))
m = st.measures[:psd]
p = psd(keep_epoch(e; ep = collect(1:2:20)); ch = "all", flim = (0, 40))
@test size(m.data) == (5, 2, 4, length(p.f)) && m.f == p.f && isempty(m.t)
@test m.data[1, 1, :, :] ≈ dropdims(mean(p.p; dims = 3); dims = 3)
@test m.params == (; ch = "all", condition = nothing, flim = (0, 40))
study_measure!(st, :tf; ch = ["Fp1", "Cz"], method = :stft, wlen = 128)
m = st.measures[:tf]
sp = spectrogram(keep_epoch(e; ep = collect(1:2:20)); ch = ["Fp1", "Cz"], db = false,
    method = :stft, wlen = 128)
@test size(m.data) == (5, 2, 2, length(sp.f), length(sp.t))
@test m.f == sp.f && m.t == sp.t
@test m.data[1, 1, 1, :, :] ≈ dropdims(mean(sp.p[:, :, 1, :]; dims = 3); dims = 3)
# inter-trial phase clustering
study_measure!(st, :itpc; ch = ["Fp1", "Cz"], flim = (4, 20), nfrq = 5)
m = st.measures[:itpc]
ip = itpc_spec(keep_epoch(e; ep = collect(1:2:20)); ch = "Cz", flim = (4, 20), nfrq = 5)
@test size(m.data) == (5, 2, 2, 5, epoch_len(e))
@test m.f == ip.f && m.t == e.epoch_time
@test m.data[1, 1, 2, :, :] ≈ ip.itpcs
@test all(x -> isnan(x) || 0 <= x <= 1, m.data)
# the gain does not change the phases
@test m.data[1, 1, :, :, :] ≈ m.data[2, 1, :, :, :]
s_z = deepcopy(st)
study_measure!(s_z, :itpc; ch = "Cz", flim = (4, 20), nfrq = 5, z = true)
@test s_z.measures[:itpc].data[1, 1, 1, :, :] ≈ ip.itpczs
@test s_z.measures[:itpc].params.z
@test_throws ArgumentError study_measure!(s_z, :itpc; ch = "Cz", wlen = 128)
@test_throws ArgumentError study_measure!(s_z, :itpc; ch = "Cz", w = ones(10))
# event-related desynchronization/synchronization
study_measure!(st, :erds; ch = ["Fp1", "Cz"], bl = (0, 0.5), flim = (4, 20))
m = st.measures[:erds]
ee = erds_tf(keep_epoch(e; ep = collect(1:2:20)); ch = ["Fp1", "Cz"], bl = (0, 0.5),
    flim = (4, 20))
@test size(m.data) == (5, 2, 2, length(ee.f), length(ee.t))
@test m.f == ee.f && m.t == ee.t
@test m.data[1, 1, 2, :, :] ≈ ee.erds[:, :, 2]
@test m.params == (; ch = ["Fp1", "Cz"], condition = nothing, bl = (0, 0.5), flim = (4, 20))
# the gain does not change the % change; bad channel (subject 03, Fp2): not measured
@test m.data[1, 1, :, :, :] ≈ m.data[2, 1, :, :, :]
@test_throws ArgumentError study_measure!(st, :erds; ch = "Cz")
@test_throws ArgumentError study_measure!(st, :erds; ch = "Cz", bl = (0, 0.5), nboot = 10)
@test_throws ArgumentError study_measure!(st, :erds; ch = "Cz", bl = (0, 0.5), db = true)
@test_throws ArgumentError study_measure!(st, :tf; ch = "Cz", bl = (0, 0.5))

# different references: a warning
let d = mktempdir()
    save_neuro(e; file_name = joinpath(d, "r1.hdf"))
    save_neuro(reference(e; method = :avg); file_name = joinpath(d, "r2.hdf"))
    s_r = study_create(["r1.hdf", "r2.hdf"]; root = d)
    f_r = joinpath(d, "msg.txt")
    msg(s) = begin
        with_prefs(; verbose = true) do
            return open(
                io -> redirect_stdout(() -> study_measure!(s, :avg; ch = "Cz"), io),
                f_r,
                "w",
            )
        end
        read(f_r, String)
    end
    @test occursin(r"different EEG references: .*\"average\"", msg(s_r))
    @test !occursin("references", msg(study_create(["r1.hdf"]; root = d)))
end

@info "Test: study_averages()"
a = study_averages(st, :avg)
x = st.measures[:avg].data
@test a.levels.group == ["p", "p", "c", "c"] && a.levels.condition == ["a", "b", "a", "b"]
@test a.levels.n == [2, 2, 2, 2]
# group p: subject 01 (sessions 1 and 2 averaged first) and subject 03
s01 = (x[1, 1, :, :] .+ x[2, 1, :, :]) ./ 2
@test a.data[1, [1, 3, 4], :] ≈ (s01[[1, 3, 4], :] .+ x[4, 1, [1, 3, 4], :]) ./ 2
@test a.sd[1, 1, :] ≈ vec(std(hcat(s01[1, :], x[4, 1, 1, :]); dims = 2))
# bad channel Fp2 of subject 03: only subject 01
@test a.data[1, 2, :] ≈ s01[2, :]
@test a.n[1, :] == [2, 1, 2, 2]
@test isnan(a.sd[1, 2, 1])
@test a.levels.n[1] == 2
# all subjects, one condition
a = study_averages(st, :avg; by = Symbol[], condition = "a")
@test DataFrames.nrow(a.levels) == 1 && a.levels.n == [4]
@test a.data[1, 1, :] ≈ (s01[1, :] .+ x[3, 1, 1, :] .+ x[4, 1, 1, :] .+ x[5, 1, 1, :]) ./ 4
# sessions as levels: recordings not averaged over sessions
a = study_averages(st, :avg; by = [:group, :session], condition = "a")
@test a.levels.session == ["1", "2", "1"] && a.levels.n == [2, 1, 2]
@test a.data[2, :, :] ≈ x[2, 1, :, :]
# power in dB: each subject converted before averaging
a = study_averages(st, :psd; by = :group, condition = "b")
xp = st.measures[:psd].data
@test a.db
@test a.data[2, 1, 2:end] ≈
      (10 .* log10.(xp[3, 2, 1, 2:end]) .+ 10 .* log10.(xp[5, 2, 1, 2:end])) ./ 2
a = study_averages(st, :psd; db = false, condition = "b")
@test !a.db && a.data[2, 1, :] ≈ (xp[3, 2, 1, :] .+ xp[5, 2, 1, :]) ./ 2
a = study_averages(st, :itpc)
@test size(a.data) == (4, 2, size(st.measures[:itpc].data)[4:5]...) && !a.db
@test a.data[1, 1, :, :] ≈ st.measures[:itpc].data[1, 1, 1, :, :]
a = study_averages(st, :tf)
@test size(a.data) == (4, 2, size(st.measures[:tf].data)[4:5]...)
# excluded recordings are left out
s7 = deepcopy(st)
s7.design.include[4] = false
a = study_averages(s7, :avg; condition = "a")
@test a.levels.n == [1, 2] && a.data[1, :, :] ≈ s01
@test_throws ArgumentError study_averages(st, :avg; by = :xyz)
@test_throws ArgumentError study_averages(st, :avg; condition = "x")
@test_throws ArgumentError study_averages(study_create(files; root = root), :avg)
# included recordings without the measure
s7.design.include[4] = true
s7.design.file[4] = "x.hdf"
@test_throws ArgumentError study_averages(s7, :avg)

@info "Test: study_avg()"
g = study_avg(st; condition = "a", group = "p")
@test datatype(g) == "avg" && nepochs(g) == 3
@test g.header.recording[:nave] == 2
@test g.epochs.source == ["grand average", "01", "03"]
@test g.data[:, :, 1] ≈ study_averages(st, :avg; condition = "a").data[1, :, :]
@test g.data[:, :, 2] ≈ s01
# bad channel of subject 03: the grand average
@test g.data[2, :, 3] ≈ g.data[2, :, 1]
@test g.epoch_time == e.epoch_time && labels(g) == labels(e)
@test !any(g.header.recording[:bad_channel]) && isempty(g.markers)
@test plot(g; ch = "Fp1", gui = false) isa GLMakie.Figure
@test nepochs(study_avg(st; condition = "b")) == 5
# difference of two conditions: also of each subject
g1, g2 = study_avg(st; condition = "a"), study_avg(st; condition = "b")
g = avg_diff(g1, g2)
@test nepochs(g) == 5 && g.epochs.source == ["grand average", "01", "02", "03", "04"]
@test g.data ≈ g1.data .- g2.data
@test g.header.recording[:nave] == 4
@test all(g.epochs.condition .== "a - b")
# different subjects: only the grand averages
g = avg_diff(study_avg(st; condition = "a", group = "p"),
    study_avg(st; condition = "a", group = "c"))
@test nepochs(g) == 1 && g.header.recording[:nave] == 1
@test_throws ArgumentError study_avg(st)
@test_throws ArgumentError study_avg(st; condition = "a", group = "x")

@info "Test: study_averages(), study_avg(): weighted by the number of epochs"
# equal numbers of epochs: the same as not weighted
a = study_averages(st, :avg; by = [:group, :session], condition = "b")
w = study_averages(st, :avg; by = [:group, :session], condition = "b", weighted = true)
@test a.levels.n_epochs == [20, 10, 20]
@test w.weighted && !a.weighted && w.n == a.n && w.levels == a.levels
@test isapprox(w.data, a.data; nans = true) && isapprox(w.sd, a.sd; nans = true)
# subjects with 4, 6 (sessions: 2 and 4) and 10 epochs; O1 is bad in session 2
wr = mktempdir()
wf = ["sub-01_ses-1.hdf", "sub-02_ses-1.hdf", "sub-02_ses-2.hdf", "sub-03_ses-1.hdf"]
wo = [keep_epoch(e; ep = x) for x in (1:4, 5:6, 7:10, 11:20)]
for (k, o) in enumerate(wo)
    o.data .+= 100k
    o.epochs.condition .= "a"
    k == 3 && (o.header.recording[:bad_channel][4] = true)
    save_neuro(o; file_name = joinpath(wr, wf[k]))
end
sw = study_create(wf; root = wr)
study_measure!(sw, :avg; ch = "all")
a = study_averages(sw, :avg)
w = study_averages(sw, :avg; weighted = true)
@test a.levels.n == w.levels.n == [3] && a.levels.n_epochs == w.levels.n_epochs == [20]
# the average of all epochs (without those of the bad channel)
pool(x) = dropdims(mean(cat((o.data for o in x)...; dims = 3); dims = 3); dims = 3)
@test w.data[1, 1:3, :] ≈ pool(wo)[1:3, :]
@test w.data[1, 4, :] ≈ pool(wo[[1, 2, 4]])[4, :]
@test !(a.data[1, 1, :] ≈ w.data[1, 1, :])
# weighted standard deviation over the subjects
sx = [pool(wo[1:1])[1, 1], pool(wo[2:3])[1, 1], pool(wo[4:4])[1, 1]]
sm = sum([4, 6, 10] .* sx) / 20
@test w.sd[1, 1, 1] ≈ sqrt(sum([4, 6, 10] .* (sx .- sm) .^ 2) / (20 - 152 / 20))
g = study_avg(sw; weighted = true)
@test g.data[:, :, 1] ≈ w.data[1, :, :] && g.header.recording[:nave] == 3
@test g.data[1:3, :, 3] ≈ pool(wo[2:3])[1:3, :]
@test study_avg(sw).data[:, :, 1] ≈ a.data[1, :, :]
@test occursin("weighted = true", g.history[1])
# averaged recordings: the numbers of averaged epochs, with and without the single epochs
for (k, o) in enumerate(wo)
    o = average_epochs(o)
    k > 2 && keep_epoch!(o; ep = 1)
    save_neuro(o; file_name = joinpath(wr, "avg-" * wf[k]))
end
sa = study_create("avg-" .* wf; root = wr, subject = ["01", "02", "02", "03"],
    session = ["1", "1", "2", "1"])
study_measure!(sa, :avg; ch = "all")
@test vec(sa.measures[:avg].n_epochs) == [4, 2, 4, 10]
@test study_averages(sa, :avg; weighted = true).data ≈ w.data

@info "Test: study_stats()"
x = st.measures[:avg].data
s01a, s01b = (x[1, 1, :, :] .+ x[2, 1, :, :]) ./ 2, (x[1, 2, :, :] .+ x[2, 2, :, :]) ./ 2
# between groups (p: 01, 03; c: 02, 04), one condition, no correction
r = study_stats(st, :avg; condition = "a", correction = :none)
gp = permutedims(cat(s01a, x[4, 1, :, :]; dims = 3), (3, 1, 2))
gc = permutedims(cat(x[3, 1, :, :], x[5, 1, :, :]; dims = 3), (3, 1, 2))
mt = mass_ttest(gp, gc)
@test r.test === :ttest && r.levels == ["p", "c"] && r.n == [2, 2]
@test isequal(r.stat, mt.t) && isequal(r.p, mt.p) && isequal(r.p_adj, mt.p)
@test size(r.stat) == (4, epoch_len(e)) && isempty(r.clusters)
# bad channel Fp2 of subject 03: one subject in group p, no test
@test all(isnan, r.stat[2, :])
r = study_stats(st, :avg; condition = "a", correction = :fdr)
@test isequal(r.p_adj, p_adjust(mt.p)) && r.mask == (.!isnan.(r.p_adj) .& (r.p_adj .< 0.05))
r = study_stats(st, :avg; condition = "a", correction = :bky)
@test isequal(r.p_adj, p_adjust(mt.p; method = :bky)) && r.correction === :bky
r = study_stats(st, :avg; condition = "a", levels = ["c", "p"], correction = :none)
@test isequal(r.stat, -mt.t)
# within subjects: conditions (paired)
r = study_stats(st, :avg; factor = :condition, correction = :none)
ya =
    permutedims(cat(s01a, x[3, 1, :, :], x[4, 1, :, :], x[5, 1, :, :]; dims = 3), (3, 1, 2))
yb =
    permutedims(cat(s01b, x[3, 2, :, :], x[4, 2, :, :], x[5, 2, :, :]; dims = 3), (3, 1, 2))
mt = mass_ttest(ya, yb; paired = true)
@test r.test === :ttest_paired && r.levels == ["a", "b"] && r.n == [4]
@test isequal(r.stat, mt.t)
r = study_stats(st, :avg; factor = :condition, group = "c", correction = :none)
@test r.n == [2]
# cluster-based permutation test
r = study_stats(st, :avg; factor = :condition, nperm = 100, rng = Random.Xoshiro(1),
    ch_adj = trues(4, 4))
@test r.correction === :cluster && isequal(r.stat, mt.t)
@test DataFrames.nrow(r.clusters) == maximum(r.cluster_id)
@test r.mask == (.!isnan.(r.p_adj) .& (r.p_adj .< 0.05))
# spectra in dB
r = study_stats(st, :psd; factor = :condition, correction = :none)
xp = 10 .* log10.(st.measures[:psd].data)
@test r.db &&
      r.stat[1, 3] ≈ mass_ttest(
    [(xp[1, 1, 1, 3] + xp[2, 1, 1, 3]) / 2; xp[3:5, 1, 1, 3]],
    [(xp[1, 2, 1, 3] + xp[2, 2, 1, 3]) / 2; xp[3:5, 2, 1, 3]]; paired = true).t[]
ri = study_stats(st, :itpc; factor = :condition, correction = :none)
@test size(ri.stat) == size(st.measures[:itpc].data)[3:end] && !ri.db
v = study_values(st, :itpc; ch = "Cz", flim = (4, 8), tlim = (0.5, 1.5))
@test DataFrames.nrow(v) == 8 && all(0 .<= v.value .<= 1)
r = study_stats(st, :tf; condition = "a", correction = :holm)
@test size(r.stat) == size(st.measures[:tf].data)[3:end]
# sessions: only subject 01 has two sessions
@test_throws ArgumentError study_stats(st, :avg; factor = :session, condition = "a")
@test_throws ArgumentError study_stats(st, :avg)
@test_throws ArgumentError study_stats(st, :avg; condition = "a", factor = :xyz)
@test_throws ArgumentError study_stats(st, :avg; condition = "a", levels = ["p"])
@test_throws ArgumentError study_stats(st, :avg; factor = :condition, condition = "a")
@test_throws ArgumentError study_stats(st, :avg; condition = "a", group = "p")
@test_throws ArgumentError study_stats(st, :avg; factor = :subject, condition = "a")

@info "Test: study_stats() mixed design (groups × visits)"
# 8 subjects (group p: m1–m4, group c: m5–m8) × visits 1–3 (m8 without visit 3);
# group p: the ERP at Cz increases from visit 2
mxs_root = mktempdir()
mxs_e = epoch(import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf")); ep_len = 2)
keep_channel!(mxs_e; ch = ["Fp1", "Fp2", "Cz", "O1"])
keep_epoch!(mxs_e; ep = 1:20)
mxs_e.epochs.condition = [isodd(i) ? "a" : "b" for i = 1:nepochs(mxs_e)]
mxs_cz = findfirst(==("Cz"), labels(mxs_e))
mxs_rng = Xoshiro(21)
mxs_files, mxs_subj, mxs_ses, mxs_grp = String[], String[], String[], String[]
for s = 1:8, v = 1:3
    s == 8 && v == 3 && continue
    local mxs_o, mxs_f
    mxs_o = deepcopy(mxs_e)
    mxs_o.data .= randn(mxs_rng, size(mxs_o.data)) .+ s / 4
    s <= 4 && v >= 2 && (mxs_o.data[mxs_cz, 100:200, :] .+= 3)
    mxs_f = "mx-$(s)_ses-$(v)_eeg.hdf"
    save_neuro(mxs_o; file_name = joinpath(mxs_root, mxs_f))
    push!(mxs_files, mxs_f)
    push!(mxs_subj, "m$s")
    push!(mxs_ses, "$v")
    push!(mxs_grp, s <= 4 ? "p" : "c")
end
mxs = study_create(mxs_files; subject = mxs_subj, session = mxs_ses, group = mxs_grp,
    root = mxs_root)
study_measure!(mxs, :avg; ch = "all")
mxs_m = mxs.measures[:avg]
mxs_ca = findfirst(==("a"), mxs_m.conditions)
# subjects × visits × channels × time points of condition c
function mxs_G(ss, vs, c)
    A = zeros(length(ss), length(vs), size(mxs_m.data)[3:end]...)
    for (i, s) in enumerate(ss), (j, v) in enumerate(vs)
        r = findfirst((mxs.design.subject .== "m$s") .& (mxs.design.session .== "$v"))
        A[i, j, :, :] = mxs_m.data[r, c, :, :]
    end
    return A
end
# 2 groups × 3 visits: F; m8 (no visit 3) left out
mxs_r = study_stats(mxs, :avg; factor = [:group, :session], condition = "a",
    correction = :none)
mxs_ref = mass_anova_mixed(mxs_G(1:4, 1:3, mxs_ca), mxs_G(5:7, 1:3, mxs_ca))
@test mxs_r.test === :anova_mixed && mxs_r.effect === :interaction
@test mxs_r.factor == [:group, :session] && mxs_r.levels == [["p", "c"], ["1", "2", "3"]]
@test mxs_r.n == [4, 3]
@test mxs_r.stat ≈ mxs_ref.interaction.f && mxs_r.p ≈ mxs_ref.interaction.p
# sphericity correction (default: Greenhouse-Geisser) of the F-tests of 3 visits
@test mxs_r.sphericity === :gg && mxs_r.eps ≈ mxs_ref.interaction.eps
@test study_stats(mxs, :avg; factor = [:group, :session], condition = "a",
    correction = :none, sphericity = :none).p ≈ mass_anova_mixed(mxs_G(1:4, 1:3, mxs_ca),
    mxs_G(5:7, 1:3, mxs_ca); sphericity = :none).interaction.p
# repeated-measures ANOVA of the visits of group p
mxs_rm = study_stats(mxs, :avg; factor = :session, group = "p", condition = "a",
    correction = :none, sphericity = :hf)
mxs_rmr = mass_anova_rm(mxs_G(1:4, 1:3, mxs_ca); sphericity = :hf)
@test mxs_rm.test === :anova_rm && mxs_rm.p ≈ mxs_rmr.p && mxs_rm.eps ≈ mxs_rmr.eps
@test_throws ArgumentError study_stats(mxs, :avg; factor = :session, condition = "a",
    sphericity = :xyz)
# 2 groups: the group effect has 1 degree of freedom (signed t, t² = F)
@test study_stats(mxs, :avg; factor = [:group, :session], effect = :group,
    condition = "a", correction = :none).stat .^ 2 ≈ mxs_ref.between.f
@test study_stats(mxs, :avg; factor = [:group, :session], effect = :session,
    condition = "a", correction = :none).stat ≈ mxs_ref.within.f
mxs_rr = study_stats(mxs, :avg; factor = [:session, :group], condition = "a",
    correction = :none)
@test mxs_rr.levels == [["1", "2", "3"], ["p", "c"]] && mxs_rr.stat ≈ mxs_r.stat
# 2 groups × 2 visits: signed t of the differences (visit 1 − visit 2), m8 included
mxs_d(ss) = mxs_G(ss, 1:1, mxs_ca)[:, 1, :, :] .- mxs_G(ss, 2:2, mxs_ca)[:, 1, :, :]
mxs_t = study_stats(mxs, :avg; factor = [:group, :session],
    levels = [String[], ["1", "2"]], condition = "a", correction = :none, tail = :left)
@test mxs_t.test === :ttest_mixed && mxs_t.n == [4, 4]
@test mxs_t.stat ≈ mass_ttest(mxs_d(1:4), mxs_d(5:8)).t
@test mxs_t.p ≈ mass_ttest(mxs_d(1:4), mxs_d(5:8); tail = :left).p
# cluster-based permutation test: the interaction at Cz
mxs_c = study_stats(mxs, :avg; factor = [:group, :session],
    levels = [String[], ["1", "2"]], condition = "a", nperm = 200, rng = Xoshiro(1))
@test mxs_c.clusters.p[1] < 0.05 && mxs_c.clusters.sign[1] == -1
@test mxs_m.labels[mxs_cz] == "Cz" && any(mxs_c.mask[mxs_cz, :])
@test !any(mxs_c.mask[setdiff(1:4, mxs_cz), :])
@test cluster_summary(mxs_c).channels[1] == "Cz"
@test mxs_c.sphericity === :none && all(mxs_c.eps .== 1)
@test NA._study_stats_label(mxs_r) == "group × session"
@test NA._study_stats_label(
    study_stats(mxs, :avg; factor = [:group, :session],
        effect = :session, condition = "a", correction = :none),
) == "session: 1, 2, 3"
@test NA._study_stats_t(mxs_c) && !NA._study_stats_t(mxs_r)
@test plot_study_stats(mxs_c) isa GLMakie.Figure
@test plot_study_stats(mxs_r) isa GLMakie.Figure
@test plot_study_clusters(mxs_c) isa GLMakie.Figure
@test plot(mxs, :avg; ch = "Cz", factor = :session, group = "p", condition = "a",
    stats = mxs_c) isa GLMakie.Figure
# groups × conditions at one visit
mxs_gc = study_stats(mxs, :avg; factor = [:group, :condition], session = "1",
    correction = :none)
mxs_dc(ss) = mxs_G(ss, 1:1, 1)[:, 1, :, :] .- mxs_G(ss, 1:1, 2)[:, 1, :, :]
@test mxs_gc.levels == [["p", "c"], mxs_m.conditions] && mxs_gc.test === :ttest_mixed
@test mxs_gc.stat ≈ mass_ttest(mxs_dc(1:4), mxs_dc(5:8)).t
# follow-up: the groups at visit 2
mxs_fu = study_stats(mxs, :avg; condition = "a", session = "2", correction = :none)
@test mxs_fu.n == [4, 4] && mxs_fu.effect === :group
@test mxs_fu.stat ≈ mass_ttest(mxs_G(1:4, 2:2, mxs_ca)[:, 1, :, :],
    mxs_G(5:8, 2:2, mxs_ca)[:, 1, :, :]).t
@test_throws ArgumentError study_stats(mxs, :avg; factor = [:session, :condition],
    condition = "a")
@test_throws ArgumentError study_stats(mxs, :avg; factor = [:group, :subject])
@test_throws ArgumentError study_stats(mxs, :avg; factor = [:subject, :session],
    condition = "a")
@test_throws ArgumentError study_stats(mxs, :avg; factor = [:group, :session],
    condition = "a", effect = :xyz)
@test_throws ArgumentError study_stats(mxs, :avg; factor = [:group, :session],
    condition = "a", levels = ["1", "2"])
@test_throws ArgumentError study_stats(mxs, :avg; factor = [:group, :session],
    condition = "a", group = "p")
@test_throws ArgumentError study_stats(mxs, :avg; factor = [:group, :session],
    condition = "a", tail = :right)
@test_throws ArgumentError study_stats(mxs, :avg; factor = [:group, :session],
    condition = "a", levels = [["p"], String[]])
@test_throws ArgumentError study_stats(mxs, :avg; factor = [:group, :condition],
    condition = "a")
@test_throws ArgumentError study_stats(mxs, :avg; factor = :session, condition = "a",
    session = "1")
@test_throws ArgumentError study_stats(mxs, :avg; condition = "a", session = "9")
@test_throws ArgumentError study_stats(mxs, :avg; condition = "a", effect = :interaction)
@test_throws ArgumentError study_stats(mxs, :avg; condition = "a",
    levels = [["p"], ["c"]])

@info "Test: study_stats() factorial designs, study_contrasts()"
# 8 subjects (2 groups × 2 sexes) × 2 visits × 4 conditions: stimulus (face, house) × attention
# (att, un); the ERP at Cz is larger for faces with attention
fd_root = mktempdir()
fd_cond = ["fa", "fu", "ha", "hu"]
fd_e = deepcopy(mxs_e)
fd_e.epochs.condition = [fd_cond[mod1(i, 4)] for i = 1:nepochs(fd_e)]
fd_rng = Xoshiro(31)
fd_files = String[]
fd_subj = ["m$s" for s = 1:8 for v = 1:2]
fd_grp = [s <= 4 ? "p" : "c" for s = 1:8 for v = 1:2]
for s = 1:8, v = 1:2
    local o, f
    o = deepcopy(fd_e)
    o.data .= randn(fd_rng, size(o.data)) .+ s / 4
    o.data[mxs_cz, 100:200, fd_e.epochs.condition .== "fa"] .+= 3
    f = "fd-$(s)_ses-$(v)_eeg.hdf"
    save_neuro(o; file_name = joinpath(fd_root, f))
    push!(fd_files, f)
end
fd = study_create(fd_files; subject = fd_subj, session = ["$v" for s = 1:8 for v = 1:2],
    group = fd_grp, root = fd_root)
fd.design.sex = [isodd(s) ? "f" : "m" for s = 1:8 for v = 1:2]
study_measure!(fd, :avg; ch = "all")
fd_m = fd.measures[:avg]
fd_cd = DataFrame(; condition = fd_cond, stimulus = ["face", "face", "house", "house"],
    attention = ["att", "un", "att", "un"])
# subjects × visits × attention × stimulus × channels × time points
fd_Y = zeros(8, 2, 2, 2, size(fd_m.data)[3:end]...)
for s = 1:8, v = 1:2, a = 1:2, b = 1:2
    c = findfirst(==(fd_cond[a + 2 * (b - 1)]), fd_m.conditions)
    fd_Y[s, v, a, b, :, :] = fd_m.data[2 * (s - 1) + v, c, :, :]
end
fd_M(x, d...) = dropdims(mean(x; dims = d); dims = d)
fd_kw = (; cond_design = fd_cd, correction = :none)
# within subjects: stimulus × attention (the visits are averaged)
fd_r = study_stats(fd, :avg; factor = [:stimulus, :attention], fd_kw...)
fd_d = fd_M(fd_Y, 2)
fd_t = mass_ttest(fd_d[:, 1, 1, :, :] .- fd_d[:, 2, 1, :, :],
    fd_d[:, 1, 2, :, :] .- fd_d[:, 2, 2, :, :]; paired = true)
@test fd_r.test === :ttest_factorial && fd_r.effect === :interaction && fd_r.n == [8]
@test fd_r.levels == [["face", "house"], ["att", "un"]]
@test fd_r.stat ≈ fd_t.t && fd_r.p ≈ fd_t.p
@test NA._study_stats_label(fd_r) == "stimulus × attention" && NA._study_stats_t(fd_r)
# main effect; levels in the given order
fd_r = study_stats(fd, :avg; factor = [:stimulus, :attention], effect = :attention,
    levels = [String[], ["un", "att"]], tail = :right, fd_kw...)
fd_t =
    mass_ttest(fd_M(fd_Y, 2, 4)[:, 2, :, :], fd_M(fd_Y, 2, 4)[:, 1, :, :]; paired = true,
        tail = :right)
@test fd_r.stat ≈ fd_t.t && fd_r.p ≈ fd_t.p && fd_r.effect === :attention
@test NA._study_stats_label(fd_r) == "attention: un vs att"
# one factor of the conditions, simple effect
fd_r = study_stats(fd, :avg; factor = :attention, fd_kw...)
@test fd_r.factor === :attention && fd_r.test === :ttest_paired
@test fd_r.stat ≈ mass_ttest(fd_M(fd_Y, 2, 4)[:, 1, :, :], fd_M(fd_Y, 2, 4)[:, 2, :, :];
    paired = true).t
fd_r = study_stats(fd, :avg; factor = :attention, at = (stimulus = "house", session = "2"),
    fd_kw...)
@test fd_r.stat ≈
      mass_ttest(fd_Y[:, 2, 1, 2, :, :], fd_Y[:, 2, 2, 2, :, :]; paired = true).t
@test NA._study_stats_label(fd_r) == "att vs un (stimulus: house, session: 2)"
# all factors: group × sex × visit × attention × stimulus
fd_b = (group = fd_grp[1:2:end], sex = fd.design.sex[1:2:end])
fd_a = mass_anova(fd_Y; between = fd_b, within = (session = 2, attention = 2, stimulus = 2))
fd_fs = [:group, :sex, :session, :attention, :stimulus]
for e in ([:group], [:sex, :attention], [:group, :session, :stimulus], fd_fs)
    local r = study_stats(fd, :avg; factor = fd_fs, effect = e, fd_kw...)
    @test r.stat .^ 2 ≈ fd_a[Symbol(join(e, "_x_"))].f
    @test r.p ≈ fd_a[Symbol(join(e, "_x_"))].p
    @test r.n == [2, 2, 2, 2] && r.levels[1:2] == [["p", "c"], ["f", "m"]]
end
# between-subject factors only (the conditions are averaged); order of the levels: sign
fd_r = study_stats(fd, :avg; factor = [:group, :sex], effect = :group, fd_kw...)
fd_q = study_stats(fd, :avg; factor = [:group, :sex], effect = :group,
    levels = [["c", "p"], String[]], fd_kw...)
@test fd_r.stat ≈ -fd_q.stat && fd_q.levels == [["c", "p"], ["f", "m"]]
@test fd_r.stat .^ 2 ≈ mass_anova(fd_M(fd_Y, 2, 3, 4); between = fd_b).group.f
# :condition as one factor of 4 levels: F, sphericity correction
fd_r = study_stats(fd, :avg; factor = [:session, :condition], effect = :condition,
    levels = [String[], fd_cond], correction = :fdr)
fd_w = mass_anova(reshape(fd_Y, 8, 2, 4, size(fd_Y)[5:end]...);
    within = (session = 2, condition = 4)).condition
@test fd_r.test === :anova_factorial && fd_r.stat ≈ fd_w.f && fd_r.p ≈ fd_w.p
@test fd_r.eps ≈ fd_w.eps && fd_r.p_adj ≈ p_adjust(fd_w.p)
# mixed design with a factor of the conditions
fd_r = study_stats(fd, :avg; factor = [:group, :attention], effect = :attention, fd_kw...)
@test fd_r.factor == [:group, :attention] && fd_r.effect === :attention
@test fd_r.stat .^ 2 ≈ mass_anova_mixed(fd_M(fd_Y, 2, 4)[1:4, :, :, :],
    fd_M(fd_Y, 2, 4)[5:8, :, :, :]).within.f
# permutation tests: the interaction at Cz
fd_r = study_stats(fd, :avg; factor = [:group, :stimulus, :attention],
    effect = [:stimulus, :attention], cond_design = fd_cd, nperm = 200, rng = Xoshiro(1))
@test any(fd_r.mask[mxs_cz, :]) && !any(fd_r.mask[setdiff(1:4, mxs_cz), :])
@test fd_r.effect == [:stimulus, :attention] && fd_r.clusters.sign[1] == 1
@test cluster_summary(fd_r).channels[1] == "Cz"
@test plot_study_stats(fd_r) isa GLMakie.Figure
@test any(
    study_stats(fd, :avg; factor = [:stimulus, :attention], cond_design = fd_cd,
        correction = :max, nperm = 255, rng = Xoshiro(1)).mask[
        mxs_cz,
        :,
    ],
)
# contrasts: the stimuli at each level of attention
fd_c = study_contrasts(fd, :avg; factor = :stimulus, by = :attention, cond_design = fd_cd,
    nperm = 200, rng = Xoshiro(1))
@test fd_c.contrasts.attention == ["att", "un"] && fd_c.contrasts.level1 == ["face", "face"]
@test fd_c.contrasts.p[1] < 0.05 && fd_c.contrasts.n_points[1] > 0
@test fd_c.contrasts.peak_channel[1] == "Cz" && fd_c.contrasts.peak[1] > 0
@test fd_c.contrasts.n1 == [8, 8]
fd_s = study_stats(fd, :avg; factor = :stimulus, at = (attention = "att",),
    cond_design = fd_cd, nperm = 200, rng = Xoshiro(1))
@test fd_c.stats[1].stat ≈ fd_s.stat
@test fd_c.stats[1].clusters.p ≈ min.(1, 2 .* fd_s.clusters.p)
@test all(s -> s.mask == (.!isnan.(s.p_adj) .& (s.p_adj .< 0.05)), fd_c.stats)
# pooled correction of 6 pairs of conditions × 2 groups
fd_c = study_contrasts(fd, :avg; factor = :condition, by = :group, correction = :holm)
@test nrow(fd_c.contrasts) == 12 && fd_c.contrasts.n1 == fill(4, 12)
@test stack([s.p_adj for s in fd_c.stats]) ≈
      p_adjust(stack([s.p for s in fd_c.stats]); method = :holm)
fd_c = study_contrasts(fd, :avg; factor = :group, by = [:sex, :session], condition = "fa",
    correction = :fdr, adjust = false)
@test nrow(fd_c.contrasts) == 4 && fd_c.contrasts.sex == ["f", "m", "f", "m"]
@test fd_c.stats[1].p_adj ≈ p_adjust(fd_c.stats[1].p)
# errors
fd_err = (
    (; factor = [:stimulus, :attention]),
    (; factor = [:stimulus, :condition], cond_design = fd_cd),
    (; factor = [:group, :sex]),
    (; factor = [:group, :group], condition = "fa"),
    (; factor = [:stimulus], cond_design = fd_cd),
    (; factor = :attention, cond_design = fd_cd, condition = "fa"),
    (; factor = :attention, cond_design = fd_cd, at = (attention = "att",)),
    (; factor = :attention, cond_design = fd_cd, at = (stimulus = "xyz",)),
    (; factor = :attention, cond_design = fd_cd, at = (xyz = "1",)),
    (; factor = :attention, cond_design = fd_cd[1:0, :]),
    (; factor = :attention, cond_design = fd_cd[[1, 1, 2], :]),
    (; factor = [:stimulus, :attention], cond_design = fd_cd[1:3, :]),
    (; factor = [:stimulus, :attention], cond_design = fd_cd, effect = :group),
    (;
        factor = [:stimulus, :attention],
        cond_design = fd_cd,
        levels = [["face"], String[]],
    ),
    (; factor = [:stimulus, :attention], cond_design = fd_cd, levels = ["face", "house"]),
    (; factor = [:stimulus, :attention], cond_design = fd_cd, group = "p"),
    (; factor = [:session, :condition], effect = :condition, tail = :right),
)
for kw in fd_err
    @test_throws ArgumentError study_stats(fd, :avg; correction = :none, kw...)
end
@test_throws ArgumentError study_contrasts(fd, :avg; factor = :group, by = :group,
    condition = "fa")
@test_throws ArgumentError study_contrasts(fd, :avg; factor = :xyz, condition = "fa")
@test_throws ArgumentError study_contrasts(fd, :avg; factor = :session, condition = "fa",
    group = "p")

@info "Test: study_stats() in time windows, frequency bands and selected channels"
# subjects × conditions × channels × time points (the visits are averaged)
wn_Y = permutedims(reshape(fd_M(fd_Y, 2), 8, 4, size(fd_Y)[5:end]...), (1, 2, 3, 4))
wn_t = fd_m.t
wn_kw = (; factor = :condition, levels = ["fa", "ha"], correction = :none)
wn_d(p) =
    mean(wn_Y[:, 1, :, p]; dims = 3)[:, :, 1] .- mean(wn_Y[:, 3, :, p]; dims = 3)[:, :, 1]
# windows: start ≤ t < end
wn_w = [(0.2, 0.5), (0.5, 0.9), (1.2, 1.5)]
wn_p = [findall(t -> a <= t < b, wn_t) for (a, b) in wn_w]
wn_r = study_stats(fd, :avg; windows = wn_w, wn_kw...)
@test size(wn_r.stat) == (4, 3) && wn_r.windows == wn_w && isempty(wn_r.bands)
@test wn_r.t ≈ [mean(wn_t[p]) for p in wn_p]
@test wn_r.stat ≈ reduce(hcat, [mass_ttest(wn_d(p)).t for p in wn_p])
@test wn_r.p ≈ reduce(hcat, [mass_ttest(wn_d(p)).p for p in wn_p])
# the same values as study_values()
wn_v = study_values(fd, :avg; ch = "Cz", tlim = (wn_t[wn_p[1][1]], wn_t[wn_p[1][end]]),
    condition = ["fa", "ha"])
@test wn_r.stat[mxs_cz, 1] ≈ mass_ttest(wn_v.value[wn_v.condition .== "fa"],
    wn_v.value[wn_v.condition .== "ha"]; paired = true).t[]
# time range, channels in the given order
wn_r = study_stats(fd, :avg; tlim = (0.2, 0.6), ch = ["Cz", "Fp1"], wn_kw...)
wn_s = findall(t -> 0.2 <= t <= 0.6, wn_t)
@test wn_r.labels == ["Cz", "Fp1"] && wn_r.t == wn_t[wn_s] && isempty(wn_r.windows)
@test wn_r.stat ≈ mass_ttest(wn_Y[:, 1, :, :] .- wn_Y[:, 3, :, :]).t[[mxs_cz, 1], wn_s]
# the correction uses only the tested points
wn_f = study_stats(fd, :avg; tlim = (0.2, 0.6), ch = ["Cz", "Fp1"], wn_kw...,
    correction = :bonferroni)
@test wn_f.p_adj ≈ min.(1, wn_r.p .* length(wn_r.p))
# downsampled: consecutive windows of 50 ms in the time range
wn_r = study_stats(fd, :avg; tlim = (0.2, 0.9), windows = 0.05, wn_kw...)
@test length(wn_r.t) == 14 && wn_r.windows[1][1] == 0.2 && wn_r.windows[end][2] ≈ 0.9
@test issorted(wn_r.t) && size(wn_r.stat) == (4, 14)
# permutation tests: channel adjacency of all or of the tested channels
wn_a = trues(4, 4)
wn_kc = (; factor = :condition, levels = ["fa", "ha"], nperm = 255, windows = 0.05)
wn_c = study_stats(fd, :avg; ch = ["Cz", "O1"], ch_adj = wn_a, rng = Xoshiro(1), wn_kc...)
@test wn_c.stat ≈ study_stats(fd, :avg; ch = ["Cz", "O1"], ch_adj = trues(2, 2),
    rng = Xoshiro(1), wn_kc...).stat
@test wn_c.clusters.p[1] < 0.05 && any(wn_c.mask[1, :])
# limits of the clusters: of their windows
wn_cs = cluster_summary(wn_c)
wn_i = findall(>(0), vec(any(wn_c.cluster_id .== wn_cs.id[1]; dims = 1)))
@test wn_cs.t_start[1] == wn_c.windows[wn_i[1]][1]
@test wn_cs.t_end[1] == wn_c.windows[wn_i[end]][2]
# result at the points of the measure
wn_g = NA._study_stats_grid(wn_c, fd_m)
@test size(wn_g.mask) == (4, length(wn_t)) && wn_g.labels == fd_m.labels
@test !any(wn_g.mask[1, :]) && all(isnan, wn_g.stat[1, :])
@test all(wn_g.mask[mxs_cz, findall(t -> wn_cs.t_start[1] <= t < wn_cs.t_end[1], wn_t)])
@test NA._study_stats_grid(fd_r, fd_m).stat == fd_r.stat
wn_v = study_values(fd, :avg; stats = wn_c, condition = "fa")
@test wn_v.n_points[1] == count(wn_g.cluster_id .== wn_cs.id[1])
# factorial and mixed designs, contrasts
wn_r = study_stats(fd, :avg; factor = [:stimulus, :attention], windows = wn_w, fd_kw...)
@test size(wn_r.stat) == (4, 3) && wn_r.windows == wn_w
@test study_stats(fd, :avg; factor = [:group, :session], condition = "fa", windows = wn_w,
    correction = :holm).windows == wn_w
wn_k = study_contrasts(fd, :avg; factor = :stimulus, by = :attention, cond_design = fd_cd,
    windows = wn_w, correction = :holm)
@test size(wn_k.stats[1].p_adj) == (4, 3) && wn_k.contrasts.p[1] < 0.05
# spectra: bands, power averaged in dB
study_measure!(fd, :psd; ch = "all")
wn_m = fd.measures[:psd]
wn_b = [(4, 8), (8, 13)]
wn_r = study_stats(fd, :psd; bands = wn_b, wn_kw...)
wn_v = study_values(fd, :psd; ch = "Cz",
    flim = extrema(Base.filter(f -> 4 <= f < 8, wn_m.f)), condition = ["fa", "ha"])
@test size(wn_r.stat) == (4, 2) && wn_r.bands == wn_b
@test wn_r.stat[mxs_cz, 1] ≈ mass_ttest(wn_v.value[wn_v.condition .== "fa"],
    wn_v.value[wn_v.condition .== "ha"]; paired = true).t[]
@test extrema(study_stats(fd, :psd; flim = (10, 20), wn_kw...).f) == (10, 20)
# time-frequency maps: bands × windows
study_measure!(fd, :tf; ch = ["Cz", "O1"], method = :mw)
wn_r = study_stats(fd, :tf; bands = wn_b, windows = wn_w, ch = "Cz", wn_kw...)
@test size(wn_r.stat) == (1, 2, 3) && wn_r.labels == ["Cz"]
@test wn_r.windows == wn_w && wn_r.bands == wn_b
wn_q = fd.measures[:tf]
wn_v = study_values(fd, :tf; ch = "Cz", condition = ["fa", "ha"],
    flim = extrema(Base.filter(f -> 8 <= f < 13, wn_q.f)),
    tlim = extrema(Base.filter(t -> 0.5 <= t < 0.9, wn_q.t)))
@test wn_r.stat[1, 2, 2] ≈ mass_ttest(wn_v.value[wn_v.condition .== "fa"],
    wn_v.value[wn_v.condition .== "ha"]; paired = true).t[]
@test size(study_stats(fd, :tf; tlim = (0.2, 0.9), flim = (8, 13), wn_kw...).stat, 1) == 2
# connectivity: selected pairs
study_measure!(fd, :fc; fun = :plv, ch = "all")
wn_l = fd.measures[:plv].labels[[2, 4]]
wn_r = study_stats(fd, :plv; ch = wn_l, wn_kw...)
@test wn_r.labels == wn_l && wn_r.pairs == fd.measures[:plv].pairs[[2, 4], :]
@test count(!isnan, fc_matrix(wn_r)) == 4
@test study_stats(fd, :plv; ch = wn_l, factor = :condition, levels = ["fa", "ha"],
    nperm = 50).correction === :cluster
# plots
wn_st = [
    study_stats(fd, :avg; windows = w, nperm = 255, rng = Xoshiro(1),
        factor = :condition,
        levels = ["fa", "ha"]) for w in (wn_w, 0.05)
]
for st in wn_st
    @test plot_study_stats(st) isa GLMakie.Figure
    @test plot_study_clusters(st) isa GLMakie.Figure
    @test plot(fd, :avg; ch = "Cz", factor = :condition, levels = ["fa", "ha"],
        stats = st) isa GLMakie.Figure
end
@test plot_study_stats(study_stats(fd, :psd; bands = wn_b, wn_kw...)) isa GLMakie.Figure
@test plot(fd, :psd; ch = "Cz", factor = :condition, levels = ["fa", "ha"],
    stats = study_stats(fd, :psd; bands = wn_b, wn_kw...)) isa GLMakie.Figure
@test plot_study_stats(study_stats(fd, :tf; bands = wn_b, windows = wn_w, wn_kw...);
    ch = "Cz") isa GLMakie.Figure
@test plot(fd, :tf; ch = "Cz", factor = :condition, levels = ["fa", "ha"],
    stats = study_stats(fd, :tf; bands = wn_b, windows = wn_w, wn_kw...)) isa GLMakie.Figure
@test NA._stats_points([1.0, 2.0], [(0.5, 1.5), (1.5, 2.5)]) ==
      (1:2, ["0.5–1.5", "1.5–2.5"])
@test NA._stats_points([1.0, 2.0], []) == ([1.0, 2.0], String[])
# errors
for kw in (
    (; flim = (1, 2)), (; bands = [(4, 8)]), (; windows = [(0.5, 0.2)]),
    (; windows = [(50, 60)]), (; windows = -1), (; windows = wn_w, tlim = (0, 1)),
    (; tlim = (1, 0)), (; tlim = (50, 60)), (; ch = "xyz"), (; ch = ["Cz", "Cz"]),
    (; ch = String[]),
)
    @test_throws ArgumentError study_stats(fd, :avg; wn_kw..., kw...)
end
@test_throws ArgumentError study_stats(fd, :psd; windows = wn_w, wn_kw...)
@test_throws ArgumentError study_stats(fd, :plv; tlim = (0, 1), wn_kw...)
@test_throws ArgumentError study_values(fd, :psd; stats = wn_c)

@info "Test: study_stats() with covariates"
# the design of the factorial tests, a covariate of each subject
cv_fd = deepcopy(fd)
cv_age = [23.0, 41, 35, 28, 52, 47, 31, 60]
cv_fd.design.age = [cv_age[s] for s = 1:8 for v = 1:2]
cv_fd.design.score = [s + 2.5 * v for s in [3, 1, 4, 1, 5, 9, 2, 6] for v = 1:2]
cv_Y = dropdims(mean(fd_Y; dims = 2); dims = 2)
cv_kw = (; correction = :none)
# regression: the Pearson correlation; the visits of each subject are averaged
cv_r = study_stats(cv_fd, :avg; covariates = :age, condition = "fa", cv_kw...)
cv_y = cv_Y[:, 1, 1, :, :]
@test cv_r.test === :regression && cv_r.effect === :age && cv_r.factor == Symbol[] &&
      cv_r.covariates == [:age] && cv_r.n == [8] && isempty(cv_r.levels)
@test vec(cv_r.r) ≈ vec(cor(cv_age, reshape(cv_y, 8, :)))
@test cv_r.p[3, 7] ≈ NA.HypothesisTests.pvalue(
    NA.HypothesisTests.CorrelationTest(cv_age, cv_y[:, 3, 7]),
)
@test vec(cv_r.slope) ≈ vec(cov(cv_age, reshape(cv_y, 8, :))) ./ var(cv_age)
@test NA._study_stats_label(cv_r) == "age"
# one group, one visit; partial correlation (the score of this visit)
cv_s = study_stats(cv_fd, :avg; covariates = [:age, :score], effect = :score,
    condition = "fa", session = "2", at = (group = "p",), cv_kw...)
cv_m = mass_anova(fd_Y[1:4, 2, 1, 1, :, :];
    covariates = (age = cv_age[1:4], score = [8.0, 6, 9, 6]))
@test cv_s.r ≈ cv_m.score.r && cv_s.p ≈ cv_m.score.p
@test NA._study_stats_label(cv_s) == "score (adjusted for age) (group: p)"
# ANCOVA and the slopes of the groups
cv_g = (group = fd_grp[1:2:end],)
cv_m = mass_anova(cv_y; between = cv_g, covariates = (age = cv_age,))
cv_a = study_stats(cv_fd, :avg; factor = :group, covariates = :age, condition = "fa",
    cv_kw...)
@test cv_a.test === :ttest_ancova && cv_a.effect === :group && cv_a.factor === :group &&
      cv_a.levels == ["p", "c"] && cv_a.n == [4, 4] && isempty(cv_a.r)
@test cv_a.stat .^ 2 ≈ cv_m.group.f && cv_a.p ≈ cv_m.group.p
@test NA._study_stats_label(cv_a) == "p vs c (adjusted for age)"
@test study_stats(cv_fd, :avg; factor = :group, covariates = :age, condition = "fa",
    levels = ["c", "p"], cv_kw...).stat ≈ -cv_a.stat
cv_a = study_stats(cv_fd, :avg; factor = :group, covariates = :age, condition = "fa",
    effect = [:group, :age], cv_kw...)
@test cv_a.stat .^ 2 ≈ cv_m.group_x_age.f && cv_a.slope ≈ cv_m.group_x_age.slope
@test NA._study_stats_label(cv_a) == "group × age"
# the difference between the conditions is related to the age
cv_d = study_stats(cv_fd, :avg; factor = :condition, levels = ["fa", "ha"],
    covariates = :age, effect = [:condition, :age], cv_kw...)
@test vec(cv_d.r) ≈
      vec(cor(cv_age, reshape(cv_Y[:, 1, 1, :, :] .- cv_Y[:, 1, 2, :, :], 8, :)))
# factors with more levels: F; design with several factors
cv_d = study_stats(cv_fd, :avg; factor = :condition, covariates = :age,
    effect = [:condition, :age], cv_kw...)
@test cv_d.test === :anova_ancova && isempty(cv_d.slope)
cv_d = study_stats(cv_fd, :avg; factor = [:group, :stimulus, :attention],
    covariates = :age, cond_design = fd_cd, effect = [:stimulus, :attention], cv_kw...)
cv_m = mass_anova(cv_Y; between = cv_g, within = (attention = 2, stimulus = 2),
    covariates = (age = cv_age,))
@test cv_d.stat .^ 2 ≈ cv_m.attention_x_stimulus.f && cv_d.effect == [:stimulus, :attention]
# permutation tests, contrasts adjusted for the covariate, windows
cv_d = study_stats(cv_fd, :avg; factor = :group, covariates = :age, condition = "fa",
    windows = 0.25, nperm = 50, rng = Xoshiro(1))
@test cv_d.test === :ttest_ancova && length(cv_d.null) == 50 && size(cv_d.stat, 2) == 8
cv_c = study_contrasts(cv_fd, :avg; factor = :group, by = :session, condition = "fa",
    covariates = :age, correction = :fdr)
@test all(==(:ttest_ancova), cv_c.contrasts.test) && cv_c.contrasts.n1 == [4, 4]
# subjects without a value are left out
cv_m = deepcopy(cv_fd)
cv_m.design.age = [s == 2 ? missing : cv_age[s] for s = 1:8 for v = 1:2]
cv_s = study_stats(cv_m, :avg; covariates = :age, condition = "fa", cv_kw...)
@test cv_s.n == [7] &&
      vec(cv_s.r) ≈ vec(cor(cv_age[[1; 3:8]], reshape(cv_y[[1; 3:8], :, :], 7, :)))
# plots
@test plot_study_stats(cv_r; value = :r, gui = false) isa GLMakie.Figure
@test plot_study_stats(cv_r; value = :slope, gui = false) isa GLMakie.Figure
@test plot_study_stats(cv_a; gui = false) isa GLMakie.Figure
@test plot(cv_fd, :covariate, :avg; covariate = :age, condition = "fa",
    stats = merge(cv_r, (mask = cv_r.p .<= minimum(cv_r.p),)), gui = false) isa
      GLMakie.Figure
@test_throws ArgumentError plot_study_stats(cv_d; value = :r, gui = false)
@test_throws ArgumentError plot_study_stats(fd_r; value = :slope, gui = false)
# functional connectivity: matrix of the correlations
study_measure!(cv_fd, :fc; fun = :plv, ch = "all")
cv_f = study_stats(cv_fd, :plv; covariates = :age, condition = "fa", cv_kw...)
@test size(fc_matrix(cv_f; value = :r)) == (4, 4)
# errors
for kw in (
    (; covariates = :xyz), (; covariates = :sex), (; covariates = :subject),
    (; covariates = [:age, :score]), (; covariates = [:age, :age]),
    (; covariates = :age, factor = :age), (; covariates = :age, effect = :group),
    (; covariates = :age, group = "p"), (; factor = Symbol[]),
    (; covariates = [:age, :score], effect = [:age, :score]),
)
    @test_throws ArgumentError study_stats(cv_fd, :avg; condition = "fa", cv_kw..., kw...)
end
@test_throws ArgumentError study_stats(cv_fd, :avg; covariates = :age, cv_kw...)

@info "Test: study_stats(; model = :lmm)"
# the design of the factorial tests, the second visit of subject 2 is missing
lm_fd = deepcopy(fd)
lm_fd.design.score = [s + 2.5 * v for s in [3, 1, 4, 1, 5, 9, 2, 6] for v = 1:2]
lm_fd.design.drug = [isodd(s + v) ? "a" : "b" for s = 1:8 for v = 1:2]
lm_fd.design.include[4] = false
lm_i = setdiff(1:16, 4)
lm_d = lm_fd.design[lm_i, :]
lm_X = fd_m.data[lm_i, :, :, :]
lm_kw = (; model = :lmm, correction = :none)
lm_ref(Y; f...) = mass_lmm(Y; subject = lm_d.subject, f...)
# groups × visits
r = study_stats(lm_fd, :avg; factor = [:group, :session], condition = "fa", lm_kw...)
lm_q = lm_ref(lm_X[:, 1, :, :]; factors = (g = lm_d.group, s = lm_d.session))
@test r.test === :ttest_lmm && r.effect === :interaction &&
      r.levels == [["p", "c"], ["1", "2"]]
@test r.n == [4, 4, 3, 4] && r.n_subjects == 8
@test r.stat .^ 2 ≈ lm_q.g_x_s.f && r.p ≈ lm_q.g_x_s.p && r.df2 ≈ lm_q.g_x_s.df2
@test r.est ≈ lm_q.g_x_s.est && r.se ≈ lm_q.g_x_s.se && r.icc ≈ lm_q.g_x_s.icc
@test isempty(r.slope) && isempty(r.r) && isempty(r.d_scale)
@test NA._study_stats_label(r) == "group × session" && NA._study_stats_t(r)
# visits in the other order
r = study_stats(lm_fd, :avg; factor = :session, condition = "fa", lm_kw...)
@test r.levels == ["1", "2"] && r.n == [8, 7] && r.factor === :session
@test r.est ≈ lm_ref(lm_X[:, 1, :, :]; factors = (s = lm_d.session,)).s.est
@test study_stats(lm_fd, :avg; factor = :session, condition = "fa", levels = ["2", "1"],
    lm_kw...).est ≈ -r.est
@test study_stats(lm_fd, :avg; factor = :session, condition = "fa", group = "p",
    lm_kw...).n == [4, 3]
# a factor and a covariate that change between the recordings
r = study_stats(
    lm_fd,
    :avg;
    factor = :drug,
    covariates = :score,
    condition = "fa",
    lm_kw...,
)
lm_q = lm_ref(lm_X[:, 1, :, :]; factors = (d = lm_d.drug,), covariates = (c = lm_d.score,))
@test r.p ≈ lm_q.d.p && abs.(r.est) ≈ abs.(lm_q.d.est)
@test NA._study_stats_label(r) == "$(r.levels[1]) vs $(r.levels[2]) (adjusted for score)"
r = study_stats(lm_fd, :avg; covariates = :score, condition = "fa", lm_kw...)
lm_q = lm_ref(lm_X[:, 1, :, :]; covariates = (c = lm_d.score,))
@test r.slope ≈ lm_q.c.est && r.p ≈ lm_q.c.p && r.n == [15] && r.effect === :score
# conditions: their mean, or the difference if the effect includes them
r = study_stats(lm_fd, :avg; factor = [:stimulus, :attention, :group], effect = :group,
    cond_design = fd_cd, lm_kw...)
lm_q = lm_ref(dropdims(mean(lm_X; dims = 2); dims = 2); factors = (g = lm_d.group,))
@test r.est ≈ lm_q.g.est && r.p ≈ lm_q.g.p
r = study_stats(lm_fd, :avg; factor = [:stimulus, :group], effect = :stimulus,
    cond_design = fd_cd, lm_kw...)
lm_Y = (lm_X[:, 1, :, :] .+ lm_X[:, 2, :, :] .- lm_X[:, 3, :, :] .- lm_X[:, 4, :, :]) ./ 2
lm_q = lm_ref(lm_Y; factors = (g = lm_d.group,))
@test r.est ≈ lm_q.intercept.est && r.p ≈ lm_q.intercept.p
r = study_stats(lm_fd, :avg; factor = :condition, levels = ["fa", "ha"],
    covariates = :score, effect = [:condition, :score], lm_kw...)
lm_q = lm_ref(lm_X[:, 1, :, :] .- lm_X[:, 3, :, :]; covariates = (c = lm_d.score,))
@test r.slope ≈ lm_q.c.est && r.effect == [:condition, :score]
# permutation tests, summaries, plots, contrasts
for c in (:cluster, :max, :tfce, :fdr)
    local q = study_stats(lm_fd, :avg; factor = :condition, levels = ["fa", "ha"],
        model = :lmm, correction = c, nperm = 200, rng = Xoshiro(1))
    @test q.test === :ttest_lmm && count(q.mask[mxs_cz, 100:200]) > 50
    @test q.exact == (c !== :fdr) && length(q.null) == (c === :fdr ? 0 : 127)
    @test "Cz" in cluster_summary(q).channels
    @test plot_study_stats(q; gui = false) isa GLMakie.Figure
end
@test plot_study_stats(r; value = :slope, gui = false) isa GLMakie.Figure
@test_throws ArgumentError plot_study_stats(r; value = :g, gui = false)
@test_throws ArgumentError effect_size(r)
lm_c = study_contrasts(lm_fd, :avg; factor = :session, by = :group, condition = "fa",
    model = :lmm, correction = :fdr)
@test lm_c.contrasts.test == [:ttest_lmm, :ttest_lmm] && lm_c.contrasts.n2 == [3, 4]
# recordings without a value are left out
lm_m = deepcopy(lm_fd)
lm_m.design.score = [i == 7 ? missing : x for (i, x) in enumerate(lm_fd.design.score)]
@test study_stats(lm_m, :avg; covariates = :score, condition = "fa", lm_kw...).n == [14]
# errors
for kw in (
    (; factor = :condition), (; factor = :group), (; factor = :group, equal_var = false),
    (; factor = :xyz, condition = "fa"), (; factor = :subject, condition = "fa"),
    (; factor = :group, session = "1", condition = "fa"),
    (; factor = :group, group = "p", condition = "fa"),
    (; factor = :session, levels = ["1", "3"], condition = "fa"),
    (; factor = :session, levels = ["1"], condition = "fa"),
    (; factor = [:group, :session], effect = :age, condition = "fa"),
    (; covariates = :sex, condition = "fa"),
)
    @test_throws ArgumentError study_stats(lm_fd, :avg; lm_kw..., kw...)
end
@test_throws ArgumentError study_stats(lm_fd, :avg; model = :xyz, condition = "fa")

@info "Test: study_stats(; weights), study_contrasts(; contrasts)"
ct_kw = (; correction = :none)
ct_y(c) = cv_Y[:, c == "fa" || c == "ha" ? 1 : 2, c[1] == 'f' ? 1 : 2, :, :]
# one condition against the mean of two others
r = study_stats(fd, :avg; factor = :condition, levels = ["fa", "fu", "ha"],
    weights = (condition = [2, -1, -1],), ct_kw...)
ct_t = mass_ttest(ct_y("fa") .- (ct_y("fu") .+ ct_y("ha")) ./ 2)
@test r.test === :ttest_contrast && r.stat ≈ ct_t.t && r.p ≈ ct_t.p && r.n == [8]
@test r.weights.condition ≈ [1, -0.5, -0.5] && r.effect === :condition
@test NA._study_stats_t(r) &&
      NA._study_stats_label(r) == "contrast fa (1.0), fu (-0.5), ha (-0.5)"
@test effect_size(r).type === :g
# the contrast differs between the groups
r = study_stats(fd, :avg; factor = [:group, :condition],
    levels = [String[], ["fa", "fu", "ha"]], weights = (condition = [2, -1, -1],),
    ct_kw...)
ct_d = ct_y("fa") .- (ct_y("fu") .+ ct_y("ha")) ./ 2
@test r.stat ≈ mass_ttest(ct_d[1:4, :, :], ct_d[5:8, :, :]).t && r.effect === :interaction
@test r.test === :ttest_contrast && r.n == [4, 4]
# an effect without weights
@test study_stats(fd, :avg; factor = [:group, :condition], effect = :group,
    weights = (condition = [1, 1, -1, -1],), ct_kw...).test === :ttest_factorial
# linear mixed model: the difference of the conditions of each recording
r = study_stats(lm_fd, :avg; factor = :condition, levels = ["fa", "fu", "ha"],
    weights = (condition = [2, -1, -1],), model = :lmm, ct_kw...)
lm_q = lm_ref(lm_X[:, 1, :, :] .- (lm_X[:, 2, :, :] .+ lm_X[:, 3, :, :]) ./ 2).intercept
@test r.est ≈ lm_q.est && r.p ≈ lm_q.p && r.test === :ttest_lmm
# contrasts: each level against the others, trend, given weights
r = study_contrasts(fd, :avg; factor = :condition, contrasts = :others, by = :group,
    correction = :holm)
@test nrow(r.contrasts) == 8 &&
      r.contrasts.contrast[1:2] == ["fa vs others", "fu vs others"]
@test r.contrasts.n == fill(4, 8) && all(==(:ttest_contrast), r.contrasts.test)
ct_d = ct_y("fa") .- (ct_y("fu") .+ ct_y("ha") .+ ct_y("hu")) ./ 3
@test r.stats[1].stat ≈ mass_ttest(ct_d[1:4, :, :]).t
@test stack([s.p_adj for s in r.stats]) ≈
      p_adjust(stack([s.p for s in r.stats]); method = :holm)
@test NA._study_stats_label(r.stats[1]) == "fa vs others (group: p)"
r = study_contrasts(fd, :avg; factor = :condition, levels = ["ha", "fu", "fa"],
    contrasts = ["a" => [-3, 1, 2], "pair" => [-1, 0, 1]], ct_kw...)
@test r.contrasts.contrast == ["a", "pair"] &&
      r.contrasts.test == [:ttest_contrast, :ttest_paired]
@test r.stats[2].stat ≈ mass_ttest(ct_y("fa"), ct_y("ha"); paired = true).t
@test r.stats[1].stat ≈ mass_ttest((ct_y("fu") .+ 2 .* ct_y("fa")) ./ 3 .- ct_y("ha")).t
@test study_contrasts(fd, :avg; factor = :condition, levels = ["ha", "fu", "fa"],
    contrasts = :trend, ct_kw...).stats[1].stat ≈ r.stats[2].stat
# between subjects
ct_fd = deepcopy(fd)
ct_fd.design.site = [["x", "y", "z", "x", "y", "z", "x", "y"][s] for s = 1:8 for v = 1:2]
r = study_contrasts(
    ct_fd,
    :avg;
    factor = :site,
    condition = "fa",
    contrasts = :others,
    ct_kw...,
)
ct_m = mass_anova(ct_y("fa"); between = (g = ["x", "y", "z", "x", "y", "z", "x", "y"],),
    weights = (g = [1, -0.5, -0.5],))
@test r.stats[1].stat .^ 2 ≈ ct_m.g.f && r.contrasts.n == [8, 8, 8]
# permutation tests, plots
r = study_contrasts(fd, :avg; factor = :condition, contrasts = :others, nperm = 200,
    rng = Xoshiro(1))
@test r.contrasts.p[1] < 0.05 && r.contrasts.peak_channel[1] == "Cz" &&
      r.contrasts.peak[1] > 0
@test plot_study_stats(r.stats[1]; gui = false) isa GLMakie.Figure
# errors
for c in (:xyz, ["a" => [1, 1, -1, 0]], ["a" => [1, -1]],
    ["a" => [1, 0, 0, -1], "a" => [0, 1, 0, -1]],
    Pair{String, Vector{Int64}}[])
    @test_throws ArgumentError study_contrasts(
        fd,
        :avg;
        factor = :condition,
        contrasts = c,
        ct_kw...,
    )
end
@test_throws ArgumentError study_contrasts(fd, :avg; factor = :condition,
    weights = (condition = [1, 0, 0, -1],), ct_kw...)
@test_throws ArgumentError study_stats(fd, :avg; factor = :condition,
    weights = (group = [1, -1],), ct_kw...)
@test_throws ArgumentError study_stats(fd, :avg; factor = :condition, equal_var = false,
    weights = (condition = [1, 0, 0, -1],), ct_kw...)

@info "Test: effect_size() of study_stats() and study_avg_stats()"
# d of every test: as from the data
es_kw = (; correction = :none)
es_M = dropdims(mean(fd_Y; dims = (2, 3, 4)); dims = (2, 3, 4))
es_y(a, b) = cv_Y[:, a, b, :, :]
es_s = study_stats(cv_fd, :avg; factor = :condition, levels = ["fa", "ha"], es_kw...)
es_e = effect_size(es_s)
@test es_e.type === :g && es_e.es ≈ effect_size(es_y(1, 1), es_y(1, 2); paired = true).es
@test es_e.lo ≈ effect_size(es_y(1, 1), es_y(1, 2); paired = true).lo
@test all(==(7), es_s.df2) && all(==(1), es_s.df1)
es_s = study_stats(cv_fd, :avg; factor = :group, condition = "fa", es_kw...)
@test effect_size(es_s; type = :d).es ≈
      effect_size(es_y(1, 1)[1:4, :, :], es_y(1, 1)[5:8, :, :]; type = :d).es
# permutation test: the same
@test effect_size(
    study_stats(cv_fd, :avg; factor = :group, condition = "fa", nperm = 10,
        correction = :max),
).es ≈ effect_size(es_s).es
# mixed design: group, visit, interaction (d of the differences)
es_v(v) = fd_Y[:, v, 1, 1, :, :]
for (e, x, y, p) in (
    (:group, (es_v(1) .+ es_v(2))[1:4, :, :], (es_v(1) .+ es_v(2))[5:8, :, :], false),
    (:interaction, (es_v(1) .- es_v(2))[1:4, :, :], (es_v(1) .- es_v(2))[5:8, :, :], false),
)
    local s = study_stats(cv_fd, :avg; factor = [:group, :session], effect = e,
        condition = "fa", es_kw...)
    @test s.test === :ttest_mixed &&
          effect_size(s; type = :d).es ≈
          effect_size(x, y; type = :d).es
end
# factorial design, the main effect of a within-subject factor: d of the differences
es_s = study_stats(cv_fd, :avg; factor = [:stimulus, :attention], effect = :attention,
    cond_design = fd_cd, es_kw...)
@test effect_size(es_s).es ≈
      effect_size(es_y(1, 1) .+ es_y(1, 2), es_y(2, 1) .+ es_y(2, 2); paired = true).es
# F-tests, covariates
es_s = study_stats(cv_fd, :avg; factor = :condition, es_kw...)
es_e = effect_size(es_s)
@test es_e.type === :eta2 && es_e.es ≈ es_s.stat .* 3 ./ (es_s.stat .* 3 .+ 21) &&
      isempty(es_s.d_scale)
@test effect_size(cv_r).es == cv_r.r && effect_size(cv_r).type === :r
@test effect_size(cv_r; type = :eta2).es ≈ cv_r.r .^ 2
@test_throws ArgumentError effect_size(cv_r; type = :g)
# contrasts; measures of the averaged responses
@test effect_size(cv_c.stats[1]).type === :g
es_a = study_avg_stats(cv_fd; measure = :mean, ch = "Cz", factor = :condition,
    levels = ["fa", "ha"])
es_v2 = [es_a.values.value[es_a.values.level .== l] for l in ("fa", "ha")]
@test effect_size(es_a).es ≈ effect_size(es_v2...; paired = true).es[]
@test effect_size(study_avg_stats(cv_fd; measure = :mean, ch = "Cz")).type === :eta2
# plots, matrix of the connections
for v in (:d, :g, :eta2)
    @test plot_study_stats(cv_c.stats[1]; value = v, gui = false) isa GLMakie.Figure
end
@test_throws ArgumentError plot_study_stats(es_s; value = :g, gui = false)
@test fc_matrix(cv_f; value = :eta2) ≈ fc_matrix(cv_f; value = :r) .^ 2 nans = true

@info "Test: save_study() / load_study()"
sf = joinpath(root, "study.hdf")
save_study(st; file_name = sf)
@test_throws ArgumentError save_study(st; file_name = sf)
@test_throws ArgumentError save_study(st; file_name = joinpath(root, "study.jld2"))
s8 = load_study(sf)
@test s8.name == "test" && s8.notes == "n" && s8.root == st.root && s8.design == st.design
@test s8.history == st.history
@test sort(collect(keys(s8.measures))) == [:avg, :erds, :itpc, :psd, :tf]
@test isequal(s8.measures[:avg].data, st.measures[:avg].data)
@test s8.measures[:psd].params == st.measures[:psd].params
# HDF5 encoding: measures and design restored with their types
@test isequal(s8.measures, st.measures)
# the measure :avg was :erp in studies of v0.28.0 and older
let so = deepcopy(st), f = joinpath(root, "study_old.hdf")
    so.measures[:erp] = merge(pop!(so.measures, :avg), (kind = :erp,))
    save_study(so; file_name = f)
    @test isequal(load_study(f).measures, st.measures)
end
# the old name of the measure, until version 0.30
if NA._VER < v"0.30-"
    @test isequal(study_averages(st, :erp).data, study_averages(st, :avg).data)
    @test study_values(st, :erp; ch = "Cz") == study_values(st, :avg; ch = "Cz")
end
@test typeof(s8.measures[:tf]) == typeof(st.measures[:tf])
@test eltype.(eachcol(s8.design)) == eltype.(eachcol(st.design))
# root layout of files saved with JLD2 by NeuroAnalyzer before v0.26.12 → clear error
f_jld2 = joinpath(root, "legacy_jld2.hdf")
NA.HDF5.h5open(f_jld2, "w") do h
    NA.HDF5.create_group(h, "_types")
    return h["single_stored_object"] = zeros(UInt8, 1)
end
@test_throws "not supported" load_study(f_jld2)
# measures are still up to date
nh = length(s8.history)
study_measure!(s8, :psd; ch = "all", flim = (0, 40))
@test length(s8.history) == nh
# moved study
s9 = load_study(sf; root = root)
@test s9.root == abspath(root)
@test_throws ArgumentError load_study(joinpath(root, files[1]))
@test_throws ArgumentError load_neuro(sf)

@info "Test: plot(study, :avg)"
x = st.measures[:avg].data
m_erp = st.measures[:avg]
d_erp, i_erp = NA._study_measure_rows(st, m_erp)
# conditions (within subjects): subject 01 = mean of its 2 sessions
lv, S, subj = NA._study_level_avgs(
    m_erp, d_erp, i_erp, [1]; factor = :condition, levels = nothing,
    condition = nothing,
    group = nothing,
)
@test lv == ["a", "b"] && subj[1] == ["01", "02", "03", "04"]
@test S[1][1, :] ≈ (x[1, 1, 1, :] .+ x[2, 1, 1, :]) ./ 2
@test S[2][3, :] ≈ x[4, 2, 1, :]
# groups (between subjects), region of interest: mean of Fp1 and Fp2; Fp2 is bad in 03
lv, S, subj = NA._study_level_avgs(
    m_erp, d_erp, i_erp, [1, 2]; factor = :group, levels = ["c", "p"], condition = "a",
    group = nothing,
)
@test lv == ["c", "p"] && subj == [["02", "04"], ["01", "03"]]
@test S[1][1, :] ≈ (x[3, 1, 1, :] .+ x[3, 1, 2, :]) ./ 2
@test S[2][2, :] ≈ x[4, 1, 1, :]
# grand average and bands
g = NA._ga_band(S[1], :ci95)
@test g.m ≈ vec(mean(S[1]; dims = 1)) && g.n == 2
@test g.ul .- g.m ≈ vec(std(S[1]; dims = 1)) ./ sqrt(2) .* 12.706204736174698 rtol = 1e-6
g = NA._ga_band(S[1], :se)
@test g.ul .- g.m ≈ vec(std(S[1]; dims = 1)) ./ sqrt(2)
g = NA._ga_band(S[1], :sd)
@test g.ul .- g.m ≈ vec(std(S[1]; dims = 1))
@test NA._true_runs([false, true, true, false, true]) == [(2, 3), (5, 5)]
# plots
@test plot(st, :avg; ch = "Fp1") isa GLMakie.Figure
@test plot(st, :avg; ch = ["Fp1", "Fp2"], factor = :group, condition = "a",
    subjects = true, diff = true, band = :se) isa GLMakie.Figure
r = study_stats(st, :avg; factor = :condition, correction = :none)
@test plot(st, :avg; ch = "Cz", diff = true, stats = r, yrev = true, mono = true) isa
      GLMakie.Figure
@test plot(st, :avg; ch = "Cz", factor = :session, condition = "a") isa GLMakie.Figure
@test plot(st, :avg; ch = "Cz", factor = :group, condition = "a", band = :sd,
    diff = true) isa GLMakie.Figure
@test plot(st, :psd; ch = "Cz", band = :sd, diff = true) isa GLMakie.Figure
@test_throws ArgumentError plot(st, :avg; ch = "X")
@test_throws ArgumentError plot(st, :avg; ch = "Cz", factor = :group)
@test_throws ArgumentError plot(st, :avg; ch = "Cz", levels = ["a", "z"])
@test_throws ArgumentError plot(st, :avg; ch = "Cz", factor = :group, condition = "a",
    levels = ["p"], diff = true)
@test_throws ArgumentError plot(st, :avg; ch = "Cz", stats = (kind = :psd,))

# small plots at the channel locations
l_tp = import_locs(joinpath(testfiles_path, "locs", "standard-10-20-cap19-elmiko.ced"))
p = plot(st, :avg; ch = "all", type = :topo, locs = l_tp, diff = true, stats = r,
    band = :none, gui = false)
A_tp = [
    NA._study_level_avgs(
        m_erp, d_erp, i_erp, [c]; factor = :condition, levels = nothing,
        condition = nothing, group = nothing,
    ) for c in eachindex(m_erp.labels)
]
ga_tp = [vec(mean(s; dims = 1)) for (_, S, _) in A_tp for s in S]
gd_tp = [vec(mean(S[1] .- S[2]; dims = 1)) for (_, S, _) in A_tp]
y_tp = extrema(NA._axes(p)[2].finallimits[])[2][2]
@test y_tp ≈ 1.2 * maximum(x -> maximum(abs, x), vcat(ga_tp, gd_tp)) rtol = 1e-5
@test plot(st, :avg; ch = ["Fp1", "Cz"], type = :topo, locs = l_tp, factor = :group,
    condition = "a", subjects = true, diff = true, ylim = :channel, yrev = true,
    mono = true, gui = false) isa GLMakie.Figure
# legend: names too long for it; significant points below the scale if it is full
for (n, name, gd) in ((2, "long name "^20, true), (12, "a", false))
    g_tp = [(m = [1.0, 2.0], ll = [0.5, 1.0], ul = [1.5, 3.0], n = 3) for _ = 1:n]
    f = NA._plot_group_topo(
        NA._locs_unit(l_tp[1:2, :]), [0.0, 1.0], [g_tp, g_tp];
        labels = ["$name$k" for k = 1:n], short = "group",
        gd = gd ? [g_tp[1], g_tp[1]] : nothing, gd_label = "$name − $name",
        sig = trues(2, 2), gui = false,
    )
    txt = [
        [e.label[] for e in l.entrygroups[][1][2]] for
        l in f.content if l isa NA.GLMakie.Legend
    ]
    if gd
        @test txt ==
              [["group 1 (n = 3)", "group 2 (n = 3)", "group 1 − group 2", "significant"]]
    else
        @test length(txt) == 2 && ["significant"] in txt && maximum(length, txt) == 12
    end
end
# the channel is bad in one of the two subjects of a group: no difference
g = NA._level_diff([S[1], S[1][1:1, :]], [["1", "2"], ["1"]], false, :se; strict = false)
@test all(isnan, g.m)
g = NA._level_diff([S[1], 2 .* S[1]], [["1", "2"], ["2", "1"]], true, :none)
@test g.m ≈ vec(S[1][1, :] .- 2 .* S[1][2, :] .+ S[1][2, :] .- 2 .* S[1][1, :]) ./ 2
@test_throws ArgumentError plot(st, :avg; ch = "Fp1", type = :x)
@test_throws ArgumentError plot(
    st, :avg; ch = "Fp1", type = :topo, locs = l_tp[l_tp.label .== "Cz", :], gui = false,
)

@info "Test: plot(study, :psd)"
m_psd = st.measures[:psd]
d_psd, i_psd = NA._study_measure_rows(st, m_psd)
lv, S, subj = NA._study_level_avgs(
    m_psd, d_psd, i_psd, [3]; factor = :condition, levels = ["b"], condition = nothing,
    group = nothing, db = true,
)
@test S[1][3, :] ≈ 10 .* log10.(m_psd.data[4, 2, 3, :])
@test plot(st, :psd; ch = "Cz") isa GLMakie.Figure
rp = study_stats(st, :psd; factor = :condition, correction = :none)
@test plot(st, :psd; ch = ["Fp1", "Cz"], diff = true, stats = rp, band = :ci95,
    subjects = true, flim = (1, 30), frq = :log, mono = true) isa
      GLMakie.Figure
@test plot(st, :psd; ch = "Cz", factor = :group, condition = "a", diff = true,
    db = false) isa GLMakie.Figure
@test_throws ArgumentError plot(st, :psd; ch = "X")
@test_throws ArgumentError plot(st, :psd; ch = "Cz", frq = :x)
@test_throws ArgumentError plot(st, :psd; ch = "Cz", flim = (30, 1))
@test_throws ArgumentError plot(st, :psd; ch = "Cz", stats = r)
@test_throws ArgumentError plot(st, :psd; ch = "Cz", diff = true, levels = ["a"])

@info "Test: plot(study, :tf)"
@test plot(st, :tf; ch = "Cz") isa GLMakie.Figure
rt = study_stats(st, :tf; factor = :condition, correction = :none)
@test plot(st, :tf; ch = ["Fp1", "Cz"], diff = true, stats = rt, bl = (0, 0.5),
    flim = (2, 30), tlim = (0.25, 1.75), mono = true) isa GLMakie.Figure
@test plot(st, :tf; ch = "Cz", factor = :group, condition = "a", diff = true,
    db = false) isa GLMakie.Figure
@test_throws ArgumentError plot(st, :tf; ch = "O1")
@test_throws ArgumentError plot(st, :tf; ch = "Cz", flim = (30, 2))
@test_throws ArgumentError plot(st, :tf; ch = "Cz", bl = (5, 6))
@test_throws ArgumentError plot(st, :tf; ch = "Cz", stats = rp)
@test_throws ArgumentError plot(st, :tf; ch = "Cz", diff = true, levels = ["a"])

@info "Test: plot(study, :itpc)"
@test plot(st, :itpc; ch = "Cz") isa GLMakie.Figure
ri = study_stats(st, :itpc; factor = :condition, correction = :none)
@test plot(st, :itpc; ch = ["Fp1", "Cz"], diff = true, stats = ri, bl = (0, 0.5),
    flim = (4, 16), tlim = (0.2, 1.8)) isa GLMakie.Figure
@test plot(st, :itpc; ch = "Cz", factor = :group, condition = "a") isa GLMakie.Figure
@test plot_study_stats(ri; ch = "Cz") isa GLMakie.Figure
@test plot(st, :values, :itpc; ch = "Cz", flim = (4, 8)) isa GLMakie.Figure
@test_throws ArgumentError plot(st, :itpc; ch = "O1")
@test_throws ArgumentError plot(st, :itpc; ch = "Cz", stats = rt)

@info "Test: plot(study, :erds)"
@test plot(st, :erds; ch = "Cz") isa GLMakie.Figure
re = study_stats(st, :erds; factor = :condition, correction = :none)
@test size(re.stat) == size(st.measures[:erds].data)[3:end] && !re.db
@test plot(st, :erds; ch = ["Fp1", "Cz"], diff = true, stats = re, flim = (4, 16),
    tlim = (0.2, 1.8)) isa GLMakie.Figure
@test plot(st, :erds; ch = "Cz", factor = :group, condition = "a") isa GLMakie.Figure
@test plot_study_stats(re; ch = "Cz") isa GLMakie.Figure
@test plot(st, :values, :erds; ch = "Cz", flim = (8, 12), tlim = (0.5, 1.5)) isa
      GLMakie.Figure
v = study_values(st, :erds; ch = "Cz", flim = (8, 12), tlim = (0.5, 1.5))
@test all(isfinite, v.value)
a = study_averages(st, :erds)
@test size(a.data) == (4, 2, size(st.measures[:erds].data)[4:5]...) && !a.db
@test_throws ArgumentError plot(st, :erds; ch = "O1")
@test_throws ArgumentError plot(st, :erds; ch = "Cz", stats = rt)

@info "Test: cluster_summary(), plot_study_clusters()"
rc = study_stats(st, :avg; factor = :condition, nperm = 100, rng = Random.Xoshiro(1),
    ch_adj = trues(4, 4))
# 4 subjects: 8 different permutations (exact test)
@test length(rc.null) == 7 && rc.exact && isfinite(rc.threshold)
cs = cluster_summary(rc)
@test cs.id == rc.clusters.id && cs.mass ≈ rc.clusters.mass
for c in eachrow(cs)
    local pts
    pts = findall(==(c.id), rc.cluster_id)
    @test c.t_start == rc.t[minimum(p[2] for p in pts)]
    @test c.n_channels == length(unique(p[1] for p in pts))
    @test abs(c.peak) == maximum(abs(rc.stat[p]) for p in pts)
    @test c.significant == any(rc.mask[pts])
end
@test !(:f_start in propertynames(cs))
@test plot_study_clusters(rc) isa GLMakie.Figure
@test plot_study_clusters(rc; n = 2, mono = true) isa GLMakie.Figure
rct = study_stats(st, :tf; factor = :condition, nperm = 50, rng = Random.Xoshiro(1))
cst = cluster_summary(rct)
@test :f_start in propertynames(cst) && :t_start in propertynames(cst)
@test plot_study_clusters(rct) isa GLMakie.Figure
rcn = study_stats(st, :avg; factor = :condition, correction = :none)
@test isempty(rcn.null) && isnan(rcn.threshold)
@test_throws ArgumentError plot_study_clusters(rcn)
@test_throws ArgumentError cluster_summary((a = 1,))
@test_throws ArgumentError cluster_summary(rc; ch_adj = trues(4, 4))
@test_throws ArgumentError plot_study_clusters(rc; n = 0)

@info "Test: study_stats(; correction = :max)"
rm = study_stats(st, :avg; factor = :condition, correction = :max, nperm = 100,
    rng = Random.Xoshiro(1))
rn = study_stats(st, :avg; factor = :condition, correction = :none)
@test rm.correction === :max && isequal(rm.stat, rn.stat) && isequal(rm.p, rn.p)
@test isequal(rm.mask, .!isnan.(rm.p_adj) .& (rm.p_adj .< 0.05)) && length(rm.null) == 7
@test rm.exact && !rn.exact && isempty(rn.null)
@test rm.mask == (abs.(rm.stat) .> rm.threshold)
@test DataFrames.nrow(rm.clusters) == 0 && rm.sphericity === :none
@test plot_study_stats(rm; value = :p_adj) isa GLMakie.Figure
# between subjects, functional connectivity is tested in the same way
rm = study_stats(st, :avg; condition = "a", levels = ["p", "c"], correction = :max,
    tail = :right, nperm = 50, rng = Random.Xoshiro(1))
@test rm.test === :ttest && size(rm.p_adj) == size(rm.stat)

@info "Test: study_stats(; equal_var = false)"
# (one subject of the group p without data of the channel Fp2)
we_m = mass_ttest(gp, gc; equal_var = false)
r = study_stats(st, :avg; condition = "a", levels = ["p", "c"], correction = :none,
    equal_var = false)
@test r.test === :ttest_welch && isequal(r.stat, we_m.t) && isequal(r.p, we_m.p)
@test isequal(r.df2, we_m.df)
we_g = effect_size(gp, gc; equal_var = false)
@test isequal(effect_size(r).es, we_g.es) && isequal(effect_size(r).lo, we_g.lo)
@test_throws ArgumentError effect_size(r; type = :eta2)
for c in (:cluster, :max, :tfce, :fdr)
    rw = study_stats(st, :avg; condition = "a", levels = ["p", "c"], correction = c,
        equal_var = false, nperm = 20, rng = Random.Xoshiro(1))
    @test rw.test === :ttest_welch && isequal(rw.stat, we_m.t) && isequal(rw.p, we_m.p)
    @test cluster_summary(rw) isa DataFrame
end
@test plot_study_stats(r) isa GLMakie.Figure
@test plot_study_stats(r; value = :g) isa GLMakie.Figure
r = study_contrasts(st, :avg; factor = :group, condition = "a", correction = :none,
    equal_var = false)
@test r.contrasts.test == [:ttest_welch]
# only two groups
@test_throws ArgumentError study_stats(st, :avg; factor = :condition, equal_var = false)
@test_throws ArgumentError study_stats(
    st, :avg; factor = [:group, :condition], equal_var = false,
)

@info "Test: study_stats(; correction = :tfce)"
rt_ = study_stats(st, :avg; factor = :condition, correction = :tfce, nperm = 100,
    rng = Random.Xoshiro(1))
@test rt_.correction === :tfce && isequal(rt_.stat, rn.stat) && rt_.sphericity === :none
@test size(rt_.tfce) == size(rt_.stat) && rt_.mask == (abs.(rt_.tfce) .> rt_.threshold)
@test isempty(rn.tfce) && isempty(rm.tfce)
@test plot_study_stats(rt_; value = :tfce) isa GLMakie.Figure
@test_throws ArgumentError plot_study_stats(rn; value = :tfce)
@test DataFrames.nrow(cluster_summary(rt_)) >= Int64(any(rt_.mask))
# regions of significant points of the other corrections: Cz 12-20 (+), Fp2 5-6 (-) and 15-18 (+),
# the points of O1 are not in p_adj
rg = merge(
    rn,
    (stat = zeros(4, 30), mask = falses(4, 30), p_adj = ones(4, 30),
        labels = ["Fp1", "Fp2",
            "Cz", "O1"], t = collect(1.0:30) ./ 100),
)
rg.stat[3, 12:20] .= 3
rg.stat[3, 14] = 5
rg.stat[2, 5:6] .= -4
rg.stat[2, 15:18] .= 2.5
rg.stat[4, 2] = NaN
rg.mask .= abs.(rg.stat) .> 2
rg.p_adj[rg.mask] .= 0.04
rg.p_adj[3, 14] = 0.001
rs = cluster_summary(rg)
@test rs.id == 1:3 && rs.channels == ["Cz", "Fp2", "Fp2"] && rs.sign == [1, 1, -1]
@test rs.size == [9, 4, 2] && rs.p == [0.001, 0.04, 0.04] && all(rs.significant)
@test rs.t_start == [0.12, 0.15, 0.05] && rs.t_end == [0.2, 0.18, 0.06]
@test rs.peak[1] == 5 && rs.peak_t[1] == 0.14 && rs.mass[1] ≈ 29
# adjacent channels: one region, separate regions for the other sign
rs = cluster_summary(rg; ch_adj = trues(4, 4))
@test rs.channels == ["Fp2, Cz", "Fp2"] && rs.size == [13, 2] && rs.n_channels == [2, 1]
@test_throws ArgumentError cluster_summary(rg; ch_adj = trues(3, 3))
rg.mask .= false
@test DataFrames.nrow(cluster_summary(rg)) == 0
@test propertynames(cluster_summary(rg)) == propertynames(cs)
# frequency × time; connections are tested with the functional connectivity
rs = cluster_summary(study_stats(st, :tf; factor = :condition, correction = :none))
@test :f_start in propertynames(rs) && :peak_t in propertynames(rs)

@info "Test: plot_study_stats()"
lbl = ["O1", "Fp1-avg", "Cz", "T3", "Fz", "F4", "F7", "P3", "EOG", "Pz", "F3"]
@test lbl[NA._region_order(lbl)] ==
      ["Fp1-avg", "F7", "F3", "Fz", "F4", "Cz", "T3", "P3", "Pz", "O1", "EOG"]
@test NA._channel_region("C4")[1] == "central"
@test NA._channel_region("ECG")[1] == "other"
r = study_stats(st, :avg; factor = :condition, correction = :none)
@test plot_study_stats(r) isa GLMakie.Figure
@test plot_study_stats(r; value = :p, sig = :both, order = :none, mono = true) isa
      GLMakie.Figure
r3 = study_stats(st, :avg; condition = "a", levels = ["p", "c"], correction = :fdr)
@test plot_study_stats(r3; value = :p_adj, sig = :dim) isa GLMakie.Figure
@test_throws ArgumentError plot_study_stats((a = 1,))
@test_throws ArgumentError plot_study_stats(r; value = :x)
@test_throws ArgumentError plot_study_stats(r; ch = "Cz")

@info "Test: plot(study, :topo)"
# subject averages of the levels (all channels)
lv, A, subj = NA._study_level_data(
    m_erp, d_erp, i_erp; factor = :group, levels = ["c", "p"], condition = "a",
    group = nothing,
)
@test lv == ["c", "p"] && subj == [["02", "04"], ["01", "03"]]
@test size(A[1]) == (2, 4, length(m_erp.t))
@test A[2][1, :, :] ≈ (x[1, 1, :, :] .+ x[2, 1, :, :]) ./ 2
@test all(isnan, A[2][2, 2, :])
r = study_stats(st, :avg; factor = :condition, correction = :none)
# (the locations of the test recording have no coordinates)
@test_throws ArgumentError plot(st, :topo)
l1020 = import_locs(joinpath(testfiles_path, "locs", "standard-10-20-cap19-elmiko.ced"))
@test plot(st, :topo; locs = l1020) isa GLMakie.Figure
@test plot(
    st, :topo;
    diff = true,
    stats = r,
    width = 0.5,
    lim = (0, 1),
    locs = l1020,
) isa
      GLMakie.Figure
@test plot(st, :topo; factor = :group, condition = "a", windows = [(0, 0.2), (0.5, 1)],
    diff = true, mono = true, locs = l1020) isa GLMakie.Figure
rp = study_stats(st, :psd; factor = :condition, correction = :none)
@test plot(st, :topo, :psd; windows = [(4, 8), (8, 13)], stats = rp, locs = l1020) isa
      GLMakie.Figure
@test_throws ArgumentError plot(st, :topo, :tf)
@test_throws ArgumentError plot(st, :topo; stats = rp)
@test_throws ArgumentError plot(st, :topo; diff = true, levels = ["a"])
@test_throws ArgumentError plot(st, :topo; windows = [(0.5, 0.2)])
@test_throws ArgumentError plot(st, :topo; windows = [(5, 6)])
@test_throws ArgumentError plot(st, :topo; windows = [(0, 0.2)], width = 0.1)
@test_throws ArgumentError plot(st, :topo; condition = "a")

@info "Test: study_values()"
tw = (0.2, 0.4)
ti = (m_erp.t .>= 0.2) .& (m_erp.t .<= 0.4)
v = study_values(st, :avg; ch = ["Fp1", "Fp2"], tlim = tw)
@test propertynames(v) == [:subject, :group, :condition, :value, :n_points, :age]
@test nrow(v) == 8 && v.condition == repeat(["a", "b"]; inner = 4)
@test v.subject == repeat(["01", "02", "03", "04"], 2) &&
      v.age == repeat([30, 40, 50, 60], 2)
# subject 01: mean of its 2 sessions; subject 03: Fp2 is bad
@test v.value[1] ≈ mean((x[1, 1, 1:2, ti] .+ x[2, 1, 1:2, ti]) ./ 2)
@test v.n_points[1] == 2 * count(ti)
@test v.value[3] ≈ mean(x[4, 1, 1, ti]) && v.n_points[3] == count(ti)
vs = study_values(st, :avg; ch = "Cz", condition = "b", sessions = true)
@test nrow(vs) == 5 && vs.session == st.design.session
@test vs.value[2] ≈ mean(x[2, 2, findfirst(==("Cz"), m_erp.labels), :])
fi = (m_psd.f .>= 8) .& (m_psd.f .<= 13)
cz = findfirst(==("Cz"), m_psd.labels)
vp = study_values(st, :psd; ch = "Cz", flim = (8, 13), condition = "a")
@test vp.value[2] ≈ mean(10 .* log10.(m_psd.data[3, 1, cz, fi]))
@test study_values(st, :psd; ch = "Cz", flim = (8, 13), condition = "a", db = false).value[2] ≈
      mean(m_psd.data[3, 1, cz, fi])
vt = study_values(st, :tf; ch = "Cz", flim = (5, 20), tlim = (0.5, 1.5))
@test nrow(vt) == 8 && all(isfinite, vt.value)
# points of a cluster (default: the smallest p-value)
id = rc.clusters.id[argmin(rc.clusters.p)]
vc = study_values(st, :avg; stats = rc)
@test vc.value[4] ≈ mean(x[5, 1, :, :][rc.cluster_id .== id])
@test study_values(st, :avg; stats = rc, cluster = rc.clusters.id[end]).value[4] ≈
      mean(x[5, 1, :, :][rc.cluster_id .== rc.clusters.id[end]])
@test_throws ArgumentError study_values(st, :avg; stats = rc, cluster = 999)
@test_throws ArgumentError study_values(st, :avg; stats = rc, ch = "Cz")
@test_throws ArgumentError study_values(st, :psd; stats = rc)
@test_throws ArgumentError study_values(st, :avg; cluster = 1)
@test_throws ArgumentError study_values(st, :avg; stats = rcn, cluster = 1)
@test_throws ArgumentError study_values(st, :psd; tlim = (0, 1))
@test_throws ArgumentError study_values(st, :avg; flim = (1, 2))
@test_throws ArgumentError study_values(st, :avg; tlim = (5, 6))
@test_throws ArgumentError study_values(st, :avg; tlim = (0.4, 0.2))
@test_throws ArgumentError study_values(st, :avg; ch = "X")
@test_throws ArgumentError study_values(st, :avg; condition = "z")

@info "Test: plot(study, :values), plot(study, :covariate)"
@test plot(st, :values, :avg; ch = "Cz", tlim = tw) isa GLMakie.Figure
@test plot(st, :values, :avg; stats = rc, factor = :group, condition = "a",
    type = :violin, mono = true) isa GLMakie.Figure
@test plot(st, :values, :psd; ch = "Cz", flim = (8, 13), factor = :session,
    condition = "a", type = :strip) isa GLMakie.Figure
@test plot(st, :values, :tf; ch = "Cz", group = "p", lines = false,
    levels = ["b", "a"]) isa GLMakie.Figure
@test_throws ArgumentError plot(st, :values, :avg; type = :x)
@test_throws ArgumentError plot(st, :values, :avg; factor = :group)
@test_throws ArgumentError plot(st, :values, :avg; factor = :group, condition = "a",
    group = "p")
@test_throws ArgumentError plot(st, :values, :avg; condition = "a")
@test_throws ArgumentError plot(st, :values, :avg; levels = ["z"])
@test_throws ArgumentError plot(st, :values, :avg; factor = :x, condition = "a")
@test plot(st, :covariate, :avg; covariate = :age, ch = "Cz", condition = "a") isa
      GLMakie.Figure
@test plot(st, :covariate, :psd; covariate = :age, flim = (8, 13), condition = "b",
    by = nothing, mono = true) isa GLMakie.Figure
@test plot(st, :covariate, :avg; covariate = :age, stats = rc, condition = "a",
    group = "p") isa GLMakie.Figure
@test_throws ArgumentError plot(st, :covariate, :avg; covariate = :age)
@test_throws ArgumentError plot(
    st, :covariate,
    :avg;
    covariate = :group,
    condition = "a",
)
@test_throws ArgumentError plot(st, :covariate, :avg; covariate = :x, condition = "a")
@test_throws ArgumentError plot(st, :covariate, :avg; covariate = :age, condition = "a",
    by = :x)

@info "Test: study_overview(), plot(study, :overview)"
ov = study_overview(st)
@test ov.conditions == ["a", "b"] && ov.labels == ["Fp1", "Fp2", "O1", "Cz"]
# subject 02: 1 rejected epoch of condition "a"; subject 03: Fp2 bad
@test ov.recordings.epochs == [20, 20, 19, 20, 20] &&
      ov.recordings.rejected == [0, 0, 1, 0, 0]
@test ov.recordings.n_bad == [0, 0, 0, 1, 0] && ov.recordings.bad_channels[4] == "Fp2"
@test all(ov.recordings.ok)
@test ov.bad == ((1:5) .== 4) .& ([1 2 3 4] .== 2)
@test nrow(ov.epochs) == 10 && ov.epochs.condition[1:2] == ["a", "b"]
@test ov.epochs.n_epochs[5:6] == [9, 10] && ov.epochs.n_rejected[5:6] == [1, 0]
# artifacts of the rejected epochs (here not known)
@test nrow(ov.artifacts) == 10 && all(==("other"), ov.artifacts.artifact)
@test ov.artifacts.n_epochs == [0, 0, 0, 0, 1, 0, 0, 0, 0, 0]
@test ov.artifacts.subject == ov.epochs.subject &&
      ov.artifacts.condition == ov.epochs.condition
s10 = deepcopy(st)
s10.design.include[2] = false
@test nrow(study_overview(s10; all = false).recordings) == 4
@test study_overview(s10).recordings.include == [true, false, true, true, true]
@test plot(st, :overview) isa GLMakie.Figure
@test plot(s10, :overview; all_channels = true, mono = true) isa GLMakie.Figure
@test plot_study_overview(study_overview(s10; all = false); title = "x") isa GLMakie.Figure
@test_throws ArgumentError plot_study_overview((a = 1,))
# default: overview; unknown plots, missing and unexpected measures
@test plot(s10; gui = false) isa GLMakie.Figure
@test_throws ArgumentError plot(st, :x)
@test_throws "A measure must be given" plot(st, :values)
@test_throws "A measure must be given" plot(st, :covariate)
@test_throws "has no argument kind" plot(st, :psd, :avg; ch = "Cz")

@info "Test: study plots: values under the mouse cursor"
hover_label(ax) = filter(x -> x isa GLMakie.TextLabel, ax.scene.plots)
# text of the readout with the cursor at (x, y) of an axis, `nothing` if it is hidden
function hover_at(fig, x, y; ax = NA._axes(fig)[1])
    GLMakie.Makie.update_state_before_display!(fig)
    lim = ax.finallimits[]
    sc = (ax.xscale[], ax.yscale[])
    lo, hi = [map((f, v) -> f(v), sc, Tuple(q)) for q in extrema(lim)]
    pos = (map((f, v) -> f(v), sc, (x, y)) .- lo) ./ (hi .- lo)
    ax.yreversed[] && (pos = (pos[1], 1 - pos[2]))
    vp = ax.scene.viewport[]
    GLMakie.events(fig).window_area[] = GLMakie.Rect2i(0, 0, size(fig.scene)...)
    GLMakie.events(fig).mouseposition[] = Tuple(Float64.(vp.origin .+ pos .* vp.widths))
    tl = only(hover_label(ax))
    return tl.visible[] ? tl.text[] : nothing
end
no_hover(p) = all(ax -> isempty(hover_label(ax)), NA._axes(p))
cz = findfirst(==("Cz"), m_erp.labels)
_, S_h, _ = NA._study_level_avgs(
    m_erp, d_erp, i_erp, [cz]; factor = :condition, levels = nothing,
    condition = nothing, group = nothing,
)
k = 100
for yrev in (false, true)
    local p
    p = plot(st, :avg; ch = "Cz", yrev = yrev, subjects = true, diff = true)
    for (i, l) in enumerate(["a", "b"])
        v_h = mean(S_h[i][:, k])
        q = hover_at(p, m_erp.t[k], v_h)
        @test startswith(q, l) && occursin("\n$(NA._hover_pos(m_erp.t[k], "s"))\n", q) &&
              occursin("\n$(NA._hover_value(v_h, "μV"))", q)
    end
end
@test no_hover(plot(st, :avg; ch = "Cz", gui = false))
p = plot(st, :psd; ch = "Cz", frq = :log, flim = (1, 30))
@test occursin(r"^[ab].*\n10\.0 Hz\n.+ dB", hover_at(p, 10, 0))
@test no_hover(plot(st, :psd; ch = "Cz", gui = false))
# one readout per map: levels and the difference
for k in (:tf, :itpc, :erds)
    local p, axs
    p = plot(st, k; ch = "Cz", diff = true)
    axs = NA._axes(p)
    @test length(axs) == 3
    @test all(ax -> occursin(r"^.+ Hz\n.+ s\n", hover_at(p, 1, 10; ax = ax)), axs)
    @test no_hover(plot(st, k; ch = "Cz", gui = false))
end
p = plot_study_stats(r)
@test occursin(r"^(Fp1|Fp2|O1|Cz)\n.+ s\n", hover_at(p, 0.5, 2))
@test occursin(r"^10\.0 Hz\n.+ s\n", hover_at(plot_study_stats(rt; ch = "Cz"), 1, 10))
@test no_hover(plot_study_stats(r; gui = false))
# points of the subjects
df_h = study_values(st, :avg; ch = "Cz", tlim = tw, condition = "a")
p = plot(st, :covariate, :avg; covariate = :age, ch = "Cz", tlim = tw, condition = "a")
for i = 1:nrow(df_h)
    @test startswith(
        hover_at(p, df_h.age[i], df_h.value[i]),
        "$(df_h.subject[i])\nage: $(df_h.age[i])\n" *
        NA._hover_value(df_h.value[i], ""),
    )
end
p = plot(st, :values, :avg; ch = "Cz", tlim = tw)
sc_h = [q[1][] for q in NA._axes(p)[1].scene.plots if q isa GLMakie.Scatter][1:2]
for pts in sc_h, q in pts
    @test occursin(r"^0[1-4]\n", hover_at(p, q...))
end
@test no_hover(plot(st, :values, :avg; ch = "Cz", gui = false))
# number of epochs: subject 02 has 9 epochs of condition "a"
p = plot(st, :overview)
q = [hover_at(p, x, y) for x = 1:3, y = 1:4]
@test "02" in first.(split.(filter(!isnothing, q), "\n"))
@test count(v -> !isnothing(v) && startswith(v, "02\n") && endswith(v, "\n9 epochs"), q) ==
      1
@test no_hover(plot(st, :overview; gui = false))

@info "Test: functional connectivity and correlation of studies (:fc, :cor)"
sfc = deepcopy(st)
study_measure!(sfc, :fc; ch = "all", fun = :plv)
mfc = sfc.measures[:plv]
@test mfc.kind === :fc && mfc.fun === :plv && mfc.layout === :sym
@test size(mfc.data) == (5, 2, 6, 1)
@test mfc.pairs == [1 2; 1 3; 1 4; 2 3; 2 4; 3 4]
@test mfc.channels == ["Fp1", "Fp2", "O1", "Cz"]
@test mfc.labels[1] == "Fp1 – Fp2" && all(==(""), mfc.unit)
# the mean of plv() over the epochs of the condition
o1 = load_neuro(study_files(sfc)[1])
pv1 = dropdims(
    mean(plv(keep_epoch(o1; ep = get_epochs(o1; condition = "a")); ch = "all").pv;
        dims = 3); dims = 3)
@test mfc.data[1, 1, :, 1] ≈ [pv1[mfc.pairs[k, 1], mfc.pairs[k, 2]] for k = 1:6]
# subject 03: Fp2 bad → pairs with Fp2 are NaN
@test isnan.(mfc.data[4, 1, :, 1]) == [true, false, false, true, true, false]
# cached; name; arguments of the FC function; directed and CFC pair layouts
nh = length(sfc.history)
study_measure!(sfc, :fc; ch = "all", fun = :plv)
@test length(sfc.history) == nh
study_measure!(sfc, :fc; ch = "all", fun = :wpli, name = :wpli_d, debiased = true)
@test haskey(sfc.measures, :wpli_d) && !haskey(sfc.measures, :wpli)
@test sfc.measures[:wpli_d].params.debiased
study_measure!(sfc, :fc; ch = "all", fun = :dpli)
@test sfc.measures[:dpli].layout === :dir && size(sfc.measures[:dpli].pairs, 1) == 12
study_measure!(sfc, :fc; ch = ["Fp1", "Cz"], fun = :ppc, flo = (4, 8), fhi = (16, 32),
    across_epochs = true, debiased = true)
@test sfc.measures[:ppc].labels == ["Fp1 – Fp1", "Fp1 – Cz", "Cz – Fp1", "Cz – Cz"]
@test_throws ArgumentError study_measure!(sfc, :fc; ch = "all")
@test_throws ArgumentError study_measure!(sfc, :fc; ch = "all", fun = :xyz)
@test_throws ArgumentError study_measure!(sfc, :fc; ch = "all", fun = :plv, foo = 1)
@test_throws ArgumentError study_measure!(sfc, :fc; ch = "all", fun = :plv, name = :psd)
@test_throws ArgumentError study_measure!(sfc, :fc; ch = "all", fun = :plv,
    exclude_bad_channels = true)
@test_throws ArgumentError study_measure!(sfc, :fc; ch = "Cz", fun = :plv)
@test_throws ArgumentError study_measure!(sfc, :avg; ch = "all", fun = :plv)
@test_throws ArgumentError study_stats(sfc, :wpli)
# TFCE with pair adjacency
rfc = study_stats(sfc, :plv; factor = :condition, correction = :tfce, nperm = 20,
    rng = Random.Xoshiro(1))
@test size(rfc.tfce) == size(rfc.stat) == (6, 1)
# statistics: one test per pair; cluster test with pair adjacency (network-based statistic)
rfc = study_stats(sfc, :plv; factor = :condition, correction = :fdr)
@test DataFrames.nrow(cluster_summary(rfc)) <= count(rfc.mask)
@test rfc.kind === :fc && rfc.measure === :plv && size(rfc.stat) == (6, 1)
@test rfc.pairs == mfc.pairs && rfc.labels == mfc.labels
rfc = study_stats(sfc, :plv; factor = :condition, nperm = 50, rng = Random.Xoshiro(1))
@test size(rfc.cluster_id) == (6, 1) && DataFrames.nrow(cluster_summary(rfc)) >= 0
@test pair_adjacency([1 2; 1 3; 2 3; 3 4]) ==
      [0 1 1 0; 1 0 1 1; 1 1 0 1; 0 1 1 0]
@test_throws ArgumentError pair_adjacency([1 2 3])
# channel × channel matrices
fm = fc_matrix(rfc)
@test size(fm) == (4, 4) && all(isnan, [fm[i, i] for i = 1:4])
@test isequal(fm, permutedims(fm))
@test isequal(fm[1, 2], rfc.stat[1, 1])
@test isequal(fc_matrix([1.0, 2.0], [1 2; 2 1], 2; symmetric = false), [NaN 1.0; 2.0 NaN])
@test_throws ArgumentError fc_matrix([1.0], [1 2; 2 1], 2)
@test_throws ArgumentError fc_matrix(
    study_stats(st, :avg; condition = "a", correction = :none),
)
afc = study_averages(sfc, :wpli_d)
@test afc.kind === :fc && afc.measure === :wpli_d && size(afc.data) == (4, 6, 1)
@test fc_matrix(afc; value = :data, level = 2)[1, 3] == afc.data[2, 2, 1]
# subject-level values of pairs
vfc = study_values(sfc, :plv; ch = ["Fp1 – O1", "Fp1 – Cz"])
@test all(==(2), vfc.n_points)
@test vfc.value[1] ≈ mean(mfc.data[1:2, 1, 2:3, 1])
@test_throws ArgumentError study_values(sfc, :plv; ch = "Fp1")
@test_throws ArgumentError study_values(sfc, :plv; tlim = (0, 1))
@test plot(sfc, :values, :plv; ch = "Fp1 – Cz") isa GLMakie.Figure
@test plot(sfc, :covariate, :plv; covariate = :age, condition = "a") isa GLMakie.Figure
@test_throws ArgumentError plot_study_stats(rfc)
@test_throws ArgumentError plot_study_clusters(rfc)
# measures over frequencies (coherence: two-object function, all epochs at once)
study_measure!(sfc, :fc; ch = "all", fun = :coherence, flim = (1, 30))
mco = sfc.measures[:coherence]
@test size(mco.data, 3) == 6 && size(mco.data, 4) == length(mco.f) > 1 && isempty(mco.t)
o1a = keep_epoch(o1; ep = get_epochs(o1; condition = "a"))
co1 = NA.coherence(o1a, o1a; ch1 = "Fp1", ch2 = "Cz", flim = (1, 30))
@test mco.data[1, 1, 3, :] ≈ co1.msc[1, :] && mco.f ≈ co1.f
@test all(isnan, mco.data[4, 1, 1, :])
rco = study_stats(sfc, :coherence; factor = :condition, nperm = 20,
    rng = Random.Xoshiro(1))
@test size(rco.stat) == (6, length(mco.f)) && rco.f == mco.f
csco = cluster_summary(rco)
@test :f_start in propertynames(csco) && !(:t_start in propertynames(csco))
@test size(fc_matrix(rco; flim = (8, 12))) == (4, 4)
@test_throws ArgumentError fc_matrix(rco; tlim = (0, 1))
vco = study_values(sfc, :coherence; ch = "Fp1 – Cz", flim = (8, 12))
@test all(==(count(f -> 8 <= f <= 12, mco.f)), vco.n_points)
@test_throws ArgumentError study_values(sfc, :plv; flim = (8, 12))
@test plot(sfc, :values, :coherence; flim = (8, 12)) isa GLMakie.Figure
# antisymmetric measures: pairs i < j, mirrored with the opposite sign
study_measure!(sfc, :fc; ch = "all", fun = :imcoh, flim = (1, 30))
@test sfc.measures[:imcoh].layout === :anti && size(sfc.measures[:imcoh].pairs, 1) == 6
study_measure!(sfc, :fc; ch = "all", fun = :psi, flim = (4, 30))
mpsi = sfc.measures[:psi]
@test mpsi.layout === :anti && size(mpsi.data) == (5, 2, 6, 1)
apsi = fc_matrix(study_averages(sfc, :psi); value = :data)
@test isequal(apsi, -permutedims(apsi))
# directed measures fitted to all epochs (Granger causality); nperm is not used
study_measure!(sfc, :fc; ch = "all", fun = :granger, order = 3)
mgc = sfc.measures[:granger]
@test mgc.layout === :dir && size(mgc.data) == (5, 2, 12, 1)
gc1 = granger(o1a; ch = "all", order = 3).gc
@test mgc.data[1, 1, :, 1] ≈ [gc1[mgc.pairs[k, 1], mgc.pairs[k, 2]] for k = 1:12]
study_measure!(sfc, :fc; ch = "all", fun = :granger_spectral, order = 3, nfrq = 8)
@test size(sfc.measures[:granger_spectral].data) == (5, 2, 12, 8)
study_measure!(sfc, :fc; ch = ["Fp1", "Cz"], fun = :transfer_entropy, lag = 2)
mte = sfc.measures[:transfer_entropy]
@test mte.layout === :dir && size(mte.data) == (5, 2, 2, 1)
te1a = transfer_entropy(o1a; ch = ["Fp1", "Cz"], lag = 2).te
@test mte.data[1, 1, :, 1] ≈ [te1a[mte.pairs[k, 1], mte.pairs[k, 2]] for k = 1:2]
# random number generator: its state before the calculations is stored in the parameters
for _ = 1:2
    study_measure!(sfc, :fc; ch = ["Fp1", "Cz"], fun = :transfer_entropy, lag = 2,
        name = :te_rng, rng = Random.Xoshiro(1))
end
@test sfc.measures[:te_rng].params.rng == repr(Random.Xoshiro(1))
@test count(contains("name = :te_rng"), sfc.history) == 1
@test occursin("rng = $(repr(Random.Xoshiro(1)))", sfc.history[end])
@test_throws ArgumentError study_measure!(sfc, :fc; ch = "all", fun = :granger, nperm = 10)
@test_throws ArgumentError study_measure!(sfc, :fc; ch = "all", fun = :coherence,
    ch1 = "Fp1")
# frequencies and time points (wavelet coherence)
study_measure!(sfc, :fc; ch = ["Fp1", "Cz"], fun = :wcoherence, flim = (4, 30))
mwc = sfc.measures[:wcoherence]
@test ndims(mwc.data) == 5 && size(mwc.data)[3:5] == (1, length(mwc.f), length(mwc.t))
vwc = study_values(sfc, :wcoherence; flim = (8, 12), tlim = (0.5, 1))
@test all(isfinite, vwc.value)
# wPLI across epochs
study_measure!(sfc, :fc; ch = "all", fun = :wpli, name = :wpli_ae, across_epochs = true,
    debiased = true)
@test size(sfc.measures[:wpli_ae].data) == (5, 2, 6, 1)
# correlation: pairs (correlation, covariance) and lags (cross-correlation)
study_measure!(sfc, :cor; ch = "all", fun = :corr)
study_measure!(sfc, :cor; ch = "all", fun = :covm)
@test size(sfc.measures[:corr].data) == size(sfc.measures[:covm].data) == (5, 2, 6, 1)
@test sfc.measures[:corr].kind === :cor && sfc.measures[:corr].fun === :corr
@test study_stats(sfc, :corr; factor = :condition, correction = :none).kind === :cor
# a measure of the other kind
@test_throws ArgumentError study_measure!(sfc, :fc; ch = "all", fun = :corr)
@test_throws ArgumentError study_measure!(sfc, :cor; ch = "all", fun = :plv)
@test_throws ArgumentError study_measure!(sfc, :cor; ch = "all")
@test_throws ArgumentError study_measure!(sfc, :fc; ch = "all", fun = :plv, name = :cor)
study_measure!(sfc, :cor; ch = "all", fun = :xcor, l = 0.05)
mxc = sfc.measures[:xcor]
@test mxc.layout === :lag && size(mxc.data)[3:4] == (6, length(mxc.t))
@test mxc.t ≈ -reverse(mxc.t) && maximum(mxc.t) >= 0.05 - 1 / sr(o1)
xc1 = xcor(o1a, o1a; ch1 = "Fp1", ch2 = "Cz", l = 0.05)
@test mxc.data[1, 1, 3, :] ≈ vec(mean(xc1.xc[1, :, :]; dims = 2))
rxc = study_stats(sfc, :xcor; factor = :condition, correction = :none)
@test size(rxc.stat) == (6, length(mxc.t))
@test :t_start in propertynames(
    cluster_summary(
        study_stats(sfc, :xcor;
            factor = :condition, nperm = 20, rng = Random.Xoshiro(1)),
    ),
)
# [j, i] at the lags -tlim
fx = fc_matrix(rxc; tlim = (0.01, 0.03))
@test isequal(fx, permutedims(fc_matrix(rxc; tlim = (-0.03, -0.01))))
vxc = study_values(sfc, :xcor; ch = "Fp1 – Cz", tlim = (-0.01, 0.01))
@test all(==(count(t -> -0.01 <= t <= 0.01, mxc.t)), vxc.n_points)
# single channels: autocorrelation at lags ≥ 0
study_measure!(sfc, :cor; ch = "all", fun = :acor, l = 10)
mac = sfc.measures[:acor]
@test mac.layout === :chan && mac.labels == mac.channels && size(mac.data, 3) == 4
@test mac.t[1] ≈ 0 && length(mac.t) == 11 && all(mac.data[1, 1, :, 1] .≈ 1)
@test isnan(mac.data[4, 1, 2, 1]) && !isnan(mac.data[4, 1, 1, 1])
rac = study_stats(sfc, :acor; factor = :condition, nperm = 20, rng = Random.Xoshiro(1))
@test size(rac.stat) == (4, 11) && rac.labels == mac.channels
@test_throws ArgumentError fc_matrix(rac)
@test_throws ArgumentError study_values(sfc, :acor; ch = "Fp1 – Fp2")
@test nrow(study_values(sfc, :acor; ch = "Cz", tlim = (0.01, 0.03))) > 0
study_measure!(sfc, :cor; ch = "all", fun = :acov)
@test sfc.measures[:acov].layout === :chan
# saved and loaded
sfcf = joinpath(root, "study_fc.hdf")
save_study(sfc; file_name = sfcf)
sfc2 = load_study(sfcf)
@test isequal(sfc2.measures, sfc.measures)

# table of the measures of the averages and their tests: a component at 0.8 s (+ 0.1 s in
# condition b, + 0.2 s in group p), different latency of each subject
@info "Test: study_avg_measures(), study_avg_stats()"
eam = epoch(import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf")); ep_len = 2)
keep_epoch!(eam; ep = 1:4)
keep_channel!(eam; ch = ["Fp1", "Fp2", "Cz"])
eam.epochs.condition = ["a", "a", "b", "b"]
rng_am = Random.Xoshiro(1)
root_am = mktempdir()
tam = eam.epoch_time
lat_am = 0.03 .* randn(rng_am, 8)
files_am = String[]
for s = 1:8
    o = deepcopy(eam)
    for ep = 1:4, c = 1:3
        mu = 0.8 + lat_am[s] + (ep > 2) * 0.1 + isodd(s) * 0.2
        o.data[c, :, ep] =
            5c .* exp.(-(tam .- mu) .^ 2 ./ 0.02) .+
            0.3 .* sin.(2π * 3 .* tam .+ 2π * rand(rng_am))
    end
    s == 3 && (o.header.recording[:bad_channel][2] = true)
    push!(files_am, "am$s.hdf")
    save_neuro(o; file_name = joinpath(root_am, files_am[s]))
end
sam = study_create(files_am; root = root_am, group = repeat(["p", "c"], 4),
    covariates = (; age = 21:28))
@test_throws ArgumentError study_avg_measures(sam)
study_measure!(sam, :avg; ch = "all")
mam = sam.measures[:avg]
kw_am = (t = (0.3, 1.6), peak = :pos)
dam = study_avg_measures(sam; kw_am...)
# 8 subjects × 2 conditions × 3 channels without the bad channel
@test nrow(dam) == 46
@test !any(dam.channel .== "Fp2" .&& dam.subject .== sam.design.subject[3])
@test propertynames(dam)[1:6] == [:subject, :group, :condition, :n_epochs, :channel, :unit]
@test dam.age[1] == 21 && all(dam.n_epochs .== 2)
# the same values as of the averaged recording
o1am = average_epochs(keep_epoch(load_neuro(joinpath(root_am, files_am[1])); ep = 3:4))
a1am = avg_measures(o1am; ch = "Cz", ep = 1, kw_am...)
ok_am = dam.subject .== sam.design.subject[1] .&& dam.condition .== "b"
r1am = only(eachrow(dam[ok_am .&& dam.channel .== "Cz", :]))
for k in (:mean, :min, :max, :ptp, :peak, :t_peak, :t_onset, :t_offset, :auc, :t_area)
    @test r1am[k] ≈ a1am[1, k]
end
# selected channels and condition, region of interest without the bad channel of subject 3
@test nrow(study_avg_measures(sam; ch = "Cz", condition = "a", kw_am...)) == 8
ram = study_avg_measures(sam; ch = ["Fp1", "Fp2", "Cz"], roi = true, kw_am...)
@test nrow(ram) == 16 && all(ram.channel .== "Fp1, Fp2, Cz")
ok_am = dam.subject .== sam.design.subject[1] .&& dam.condition .== "a"
@test ram.mean[1] ≈ mean(dam.mean[ok_am])
ok_am = dam.subject .== sam.design.subject[3] .&& dam.condition .== "a"
@test only(ram.mean[ram.subject .== sam.design.subject[3] .&& ram.condition .== "a"]) ≈
      mean(dam.mean[ok_am])
# jackknife: the values of linear measures are the values of the subjects
jam = study_avg_measures(sam; jackknife = true, kw_am...)
@test jam.mean ≈ dam.mean && jam.auc ≈ dam.auc && !(jam.t_onset ≈ dam.t_onset)
# sessions
sam2 = study_create(files_am; root = root_am, subject = repeat(string.(1:4); inner = 2),
    session = repeat(["1", "2"], 4), covariates = (; age = 21:28))
study_measure!(sam2, :avg; ch = "Cz")
d2am = study_avg_measures(sam2; sessions = true, kw_am...)
@test nrow(d2am) == 16 && propertynames(d2am)[2] === :session && d2am.age[1:2] == [21, 22]
d3am = study_avg_measures(sam2; kw_am...)
@test nrow(d3am) == 8 && all(d3am.n_epochs .== 4) && d3am.age[1] == 21.5
@test d3am.mean[1] ≈ mean(d2am.mean[d2am.subject .== "1" .&& d2am.condition .== "a"])
@test_throws ArgumentError study_avg_measures(sam2; sessions = true, jackknife = true)
@test_throws ArgumentError study_avg_measures(sam; ch = "Pz")
@test_throws ArgumentError study_avg_measures(sam; condition = "c")
@test_throws ArgumentError study_avg_measures(sam; peak = :none)

# paired test of the onset latency, calculated also from the formula of Miller et al. (1998)
Xam = [permutedims(mam.data[:, c, 3, :], (1, 2)) for c = 1:2]
function onset_am(x)
    # time at which the component reaches 50% of its peak
    w = findall(t -> 0.3 <= t <= 1.6, mam.t)
    k = w[argmax(x[w])]
    h = x[k] / 2
    j = findlast(i -> x[i] <= h, 1:k)
    return mam.t[j] + (h - x[j]) / (x[j + 1] - x[j]) * (mam.t[j + 1] - mam.t[j])
end
# leave-one-out averages
loo_am = [
    [onset_am(vec(mean(X[setdiff(1:8, i), :]; dims = 1))) for i = 1:8] for X in Xam
]
Dam = loo_am[1] .- loo_am[2]
se_am = sqrt(7 / 8 * sum(abs2, Dam .- mean(Dam)))
sj = study_avg_stats(sam; measure = :t_onset, ch = "Cz", jackknife = true, kw_am...)
@test sj.test === :ttest_paired && sj.levels == ["a", "b"] && sj.df == [7] && sj.jackknife
@test sj.diff ≈ mean(Dam) && sj.diff_se ≈ se_am && sj.stat ≈ mean(Dam) / se_am
@test sj.estimates.value ≈ [onset_am(vec(mean(X; dims = 1))) for X in Xam]
@test sj.diff ≈ -0.1 atol = 0.02
@test sj.p < 0.001 && sj.diff_ci[1] < sj.diff < sj.diff_ci[2] < 0
@test nrow(sj.values) == 16
# measures of the subjects (default)
ss = study_avg_stats(sam; measure = :t_onset, ch = "Cz", kw_am...)
@test !ss.jackknife && ss.values.value ≈ [onset_am(X[i, :]) for X in Xam for i = 1:8]
@test ss.diff ≈ -0.1 atol = 0.02
# the mean amplitude: the same results
for f in (:condition, :group)
    kw = (measure = :mean, ch = "Cz", factor = f, t = (0.6, 0.8),
        condition = f === :group ? "a" : nothing)
    a = study_avg_stats(sam; jackknife = true, kw...)
    b = study_avg_stats(sam; kw...)
    @test a.stat ≈ b.stat && a.p ≈ b.p && a.diff ≈ b.diff && a.diff_se ≈ b.diff_se
end
# order of the levels, one-tailed tests
sr =
    study_avg_stats(sam; measure = :t_onset, ch = "Cz", levels = ["b", "a"], tail = :right,
        jackknife = true, kw_am...)
@test sr.diff ≈ -sj.diff && sr.stat ≈ -sj.stat && sr.p ≈ sj.p / 2
# groups, region of interest
sg = study_avg_stats(sam; measure = :t_peak, ch = ["Fp1", "Cz"], factor = :group,
    condition = "a", levels = ["p", "c"], jackknife = true, kw_am...)
@test sg.test === :ttest && sg.df == [6] && sg.estimates.n == [4, 4]
@test sg.diff ≈ 0.2 atol = 0.05
@test study_avg_stats(sam; measure = :mean, ch = "Cz", group = "p").estimates.n == [4, 4]
# more than 2 levels: F / (n - 1)² of the leave-one-out averages (Ulrich & Miller 2001)
sam.design.arm = ["x", "y", "z", "x", "y", "z", "x", "y"]
sf = study_avg_stats(sam; measure = :mean, ch = "Cz", factor = :arm, condition = "a",
    jackknife = true, t = (0.6, 0.8))
@test sf.test === :anova && sf.df == [2, 5] && isnan(sf.diff) && nrow(sf.estimates) == 3
@test sf.stat ≈ study_avg_stats(sam; measure = :mean, ch = "Cz", factor = :arm,
    condition = "a", t = (0.6, 0.8)).stat
sam3 = study_create(files_am[1:6]; root = root_am, subject = repeat(["1", "2"]; inner = 3),
    session = repeat(["1", "2", "3"], 2))
study_measure!(sam3, :avg; ch = "Cz")
sw =
    study_avg_stats(sam3; measure = :t_area, ch = "Cz", factor = :session, condition = "a",
        kw_am...)
@test sw.test === :anova_rm && sw.levels == ["1", "2", "3"] && 0 <= sw.p <= 1
# errors
err_am(; kw...) = @test_throws ArgumentError study_avg_stats(sam; ch = "Cz", kw...)
err_am(; measure = :edge)
err_am(; measure = :mean, levels = ["a"])
err_am(; measure = :mean, levels = ["a", "a"])
err_am(; measure = :mean, tail = :up)
err_am(; measure = :mean, factor = :group)
err_am(; measure = :mean, factor = :arm, condition = "a", tail = :left)
# (no local peak in the window)
err_am(; measure = :t_peak, t = (0.3, 0.32), peak = :pos, neighbors = 30, jackknife = true)
err_am(; measure = :t_peak, t = (0.3, 0.32), peak = :pos, neighbors = 30)

@info "Test: study_avg_quality(), study_avg_reliability()"
let kw = (t = (0.3, 1.6), peak = :pos), ms = [:mean, :peak, :t_peak]
    q = study_avg_quality(sam; ch = "all", measures = ms, rng = Random.Xoshiro(1), kw...)
    # the same rows and values as in study_avg_measures()
    @test nrow(q) == 3 * nrow(dam) &&
          propertynames(q)[1:4] == [:subject, :group, :condition, :n_epochs]
    for k in ms
        x = q[q.measure .== k, :]
        @test x[:, [:subject, :condition, :channel, :n_epochs, :age]] ==
              dam[:, [:subject, :condition, :channel, :n_epochs, :age]]
        @test x.value ≈ dam[!, k]
    end
    # one recording: as avg_quality()
    o = load_neuro(joinpath(root_am, files_am[1]))
    x = avg_quality(o; ch = "Cz", condition = "b", kw...)
    y = q[q.subject .== q.subject[1] .&& q.condition .== "b" .&& q.channel .== "Cz", :]
    @test y.sme[1] ≈ x.sme[1] && all(isnan, q.noise)
    # region of interest without the bad channel, noise in the baseline
    x = study_avg_quality(sam; ch = ["Fp1", "Fp2", "Cz"], roi = true, condition = "a",
        bl = (0, 0.2), kw...)
    @test nrow(x) == 8 && all(==("Fp1, Fp2, Cz"), x.channel) && all(>(0), x.noise)
    o = load_neuro(joinpath(root_am, files_am[3]))
    w = vsearch(0.3, o.epoch_time):vsearch(1.6, o.epoch_time)
    b = vsearch(0, o.epoch_time):vsearch(0.2, o.epoch_time)
    z = [mean(o.data[[1, 3], w, i]) - mean(o.data[[1, 3], b, i]) for i = 1:2]
    @test x.value[3] ≈ mean(z)
    @test x.sme[3] ≈ std(z) / sqrt(2)
    # two recordings of a subject: errors of independent averages
    x = study_avg_quality(sam2; ch = "Cz", sessions = true, condition = "a", kw...)
    y = study_avg_quality(sam2; ch = "Cz", condition = "a", kw...)
    @test nrow(x) == 8 && propertynames(x)[2] === :session && nrow(y) == 4
    @test y.sme[1] ≈ sqrt(x.sme[1]^2 + x.sme[2]^2) / 2 && all(==(4), y.n_epochs)
    @test y.value[1] ≈ mean(x.value[1:2])
    y = study_avg_quality(sam2; ch = "Cz", condition = "a", measures = [:mean, :max],
        t = 0.8, nboot = 5000, rng = Random.Xoshiro(1))
    @test y.sme[2:2:end] ≈ y.sme[1:2:end] .* sqrt(1 / 2) rtol = 0.05
    @test_throws ArgumentError study_avg_quality(sam; ch = "all", condition = "x")
    @test_throws ArgumentError study_avg_quality(sam; ch = "all", measures = :edge)
    @test_throws ArgumentError study_avg_quality(sam; ch = "all", bl = (-1, 0))

    # reliability: 2 epochs, the halves are the epochs
    r = study_avg_reliability(sam; ch = ["Fp2", "Cz"], split = :odd_even, kw...)
    @test nrow(r) == 4 && r.channel == ["Fp2", "Cz", "Fp2", "Cz"] && r.n == [7, 8, 7, 8]
    X = [
        avg_measures(
            load_neuro(joinpath(root_am, f)); ch = "Cz", ep = 1:2, kw...,
        ).mean for f in files_am
    ]
    z = cor(first.(X), last.(X))
    @test r.r[2] ≈ z && r.reliability[2] ≈ 2z / (1 + z)
    @test r.mean[2] ≈ mean(mean.(X)) && r.sd[2] ≈ std(mean.(X))
    @test r.sme[2] ≈ sqrt(mean(var.(X) ./ 2))
    @test r.reliability_sme[2] ≈ 1 - mean(var.(X) ./ 2) / var(mean.(X))
    r = study_avg_reliability(sam; ch = "Cz", group = "p", nsplit = 10, kw...)
    @test all(==(4), r.n)
    @test_throws ArgumentError study_avg_reliability(sam; ch = "Cz", group = "x")
    @test_throws ArgumentError study_avg_reliability(sam; ch = "Cz", split = :half)
    @test_throws ArgumentError study_avg_reliability(sam3; ch = "Cz")

    # known reliability: variance of the subjects 1, of the errors 1 / 4 (16 epochs): 0.8
    # (the signal of an epoch is constant)
    o = keep_epoch(load_neuro(joinpath(root_am, files_am[1])); ep = [1])
    o = keep_channel(o; ch = "Cz")
    rng = Random.Xoshiro(5)
    files = String[]
    tmp = mktempdir()
    x = deepcopy(o)
    x.data = zeros(1, size(o.data, 2), 16)
    x.epochs = repeat(o.epochs, 16)
    x.epochs.onset = 2.0 .* (0:15)
    x.time_pts, x.epoch_time = NA._get_t(x)
    a = randn(rng, 40)
    a = (a .- mean(a)) ./ std(a)
    for s = 1:40
        x.data .= a[s] .+ 2 .* randn(rng, 1, 1, 16)
        push!(files, "s$s.hdf")
        save_neuro(x; file_name = joinpath(tmp, files[s]))
    end
    st = study_create(files; root = tmp)
    r = study_avg_reliability(st; ch = "Cz", measures = [:mean, :max],
        nsplit = 200, rng = rng)
    @test r.reliability ≈ [0.8, 0.8] atol = 0.1
    @test r.reliability_sme ≈ [0.8, 0.8] atol = 0.1
    @test r.reliability[1] ≈ r.reliability[2]
    # the same seed: the same results
    f() = study_avg_reliability(st; ch = "Cz", measures = :max, nsplit = 5, nboot = 10,
        rng = Random.Xoshiro(1))
    @test f() == f()
end

# viewer of the measured points
@info "Test: plot(study, :avg_measures)"
# readout at a point of an axis; the points of the subject in the table
p = plot(sam, :avg_measures; ch = "Cz", kw_am...)
@test p isa GLMakie.Figure && length(NA._axes(p)) == 8
@test [ax.title[] for ax in NA._axes(p)] == sam.design.subject
for (i, c) in ((1, "a"), (4, "b"))
    local x, ax, ok
    ok = dam.subject .== sam.design.subject[i] .&& dam.condition .== c
    x = only(eachrow(dam[ok .&& dam.channel .== "Cz", :]))
    ax = NA._axes(p)[i]
    for (n, tp, y) in (("peak", x.t_peak, x.peak), ("onset", x.t_onset, x.peak / 2),
        ("offset", x.t_offset, x.peak / 2))
        @test hover_at(p, tp, y; ax) ==
              NA._hover_text("$c, $n", tp, y, x.unit; xunits = "s")
    end
    @test isnothing(hover_at(p, 0.1, x.peak; ax))
end
# leave-one-out averages of the group
p = plot(sam, :avg_measures; ch = "Cz", group = "p", condition = "a", measures = :t_onset,
    jackknife = true, kw_am...)
@test [ax.title[] for ax in NA._axes(p)] == "without " .* sam.design.subject[1:2:7]
x = vec(mean(Xam[1][[3, 5, 7], :]; dims = 1))
tp = onset_am(x)
y = maximum(x[findall(t -> 0.3 <= t <= 1.6, mam.t)]) / 2
@test hover_at(p, tp, y; ax = NA._axes(p)[1]) ==
      NA._hover_text("onset", tp, y, mam.unit[3]; xunits = "s")
# bad channel of subject 3, region of interest, sessions, plot options
@test length(NA._axes(plot(sam, :avg_measures; ch = "Fp2", kw_am...))) == 7
@test length(NA._axes(plot(sam, :avg_measures; ch = ["Fp2", "Cz"], kw_am...))) == 8
p = plot(sam2, :avg_measures; ch = "Cz", sessions = true, t = 0.8, mono = true,
    yrev = true, ylink = false, leg = false, gui = false)
@test NA._axes(p)[2].title[] == "1, session 2" && no_hover(p)
@test_throws ArgumentError plot(sam, :avg_measures; ch = "Pz")
@test_throws ArgumentError plot(sam, :avg_measures; ch = "Cz", group = "x")
@test_throws ArgumentError plot(sam, :avg_measures; ch = "Cz", measures = :edge)
@test_throws ArgumentError plot(sam2, :avg_measures; ch = "Cz", sessions = true,
    jackknife = true)

true
