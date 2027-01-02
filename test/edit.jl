using Wavelets
using ContinuousWavelets
using DataFrames

@info "Initializing"
eeg = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
e10 = epoch(eeg; ep_len = 10)
keep_epoch!(e10; ep = 1:10)
v = [1, 2, 3, 4, 5]
v1 = [1, 2, 3, 4, 5]
v2 = [6, 5, 4, 3, 2]
m = [1 2 3; 4 5 6]
m1 = [1 2 3; 4 5 6]
m2 = [7 6 5; 4 3 2]
a1 = ones(2, 3, 2)
a0 = zeros(2, 3, 2)

@info "Test: channel_type(), edit(obj, :channels): type, unit"
@test channel_type(e10, ch = "F3") == "eeg"
e10_tmp = edit(e10, :channels; ch = "F3", type = "mrk")
@test channel_type(e10_tmp, ch = "F3") == "mrk"
edit!(e10_tmp, :channels; ch = "F3", type = "eeg")
@test channel_type(e10_tmp, ch = "F3") == "eeg"
# several channels and changes
e10_tmp = edit(e10, :channels; ch = ["F3", "F4"], type = "EOG", unit = "mV")
i_f = get_channel(e10; ch = ["F3", "F4"])
@test all(==("eog"), e10_tmp.header.recording[:channel_type][i_f])
@test findall(==("mV"), e10_tmp.header.recording[:unit]) == i_f
@test e10_tmp.data == e10.data
@test e10_tmp.history[end] ==
      "edit(obj, :channels; ch=[\"F3\", \"F4\"], type=\"EOG\", unit=\"mV\")"

@info "Test: get_channel()"
# labels of the selected type, in the order of the channels in the object
@test get_channel(e10, type = "eeg") ==
      labels(e10)[e10.header.recording[:channel_type] .== "eeg"]
@test get_channel(e10, type = ["ecg", "eeg"]) ==
      labels(e10)[in.(e10.header.recording[:channel_type], Ref(["ecg", "eeg"]))]

@info "Test: edit(obj, :channels): name"
e10_tmp = edit(e10, :channels; ch = "Fp1", name = "FP1")
@test labels(e10_tmp)[1] == "FP1"
edit!(e10_tmp, :channels; ch = "FP1", name = "Fp1")
@test labels(e10_tmp)[1] == "Fp1"
# the object is not changed if one of the arguments is not valid
e10_tmp = deepcopy(e10)
for kw in (
    (; ch = "Fp1", name = "Fp2"), (; ch = "Fp1", name = ""),
    (; ch = ["Fp1", "Fp2"], name = "a"), (; ch = "Fp1", name = "a", type = "none"),
    (; ch = "Fp1", type = "eog", unit = "inch"), (; name = "a"), (; ch = "Fp1"), (;),
    (; ch = "Fp1", new_value = "a"), (; ch = "Fp1", clabels = labels(e10)),
    (; clabels = ["a"]), (; clabels = fill("a", 24)), (; ch = "Fp1", gui = true),
)
    @test_throws ArgumentError edit!(e10_tmp, :channels; kw...)
end
# (NaN: e.g. unknown impedances)
@test isequal(e10_tmp.header.recording, e10.header.recording)
@test e10_tmp.history == e10.history
@test_throws ArgumentError edit(e10, :data)
@test_throws "available: ch, name" edit(e10, :channels; x = 1)
# the function of Julia that opens source files is extended, not replaced
@test nameof(parentmodule(NA.edit)) === :InteractiveUtils

@info "Test: edit(obj, :channels): bad"
bad_ = o -> labels(o)[o.header.recording[:bad_channel]]
@test isempty(bad_(e10))
e10_tmp = edit(e10, :channels; ch = ["F3", "O2"], bad = true)
@test bad_(e10_tmp) == ["F3", "O2"]
@test isempty(bad_(e10))
@test e10_tmp.data == e10.data
@test e10_tmp.history[end] == "edit(obj, :channels; ch=[\"F3\", \"O2\"], bad=true)"
# the other marks are kept; also with bad channels excluded by the preference
edit!(e10_tmp, :channels; ch = "Fp1", bad = true, unit = "mV")
@test bad_(e10_tmp) == ["Fp1", "F3", "O2"]
@test e10_tmp.header.recording[:unit][1] == "mV"
with_prefs(; exclude_bad_channels = true) do
    return edit!(e10_tmp, :channels; ch = "F3", bad = false)
end
@test bad_(e10_tmp) == ["Fp1", "O2"]
# all marks; the labels are stored in the history
edit!(e10_tmp, :channels; ch = "bad", bad = false)
@test isempty(bad_(e10_tmp))
@test occursin("ch=[\"Fp1\", \"O2\"], bad=false", e10_tmp.history[end])
@test_throws ArgumentError edit(e10, :channels; bad = true)
@test_throws ArgumentError edit(e10, :channels; clabels = labels(e10), bad = true)
@test_throws ArgumentError edit(e10, :channels; ch = "XX", bad = true)

@info "Test: edit(obj, :channels): data"
e10_tmp = edit(e10, :channels; ch = "F3", data = ones(1, epoch_len(e10), nepochs(e10)));
@test e10_tmp.data[3, :, :] == ones(epoch_len(e10), nepochs(e10))
edit!(e10_tmp, :channels; ch = "F3", data = zeros(1, epoch_len(e10), nepochs(e10)));
@test e10_tmp.data[3, :, :] == zeros(epoch_len(e10), nepochs(e10))
# several channels: in the order of the object
e10_tmp = edit(e10, :channels; ch = ["Fp2", "Fp1"], data = 2 .* e10.data[1:2, :, :])
@test e10_tmp.data == vcat(2 .* e10.data[1:2, :, :], e10.data[3:end, :, :])
@test_throws "must be 1 ×" edit(e10, :channels; ch = "F3", data = e10.data[1:2, :, :])
@test_throws ArgumentError edit(e10, :channels; data = e10.data)

@info "Test: edit(obj, :channels): clabels"
l = string.(1:24)
e10_tmp = edit(e10, :channels; clabels = l)
@test labels(e10_tmp) == l
edit!(e10_tmp, :channels; clabels = l)
@test labels(e10_tmp) == l

@info "Test: delete_channel()"
e10_tmp = delete_channel(e10; ch = "F3")
@test nchannels(e10_tmp) == nchannels(e10) - 1
@test length(e10_tmp.header.recording[:lowpass]) == nchannels(e10_tmp)
@test_throws ArgumentError delete_channel(e10; ch = String[])

@info "Test: delete_channel!()"
e10_copy = deepcopy(e10)
delete_channel!(e10_copy; ch = "F4")
@test nchannels(e10_copy) == nchannels(e10) - 1

@info "Test: keep_channel()"
e10_tmp = keep_channel(e10; ch = ["eeg"])
@test nchannels(e10_tmp) == 19
e10_tmp = keep_channel(e10; ch = labels(e10))
@test nchannels(e10_tmp) == nchannels(e10)
# the copy does not share the data with the original object, also if nothing was changed
@test e10_tmp.data == e10.data && e10_tmp.data !== e10.data
@test resample(e10; new_sr = sr(e10)).data !== e10.data
let d = copy(e10.data), l = labels(e10)
    for f in (
        o -> keep_channel(o; ch = "eeg"),
        o -> delete_channel(o; ch = "Fp1"),
        o -> resample(o; new_sr = 128),
    )
        t = f(e10)
        t.data .= 0
        t.header.recording[:label][1] = "x"
        @test e10.data == d && labels(e10) == l
    end
end

@info "Test: keep_channel!()"
e10_copy = deepcopy(e10)
kept_channels = ["Fp1", "Fp2", "F3", "F4"]
keep_channel!(e10_copy; ch = kept_channels)
@test nchannels(e10_copy) == length(kept_channels)

@info "Test: reorder_channels()"
lbl = labels(e10)
e_r = reorder_channels(e10; order = ["Cz", "fp1", "XX"])
@test labels(e_r)[1:2] == ["Cz", "Fp1"]
@test sort(labels(e_r)) == sort(lbl) && labels(e_r)[3:end] == setdiff(lbl, ["Cz", "Fp1"])
@test e_r.data[1, :, :] == e10.data[findfirst(==("Cz"), lbl), :, :]
@test e_r.data[3, :, :] == e10.data[findfirst(==(labels(e_r)[3]), lbl), :, :]
for f in (:channel_type, :unit, :bad_channel, :gain, :transducers, :lowpass)
    @test e_r.header.recording[f] ==
          e10.header.recording[f][[findfirst(==(l), lbl) for l in labels(e_r)]]
end
@test e_r.history[end] ==
      "reorder_channels(obj; order=[\"Cz\", \"fp1\", \"XX\"], keep_rest=true)"
@test channel_order(e_r) ==
      NA._sort_channels(e_r.header.recording[:channel_type])
e_r = reorder_channels(e10; order = ["O2", "O1"], keep_rest = false)
@test labels(e_r) == ["O2", "O1"] && size(e_r.data, 1) == 2
@test length(e_r.history) == length(e10.history) + 1
e_r = reorder_channels(e10; order = :type)
@test labels(e_r) == lbl[channel_order(e10)]
e_r = reorder_channels(e10; order = :locs)
@test labels(e_r)[1:nrow(e10.locs)] == e10.locs[!, :label][in(lbl).(e10.locs[!, :label])]
e_r = reorder_channels(e10; order = reverse(lbl))
@test reorder_channels(e_r; order = lbl).data == e10.data
@test_throws ArgumentError reorder_channels(e10; order = ["Fp1", "Fp1"])
@test_throws ArgumentError reorder_channels(e10; order = ["XX"])
@test_throws ArgumentError reorder_channels(e10; order = :abc)
e_r = deepcopy(e10)
reorder_channels!(e_r; order = ["Pz"])
@test labels(e_r)[1] == "Pz"
# MEG: sensor lists, coil geometry and SSP follow the channels
meg = import_fiff(joinpath(testfiles_path, "meg", "meg-test-fiff.fif"))
r0 = meg.header.recording
ml = labels(meg)
m_r = reorder_channels(meg; order = reverse(ml))
r1 = m_r.header.recording
@test labels(m_r) == reverse(ml)
@test sort(labels(m_r)[r1[:magnetometers]]) == sort(ml[r0[:magnetometers]])
@test sort(labels(m_r)[r1[:gradiometers]]) == sort(ml[r0[:gradiometers]])
@test r1[:coil_loc] == r0[:coil_loc][end:-1:1, :]
# SSP: projection vectors follow the channels (and are applied identically)
meg = import_fiff(joinpath(testfiles_path, "meg", "test_raw.fif"))
r0 = meg.header.recording
@test any(r0[:ssp_channels]) && !isempty(r0[:ssp_data])
m_r = reorder_channels(meg; order = reverse(labels(meg)))
r1 = m_r.header.recording
@test r1[:ssp_channels] == reverse(r0[:ssp_channels])
@test r1[:ssp_data] == r0[:ssp_data][:, end:-1:1]
p0 = apply_ssp_projectors(meg)
p1 = apply_ssp_projectors(m_r)
@test p1.data ≈ p0.data[end:-1:1, :, :]
# NIRS: optode channels must stay first
n_r = import_nirs(joinpath(testfiles_path, "nirs", "fnirs-test-nirs.nirs"))
nl = labels(n_r)
n_opt = length(n_r.header.recording[:wavelength_index])
n_r2 = reorder_channels(n_r; order = nl[[2, 1]])
@test labels(n_r2)[1:2] == nl[[2, 1]]
@test n_r2.header.recording[:optode_pairs][1, :] ==
      n_r.header.recording[:optode_pairs][2, :]
@test n_r2.header.recording[:wavelength_index][1:2] ==
      n_r.header.recording[:wavelength_index][[2, 1]]
@test n_opt < length(nl)
@test_throws ArgumentError reorder_channels(n_r; order = [nl[end]])
# channels not in order deleted: the other wavelengths of the optode pairs are kept
n_r2 = reorder_channels(n_r; order = [nl[2], nl[end]], keep_rest = false)
@test labels(n_r2) == [nl[2], nl[4], nl[end]]
@test n_r2.header.recording[:wavelength_index] == [1, 2]
@test n_r2.data == n_r.data[[2, 4, length(nl)], :, :]
n_r2 = deepcopy(n_r) # an error does not change the object
@test_throws ArgumentError reorder_channels!(
    n_r2; order = [nl[end], nl[1]], keep_rest = false)
@test_throws ArgumentError reorder_channels!(n_r2; order = [nl[end]])
@test labels(n_r2) == nl

@info "Test: equalize_channels()"
e1 = reorder_channels(e10; order = ["Fp1", "Fp2", "Cz", "O1", "O2"], keep_rest = false)
e2 = reorder_channels(e10; order = ["O2", "Cz", "Pz", "Fp1"], keep_rest = false)
edit!(e2, :channels; ch = "Cz", name = "CZ")
add_marker!(e2; type = "stim", start = 1.0, len = 0.0, value = "x", ch = "CZ")
q1, q2 = equalize_channels(e1, e2)
@test labels(q1) == labels(q2) == ["Fp1", "Cz", "O2"] # order and labels of the first object
z10(l) = e10.data[findfirst(==(l), labels(e10)), :, :]
@test all(q.data[i, :, :] == z10(l) for q in (q1, q2) for (i, l) in enumerate(labels(q)))
@test sort(q1.locs.label) == sort(q2.locs.label) == sort(["Fp1", "Cz", "O2"])
@test q2.markers.channel[findfirst(==("x"), q2.markers.value)] == ["Cz"]
@test labels(e2) == ["O2", "CZ", "Pz", "Fp1"] && nchannels(e1) == 5 # inputs not modified
@test nepochs(append_epochs(q1, q2)) == 20
@test_throws ArgumentError append_epochs(e1, e2)
@test join_epochs(q1, q2) isa NA.NEURO
# the history can be repeated for one object
@test startswith(q2.history[end - 1], "reorder_channels(obj; ")
@test startswith(q2.history[end], "edit(obj, :channels; clabels=")
# several objects, in-place; objects that already have these channels are not changed
o3 = [
    deepcopy(e1),
    deepcopy(e2),
    reorder_channels(e1; order = ["Cz", "O2"], keep_rest = false),
]
n_h = length(o3[3].history)
equalize_channels!(o3...)
@test all(==(["Cz", "O2"]), labels.(o3)) && length(o3[3].history) == n_h
q1, q2 = equalize_channels(e1, e1)
@test q1.data == e1.data && q1.data !== e1.data && q1.data !== q2.data
# bad channels stay marked in their object
e3 = deepcopy(e1)
e3.header.recording[:bad_channel][3] = true
q1, q2 = equalize_channels(e3, e2)
@test q1.header.recording[:bad_channel] == [false, true, false]
@test !any(q2.header.recording[:bad_channel])
# different units: warning; different types, no shared channels, ambiguous labels: error
e3 = deepcopy(e1)
e3.header.recording[:unit][3] = "mV"
verb = NA.verbose
NA.verbose = true
msg_f = tempname()
open(io -> redirect_stdout(() -> equalize_channels(e3, e2), io), msg_f, "w")
NA.verbose = verb
@test occursin(r"units of the channels differ.*Cz", read(msg_f, String))
e3 = deepcopy(e1)
e3.header.recording[:channel_type][3] = "eog"
@test_throws ArgumentError equalize_channels!(e3, e2)
@test nchannels(e3) == 5 && nchannels(e2) == 4
@test_throws ArgumentError equalize_channels(e1, keep_channel(e10; ch = "Pz"))
e3 = deepcopy(e2)
e3.header.recording[:label][1:2] = ["CZ", "cz"]
@test_throws ArgumentError equalize_channels(e1, e3)
e3.header.recording[:label][1:2] = ["CZ", "CZ"]
@test_throws ArgumentError equalize_channels(e1, e3)
@test_throws MethodError equalize_channels(e1)
# MEG: sensor lists follow the channels
meg = import_fiff(joinpath(testfiles_path, "meg", "meg-test-fiff.fif"))
ml = labels(meg)
q1, q2 = equalize_channels(
    keep_channel(meg; ch = ml[2:9]),
    reorder_channels(meg; order = reverse(ml[1:7]), keep_rest = false),
)
@test labels(q1) == labels(q2) == ml[2:7] && q1.data == q2.data
for f in (:magnetometers, :gradiometers, :coil_loc)
    @test q1.header.recording[f] == q2.header.recording[f]
end
# NIRS: an optode pair is kept only if all its wavelengths are shared
n2 = deepcopy(n_r)
edit!(n2, :channels; ch = nl[1], name = "S1_D9 690")
q1, q2 = equalize_channels(n_r, n2)
@test labels(q1) == labels(q2) == setdiff(nl, nl[[1, 3]])
@test q1.data == q2.data
@test q1.header.recording[:optode_pairs] == q2.header.recording[:optode_pairs]
@test length(q1.header.recording[:wavelength_index]) == 2

@info "Test: create_data()"
e = create_object(; data_type = "eda")
create_data!(e; data = rand(10, 100, 1), fs = 10, type = "eda")
@test size(e.data) == (10, 100, 1)

@info "Test: delete_epoch()"
e10_tmp = delete_epoch(e10; ep = 1)
@test nepochs(e10_tmp) == 9
@test length(e10.time_pts) == 25600
@test length(e10_tmp.time_pts) == 23040 # 25600 - 2560
e10_tmp = deepcopy(e10)
delete_epoch!(e10_tmp; ep = 1)
@test nepochs(e10_tmp) == 9
@test length(e10.time_pts) == 25600
@test length(e10_tmp.time_pts) == 23040 # 25600 - 2560

@info "Test: keep_epoch()"
e10_tmp = keep_epoch(e10; ep = 1:2)
@test nepochs(e10_tmp) == 2
@test nepochs(keep_epoch(e10; ep = :all)) == nepochs(e10)
@test nepochs(keep_epoch(e10; ep = 1:3:10)) == 4
@test_throws ArgumentError keep_epoch(e10; ep = :none)
@test length(e10.time_pts) == 25600
@test length(e10_tmp.time_pts) == 5120 # 2 × 2560
e10_tmp = deepcopy(e10)
keep_epoch!(e10_tmp; ep = 1:2)
@test nepochs(e10_tmp) == 2
@test length(e10.time_pts) == 25600
@test length(e10_tmp.time_pts) == 5120 # 2 × 2560

@info "Test: equalize_epochs()"
# 10 epochs: "a" × 6, "b" × 3, no condition × 1 (onsets 0, 10, …, 90 s)
e_eq = deepcopy(e10)
e_eq.epochs[!, :condition] = ["a", "a", "b", "a", "a", "b", "a", "b", "a", ""]
using Random
e_r = equalize_epochs(e_eq; rng = Random.Xoshiro(1))
@test nepochs(e_r) == 7 # 3 "a" + 3 "b" + 1 without a condition
@test count(==("a"), e_r.epochs.condition) == 3
@test count(==("b"), e_r.epochs.condition) == 3
@test count(isempty, e_r.epochs.condition) == 1
# reproducible with the same random number generator
@test e_r.epochs.onset == equalize_epochs(e_eq; rng = Random.Xoshiro(1)).epochs.onset
@test startswith(e_r.history[end], "equalize_epochs(")
# the input is not modified
@test nepochs(e_eq) == 10
# :mintime: "b" at 20, 50, 70 s → the "a" epochs nearest in time: 10 (or 30), 40 (or 60), 80 s
e_t = equalize_epochs(e_eq; method = :mintime)
a_on = e_t.epochs.onset[e_t.epochs.condition .== "a"]
@test length(a_on) == 3
@test all(minimum(abs.(a_on .- b)) == 10 for b in [20.0, 50.0, 70.0])
# order-preserving matching that minimizes the sum of onset differences
tbl = DataFrame(; source = fill("x", 6), onset = [0.0, 1.0, 2.0, 10.0, 11.0, 19.0])
@test NA._mintime_match(tbl, [4], [1, 2, 3, 5, 6]) == [5]
@test NA._mintime_match(tbl, [1, 4], [2, 3, 5, 6]) == [2, 5]
# epochs of another source recording are not matched
tbl.source[5] = "y"
@test NA._mintime_match(tbl, [4], [1, 2, 3, 5, 6]) == [3]
# rejected epochs are neither counted nor deleted
e_rj = deepcopy(e_eq)
e_rj.epochs[1, :reject] = true
e_rj = equalize_epochs(e_rj; rng = Random.Xoshiro(2))
@test count(==("a"), e_rj.epochs.condition) == 4 # 3 + the rejected one
@test e_rj.epochs.reject[1]
# selected conditions; already equal: unchanged
e_c = deepcopy(e_eq)
equalize_epochs!(e_c; condition = ["a", "b"], method = :mintime)
@test nepochs(e_c) == 7
@test nepochs(equalize_epochs(e_t)) == nepochs(e_t)
@test_throws ArgumentError equalize_epochs(e_eq; condition = ["a"])
@test_throws ArgumentError equalize_epochs(e_eq; condition = ["a", "x"])
@test_throws ArgumentError equalize_epochs(e_eq; method = :x)
@test_throws ArgumentError equalize_epochs(average_epochs(e_eq))

@info "Test: channel_reject()"
bc = channel_reject(e10; ch = ["Fp1", "Fp2"], method = [:flat, :amp])
@test bc isa Vector{Bool}
@test length(bc) == 2

@info "Test: epoch_reject()"
be = epoch_reject(e10; ch = ["Fp1", "Fp2"], method = [:flat, :amp])
@test be isa Vector{Int64}

@info "Test: epoch(), subepoch()"
eeg = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
e10 = epoch(eeg; ep_len = 10)
@test epoch_len(e10) == 10 * sr(eeg)
@test nepochs(e10) == 120
e2 = subepoch(e10; ep_start = 2, ep_end = 8)
@test nepochs(e2) == 120
e10o = epoch(eeg; ep_len = 10, overlap = 5)
@test epoch_len(e10o) == 10 * sr(eeg)
@test nepochs(e10o) == 240
@test e10o.data[:, :, 2] == eeg.data[:, (5 * sr(eeg) + 1):(15 * sr(eeg)), 1]
@test e10o.data[:, 1:(5 * sr(eeg)), 2] == e10o.data[:, (5 * sr(eeg) + 1):end, 1]
@test epoch(eeg; ep_len = 10, overlap = 0).data == e10.data
@test_throws ArgumentError epoch(eeg; ep_len = 10, overlap = 10)
@test_throws ArgumentError epoch(eeg; ep_len = 10, overlap = -1)
@test_throws ArgumentError epoch(eeg; overlap = 5)

@info "Test: epoch_time()"
eeg = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
e10 = epoch(eeg; ep_len = 10)
@test e10.epoch_time[1] == 0.0
e10_tmp = epoch_ts(e10; ts = -1.0)
@test e10_tmp.epoch_time[1] == -1.0
epoch_ts!(e10_tmp; ts = -2.0)
@test e10_tmp.epoch_time[1] == -3.0

@info "Test: extract_channel()"
eeg = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
e10 = epoch(eeg; ep_len = 10)
s = extract_channel(e10; ch = "F3")
@test size(s) == (1, 2560, 120)

@info "Test: extract_epoch()"
e10_tmp = extract_epoch(e10; ep = 1)
@test size(e10_tmp.data) == (24, 2560, 1)
@test length(e10_tmp.time_pts) == 2560
@test length(e10_tmp.epoch_time) == 2560

@info "Test: extract_data()"
d = extract_data(e10; ch = "all")
@test size(d) == (24, 2560, 120)

@info "Test: trim()"
s = collect(1:100)
@test NA._trim(s, seg = (1, 10)) == 11:100
m = rand(10, 100)
@test size(NA._trim(m, seg = (1, 10))) == (10, 90)
a = rand(10, 100, 10)
@test size(NA._trim(a, seg = (1, 10))) == (10, 90, 10)
e_tmp = NA.trim(eeg; seg = (0, 11))
@test size(e_tmp) == (24, 305663, 1)
e_tmp = crop(eeg; seg = (0, 21))
@test size(e_tmp) == (24, 5377, 1)

@info "Test: crop()"
@test NA.crop(eeg; seg = (0, 21)).history[end] == "crop(obj; seg=(0, 21))"
e_tmp = NA.crop(eeg; seg = (0, 21))
@test size(e_tmp) == (24, 5377, 1)
# blocks by markers (256 Hz)
e_blk = add_marker(eeg,
    DataFrame(
        :type => ["annotation", "stim", "annotation", "stim", "stim", "stim"],
        :start => [10.0, 12.0, 20.0, 40.0, 50.0, 60.0],
        :length => [5.0, 0.0, 8.0, 0.0, 0.0, 0.0],
        :value => ["eyes open", "s1", "eyes closed", "stop", "s1", "s1"],
        :channel => [String[] for _ = 1:6],
    ); replace = true)
# duration of the marker
b = crop(e_blk; marker_value = r"^eyes")
@test b isa Vector{NA.NEURO} && signal_len.(b) == [5, 8] .* 256
@test b[1].data[:, :, 1] == eeg.data[:, 2561:3840, 1]
@test [x.epochs.condition[1] for x in b] == ["eyes open", "eyes closed"]
@test [x.epochs.onset[1] for x in b] ≈ [10, 20]
@test b[1].markers.value == ["eyes open", "s1"] && b[1].markers.start ≈ [0, 2]
@test b[2].time_pts[1] == 0
@test length(crop(e_blk; marker_type = "annotation")) == 2
# the condition of the block is kept in its epochs
@test epoch(b[2]; ep_len = 4).epochs.condition == fill("eyes closed", 2)
# (one block is also a vector; markers without a duration are skipped)
@test length(crop(e_blk; marker_value = ["eyes open", "s1"])) == 1
@test_throws ArgumentError crop(e_blk; marker_value = "s1")
# from marker to marker: nothing is lost between the blocks
b = crop(e_blk; marker_value = "s1", marker_end = :next)
@test signal_len.(b) == [38 * 256, 10 * 256, signal_len(eeg) - 60 * 256]
@test b[2].data[:, 1, 1] == eeg.data[:, 50 * 256 + 1, 1]
@test b[3].data[:, end, 1] == eeg.data[:, end, 1]
# to an end marker: the last two blocks have none
b = crop(e_blk; marker_value = "s1", marker_end = "stop")
@test length(b) == 1 && signal_len(b[1]) == 28 * 256
@test !("stop" in b[1].markers.value)
b = crop(e_blk; marker_value = r"^eyes", marker_end = ["stop", "s1"])
@test signal_len.(b) == [2, 20] .* 256
# a new block begins before the end marker
@test_throws ArgumentError crop(e_blk; marker_value = "eyes open", marker_end = "x")
b = crop(e_blk; marker_value = r"^eyes", marker_end = "stop")
@test [x.epochs.condition[1] for x in b] == ["eyes closed"]
# a marker longer than the signal
e_tmp = deepcopy(e_blk)
e_tmp.markers[6, :length] = 1e6
b = crop(e_tmp; marker_value = "s1")
@test signal_len(only(b)) == signal_len(eeg) - 60 * 256
@test_throws ArgumentError crop(e_blk)
@test_throws ArgumentError crop(e_blk; seg = (0, 1), marker_value = "s1")
@test_throws ArgumentError crop(e_blk; seg = (0, 1), marker_end = :next)
@test_throws ArgumentError crop(e_blk; marker_value = "s1", marker_end = :x)
@test_throws ArgumentError crop(e_blk; marker_value = "none", marker_end = :next)
@test_throws ArgumentError crop(e_blk; marker_value = String[])

@info "Test: epoch() with exclude_bad_segments"
# fixed-length epochs (10 s): a bad segment of all channels (9-11 s) skips epochs 1 and 2,
# a bad segment of one channel (35-36 s) marks epoch 4 as rejected
e_bs = deepcopy(eeg)
e_bs.markers = e_bs.markers[1:0, :]
add_marker!(e_bs; type = "BAD", start = 9.0, len = 2.0, value = "x")
add_marker!(e_bs; type = "BAD", start = 35.0, len = 1.0, value = "x", ch = "O1")
ep_all = epoch(e_bs; ep_len = 10)
ep_bs = epoch(e_bs; ep_len = 10, exclude_bad_segments = true)
@test nepochs(ep_bs) == nepochs(ep_all) - 2
@test ep_bs.epochs.onset[1:2] == [20.0, 30.0]
@test ep_bs.epochs.reject[1:2] == [false, true] && !any(ep_all.epochs.reject)
@test ep_bs.data[:, :, 1] == ep_all.data[:, :, 3]
# marker-based epochs: a bad segment beginning before the epoch (18-20.5 s, epoch 19.5-21.5 s)
e_bs2 = deepcopy(eeg)
e_bs2.markers = e_bs2.markers[1:0, :]
add_marker!(e_bs2; type = "stim", start = 20.0, value = "A")
add_marker!(e_bs2; type = "stim", start = 40.0, value = "A")
add_marker!(e_bs2; type = "BAD", start = 18.0, len = 2.5, value = "x")
ep_bs2 =
    epoch(e_bs2; marker_value = "A", offset = 0.5, ep_len = 2, exclude_bad_segments = true)
@test nepochs(ep_bs2) == 1 && ep_bs2.epochs.onset == [39.5]
@test ep_bs2.epoch_time[1] ≈ -0.5
@test nepochs(epoch(e_bs2; marker_value = "A", offset = 0.5, ep_len = 2)) == 2
# all epochs overlap bad segments
add_marker!(e_bs2; type = "BAD", start = 39.0, len = 2.0, value = "y")
@test_throws ArgumentError epoch(e_bs2; marker_value = "A", offset = 0.5, ep_len = 2,
    exclude_bad_segments = true)

@info "Test: epoch() with split (long markers)"
e_sp = deepcopy(eeg)
e_sp.markers = e_sp.markers[1:0, :]
fs_sp = sr(e_sp)
# two adjacent stages, one that is too short, and an event inside the first one
add_marker!(
    e_sp;
    type = "annotation",
    start = 10.0,
    len = 35.0,
    value = "stage 1",
    ch = "O1",
)
add_marker!(e_sp; type = "annotation", start = 45.0, len = 20.0, value = "stage 2")
add_marker!(e_sp; type = "annotation", start = 65.0, len = 4.0, value = "stage 1")
add_marker!(e_sp; type = "stim", start = 21.5, value = "A")
m_sp = deepcopy(e_sp.markers)
ep_sp = epoch(e_sp; marker_value = r"^stage", ep_len = 10, split = true)
@test ep_sp.epochs.onset == [10.0, 20.0, 30.0, 45.0, 55.0]
@test ep_sp.epochs.condition == ["stage 1", "stage 1", "stage 1", "stage 2", "stage 2"]
@test ep_sp.data[:, :, 2] == e_sp.data[:, (20 * fs_sp + 1):(30 * fs_sp), 1]
@test ep_sp.data[:, :, 5] == e_sp.data[:, (55 * fs_sp + 1):(65 * fs_sp), 1]
@test ep_sp.epoch_time[1] == 0
# a part of the marker in each epoch, other markers are kept; the input is not changed
@test ep_sp.markers.value ==
      ["stage 1", "stage 1", "A", "stage 1", "stage 2", "stage 2"]
@test ep_sp.markers.start == [0.0, 10.0, 11.5, 20.0, 30.0, 40.0]
@test ep_sp.markers.length[[1, 2, 4, 5, 6]] == fill(10.0, 5)
@test ep_sp.markers.channel[1] == ["O1"] && isempty(ep_sp.markers.channel[5])
@test e_sp.markers == m_sp && nepochs(e_sp) == 1
# overlap, condition labels, one of the values
ep_sp = epoch(e_sp; marker_value = "stage 2", ep_len = 10, overlap = 5, split = true,
    condition = Dict("stage 2" => "N2"))
@test ep_sp.epochs.onset == [45.0, 50.0, 55.0] && all(==("N2"), ep_sp.epochs.condition)
@test ep_sp.data[:, :, 2] == e_sp.data[:, (50 * fs_sp + 1):(60 * fs_sp), 1]
@test ep_sp.markers.start == [0.0, 10.0, 20.0]
# the marker is as long as the epoch
@test epoch(e_sp; marker_value = "stage 2", ep_len = 20, split = true).data ==
      epoch(e_sp; marker_value = "stage 2", ep_len = 20).data
# bad segments
e_sp2 = deepcopy(e_sp)
add_marker!(e_sp2; type = "BAD", start = 22.0, len = 1.0, value = "x")
ep_sp = epoch(e_sp2; marker_value = r"^stage", ep_len = 10, split = true,
    exclude_bad_segments = true)
@test ep_sp.epochs.onset == [10.0, 30.0, 45.0, 55.0]
# a marker that ends after the signal
e_sp2.markers = e_sp2.markers[1:0, :]
t_sp = signal_len(e_sp2) / fs_sp
push!(e_sp2.markers, ("annotation", t_sp - 25, 60.0, "end", String[]))
ep_sp = epoch(e_sp2; marker_value = "end", ep_len = 10, split = true)
@test ep_sp.epochs.onset ≈ [t_sp - 25, t_sp - 15]
@test_throws "split = true" epoch(e_sp; marker_value = "stage 2", ep_len = 10)
@test_throws "No markers with a length" epoch(e_sp; marker_value = "A", ep_len = 10,
    split = true)
@test_throws ArgumentError epoch(e_sp; ep_len = 10, split = true)
@test_throws ArgumentError epoch(e_sp; marker_value = "stage 2", split = true)
@test_throws ArgumentError epoch(e_sp; marker_value = "stage 2", split = true, overlap = 1)
@test_throws ArgumentError epoch(e_sp; marker_value = "stage 2", ep_len = 10, offset = 1,
    split = true)
@test_throws ArgumentError epoch(e_sp; marker_value = "stage 2", ep_len = 10,
    overlap = 10, split = true)
@test_throws ArgumentError epoch(e_sp; marker_value = "stage 2", ep_len = 10, overlap = 5)

@info "Test: epoch() with reject and flat (peak-to-peak thresholds)"
e_rf = deepcopy(eeg)
e_rf.markers = e_rf.markers[1:0, :]
ep0 = epoch(e_rf; ep_len = 10)
eeg_ch = get_channel(ep0; ch = "eeg")
p2p0 = dropdims(
    maximum(ep0.data[eeg_ch, :, :]; dims = 2) .- minimum(ep0.data[eeg_ch, :, :]; dims = 2);
    dims = 2,
)
thr_r = maximum(p2p0) + 1
thr_f = minimum(p2p0) / 2
fs_rf = sr(e_rf)
fp1_rf = get_channel(e_rf; ch = "Fp1")[1]
o1_rf = get_channel(e_rf; ch = "O1")[1]
# artifact in epoch 2 (Fp1), flat signal in epoch 4 (O1)
e_rf.data[fp1_rf, (10 * fs_rf + 100):(10 * fs_rf + 110), 1] .+= 2 * thr_r
e_rf.data[o1_rf, (30 * fs_rf + 1):(40 * fs_rf), 1] .= 0.0
@test nepochs(epoch(e_rf; ep_len = 10)) == nepochs(ep0)
ep_r = epoch(e_rf; ep_len = 10, reject = thr_r)
@test nepochs(ep_r) == nepochs(ep0) - 1 && !(10.0 in ep_r.epochs.onset)
ep_f = epoch(e_rf; ep_len = 10, flat = Dict("eeg" => thr_f))
@test nepochs(ep_f) == nepochs(ep0) - 1 && !(30.0 in ep_f.epochs.onset)
ep_rf = epoch(e_rf; ep_len = 10, reject = Dict("eeg" => thr_r), flat = thr_f)
@test nepochs(ep_rf) == nepochs(ep0) - 2
# marker-based epochs
add_marker!(e_rf; type = "stim", start = 12.0, value = "A")
add_marker!(e_rf; type = "stim", start = 52.0, value = "A")
@test nepochs(epoch(e_rf; marker_value = "A", offset = 2, ep_len = 4, reject = thr_r)) == 1
# bad channels are not checked
e_rf2 = deepcopy(e_rf)
e_rf2.header.recording[:bad_channel][fp1_rf] = true
@test nepochs(epoch(e_rf2; ep_len = 10, reject = thr_r)) == nepochs(ep0)
@test_throws ArgumentError epoch(e_rf; ep_len = 10, reject = Dict("mag" => 1))
@test_throws ArgumentError epoch(e_rf; ep_len = 10, flat = -1)
@test_throws ArgumentError epoch(e_rf; ep_len = 10, reject = 1e-9)

@info "Test: bad segments (interactive plot: b, u)"
e_bad = deepcopy(eeg)
e_bad.markers = e_bad.markers[1:0, :]
NA._mark_bad!(e_bad, 2.0, 3.5, String[])
NA._mark_bad!(e_bad, 5.0, 7.0, ["Fp1", "F7"])
@test e_bad.markers[!, :type] == ["BAD", "BAD"] &&
      e_bad.markers[!, :value] == ["manual", "manual"]
@test e_bad.markers[!, :start] == [2.0, 5.0] && e_bad.markers[!, :length] == [1.5, 2.0]
@test e_bad.markers[!, :channel] == [String[], ["Fp1", "F7"]]
@test_throws ArgumentError NA._mark_bad!(e_bad, 3.0, 2.0, String[])
@test_throws ArgumentError NA._mark_bad!(e_bad, 1.0, 2.0, ["XX"])
# unmark: only BAD markers overlapping the segment
add_marker!(e_bad; type = "stim", start = 6.0, value = "s1")
@test NA._unmark_bad!(e_bad, 6.5, 8.0) == 1
@test e_bad.markers[!, :type] == ["BAD", "stim"]
@test NA._unmark_bad!(e_bad, 10.0, 11.0) == 0
# shading in the (non-interactive) plot
@test NA.plot(e_bad; ch = "eeg", seg = (0, 10), gui = false) isa
      NA.GLMakie.Figure

@info "Test: delete_marker()"
eeg_mrk = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edfplus.edf"))
@test nrow(eeg_mrk.markers) == 45
delete_marker!(eeg_mrk; n = 40)
@test nrow(eeg_mrk.markers) == 44

@info "Test: add_marker()"
add_marker!(eeg_mrk; type = "test", start = 1988, len = 1, value = "test")
@test nrow(eeg_mrk.markers) == 45

@info "Test: edit(obj, :markers)"
@test eeg_mrk.markers[45, :type] == "test"
edit!(eeg_mrk, :markers; n = 45, new_type = "TEST", start = 1989, len = 1)
@test eeg_mrk.markers[45, :type] == "TEST"

@info "Test: match_responses(), match_responses!()"
# 20 s, 100 Hz; times of the responses are known
rs_obj(m) = begin
    o = create_object(; data_type = "eeg")
    create_data!(o; data = zeros(1, 2000, 1), fs = 100, type = "eeg")
    add_marker(o,
        DataFrame(
            :type => first.(m), :start => getindex.(m, 2),
            :length => fill(0.0, length(m)),
            :value => last.(m), :channel => [String[] for _ in m],
        ); replace = true)
end
rs = rs_obj([
    ("stim", 1.0, "s1"), ("resp", 1.5, "r1"),                       # correct
    ("stim", 3.0, "s1"), ("resp", 3.4, "r2"), ("resp", 3.6, "r1"),  # first response is wrong
    ("stim", 5.0, "s2"), ("resp", 5.1, "r2"), ("resp", 6.0, "r2"),  # too early, upper limit
    ("stim", 8.0, "s1"),                                            # no response
    ("stim", 10.0, "n"),                                            # no-go: correct
    ("stim", 12.0, "n"), ("resp", 12.3, "r1"),                      # no-go: incorrect
    ("stim", 14.0, "s1"), ("boundary", 14.2, "gap: 5 s"), ("resp", 14.5, "r1"), # after a pause
    ("stim", 16.0, "s1"), ("stim", 16.5, "s2"), ("resp", 16.9, "r2"), # two windows
])
rs_c = Dict("s1" => "r1", "s2" => ["r2"], "n" => String[])
rs2 = match_responses(
    rs;
    stim = ["s1", "s2", "n"],
    resp = r"^r",
    t = (0.2, 1),
    correct = rs_c,
)
@test !("response" in names(rs.markers))
rs_s = rs2.markers[in(["s1", "s2", "n"]).(rs2.markers.value), :]
@test isequal(
    rs_s.response_time, [0.5, 0.4, 1.0, missing, missing, 0.3, missing, missing, 0.4],
)
@test isequal(
    rs_s.response, ["r1", "r2", "r2", missing, missing, "r1", missing, missing, "r2"],
)
@test rs_s.correct == [true, false, true, false, true, false, false, false, true]
# the other markers have no values
@test all(ismissing, rs2.markers.correct[startswith.(rs2.markers.value, "r")])
@test startswith(rs2.history[end], "match_responses(obj; stim=")
# several calls: only the rows of the selected stimuli are changed; rows in any order
rs3 = deepcopy(rs)
rs3.markers = rs3.markers[end:-1:1, :]
match_responses!(rs3; stim = "s1", resp = r"^r", t = (0.2, 1), correct = rs_c)
match_responses!(
    rs3; stim = ["s2", "n"], resp = r"^r", t = (0.2, 1), correct = rs_c, stim_type = "stim",
)
rs_m = sort(rs3.markers, :start)
# (here the response in two windows is given to both stimuli, in separate calls)
@test isequal(rs_m.response_time[1:15], rs2.markers.response_time[1:15])
@test rs_m.response_time[16:17] == [0.9, 0.4]
# stimuli without a given correct response
rs4 = match_responses(
    rs;
    stim = r"^s",
    resp = r"^r",
    t = (0.2, 1),
    correct = Dict("s1" => "r1"),
)
@test count(ismissing, rs4.markers.correct[startswith.(rs4.markers.value, "s")]) == 2
# an existing column of another type
rs5 = deepcopy(rs)
rs5.markers[!, :response_time] = fill("n/a", nrow(rs5.markers))
match_responses!(rs5; stim = "s1", resp = r"^r", t = (0.2, 1))
@test rs5.markers.response_time[1:2] == [0.5, "n/a"]
@test !("correct" in names(rs5.markers))
# epoch metadata: the values of the marker of each epoch
rs_e = epoch(rs2; marker_value = ["s1", "s2"], offset = 0.2, ep_len = 1)
@test isequal(
    rs_e.epochs.response_time, [0.5, 0.4, 1.0, missing, missing, missing, 0.4],
)
@test rs_e.epochs.correct == [true, false, true, false, false, false, true]
@test eltype(rs_e.epochs.correct) == Bool
@test rs_e.epochs.condition == ["s1", "s1", "s2", "s1", "s1", "s1", "s2"]
# (an epoch that does not fit in the signal is left out with its values)
rs_e = epoch(rs2; marker_value = ["s1", "s2"], offset = 2, ep_len = 3)
@test rs_e.epochs.correct == [false, true, false, false, false, true]
# markers with missing values only: no column
@test !("response" in names(epoch(rs2; marker_value = "n", ep_len = 0.1).epochs)) ||
      any(!ismissing, epoch(rs2; marker_value = "n", ep_len = 0.1).epochs.response)
@test !("response" in names(epoch(rs2; marker_value = r"^r", ep_len = 0.1).epochs))
@test names(epoch(rs2; ep_len = 1).epochs) == ["condition", "source", "reject", "onset"]
@test_throws ArgumentError match_responses(rs_e; stim = "s1", resp = "r1", t = (0, 1))
@test_throws ArgumentError match_responses(rs; stim = "x", resp = "r1", t = (0, 1))
@test_throws ArgumentError match_responses(rs; stim = "", resp = "r1", t = (0, 1))
@test_throws ArgumentError match_responses(rs; stim = "s1", resp = "r1", t = (1, 1))
@test_throws ArgumentError match_responses(rs; stim = "s1", resp = "r1", t = (-1, 1))
@test_throws ArgumentError match_responses(rs; stim = r"s|r", resp = "r1", t = (0, 1))

@info "Test: bin(), assign_bins(), assign_bins!(), bin_table()"
# rules as Julia code (used in the history)
bn = bin(
    "a, b", ["s1", "s2"]; prev = ("s1", r"^s" => (0, 2)), next = "r1" => (0.2, 1),
    not_next = "r2", cols = (; correct = true, response_time = (0.2, 0.8)),
)
@test repr(bn) ==
      "bin(\"a, b\", [\"s1\", \"s2\"]; prev = (\"s1\", r\"^s\" => (0.0, 2.0)), next = \"r1\" => (0.2, 1.0), not_next = \"r2\", cols = (correct = true, response_time = (0.2, 0.8)))"
@test repr(eval(Meta.parse(repr(bn)))) == repr(bn)
@test_throws ArgumentError bin("", "s1")
@test_throws ArgumentError bin("a;b", "s1")
@test_throws ArgumentError bin("a", "")
@test_throws ArgumentError bin("a", String[])
@test_throws ArgumentError bin("a", "s1"; next = 1)
@test_throws ArgumentError bin("a", "s1"; next = "r1" => (1, 0.2))
@test_throws ArgumentError bin("a", "s1"; next = "r1" => 1)
@test_throws ArgumentError bin("a", "s1"; cols = (; response_time = (1, 0)))
# times of the events in each bin (rs: see match_responses())
bn_t(b; o = rs2, kw...) = begin
    x = assign_bins(o, b; kw...)
    b isa Vector ? x : x.markers.start[x.markers.bins .== b.name]
end
bn_t(name::String, ev; kw...) = bn_t(bin(name, ev; kw...))
# neighbouring events
@test bn_t("b", "s1"; prev = "r1") == [3.0, 14.0, 16.0]
@test bn_t("b", "s1"; next = "r1") == [1.0]
@test bn_t("b", "s1"; not_prev = "r1") == [1.0, 8.0]
@test bn_t("b", r"^s"; next = ["r2", "n"]) == [3.0, 5.0, 8.0, 16.5]
@test bn_t("b", r"^s"; not_next = r"^r") == [8.0, 14.0, 16.0]
# sequences, in the order of time
@test bn_t("b", "s1"; prev = ("r2", "r1")) == Float64[]
@test bn_t("b", "s2"; prev = ("r2", "r1")) == [5.0]
@test bn_t("b", "s2"; prev = ("r1", "r2")) == Float64[]
@test bn_t("b", "s1"; next = ("r2", "r1")) == [3.0]
@test bn_t("b", "s1"; not_next = ("r2", "r1")) == [1.0, 8.0, 14.0, 16.0]
@test bn_t("b", "s1"; prev = "r1", next = "r2") == [3.0]
# time windows, both limits included, also after other events
@test bn_t("b", "s1"; next = "r1" => (0.2, 0.5)) == [1.0]
@test bn_t("b", "s1"; next = "r1" => (0.2, 0.6)) == [1.0, 3.0]
@test bn_t("b", "s2"; next = "r2" => (0.2, 0.9)) == [16.5]
@test bn_t("b", "s2"; next = "r2" => (0.2, 1)) == [5.0, 16.5]
@test bn_t("b", "s1"; next = "r2" => (0, 1)) == [3.0, 16.0]
@test bn_t("b", "s1"; not_next = r"^r" => (0, 1)) == [8.0, 14.0]
@test bn_t("b", "s2"; prev = "s1" => (0, 2)) == [5.0, 16.5]
@test bn_t("b", "s2"; prev = "s1" => (0, 1)) == [16.5]
@test bn_t("b", "s1"; next = ("r2" => (0, 1), "r1")) == [3.0]
@test bn_t("b", "s1"; next = ("r2" => (0, 1), "r1" => (0.5, 0.55))) == Float64[]
# all possible sequences are tried: only the second r2 is followed by s1
@test bn_t("b", "s2"; next = ("r2" => (0, 2), "s1")) == [5.0]
# a pause separates the events
@test bn_t("b", "s1"; next = "r1" => (0, 1)) == [1.0, 3.0]
@test bn_t("b", "r1"; prev = r"^s" => (0, 1)) == [1.5, 3.6]
# columns of the markers
@test bn_t("b", r"^s"; cols = (; correct = true)) == [1.0, 5.0, 16.5]
@test bn_t("b", r"^s"; cols = (; correct = true, response_time = (0.4, 0.5))) == [1.0, 16.5]
@test bn_t("b", r"^s"; cols = (; response = missing)) == [8.0, 14.0, 16.0]
@test bn_t("b", r"^s"; cols = (; response = ["r1", missing])) == [1.0, 8.0, 14.0, 16.0]
@test bn_t("b", r"."; cols = (; response = r"1$")) == [1.0, 12.0]
@test_throws ArgumentError assign_bins(rs, bin("b", "s1"; cols = (; correct = true)))
# marker types: other markers are not neighbours
@test bn_t(bin("b", "s2"; prev = "s1"); marker_type = "stim") == [5.0, 16.5]
@test bn_t(bin("b", "s2"; prev = "s1")) == [16.5]
bn_b = add_marker(rs2; type = "BAD", start = 1.2, len = 0.1, value = "x")
@test bn_t(bin("b", "s1"; next = "r1"); o = bn_b) == [1.0]
# markers in any order
bn_r = deepcopy(rs2)
bn_r.markers = bn_r.markers[end:-1:1, :]
@test sort(bn_t(bin("b", "s2"; prev = ("r2", "r1")); o = bn_r)) == [5.0]
# several bins
bn_v = [
    bin("s1 all", "s1"),
    bin("correct", ["s1", "s2"]; cols = (; correct = true)),
    bin("s1 after r1", "s1"; prev = "r1"),
    bin("none", "s9"),
]
bn_o = assign_bins(rs2, bn_v)
@test !("bins" in names(rs2.markers))
@test bn_o.markers.bins[[1, 2, 3, 6]] ==
      ["s1 all;correct", "", "s1 all;s1 after r1", "correct"]
@test bin_table(bn_o).bin == ["s1 all", "correct", "s1 after r1"]
@test bin_table(bn_o).events == [5, 3, 3]
@test bin_table(bn_o).response_time ≈ [0.45, 0.5, 0.4]
@test eval(Meta.parse(replace(bn_o.history[end], "(obj" => "(rs2"))).markers.bins ==
      bn_o.markers.bins
@test_throws ArgumentError bin_table(rs2)
@test_throws ArgumentError assign_bins(rs2, [bn_v[1], bn_v[1]])
# the name of a marker value: only for the same events
@test bn_t("s1", "s1") == [1.0, 3.0, 8.0, 14.0, 16.0]
@test_throws ArgumentError bn_t("s2", "s1")
@test_throws ArgumentError bn_t("s1", "s1"; next = "r1")

@info "Test: epoch(), get_epochs(), average_epochs() with bins"
bn_d = deepcopy(bn_o)
bn_d.data = randn(NA.Random.Xoshiro(1), 1, 2000, 1)
bn_e = epoch(bn_d; bins = :all, offset = 0.2, ep_len = 1)
# one epoch per event, also if it is in several bins
# (the onsets include the pause of 5 s)
@test bn_e.epochs.onset ≈ [1.0, 3.0, 5.0, 8.0, 14.0, 21.0, 21.5] .- 0.2
@test bn_e.epochs.condition == ["s1", "s1", "s2", "s1", "s1", "s1", "s2"]
@test epoch_conditions(bn_e) == ["s1 all", "correct", "s1 after r1"]
@test get_epochs(bn_e; condition = "s1 all") == [1, 2, 4, 5, 6]
@test get_epochs(bn_e; condition = "correct") == [1, 3, 7]
@test get_epochs(bn_e; condition = "s2") == [3, 7]
@test get_epochs(bn_e; condition = ["correct", "s1 after r1"]) == [1, 2, 3, 5, 6, 7]
@test get_epochs(bn_e; condition = r"^corr") == [1, 3, 7]
# selected bins only
bn_c = epoch(bn_d; bins = "correct", offset = 0.2, ep_len = 1)
@test bn_c.epochs.bins == fill("correct", 3)
@test bn_c.data == bn_e.data[:, :, [1, 3, 7]]
@test epoch(bn_d; bins = ["correct", "s1 after r1"], ep_len = 0.5).epochs.bins ==
      ["correct", "s1 after r1", "correct", "s1 after r1", "s1 after r1", "correct"]
# epochs of marker values keep the bins; without events in bins there is no column
@test epoch(bn_d; marker_value = "s2", ep_len = 0.5).epochs.bins == ["correct", "correct"]
@test !("bins" in names(epoch(bn_d; marker_value = "n", ep_len = 0.5).epochs))
@test_throws ArgumentError epoch(bn_d; bins = "none", ep_len = 1)
@test_throws ArgumentError epoch(bn_d; bins = :some, ep_len = 1)
@test_throws ArgumentError epoch(bn_d; bins = :all, marker_value = "s1", ep_len = 1)
@test_throws ArgumentError epoch(rs2; bins = :all, ep_len = 1)
# condition labels with the name of a bin with other epochs
@test_throws ArgumentError epoch(
    bn_d; bins = :all, ep_len = 1, condition = Dict("s2" => "correct"),
)
# numbers of epochs, also of the rejected ones
bn_j = deepcopy(bn_e)
bn_j.epochs[3, :reject] = true
@test bin_table(bn_j).epochs == [5, 2, 3]
@test bin_table(bn_j).rejected == [0, 1, 0]
# average of a bin
bn_a = average_epochs(bn_e; condition = "correct")
@test bn_a.data[1, :, 1] ≈ vec(NA.mean(bn_e.data[1, :, [1, 3, 7]]; dims = 2))
@test bn_a.epochs.condition[1] == "correct" && bn_a.epochs.bins[1] == "correct"
@test eltype(bn_a.epochs.bins) == String
@test bin_table(bn_a).epochs[bin_table(bn_a).bin .== "correct"] == [3]
@test average_epochs(bn_e; condition = "s2").epochs.condition[1] == "s2"
# conditions with common epochs cannot be equalized
@test_throws ArgumentError equalize_epochs(bn_e)
bn_j.epochs[7, :reject] = true
bn_q = equalize_epochs(bn_j; condition = ["correct", "s1 after r1"], method = :mintime)
@test length(get_epochs(bn_q; condition = "s1 after r1")) == 1
@test length(get_epochs(bn_q; condition = "correct")) == 1
@test_throws ArgumentError equalize_epochs(bn_e; condition = ["correct", "x"])
# joined with an object without bins
bn_n = append_epochs(bn_e, epoch(rs; marker_value = "s1", offset = 0.2, ep_len = 1))
@test get_epochs(bn_n; condition = "correct") == [1, 3, 7]
# files: markers (CSV), object (JLD2)
mktempdir() do dir
    f = joinpath(dir, "m.csv")
    export_markers(bn_o; file_name = f)
    bn_i = add_marker(rs, import_markers(f); replace = true)
    @test NA._bins(bn_i.markers) == NA._bins(bn_o.markers)
    f = joinpath(dir, "e.hdf")
    save_neuro(bn_e; file_name = f)
    @test load_neuro(f).epochs.bins == bn_e.epochs.bins
end
# files of other programs: bins, responses
mktempdir() do dir
    f = joinpath(dir, "e.nwb")
    export_nwb(bn_e; file_name = f)
    x = import_nwb(f)
    @test get_epochs(x; condition = "correct") == [1, 3, 7]
    @test x.epochs.response_time[1] ≈ 0.5
    f = joinpath(dir, "e-epo.fif")
    export_fiff(bn_e; file_name = f)
    x = import_fiff(f)
    @test get_epochs(x; condition = "correct") == [1, 3, 7]
    @test x.epochs.correct == bn_e.epochs.correct
    export_bids(bn_o; root = joinpath(dir, "bids"), subject = "01", task = "t")
    x = import_markers(
        joinpath(dir, "bids", "sub-01", "eeg", "sub-01_task-t_events.tsv"),
    )
    @test NA._bins(x) == NA._bins(bn_o.markers)
end
# study: the bins are the conditions
mktempdir() do dir
    for k = 1:2
        x = deepcopy(bn_e)
        x.data .+= k
        k == 2 && (x.epochs[1, :reject] = true)
        save_neuro(x; file_name = joinpath(dir, "s$k.hdf"))
    end
    st_b = study_create(["s1.hdf", "s2.hdf"]; root = dir)
    x = study_overview(st_b)
    @test x.conditions == ["s1 all", "correct", "s1 after r1"]
    @test x.epochs.n_epochs == [5, 3, 3, 4, 2, 3]
    @test x.epochs.n_rejected == [0, 0, 0, 1, 1, 0]
    study_measure!(st_b, :avg; ch = "eeg")
    @test Set(st_b.measures[:avg].conditions) == Set(x.conditions)
    m = study_avg_measures(st_b; t = (0, 0.5), condition = "correct")
    @test m.n_epochs == [3, 2]
    e = findall(0 .<= round.(bn_e.epoch_time; digits = 6) .<= 0.5)
    @test m.mean[1] ≈ NA.mean(bn_e.data[1, e, [1, 3, 7]]) + 1
    study_measure!(st_b, :avg; ch = "eeg", condition = ["s2", "correct"], force = true)
    @test Set(st_b.measures[:avg].conditions) == Set(["s2", "correct"])
end

@info "Test: channel2marker()"
@test nrow(eeg_mrk.markers) == 45
unique(eeg_mrk.data[28, :, :])
# the marker level is the highest value of the Mark2 channel
idx = getindex.(findall(eeg_mrk.data[28, :, :] .== maximum(eeg_mrk.data[28, :, :])), 1)
eeg_mrk.data[28, idx, :] .= 1.0
idx = getindex.(findall(eeg_mrk.data[28, :, :] .!= 1.0), 1)
eeg_mrk.data[28, idx, :] .= 0.0
channel2marker!(eeg_mrk; ch = "Mark2", type = "stim")
@test nrow(eeg_mrk.markers) == 1094

@info "Test: epoch()"
eeg_mrk2 = epoch(eeg_mrk; marker_value = "1", offset = 0.2, ep_len = 1.2)
@test size(eeg_mrk2) == (29, 240, 1049)
# each epoch contains its marker at the offset (other markers inside the epoch are kept)
m_tmp = eeg_mrk2.markers[eeg_mrk2.markers.value .== "1", :]
@test any(isapprox.(m_tmp.start, 0.2; atol = 1e-9)) &&
      any(isapprox.(m_tmp.start, 1.2 + 0.2; atol = 1e-9))
@test all(0 .<= eeg_mrk2.markers.start .< 1.2 * 1049)
e10 = epoch(eeg; ep_len = 10)
@test size(e10) == (24, 2560, 120)
e2 = subepoch(e10; ep_start = 2.0, ep_end = 3.996)
@test size(e2) == (24, 512, 120)

@info "Test: join_epochs()"
eeg = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edfplus.edf"))
e10 = epoch(eeg; ep_len = 10)
keep_epoch!(e10; ep = 1:10)
e10_tmp = join_epochs(e10, e10)
@test size(e10_tmp) == (29, 4000, 10)

@info "Test: create_object()"
@test create_object(data_type = "eeg") isa NA.NEURO
@test create_object(data_type = "ecog") isa NA.NEURO
@test create_object(data_type = "seeg") isa NA.NEURO
@test create_object(data_type = "meg") isa NA.NEURO
@test create_object(data_type = "nirs") isa NA.NEURO
@test create_object(data_type = "mep") isa NA.NEURO
@test create_object(data_type = "sensors") isa NA.NEURO
@test create_object(data_type = "eda") isa NA.NEURO

@info "Test: add_channel()"
e = create_object(; data_type = "ecog")
e.header.recording[:sampling_rate] = 10
add_channel!(
    e;
    data = rand(2, 10, 1),
    label = ["ecog1", "ecog2"],
    type = repeat(["ecog"], 2),
    unit = repeat(["μV"], 2),
)
@test size(e.data) == (2, 10, 1)
# new channels: no filter (Nyquist frequency, 0 Hz)
@test e.header.recording[:lowpass] == [5.0, 5.0] &&
      e.header.recording[:highpass] == [0.0, 0.0]
@test e.header.recording[:notch] == [Float64[], Float64[]]
@test e.header.recording[:notch][1] !== e.header.recording[:notch][2]

@info "Test: add_channel(obj1, obj2)"
# EEG with channels of another object (e.g. separately recorded EOG/ECG)
e_ab = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
e_ab = keep_epoch(epoch(e_ab; ep_len = 10); ep = 1:10)
e_a = keep_channel(e_ab; ch = ["Fp1", "Fp2", "Cz"])
e_b = keep_channel(e_ab; ch = ["O1", "O2", "ECG"])
e_b.header.recording[:bad_channel][2] = true
e_b.header.recording[:lowpass][1] = 40.0
e_b.header.recording[:notch][1] = [50.0]
e_m = add_channel(e_a, e_b)
@test labels(e_m) == ["Fp1", "Fp2", "Cz", "O1", "O2", "ECG"]
@test e_m.data[4:6, :, :] == e_b.data
r = e_m.header.recording
@test r[:channel_type][4:6] == e_b.header.recording[:channel_type]
@test r[:unit][4:6] == e_b.header.recording[:unit]
@test r[:bad_channel][4:6] == [false, true, false]
@test r[:lowpass][4] == 40.0 && r[:notch][4] == [50.0]
@test r[:notch][4] !== e_b.header.recording[:notch][1]
@test r[:gain][4:6] == e_b.header.recording[:gain]
@test sort(e_m.locs[!, :label]) ==
      sort(e_ab.locs[in(labels(e_m)).(e_ab.locs[!, :label]), :label])
@test length(e_m.history) == length(e_a.history) + 1
@test e_m.history[end] ==
      "add_channel(obj, <not stored: NEURO>; ch=[\"O1\", \"O2\", \"ECG\"])"
e_m = add_channel(e_a, e_b; ch = r"^O")
@test labels(e_m)[4:end] == ["O1", "O2"]
e_m = deepcopy(e_a)
add_channel!(e_m, e_b; ch = "ECG")
@test labels(e_m)[end] == "ECG"
@test_throws ArgumentError add_channel(e_a, e_a)
@test_throws ArgumentError add_channel(e_a, keep_epoch(e_b; ep = 1:5))
@test_throws ArgumentError add_channel(e_a, resample(e_b; new_sr = 128))
# EEG recorded simultaneously with NIRS: EEG channels appended to the NIRS object
n_m = import_nirs(joinpath(testfiles_path, "nirs", "fnirs-test-nirs.nirs"))
e_n = create_object(; data_type = "eeg")
e_n.header.recording[:sampling_rate] = sr(n_m)
add_channel!(e_n; data = rand(2, epoch_len(n_m), 1), label = ["Fp1", "Cz"],
    type = ["eeg", "eeg"], unit = ["μV", "μV"])
n_m2 = add_channel(n_m, e_n)
@test labels(n_m2)[(end - 1):end] == ["Fp1", "Cz"] && datatype(n_m2) == "nirs"
@test n_m2.header.recording[:optode_pairs] == n_m.header.recording[:optode_pairs]
@test_throws ArgumentError add_channel(n_m, n_m)
# objects with channels of several types: header fields of all types are kept consistent
r = n_m2.header.recording
@test length(r[:gain]) == nchannels(n_m2) && length(r[:transducers]) == nchannels(n_m2)
@test haskey(r, :reference) && haskey(r, :line_frequency)
# functions for a channel type use the channels of that type (EEG referencing of a NIRS
# object with EEG channels)
d0 = copy(n_m2.data)
reference!(n_m2; method = :avg)
@test n_m2.data[1:(end - 2), :, :] == d0[1:(end - 2), :, :]
@test n_m2.data[(end - 1):end, :, :] != d0[(end - 1):end, :, :]
n_m3 = delete_channel(n_m2; ch = "Cz")
@test length(n_m3.header.recording[:gain]) == nchannels(n_m3)
@test_throws ArgumentError reference(n_m; method = :avg)
@test_throws ArgumentError NA._ptp_thresholds(n_m2, 100, "reject")
# NIRS channels appended to an EEG object: optical channels first, optode description
e_n3 = add_channel(e_n, n_m)
r = e_n3.header.recording
n_opt = length(n_m.header.recording[:wavelength_index])
@test datatype(e_n3) == "eeg"
@test labels(e_n3)[1:n_opt] == labels(n_m)[1:n_opt]
@test labels(e_n3)[(n_opt + 1):(n_opt + 2)] == ["Fp1", "Cz"]
@test e_n3.data[1:n_opt, :, :] == n_m.data[1:n_opt, :, :]
@test e_n3.data[(n_opt + 1):(n_opt + 2), :, :] == e_n.data
@test r[:optode_pairs] == n_m.header.recording[:optode_pairs]
@test r[:wavelength_index] == n_m.header.recording[:wavelength_index]
@test r[:wavelengths] == n_m.header.recording[:wavelengths]
@test length(r[:gain]) == nchannels(e_n3)
@test all(in(e_n3.locs[!, :label]), n_m.header.recording[:optode_labels])
c = od2conc(intensity2od(e_n3))
@test count(==("nirs_hbo"), c.header.recording[:channel_type]) == n_opt ÷ 2
@test get_channel(c; type = "eeg") == ["Fp1", "Cz"]
@test_throws ArgumentError add_channel(n_m, e_n3)
# join_epochs(), append_epochs(): bad channels of both objects, missing header fields
e_j1 = keep_epoch(e_a; ep = 1:2)
e_j2 = keep_epoch(e_a; ep = 3:4)
e_j2.header.recording[:bad_channel][3] = true
e_j = join_epochs(e_j1, e_j2)
@test e_j.header.recording[:bad_channel] == [false, false, true]
e_j = append_epochs(e_j1, e_j2)
@test e_j.header.recording[:bad_channel] == [false, false, true]
e_j3 = deepcopy(e_j2)
edit!(e_j3, :channels; ch = "Cz", type = "eog")
@test_throws ArgumentError join_epochs(e_j1, e_j3)

@info "Test: add_channel(): pos"
lbl = labels(e10)
d = rand(2, epoch_len(e10), nepochs(e10))
e_i = add_channel(e10; data = d, label = ["X1", "X2"], type = ["eeg", "eeg"],
    unit = ["μV", "μV"], pos = 3)
@test labels(e_i) == vcat(lbl[1:2], ["X1", "X2"], lbl[3:end])
@test e_i.data[3:4, :, :] == d
@test e_i.data[[1, 2, 5], :, :] == e10.data[[1, 2, 3], :, :]
r = e_i.header.recording
@test r[:channel_type][3:4] == ["eeg", "eeg"] && r[:unit][3:4] == ["μV", "μV"]
@test r[:lowpass][3] == sr(e10) / 2 && r[:highpass][3] == 0.0 && r[:gain][3] == 1.0
@test r[:lowpass][5] == e10.header.recording[:lowpass][3]
@test r[:bad_channel] == vcat(e10.header.recording[:bad_channel][1:2], [false, false],
    e10.header.recording[:bad_channel][3:end])
@test channel_order(e_i) == NA._sort_channels(r[:channel_type])
@test length(e_i.history) == length(e10.history) + 1
@test startswith(e_i.history[end], "add_channel(obj; label=[\"X1\", \"X2\"]")
# first and last position
e_i = add_channel(
    e10;
    data = d[1:1, :, :],
    label = "X",
    type = "eeg",
    unit = "μV",
    pos = 1,
)
@test labels(e_i)[1] == "X" && labels(e_i)[2:end] == lbl
e_i = add_channel(e10; data = d[1:1, :, :], label = "X", type = "eeg", unit = "μV",
    pos = length(lbl) + 1)
@test labels(e_i) == vcat(lbl, "X")
e_i = deepcopy(e10)
add_channel!(e_i; data = d[1:1, :, :], label = "X", type = "eeg", unit = "μV", pos = 2)
@test labels(e_i)[2] == "X"
@test_throws ArgumentError add_channel(e10; data = d[1:1, :, :], label = "X",
    type = "eeg",
    unit = "μV", pos = 0)
@test_throws ArgumentError add_channel(e10; data = d[1:1, :, :], label = "X",
    type = "eeg",
    unit = "μV", pos = length(lbl) + 2)
@test_throws ArgumentError add_channel(e10; data = d[1:1, :, :], label = "Fp1",
    type = "eeg",
    unit = "μV", pos = 2)
# MEG: magnetometer list renumbered
meg = import_fiff(joinpath(testfiles_path, "meg", "meg-test-fiff.fif"))
m_i = add_channel(meg; data = zeros(1, epoch_len(meg), nepochs(meg)), label = "MAGX",
    type = "mag", unit = "fT", pos = 1)
@test labels(m_i)[m_i.header.recording[:magnetometers]] ==
      vcat("MAGX", labels(meg)[meg.header.recording[:magnetometers]])
@test m_i.header.recording[:coil_loc][2:end, :] == meg.header.recording[:coil_loc]

@info "Test: create_time()"
e = create_object(; data_type = "ecog")
e.header.recording[:sampling_rate] = 10
add_channel!(
    e;
    data = rand(2, 10, 1),
    label = ["ecog1", "ecog2"],
    type = repeat(["ecog"], 2),
    unit = repeat(["μV"], 2),
)
create_time!(e; fs = 5)
@test e.header.recording[:sampling_rate] == 5
@test length(e.time_pts) == 10

@info "Test: delete_optode()"
n = import_snirf(joinpath(testfiles_path, "nirs", "fnirs-test-snirf.snirf"))
@test size(n.header.recording[:optode_pairs]) == (72, 2)
@test nrow(n.locs) == 36
@test size(n) == (72, 500, 1)
delete_optode!(n; opt = 1)
@test size(n.header.recording[:optode_pairs]) == (70, 2)
@test nrow(n.locs) == 35
@test size(n) == (70, 500, 1)

@info "Test: electrode impedances of the header"
imp_h(o) = o.header.recording[:impedance]
e_z = keep_epoch(
    epoch(import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf")); ep_len = 10);
    ep = 1:3,
)
@test length(imp_h(e_z)) == nchannels(e_z) && all(isnan, imp_h(e_z))
# impedance = number of the channel, to follow the channels
e_z.header.recording[:impedance] = collect(1.0:nchannels(e_z))
z_of(o, l) = imp_h(o)[findfirst(==(l), labels(o))]
z0 = Dict(zip(labels(e_z), imp_h(e_z)))
follows(o) = length(imp_h(o)) == nchannels(o) && all(l -> z_of(o, l) == z0[l], labels(o))
@test follows(delete_channel(e_z; ch = ["Fp2", "O1"]))
@test follows(keep_channel(e_z; ch = ["Cz", "O2", "ECG"]))
o_z = reorder_channels(e_z; order = reverse(labels(e_z)))
@test labels(o_z) == reverse(labels(e_z)) && follows(o_z)
@test z_of(edit(e_z, :channels; ch = "Cz", name = "Q1"), "Q1") == z0["Cz"]
# added channel: unknown
a_z = add_channel(
    e_z; data = zeros(1, epoch_len(e_z), nepochs(e_z)), label = "new", type = "eeg",
    unit = "μV")
@test isnan(z_of(a_z, "new")) && z_of(a_z, "ECG") == z0["ECG"]
@test length(imp_h(a_z)) == nchannels(a_z)
# channels of another object
@test follows(
    add_channel(
        keep_channel(e_z; ch = ["Cz", "Fp1"]),
        keep_channel(e_z; ch = ["O2", "O1"]),
    ),
)
# an object without this field (saved by an older version)
old_z = keep_channel(e_z; ch = ["O2", "O1"])
delete!(old_z.header.recording, :impedance)
o_z = add_channel(keep_channel(e_z; ch = ["Cz", "Fp1"]), old_z)
@test isequal(imp_h(o_z)[3:4], [NaN, NaN]) && z_of(o_z, "Cz") == z0["Cz"]
@test !haskey(delete_channel(old_z; ch = "O1").header.recording, :impedance)
@test_throws ArgumentError channel_reject(old_z; ch = "all", method = :imp)
# joined recordings: the highest known impedance
j_z = deepcopy(e_z)
j_z.header.recording[:impedance][1:3] = [NaN, 1, 100]
j2_z = deepcopy(e_z)
j2_z.header.recording[:impedance][4] = NaN
NA._merge_headers!(j_z, j2_z)
@test imp_h(j_z)[1:5] == [1, 2, 100, 4, 5]
# new objects
n_z = create_object(; data_type = "eeg")
create_data!(n_z; data = rand(2, 100, 1), fs = 10, type = "eeg")
@test isequal(imp_h(n_z), [NaN, NaN])
# saved and loaded
f_z = joinpath(mktempdir(), "impedance.hdf")
save_neuro(e_z; file_name = f_z)
@test imp_h(load_neuro(f_z)) == imp_h(e_z)
@test follows(load_neuro(f_z; ch = ["O2", "Cz"]))
# printed
@test occursin("impedance: 1.0 kΩ", NA._channel_info(e_z, 1))
@test !occursin("impedance", NA._channel_info(a_z, NA._single_channel(a_z, "new")))
# montage: the higher impedance of the pair; other channels are kept
m_z = reference(e_z; method = :custom, ref_list = ["Fp1-F3", "Cz"], ref_name = "test")
@test z_of(m_z, "Fp1-F3") == max(z0["Fp1"], z0["F3"]) && z_of(m_z, "Cz") == z0["Cz"]
@test z_of(m_z, "ECG") == z0["ECG"] && length(imp_h(m_z)) == nchannels(m_z)
e_z.header.recording[:impedance][findfirst(==("F3"), labels(e_z))] = NaN
@test isnan(
    z_of(
        reference(e_z; method = :custom, ref_list = ["Fp1-F3"], ref_name = "test"),
        "Fp1-F3",
    ),
)
# EEG channels of a NIRS object: OD and concentration channels are inserted before them
n_eeg_z = import_nirs(joinpath(testfiles_path, "nirs", "fnirs-test-nirs.nirs"))
_add_z!(o) = add_channel!(
    o; data = zeros(1, epoch_len(o), nepochs(o)), label = "Cz", type = "eeg",
    unit = "μV")
_add_z!(n_eeg_z)
n_eeg_z.header.recording[:impedance][end] = 7
n_eeg_z.header.recording[:gain][end] = 2
intensity2od!(n_eeg_z)
od2conc!(n_eeg_z)
@test length(imp_h(n_eeg_z)) == nchannels(n_eeg_z) && z_of(n_eeg_z, "Cz") == 7
@test n_eeg_z.header.recording[:gain][findfirst(==("Cz"), labels(n_eeg_z))] == 2
@test count(!isnan, imp_h(n_eeg_z)) == 1

@info "Test: delete_channel() / keep_channel() (NIRS)"
n2 = import_nirs(joinpath(testfiles_path, "nirs", "fnirs-test-nirs.nirs"))
intensity2od!(n2)
od2conc!(n2)
has_label(o, l) = l in labels(o)
nlab(o) = length(o.header.recording[:wavelength_index])
# a single channel is deleted with the other wavelengths of its optode pair
d2 = delete_channel(n2; ch = "S1_D2 690")
@test !has_label(d2, "S1_D2 690") && !has_label(d2, "S1_D2 830") &&
      has_label(d2, "S1_D2 690 OD")
@test nchannels(d2) == nchannels(n2) - 2
@test nlab(d2) == nlab(n2) - 2 && size(d2.header.recording[:optode_pairs], 1) == nlab(d2)
@test od2conc(d2) isa NA.NEURO
# keeping one wavelength keeps the other wavelengths of the pair
@test sort(labels(keep_channel(n2; ch = "S1_D1 690"))) == ["S1_D1 690", "S1_D1 830"]
# keeping only the concentration channels
hb = keep_channel(n2; ch = get_channel(n2; type = ["nirs_hbo", "nirs_hbr"]))
@test labels(hb) == ["S1_D1 HbO", "S1_D1 HbR", "S1_D2 HbO", "S1_D2 HbR"]
@test nlab(hb) == 4 && all(iszero, hb.header.recording[:wavelength_index])
# all channels of a source-detector pair; optodes are kept
dp = delete_channel(n2; pair = "S1_D2")
@test !any(startswith("S1_D2"), labels(dp))
@test nchannels(dp) == nchannels(n2) - 7
@test dp.header.recording[:optode_labels] == n2.header.recording[:optode_labels]
@test nrow(dp.locs) == nrow(n2.locs)
@test_throws ArgumentError delete_channel(n2; pair = "S1-D2")
@test_throws ArgumentError delete_channel(n2; pair = "S9_D1")
dp2 = deepcopy(n2)
delete_channel!(dp2; pair = ["S1_D2"])
@test labels(dp2) == labels(dp)
@test dp.history[end] == "delete_channel(obj; pair=\"S1_D2\")"
@test_throws ArgumentError delete_channel(n2)
@test_throws ArgumentError delete_channel(n2; ch = "S1_D2 690", pair = "S1_D2")
@test_throws ArgumentError delete_channel(eeg; pair = "S1_D2")
# deleting an optode removes its concentration channels too
d_opt = delete_optode(n2; opt = findfirst(==("D2"), n2.header.recording[:optode_labels]))
@test !any(startswith("S1_D2"), labels(d_opt))
@test nlab(d_opt) == size(d_opt.header.recording[:optode_pairs], 1)

##
## values: synthetic signals and marker bookkeeping
##

eeg = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
e10 = epoch(eeg; ep_len = 10)
keep_epoch!(e10; ep = 1:10)

@info "Test: channel_reject() / epoch_reject() (injected faults)"
# synthetic recording: a common signal plus small independent noise in each channel
e_rej = keep_channel(crop(eeg; seg = (0, 60)); ch = "eeg")
load_locs!(
    e_rej;
    file_name = joinpath(testfiles_path, "locs", "standard-10-20-cap19-elmiko.ced"),
)
e_rej = epoch(e_rej; ep_len = 2)
rng_ = NA.Random.MersenneTwister(7)
ch_n, ep_l, ep_n = size(e_rej.data)
t_ = collect(0:(ep_l * ep_n - 1)) ./ sr(e_rej)
common =
    20 .* sin.(2π .* 10 .* t_) .+ 10 .* sin.(2π .* 3 .* t_) .+ 5 .* randn(rng_, length(t_))
for idx = 1:ch_n
    e_rej.data[idx, :, :] = reshape(common .+ 5 .* randn(rng_, length(t_)), ep_l, ep_n)
end
l_ = labels(e_rej)
ix_(l) = findfirst(==(l), l_)
@test !any(channel_reject(e_rej; ch = "eeg"))
e_bad = deepcopy(e_rej)
e_bad.data[ix_("F3"), :, :] .= 0.0                                      # flat
e_bad.data[ix_("C4"), :, :] .+= 40 .* randn(rng_, ep_l, ep_n)            # noise
for ep_idx = 1:ep_n
    e_bad.data[ix_("P3"), 100:110, ep_idx] .+= 300                      # pops
end
@test findall(channel_reject(e_bad; ch = "eeg", method = :flat)) == [ix_("F3")]
@test findall(channel_reject(e_bad; ch = "eeg", method = :amp, amp_t = 200)) == [ix_("P3")]
# the flat channel is also far from the median signal
for m in (:rmse, :rmsd, :euclid)
    @test findall(channel_reject(e_bad; ch = "eeg", method = m)) ==
          sort([ix_("F3"), ix_("C4"), ix_("P3")])
end
for m in (:p2p, :tkeo)
    @test findall(channel_reject(e_bad; ch = "eeg", method = m)) ==
          sort([ix_("C4"), ix_("P3")])
end
@test findall(channel_reject(e_bad; ch = "eeg", method = :var)) ==
      sort([ix_("F3"), ix_("C4"), ix_("P3")])
# the flat channel is not peaked
bc = channel_reject(e_bad; ch = "eeg", method = :kurt)
@test bc[ix_("P3")] && !bc[ix_("F3")]
@test findall(channel_reject(e_bad; ch = "eeg", method = :z)) == [ix_("P3")]
@test ix_("F3") in findall(channel_reject(e_bad; ch = "eeg", method = :ransac))
@test ix_("C4") in findall(channel_reject(e_bad; ch = "eeg", method = :ransac))
e_bad = deepcopy(e_rej)
e_bad.data[ix_("C3"), :, 2] .= 0.0                                      # flat epoch
e_bad.data[ix_("O1"), 256:end, 3] .+= 200                               # jump
e_bad.data[ix_("T3"), 200:400, 4] .+= 30 .* randn(rng_, 201)            # muscle
@test epoch_reject(e_bad; ch = "eeg", method = :flat) == [2]
@test epoch_reject(e_bad; ch = "eeg", method = :amp, amp_t = 150) == [3]
@test epoch_reject(e_bad; ch = "eeg", method = :var) == [2, 3, 4]
@test epoch_reject(e_bad; ch = "eeg", method = :p2p) == [3, 4]
@test 4 in epoch_reject(e_bad; ch = "eeg", method = :tkeo)
@test epoch_reject(e_bad; ch = "eeg", method = :z) == [3, 4]
@test epoch_reject(e_bad; ch = "eeg", method = :var, nbad = 2) == Int64[]
e_rej = deepcopy(e_bad)
epoch_reject!(e_rej; ch = "eeg", method = :flat)
@test findall(e_rej.epochs.reject) == [2]
epoch_reject!(e_rej; ch = "eeg", method = :amp, amp_t = 150)
@test findall(e_rej.epochs.reject) == [2, 3]
@test !any(e_bad.epochs.reject)
# epochs containing bad segments (BAD markers) are marked (2-s epochs)
e_bm = deepcopy(e_bad)
e_bm.markers = e_bm.markers[1:0, :]
add_marker!(e_bm; type = "BAD", start = 1.0, len = 0.5, value = "x")              # epoch 1
add_marker!(e_bm; type = "BAD", start = 9.5, len = 1.0, value = "x")              # epochs 5, 6
add_marker!(e_bm; type = "BAD", start = 13.0, len = 0.5, value = "x", ch = "O2")  # epoch 7, O2
add_marker!(e_bm; type = "stim", start = 17.0, value = "s1")                      # not bad
epoch_reject!(e_bm; ch = "eeg", method = Symbol[])
@test findall(e_bm.epochs.reject) == [1, 5, 6, 7]
# a bad segment of other channels is not used
e_bm.epochs.reject .= false
epoch_reject!(e_bm; ch = "Fp1", method = Symbol[])
@test findall(e_bm.epochs.reject) == [1, 5, 6]
# detection and bad segments together; bad segments not used
e_bm.epochs.reject .= false
epoch_reject!(e_bm; ch = "eeg", method = :flat)
@test findall(e_bm.epochs.reject) == [1, 2, 5, 6, 7]
e_bm.epochs.reject .= false
epoch_reject!(e_bm; ch = "eeg", method = :flat, bad_markers = false)
@test findall(e_bm.epochs.reject) == [2]
# a segment longer than its epoch: the next epoch is rejected only if it is its continuation in
# the recording
e_long = deepcopy(eeg)
e_long.markers = e_long.markers[1:0, :]
for t in (20.0, 22.0, 100.0)
    add_marker!(e_long; type = "stim", start = t, value = "A")
end
add_marker!(e_long; type = "BAD", start = 21.5, len = 1.0, value = "manual")
add_marker!(e_long; type = "BAD", start = 23.5, len = 2.0, value = "manual")
e_long2 = epoch(e_long; marker_value = "A", ep_len = 2, exclude_bad_segments = false)
@test NA._bad_marker_epochs(e_long2, ["Fp1"]) == [1, 2]
delete_epoch!(e_long2; ep = 2)
epoch_reject!(e_long2; ch = "eeg", method = Symbol[])
@test e_long2.epochs.onset == [20.0, 100.0] && e_long2.epochs.reject == [true, false]
# fixed-length epochs: all epochs of the segment
e_long3 = epoch(e_long; ep_len = 1, exclude_bad_segments = false)
@test NA._bad_marker_epochs(e_long3, ["Fp1"]) == [22, 23, 24, 25, 26]
@test_throws ArgumentError epoch_reject!(
    e_bm;
    ch = "eeg",
    method = Symbol[],
    bad_markers = false,
)
@test_throws ArgumentError epoch_reject(e_bad; ch = "eeg", nbad = 0)
@test_throws ArgumentError epoch_reject(e_bad; ch = "eeg", nbad = 20)
@test_throws ArgumentError epoch_reject(e_bad; ch = "eeg", method = :var, w = 1)
@test_throws ArgumentError channel_reject(e_bad; ch = "eeg", method = :var, z = 0)

@info "Test: channel_reject() / epoch_reject() (impedance)"
# unknown impedances
@test_throws ArgumentError channel_reject(e_rej; ch = "eeg", method = :imp)
e_imp = deepcopy(e_bad)
r_imp = e_imp.header.recording
r_imp[:impedance] = fill(5.0, nchannels(e_imp))
r_imp[:impedance][ix_("F3")] = 80
r_imp[:impedance][ix_("P3")] = 50
r_imp[:impedance][ix_("O1")] = NaN
@test findall(channel_reject(e_imp; ch = "eeg", method = :imp)) == [ix_("F3")]
@test findall(channel_reject(e_imp; ch = "eeg", method = :imp, imp_t = 10)) ==
      sort([ix_("F3"), ix_("P3")])
@test findall(
    channel_reject(e_imp; ch = "eeg", method = [:amp, :imp], amp_t = 150, tc = 0.01),
) ==
      sort([ix_("F3"), ix_("O1")])
@test channel_reject(e_imp; ch = "F3", method = :imp) == [true]
@test_throws ArgumentError channel_reject(e_imp; ch = "O1", method = :imp)
@test_throws ArgumentError channel_reject(e_imp; ch = "eeg", method = :imp, imp_t = 0)
channel_reject!(e_imp; ch = "eeg", method = :imp)
@test findall(e_imp.header.recording[:bad_channel]) == [ix_("F3")]
@test occursin("imp_t=50.0", e_imp.history[end])
# the channels with high impedance are left out of the detection of bad epochs
# (epoch 2: flat C3, epoch 3: flat Cz)
imp_ep = deepcopy(e_bad)
imp_ep.header.recording[:impedance] = copy(r_imp[:impedance])
imp_ep.data[ix_("F3"), :, :] .= 0.0
imp_ep.data[ix_("Cz"), :, 3] .= 0.0
@test epoch_reject(imp_ep; ch = "eeg", method = :flat) == 1:nepochs(imp_ep)
@test epoch_reject(imp_ep; ch = "eeg", method = [:flat, :imp]) == [2, 3]
@test epoch_reject(imp_ep; ch = "eeg", method = [:flat, :imp], imp_t = 100) ==
      1:nepochs(imp_ep)
@test_throws ArgumentError epoch_reject(imp_ep; ch = "eeg", method = :imp)
@test_throws ArgumentError epoch_reject(imp_ep; ch = "F3", method = [:flat, :imp])
@test_throws ArgumentError epoch_reject(e_rej; ch = "eeg", method = [:flat, :imp])
epoch_reject!(imp_ep; ch = "eeg", method = [:flat, :imp])
@test findall(imp_ep.epochs.reject) == [2, 3]

@info "Test: segment_reject() / segment_reject!()"
# continuous synthetic recording (as above) with injected faults
e_seg = keep_channel(crop(eeg; seg = (0, 60)); ch = "eeg")
load_locs!(
    e_seg;
    file_name = joinpath(testfiles_path, "locs", "standard-10-20-cap19-elmiko.ced"),
)
e_seg.markers = e_seg.markers[1:0, :]
fs_ = sr(e_seg)
n_ = size(e_seg.data, 2)
t_ = collect(0:(n_ - 1)) ./ fs_
common = 20 .* sin.(2π .* 10 .* t_) .+ 10 .* sin.(2π .* 3 .* t_) .+ 5 .* randn(rng_, n_)
for idx = 1:size(e_seg.data, 1)
    e_seg.data[idx, :, 1] = common .+ 5 .* randn(rng_, n_)
end
ls_ = labels(e_seg)
e_seg.data[findfirst(==("C3"), ls_), (10fs_ + 1):(12fs_), 1] .= 0.0         # flat 10-12 s
e_seg.data[findfirst(==("O1"), ls_), (30fs_ + 128):end, 1] .+= 200          # jump at 30.5 s
e_seg.data[findfirst(==("P3"), ls_), (45fs_ + 10):(45fs_ + 20), 1] .+= 500  # pop at 45 s
e_seg.data[findfirst(==("O2"), ls_), (n_ - 384):n_, 1] .= 0.0              # flat end
df = segment_reject(e_seg; ch = "eeg", method = :flat)
@test df.start == [10.0, 59.0] && df.channel == [["C3"], ["O2"]]
@test df.length[1] == 2.0 && df.start[2] + df.length[2] == e_seg.time_pts[end]
df = segment_reject(e_seg; ch = "eeg", method = :amp, amp_t = 300)
@test df.start == [45.0] && df.length == [1.0] && df.channel == [["P3"]]
@test segment_reject(e_seg; ch = "eeg", method = :z).start == [45.0]
@test 30.0 in segment_reject(e_seg; ch = "eeg", method = :p2p).start
@test issubset(
    [10.0, 30.0, 45.0],
    segment_reject(e_seg; ch = "eeg", method = :ransac).start,
)
# 0.7-s segments: only the segments flat in their whole length are flagged
df = segment_reject(e_seg; ch = "C3", method = :flat, seg_len = 0.7)
@test nrow(df) == 1 && df.start[1] >= 10 && df.start[1] + df.length[1] <= 12
@test nrow(segment_reject(e_seg; ch = "eeg", method = :flat, nbad = 2)) == 0
e_sm = deepcopy(e_seg)
segment_reject!(e_sm; ch = "eeg", method = [:flat, :amp], amp_t = 300)
@test e_sm.markers.start == [10.0, 45.0, 59.0]
@test all(==("BAD"), e_sm.markers.type) && all(==("auto"), e_sm.markers.value)
@test all(isempty, e_sm.markers.channel)
# identical markers are not added again
segment_reject!(e_sm; ch = "eeg", method = [:flat, :amp], amp_t = 300)
@test nrow(e_sm.markers) == 3
segment_reject!(e_sm; ch = "eeg", method = :flat, ch_markers = true)
@test nrow(e_sm.markers) == 5 && ["C3"] in e_sm.markers.channel
# the markers are used by epoch() and epoch_reject!()
@test nepochs(epoch(e_sm; ep_len = 2, exclude_bad_segments = true)) == 27
@test !any(e_seg.markers.type .== "BAD")
@test_throws ArgumentError segment_reject(e10; ch = "eeg")
@test_throws ArgumentError segment_reject(e_seg; ch = "eeg", seg_len = 100)
@test_throws ArgumentError segment_reject(e_seg; ch = "eeg", seg_len = 0.001)
@test_throws ArgumentError segment_reject(e_seg; ch = "eeg", nbad = 0)
@test_throws ArgumentError segment_reject(e_seg; ch = "eeg", method = :var, seg_len = 40)
@test_throws ArgumentError segment_reject(e_seg; ch = ["Fp1", "Fp2"], method = :rmse)

@info "Test: channel_reject() values"
e_tmp = deepcopy(e10)
e_tmp.data[2, 100, 3] = 1e4
@test channel_reject(
    e_tmp;
    ch = ["Fp1", "Fp2", "F3"],
    method = :amp,
    amp_t = 9000,
    tc = 0.1,
) == [false, true, false]
@test !any(channel_reject(e_tmp; ch = ["Fp1", "Fp2", "F3"], method = :amp, amp_t = 9000))
e_tmp.data[5, :, :] .= 1.0
@test channel_reject(e_tmp; ch = ["Fp1", "C3"], method = :flat)[2]
channel_reject!(e_tmp; ch = ["Fp1", "Fp2", "F3"], method = :amp, amp_t = 9000, tc = 0.1)
@test e_tmp.header.recording[:bad_channel][1:3] == [false, true, false]
@test_throws ArgumentError channel_reject(e10; ch = "Fp1", method = :rmse)
@test_throws ArgumentError epoch_reject(
    keep_epoch(e10; ep = 1:2);
    ch = "Fp1",
    method = :var,
)
@test_throws ArgumentError channel_reject(e10; ch = "Fp1", method = :x)

@info "Test: epoch_reject() values"
e_tmp = deepcopy(e10)
be = epoch_reject(e_tmp; ch = ["Fp1", "Fp2"], method = :amp, amp_t = 1e6)
@test isempty(be)
e_tmp.data[1, 10, 4] = 2e6
@test epoch_reject(e_tmp; ch = ["Fp1", "Fp2"], method = :amp, amp_t = 1e6) == [4]

@info "Test: epoch_reject(): single artifacts, artifact_table()"
let e = import_set(joinpath(testfiles_path, "eeg", "eeg-test-erplab.set")), ch = labels(e)
    # the same epochs and channels as pop_artmwppth(), pop_artstep() and pop_artdiff() of ERPLAB
    # (windows of 200 ms, steps of 50 ms)
    e.epochs.reject .= false
    kw = (; ch = ch, mw = 0.2, mw_step = 0.05, bad_markers = false)
    function flags(; k...)
        o = deepcopy(e)
        epoch_reject!(o; kw..., k...)
        t = artifact_table(o; by = :channel)
        n(c) = sum(t.rejected[t.channel .== c]; init = 0)
        return findall(o.epochs.reject), n.(["PO7", "Oz", "PO8"])
    end
    ep, n = flags(; method = :mwp2p, p2p_t = 100)
    @test n == [35, 7, 55] && length(ep) == 62 &&
          ep[[1:3; 60:62]] == [60, 74, 76, 209, 235, 237]
    ep, n = flags(; method = :mwp2p, p2p_t = 100, tlim = (0, 0.4))
    @test n == [17, 2, 30] && length(ep) == 34 && ep[[1, 34]] == [76, 202]
    ep, n = flags(; method = :step, step_t = 30)
    @test n == [2, 10, 2] && ep == [60, 76, 80, 136, 138, 149, 168, 208, 209, 210, 225]
    ep, n = flags(; method = :diff, diff_t = 50)
    @test n == [74, 9, 78] && ep[1:4] == [47, 48, 59, 62] && last(ep) == 237
    # artifact flags of ERPLAB
    e = import_set(joinpath(testfiles_path, "eeg", "eeg-test-erplab.set"))
    @test artifact_table(e).rejected == zeros(5)
    e.epochs.reject[(e.epochs.flag .& 0xff) .> 0] .= true
    t = artifact_table(e)
    @test t.condition[end] == "(all)" && t.epochs[end] == 240
    @test Vector(t[end, 3:end]) == [49, 20.4, 49, 5, 47, 2]
    @test names(t)[5:end] == ["flag 1", "flag 2", "flag 3", "flag 4"]
    @test sum(t.rejected[1:(end - 1)]) == t.rejected[end]
end
let e = deepcopy(e_rej), fs = sr(e), t = e.epoch_time, n = epoch_len(e)
    e.epochs = e.epochs[!, ["condition", "source", "reject", "onset"]]
    e.epochs.reject .= false
    c(l) = findfirst(==(l), labels(e))
    # noise of 5 μV without the common signal
    e.data .= 5 .* randn(NA.Random.MersenneTwister(3), size(e.data))
    blink(t0) = exp.(-((t .- t0) ./ 0.06) .^ 2 ./ 2)
    fp1, f7 = c("Fp1"), c("F7")
    e.data[fp1, :, 2] .+= 150 .* blink(1)
    e.data[fp1, :, 4] .-= 150 .* blink(0.5)          # downward
    e.data[fp1, :, 6] .+= 150 .* blink(t[end])       # cut by the end of the epoch
    e.data[fp1, :, 8] .+= 30 .* blink(1)             # small
    e.data[fp1, t .> 1, 10] .+= 100                  # step
    e.data[fp1, :, 12] .+= 200 .* t ./ t[end]        # drift
    e.data[fp1, n ÷ 2, 14] += 120                    # spike
    e.data[f7, :, 2] .+= 40 .* (t .> 0.6)            # step
    rj(m; k...) = epoch_reject(e; ch = "eeg", method = m, k...)
    @test rj(:blink) == [2, 4, 6]
    @test 8 in rj(:blink; blink_t = 20)
    @test rj(:blink; blink_t = 200) == Int64[]
    # peak of the blink in the time window (also a window shorter than a blink)
    @test rj(:blink; tlim = (0.8, 1.2)) == [2] && rj(:blink; tlim = (0.45, 0.55)) == [4]
    @test isempty(rj(:blink; tlim = (1.3, 1.6)))
    @test rj(:step) == [2, 4, 6, 10]
    @test rj(:step; step_t = 90) ⊇ [10] && !(12 in rj(:step; step_t = 25))
    @test rj(:mwp2p) == [2, 4, 6, 10, 14]
    @test rj(:mwp2p; mw = 2, tlim = (0, t[end])) == [2, 4, 6, 10, 12, 14]
    @test rj(:diff) == [10, 14]
    @test rj(:mwp2p; nbad = 2) == Int64[]
    # constant signals
    x = deepcopy(e)
    x.data .= 1.0
    @test isempty(
        epoch_reject(x; ch = "eeg", method = [:mwp2p, :step, :diff, :blink], blink_t = 0),
    )

    # artifacts of the rejected epochs; several calls add up
    o = deepcopy(e)
    o.epochs.condition = repeat(["a", "b"], nepochs(o) ÷ 2)
    epoch_reject!(o; ch = "Fp1", method = :blink)
    epoch_reject!(o; ch = ["Fp1", "F7"], method = [:step, :diff])
    @test o.epochs.artifacts[1] == ""
    @test o.epochs.artifacts[2] ==
          "blink:$(labels(e)[fp1]);step:$(labels(e)[fp1]);step:$(labels(e)[f7])"
    @test o.epochs.artifacts[14] == "diff:Fp1"
    o.epochs.reject[20] = true
    tab = artifact_table(o)
    @test names(tab) ==
          ["condition", "epochs", "rejected", "percent", "step", "diff", "blink", "other"]
    @test tab.condition == ["a", "b", "(all)"] && tab.rejected == [0, 6, 6]
    @test Vector(tab[3, 5:8]) == [4, 2, 3, 1]
    @test tab.percent == [0.0, 40.0, 20.0]
    tab = artifact_table(o; by = :channel)
    @test tab.channel == ["Fp1", "F7"] && tab.rejected == [5, 1] && tab.only == [4, 0]
    @test tab.blink == [3, 0] && tab.step == [4, 1] && tab.diff == [2, 0]
    # epochs that were unmarked: the old artifacts are not used
    o.epochs.reject .= false
    @test artifact_table(o).rejected == [0, 0, 0] &&
          nrow(artifact_table(o; by = :channel)) == 0
    epoch_reject!(o; ch = "Fp1", method = :diff)
    @test o.epochs.artifacts[[2, 10]] == ["", "diff:Fp1"]
    # bad segments: another reason for the rejection
    add_marker!(o; type = "BAD", start = 9 * 2 + 0.5, len = 0.1, value = "x")
    epoch_reject!(o; ch = "Fp1", method = Symbol[])
    @test o.epochs.artifacts[10] == "diff:Fp1;BAD"
    @test only(artifact_table(o; by = :channel).only) == 1
    @test artifact_table(o)[3, "BAD"] == 1
    # the column is kept
    @test delete_epoch(o; ep = 1).epochs.artifacts[9] == "diff:Fp1;BAD"
    a = average_epochs(o; condition = "b")
    @test artifact_table(a).rejected == [0]

    # segments of a continuous signal
    s = deepcopy(e)
    merge_epochs!(s)
    df = segment_reject(s; ch = "Fp1", method = :blink, seg_len = 2)
    @test df.start == [2.0, 6.0, 10.0]
    segment_reject!(s; ch = "Fp1", method = :diff, seg_len = 2)
    @test filter(m -> m.value == "auto", s.markers).start == [18.0, 26.0]

    @test_throws ArgumentError channel_reject(e; ch = "eeg", method = :blink)
    @test_throws ArgumentError rj(:step; mw = 3)
    @test_throws ArgumentError rj(:step; mw_step = 0)
    @test_throws ArgumentError rj(:step; step_t = 0)
    @test_throws ArgumentError rj(:blink; blink_w = 3)
    @test_throws ArgumentError rj(:blink; blink_r = 1.1)
    @test_throws ArgumentError rj(:diff; tlim = (5, 6))
    @test_throws ArgumentError artifact_table(e; by = :x)
end

@info "Test: add_channel(obj, equations)"
# signal of a formula
eq_ = (o, f) -> extract_channel(add_channel(o, "NEW" => f; unit = ""); ch = "NEW")
v = eq_(e10, "Fp1 - Fp2")
@test size(v) == (1, 2560, 10)
@test v[1, :, :] == e10.data[1, :, :] .- e10.data[2, :, :]
# the formula is element-wise: mean() of a single sample is the sample itself
v = eq_(e10, "mean(Fp1) + 0 * Cz")
@test v[1, :, :] ≈ e10.data[1, :, :]
v = eq_(e10, "2 * F3")
@test v[1, :, :] == 2 .* e10.data[3, :, :]
v = eq_(e10, "Cz - (C3 + C4 + Fz + Pz) / 4")
@test v[1, :, 3] ≈
      e10.data[get_channel(e10; ch = "Cz")[1], :, 3] .-
      sum(e10.data[get_channel(e10; ch = ["C3", "C4", "Fz", "Pz"]), :, 3]; dims = 1)[:] ./ 4
# many short epochs in parallel: every epoch is calculated from its own samples
eq_e = keep_channel(epoch(eeg; ep_len = 0.5); ch = ["Fp1", "Fp2"])
eq_ref = eq_e.data[1, :, :] .- eq_e.data[2, :, :]
@test all(_ -> eq_(eq_e, "Fp1 - Fp2")[1, :, :] == eq_ref, 1:20)
# the longest label is used
e_l = edit(e10, :channels; ch = "Cz", name = "Fp1-Fp2")
@test eq_(e_l, "Fp1-Fp2")[1, :, :] == extract_channel(e_l; ch = "Fp1-Fp2")[1, :, :]
@test eq_(e_l, "Fp1 - Fp2") == eq_(e10, "Fp1 - Fp2")
# channels of the header
rec_ = (o, ch, k) -> o.header.recording[k][get_channel(o; ch = ch)[1]]
e_q = deepcopy(e10)
i_q = get_channel(e_q; ch = ["Fp1", "Fp2"])
e_q.header.recording[:lowpass][i_q] = [40.0, 30.0]
e_q.header.recording[:highpass][i_q] = [0.1, 0.5]
e_q.header.recording[:notch][i_q[1]] = [50.0]
edit!(e_q, :channels; ch = "Fp2", bad = true)
# several equations; the second one uses the channel of the first one
e_v = add_channel(e_q, ["D1" => "Fp1 - Fp2", "D2" => "D1 * 2 + F3", "D3" => "abs(F3)"])
@test labels(e_v) == vcat(labels(e_q), ["D1", "D2", "D3"])
@test e_v.data[1:nchannels(e_q), :, :] == e_q.data
d_v = extract_channel(e_v; ch = "D1")
@test d_v == eq_(e_q, "Fp1 - Fp2")
@test extract_channel(e_v; ch = "D2") ≈ 2 .* d_v .+ extract_channel(e_q; ch = "F3")
# header of the new channels: from the channels of the formula
@test channel_type(e_v; ch = "D1") == "eeg" && rec_(e_v, "D1", :unit) == "μV"
@test rec_(e_v, "D1", :lowpass) == 30.0 && rec_(e_v, "D1", :highpass) == 0.5
@test rec_(e_v, "D1", :notch) == [50.0]
@test [rec_(e_v, c, :bad_channel) for c in ["D1", "D2", "D3"]] == [true, true, false]
@test length(e_v.history) == length(e_q.history) + 1
@test e_v.history[end] ==
      "add_channel(obj, [\"D1\" => \"Fp1 - Fp2\", \"D2\" => \"D1 * 2 + F3\", " *
      "\"D3\" => \"abs(F3)\"])"
# the call stored in the history gives the same channels
e_h = Core.eval(@__MODULE__, :(obj -> $(Meta.parse(e_v.history[end]))))
@test Base.invokelatest(e_h, e_q).data == e_v.data
# one equation, type, unit and position
add_channel!(e_q, "X" => "Fp1 - Fp2"; type = "EOG", unit = "mV", pos = 2)
@test labels(e_q)[1:3] == ["Fp1", "X", "Fp2"]
@test channel_type(e_q; ch = "X") == "eog" && rec_(e_q, "X", :unit) == "mV"
@test rec_(e_q, "X", :bad_channel) && rec_(e_q, "X", :lowpass) == 30.0
@test rec_(e_q, "Fp2", :lowpass) == 30.0 && rec_(e_q, "Fp1", :lowpass) == 40.0
@test e_q.history[end] ==
      "add_channel(obj, [\"X\" => \"Fp1 - Fp2\"]; type=\"EOG\", unit=\"mV\", pos=2)"
# one type and unit per equation; the unit is not that of the channels
e_v = add_channel(
    e10, ["P" => "Fp1^2", "R" => "Fp1 / Fp2", "S" => "sqrt(Fp1^2 + Fp2^2)"];
    type = ["other", "eeg", "eog"],
)
@test [rec_(e_v, c, :unit) for c in ["P", "R", "S"]] == ["", "", "μV"]
@test [channel_type(e_v; ch = c) for c in ["P", "R", "S"]] == ["other", "eeg", "eog"]
# channels of different types and units: must be given; reference channels are not counted
e_t = edit(e10, :channels; ch = "F3", type = "eog")
edit!(e_t, :channels; ch = "F4", type = "ref")
edit!(e_t, :channels; ch = "C3", unit = "mV")
@test_throws "of different types (eeg, eog)" add_channel(e_t, "A" => "Fp1 - F3")
@test channel_type(add_channel(e_t, "A" => "Fp1 - F3"; type = "eog"); ch = "A") == "eog"
@test channel_type(add_channel(e_t, "A" => "Fp1 - F4"); ch = "A") == "eeg"
@test channel_type(add_channel(e_t, "A" => "2 * F4"); ch = "A") == "ref"
@test_throws "different units" add_channel(e_t, "A" => "Fp1 - C3")
@test rec_(add_channel(e_t, "A" => "Fp1 - 1000 * C3"; unit = "μV"), "A", :unit) == "μV"
# the object is not changed if one of the equations is not valid
e_t = deepcopy(e10)
for (eq, kw) in (
    (["A" => "Fp1", "Fp2" => "F3"], (;)), (["A" => "Fp1", "A" => "F3"], (;)),
    ("" => "Fp1", (;)), (Pair{String, String}[], (;)), ("A" => "1 + 1", (;)),
    (["A" => "Fp1", "B" => "Fp1 - Xyz"], (;)), (["A" => "B", "B" => "Fp1"], (;)),
    ("A" => "Fp1 +* Fp2", (;)), ("A" => "Fp1", (; type = "none")),
    ("A" => "Fp1", (; type = ["eeg", "eeg"])), ("A" => "Fp1", (; pos = 100)),
)
    @test_throws ArgumentError add_channel!(e_t, eq; kw...)
end
@test e_t.data == e10.data && labels(e_t) == labels(e10) && e_t.history == e10.history

@info "Test: markers"
mrk = DataFrame(
    :type => ["a", "b"],
    :start => [1.0, 12.5],
    :length => [0.0, 0.5],
    :value => ["x", "y"],
    :channel => [0, 0],
)
e_tmp = add_marker(eeg, mrk; replace = true)
# channel numbers are converted to labels (0: all channels = empty vector)
@test e_tmp.markers[!, 1:4] == mrk[!, 1:4]
@test e_tmp.markers[!, :channel] == [String[], String[]]
@test isempty(eeg.markers)
add_marker!(e_tmp, mrk[1:1, :]; replace = true)
@test nrow(e_tmp.markers) == 1
@test_throws ArgumentError add_marker(eeg, DataFrame(:a => [1]); replace = true)
@test NA._check_marker_cols(mrk) === nothing
@test_throws ArgumentError NA._check_marker_cols(mrk[!, 1:3])
e_tmp = add_marker(eeg, mrk; replace = true)
out = mktemp() do path, io
    redirect_stdout(io) do
        return info(e_tmp, :markers; full = true)
    end
    flush(io)
    return read(path, String)
end
@test occursin(" x ", out) && occursin("12.5", out)
e_tmp = add_marker(e_tmp; type = "c", start = 5.0, value = "z")
# markers are kept sorted by start
@test e_tmp.markers[!, :value] == ["x", "z", "y"]
@test_throws ArgumentError add_marker(e_tmp; type = "c", start = -1.0, value = "z")
@test_throws ArgumentError add_marker(e_tmp; type = "c", start = 1e6, value = "z")
e_tmp2 = delete_marker(e_tmp; n = 2)
@test e_tmp2.markers[!, :value] == ["x", "y"]
@test_throws ArgumentError delete_marker(e_tmp; n = 9)
e_tmp2 = edit(e_tmp, :markers; n = 1, start = 20.0, new_value = "x2")
@test e_tmp2.markers[!, :value] == ["z", "y", "x2"]
# bulk editing: e_tmp markers x (a, 1.0 s), z (c, 5.0 s), y (b, 12.5 s)
# merging values, renaming by dictionary, by type or regex
@test edit(e_tmp, :markers; value = ["x", "y"], new_value = "t").markers[!, :value] ==
      ["t", "z", "t"]
@test edit(e_tmp, :markers; new_value = Dict("x" => "1", "z" => "2")).markers[!, :value] ==
      ["1", "2", "y"]
@test edit(e_tmp, :markers; type = "c", new_value = "c1").markers[!, :value] ==
      ["x", "c1", "y"]
@test edit(e_tmp, :markers; value = r"^[xy]$", new_type = "stim").markers[!, :type] ==
      ["stim", "c", "stim"]
e_tmp2 = edit(e_tmp, :markers; type = ["a", "b"], len = 0.25, ch = "Fp1")
@test e_tmp2.markers[!, :length] == [0.25, 0.0, 0.25]
@test e_tmp2.markers[!, :channel] == [["Fp1"], String[], ["Fp1"]]
# shifting all markers or selected ones; markers leaving the signal are deleted
@test edit(e_tmp, :markers; shift = 0.5).markers[!, :start] == [1.5, 5.5, 13.0]
@test edit(e_tmp, :markers; value = "z", shift = 10).markers[!, :value] == ["x", "y", "z"]
@test edit(e_tmp, :markers; shift = -2).markers[!, :value] == ["z", "y"]
e_tmp2 = edit(e_tmp, :markers; n = 3, shift = e_tmp.time_pts[end] - 12.6)
@test e_tmp2.markers[3, :length] ≈ 0.1
@test e_tmp2.history[end] ==
      "edit(obj, :markers; n=3, shift=$(e_tmp.time_pts[end] - 12.6))"
# per-value delays: values not in the dictionary are not shifted; looked up before renaming
@test edit(e_tmp, :markers; shift = Dict("x" => 0.5, "y" => -0.5)).markers[!, :start] ==
      [1.5, 5.0, 12.0]
e_tmp2 = edit(e_tmp, :markers; new_value = Dict("x" => "t"), shift = Dict("x" => 4.5))
@test e_tmp2.markers[!, :value] == ["z", "t", "y"]
@test e_tmp2.markers[!, :start] == [5.0, 5.5, 12.5]
e_tmp2 = edit(e_tmp, :markers; type = "a", shift = Dict("x" => 1, "z" => 1))
@test e_tmp2.markers[!, :start] == [2.0, 5.0, 12.5]
@test edit(e_tmp, :markers; shift = Dict("x" => -2)).markers[!, :value] == ["z", "y"]
@test edit(e_tmp, :markers; shift = Dict("q" => 1)).markers == e_tmp.markers
@test_throws ArgumentError edit(e_tmp, :markers; shift = Dict{String, Float64}())
@test_throws ArgumentError edit(e_tmp, :markers; shift = Dict("x" => Inf))
@test_throws ArgumentError edit(e_tmp, :markers; shift = Dict("x" => "a"))
# no match: unchanged
@test edit(e_tmp, :markers; value = "q", new_value = "w").markers == e_tmp.markers
@test_throws ArgumentError edit(e_tmp, :markers; n = 1)
@test_throws ArgumentError edit(e_tmp, :markers; type = "a", start = 1, shift = 1)
@test_throws ArgumentError edit(e_tmp, :markers; start = 2.0)
@test_throws ArgumentError edit(e_tmp, :markers; n = 1, value = "x", new_value = "q")
@test_throws ArgumentError edit(e_tmp, :markers; n = 9, new_value = "q")
@test_throws ArgumentError edit(e_tmp, :markers; n = 1, len = 1e6)
@test_throws ArgumentError edit(e_tmp, :markers; n = 1, ch = "XX")
# deleting by numbers, value, type or regex
@test delete_marker(e_tmp; n = [1, 3]).markers[!, :value] == ["z"]
@test delete_marker(e_tmp; n = 1:2).markers[!, :value] == ["y"]
@test delete_marker(e_tmp; value = ["x", "z"]).markers[!, :value] == ["y"]
@test delete_marker(e_tmp; value = r"[yz]").markers[!, :value] == ["x"]
@test delete_marker(e_tmp; type = "c").markers[!, :value] == ["x", "y"]
@test delete_marker(e_tmp; value = "x", type = "b").markers == e_tmp.markers
@test delete_marker(e_tmp; type = r"^[ab]$").history[end] ==
      "delete_marker(obj; n=nothing, value=nothing, type=r\"^[ab]\$\")"
@test_throws ArgumentError delete_marker(e_tmp)
@test_throws ArgumentError delete_marker(e_tmp; n = 1, type = "a")
# marker channels: labels (empty vector = all channels)
@test e_tmp.markers[!, :channel] == [String[], String[], String[]]
e_tmp2 = add_marker(e_tmp; type = "BAD", start = 0.5, len = 1.0, value = "", ch = "Fp1")
@test e_tmp2.markers[1, :channel] == ["Fp1"]
e_tmp2 =
    add_marker(e_tmp; type = "BAD", start = 0.5, len = 1.0, value = "", ch = ["Fp1", "F7"])
@test e_tmp2.markers[1, :channel] == ["Fp1", "F7"]
@test_throws ArgumentError add_marker(
    e_tmp;
    type = "c",
    start = 2.0,
    value = "z",
    ch = "XX",
)
e_tmp3 = edit(e_tmp2, :markers; n = 1, ch = "O1")
@test e_tmp3.markers[1, :channel] == ["O1"]
out = mktemp() do path, io
    redirect_stdout(io) do
        return info(e_tmp2, :markers; full = true)
    end
    flush(io)
    return read(path, String)
end
@test occursin("Fp1;F7", out) && occursin("all", out)
# deleting channels: removed from the markers; a marker of deleted channels only is removed
e_tmp3 = add_marker(e_tmp2; type = "BAD", start = 3.0, len = 1.0, value = "", ch = "F7")
e_del = delete_channel(e_tmp3; ch = "F7")
@test nrow(e_del.markers) == nrow(e_tmp3.markers) - 1
@test e_del.markers[1, :channel] == ["Fp1"]
@test count(isempty, e_del.markers[!, :channel]) == 3
# markers follow renamed channels; rows do not share their vectors
e_ren = edit(e_tmp3, :channels; ch = "Fp1", name = "FP1")
@test e_ren.markers[1, :channel] == ["FP1", "F7"]
@test e_tmp3.markers[1, :channel] == ["Fp1", "F7"]
e_ren = edit(e_tmp3, :channels; clabels = uppercase.(labels(e_tmp3)))
@test e_ren.markers[1, :channel] == ["FP1", "F7"]
# referencing does not change the labels
e_ref = reference(e_tmp3; method = :avg)
@test e_ref.markers[1, :channel] == ["Fp1", "F7"]
# montage: markers move to the montage channels using the channel
e_mon = reference(
    e_tmp3;
    method = :custom,
    ref_list = ["Fp1-F7", "F7-T3", "O1-O2"],
    ref_name = "bip",
)
@test e_mon.markers[1, :channel] == ["Fp1-F7", "F7-T3"]
@test e_mon.markers[3, :channel] == ["Fp1-F7", "F7-T3"]
@test count(isempty, e_mon.markers[!, :channel]) == 3
e_mon = reference(e_tmp3; method = :custom, ref_list = ["O1-O2"], ref_name = "bip")
@test nrow(e_mon.markers) == 3
# add_marker(): labels separated by ";" (as written by export_markers()) and channel numbers
mrk2 = DataFrame(:type => ["a", "b", "c"], :start => [1.0, 2.0, 3.0], :length => zeros(3),
    :value => ["x", "y", "z"], :channel => ["", "Fp1;F7", "O1"])
@test add_marker(eeg, mrk2; replace = true).markers[!, :channel] ==
      [String[], ["Fp1", "F7"], ["O1"]]
mrk2[!, :channel] = [0, 1, 2]
@test add_marker(eeg, mrk2; replace = true).markers[!, :channel] ==
      [String[], [labels(eeg)[1]], [labels(eeg)[2]]]
mrk2[!, :channel] = [0, 1, 999]
@test_throws ArgumentError add_marker(eeg, mrk2; replace = true)
# merging: markers added to the existing ones, sorted by time, without duplicates
mrg_a = DataFrame(:type => ["stim", "stim", "BAD"], :start => [1.0, 5.0, 8.0],
    :length => [0.0, 0.0, 1.0], :value => ["x", "y", "auto"],
    :channel => ["", "Fp1;F7", ""])
mrg_b = DataFrame(
    :type => ["stim", "stim", "stim", "stim", "response", "BAD", "stim"],
    # 1st: duplicate (0.25 of a sample later); 2nd: the same marker, channels in another order
    :start => [1.0 + 0.25 / 256, 5.0, 1.0, 1.0 + 1 / 256, 1.0, 8.0, 0.5],
    :length => [0.0, 0.0, 0.0, 0.0, 0.0, 5.0, 0.0],
    :value => ["x", "y", "z", "x", "x", "auto", "x"],
    :channel => ["", "F7;Fp1", "", "", "", "", ""],
    :rt => [0.3, missing, 0.4, missing, missing, missing, missing],
)
mrg_e = add_marker(eeg, mrg_a; replace = true)
mrg_m = add_marker(mrg_e, mrg_b).markers
@test nrow(mrg_m) == 8
@test issorted(mrg_m.start)
@test mrg_m.start ≈ [0.5, 1.0, 1.0, 1.0, 1.0 + 1 / 256, 5.0, 8.0, 8.0]
@test count(==("BAD"), mrg_m.type) == 2
# the existing marker is kept, with the extra column of its duplicate
mrg_i = (mrg_m.start .== 1.0) .& (mrg_m.value .== "x") .& (mrg_m.type .== "stim")
@test only(mrg_m[mrg_i, :rt]) == 0.3
@test only(mrg_m[mrg_m.value .== "y", :channel]) == mrg_e.markers[2, :channel]
@test nrow(add_marker(mrg_e, mrg_b; dedup = false).markers) == 10
@test nrow(add_marker(mrg_e, mrg_b; tol = 0).markers) == 9
@test nrow(add_marker(mrg_e, mrg_b; tol = 1 / 256).markers) == 7
# merging the same table again changes nothing; the input object is not changed
mrg_2 = add_marker(mrg_e, mrg_b)
@test isequal(add_marker(mrg_2, mrg_b).markers, mrg_2.markers)
@test nrow(mrg_e.markers) == 3 && names(mrg_e.markers) == NA._MARKER_FIXED
@test nrow(add_marker(eeg, mrg_b).markers) == 7
@test nrow(add_marker(mrg_e, mrg_b[1:0, :]).markers) == 3
# default: the table is replaced, without other changes; duplicates removed on request
@test nrow(add_marker(mrg_e, mrg_b; replace = true).markers) == 7
mrg_c = vcat(mrg_a, mrg_a)
@test nrow(add_marker(eeg, mrg_c; replace = true).markers) == 6
@test add_marker(eeg, mrg_c; replace = true, dedup = true).markers == mrg_e.markers
add_marker!(mrg_e, mrg_b)
@test isequal(mrg_e.markers, mrg_2.markers)
@test occursin("replace=false", mrg_e.history[end])
@test_throws ArgumentError add_marker(eeg, mrg_b; tol = -1)
# object without a sampling rate: the table can be replaced
mrg_0 = deepcopy(eeg)
mrg_0.header.recording[:sampling_rate] = 0
@test nrow(add_marker(mrg_0, mrg_a; replace = true).markers) == 3
# an error does not change the object
mrg_b[!, :channel] = fill("no such channel", 7)
@test_throws ArgumentError add_marker!(mrg_e, mrg_b)
@test isequal(mrg_e.markers, mrg_2.markers)
# export_markers() → CSV → add_markers() round trip
f_tmp = tempname() * ".csv"
export_markers(e_tmp3; file_name = f_tmp)
m_csv = NA.CSV.read(
    f_tmp,
    DataFrame;
    types = Dict(:type => String, :value => String, :channel => String),
)
@test add_marker(eeg, m_csv; replace = true).markers[!, :channel] ==
      e_tmp3.markers[!, :channel]
# import_markers(): exact round trip (also extra columns)
e_rt = deepcopy(e_tmp3)
e_rt.markers[!, :rt] = [missing, 0.5, missing, 0.25, missing]
export_markers(e_rt; file_name = f_tmp, overwrite = true)
m_imp = import_markers(f_tmp)
@test isequal(m_imp, e_rt.markers)
@test isequal(add_marker(eeg, m_imp; replace = true).markers, e_rt.markers)
rm(f_tmp)
# BIDS events.tsv: onset/duration in seconds, the other columns are kept
f_tsv = tempname() * "_events.tsv"
write(
    f_tsv,
    "onset\tduration\ttrial_type\tvalue\tresponse_time\n" *
    "12.5\t0\tface\t71\t0.512\n2.0\tn/a\tresponse\t1\tn/a\n",
)
m_bids = import_markers(f_tsv)
@test m_bids[!, :start] == [2.0, 12.5] && m_bids[!, :length] == [0.0, 0.0]
@test m_bids[!, :type] == ["response", "stim"]
@test m_bids[!, :value] == ["1", "face"]
@test m_bids[!, :bids_value] == ["1", "71"] &&
      isequal(m_bids[!, :response_time], [missing, 0.512])
@test nrow(add_marker(eeg, m_bids; replace = true).markers) == 2
# events with sample numbers only (0-based) need the sampling rate
# codes keep their leading zeros
write(f_tsv, "onset\tvalue\n1.0\t001\n")
@test import_markers(f_tsv)[!, :value] == ["001"]
write(f_tsv, "sample\tvalue\n256\tA\n")
@test_throws ArgumentError import_markers(f_tsv)
@test import_markers(f_tsv; fs = 256)[!, :start] == [1.0]
rm(f_tsv)
# CSV of NeuroAnalyzer before v0.26.12: id instead of type, channel numbers
f_old = tempname() * ".csv"
write(f_old, "id,start,length,value,channel\nmrk,1.0,0.0,s1,0\nNA,2.0,0.0,DELETED,2\n")
m_old = import_markers(f_old)
@test m_old[!, :type] == ["stim", "boundary"]
@test add_marker(eeg, m_old; replace = true).markers[!, :channel] ==
      [String[], [labels(eeg)[2]]]
write(f_old, "a,b\n1,2\n")
@test_throws ArgumentError import_markers(f_old)
rm(f_old)
@test_throws ArgumentError import_markers("no_such_file.csv")
# objects saved with channel numbers are converted on loading
e_old = deepcopy(e_tmp)
e_old.markers[!, :channel] = [0, 2, 0]
NA._markers_upgrade!(e_old)
@test e_old.markers[!, :channel] == [String[], [labels(eeg)[2]], String[]]
# marker types: names used by formats and programs → standard types
@test NA._marker_type("Stimulus") == "stim"
@test NA._marker_type("Response") == "response"
@test NA._marker_type("Comment") == "annotation"
@test NA._marker_type("New Segment") == "boundary"
@test NA._marker_type("BAD boundary") == "boundary"
@test NA._marker_type("BAD_ACQ_SKIP") == "BAD"
@test NA._marker_type("Badania") == "other"
@test NA._marker_type("SyncStatus"; default = "stim") == "stim"
@test NA._gdf_marker_type(0x0101) == "BAD"
@test NA._gdf_marker_type(0x7ffe) == "boundary"
@test NA._gdf_marker_type(0x0301) == "stim"
@test NA._gdf_marker_type(0x8301) == "stim"
@test NA._gdf_marker_type(0x0410) == "annotation"
# objects and tables with the `id` column (before v0.26.12) are converted
e_old = deepcopy(e_tmp)
DataFrames.rename!(e_old.markers, :type => :id)
e_old.markers[!, :id] = ["NA", "mrk", "3"]
e_old.markers[1, :value] = "DELETED"
e_old.markers[!, :channel] = [0, 0, 0]
NA._markers_upgrade!(e_old)
@test names(e_old.markers) == ["type", "start", "length", "value", "channel"]
@test e_old.markers[!, :type] == ["boundary", "stim", "stim"]
mrk_old = DataFrame(:id => ["Stimulus", "x"], :start => [1.0, 2.0], :length => zeros(2),
    :value => ["S  1", "y"], :channel => [0, 0])
@test add_marker(eeg, mrk_old; replace = true).markers[!, :type] == ["stim", "other"]
# trim(): the cut is marked by a boundary marker
@test NA.trim(e_tmp; seg = (4, 6)).markers[!, :type] == ["a", "boundary", "b"]
# epoch(): markers can be selected by type
e_ep = add_marker(eeg; type = "stim", start = 10.0, value = "A")
e_ep = add_marker(e_ep; type = "stim", start = 30.0, value = "A")
e_ep = add_marker(e_ep; type = "annotation", start = 50.0, value = "A")
@test nepochs(epoch(e_ep; marker_value = "A", ep_len = 2)) == 3
@test nepochs(epoch(e_ep; marker_value = "A", marker_type = "stim", ep_len = 2)) == 2
@test_throws ArgumentError epoch(
    e_ep;
    marker_value = "A",
    marker_type = "response",
    ep_len = 2,
)
# epoching by several markers at once: condition labels in the epoch metadata
e_mc = add_marker(eeg; type = "stim", start = 10.0, value = "s70")
add_marker!(e_mc; type = "stim", start = 20.0, value = "s71")
add_marker!(e_mc; type = "stim", start = 30.0, value = "s130")
add_marker!(e_mc; type = "stim", start = 40.0, value = "s71")
e_mc.markers[!, :trial_type] = ["face", "face", "house", "face"]
ep_mc = epoch(e_mc; marker_value = ["s70", "s71"], offset = 0.5, ep_len = 2)
@test nepochs(ep_mc) == 3 && ep_mc.epochs.condition == ["s70", "s71", "s71"]
@test ep_mc.epochs.onset ≈ [9.5, 19.5, 39.5]
cond_map = Dict("s70" => "face", "s71" => "face", "s130" => "house")
ep_mc = epoch(e_mc; marker_value = r"^s", offset = 0.5, ep_len = 2, condition = cond_map)
@test ep_mc.epochs.condition == ["face", "face", "house", "face"]
@test epoch_conditions(ep_mc) == ["face", "house"]
@test get_epochs(ep_mc; condition = "face") == [1, 2, 4]
@test get_epochs(ep_mc; condition = r"ou") == [3]
@test get_epochs(ep_mc; condition = ["house", "car"]) == [3]
@test get_epochs(ep_mc) == 1:4
# condition from a marker column (e.g. trial_type of BIDS events)
@test epoch(e_mc; marker_value = r"^s", offset = 0.5, ep_len = 2,
    condition = "trial_type").epochs.condition == ep_mc.epochs.condition
@test_throws ArgumentError epoch(e_mc; marker_value = r"^s", ep_len = 2, condition = "xx")
@test_throws ArgumentError epoch(e_mc; marker_value = String[], ep_len = 2)
@test_throws ArgumentError epoch(e_mc; marker_value = ["s1", "s2"], ep_len = 2)
@test isempty(epoch_conditions(epoch(eeg; ep_len = 10)))
# rejected epochs are excluded by get_epochs() and average_epochs()
ep_mc.epochs.reject[2] = true
@test get_epochs(ep_mc; condition = "face") == [1, 4]
@test get_epochs(ep_mc; condition = "face", rejected = true) == [1, 2, 4]
a_mc = average_epochs(ep_mc; condition = "face")
@test nepochs(a_mc) == 3 && a_mc.epochs.condition == ["face", "face", "face"]
@test a_mc.data[:, :, 1] ≈ (a_mc.data[:, :, 2] .+ a_mc.data[:, :, 3]) ./ 2
@test nepochs(average_epochs(ep_mc)) == 4
@test nepochs(average_epochs(ep_mc; rejected = true)) == 5
@test_throws ArgumentError average_epochs(ep_mc; condition = "car")
# statistics: conditions compared within one object (paired tests need equal numbers of epochs)
md = mdiff(ep_mc, ep_mc; ch1 = "Fp1", ch2 = "Fp1",
    ep1 = get_epochs(ep_mc; condition = "face")[1:1],
    ep2 = get_epochs(ep_mc; condition = "house"), n = 10)
@test all(0 .<= md.p .<= 1)
# extra marker columns are kept by all marker functions (missing in markers added by NeuroAnalyzer)
mrk_x = DataFrame(:type => ["stim", "stim"], :start => [10.0, 30.0], :length => zeros(2),
    :value => ["A", "B"], :channel => [String[], String[]],
    :trial_type => ["face", "house"], :response_time => [0.512, 0.634])
e_x = add_marker(eeg, mrk_x; replace = true)
@test names(e_x.markers)[6:7] == ["trial_type", "response_time"]
add_marker!(e_x; type = "BAD", start = 20.0, len = 1.0, value = "", ch = "Fp1")
@test nrow(e_x.markers) == 3 && ismissing(e_x.markers[2, :trial_type])
@test e_x.markers[[1, 3], :response_time] == [0.512, 0.634]
e_x2 = edit(e_x, :markers; n = 1, start = 11.0, new_value = "A2")
@test e_x2.markers[1, :trial_type] == "face"
@test delete_marker(e_x; n = 2).markers[!, :trial_type] == ["face", "house"]
e_x2 = NA.trim(e_x; seg = (15, 16))
@test "boundary" in e_x2.markers[!, :type] && "response_time" in names(e_x2.markers)
@test count(ismissing, e_x2.markers[!, :trial_type]) == 2
@test nrow(delete_channel(e_x; ch = "Fp1").markers) == 2
@test "trial_type" in names(edit(e_x, :channels; ch = "Fp1", name = "FP1").markers)
@test epoch(e_x; marker_value = "B", offset = 1, ep_len = 2).markers[1, :response_time] ==
      0.634
e_j = join_epochs(e_x, eeg)
@test "trial_type" in names(e_j.markers) && nrow(e_j.markers) == 4
@test count(==("boundary"), e_j.markers[!, :type]) == 1
out = mktemp() do path, io
    redirect_stdout(io) do
        return info(e_x, :markers; full = true)
    end
    flush(io)
    return read(path, String)
end
@test occursin("trial_type", out) && occursin("face", out) && occursin("0.634", out)
@test_throws ArgumentError add_marker(
    eeg,
    mrk_x[!, [:start, :type, :length, :value, :channel]];
    replace = true,
)
# channel → markers: rising and falling edges of a pulse channel
e_tmp = deepcopy(eeg)
e_tmp.data[24, :, 1] .= 0.0
e_tmp.data[24, 257:512, 1] .= 1.0
e_tmp.data[24, 2561:2600, 1] .= 1.0
e_tmp = channel2marker(e_tmp; ch = labels(eeg)[24], value = "pulse")
@test e_tmp.markers[!, :start] ≈ [1.0, 10.0]
@test e_tmp.markers[!, :length] ≈ [1.0, 40 / 256]
@test e_tmp.markers[!, :value] == ["pulse", "pulse"]
@test_throws ArgumentError channel2marker(e_tmp; ch = labels(eeg)[24], v = 7)
# trigger channel with several event codes: an event may end by a change to another code
e_tmp.data[24, :, 1] .= 0.0
e_tmp.data[24, 257:300, 1] .= 1.0
e_tmp.data[24, 301:350, 1] .= 32.0
e_tmp.data[24, 1025:1100, 1] .= 1.0
e_tmp.markers = e_tmp.markers[1:0, :]
e_tmp2 = channel2marker(e_tmp; ch = labels(eeg)[24], v = 1, value = "code 1")
@test e_tmp2.markers[!, :start] ≈ [1.0, 4.0]
@test e_tmp2.markers[!, :length] ≈ [44 / 256, 76 / 256]
e_tmp2 = channel2marker(e_tmp; ch = labels(eeg)[24], v = 32, value = "code 32")
@test e_tmp2.markers[!, :start] ≈ [300 / 256]
# all codes at once: the values are the amplitudes
e_tmp2 = channel2marker(e_tmp; ch = labels(eeg)[24])
@test e_tmp2.markers[!, :value] == ["1", "32", "1"]
@test e_tmp2.markers[!, :start] ≈ [1.0, 300 / 256, 4.0]
@test e_tmp2.markers[!, :length] ≈ [44 / 256, 50 / 256, 76 / 256]
@test isempty(e_tmp.markers)
e_tmp2 = channel2marker(e_tmp; ch = labels(eeg)[24], v = [1, 32], value = "pulse")
@test e_tmp2.markers[!, :value] == fill("pulse", 3)
@test_throws ArgumentError channel2marker(e_tmp; ch = labels(eeg)[24], v = [1, 7])
# resting level other than 0; amplitudes that are not whole numbers; errors of the scaling;
# an event at the end of the signal
e_tmp.data[24, :, 1] .= 255.0
e_tmp.data[24, 257:300, 1] .= 0.5
e_tmp.data[24, 1025:1100, 1] .= 31.99998
e_tmp.data[24, (end - 9):end, 1] .= 4.0
e_tmp2 = channel2marker(e_tmp; ch = labels(eeg)[24])
@test e_tmp2.markers[!, :value] == ["0.5", "32", "4"]
@test e_tmp2.markers[end, :length] ≈ 10 / 256
# 0 is an event if the resting level is given
e_tmp.data[24, 257:300, 1] .= 0.0
e_tmp2 = channel2marker(e_tmp; ch = labels(eeg)[24], rest = 255)
@test e_tmp2.markers[!, :value] == ["0", "32", "4"]
# not an event channel, no events
@test_throws ArgumentError channel2marker(e_tmp; ch = labels(eeg)[1])
e_tmp.data[24, :, 1] .= 0.0
@test_throws ArgumentError channel2marker(e_tmp; ch = labels(eeg)[24])
# bit mask: code 5 in the lower byte, a response button (bit 9) pressed during the event
ch_c2m = labels(eeg)[24]
e_tmp.data[24, 257:356, 1] .= 5.0
e_tmp.data[24, 301:400, 1] .+= 256.0
@test channel2marker(e_tmp; ch = ch_c2m).markers[!, :value] == ["5", "261", "256"]
e_tmp2 = channel2marker(e_tmp; ch = ch_c2m, mask = 0x00ff)
@test e_tmp2.markers[!, :value] == ["5"]
@test e_tmp2.markers[!, :start] ≈ [1.0]
@test e_tmp2.markers[!, :length] ≈ [100 / 256]
e_tmp2 = channel2marker(e_tmp; ch = ch_c2m, mask = 0x0100, v = 256, value = "button")
@test e_tmp2.markers[!, :value] == ["button"]
@test e_tmp2.markers[!, :start] ≈ [300 / 256]
@test e_tmp2.markers[!, :length] ≈ [100 / 256]
# 16-bit codes read as signed numbers: -32763 = 0x8005
e_tmp.data[24, :, 1] .= -32768.0
e_tmp.data[24, 257:356, 1] .= -32763.0
@test channel2marker(e_tmp; ch = ch_c2m, mask = 0x00ff).markers[!, :value] == ["5"]
@test_throws ArgumentError channel2marker(e_tmp; ch = ch_c2m, mask = 0)
@test_throws ArgumentError channel2marker(e_tmp; ch = ch_c2m, mask = 0x00ff, v = 7)
@test_throws ArgumentError channel2marker(e_tmp; ch = ch_c2m, mask = 0x0100)
e_tmp.data[24, 1, 1] = 0.5
@test_throws ArgumentError channel2marker(e_tmp; ch = ch_c2m, mask = 0x00ff)
# threshold: noisy photodiode with a resting level of 20, pulses in both directions, a spike
n_c2m = size(e_tmp.data, 2)
pd_c2m = 20 .+ 0.1 .* randn(NA.Random.Xoshiro(1), n_c2m)
pd_c2m[257:512] .+= 5
pd_c2m[1025:1152] .-= 5
pd_c2m[2000] += 5
e_tmp.data[24, :, 1] = pd_c2m
@test_throws ArgumentError channel2marker(e_tmp; ch = ch_c2m)
e_tmp2 = channel2marker(e_tmp; ch = ch_c2m, thr = 2.5)
@test e_tmp2.markers[!, :start] ≈ [256, 1024, 1999] ./ 256
@test e_tmp2.markers[!, :length] ≈ [256, 128, 1] ./ 256
@test e_tmp2.markers[!, :value] == fill(ch_c2m, 3)
e_tmp2 = channel2marker(e_tmp; ch = ch_c2m, thr = 2.5, min_len = 0.01, value = "flash")
@test e_tmp2.markers[!, :start] ≈ [1.0, 4.0]
@test e_tmp2.markers[!, :value] == ["flash", "flash"]
@test occursin("thr=2.5", e_tmp2.history[end])
e_tmp2 = channel2marker(e_tmp; ch = ch_c2m, thr = 2.5, polarity = :pos)
@test e_tmp2.markers[!, :start] ≈ [256, 1999] ./ 256
e_tmp2 = channel2marker(e_tmp; ch = ch_c2m, thr = 2.5, polarity = :neg)
@test e_tmp2.markers[!, :start] ≈ [4.0]
# the resting level is given: the pulse downwards is the only event
e_tmp2 = channel2marker(e_tmp; ch = ch_c2m, thr = 7.5, rest = 25, polarity = :neg)
@test e_tmp2.markers[!, :start] ≈ [4.0]
# tone bursts (32 Hz, 8 samples per cycle): many crossings, one event per burst
e_tmp.data[24, :, 1] .= 0.0
for i in (257, 1025)
    e_tmp.data[24, i:(i + 127), 1] = sin.(2π .* (0.5:127.5) ./ 8)
end
@test nrow(channel2marker(e_tmp; ch = ch_c2m, thr = 0.5).markers) == 64
e_tmp2 = channel2marker(e_tmp; ch = ch_c2m, thr = 0.5, min_int = 0.1)
@test e_tmp2.markers[!, :start] ≈ [257, 1025] ./ 256
@test e_tmp2.markers[!, :length] ≈ [126, 126] ./ 256
# events separated by exactly min_int are not merged; events at the edges of the signal
e_tmp.data[24, :, 1] .= 0.0
e_tmp.data[24, [1:10; 36:45; (n_c2m - 9):n_c2m], 1] .= 1.0
@test nrow(channel2marker(e_tmp; ch = ch_c2m, thr = 0.5, min_int = 25 / 256).markers) == 3
e_tmp2 = channel2marker(e_tmp; ch = ch_c2m, thr = 0.5, min_int = 26 / 256)
@test e_tmp2.markers[!, :start] ≈ [0, n_c2m - 10] ./ 256
@test e_tmp2.markers[!, :length] ≈ [45, 10] ./ 256
for kw in (
    (; thr = 0), (; thr = 5), (; thr = 0.5, v = 1), (; thr = 0.5, mask = 1),
    (; thr = 0.5, polarity = :up), (; thr = 0.5, min_int = -1),
    (; thr = 0.5, min_len = -1), (; min_int = 0.1), (; min_len = 0.1), (; polarity = :pos),
)
    @test_throws ArgumentError channel2marker(e_tmp; ch = ch_c2m, kw...)
end
@test isempty(e_tmp.markers)

@info "Test: reflect() / chop()"
e_tmp = add_marker(e10,
    DataFrame(
        :type => ["a"],
        :start => [12.0],
        :length => [0.0],
        :value => ["x"],
        :channel => [0],
    ); replace = true)
er = NA.reflect(e_tmp; n = 256)
@test epoch_len(er) == 2560 + 2 * 256
# reflected edges: mirrored first / last n samples
@test er.data[1, 1:256, 1] == reverse(e10.data[1, 1:256, 1])
@test er.data[1, 257:2816, 1] == e10.data[1, :, 1]
# the marker at 12 s (epoch 2, 2 s into the epoch) moves with its epoch
@test er.markers[1, :start] ≈ (2560 + 512) / 256 + 1 + 2.0
ec = NA.chop(er; n = 256)
@test ec.data == e10.data
@test ec.markers[!, :start] ≈ [12.0]
er2 = deepcopy(e_tmp)
NA.reflect!(er2; n = 256)
@test er2.data == er.data
NA.chop!(er2; n = 256)
@test er2.data == e10.data
@test_throws ArgumentError NA.chop(e10; n = 2000)

@info "Test: join_epochs() values"
e1 = keep_epoch(e10; ep = 1:2)
j = join_epochs(e1, e1)
@test j.data[:, 1:2560, 1] == e1.data[:, :, 1]
@test j.data[:, 2561:5120, 1] == e1.data[:, :, 1]
j2 = deepcopy(e1)
join_epochs!(j2, e1)
@test j2.data == j.data
@test_throws ArgumentError join_epochs(e1, keep_epoch(e10; ep = 1:3))
@test_throws ArgumentError join_epochs(
    e1,
    edit(e1, :channels; ch = "Fp1", name = "X"),
)
# boundary markers at the joints (first sample of the second object in each epoch)
b = j.markers[j.markers[!, :type] .== "boundary", :]
@test nrow(b) == 2 && all(b[!, :value] .== "join")
@test t2s.(b[!, :start], sr(j)) == [2561, 5120 + 2561]
@test j.history[end] == "join_epochs(obj, <not stored: NEURO>)"

@info "Test: filtering between boundary markers"
# two different continuous signals joined: the filter does not run across the joint
c1 = crop(eeg; seg = (0, 20))
c2 = crop(eeg; seg = (100, 120))
cj = join_epochs(c1, c2)
fkw = (; ch = "Fp1", fprototype = :butterworth, ftype = :hp, cutoff = 1, order = 4,
    report = false)
f1 = NA.filter(c1; fkw...)
f2 = NA.filter(c2; fkw...)
fj = NA.filter(cj; fkw...)
n1 = epoch_len(c1)
@test fj.data[1, 1:n1, 1] ≈ f1.data[1, :, 1]
@test fj.data[1, (n1 + 1):end, 1] ≈ f2.data[1, :, 1]
fj2 = NA.filter(cj; fkw..., boundaries = false)
@test !(fj2.data[1, 1:n1, 1] ≈ f1.data[1, :, 1])
@test occursin("boundaries=true", fj.history[end])
# FIR: segments shorter than the filter are left unfiltered
cs = join_epochs(c1, crop(eeg; seg = (100, 100.1)))
fs_ = NA.filter(cs; ch = "Fp1", fprototype = :fir, ftype = :hp, cutoff = 1,
    bw = 0.5, report = false)
@test fs_.data[1, (n1 + 1):end, 1] == cs.data[1, (n1 + 1):end, 1]
@test fs_.data[1, 1:n1, 1] ≈ NA.filter(c1; ch = "Fp1", fprototype = :fir,
    ftype = :hp, cutoff = 1, bw = 0.5, report = false).data[
    1,
    :,
    1,
]
# boundaries of trim()
ct = NA.trim(cj; seg = (5, 6))
@test length(NA._boundary_segments(ct)[1]) == 3

@info "Test: append_epochs()"
e1 = keep_epoch(e10; ep = 1:2)
e2 = keep_epoch(e10; ep = 3:5)
a = append_epochs(e1, e2)
@test size(a.data) == (nchannels(e10), epoch_len(e10), 5)
@test a.data == e10.data[:, :, 1:5]
@test nrow(a.epochs) == 5
@test a.epochs[!, :onset] == vcat(NA._epochs_table(e1)[!, :onset],
    NA._epochs_table(e2)[!, :onset])
@test a.epoch_time == e10.epoch_time && length(a.time_pts) == 5 * epoch_len(e10)
@test a.history[end] == "append_epochs(obj, <not stored: NEURO>)"
# several objects; markers shifted to their epochs
e3 = add_marker(keep_epoch(e10; ep = 6); type = "stim", start = 1.0, value = "x")
a = append_epochs(e1, e2, e3)
@test nepochs(a) == 6
@test a.markers[a.markers[!, :value] .== "x", :start][1] ≈
      5 * epoch_len(e10) / sr(e10) + 1.0
# continuous objects of the same length become epochs; source from the file name
c3 = append_epochs(c1, crop(eeg; seg = (40, 60)))
@test nepochs(c3) == 2 && all(!isempty, c3.epochs[!, :source])
# bad channels of any object
e2b = deepcopy(e2)
e2b.header.recording[:bad_channel][3] = true
@test append_epochs(e1, e2b).header.recording[:bad_channel][3]
e_ap = deepcopy(e1)
append_epochs!(e_ap, e2)
@test nepochs(e_ap) == 5
@test_throws ArgumentError append_epochs(e1)
@test_throws ArgumentError append_epochs(e1, c1)
@test_throws ArgumentError append_epochs(e1, edit(e2, :channels; ch = "Fp1", name = "X"))

@info "Test: subepoch() / extract_epoch() / trim() / crop() in-place variants"
e_tmp = deepcopy(e10)
subepoch!(e_tmp; ep_start = 2.0, ep_end = 3.996)
@test e_tmp.data == subepoch(e10; ep_start = 2.0, ep_end = 3.996).data
@test e_tmp.data[:, 1, 1] == e10.data[:, 513, 1]
@test_throws ArgumentError subepoch(e10; ep_start = 3.0, ep_end = 2.0)
# markers in later epochs: 2.5 s into epoch 3 → 0.5 s into trimmed epoch 3 (4.5 s);
# 1.0 s into epoch 3 is outside the retained window and is dropped
e_subep_mrk = deepcopy(e10)
add_marker!(
    e_subep_mrk;
    type = "t",
    start = 22.5,
    len = 1 / 256,
    value = "subep_in",
    ch = String[],
)
add_marker!(
    e_subep_mrk;
    type = "t",
    start = 21.0,
    len = 1 / 256,
    value = "subep_out",
    ch = String[],
)
subepoch!(e_subep_mrk; ep_start = 2.0, ep_end = 3.996)
@test e_subep_mrk.markers[e_subep_mrk.markers.value .== "subep_in", :start] == [4.5]
@test !any(e_subep_mrk.markers.value .== "subep_out")
e_tmp = deepcopy(e10)
extract_epoch!(e_tmp; ep = 3)
@test e_tmp.data[:, :, 1] == e10.data[:, :, 3]
@test_throws ArgumentError extract_epoch(e10; ep = 11)
e_tmp = deepcopy(eeg)
NA.trim!(e_tmp; seg = (0, 11))
@test e_tmp.data == NA.trim(eeg; seg = (0, 11)).data
@test e_tmp.data[:, 1, 1] == eeg.data[:, 11 * 256 + 2, 1]
e_tmp = deepcopy(eeg)
NA.crop!(e_tmp; seg = (1, 2))
@test e_tmp.data[:, :, 1] == eeg.data[:, 257:513, 1]
@test_throws ArgumentError NA.crop(e10; seg = (1, 2))
@test_throws ArgumentError NA.trim!(e10; seg = (1, 2))
# bad segments partly in the removed part are cut (256 Hz); other markers that begin there
# are deleted
e_bad = deepcopy(eeg)
e_bad.markers = e_bad.markers[1:0, :]
for (t, l, v) in [(5, 10, "a"), (12, 1, "b"), (18, 10, "c"), (40, 2, "d"), (0, 60, "e")]
    add_marker!(e_bad; type = "BAD", start = t, len = l, value = v)
end
add_marker!(e_bad; type = "annotation", start = 5, len = 10, value = "note")
bads(o) = Dict(
    m.value => (round(m.start; digits = 6), round(m.length; digits = 6)) for
    m in eachrow(o.markers) if m.type != "boundary"
)
# kept: 10 s … 20 s (with its last sample)
@test bads(crop(e_bad; seg = (10, 20))) == Dict(
    "a" => (0, 5), "b" => (2, 1), "c" => (8, round(2 + 1 / 256; digits = 6)),
    "e" => (0, round(10 + 1 / 256; digits = 6)),
)
# removed: 10 s … 20 s (with its last sample)
d = 1 / 256
r6(x) = round(x; digits = 6)
@test bads(trim(e_bad; seg = (10, 20))) == Dict(
    "a" => (5, 5), "c" => (10, r6(8 - d)), "d" => (r6(30 - d), 2), "e" => (0, r6(50 - d)),
    "note" => (5, 10),
)
# the same samples of the signal are bad before and after
delete_marker!(e_bad; value = "e")
mask(o) = NA._bad_samples(o, 1:1)
@test 0 < count(mask(e_bad)[2561:5121]) < 2561
@test mask(crop(e_bad; seg = (10, 20))) == mask(e_bad)[2561:5121]
@test mask(trim(e_bad; seg = (10, 20))) == mask(e_bad)[[1:2560; 5122:signal_len(eeg)]]
# blocks
add_marker!(e_bad; type = "stim", start = 14, len = 6, value = "block")
b = only(crop(e_bad; marker_value = "block"))
@test bads(b)["a"] == (0, 1) && bads(b)["c"] == (4, 2)
# trim removes the markers in the segment and shifts the later ones
e_tmp = add_marker(eeg,
    DataFrame(
        :type => ["a", "b"],
        :start => [5.0, 20.0],
        :length => [0.0, 0.0],
        :value => ["x", "y"],
        :channel => [0, 0],
    ); replace = true)
e_tmp = NA.trim(e_tmp; seg = (4, 6))
# a "DELETED" boundary marker is placed at the cut; [4 s, 6 s] = 513 samples are removed
@test e_tmp.markers[!, :value] == ["DELETED", "y"]
@test e_tmp.markers[1, :start] == 4.0
@test e_tmp.markers[2, :start] ≈ 20.0 - 513 / 256

@info "Test: channel helpers"
@test NA._single_channel(e10, "Fp2") == 2
@test_throws ArgumentError NA._single_channel(e10, r"Fp" |> string)
@test !NA._has_ssp(e10)
lr = DataFrame(:label => ["a", "b", "a"])
NA._rename_locs!(lr, "a", "c")
@test lr[!, :label] == ["c", "b", "c"]
rec = Dict{Symbol, Any}(:magnetometers => [1, 4], :gradiometers => [2, 3])
NA._update_meg_sensor_lists!(rec, 4, "grad")
@test rec[:magnetometers] == [1] && rec[:gradiometers] == [2, 3, 4]
NA._update_meg_sensor_lists!(rec, 2, "eeg")
@test rec[:gradiometers] == [3, 4]
e_tmp = delete_channel(e10; ch = labels(e10)[2:3])
@test labels(e_tmp) == labels(e10)[[1; 4:24]]
@test e_tmp.data == e10.data[[1; 4:24], :, :]
@test_throws ArgumentError NA._delete_channel!(deepcopy(e10), collect(1:24))
@test_throws ArgumentError NA._delete_channel!(deepcopy(e10), [30])

@info "Test: delete/keep channel values"
e_tmp = delete_channel(e10; ch = ["F3", "Fp1"])
@test labels(e_tmp)[1:2] == ["Fp2", "F4"]
@test e_tmp.data[1, :, :] == e10.data[2, :, :]
e_tmp = keep_channel(e10; ch = ["F3", "Fp1"])
@test labels(e_tmp) == ["Fp1", "F3"]
@test e_tmp.data == e10.data[[1, 3], :, :]

@info "Test: delete_epoch(), keep_epoch(): average of ERP objects"
# averages of other signals: the data type of the epochs is restored
for (t, ct) in (("nirs", "nirs_hbo"), ("ecog", "ecog"), ("seeg", "seeg"), ("csd", "csd"))
    let x = create_object(; data_type = t)
        create_data!(x; data = rand(Xoshiro(1), 4, 100, 5), fs = 100, type = ct)
        a = average_epochs(x)
        @test datatype(a) == "avg" && nepochs(a) == 6
        @test a.data[:, :, 1] ≈ sum(x.data; dims = 3)[:, :, 1] ./ 5
        @test datatype(delete_epoch(a; ep = 1)) == t
        @test datatype(delete_epoch(a; ep = 2)) == "avg"
        # an averaged object: the average of its single epochs
        a2 = average_epochs(a)
        @test a2.data ≈ a.data && a2.header.recording[:nave] == 5
        @test_throws ArgumentError average_epochs(keep_epoch(a; ep = 1))
    end
end
for t in ("eeg", "mag", "nirs_hbo")
    let x = create_object(; data_type = "avg")
        create_data!(x; data = rand(Xoshiro(1), 4, 100, 1), fs = 100, type = t)
        @test datatype(x) == "avg"
        @test NA._modality(x) == (t == "eeg" ? "eeg" : t == "mag" ? "meg" : "nirs")
    end
end
@test_throws ArgumentError create_object(; data_type = "erp")
let erp_d = average_epochs(e10), n = nepochs(e10)
    # single epochs deleted: still an ERP, the same average
    d = delete_epoch(erp_d; ep = 3)
    @test datatype(d) == "avg" && d.header.recording[:nave] == n
    @test d.data[:, :, 1] == erp_d.data[:, :, 1]
    # without the average: EEG epochs, which can be averaged again
    d = delete_epoch(erp_d; ep = 1)
    @test datatype(d) == "eeg" && d.header.recording[:nave] == 0
    @test datatype(erp_d) == "avg" && erp_d.header.recording[:nave] == n
    @test average_epochs(d).data == erp_d.data
    @test datatype(keep_epoch(erp_d; ep = 2:4)) == "eeg"
    @test datatype(keep_epoch(erp_d; ep = 1:4)) == "avg"
end

@info "Test: delete_epoch() values"
e_tmp = delete_epoch(e10; ep = [2, 5])
@test e_tmp.data == e10.data[:, :, [1, 3, 4, 6, 7, 8, 9, 10]]
@test_throws ArgumentError delete_epoch(e10; ep = 1:10)
@test_throws ArgumentError keep_epoch(e10; ep = 11)

@info "Test: extract_channel() / extract_data() values"
@test extract_channel(e10; ch = "F3") == e10.data[3:3, :, :]
@test extract_data(e10; ch = ["Fp1", "F3"], ep = 2) == e10.data[[1, 3], :, 2:2]

@info "Test: epoch_ts() values"
e_tmp = epoch_ts(e10; ts = -0.5)
@test e_tmp.epoch_time ≈ e10.epoch_time .- 0.5

@info "Test: merge_epochs()"
let fs = 100, x = reshape(collect(1.0:4000.0), 2, 2000, 1)
    # continuous signal of 20 s, 2 channels
    c = create_object(; data_type = "eeg")
    create_data!(c; data = x, fs = fs, type = "eeg")
    add_marker!(c; start = 1.5, value = "a")
    add_marker!(c; start = 7.2, len = 0.5, value = "b")
    add_marker!(c; type = "BAD", start = 3.5, len = 2, value = "x")
    first_smp(o, type) = t2s.(o.markers[o.markers.type .== type, :start], fs)
    lens(o, type) = o.markers[o.markers.type .== type, :length]

    # fixed-length epochs: the original signal and markers
    e = epoch(c; ep_len = 2)
    e0 = deepcopy(e)
    m = merge_epochs(e)
    @test m.data == c.data && nepochs(m) == 1
    @test m.time_pts == c.time_pts && m.epoch_time == c.epoch_time
    @test first_smp(m, "boundary") == 201:200:1801
    @test all(m.markers[m.markers.type .== "boundary", :value] .== "epoch")
    @test m.history[end] == "merge_epochs(obj; boundaries=:all, epoch_markers=false)"
    g = merge_epochs(e; boundaries = :gaps)
    @test isequal(g.markers, c.markers)
    @test g.epochs.onset == [0.0] && g.epochs.reject == [false]
    # the input is not changed and does not share the data
    m.data .= 0
    @test e.data == e0.data && isequal(e.markers, e0.markers) &&
          isequal(e.epochs, e0.epochs)
    # in-place
    merge_epochs!(e0; boundaries = :gaps)
    @test e0.data == g.data && isequal(e0.markers, g.markers)
    @test e0.time_pts == g.time_pts && e0.epoch_time == g.epoch_time

    # deleted epochs (2 s each): the joint is a gap, the bad segment is cut at it
    d = merge_epochs(delete_epoch(e; ep = 3); boundaries = :gaps)
    @test d.data == c.data[:, [1:400; 601:2000], :]
    @test first_smp(d, "boundary") == [401]
    @test first_smp(d, "BAD") == [351] && lens(d, "BAD") ≈ [0.5]
    @test first_smp(d, "stim") == [151, 521] && lens(d, "stim")[2] ≈ 0.5
    # the bad segment continues in the next epoch
    d = merge_epochs(delete_epoch(e; ep = 1))
    @test lens(d, "BAD") ≈ [2] && d.epochs.onset == [2.0]
    @test length(first_smp(d, "boundary")) == 8

    # rejected epochs are bad segments
    r = deepcopy(e)
    r.epochs.reject[[2, 10]] .= true
    r = merge_epochs(r)
    @test NA._bad_samples(r, 1:2) ==
          [201 <= s <= 400 || 351 <= s <= 550 || s > 1800 for s = 1:2000]
    @test r.epochs.reject == [false]

    # marker-based epochs: time axis from 0, conditions kept as markers
    o = epoch(c; marker_value = ["a", "b"], offset = 0.5, ep_len = 1.5)
    @test o.epoch_time[1] == -0.5
    m = merge_epochs(o; epoch_markers = true)
    @test m.time_pts == m.epoch_time == (0:299) ./ fs
    @test first_smp(m, "boundary") == [151] && m.epochs.condition == [""]
    ep = m.markers[m.markers.type .== "epoch", :]
    @test ep.value == ["a", "b"] && ep.length == [1.5, 1.5] &&
          t2s.(ep.start, fs) == [1, 151]
    e2 = epoch(m; marker_value = ["a", "b"], marker_type = "epoch", ep_len = 1.5)
    @test e2.data == o.data && e2.epochs.condition == o.epochs.condition
    @test merge_epochs(
        epoch(c; marker_value = r"^b", ep_len = 1) |> x -> append_epochs(x, x),
    ).epochs.condition == ["b"]
    # epochs without a condition
    m = merge_epochs(e; epoch_markers = true)
    @test count(==("epoch"), m.markers.value) == 19

    # a joint which already is a boundary gets no second marker
    b = trim(c; seg = (2.0, 2.99))
    @test first_smp(b, "boundary") == [201]
    m = merge_epochs(epoch(b; ep_len = 2))
    @test first_smp(m, "boundary") == 201:200:1601

    # pauses of a known length (100.5 s after 3 s, 7 s after 6 s) are included in the onsets
    p = crop(c; seg = (0, 9.99))
    add_marker!(p; type = "boundary", start = 3, value = "gap: 100.5 s")
    add_marker!(p; type = "boundary", start = 6, value = "gap: 7.0 s")
    add_marker!(p; type = "boundary", start = 8, value = "gap")
    ep = epoch(p; ep_len = 2)
    @test ep.epochs.onset ≈ [0, 2, 104.5, 113.5, 115.5]
    @test epoch(p; marker_value = ["a", "b"], ep_len = 1).epochs.onset ≈ [1.5, 114.7]
    # (the last sample before the pause, the first one after it)
    @test epoch(p; ep_len = 2.99).epochs.onset ≈ [0, 2.99, 5.98 + 100.5]
    @test epoch(p; ep_len = 3).epochs.onset ≈ [0, 103.5, 113.5]
    @test subepoch(ep; ep_start = 0.5, ep_end = 1.5).epochs.onset ≈
          [0.5, 2.5, 105, 114, 116]
    @test subepoch(ep; ep_start = 1, ep_end = 1.5).epochs.onset ≈
          [1, 103.5, 105.5, 114.5, 116.5]
    # deleted beginning, kept segments
    onset(o) = o.epochs.onset[1]
    @test onset(trim(p; seg = (0, 2.98))) ≈ 2.99
    @test onset(trim(p; seg = (0, 2.99))) ≈ 103.5
    @test onset(trim(p; seg = (5, 7))) == 0
    @test onset(crop(p; seg = (2.99, 5))) ≈ 2.99
    @test onset(crop(p; seg = (3, 5))) ≈ 103.5
    @test epoch(trim(p; seg = (0, 2.99)); ep_len = 1).epochs.onset ≈
          [103.5, 104.5, 105.5, 113.5, 114.5, 115.5, 116.5]
    # epochs separated only by a pause are consecutive: the markers are not changed
    @test NA._epochs_cont(ep) == [false, true, true, true, true]
    @test isequal(merge_epochs(ep; boundaries = :gaps).markers, p.markers)
    @test !NA._epochs_overlap(ep.epochs, 200, fs)
    # bad segments longer than their epochs continue after a pause
    add_marker!(p; type = "BAD", start = 5.5, len = 1, value = "y")
    ep = epoch(p; ep_len = 2, exclude_bad_segments = false)
    @test NA._bad_marker_epochs(ep, ["Fp1"]) == [2, 3, 4]
    # the epoch before the joint was deleted: the time between the epochs is not only the pause
    d = merge_epochs(delete_epoch(ep; ep = 3); boundaries = :gaps)
    @test d.markers[d.markers.type .== "boundary", :value] ==
          ["gap: 100.5 s", "epoch", "gap"]

    # overlapping epochs: the shared parts are repeated
    o = epoch(c; ep_len = 2, overlap = 1)
    @test signal_len(merge_epochs(o)) == nepochs(o) * 200
    @test NA._epochs_overlap(o.epochs, 200, fs) && !NA._epochs_overlap(e.epochs, 200, fs)
    @test NA._epochs_overlap(o.epochs[[3, 1, 2], :], 200, fs)
    @test !NA._epochs_overlap(o.epochs[[5, 1, 3], :], 200, fs)

    # filters do not run across the joints
    fkw = (; ch = "all", fprototype = :butterworth, ftype = :hp, cutoff = 1, order = 2,
        report = false)
    e3 = epoch(c; ep_len = 5)
    @test NA.filter(merge_epochs(e3); fkw...).data[:, 501:1000, 1] ≈
          NA.filter(e3; fkw...).data[:, :, 2]

    @test_throws ArgumentError merge_epochs(c)
    @test_throws ArgumentError merge_epochs(e; boundaries = :none)
    @test_throws ArgumentError merge_epochs(average_epochs(e))
end

@info "Test: repair_boundaries()"
# smooth channel (5 Hz sine), two cuts, a step of 100 at the first cut, a marker between the cuts
rb_eeg = deepcopy(eeg)
rb_fs = sr(rb_eeg)
rb_eeg.data[1, :, 1] .= 20 .* sin.(2π * 5 .* rb_eeg.time_pts)
add_marker!(rb_eeg; start = 50, value = "rb_x")
rb_t = trim(trim(rb_eeg; seg = (10, 20.03)); seg = (40, 41))
rb_b = NA.t2s(rb_t.markers[rb_t.markers.type .== "boundary", :start][1], rb_fs)
rb_t.data[1, rb_b:end, 1] .+= 100
rb_n = round(Int64, 0.1 * rb_fs)
# :offset: step removed locally, length and data outside the windows unchanged
rb_o = repair_boundaries(rb_t; method = :offset, wlen = 0.1)
@test abs(rb_t.data[1, rb_b, 1] - rb_t.data[1, rb_b - 1, 1]) > 100
@test abs(rb_o.data[1, rb_b, 1] - rb_o.data[1, rb_b - 1, 1]) < 3
@test signal_len(rb_o) == signal_len(rb_t)
@test rb_o.markers[!, [:type, :start, :length, :channel]] ==
      rb_t.markers[!, [:type, :start, :length, :channel]]
# repaired boundary markers are tagged, other markers unchanged
@test rb_o.markers[rb_o.markers.type .== "boundary", :value] ==
      rb_t.markers[rb_t.markers.type .== "boundary", :value] .* " (repaired: offset)"
@test rb_o.markers[rb_o.markers.type .!= "boundary", :value] ==
      rb_t.markers[rb_t.markers.type .!= "boundary", :value]
@test rb_o.data[:, 1:(rb_b - rb_n - 1), :] == rb_t.data[:, 1:(rb_b - rb_n - 1), :]
@test rb_o.data[:, (rb_b + rb_n):(rb_b + 500), :] ==
      rb_t.data[:, (rb_b + rb_n):(rb_b + 500), :]
# :crossfade: n samples removed per boundary, markers shifted, boundary in the middle of the crossfade
rb_c = repair_boundaries(rb_t; method = :crossfade, wlen = 0.1)
@test signal_len(rb_c) == signal_len(rb_t) - 2rb_n &&
      length(rb_c.time_pts) == signal_len(rb_c)
@test rb_c.data[:, 1:(rb_b - rb_n - 1), :] == rb_t.data[:, 1:(rb_b - rb_n - 1), :]
@test rb_c.data[:, rb_b:(rb_b + 500), :] ==
      rb_t.data[:, (rb_b + rb_n):(rb_b + rb_n + 500), :]
@test maximum(abs.(diff(rb_c.data[1, (rb_b - 2rb_n):(rb_b + rb_n), 1]))) < 8
@test rb_c.markers[rb_c.markers.type .== "boundary", :start][1] ≈
      NA.s2t(rb_b - rb_n + rb_n ÷ 2, rb_fs)
@test rb_t.markers[rb_t.markers.value .== "rb_x", :start][1] -
      rb_c.markers[rb_c.markers.value .== "rb_x", :start][1] ≈ rb_n / rb_fs
@test rb_c.history[end] == "repair_boundaries(obj; method=:crossfade, wlen=0.1)"
@test all(
    endswith(" (repaired: crossfade)"),
    rb_c.markers[rb_c.markers.type .== "boundary", :value],
)
# crossfade of the trends and residuals: continuous level, equal power
rb_rng = NA.Random.Xoshiro(1)
rb_l = randn(rb_rng, 10_000)
rb_r = randn(rb_rng, 10_000) .+ 5
rb_x = NA._rb_crossfade(rb_l, rb_r)
@test abs(rb_x[1] - rb_l[1]) < 0.5 && abs(rb_x[end] - rb_r[end]) < 0.5
# residual variance in the middle ≈ 1 (linear weights would give ≈ 0.5)
rb_m = rb_x[4000:6000]
@test 0.9 < sum(abs2, rb_m .- NA._rb_linfit(rb_m)) / length(rb_m) < 1.1
# in-place, epoched objects, errors
rb_i = deepcopy(rb_t)
repair_boundaries!(rb_i; method = :offset)
@test rb_i.data == rb_o.data
@test size(repair_boundaries(epoch(rb_t; ep_len = 10); method = :offset).data) ==
      size(epoch(rb_t; ep_len = 10).data)
@test_throws ArgumentError repair_boundaries(epoch(rb_t; ep_len = 10); method = :crossfade)
@test_throws ArgumentError repair_boundaries(rb_t; method = :spline)
@test_throws ArgumentError repair_boundaries(rb_t; wlen = 0)
@test repair_boundaries(eeg).data == eeg.data

@info "Test: remove_pops()"
# synthetic: 10 Hz sine + noise (σ = 2), a positive pop (200, τ = 40 samples) and a negative pop (-150, τ = 20 samples)
fs_p = 256
n_p = 10 * fs_p
t_p = (0:(n_p - 1)) ./ fs_p
clean_p = 10 .* sin.(2π * 10 .* t_p) .+ 2 .* randn(NA.Random.Xoshiro(1), n_p)
pops_p = zeros(n_p)
pops_p[1200:end] .+= 200 .* exp.(-(0:(n_p - 1200)) ./ 40)
pops_p[1900:end] .-= 150 .* exp.(-(0:(n_p - 1900)) ./ 20)
x = clean_p .+ pops_p
x0 = copy(x)
p = NA._remove_pops(x; r = 128)
@test x == x0
@test p.pop_loc == [1200, 1900]
@test isapprox(p.amp, [200, -150]; rtol = 0.05)
@test isapprox(p.tau, [40, 20]; rtol = 0.1)
# the pops are removed, the underlying signal is preserved (residual below the noise level)
@test maximum(abs.(p.s .- clean_p)) < 10
@test sqrt(sum(abs2, p.s .- clean_p) / n_p) < 1
# detection only
p = NA._remove_pops(x; r = 128, repair = false)
@test p.s == x && p.pop_loc == [1200, 1900]
# no pops in a clean signal; a single-sample spike is not a pop
p = NA._remove_pops(clean_p; r = 128)
@test isempty(p.pop_loc) && p.s == clean_p
x_sp = copy(clean_p)
x_sp[1500] += 300
@test isempty(NA._remove_pops(x_sp; r = 128).pop_loc)
# exponential fit
@test all(
    isapprox.(
        values(NA._pop_fit(50 .* exp.(-(0:99) ./ 12))),
        (50, 12);
        rtol = 0.02,
    ),
)
# a step that does not recover is not a pop: not repaired (a warning is shown)
x_st = copy(clean_p)
x_st[1200:end] .+= 300
p = NA._remove_pops(x_st; r = 128)
@test isempty(p.pop_loc) && p.s == x_st
# acceptance: a small pop (relative to the signal SD) or a shape that does not follow the model is rejected
@test isempty(NA._remove_pops(x; r = 128, a_min = 100).pop_loc)
x_bl = copy(clean_p)
x_bl[1200:1327] .+= 300 .* sin.(π .* (0:127) ./ 127) .^ 8   # a fast bump that returns (not a step with exponential recovery)
@test isempty(NA._remove_pops(x_bl; r = 128).pop_loc)
# a pop at the very beginning of the signal (e.g. a filter transient) is not analyzed
x_b = copy(clean_p)
x_b[2:end] .+= 300 .* exp.(-(0:(n_p - 2)) ./ 40)
@test isempty(NA._remove_pops(x_b; r = 128).pop_loc)
@test_throws ArgumentError NA._remove_pops(x; r = 128, a_min = -1)
@test_throws ArgumentError NA._remove_pops(x; r = 128, r2_min = 2)
@test_throws ArgumentError NA._remove_pops(x; r = 4)
@test_throws ArgumentError NA._remove_pops(x; r = 128, z = 0)
@test_throws ArgumentError NA._remove_pops(x[1:100]; r = 128)
# NEURO object: channel 1 with the pops, channel 2 clean
o_p = create_object(; data_type = "eeg")
o_p.header.recording[:sampling_rate] = fs_p
add_channel!(
    o_p;
    data = reshape(vcat(x', clean_p'), 2, n_p, 1),
    label = ["P1", "P2"],
    type = ["eeg", "eeg"],
    unit = ["μV", "μV"],
)
create_time!(o_p; fs = fs_p)
o_r, pops = remove_pops(o_p; ch = "all", window = 5)
@test pops[!, :channel] == ["P1", "P1"]
@test pops[!, :sample] == [1200, 1900]
@test pops[!, :time] ≈ [1199, 1899] ./ fs_p
@test isapprox(pops[!, :tau], [40, 20] ./ fs_p; rtol = 0.1)
@test o_r.data[2, :, 1] == clean_p
@test sqrt(sum(abs2, o_r.data[1, :, 1] .- clean_p) / n_p) < 1
@test o_p.data[1, :, 1] == x
# detection only: same pops (amplitudes of later pops differ: measured from the unrepaired level)
@test remove_pops(o_p; ch = "all", repair = false)[!, [:channel, :sample]] ==
      pops[!, [:channel, :sample]]
@test_throws ArgumentError remove_pops(o_p; ch = "all", window = 0.5)
@test_throws ArgumentError remove_pops(o_p; ch = "all", window = 20)
@test_throws ArgumentError remove_pops(epoch(o_p; ep_len = 5); ch = "all")
# in-place
rp_out = remove_pops(o_p; ch = "all")
o_tmp = deepcopy(o_p)
@test remove_pops!(o_tmp; ch = "all") == rp_out[2]
@test o_tmp.data == rp_out[1].data

@info "Test: functions that replace the data do not change their input"
e10_c = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
load_locs!(
    e10_c;
    file_name = joinpath(testfiles_path, "locs", "standard-10-20-cap19-elmiko.ced"),
)
crop!(e10_c; seg = (0, 20))
let ec = epoch(e10_c; ep_len = 2)
    for (o, f) in (
        e10_c => o -> epoch(o; ep_len = 2),
        e10_c => o -> trim(o; seg = (1, 2)),
        ec => o -> subepoch(o; ep_start = 0.5, ep_end = 1),
        ec => o -> extract_epoch(o; ep = 2),
        ec => o -> delete_epoch(o; ep = 2),
        ec => o -> keep_epoch(o; ep = 1:2),
        ec => o -> keep_epoch(o; ep = 1:nepochs(o)),
        ec => o -> average_epochs(o),
        ec => o -> average_epochs(o; bl = (0, 0.5), blfirst = true),
    )
        d, m, t = copy(o.data), copy(o.markers), copy(o.time_pts)
        r = f(o)
        @test r.data !== o.data
        r.data .= 0
        r.header.recording[:label][1] = "x"
        @test o.data == d && isequal(o.markers, m) && o.time_pts == t && labels(o)[1] != "x"
    end
end

@info "Test: interpolate_channel(; method = :pl): weights of the channels"
let o = keep_epoch(epoch(e10_c; ep_len = 1); ep = 1:2), N = NA
    ref = setdiff(get_channel(o; ch = "eeg"), get_channel(o; ch = "Cz"))
    l = lowercase.(labels(o))
    locs = N._locs_unit(o.locs)
    pos(c) = findfirst(==(l[c]), lowercase.(String.(locs[!, :label])))
    x, y = Float64.(locs[pos.(ref), :loc_x]), Float64.(locs[pos.(ref), :loc_y])
    c = get_channel(o; ch = "Cz")[1]
    tx, ty = [Float64(locs[pos(c), :loc_x])], [Float64(locs[pos(c), :loc_y])]
    for m in (:sh, :mq, :imq, :tp, :nn, :ga, :sib, :sib1, :lap, :far, :hiy, :tri)
        r = interpolate_channel(o; method = :pl, ch = "Cz", imethod = m)
        @test r.data[c, 100, 2] ≈ N._interpolator(m, x, y, o.data[ref, 100, 2])(tx, ty)[1]
        @test r.data[ref, :, :] == o.data[ref, :, :]
    end
end

@info "Test: keep_epoch!() with :all and StepRange"
e_ke = deepcopy(e10)
keep_epoch!(e_ke; ep = :all)
@test nepochs(e_ke) == nepochs(e10)
keep_epoch!(e_ke; ep = 1:2:5)
@test nepochs(e_ke) == 3

true
