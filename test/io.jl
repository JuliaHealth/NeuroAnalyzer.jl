using DataFrames

# reference values: MNE-Python 1.13.2 (mne.io.read_raw_*), converted to NeuroAnalyzer units
# (μV for EEG, fT for magnetometers, fT/cm for gradiometers); samples are compared at
# positions 1, 2, 101, n ÷ 2 + 1 and n
tmp = mktempdir()
pos(n) = [1, 2, 101, n ÷ 2 + 1, n]

@info "Test: detect_format()"
@test detect_format(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf")) === :edf
@test detect_format(joinpath(testfiles_path, "eeg", "eeg-test-bdf.bdf")) === :bdf
@test detect_format(joinpath(testfiles_path, "eeg", "eeg-test-gdf_2.20.gdf")) === :gdf
@test detect_format(joinpath(testfiles_path, "eeg", "eeg-test-bv.vhdr")) === :bv
@test detect_format(joinpath(testfiles_path, "eeg", "eeg-test-eeglab.set")) === :set
@test detect_format(joinpath(testfiles_path, "eeg", "eeg-test-npy.npy")) === :npy
@test detect_format(joinpath(testfiles_path, "eeg", "eeg-test-xdf.xdf")) === :xdf
@test detect_format(joinpath(testfiles_path, "eeg", "eeg-test-ncs.ncs")) === :ncs
@test detect_format(joinpath(testfiles_path, "meg", "meg-test-fiff.fif")) === :fiff
@test detect_format(joinpath(testfiles_path, "nirs", "fnirs-test-snirf.snirf")) === :snirf
@test detect_format(joinpath(testfiles_path, "nirs", "fnirs-test-nirs.nirs")) === :nirs
@test detect_format(joinpath(testfiles_path, "nirs", "nirx", "NIRS-2020-08-18_001.hdr")) ===
      :nirx
@test detect_format(
    joinpath(testfiles_path, "nirs", "artinis", "fnirs-test-artinis.oxy4"),
) === :artinis
@test detect_format(
    joinpath(testfiles_path, "nirs", "hitachi", "fnirs-test-hitachi_Probe1_Oxy.csv"),
) === :hitachi
@test detect_format(joinpath(testfiles_path, "eeg", "eeg-test_txch.csv.gz")) === :csv_gz
@test detect_format(joinpath(testfiles_path, "eeg", "eeg-test-fieldtrip.mat")) === :ft
@test detect_format(joinpath(testfiles_path, "mep", "mep-duomag.ascii")) === :duomag
@test detect_format(joinpath(testfiles_path, "eeg", "eeg-test-besa.avr")) === :besa
@test detect_format(joinpath(testfiles_path, "eeg", "eeg-test-besa.mul")) === :besa
@test detect_format(joinpath(testfiles_path, "eeg", "eeg-test-egi.mff")) === :egi
@test detect_format(joinpath(testfiles_path, "eeg", "eeg-test-egi.raw")) === :egi
# content wins over the extension (with a warning); HDF5 flavor detected without an extension
cp(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"), joinpath(tmp, "edf.bdf"))
@test (@test_logs (:warn,) detect_format(joinpath(tmp, "edf.bdf"))) === :edf
cp(joinpath(testfiles_path, "nirs", "fnirs-test-snirf.snirf"), joinpath(tmp, "snirf_noext"))
@test detect_format(joinpath(tmp, "snirf_noext")) === :snirf
touch(joinpath(tmp, "empty.edf"))
@test_throws ArgumentError detect_format(joinpath(tmp, "empty.edf"))
write(joinpath(tmp, "unknown.xyz"), UInt8[0x00, 0x01, 0x02])
@test_throws ArgumentError detect_format(joinpath(tmp, "unknown.xyz"))
# a BrainVision data file instead of its header: the error suggests the header
err = try
    detect_format(joinpath(testfiles_path, "eeg", "eeg-test-bv.eeg"))
catch ex
    ex
end
@test err isa ArgumentError && occursin("eeg-test-bv.vhdr", err.msg)
@test NA._sniff_format(
    joinpath(testfiles_path, "eeg", "eeg-test-fieldtrip.mat"),
) === :mat73
@test NA._sniff_format(
    joinpath(testfiles_path, "nirs", "fnirs-test-nirs.nirs"),
) === :mat5
@test NA._sniff_format(
    joinpath(testfiles_path, "nirs", "fnirs-test-snirf.snirf"),
) === :hdf5
@test NA._sniff_format(joinpath(testfiles_path, "locs", "locs.ced")) === :text
@test NA._sniff_format(joinpath(tmp, "empty.edf")) === :empty
@test NA._ext_format("a.csv.gz") === :csv_gz
@test NA._ext_format("a.tar.gz") === nothing
@test NA._ext_format("a.FIF") === :fiff
@test NA._ext_format("a.xyz") === nothing
@test NA._hasprefix(UInt8[0x47, 0x44, 0x46, 0x20, 0x01], "GDF ")
@test !NA._hasprefix(UInt8[0x47], "GDF ")
@test NA._hdf5_flavor(
    joinpath(testfiles_path, "nirs", "fnirs-test-snirf.snirf"),
) === :snirf
@test NA._hdf5_flavor(joinpath(testfiles_path, "eeg", "eeg.hdf")) === nothing
@test NA._hdf5_flavor(joinpath(testfiles_path, "locs", "locs.ced")) === nothing
@test NA._sibling_hint(joinpath(testfiles_path, "eeg", "eeg-test-bv.vmrk")) ==
      " Did you mean $(joinpath(testfiles_path, "eeg", "eeg-test-bv.vhdr"))?"
@test NA._sibling_hint(joinpath(testfiles_path, "locs", "locs.ced")) == ""

@info "Test: import_edf()"
eeg = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
@test eeg isa NA.NEURO
@test eeg.header.recording[:data_type] == "eeg"
@test eeg.header.recording[:file_type] == "EDF"
@test (sr(eeg), nchannels(eeg), signal_len(eeg)) == (256, 24, 308480)
@test labels(eeg)[1:3] == ["Fp1", "Fp2", "F3"]
@test eeg.header.recording[:unit][1] == "μV"
@test eeg.data[1, pos(308480), 1] ≈ [
    741.6464417486837,
    923.6939362172883,
    1149.145857938506,
    558.3434473182268,
    0.00467856870363903,
] rtol = 1e-9
@test eeg.data[24, pos(308480), 1] ≈ [
    -1115.0586446936752,
    -8.066392614633507,
    433.33152254520473,
    1103.230430762188,
    0.00467856870363903,
] rtol = 1e-9
@test eeg.time_pts[1:2] == [0.0, 1 / 256]
@test_throws ArgumentError import_edf(joinpath(testfiles_path, "no_such_file.edf"))
@test_throws ArgumentError import_edf(joinpath(testfiles_path, "eeg", "eeg-test-bdf.bdf"))

# the reference in the labels is stored in the header, not in the clean labels
for (sfx, r) in (
    ("REF", "common"),
    ("LE", "auricular (linked)"),
    ("AVG", "average"),
    ("A1", "common (A1)"),
)
    local x, f, n, o
    x = read(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
    n = parse(Int, String(x[253:256]))
    for i = 1:n
        idx = (257 + (i - 1) * 16):(256 + i * 16)
        l = strip(String(x[idx]))
        x[idx] = codeunits(rpad(l == "" ? "" : "$l-$sfx", 16))
    end
    f = joinpath(tmp, "ref-$sfx.edf")
    write(f, x)
    o = import_edf(f)
    @test o.header.recording[:reference] == r
    @test labels(o)[1] == (sfx == "A1" ? "Fp1-A1" : "Fp1")
end

@info "Test: import_edf() - EDF+"
eeg = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edfplus.edf"))
@test eeg.header.recording[:file_type] == "EDF+"
@test (sr(eeg), nchannels(eeg), signal_len(eeg)) == (200, 29, 400200)
@test eeg.data[1, pos(400200), 1] ≈ [
    49.99982543678964,
    49.99982543678964,
    -0.00017187762250614466,
    16.40607724116898,
    49.99982543678964,
] rtol = 1e-9
# "E" is an EOG-type signal channel (in μV), not a marker channel
@test eeg.header.recording[:channel_type][20] == "eog"
@test eeg.data[20, pos(400200), 1] ≈ [
    49.99982543678964,
    49.99982543678964,
    -0.00017187762250614466,
    -11.718921248187852,
    49.99982543678964,
] rtol = 1e-9
# annotations (MNE: 45, the same onsets; trailing spaces are stripped)
@test nrow(eeg.markers) == 45
@test eeg.markers[1:3, :start] == [0.0, 1.14, 4.22]
@test eeg.markers[1:3, :value] == ["REC START BioCal CAL", "A1+A2 OFF", "IMP CHECK ON"]

@info "Test: import_alice4()"
# an Alice 4 export: "Alice 4" in the recording field and an unknown (-1) number of data records
raw = read(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
raw[89:168] = codeunits(rpad("Startdate X X X Alice 4", 80))
raw[237:244] = codeunits(rpad("-1", 8))
write(joinpath(tmp, "alice4.edf"), raw)
a4 = import_alice4(joinpath(tmp, "alice4.edf"))
@test a4.data == import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf")).data
@test_throws ArgumentError import_alice4(
    joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"),
)
@test_throws ArgumentError import_alice4(joinpath(tmp, "no_such_file.edf"))
# native recordings: folders without signal files
@test_throws ArgumentError import_alice4(tmp)
@test isempty(NA._alice4_files(tmp))
# samples of 10 bits (4 in 5 bytes), 8 and 4 bits
a4_x = zeros(4)
NA._alice4_samples!(a4_x, UInt8[0x00, 0x40, 0x20, 0x0f, 0xff], 10)
@test a4_x == [1, 2, 3, 1023]
NA._alice4_samples!(a4_x, UInt8[0, 1, 128, 255], 8)
@test a4_x == [0, 1, 128, 255]
NA._alice4_samples!(a4_x, UInt8[0x00, 0x1f, 0x80, 0xf0], 4)
@test a4_x == [0, 1, 8, 15]

@info "Test: import_amica()"
# synthetic AMICA output folders: 4 channels, 2 models; 3 components of 4 channels (PCA)
e_am = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
e_am = keep_channel(e_am; ch = ["Fp1", "Fp2", "F3", "F4"])
x_am = e_am.data[:, :, 1]
mn_am = vec(sum(x_am; dims = 2) ./ size(x_am, 2))
d_am = joinpath(testfiles_path, "eeg", "amicaout")
s_am = reshape(reinterpret(Float64, read(joinpath(d_am, "S"))), 4, 4)
w_am = reshape(reinterpret(Float64, read(joinpath(d_am, "W"))), 4, 4, 2)
for m = 1:2
    a_am = import_amica(e_am; ch = "all", path = d_am, model = m)
    @test size(a_am.ic) == (4, size(x_am, 2)) && size(a_am.ic_mw) == (4, 4)
    @test issorted(a_am.ic_var; rev = true)
    # the components are those of model m (in VAF order) and reconstruct the data
    ic_ref = w_am[:, :, m] * s_am * (x_am .- mn_am)
    @test all(any(isapprox(a_am.ic[i, :], ic_ref[j, :]) for j = 1:4) for i = 1:4)
    @test a_am.ic_mw * a_am.ic ≈ x_am .- mn_am
end
a_am3 =
    import_amica(e_am; ch = "all", path = joinpath(testfiles_path, "eeg", "amicaout-pca"))
@test size(a_am3.ic) == (3, size(x_am, 2)) && size(a_am3.ic_mw) == (4, 3)
@test_throws ArgumentError import_amica(e_am; ch = "all", path = d_am, model = 3)
# epoched signal: components of each epoch
ep_am = epoch(e_am; ep_len = epoch_len(e_am) ÷ 10 / sr(e_am))
@test size(import_amica(ep_am; ch = "all", path = d_am).ic, 3) == nepochs(ep_am)
@test_throws ArgumentError import_amica(e_am; ch = ["Fp1", "Fp2"], path = d_am)
@test_throws ArgumentError import_amica(
    e_am;
    ch = "all",
    path = joinpath(tmp, "no_such_dir"),
)
@test_throws ArgumentError import_amica(e_am; ch = "all", path = tmp)
# damaged copy: truncated S
cp(d_am, joinpath(tmp, "amicaout"); force = true)
chmod(joinpath(tmp, "amicaout"), 0o755; recursive = true)
write(joinpath(tmp, "amicaout", "S"), read(joinpath(d_am, "S"))[1:12])
@test_throws ArgumentError import_amica(e_am; ch = "all", path = joinpath(tmp, "amicaout"))

@info "Test: import_bins()"
let f = joinpath(testfiles_path, "events", "bins-test-erplab.txt"), tmp = tempname()
    b = import_bins(f)
    @test length(b) == 6
    @test [x.name for x in b[1:3]] ==
          [
        "Left Target, All Target Colors",
        "Right Target, All Target Colors",
        "Left Target, Blue",
    ]
    # {111;112}{t<200-1000>201}
    n = DataFrame(
        :type => "stim", :start => [1.0, 1.5, 3.0, 4.5, 6.0, 6.1, 6.5], :length => 0.0,
        :value => ["S111", "S201", "S121", "S201", "S212", "S  1", "S201"],
        :channel => [String[] for _ = 1:7],
    )
    o = create_object(; data_type = "eeg")
    create_data!(o; data = zeros(1, 1000, 1), fs = 100, type = "eeg")
    add_markers!(o; markers = n)
    # the second response is too late
    @test bin_table(assign_bins(o, b)).events == [2, 1, 1]
    @test assign_bins(o, b).markers.bins[[1, 3]] ==
          ["Left Target, All Target Colors;Left Target, Blue", ""]
    @test b[3].event isa Regex && only(b[3].next)[2] == (0.2, 1.0)
    # prefix of the marker values
    p = import_bins(f; prefix = "S")[3].event
    @test all(occursin.(p, ["S111", "S 112", "S0111"]))
    @test !any(occursin.(p, ["R111", "111", "S1111", "S113", "xS111"]))
    @test all(occursin.(b[3].event, ["111", "S 112", "R111"])) &&
          !occursin(b[3].event, "S211")
    @test occursin(import_bins(f; prefix = "a.b")[3].event, "a.b111")
    @test !occursin(import_bins(f; prefix = "a.b")[3].event, "axb111")

    # other rules: the rule of bin 3 is replaced
    r3 = ".{111;112}{t<200-1000>201}"
    txt = read(f, String)
    @test count(r3, txt) == 1
    function rule(r)
        write(tmp, replace(txt, r3 => r))
        return import_bins(tmp; prefix = "s")[3]
    end
    re(x) = Regex("^s[ 0]*(?:$x)\$")
    @test repr(rule("{1}{2}.{3-5}{6}")) ==
          "bin(\"Left Target, Blue\", $(repr(re("3|4|5"))); prev = ($(repr(re(1))), $(repr(re(2)))), next = $(repr(re(6))))"
    x = rule("{~1;~2}.{3}{t<200-800>~4;~5}")
    @test isempty(x.prev) && only(x.not_prev) == (re("1|2"), nothing)
    @test isempty(x.next) && only(x.not_next) == (re("4|5"), (0.2, 0.8))
    x = rule(".{3}{~4}{t<200-800>5}")
    @test only(x.not_next) == (re(4), nothing) && only(x.next) == (re(5), (0.2, 0.8))
    # negated event in a sequence: any other event
    x = rule(".{3}{~4}{5}")
    @test isempty(x.not_next) && x.next[2] == (re(5), nothing)
    @test occursin(x.next[1][1], "s5") && !occursin(x.next[1][1], "s4")
    @test only(rule("{*}.{3}").prev)[1] == r""
    # ignored: artifact flags, reaction times
    x = rule(".{111;112:f<0>}{t<200-1000>201:rt<\"a b\">}")
    @test repr(x) == repr(bin(x.name, re("111|112"); next = re(201) => (0.2, 1)))
    for r in (
        ".{1:f<1>}", ".{1}{2:wa<3>}", ".{1}{2;~3}", ".{1}{t<200-500>~2}{t<200-900>~3}",
        ".{5-1}",
        "{1}.{~*}", ".{t<1-2>1}", ".{1}{2;t<200-500>3}", ".{}", ".{a}", "{1}.{2}.{3}",
        "{1}{2}",
    )
        @test_throws ArgumentError rule(r)
    end
    # names: missing or repeated description
    write(
        tmp,
        replace(
            txt,
            "Left Target, Blue\n" => "",
            "Right Target, Blue" => "Left Target, Pink",
        ),
    )
    @test [y.name for y in import_bins(tmp)][3:5] ==
          ["bin 3", "Left Target, Pink", "Left Target, Pink (bin 5)"]
    @test_throws ArgumentError import_bins("x.txt")
    @test_throws ArgumentError import_bins(
        joinpath(testfiles_path, "events", "eeg-test-besa.evt"),
    )
end

@info "Test: import of ERPLAB event lists and ERPsets"
let f_txt = joinpath(testfiles_path, "events", "events-test-erplab.txt"),
    f_set = joinpath(testfiles_path, "eeg", "eeg-test-erplab.set"),
    f_el = joinpath(testfiles_path, "eeg", "eeg-test-erplab-elist.set"),
    f_erp = joinpath(testfiles_path, "eeg", "avg-test-erplab.erp"), tmp = tempname()

    # text file: 640 events in 16 bins (each in one before and one after artifact rejection)
    t = import_markers(f_txt)
    @test DataFrames.nrow(t) == 640
    @test names(t)[6:end] == ["bins", "flag", "enable", "bepoch"]
    @test t.start[1:3] == [1.6416, 10.7695, 15.0752] && all(iszero, t.length)
    @test t.value[1:4] == ["202", "202", "79", "201"] && all(==("stim"), t.type)
    @test t.bins[1:3] == ["", "", "Cars, Correct after AR;Cars, Correct before AR"]
    # tabs in the descriptions; numbers of events as in the header of the file
    b = NA._bins(t)
    @test [count(x -> n in x, b) for n in NA._bin_names(t)[1:4]] == [38, 53, 49, 65]
    @test count(x -> "Scrambled Cars, Correct before AR" in x, b) == 61
    # flags: 101, 111 and 1001 (binary)
    @test [count(==(x), t.flag) for x in (0, 5, 7, 9)] == [591, 42, 5, 2]
    # edited copy: pause, label, duration, user flag, no bins
    l = readlines(f_txt)
    k = findfirst(startswith("1  "), l)
    l[k] = "1\t0\t-99\tboundary\t1.6416\t0.00\t0.0\t00000000 00000000\t1\t[ ]"
    l[k + 1] = "2\t0\t12\tgo left\t10.7695\t0.00\t250.0\t00000010 00000001\t0\t[ ]"
    write(tmp, join(l[[1:20; findfirst(startswith("# item"), l):(k + 1)]], "\n"))
    x = import_markers(tmp)
    @test names(x)[6:end] == ["flag", "enable", "codelabel"]
    @test x.type == ["boundary", "stim"] && x.value == ["boundary", "12"]
    @test x.length == [0, 0.25] && x.flag == [0, 0x0201] && x.enable == [1, 0]
    @test x.codelabel == ["boundary", "go left"]
    write(tmp, join([l[1:(k - 1)]; "1\t0\tx"], "\n"))
    @test_throws ArgumentError import_markers(tmp)
    write(tmp, join(l[1:(k - 1)], "\n"))
    @test_throws ArgumentError import_markers(tmp)

    # epoched dataset: bins, flags and onsets of the time-locking events
    e = import_set(f_set)
    @test nepochs(e) == 240 && e.epochs.condition[1:4] == ["79", "73", "75", "112"]
    @test e.epochs.bins[[1, 4]] == ["Cars, Correct", "Scrambled Faces, Correct"]
    @test epoch_conditions(e) ==
          [
        "Cars, Correct",
        "Scrambled Faces, Correct",
        "Faces, Correct",
        "Scrambled Cars, Correct",
    ]
    @test length.([get_epochs(e; condition = c) for c in epoch_conditions(e)]) ==
          [53, 65, 61, 61]
    @test e.markers.value[1:2] == ["79", "201"] && e.markers.bins[2] == ""
    @test !any(in(names(e.markers)), ("bini", "binlabel", "codelabel"))
    in_b = findall(!isempty, NA._bins(t))
    first_b = [k for k in in_b if any(endswith("Correct before AR"), b[k])]
    # (4 decimal places in the text file)
    @test maximum(abs, e.epochs.onset .- t.start[first_b] .- e.epoch_time[1]) < 1e-4
    @test e.epochs.flag == t.flag[first_b] && count(>(0), e.epochs.flag) == 49
    # flagged epochs are not marked as rejected in this dataset (EEG.reject is empty)
    @test !any(e.epochs.reject)
    write(tmp, "")
    open(tmp, "w") do io
        redirect_stdout(io) do
            return with_prefs(() -> import_set(f_set); verbose = true)
        end
    end
    @test occursin("49 epochs with artifact flags of ERPLAB", read(tmp, String))

    # continuous dataset: the bins are only in the event list (EEG.EVENTLIST)
    c = import_set(f_el)
    @test c.markers.bins[1:3] == ["", "", "Cars, Correct"]
    @test sort(bin_table(c).events) == [5, 8, 9, 11]
    @test c.markers.type[end] == "boundary" && c.markers.value[end] == "boundary"
    @test names(c.markers) == names(import_set(f_el).markers)
    # epochs of the bins are those of ERPLAB
    ec = epoch(c; bins = :all, offset = 0.2, ep_len = 1)
    n = nepochs(ec)
    @test ec.epochs.bins == e.epochs.bins[1:n]

    # ERPset: 4 bins and 5 difference waves
    a = import_erpset(f_erp)
    @test length(a) == 9 && all(x -> size(x.data) == (35, 256, 1), a)
    @test [x.epochs.condition[1] for x in a[[1, 2, 5]]] ==
          ["Faces, Correct", "Cars, Correct", "Faces minus Cars"]
    @test [x.header.recording[:nave] for x in a] == [52, 38, 49, 52, 90, 101, 90, 101, 191]
    @test all(x -> x.header.recording[:data_type] == "avg", a)
    @test occursin("Rejected epochs: 9", a[1].header.notes)
    @test a[1].epoch_time ≈ e.epoch_time && isnan(a[1].epochs.onset[1])
    @test a[1].header.recording[:reference] == "common"
    @test !isempty(a[1].history) && a[1].history !== a[2].history
    i = [findfirst(==(l), a[1].locs.label) for l in labels(e)]
    @test Matrix(a[1].locs[i, [:loc_x, :loc_y, :loc_z]]) ≈
          Matrix(e.locs[:, [:loc_x, :loc_y, :loc_z]])
    # the averages and standard errors are those of the epochs without artifacts
    e.epochs.reject[(e.epochs.flag .& 0xff) .> 0] .= true
    se = import_erpset(f_erp; sem = true)
    @test length(se) == 4 && occursin("standard error", se[1].header.notes)
    i = [findfirst(==(l), labels(a[1])) for l in labels(e)]
    for k = 1:4
        m = average_epochs(e; condition = a[k].epochs.condition[1])
        @test m.header.recording[:nave] == a[k].header.recording[:nave]
        @test m.data[:, :, 1] ≈ a[k].data[i, :, 1]
        s = NA.Statistics.std(m.data[:, :, 2:end]; dims = 3)
        @test s ./ sqrt(nepochs(m) - 1) ≈ se[k].data[i, :, :]
    end
    @test avg_diff(a[1], a[2]).data ≈ a[5].data
    # polar coordinates of the electrodes: on the same side of the head as the Cartesian ones
    for o in (a[1], e), (c, x) in ((:loc_x, cosd), (:loc_y, sind))
        l = o.locs
        @test nrow(l) >= 3
        @test sign.(round.(l.loc_radius .* x.(l.loc_theta); digits = 6)) ==
              sign.(round.(l[!, c]; digits = 6))
    end
    i_po = findfirst(==("PO7"), e.locs.label)
    @test e.locs.loc_theta[i_po] ≈ 234.108 && e.locs.loc_theta_sph[i_po] ≈ -125.892
    # selected bins
    @test import_erpset(f_erp; bin = 5)[1].data == a[5].data
    x = import_erpset(f_erp; bin = ["Faces minus Cars", "Faces, Correct"])
    @test [y.data for y in x] == [a[5].data, a[1].data]
    @test_throws ArgumentError import_erpset(f_erp; bin = 10)
    @test_throws ArgumentError import_erpset(f_erp; bin = "Faces")
    @test_throws ArgumentError import_erpset(f_erp; bin = 5, sem = true)
    @test_throws ArgumentError import_erpset(f_set)
    @test_throws ArgumentError import_erpset("no_such_file.erp")
    @test detect_format(f_erp) === :erplab
    @test import_recording(f_erp).data == a[1].data

    # edited copies: one bin without a name, current source density, spectra, not an ERPset
    d = NA._matread(f_erp)["ERP"]
    d = Dict{String, Any}(
        k => d[k] for k in ("srate", "xmin", "bindata", "nchan", "ntrials")
    )
    d["bindata"] = d["bindata"][:, :, 1]
    f_tmp = tmp * ".erp"
    save_erp(kv...) =
        NA.MAT.matwrite(f_tmp, Dict("ERP" => merge(d, Dict{String, Any}(kv...))))
    save_erp()
    x = only(import_erpset(f_tmp))
    @test x.epochs.condition == ["bin 1"] && labels(x)[[1, 35]] == ["ch_1", "ch_35"]
    @test x.data == a[1].data && x.header.recording[:nave] == 52
    @test_throws ArgumentError import_erpset(f_tmp; sem = true)
    save_erp("datatype" => "CSD")
    x = only(import_erpset(f_tmp))
    @test unique(x.header.recording[:channel_type]) == ["csd"]
    @test unique(x.header.recording[:unit]) == ["μV/m²"]
    save_erp("datatype" => "TFFT")
    @test_throws ArgumentError import_erpset(f_tmp)
    NA.MAT.matwrite(f_tmp, Dict("x" => 1.0))
    @test_throws ArgumentError import_erpset(f_tmp)

    # epochs beginning at their events (rounding errors of the times)
    m_e = DataFrame(:start => (0:299) .* 0.7, :bins => "a", :flag => 1:300)
    b_e, fl_e, o_e = NA._elist_epochs((; time = 1.0:300), m_e, 300, 70, 100, 0.0)
    @test all(==("a"), b_e) && fl_e == 1:300 && o_e == 1:300

    # names of the bins
    @test NA._elist_names(
        ["a;b", " a\tb ", "", "\"\"", "a b", "79"],
        [[7], Int64[]],
        ["79"],
    ) ==
          ["a,b", "a b", "bin 3", "bin 4", "a b (bin 5)", "79 (bin 6)", "bin 7"]
    @test NA._elist_codes.(["B2(79)", "B1,12(5)", "79", "B1(5)/B2(6)", "a(1)"]) ==
          ["79", "5", "79", "5/6", "a(1)"]
end

@info "Test: _matread()"
# written by SciPy: texts in UTF-8, their size is the number of characters
f_sci = joinpath(testfiles_path, "eeg", "mat-test-scipy.mat")
@test_throws DimensionMismatch NA.MAT.matread(f_sci)
m_sci = NA._matread(f_sci)["EEG"]
@test m_sci["setname"] == "zażółć" && m_sci["comments"] == "汉字 ASCII"
@test m_sci["ascii"] == "plain" && vec(m_sci["cells"]) == ["é", "b", 3.0]
@test m_sci["data"] == [0 1 2; 3 4 5]
@test isnothing(
    NA._mat5_utf8(read(joinpath(testfiles_path, "eeg", "eeg-test-1channel.set"))),
)

@info "Test: import_stl()"
# binary STL written from the ICBM152 scalp (cm): each triangle with its own vertices and
# its facet normal, every other triangle with the winding opposite to its normal; identical
# vertices are merged into a closed surface with outward normals
srf_ref = import_bst_surf(joinpath(testfiles_path, "mesh", "tess_head.mat"))
f_bstl = joinpath(tmp, "head.stl")
open(f_bstl, "w") do io
    write(io, zeros(UInt8, 80), htol(UInt32(size(srf_ref.faces, 1))))
    for (j, t) in enumerate(eachrow(srf_ref.faces))
        a, b, c = (srf_ref.vertices[k, :] ./ 10 for k in t)
        nrm = NA.LinearAlgebra.normalize(NA.LinearAlgebra.cross(b - a, c - a))
        foreach(
            x -> write(io, htol(Float32(x))),
            [nrm; a; (iseven(j) ? (c, b) : (b, c))...],
        )
        write(io, UInt16(0))
    end
end
srf = import_stl(f_bstl; unit = :cm, frame = :head)
@test size(srf.vertices) == size(srf_ref.vertices) && size(srf.faces) == size(srf_ref.faces)
@test srf.frame === :head && srf.header[:file_type] == "STL (binary)" && isempty(srf.values)
@test sortslices(srf.vertices; dims = 1) ≈ sortslices(srf_ref.vertices; dims = 1) atol =
    1e-4
# every edge is shared by two triangles, in opposite directions (closed, consistent winding)
edg = [(t[i], t[mod1(i + 1, 3)]) for t in eachrow(srf.faces) for i = 1:3]
@test allunique(edg) && Set(reverse.(edg)) == Set(edg)
# signed volume > 0: normals point outwards
sv = sum(eachrow(srf.faces)) do t
    a, b, c = (srf.vertices[k, :] for k in t)
    return NA.LinearAlgebra.dot(a, NA.LinearAlgebra.cross(b, c)) / 6
end
@test sv > 0
@test import_stl(f_bstl).vertices ≈ srf.vertices ./ 10
# ASCII STL: tetrahedron; one triangle with a winding opposite to its normal (reversed), one
# degenerate triangle (removed)
f_stl = joinpath(tmp, "tetra.stl")
open(f_stl, "w") do io
    println(io, "solid tetra")
    for (n, tri) in (
        ((0, 0, -1), ((0, 0, 0), (0, 1, 0), (1, 0, 0))),
        ((0, -1, 0), ((0, 0, 0), (1, 0, 0), (0, 0, 1))),
        ((-1, 0, 0), ((0, 0, 0), (0, 1, 0), (0, 0, 1))),   # wrong winding
        ((1, 1, 1), ((1, 0, 0), (0, 1, 0), (0, 0, 1))),
        ((0, 0, 1), ((1, 0, 0), (1, 0, 0), (0, 0, 1))),    # degenerate
    )
        println(io, "  facet normal $(n[1]) $(n[2]) $(n[3])")
        println(io, "    outer loop")
        foreach(v -> println(io, "      vertex $(v[1]) $(v[2]) $(v[3])"), tri)
        println(io, "    endloop")
        println(io, "  endfacet")
    end
    return println(io, "endsolid tetra")
end
srf = import_stl(f_stl; unit = :m)
@test size(srf.vertices) == (4, 3) && size(srf.faces) == (4, 3)
@test srf.header[:file_type] == "STL (ASCII)" && maximum(srf.vertices) == 1000.0
edg = [(t[i], t[mod1(i + 1, 3)]) for t in eachrow(srf.faces) for i = 1:3]
@test allunique(edg) && Set(reverse.(edg)) == Set(edg)
@test_throws ArgumentError import_stl(joinpath(tmp, "no_such_file.stl"))
@test_throws ArgumentError import_stl(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
@test_throws ArgumentError import_stl(f_stl; unit = :km)
@test_throws ArgumentError import_stl(f_stl; frame = :xyz)
write(joinpath(tmp, "empty.stl"), "solid x\nendsolid x\n")
@test_throws ArgumentError import_stl(joinpath(tmp, "empty.stl"))

@info "Test: import_surf()"
# fsaverage scalp (MNE-Python BEM surface, ico-5): closed, outward normals; c_ras = 0
srf = import_surf(joinpath(testfiles_path, "mesh", "outer_skin.surf"))
@test size(srf.vertices) == (10242, 3) && size(srf.faces) == (20480, 3)
@test srf.frame === :ras && srf.header[:c_ras] == zeros(3) && isempty(srf.values)
@test srf.header[:volume_dim] == [256, 256, 256] && srf.header[:voxel_size] == ones(3)
@test round.(vec(maximum(srf.vertices; dims = 1)); digits = 1) == [85.9, 90.2, 104.9]
edg = [(t[i], t[mod1(i + 1, 3)]) for t in eachrow(srf.faces) for i = 1:3]
@test allunique(edg) && Set(reverse.(edg)) == Set(edg)
sv = sum(eachrow(srf.faces)) do t
    a, b, c = (srf.vertices[k, :] for k in t)
    return NA.LinearAlgebra.dot(a, NA.LinearAlgebra.cross(b, c)) / 6
end
@test sv > 0
@test import_surf(joinpath(testfiles_path, "mesh", "outer_skin.surf"); tkr = true).frame ===
      :tkr
# file without volume geometry
srf = import_surf(joinpath(testfiles_path, "mesh", "sample-outer_skin.surf"))
@test srf.frame === :tkr && isnothing(srf.header[:c_ras])
# edited copies of the fsaverage scalp: c_ras = [1, 2, 3], useRealRAS, wrong magic number
srf0 = import_surf(joinpath(testfiles_path, "mesh", "outer_skin.surf"))
b_srf = read(joinpath(testfiles_path, "mesh", "outer_skin.surf"))
b_srf = [
    b_srf[1:(first(findfirst(codeunits("cras "), b_srf)) - 1)];
    codeunits("cras   = 1 2 3\n")
]
f_srf = joinpath(tmp, "lh.test")
write(f_srf, b_srf)
srf = import_surf(f_srf)
@test srf.frame === :ras && srf.header[:c_ras] == [1, 2, 3] && srf.faces == srf0.faces
@test srf.vertices ≈ srf0.vertices .+ [1 2 3] &&
      endswith(srf.header[:volume_file], "T1.mgz")
srf = import_surf(f_srf; tkr = true)
@test srf.frame === :tkr && srf.vertices == srf0.vertices
# the flag (Int32) precedes the length of the geometry tag (Int32) and "valid"
b_srf[first(findfirst(codeunits("valid"), b_srf)) - 5] = 1
write(f_srf, b_srf)
srf = import_surf(f_srf; tkr = true)
@test srf.frame === :ras && srf.vertices == srf0.vertices && srf.header[:use_real_ras]
b_srf[3] = 0xff
write(f_srf, b_srf)
@test_throws ArgumentError import_surf(f_srf)
@test_throws ArgumentError import_surf(joinpath(tmp, "no_such_file"))
@test_throws ArgumentError import_surf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))

@info "Test: import_curv()"
# fsaverage (MNE-Python): sulcal depth of the left hemisphere, new curv format
sulc = import_curv(joinpath(testfiles_path, "mesh", "lh.sulc"))
@test length(sulc) == 163842
@test sulc[1] == Float64(reinterpret(Float32, 0xbf356d66))
@test round.(extrema(sulc); digits = 3) == (-1.882, 1.779)
@test length(import_curv(joinpath(testfiles_path, "mesh", "lh.curv"))) == 163842
# old format (3-byte counts, Int16 / 100); new format with 2 values per vertex
f_curv = joinpath(tmp, "rh.sulc")
open(f_curv, "w") do io
    write(io, UInt8[0, 0, 4, 0, 0, 4])
    return foreach(x -> write(io, hton(Int16(x))), [100, -250, 0, 7])
end
@test import_curv(f_curv) == [1.0, -2.5, 0.0, 0.07]
f_curv2 = joinpath(tmp, "curv2")
open(f_curv2, "w") do io
    write(io, UInt8[0xff, 0xff, 0xff], hton(Int32(2)), hton(Int32(0)), hton(Int32(2)))
    return foreach(x -> write(io, hton(Float32(x))), 1:4)
end
@test_throws ArgumentError import_curv(f_curv2)
@test_throws ArgumentError import_curv(joinpath(tmp, "no_such_file"))
@test_throws ArgumentError import_curv(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))

@info "Test: import_inflated()"
f_infl = joinpath(testfiles_path, "mesh", "lh.inflated")
infl = import_inflated(f_infl)
raw = import_surf(f_infl; tkr = true)
@test size(infl.vertices) == (163842, 3) && size(infl.faces) == (327680, 3)
@test infl.frame === :unknown && infl.header[:hemisphere] == "lh"
@test infl.header[:surface_type] == "inflated"
@test sort(collect(keys(infl.values))) == [:curv, :sulc] && vec(infl.values[:sulc]) == sulc
# left hemisphere shifted to x <= 0; y, z and the triangles unchanged
@test maximum(infl.vertices[:, 1]) == 0
@test infl.header[:offset] ≈ -41.509 atol = 1e-3
@test infl.vertices[:, 1] ≈ raw.vertices[:, 1] .+ infl.header[:offset]
@test infl.vertices[:, 2:3] == raw.vertices[:, 2:3] && infl.faces == raw.faces
infl = import_inflated(f_infl; values = false, offset = false)
@test isempty(infl.values) && infl.vertices == raw.vertices && infl.header[:offset] == 0
# right hemisphere: shifted to x >= 0; values with another number of vertices not added
cp(f_infl, joinpath(tmp, "rh.inflated"); force = true)
infl = import_inflated(joinpath(tmp, "rh.inflated"))
@test minimum(infl.vertices[:, 1]) == 0 && infl.header[:hemisphere] == "rh"
@test isempty(infl.values)
# hemisphere unknown: no offset, no values
cp(f_infl, joinpath(tmp, "test.inflated"); force = true)
infl = import_inflated(joinpath(tmp, "test.inflated"))
@test infl.header[:hemisphere] == "" && infl.header[:offset] == 0 && isempty(infl.values)

# every edge shared by two triangles in opposite directions, positive signed volume
function _closed_outward(s)
    e = [(t[i], t[mod1(i + 1, 3)]) for t in eachrow(s.faces) for i = 1:3]
    return allunique(e) && Set(reverse.(e)) == Set(e) &&
           NA._mesh_signed_volume(s.vertices, s.faces) > 0
end

@info "Test: import_simnibs()"
# SimNIBS 4.6.0 tDCS of ernie (F3 → F4, 2 mA), reduced: volumes cropped to 16³ voxels around the
# maximum of magnE, surface patches around the maximum of E.magn of each hemisphere, no head mesh
d_sim = joinpath(testfiles_path, "stimulation", "simnibs-test-tdcs")
sim = import_simnibs(d_sim)
@test sim.header[:program] == "SimNIBS" && sim.header[:version] == "4.6.0"
@test sim.header[:simulation] == "ernie_TDCS_1_scalar" && sim.header[:type] == "TDCS"
@test sim.header[:subject] == "m2m_ernie" && sim.header[:anisotropy] == "scalar"
cond = sim.header[:conductivity]
@test cond[cond.tissue .== "GM", :conductivity] == [0.275] &&
      cond[cond.tissue .== "Scalp", :tag] == [5]
# volumes: subject space, E with 3 components; maxima of the full volumes
@test sort(collect(keys(sim.volumes))) == [:E, :magnE]
vm = sim.volumes[:magnE]
@test size(vm.data) == (16, 16, 16, 1) && size(sim.volumes[:E].data) == (16, 16, 16, 3)
@test vm.frame === :ras && vm.header[:quantity] === :magnE && vm.header[:unit] == "V/m"
@test vm.header[:space] === :subject && vm.header[:simulation] == "ernie_TDCS_1_scalar"
@test maximum(vm.data) ≈ 0.48433977f0
# surface: both hemispheres (left first), fields with units
srf = sim.surface
@test srf.frame === :ras && size(srf.vertices, 1) == 761 + 792 &&
      size(srf.faces, 1) == 1396 + 1457
@test sort(collect(keys(srf.values))) == [:E_angle, :E_magn, :E_normal, :v]
@test srf.header[:units][:E_magn] == "V/m" && srf.header[:units][:E_angle] == "rad"
@test srf.header[:units][:v] == "V"
@test maximum(srf.values[:E_magn][srf.header[:vertices][1]]) ≈ 0.46329197
@test maximum(srf.values[:E_magn][srf.header[:vertices][2]]) ≈ 0.44990855
@test all(0 .<= srf.values[:E_angle] .<= π)
# montage
@test sim.montage isa NA.NIBSMONTAGE && sim.montage.type === :tes
@test sim.montage.frame === :ras && sim.montage.cap == "EEG10-10_UI_Jurak_2007"
mt = sim.montage.elements
@test mt.label == ["F3", "F4"] && mt.channel == [1, 2] && mt.current == [2.0, -2.0]
@test mt.x ≈ [-44.97, 52.38] && mt.ydir_y ≈ [89.54, 89.87] && mt.shape == [:rect, :rect]
@test mt.width == [70.0, 70.0] && mt.height == [50.0, 50.0] &&
      mt.thickness[1] == [4.0, 1.0, 4.0]
# MNI space, selected fields, no surface
sim = import_simnibs(
    d_sim;
    space = :mni,
    fields = [:magnE],
    surface = false,
    sim = "ernie_TDCS_1_scalar",
)
@test collect(keys(sim.volumes)) == [:magnE] && isnothing(sim.surface)
@test sim.volumes[:magnE].frame === :mni && maximum(sim.volumes[:magnE].data) ≈ 0.44250217f0
@test isempty(import_simnibs(d_sim; fields = Symbol[], surface = false).volumes)
# errors: missing field, simulation, folder, invalid arguments
@test_throws ArgumentError import_simnibs(d_sim; space = :mni, fields = [:v])
@test_throws ArgumentError import_simnibs(d_sim; sim = "no_such_simulation")
@test_throws ArgumentError import_simnibs(d_sim; fields = [:x])
@test_throws ArgumentError import_simnibs(d_sim; space = :tkr)
@test_throws ArgumentError import_simnibs(joinpath(tmp, "no_such_folder"))
@test_throws ArgumentError import_simnibs(tmp)
# TMS: SimNIBS 4.6.0, Magstim 70 mm figure-8 coil over F3 (1 A/µs), reduced as above; the coil
# position is given by the matrix matsimnibs (centre, axes), the montage by the position on the scalp
d_tms = joinpath(testfiles_path, "stimulation", "simnibs-test-tms")
sim = import_simnibs(d_tms)
@test sim.header[:type] == "TMS" &&
      sim.header[:simulation] == "ernie_TMS_1-0001_Magstim_70mm_Fig8_scalar"
@test sim.montage.type === :tms && sim.montage.frame === :ras
mt = sim.montage.elements
@test mt.label == ["F3"] && mt.coil == ["Magstim_70mm_Fig8.ccd"] && mt.distance == [4.0] &&
      mt.didt == [1.0]
# scalp position = coil centre + distance × z axis of the coil (into the head): near the F3 electrode of tDCS
mtx = sim.montage.header[:matsimnibs][1]
@test [mt.x[1], mt.y[1], mt.z[1]] ≈ mtx[1:3, 4] .+ 4 .* mtx[1:3, 3]
@test hypot(mt.x[1] + 44.97, mt.y[1] - 79.54, mt.z[1] - 58.14) < 1
@test maximum(sim.volumes[:magnE].data) ≈ 1.8528082f0
@test size(sim.surface.vertices, 1) == 609 + 466
@test maximum(sim.surface.values[:E_magn][sim.surface.header[:vertices][1]]) ≈ 1.7300912
@test maximum(sim.surface.values[:E_magn][sim.surface.header[:vertices][2]]) ≈ 0.5464279
@test nibs_protocol(; type = :iTBS, montage = sim.montage) isa NA.NIBSPROTOCOL
# SimNIBS session files (GUI): montages of the lists; tms.mat: an empty TDCS list and a TMS list
m_ses =
    import_simnibs(joinpath(testfiles_path, "stimulation", "simnibs-test-session-tdcs.mat"))
@test m_ses isa NA.NIBSMONTAGE && m_ses.type === :tes && m_ses.frame === :ras
@test m_ses.elements.label == ["F3", "F4"] && m_ses.elements.current == [2.0, -2.0]
@test m_ses.header[:list] == 1 && m_ses.header[:type] == "TDCS" &&
      m_ses.header[:subject] == "m2m_ernie"
@test m_ses.header[:conductivity][2, :tissue] == "GM"
f_tms = joinpath(testfiles_path, "stimulation", "simnibs-test-session-tms.mat")
m_ses = import_simnibs(f_tms)
@test m_ses.type === :tms && m_ses.header[:list] == 2 && m_ses.elements.label == ["F3"]
@test m_ses.elements.coil == ["Magstim_70mm_Fig8.ccd"] && m_ses.elements.didt == [1.0]
# same coil position as the simulation
@test [m_ses.elements.x[1], m_ses.elements.y[1], m_ses.elements.z[1]] ≈
      [mt.x[1], mt.y[1], mt.z[1]]
@test import_simnibs(f_tms; list = 2).type === :tms
@test_throws ArgumentError import_simnibs(f_tms; list = 1)
@test_throws ArgumentError import_simnibs(f_tms; list = 3)
@test_throws ArgumentError import_simnibs(
    joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"),
)

@info "Test: import_simnibs_head()"
# head model of ernie (SimNIBS charm), reduced: a cylinder (radius 9 mm, height 32 mm) at the top
# of the head; triangles and volumes (mm³): calculated with SimNIBS (all parts of the surfaces)
d_head = joinpath(testfiles_path, "stimulation", "simnibs-test-head", "m2m_ernie")
head = import_simnibs_head(d_head; largest = false)
@test head.header[:subject] == "ernie" && head.header[:program] == "SimNIBS"
@test length(head.surfaces) == 5
for (name, nt, vol) in [
    (:white, 224, 181.324),
    (:grey, 866, 1052.762),
    (:csf, 1196, 2846.826),
    (:skull, 1284, 4168.732),
    (:scalp, 1392, 5643.832),
]
    s = head.surfaces[name]
    @test size(s.faces, 1) == nt && s.frame === :ras
    @test isapprox(NA._mesh_signed_volume(s.vertices, s.faces), vol; atol = 0.001)
    # all vertices are used; closed: each edge is used equally often in both directions
    @test sort(unique(s.faces)) == 1:size(s.vertices, 1)
    e = [(t[i], t[mod1(i + 1, 3)]) for t in eachrow(s.faces) for i = 1:3]
    @test sort(e) == sort(reverse.(e))
end
@test head.surfaces[:skull].header[:surface] == "outer_skull"
# segmentation in the same coordinates: vertices of the surfaces in its box; tissues
seg = head.segmentation
@test size(seg.data) == (22, 36, 22, 1) && seg.frame === :ras
@test sort(unique(seg.data)) == [0, 1, 2, 3, 5, 7, 8, 9]
vox = round.(Int64, mm2vox(seg, head.surfaces[:scalp].vertices))
@test all(1 .<= vox .<= [22 36 22])
@test head.tissues.tag[1:3] == 1:3 && head.tissues.tissue[7] == "Compact bone"
@test head.tissues.color[3] ≈ NA.GLMakie.RGBf(104 / 255, 163 / 255, 1)
# largest part only: white matter has two parts
head = import_simnibs_head(d_head; surfaces = [:white], segmentation = false, frame = :mni)
@test collect(keys(head.surfaces)) == [:white] && isnothing(head.segmentation)
@test size(head.surfaces[:white].faces, 1) == 172 && head.surfaces[:white].frame === :mni
@test _closed_outward(head.surfaces[:white])
# segmentation only: the mesh is not read
head = import_simnibs_head(d_head; surfaces = Symbol[])
@test isempty(head.surfaces) && head.segmentation isa NA.MRI
# mesh file without a segmentation and label file
f_msh = joinpath(tmp, "test.msh")
cp(joinpath(d_head, "ernie.msh"), f_msh; force = true)
chmod(f_msh, 0o644)
head = import_simnibs_head(f_msh)
@test length(head.surfaces) == 5 && isnothing(head.segmentation)
@test head.header[:subject] == "test"
@test_throws ArgumentError import_simnibs_head(d_head; surfaces = [:pial])
@test_throws ArgumentError import_simnibs_head(d_head; frame = :tkr)
@test_throws ArgumentError import_simnibs_head(joinpath(tmp, "no_such_folder"))
@test_throws ArgumentError import_simnibs_head(joinpath(d_head, "final_tissues.nii.gz"))
# incomplete file, other Gmsh format, not a Gmsh file
b_msh = read(f_msh)
write(f_msh, b_msh[1:200_000])
@test_throws ArgumentError import_simnibs_head(f_msh)
write(f_msh, replace(b_msh[1:20], UInt8('2') => UInt8('4')), b_msh[21:end])
@test_throws ArgumentError import_simnibs_head(f_msh)
write(f_msh, "test")
@test_throws ArgumentError import_simnibs_head(f_msh)
# faces between the layers of two tetrahedra, node numbers that are not 1:n
xyz = [0.0 1 0 0 1; 0 0 1 0 1; 0 0 0 1 1]
tet = Int32[10 20; 20 30; 30 40; 40 50]
NA._msh_index!(tet, Int32[10, 20, 30, 40, 50])
@test tet == [1 2; 2 3; 3 4; 4 5]
fcs, sides = NA._tet_interfaces(xyz, tet, [1, 2], 3)
@test length(fcs) == 7 && count(==((1, 2)), sides) == 1
@test Set(fcs[findfirst(==((1, 2)), sides)]) == Set([2, 3, 4])
# electrode (layer of the air) on the head: not included
fcs, sides = NA._tet_interfaces(xyz, tet, [1, 3], 3)
@test length(fcs) == 4 && all(==((1, 3)), sides)

@info "Test: export_simnibs()"
# head model folder with the EEG cap (the cap file is only checked for existence)
d_m2m = joinpath(tmp, "m2m_test")
mkpath(joinpath(d_m2m, "eeg_positions"))
touch(joinpath(d_m2m, "eeg_positions", "EEG10-10_UI_Jurak_2007.csv"))
# round trip of a GUI session (coordinates, orientations, conductivities)
m_tdcs =
    import_simnibs(joinpath(testfiles_path, "stimulation", "simnibs-test-session-tdcs.mat"))
f_ses = joinpath(tmp, "ses-tdcs.mat")
@test isnothing(export_simnibs(f_ses, m_tdcs; subpath = d_m2m))
m2 = import_simnibs(f_ses)
@test m2.type === :tes && m2.frame === :ras && m2.header[:subject] == "m2m_test"
for c in [
    :label,
    :channel,
    :current,
    :x,
    :y,
    :z,
    :ydir_x,
    :ydir_y,
    :ydir_z,
    :shape,
    :width,
    :height,
    :thickness,
]
    @test m2.elements[!, c] == m_tdcs.elements[!, c]
end
@test m2.header[:conductivity] == m_tdcs.header[:conductivity]
mat = NA.MAT.matread(f_ses)
@test mat["type"] == "SESSION" && mat["fields"] == "eE" && mat["open_in_gmsh"] == 0
@test mat["map_to_vol"] == 1 && mat["map_to_MNI"] == 0 && mat["map_to_surf"] == 1
@test mat["subpath"] == d_m2m && mat["pathfem"] == joinpath(tmp, "ses-tdcs")
@test mat["eeg_cap"] == joinpath(d_m2m, "eeg_positions", "EEG10-10_UI_Jurak_2007.csv")
@test_throws ArgumentError export_simnibs(f_ses, m_tdcs; subpath = d_m2m)
# protocol, labels, channels with several electrodes, settings
hd = nibs_montage(; label = ["C3", "FC1", "FC5", "CP1", "CP5"],
    current = [2, -2, -2, -2, -2], channel = [1, 2, 2, 2, 2],
    shape = :ellipse, width = 12, height = 12, ydir = "Cz")
p_hd = nibs_protocol(;
    type = :tACS,
    montage = hd,
    duration = 600,
    frequency = 10,
    name = "HD tACS",
)
export_simnibs(f_ses, p_hd; subpath = d_m2m, pathfem = joinpath(tmp, "out"),
    fields = [:v, :magnE, :J],
    space = :both, surface = false, anisotropy = :vn,
    cond = DataFrame(:tag => [2], :conductivity => [0.3]), overwrite = true)
m2 = import_simnibs(f_ses)
@test m2.header[:name] == "HD tACS" && m2.header[:anisotropy] == "vn"
@test m2.elements.label == hd.elements.label && m2.elements.channel == [1, 2, 2, 2, 2]
@test m2.elements.current == [2.0, -2.0, -2.0, -2.0, -2.0] && all(isnan, m2.elements.x)
@test m2.elements.shape == fill(:ellipse, 5) && m2.elements.width == fill(12.0, 5)
cond = m2.header[:conductivity]
@test cond[cond.tag .== 2, :conductivity] == [0.3] &&
      cond[cond.tag .== 3, :conductivity] == [1.654]
mat = NA.MAT.matread(f_ses)
@test mat["fields"] == "veJ" && mat["map_to_MNI"] == 1 && mat["map_to_vol"] == 1 &&
      mat["map_to_surf"] == 0
@test mat["pathfem"] == joinpath(tmp, "out")
# TMS: 4×4 coil matrices of an imported session; labels with the handle direction
m_tms = import_simnibs(f_tms)
export_simnibs(f_ses, m_tms; subpath = d_m2m, overwrite = true)
m2 = import_simnibs(f_ses)
@test m2.type === :tms && m2.header[:matsimnibs] == m_tms.header[:matsimnibs]
@test [m2.elements.x m2.elements.y m2.elements.z] ≈
      [m_tms.elements.x m_tms.elements.y m_tms.elements.z]
@test m2.elements.didt == [1.0] && m2.elements.coil == ["Magstim_70mm_Fig8.ccd"]
t = nibs_montage(;
    type = :tms,
    label = ["C3", "C4"],
    ydir = ["CP3", "CP4"],
    coil = "Magstim_70mm_Fig8.ccd",
    didt = 50,
)
export_simnibs(f_ses, t; subpath = d_m2m, overwrite = true)
m2 = import_simnibs(f_ses)
@test m2.elements.label == ["C3", "C4"] && m2.elements.didt == [50.0, 50.0] &&
      m2.elements.distance == [4.0, 4.0]
# errors
@test_throws ArgumentError export_simnibs(joinpath(tmp, "ses.txt"), hd; subpath = d_m2m)
@test_throws ArgumentError export_simnibs(
    f_ses,
    hd;
    subpath = d_m2m,
    overwrite = true,
    fields = [:x],
)
@test_throws ArgumentError export_simnibs(
    f_ses,
    hd;
    subpath = d_m2m,
    overwrite = true,
    fields = Symbol[],
)
@test_throws ArgumentError export_simnibs(
    f_ses,
    hd;
    subpath = d_m2m,
    overwrite = true,
    space = :tkr,
)
@test_throws ArgumentError export_simnibs(
    f_ses,
    hd;
    subpath = d_m2m,
    overwrite = true,
    anisotropy = :x,
)
@test_throws ArgumentError export_simnibs(
    f_ses,
    t;
    subpath = d_m2m,
    overwrite = true,
    fields = [:v],
)
@test_throws ArgumentError export_simnibs(
    f_ses,
    hd;
    subpath = d_m2m,
    overwrite = true,
    cond = DataFrame(:tag => [2]),
)
# TMS without the handle direction, coil model or dI/dt
@test_throws ArgumentError export_simnibs(
    f_ses,
    nibs_montage(; type = :tms, label = "C3", coil = "c.ccd");
    subpath = d_m2m,
    overwrite = true,
)
@test_throws ArgumentError export_simnibs(
    f_ses,
    nibs_montage(; type = :tms, label = "C3", ydir = "CP3");
    subpath = d_m2m,
    overwrite = true,
)
@test_throws ArgumentError export_simnibs(
    f_ses,
    nibs_montage(; type = :tms, label = "C3", ydir = "CP3", coil = "c.ccd", didt = NaN);
    subpath = d_m2m,
    overwrite = true,
)
# channels not numbered 1, 2, …; coordinates not in the space of the subject; cap not in the head model
@test_throws ArgumentError export_simnibs(
    f_ses,
    nibs_montage(; label = ["C3", "C4"], current = [1, -1], channel = [1, 3]);
    subpath = d_m2m,
    overwrite = true,
)
m_mni = nibs_montage(;
    label = ["a", "b"],
    current = [1, -1],
    x = [-40, 40],
    y = 0,
    z = 60,
    frame = :mni,
)
@test_throws ArgumentError export_simnibs(f_ses, m_mni; subpath = d_m2m, overwrite = true)
@test_throws ArgumentError export_simnibs(
    f_ses,
    nibs_montage(; anode = "C3", cathode = "C4", current = 1, cap = "other_cap");
    subpath = d_m2m,
    overwrite = true,
)

@info "Test: run_simnibs()"
@test_throws ArgumentError run_simnibs(
    hd;
    subpath = d_m2m,
    out_dir = joinpath(tmp, "out"),
    simnibs = joinpath(tmp, "no_such_simnibs"),
)
@test_throws ArgumentError run_simnibs(
    hd;
    subpath = d_m2m,
    out_dir = joinpath(tmp, "out"),
    space = :both,
)
@test_throws ArgumentError run_simnibs(
    hd;
    subpath = d_m2m,
    out_dir = joinpath(tmp, "out"),
    cpus = 0,
)

@info "Test: import_bst_surf()"
# ICBM152 2023b scalp: SCS (m, ALS) → head frame (mm, RAS); Brainstorm winding is reversed
srf = import_bst_surf(joinpath(testfiles_path, "mesh", "tess_head.mat"))
@test size(srf.vertices) == (1082, 3) && size(srf.faces) == (2160, 3)
@test srf.frame === :head && srf.header[:comment] == "head" && isempty(srf.values)
@test _closed_outward(srf)
# nose in front (+y), ears at ±x
@test round.(vec(maximum(srf.vertices; dims = 1))) == [88.0, 116.0, 149.0]
@test_throws ArgumentError import_bst_surf(
    joinpath(testfiles_path, "mesh", "subjectimage_T1.mat"),
)
@test_throws ArgumentError import_bst_surf(
    joinpath(testfiles_path, "mesh", "outer_skin.surf"),
)

@info "Test: import_bst_mri()"
f_bmri = joinpath(testfiles_path, "mesh", "subjectimage_T1.mat")
bmri = import_bst_mri(f_bmri)
@test size(bmri.data) == (193, 229, 193, 1) && bmri.frame === :head
@test bmri.header[:voxel_size] == ones(3) && bmri.header[:file_type] == "Brainstorm MRI"
# the voxel of the nasion of Brainstorm (MRI mm = 1-based index × voxel size) is at the
# nasion of import_landmarks() (same frame as the Brainstorm surfaces)
bmat = NA.MAT.matread(f_bmri)
lm_b = import_landmarks(f_bmri)
for (k, l) in ("NAS" => "nasion", "LPA" => "lpa", "RPA" => "rpa")
    ijk = vec(bmat["SCS"][k]) .- 1
    @test (bmri.affine * [ijk; 1])[1:3] ≈
          collect(lm_b[lm_b.label .== l, [:x, :y, :z]][1, :])
end
@test_throws ArgumentError import_bst_mri(joinpath(testfiles_path, "mesh", "tess_head.mat"))
@test_throws ArgumentError import_bst_mri(
    joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"),
)
@test_throws ArgumentError import_bst_mri(joinpath(tmp, "no_such_file.mat"))

@info "Test: import_ft_surf()"
# Colin27 3-layer BEM (dipoli): scalp, skull, brain; mm, no coordsys
srf = import_ft_surf(joinpath(testfiles_path, "mesh", "standard_bem.mat"))
@test length(srf) == 3 && [size(s.vertices, 1) for s in srf] == [500, 1000, 1500]
@test all(s -> s.frame === :unknown && s.header[:unit] === :mm, srf)
@test [s.header[:conductivity] for s in srf] ≈ [0.33, 0.004125, 0.33] atol = 1e-6
@test all(_closed_outward, srf)
@test all(
    s -> s.frame === :mni,
    import_ft_surf(joinpath(testfiles_path, "mesh", "standard_bem.mat"); frame = :mni),
)
# synthetic mesh: tetrahedron in m, CTF (ALS) head coordinates, inward winding, per-vertex value
f_ft = joinpath(tmp, "ft_mesh.mat")
NA.MAT.matwrite(
    f_ft,
    Dict(
        "mesh" => Dict(
            "pos" => [0.0 0 0; 0.1 0 0; 0 0.1 0; 0 0 0.1],
            "tri" => [1.0 2 3; 1 4 2; 1 3 4; 2 4 3],
            "unit" => "m",
            "coordsys" => "ctf",
            "curv" => [1.0, 2.0, 3.0, 4.0],
        ),
    ),
)
srf = import_ft_surf(f_ft)
@test length(srf) == 1 && srf[1].frame === :head && srf[1].header[:coord_system] == "ctf"
@test srf[1].vertices[2, :] ≈ [0.0, 100.0, 0.0] &&
      srf[1].vertices[3, :] ≈ [-100.0, 0.0, 0.0]
@test _closed_outward(srf[1]) && srf[1].values[:curv] == reshape([1.0, 2.0, 3.0, 4.0], :, 1)
srf = import_ft_surf(f_ft; unit = :mm, frame = :unknown)
@test srf[1].frame === :unknown && srf[1].vertices[2, :] ≈ [0.1, 0.0, 0.0]
@test_throws ArgumentError import_ft_surf(f_ft; unit = :km)
@test_throws ArgumentError import_ft_surf(f_ft; frame = :xyz)
@test_throws ArgumentError import_ft_surf(joinpath(testfiles_path, "mesh", "tess_head.mat"))

@info "Test: import_bem()"
# MNE-Python sample subject (reference values from mne.read_bem_solution, MNE 1.13)
# 3 layers + solution: MNE order head, skull, brain → innermost first, solution blocks reordered
bem = import_bem(joinpath(testfiles_path, "mesh", "sample-320-320-320-bem-sol.fif"))
@test length(bem.surfaces) == 3 && bem.frame === :tkr && bem.method === :linear
@test [s.header[:surface] for s in bem.surfaces] == ["inner_skull", "outer_skull", "scalp"]
@test bem.header[:surface_ids] == [1, 3, 4] && bem.conductivity == [0.3, 0.006, 0.3]
@test all(s -> size(s.vertices, 1) == 162 && size(s.faces, 1) == 320, bem.surfaces)
@test bem.surfaces[1].vertices[1, :] ≈
      [0.6140999612398446, -7.900900207459927, 102.72470116615295]
@test bem.surfaces[3].vertices[1, :] ≈
      [-1.3635000213980675, -0.8710999973118305, 115.84559828042984]
@test bem.surfaces[2].faces[1, :] == [1, 45, 43]
@test bem.surfaces[3].values[:normals][1, :] ≈
      [-0.028582070730491904, -0.06498447851084319, 0.997476858270622] atol = 1e-6
@test size(bem.solution) == (486, 486)
@test sum(bem.solution) ≈ 174.9599609375 rtol = 1e-6
@test bem.solution[1, 1:2] == [1.0249923467636108, -0.001957377651706338]
@test bem.solution[325, 325:326] == [0.025429273024201393, -0.00018424808513373137]
# 1 layer, no solution
bem = import_bem(joinpath(testfiles_path, "mesh", "sample-320-bem.fif"))
@test length(bem.surfaces) == 1 && isempty(bem.solution) && bem.conductivity == [0.3]
@test bem.surfaces[1].header[:surface] == "inner_skull"
@test bem.surfaces[1].vertices[6, :] ≈
      [19.889499992132187, -68.17799806594849, 77.85079628229141]
@test_throws ArgumentError import_bem(joinpath(tmp, "no_such_file.fif"))
@test_throws ArgumentError import_bem(joinpath(testfiles_path, "mesh", "outer_skin.surf"))
@test_throws ArgumentError import_bem(
    joinpath(testfiles_path, "mesh", "fsaverage-fiducials.fif"),
)
# conductivities given
@test import_bem(
    joinpath(testfiles_path, "mesh", "sample-320-bem.fif");
    conductivity = [0.33],
).conductivity == [0.33]

@info "Test: import_tri(), import_bem() (bem/ folder, surface files)"
# MNE ASCII triangles: nested tetrahedra (scaled 1, 2, 3), triangles clockwise (MNE-C):
# reoriented; with and without vertex/triangle numbers and normals
tet_v = [0.0 0 0; 1 0 0; 0 1 0; 0 0 1] .- 0.25
tet_f = [1 2 3; 1 4 2; 1 3 4; 2 4 3]
bem_dir = mkpath(joinpath(tmp, "bem"))
for (k, (n, numbered)) in
    enumerate((("inner_skull", true), ("outer_skull", false), ("outer_skin", true)))
    open(joinpath(bem_dir, "$n.tri"), "w") do io
        println(io, 4)
        for i = 1:4
            p = join(tet_v[i, :] .* k, " ")
            println(io, numbered ? "$i $p 0 0 1" : p)
        end
        println(io, 4)
        for i = 1:4
            println(io, (numbered ? "$i " : "") * join(tet_f[i, :], " "))
        end
    end
end
t = import_tri(joinpath(bem_dir, "inner_skull.tri"))
@test t.vertices == tet_v && t.faces == tet_f[:, [1, 3, 2]] && t.header[:reoriented]
@test t.frame === :tkr && t.values[:normals] == repeat([0.0 0 1], 4)
t = import_tri(joinpath(bem_dir, "outer_skull.tri"); frame = :head)
@test t.vertices == 2 .* tet_v && t.frame === :head && isempty(t.values)
write(joinpath(tmp, "bad.tri"), "4\n1 2\n")
@test_throws ArgumentError import_tri(joinpath(tmp, "bad.tri"))
@test_throws ArgumentError import_tri(joinpath(tmp, "no_such_file.tri"))
# bem/ folder: 3 layers (MNE default conductivities) or 1 layer
bem = import_bem(bem_dir)
@test [s.header[:surface] for s in bem.surfaces] == ["inner_skull", "outer_skull", "scalp"]
@test bem.conductivity == [0.3, 0.006, 0.3] && bem.header[:file_name] == bem_dir
@test length(bem.header[:files]) == 3 && isempty(bem.solution)
@test length(import_bem(bem_dir; layers = 1).surfaces) == 1
@test_throws ArgumentError import_bem(bem_dir; layers = 2)
@test_throws ArgumentError import_bem(tmp)
# crossing surfaces: imported with a warning (narrow outer skull, crosses the inner skull and the scalp)
bem_c = import_bem(bem_dir)
@test isempty(NA._bem_crossings(bem_c.surfaces))
bem_c.surfaces[2].vertices = bem_c.surfaces[2].vertices .* [0.3 1 1]
@test length(NA._bem_crossings(bem_c.surfaces)) == 2
@test occursin(
    "bem_repair",
    mktemp() do f, io
        v_old = NA.verbose
        NA.verbose = true
        try
            redirect_stdout(
                () -> redirect_stderr(() -> NA._bem_warn_crossings(bem_c), io),
                io,
            )
        finally
            NA.verbose = v_old
        end
        flush(io)
        read(f, String)
    end,
)
# surface files, innermost first; FreeSurfer .surf
f3 = joinpath.(bem_dir, ["inner_skull.tri", "outer_skull.tri", "outer_skin.tri"])
@test import_bem(f3; conductivity = [0.33, 0.0042, 0.33]).conductivity ==
      [0.33, 0.0042, 0.33]
@test_throws ArgumentError import_bem(f3[[2, 1, 3]])
@test_throws ArgumentError import_bem(f3[1:2])
bem = import_bem([joinpath(testfiles_path, "mesh", "outer_skin.surf")])
@test bem.surfaces[1].header[:surface] == "scalp" && bem.frame === :tkr
# not BEM surfaces (cortex)
@test_throws ArgumentError import_bem([joinpath(testfiles_path, "mesh", "lh.inflated")])
cp(joinpath(bem_dir, "inner_skull.tri"), joinpath(tmp, "lh.white.tri"); force = true)
@test_throws ArgumentError import_bem([joinpath(tmp, "lh.white.tri")])

@info "Test: import_trans()"
# MNE-Python sample subject (reference: mne.read_trans, MNE 1.13; m → mm)
T = import_trans(joinpath(testfiles_path, "mesh", "sample_audvis_raw-trans.fif"))
@test T ≈ [
    0.99930954 0.01275934 0.0348942 2.06991
    0.00998479 0.81240475 -0.58300853 11.30214
    -0.03578702 0.58295429 0.81171638 -27.55522
    0 0 0 1
] atol = 1e-5
@test import_trans(
    joinpath(testfiles_path, "mesh", "sample_audvis_raw-trans.fif");
    from = :tkr,
    to = :head,
) ≈ inv(T)
# several transforms: device → head, MRI → head
Tdh = import_trans(
    joinpath(testfiles_path, "mesh", "all-trans.fif");
    from = :device,
    to = :head,
)
@test Tdh[1:3, 4] ≈ [-6.12931, 0.06361, 64.74152] atol = 1e-4
@test import_trans(
    joinpath(testfiles_path, "mesh", "all-trans.fif");
    from = :tkr,
    to = :head,
) ≈ inv(T) atol = 1e-4
@test_throws ArgumentError import_trans(
    joinpath(testfiles_path, "mesh", "all-trans.fif");
    from = :device,
    to = :tkr,
)
@test_throws ArgumentError import_trans(
    joinpath(testfiles_path, "mesh", "all-trans.fif");
    from = :head,
    to = :head,
)
@test_throws ArgumentError import_trans(
    joinpath(testfiles_path, "mesh", "all-trans.fif");
    from = :mni,
)
@test_throws ArgumentError import_trans(
    joinpath(testfiles_path, "mesh", "fsaverage-fiducials.fif"),
)
@test_throws ArgumentError import_trans(joinpath(tmp, "no_such_file.fif"))

@info "Test: import_src()"
# small MNE-Python source spaces (NEURO-testing-data/FORMATS/FIF/source-spaces, reference values
# from mne.read_source_spaces, MNE 1.13; vertex numbers 1-based, mm)
src = import_src(joinpath(testfiles_path, "mesh", "mne-test-surf-src.fif"))
@test size(src.pos) == (36, 3) && src.spaces == [:lh, :rh] &&
      src.kind == [:surface, :surface]
@test src.space == [fill(1, 18); fill(2, 18)] && src.vertices[1:3] == [1, 2, 3] &&
      src.frame === :tkr
@test src.pos[1, :] ≈ [-29.197003692388535, -69.52133774757385, 40.47296568751335] atol =
    1e-4
@test src.pos[19, :] ≈ [31.519930809736252, -69.44847851991653, 42.515501379966736] atol =
    1e-4
@test src.normals[1, :] ≈ [0.9691943526268005, -0.20279982686042786, -0.1397661566734314] atol =
    1e-6
@test size(src.triangles[1]) == (32, 3) && src.triangles[1][1:2, :] == [18 16 17; 16 8 9]
@test src.triangles[2][1:2, :] == [18 16 14; 16 9 11]
@test src.header[:subject] == "sample" &&
      [s[:id] for s in src.header[:spaces]] == [101, 102]
@test repr(src) == "SOURCESPACE(36 sources, lh + rh, tkr)"
@test occursin("lh (surface): 18 sources, 32 triangles", repr(MIME("text/plain"), src))
# discrete points (grid in a sphere without an MRI)
src = import_src(joinpath(testfiles_path, "mesh", "mne-test-discrete-src.fif"))
@test size(src.pos, 1) == 163 && src.kind == [:discrete] &&
      src.vertices[1:3] == [104, 112, 113]
@test src.pos[1, :] ≈ [0.0, -50.0, -25.0] atol = 1e-4
@test isempty(src.triangles[1])
# volume grid inside the inner skull
src = import_src(joinpath(testfiles_path, "mesh", "mne-test-vol-src.fif"))
@test size(src.pos, 1) == 155 && src.spaces == [:volume] && src.kind == [:volume]
@test src.vertices[1:3] == [202, 203, 204]
@test src.pos[1, :] ≈ [-20.0, -60.0, -20.0] atol = 1e-4
@test src.header[:spaces][1][:shape] == [9, 10, 10]
@test src.header[:spaces][1][:vox2mm][1:3, 4] ≈ [-80.0, -100.0, -60.0] atol = 1e-4
@test_throws ArgumentError import_src(
    joinpath(testfiles_path, "mesh", "sample-320-bem.fif"),
)
@test_throws ArgumentError import_src(joinpath(tmp, "no_such_file.fif"))

@info "Test: import_stc()"
# MNE-Python source estimates of the test source spaces (NEURO-testing-data/FORMATS/STC,
# reference values from mne.read_source_estimate, MNE 1.13; vertex numbers 1-based)
src = import_src(joinpath(testfiles_path, "mesh", "mne-test-surf-src.fif"))
# both hemispheres (the right one loaded with the left one); left: 12 of 18 sources
stc = import_stc(
    joinpath(testfiles_path, "mesh", "mne-test-lh.stc"),
    src;
    measure = :current,
    units = "A·m",
)
@test size(stc.data) == (30, 1, 5) && stc.src.spaces == [:lh, :rh] &&
      stc.src.space == [fill(1, 12); fill(2, 18)]
@test stc.src.vertices[1:12] == [1, 2, 3, 5, 6, 8, 9, 11, 13, 14, 16, 18] &&
      stc.src.vertices[13:end] == 1:18
@test stc.time ≈ [-0.1, -0.09, -0.08, -0.07, -0.06] && stc.measure === :current &&
      stc.units == "A·m"
@test stc.data[1, 1, 1:2] ≈ [3.4558420014541014e-10, 8.216181623943442e-10]
@test stc.data[end, 1, 1:2] ≈ [-4.20857015903664e-10, -2.285353711828364e-10]
@test sum(stc.data) ≈ -1.2198071885904938e-08 rtol = 1e-6
@test stc.src.pos[2, :] == src.pos[2, :] && stc.src.pos[4, :] == src.pos[5, :]
@test all(t -> all(<=(12), t), eachrow(stc.src.triangles[1])) &&
      size(stc.src.triangles[2]) == (32, 3)
@test import_stc(joinpath(testfiles_path, "mesh", "mne-test-rh.stc"), src).data == stc.data
@test length(stc.header[:files]) == 2 && stc.header[:file_type] == "STC"
# w: first time point
w = import_stc(joinpath(testfiles_path, "mesh", "mne-test-rh.w"), src)
@test size(w.data) == (30, 1, 1) && w.time == [0.0] && w.data[:, 1, 1] ≈ stc.data[:, 1, 1]
@test w.data[1:2, 1, 1] ≈ [3.4558420014541014e-10, 4.463745761906779e-10]
# volume
vsrc = import_src(joinpath(testfiles_path, "mesh", "mne-test-vol-src.fif"))
vstc = import_stc(joinpath(testfiles_path, "mesh", "mne-test-vl.stc"), vsrc)
@test size(vstc.data) == (155, 1, 3) && vstc.src.vertices[1:3] == [202, 203, 204] &&
      vstc.time ≈ [0.0, 0.005, 0.01]
@test vstc.data[1, 1, :] ≈ [0.8333426117897034, -0.5904349684715271, -1.0560789108276367]
@test sum(vstc.data) ≈ -12.593268394470215 rtol = 1e-6
# a different source space, wrong file types
@test_throws ArgumentError import_stc(
    joinpath(testfiles_path, "mesh", "mne-test-vl.stc"),
    src,
)
@test_throws ArgumentError import_stc(
    joinpath(testfiles_path, "mesh", "mne-test-lh.stc"),
    vsrc,
)
@test_throws ArgumentError import_stc(
    joinpath(testfiles_path, "mesh", "mne-test-surf-src.fif"),
    src,
)
@test_throws ArgumentError import_stc(joinpath(tmp, "no_such_file.stc"), src)

@info "Test: export_stc()"
# the files of MNE-Python are written again byte by byte
d_stc = mktempdir()
f_stc = export_stc(joinpath(d_stc, "x-lh.stc"), stc; overwrite = true)
@test f_stc == joinpath.(d_stc, ["x-lh.stc", "x-rh.stc"])
@test read(f_stc[1]) == read(joinpath(testfiles_path, "mesh", "mne-test-lh.stc"))
@test read(f_stc[2]) == read(joinpath(testfiles_path, "mesh", "mne-test-rh.stc"))
stc2 = import_stc(f_stc[1], src)
@test stc2.data ≈ stc.data rtol = 1e-6
@test stc2.time ≈ stc.time && stc2.src.vertices == stc.src.vertices
f_w = export_stc(joinpath(d_stc, "x.w"), w)
@test read(f_w[1]) == read(joinpath(testfiles_path, "mesh", "mne-test-lh.w"))
@test read(f_w[2]) == read(joinpath(testfiles_path, "mesh", "mne-test-rh.w"))
f_v = export_stc(joinpath(d_stc, "v.stc"), vstc)
@test f_v == [joinpath(d_stc, "v-vl.stc")] &&
      read(f_v[1]) == read(joinpath(testfiles_path, "mesh", "mne-test-vl.stc"))
# one hemisphere: the other one is saved without vertices
stc_lh = NA.SOURCEESTIMATE(
    stc.data[stc.src.space .== 1, :, :],
    NA._src_subset(stc.src, stc.src.space .== 1),
    stc.time,
)
f_lh = export_stc(joinpath(d_stc, "lh_only.stc"), stc_lh)
@test filesize(f_lh[2]) == 16
@test import_stc(f_lh[1], src).data ≈ stc_lh.data rtol = 1e-6
@test_throws ArgumentError export_stc(joinpath(d_stc, "x-lh.stc"), stc)            # exists
@test_throws ArgumentError export_stc(joinpath(d_stc, "x.txt"), stc)
@test_throws ArgumentError export_stc(joinpath(d_stc, "y.w"), stc)                 # 5 time points
@test_throws ArgumentError export_stc(joinpath(d_stc, "y.w"), vstc)
stc_v = NA.SOURCEESTIMATE(repeat(stc.data; inner = (1, 3, 1)), stc.src, stc.time)
@test_throws ArgumentError export_stc(joinpath(d_stc, "y.stc"), stc_v)             # vector
stc_u = NA.SOURCEESTIMATE(stc.data[:, 1, 1:3], stc.src, [0.0, 0.01, 0.03])
@test_throws ArgumentError export_stc(joinpath(d_stc, "y.stc"), stc_u)             # uneven time

@info "Test: import_inv()"
# MNE-Python inverse operators of the test forward solution (60 channels: 20 mag, 20 grad, 20 EEG;
# SSP + EEG average reference; NEURO-testing-data/FORMATS/FIF/inverse, MNE 1.13)
ref_inv = NA.JSON.parsefile(joinpath(testfiles_path, "mesh", "mne-test-inv-reference.json"))
iop = import_inv(joinpath(testfiles_path, "mesh", "mne-test-loose-inv.fif"))
@test iop.labels == String.(ref_inv["names"]) && count(==("eeg"), iop.channel_type) == 20
@test iop.orientation === :free && iop.loose ≈ 0.2 && isnan(iop.depth) &&
      iop.frame === :head
@test size(iop.src.pos, 1) == 36 && size(iop.source_nn) == (108, 3) &&
      length(iop.sing) == 58
@test size(iop.whitener) == (58, 60) && size(iop.eigen_fields) == (58, 58) &&
      size(iop.eigen_leads) == (108, 58)
@test iop.sing[1:3] ≈ Float64.(ref_inv["inv"]["loose"]["sing"]) rtol = 1e-6
@test sum(iop.source_cov) ≈ ref_inv["inv"]["loose"]["source_cov_sum"] rtol = 1e-6
@test iop.header[:projs] == ["test-ssp", "Average EEG reference"] &&
      NA.LinearAlgebra.rank(iop.header[:proj]) == 58
@test repr(iop) == "INVERSE(60 channels, 36 sources, loose, head)"
@test occursin("depth weighting: yes", repr(MIME("text/plain"), iop))
iop = import_inv(joinpath(testfiles_path, "mesh", "mne-test-fixed-inv.fif"))
@test iop.orientation === :fixed && iop.loose == 0 && size(iop.source_nn) == (36, 3) &&
      length(iop.sing) == 36
iop = import_inv(joinpath(testfiles_path, "mesh", "mne-test-nodepth-inv.fif"))
@test iop.depth == 0 && isnothing(iop.header[:depth_prior])
@test_throws ArgumentError import_inv(
    joinpath(testfiles_path, "mesh", "mne-test-60ch-cov.fif"),
)
@test_throws ArgumentError import_inv(joinpath(tmp, "no_such_file.fif"))

@info "Test: export_inv()"
# round trip of the MNE-Python inverse operators and of inverse_operator() (also validated with
# read_inverse_operator() and apply_inverse() of MNE-Python 1.13: within 3e-7 of the files of MNE-Python)
d_x = randn(60, 5) .* 100
t_x = collect(0:4) ./ 1000
fwd_x = import_fwd(joinpath(testfiles_path, "mesh", "mne-test-meg-eeg-fwd.fif"))
nc_x = import_cov(joinpath(testfiles_path, "mesh", "mne-test-60ch-cov.fif"))
iop_l = import_inv(joinpath(testfiles_path, "mesh", "mne-test-loose-inv.fif"))
for iop in (
    iop_l,
    import_inv(joinpath(testfiles_path, "mesh", "mne-test-fixed-inv.fif")),
    inverse_operator(fwd_x, nc_x; ch = iop_l.labels, proj = iop_l.header[:proj]),
)
    f = joinpath(tmp, "x-inv.fif")
    export_inv(f, iop; overwrite = true)
    iop2 = import_inv(f)
    @test iop2.labels == iop.labels && iop2.orientation === iop.orientation &&
          iop2.src.vertices == iop.src.vertices
    @test iop2.sing ≈ iop.sing rtol = 1e-6
    for m in (:mne, :dspm, :sloreta)
        stc_x = NA._apply_inverse(iop, d_x, t_x; method = m, nave = 10).data
        @test NA._apply_inverse(iop2, d_x, t_x; method = m, nave = 10).data ≈ stc_x rtol =
            1e-5
    end
end
# projectors of the file kept; of inverse_operator(): its projector and the EEG average reference
export_inv(joinpath(tmp, "x-inv.fif"), iop_l; overwrite = true)
@test import_inv(joinpath(tmp, "x-inv.fif")).header[:projs] ==
      ["test-ssp", "Average EEG reference"]
export_inv(
    joinpath(tmp, "x-inv.fif"),
    inverse_operator(fwd_x, nc_x; ch = iop_l.labels);
    overwrite = true,
)
@test import_inv(joinpath(tmp, "x-inv.fif")).header[:projs] == ["Average EEG reference"]
# vertex numbers of the full surfaces kept
iop_v = deepcopy(iop_l)
iop_v.src.vertices .= 3 .* iop_v.src.vertices
foreach(s -> s[:npoints] = 60, iop_v.src.header[:spaces])
export_inv(joinpath(tmp, "x-inv.fif"), iop_v; overwrite = true)
@test import_inv(joinpath(tmp, "x-inv.fif")).src.vertices == iop_v.src.vertices
@test_throws ArgumentError export_inv(joinpath(tmp, "x-inv.fif"), iop_l)
@test_throws ArgumentError export_inv(joinpath(tmp, "x-inv.stc"), iop_l)
iop_v.header[:mri_head_t] = nothing
@test_throws ArgumentError export_inv(joinpath(tmp, "y-inv.fif"), iop_v)

@info "Test: import_fwd()"
# MEG + EEG forward solution of 36 sources (NEURO-testing-data/FORMATS/FIF/forward, reference values
# from mne.read_forward_solution, MNE 1.13)
fwd = import_fwd(joinpath(testfiles_path, "mesh", "mne-test-meg-eeg-fwd.fif"))
@test size(fwd.gain) == (366, 108) && fwd.orientation === :free && fwd.frame === :head
@test fwd.labels[1:2] == ["MEG 0113", "MEG 0112"] && fwd.labels[end] == "EEG 060"
@test count(==("grad"), fwd.channel_type) == 204 &&
      count(==("mag"), fwd.channel_type) == 102
@test count(==("eeg"), fwd.channel_type) == 60 && fwd.header[:methods] == ["MEG", "EEG"]
@test fwd.header[:units][1] == "T/m/Am" && fwd.header[:units][end] == "V/Am"
@test fwd.gain[1, 1:3] ==
      [1.975151008082321e-6, -2.7150706955580972e-5, -2.3142880309023894e-5]
@test fwd.gain[end, (end - 2):end] ==
      [9.614790916442871, -10.795208930969238, 12.003522872924805]
@test sum(abs.(fwd.gain)) ≈ 246143.8125 rtol = 1e-6
# sources in the head frame (MRI → head transform of the file)
@test size(fwd.src.pos, 1) == 36 && fwd.src.frame === :head
@test fwd.src.pos[1, :] ≈ [-34.486855443849954, -26.40298929084785, 101.24933125663792] atol =
    1e-3
@test fwd.src.normals[1, :] ≈
      [0.9715021279144658, -0.23386656293662766, 0.03860280264423843] atol = 1e-5
@test fwd.header[:mri_head_t][1:3, 4] ≈ [-3.167, 6.855, 28.884] atol = 1e-3
@test repr(fwd) == "FORWARD(366 channels, 36 sources, free, head)"
@test occursin("channels: 366 (grad 204, mag 102, eeg 60)", repr(MIME("text/plain"), fwd))
@test_throws ArgumentError import_fwd(
    joinpath(testfiles_path, "mesh", "mne-test-surf-src.fif"),
)
@test_throws ArgumentError import_fwd(joinpath(tmp, "no_such_file.fif"))

@info "Test: import_dig()"
# digitization of the MNE sample recording (NEURO-testing-data/FORMATS/FIF/digitization)
dig = import_dig(joinpath(testfiles_path, "mesh", "mne-test-dig.fif"))
@test DataFrames.nrow(dig) == 146 && landmarks_frame(dig) === :head
@test [count(==(k), dig.kind) for k in ("cardinal", "hpi", "eeg", "extra")] ==
      [3, 4, 61, 78]
@test dig.label[1:4] == ["lpa", "nasion", "rpa", "hpi_1"]
@test [dig.x[1], dig.y[2], dig.x[3]] ≈ [-71.3766, 102.606, 75.2677] atol = 1e-3
@test dig[4, [:x, :y, :z]] |> collect ≈ [32.9227, 98.9798, 79.8433] atol = 1e-3
@test_throws ArgumentError import_dig(
    joinpath(testfiles_path, "mesh", "sample-320-bem.fif"),
)
@test_throws ArgumentError import_dig(joinpath(tmp, "no_such_file.fif"))

@info "Test: import_annot(), surface_annot!()"
# fsaverage3 (642 vertices; reference: nibabel.freesurfer.read_annot, nibabel 5.4.2)
a = import_annot(joinpath(testfiles_path, "mesh", "fsaverage3", "label", "lh.aparc.annot"))
@test length(a.labels) == 642 && DataFrames.nrow(a.regions) == 36 &&
      count(==(0), a.labels) == 0
@test a.regions.name[a.labels[[1, 101, 501]]] ==
      ["precentral", "inferiorparietal", "superiorfrontal"]
@test a.regions.n[1:4] == [51, 4, 0, 13] &&
      collect(a.regions[2, [:r, :g, :b]]) == [25, 100, 40]
a = import_annot(
    joinpath(testfiles_path, "mesh", "fsaverage3", "label", "lh.aparc.a2009s.annot"),
)
@test DataFrames.nrow(a.regions) == 76 && a.regions.n[1:4] == [0, 9, 4, 11]
@test a.regions.name[a.labels[[1, 101, 501]]] ==
      ["G_precentral", "S_temporal_sup", "G_and_S_cingul-Ant"]
srf = import_surf(
    joinpath(testfiles_path, "mesh", "fsaverage3", "surf", "lh.white");
    tkr = true,
)
surface_annot!(
    srf,
    joinpath(testfiles_path, "mesh", "fsaverage3", "label", "lh.aparc.annot"),
)
surface_annot!(
    srf,
    joinpath(testfiles_path, "mesh", "fsaverage3", "label", "lh.aparc.a2009s.annot");
    name = :a2009s,
)
@test size(srf.values[:aparc]) == (642, 1) && srf.values[:aparc][1] == 25
@test DataFrames.nrow(srf.header[:regions][:a2009s]) == 76
@test_throws ArgumentError surface_annot!(
    import_surf(joinpath(testfiles_path, "mesh", "sample-outer_skin.surf")),
    joinpath(testfiles_path, "mesh", "fsaverage3", "label", "lh.aparc.annot"),
)
@test_throws ArgumentError import_annot(
    joinpath(testfiles_path, "mesh", "sample-fiducials.fif"),
)
@test_throws ArgumentError import_annot(joinpath(tmp, "no_such_file.annot"))

@info "Test: export_trans()"
T = import_trans(joinpath(testfiles_path, "mesh", "sample_audvis_raw-trans.fif"))
export_trans(joinpath(tmp, "out-trans.fif"), T)
@test import_trans(joinpath(tmp, "out-trans.fif")) ≈ T atol = 1e-4
@test import_trans(joinpath(tmp, "out-trans.fif"); from = :tkr, to = :head) ≈ inv(T) atol =
    1e-4
@test_throws ArgumentError export_trans(joinpath(tmp, "out-trans.fif"), T)
export_trans(
    joinpath(tmp, "out-trans.fif"),
    inv(T);
    from = :tkr,
    to = :head,
    overwrite = true,
)
@test import_trans(joinpath(tmp, "out-trans.fif")) ≈ T atol = 1e-4
@test_throws ArgumentError export_trans(joinpath(tmp, "x-trans.fif"), T; from = :mni)
@test_throws ArgumentError export_trans(joinpath(tmp, "x-trans.fif"), T; to = :head)
@test_throws ArgumentError export_trans(joinpath(tmp, "x-trans.txt"), T)
@test_throws ArgumentError export_trans(joinpath(tmp, "x-trans.fif"), zeros(4, 4))

@info "Test: import_hpi(), hpi_dev_head()"
# MNE sample recording (measurement info only): 4 coils, coil 2 not used (fit error > 5 mm)
hpi = import_hpi(joinpath(testfiles_path, "mesh", "mne-test-info.fif"))
@test DataFrames.nrow(hpi) == 4 && hpi.used == [true, false, true, true]
@test hpi.label == ["hpi_2", "hpi_4", "hpi_3", "hpi_1"]
@test collect(hpi[1, [:dev_x, :dev_y, :dev_z]]) ≈ [-57.9319, 68.8092, 23.3194] atol = 1e-3
@test collect(hpi[4, [:x, :y, :z]]) ≈ [32.9227, 98.9798, 79.8433] atol = 1e-3
@test hpi.goodness[1] ≈ 0.987718 atol = 1e-5
r = hpi_dev_head(hpi)
# the transform stored by the acquisition software
@test r.T ≈ import_trans(
    joinpath(testfiles_path, "mesh", "mne-test-info.fif");
    from = :device,
    to = :head,
) atol = 1e-3
@test round.(r.error; digits = 2) == [0.89, 5.51, 1.69, 0.96]
@test hpi_dev_head(hpi; used = false).error[2] < 5.51
@test_throws ArgumentError hpi_dev_head(hpi[1:2, :])
@test_throws ArgumentError import_hpi(joinpath(testfiles_path, "mesh", "mne-test-dig.fif"))
@test_throws ArgumentError import_hpi(
    joinpath(testfiles_path, "mesh", "mne-test-info.fif");
    measurement = 2,
)

@info "Test: import_cov(), export_cov()"
# MNE sample noise covariance, 6 MEG + 10 EEG channels (reference: mne.read_cov, MNE 1.13; SI → μV², fT², (fT/cm)²)
nc = import_cov(joinpath(testfiles_path, "mesh", "mne-test-cov.fif"))
@test nc isa NA.NOISECOV && length(nc.labels) == 16 && nc.nfree == 15972 &&
      nc.method === :imported
@test nc.channel_type == [fill("grad", 2); "mag"; fill("grad", 2); "mag"; fill("eeg", 10)]
@test nc.units[1] == "fT/cm" && nc.units[3] == "fT" && nc.units[end] == "μV"
@test nc.cov[1, 1] ≈ 2.272355891906954e-23 * 1e26 &&
      nc.cov[3, 1] ≈ 7.128527469430127e-25 * 1e28
@test nc.cov[16, 16] ≈ 2.6879811258064514e-11 * 1e12 &&
      nc.cov[16, 11] ≈ 1.4650316840374952e-11 * 1e12
@test nc.cov ≈ nc.cov'
@test import_cov(
    joinpath(testfiles_path, "mesh", "mne-test-cov.fif");
    info = joinpath(testfiles_path, "mesh", "mne-test-meg-eeg-info.fif"),
).channel_type == nc.channel_type
export_cov(joinpath(tmp, "x-cov.fif"), nc)
nc2 = import_cov(joinpath(tmp, "x-cov.fif"))
@test nc2.cov ≈ nc.cov rtol = 1e-12
@test nc2.labels == nc.labels && nc2.nfree == nc.nfree
@test_throws ArgumentError export_cov(joinpath(tmp, "x-cov.fif"), nc)
@test_throws ArgumentError import_cov(
    joinpath(testfiles_path, "mesh", "sample-320-bem.fif"),
)

@info "Test: export_bem(), export_src(), export_fwd()"
bem = import_bem(joinpath(testfiles_path, "mesh", "sample-320-320-320-bem-sol.fif"))
export_bem(joinpath(tmp, "x-bem-sol.fif"), bem)
bem2 = import_bem(joinpath(tmp, "x-bem-sol.fif"))
@test bem2.solution == Float64.(Float32.(bem.solution)) &&
      bem2.conductivity == bem.conductivity
@test all(
    i ->
        bem2.surfaces[i].vertices ≈ bem.surfaces[i].vertices &&
        bem2.surfaces[i].faces == bem.surfaces[i].faces,
    1:3,
)
@test [s.header[:surface] for s in bem2.surfaces] == ["inner_skull", "outer_skull", "scalp"]
export_bem(
    joinpath(tmp, "x-bem.fif"),
    import_bem(joinpath(testfiles_path, "mesh", "sample-320-bem.fif")),
)
@test isempty(import_bem(joinpath(tmp, "x-bem.fif")).solution)
@test_throws ArgumentError export_bem(joinpath(tmp, "x-bem.fif"), bem)
for f in ("mne-test-surf-src.fif", "mne-test-discrete-src.fif", "mne-test-vol-src.fif")
    local src = import_src(joinpath(testfiles_path, "mesh", f))
    export_src(joinpath(tmp, "x-" * f), src)
    src2 = import_src(joinpath(tmp, "x-" * f))
    @test src2.pos ≈ src.pos atol = 1e-4
    @test src2.kind == src.kind && src2.triangles == src.triangles
    if src.kind[1] === :volume
        @test src2.vertices == src.vertices
        @test src2.header[:spaces][1][:vox2mm] ≈ src.header[:spaces][1][:vox2mm]
    end
end
fwd = import_fwd(joinpath(testfiles_path, "mesh", "mne-test-meg-eeg-fwd.fif"))
export_fwd(joinpath(tmp, "x-fwd.fif"), fwd)
fwd2 = import_fwd(joinpath(tmp, "x-fwd.fif"))
@test fwd2.gain == fwd.gain && fwd2.labels == fwd.labels &&
      fwd2.channel_type == fwd.channel_type
@test fwd2.src.pos ≈ fwd.src.pos atol = 1e-3
@test fwd2.header[:mri_head_t] ≈ fwd.header[:mri_head_t] atol = 1e-4

@info "Test: export_dip(), export_nifti(), export_surf()"
dp = NA.DIPOLE(
    [1.0 2 3; 4 5 6],
    [10.0 20; 0 0; 0 5],
    [0.9, 0.8],
    zeros(3),
    80.0,
    :head,
    Dict{Symbol, Any}(),
)
export_dip(joinpath(tmp, "x.dip"), dp; times = [0.1, 0.11])
l = readlines(joinpath(tmp, "x.dip"))
@test l[1] == "# CoordinateSystem \"Head\"" && length(l) == 4
@test parse.(Float64, split(l[4])) ==
      [110.0, 110.0, 4.0, 5.0, 6.0, 20.616, 20.0, 0.0, 5.0, 80.0]
@test_throws ArgumentError export_dip(
    joinpath(tmp, "y.dip"),
    NA.DIPOLE((0, 0, 0), (1, 1, 1)),
)
for f in ("mri-test-nifti-qform.nii.gz", "mri-test-nifti2.nii", "mri-test-nifti.nii")
    mri_x = import_nifti(joinpath(testfiles_path, "mri", f))
    export_nifti(joinpath(tmp, "x.nii.gz"), mri_x; overwrite = true)
    mri_x2 = import_nifti(joinpath(tmp, "x.nii.gz"))
    @test mri_x2.data == mri_x.data && mri_x2.frame === mri_x.frame
    @test mri_x2.affine ≈ mri_x.affine atol = 1e-5
end
srf = import_surf(joinpath(testfiles_path, "mesh", "sample-outer_skin.surf"); tkr = true)
export_surf(joinpath(tmp, "x.surf"), srf)
srf2 = import_surf(joinpath(tmp, "x.surf"))
@test srf2.vertices == srf.vertices && srf2.faces == srf.faces && srf2.frame === :tkr
export_surf(joinpath(tmp, "xr.surf"), NA.SURFACE(srf.vertices, srf.faces; frame = :ras))
@test import_surf(joinpath(tmp, "xr.surf")).frame === :ras

@info "Test: import_landmarks()"
# fsaverage (MNE-Python): MRI surface RAS; reference values from mne.io.read_fiducials()
lm = import_landmarks(joinpath(testfiles_path, "mesh", "fsaverage-fiducials.fif"))
@test lm.label == ["nasion", "lpa", "rpa"] && landmarks_frame(lm) === :tkr
@test Matrix(lm[:, [:x, :y, :z]]) ≈
      [1.4676 85.0672 -34.8361; -80.6161 -29.0888 -41.3108; 84.3628 -28.5028 -41.2774] atol =
    1e-3
# landmarks on the scalp of the same subject (≤ 2.5 mm from a vertex)
sk = import_surf(joinpath(testfiles_path, "mesh", "outer_skin.surf"); tkr = true)
@test all(
    r -> minimum(sum(abs2, sk.vertices .- [r.x r.y r.z]; dims = 2)) < 2.5^2,
    eachrow(lm),
)
# ICBM152 (Brainstorm): MRI → SCS → head frame (RAS), the frame of import_bst_surf()
lm = import_landmarks(joinpath(testfiles_path, "mesh", "subjectimage_T1.mat"))
@test lm.label == ["nasion", "lpa", "rpa", "ac", "pc", "ih"] &&
      landmarks_frame(lm) === :head
@test lm[1, [:x, :y, :z]] |> collect ≈ [0.0, 101.605, 0.0] atol = 1e-3
@test lm.x[2] ≈ -lm.x[3] && lm.y[2] ≈ -lm.y[3] && abs(lm.z[2]) < 1e-9
# ASA .elc (FieldTrip standard_1020, MNI)
lm = import_landmarks(joinpath(testfiles_path, "mesh", "standard_1020.elc"); frame = :mni)
@test lm.label == ["nasion", "lpa", "rpa", "inion"] && landmarks_frame(lm) === :mni
@test lm[1, [:x, :y, :z]] |> collect ≈ [0.0083, 86.811, -39.983]
@test landmarks_frame(
    import_landmarks(joinpath(testfiles_path, "mesh", "standard_1020.elc")),
) === :unknown
# measurement file: cardinal digitization points in the head frame
lm = import_landmarks(joinpath(testfiles_path, "meg", "meg-test-fiff.fif"))
@test lm.label == ["nasion", "lpa", "rpa"] && landmarks_frame(lm) === :head
@test abs(lm.x[1]) < 1e-3 && abs(lm.y[2]) < 1e-3 && lm.x[2] < 0 < lm.x[3]
# EGI coordinates.xml (cm → mm), in the coordinates of the electrodes
lm = import_landmarks(joinpath(testfiles_path, "locs", "locs.xml"))
@test lm.label == ["nasion", "lpa", "rpa"] && landmarks_frame(lm) === :unknown
@test Matrix(lm[:, [:x, :y, :z]]) ≈
      [0.0 105.64 -20.51; -85.92 4.98 -41.28; 85.92 4.98 -41.28]
l_egih = locs_transform(
    import_locs(joinpath(testfiles_path, "locs", "locs.xml")),
    head_frame(lm);
    unit = "cm",
)
@test abs(l_egih.loc_x[257]) < 1e-9 && l_egih.loc_z[257] > 9
@test_throws ArgumentError import_landmarks(
    joinpath(testfiles_path, "mesh", "outer_skin.surf"),
)
@test_throws ArgumentError import_landmarks(
    joinpath(testfiles_path, "mesh", "tess_head.mat"),
)
@test_throws ArgumentError import_landmarks(joinpath(testfiles_path, "locs", "locs.ced"))
@test_throws ArgumentError import_landmarks(f_ft; frame = :xyz)

@info "Test: import_nifti()"
# reference values from nibabel 5.4 (NEURO-testing-data/FORMATS/NIfTI/synthetic)
# SPM inner skull mask: NIfTI-1, uint8 scaled by scl_slope (≈ 1/255), sform code 2 (aligned)
mri = import_nifti(joinpath(testfiles_path, "mri", "mri-test-nifti.nii"))
@test size(mri.data) == (91, 109, 91, 1) && mri.frame === :unknown
@test mri.affine == [2.0 0 0 -90; 0 2 0 -125; 0 0 2 -72; 0 0 0 1]
@test voxel_size(mri) == [2.0, 2.0, 2.0] && mri.header[:affine_source] === :sform
@test count(>(0.5), mri.data) == 255940 && maximum(mri.data) ≈ 1.0
@test mri.header[:file_type] == "NIfTI-1" && mri.header[:description] == "spm - algebra"
@test isnothing(mri.header[:tr])
@test import_nifti(joinpath(testfiles_path, "mri", "mri-test-nifti.nii"); frame = :mni).frame ===
      :mni
# gzip, big-endian int16, 4D, qform only (rotation, qfac = -1), slope 2, intercept -1, TR in ms
mri = import_nifti(joinpath(testfiles_path, "mri", "mri-test-nifti-qform.nii.gz"))
@test size(mri.data) == (4, 5, 6, 3) && mri.frame === :ras
@test mri.header[:affine_source] === :qform && isnothing(mri.header[:sform])
@test mri.affine ≈ [
    1.1099999749660487 -1.1928342604719482 0.7773618505128826 -10
    0.7746256917776824 1.599999970197677 0.7636809457455381 20
    0.6464171201424961 0.13094473037038656 -2.2499999925494194 -30
    0 0 0 1
] atol = 1e-6
@test voxel_size(mri) ≈ [1.5, 2.0, 2.5] atol = 1e-6
@test sum(Float64, mri.data) == 56880 && mri.data[1, 1, 1, 1] == -201
@test mri.data[2, 3, 4, 3] == 417 && mri.data[4, 5, 6, 2] == 277
@test mri.header[:tr] ≈ 2.0 && mri.header[:intent_name] == "test"
# NIfTI-2, float64, oblique sform (MNI) in m → mm; qform differs
mri = import_nifti(joinpath(testfiles_path, "mri", "mri-test-nifti2.nii"))
@test size(mri.data) == (3, 4, 5, 1) && mri.frame === :mni
@test mri.header[:file_type] == "NIfTI-2" && mri.header[:affine_source] === :sform
@test mri.affine ≈ [0.9 0.2 0 -50; -0.2 0.9 0.1 20; 0 -0.1 1.2 10; 0 0 0 1]
@test mri.header[:qform] ≈ [1.0 0 0 0; 0 1 0 0; 0 0 1 0; 0 0 0 1] atol = 1e-6
@test mri.data[3, 4, 5, 1] ≈ -0.5555840578664938 &&
      mri.data[2, 1, 3, 1] ≈ -0.23228277208327797
@test sum(Float64, mri.data) ≈ 13.891659271266786 atol = 1e-5
# no sform/qform: voxel size only
mri = import_nifti(joinpath(testfiles_path, "mri", "mri-test-nifti-noxform.nii"))
@test size(mri.data) == (2, 3, 4, 1) && mri.frame === :unknown
@test mri.affine == [1.5 0 0 0; 0 2 0 0; 0 0 3 0; 0 0 0 1] &&
      mri.header[:affine_source] === :pixdim
@test vec(mri.data) == 0:23
@test_throws ArgumentError import_nifti(joinpath(tmp, "no_such_file.nii"))
@test_throws ArgumentError import_nifti(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
@test_throws ArgumentError import_nifti(
    joinpath(testfiles_path, "mri", "mri-test-nifti.nii");
    frame = :xyz,
)
write(joinpath(tmp, "bad.nii"), zeros(UInt8, 400))
@test_throws ArgumentError import_nifti(joinpath(tmp, "bad.nii"))

@info "Test: import_mgh()"
# reference values from FreeSurfer 'mri_info --vox2ras / --vox2ras-tkr' and nibabel 5.4
# (NEURO-testing-data/FORMATS/MGH/synthetic); voxel indices are 0-based there
# fsaverage aseg.mgz: conformed 256³ (LIA), FLOAT labels
mri = import_mgh(joinpath(testfiles_path, "mri", "mri-test-mgh.mgz"))
@test size(mri.data) == (256, 256, 256, 1) && mri.frame === :ras
@test mri.affine == [-1.0 0 0 128; 0 0 1 -128; 0 -1 0 128; 0 0 0 1]
@test mri.header[:vox2ras_tkr] == mri.affine && mri.header[:file_type] == "MGZ"
@test mri.header[:data_type] == "FLOAT" && length(unique(mri.data)) == 44
@test mri.data[129, 129, 129, 1] == 2 && mri.data[101, 141, 121, 1] == 41
@test sum(Float64, mri.data) == 3.4640928e7
# oblique, 3 frames, scan parameters
mri = import_mgh(joinpath(testfiles_path, "mri", "mri-test-mgh-float.mgh"))
@test size(mri.data) == (4, 5, 6, 3) && mri.frame === :ras &&
      mri.header[:file_type] == "MGH"
@test mri.affine ≈ [
    -1.159110991546882 0.040449109974793 -0.6372175056104469 7.628751724988122
    -0.3105828541230249 -0.15095813354686857 2.378128106410494 -18.385823277118263
    0.0 -0.8863269777109872 -0.4341204441673258 23.518178776779447
    0 0 0 1
] atol = 1e-5
@test voxel_size(mri) ≈ [1.2, 0.9, 2.5] atol = 1e-6
@test mri.header[:vox2ras_tkr] ≈ [-1.2 0 0 2.4; 0 0 2.5 -7.5; 0 -0.9 0 2.25; 0 0 0 1] atol =
    1e-6
@test mri.header[:c_ras] ≈ [3.5, -12.25, 20.0]
@test mri.data[1, 1, 1, 1] == 106.09434509277344f0 &&
      mri.data[4, 5, 6, 3] == 97.04942321777344f0
@test mri.data[2, 3, 4, 1] == 79.68841552734375f0
@test mri.header[:tr] ≈ 2.3 && mri.header[:te] ≈ 0.00298 && mri.header[:ti] ≈ 0.9
@test mri.header[:flip_angle] ≈ 9.0 atol = 1e-6
@test mri.header[:fov] == 256
# surface RAS (tkr)
mri_tkr = import_mgh(joinpath(testfiles_path, "mri", "mri-test-mgh-float.mgh"); tkr = true)
@test mri_tkr.frame === :tkr && mri_tkr.affine == mri.header[:vox2ras_tkr]
@test mri_tkr.data == mri.data
# data types
for (f, t, v) in (
    ("uchar.mgz", "UCHAR", (80, 214, 211)),
    ("short.mgh", "SHORT", (-321, -1103, 2880)),
    ("int.mgh", "INT", (-50744, 81420, -37222)),
    ("ushrt.mgh", "USHRT", (61651, 64525, 59608)),
)
    local mri = import_mgh(joinpath(testfiles_path, "mri", "mri-test-mgh-$f"))
    @test size(mri.data) == (4, 5, 6, 1) && mri.header[:data_type] == t
    @test (mri.data[1, 1, 1, 1], mri.data[4, 5, 6, 1], mri.data[2, 3, 4, 1]) == v
    @test isnothing(mri.header[:tr])
end
# no orientation (goodRASFlag = 0): FreeSurfer default, LIA, 1 mm, center at the origin
mri = import_mgh(joinpath(testfiles_path, "mri", "mri-test-mgh-noras.mgh"))
@test mri.frame === :unknown && !mri.header[:good_ras]
@test mri.affine == [-1.0 0 0 2; 0 0 1 -3; 0 -1 0 2.5; 0 0 0 1]
@test mri.header[:vox2ras_tkr] == mri.affine
@test mri.data[1, 1, 1, 1] == 0.24903611838817596f0
@test_throws ArgumentError import_mgh(joinpath(tmp, "no_such_file.mgh"))
@test_throws ArgumentError import_mgh(joinpath(testfiles_path, "mri", "mri-test-nifti.nii"))
write(joinpath(tmp, "bad.mgh"), zeros(UInt8, 400))
@test_throws ArgumentError import_mgh(joinpath(tmp, "bad.mgh"))
write(
    joinpath(tmp, "short.mgh"),
    read(joinpath(testfiles_path, "mri", "mri-test-mgh-float.mgh"))[1:500],
)
@test_throws ArgumentError import_mgh(joinpath(tmp, "short.mgh"))

@info "Test: dicom_series(), import_dicom()"
# synthetic series, expected values: NEURO-testing-data/FORMATS/DICOM/synthetic
d_dcm = joinpath(testfiles_path, "mri", "mri-test-dicom")
df = dicom_series(d_dcm)
@test df.number == [1, 2] && df.description == ["T1 oblique", "BOLD"]
@test df.files == [4, 6] && df.rows == [5, 4] && df.columns == [6, 3]
@test_throws ArgumentError import_dicom(d_dcm)
# oblique, int16, per-slice rescaling, instance numbers in reverse slice order
mri = import_dicom(d_dcm; series = 1)
@test size(mri.data) == (6, 5, 4, 1) && mri.frame === :ras
@test mri.affine ≈ [
    -0.9 0 0 2
    0 -0.7517540966287268 -0.8550503583141718 1.5
    0 -0.273616114660535 2.3492315519647713 3
    0 0 0 1
]
@test voxel_size(mri) ≈ [0.9, 0.8, 2.5]
@test sum(Float64, mri.data) == 722 && mri.data[1, 1, 1, 1] == 233
@test mri.data[6, 5, 4, 1] == -261 && mri.data[3, 2, 2, 1] == 334
@test mri.header[:series_description] == "T1 oblique" && mri.header[:files] == 4
@test mri.header[:field_strength] == 3 && mri.header[:te] ≈ 0.03
@test !any(v -> v isa AbstractString && occursin("Phantom", v), values(mri.header))
@test import_dicom(d_dcm; series = df.uid[1]).data == mri.data
# a file: its series
f_dcm = first(filter(f -> startswith(f, "IM"), readdir(d_dcm)))
@test size(import_dicom(joinpath(d_dcm, f_dcm)).data, 1) in (6, 3)
# 3 slices × 2 time points, uint16
mri = import_dicom(d_dcm; series = 2)
@test size(mri.data) == (3, 4, 3, 2)
@test mri.affine ≈ [-2.0 0 0 -10; 0 -2 0 -20; 0 0 3 -5; 0 0 0 1]
@test sum(Float64, mri.data) == 31316 && mri.data[3, 4, 3, 2] == 363
@test mri.data[1, 1, 1, 1] == 215 && mri.header[:tr] ≈ 2.0
@test_throws ArgumentError import_dicom(d_dcm; series = 3)
@test_throws ArgumentError import_dicom(d_dcm; series = "1.2.3")
@test_throws ArgumentError import_dicom(joinpath(d_dcm, "README.txt"))
@test_throws ArgumentError import_dicom(joinpath(tmp, "no_such_dir"))
@test_throws ArgumentError dicom_series(mktempdir())
# transfer syntaxes: implicit VR, explicit VR big endian, RLE (same as series 1)
d_dcm_ts = joinpath(testfiles_path, "mri", "mri-test-dicom-ts")
mri = import_dicom(d_dcm; series = 1)
for k = 11:13
    @test import_dicom(d_dcm_ts; series = k).data == mri.data
    @test import_dicom(d_dcm_ts; series = k).affine ≈ mri.affine
end
@test import_dicom(d_dcm_ts; series = 13).header[:data_type] == "Int16"
# real data (dcm_qa, BSD-2-Clause) compared with the dcm2niix conversions: volume `va` of
# `a` and volume `vb` of `b` must be on the same voxel grid (signed permutation of the axes
# and integer shift, as dcm2niix flips the rows) with the same voxel values
function same_volume(a, va, b, vb)
    m = inv(b.affine) * a.affine
    isapprox(m[1:3, 1:3], round.(m[1:3, 1:3]); atol = 1e-4) || return false
    isapprox(m[1:3, 4], round.(m[1:3, 4]); atol = 1e-3) || return false
    p = round.(Int, m[1:3, 1:3])
    t = round.(Int, m[1:3, 4])
    return all(CartesianIndices(size(a.data)[1:3])) do I
        q = p * ([Tuple(I)...] .- 1) .+ t .+ 1
        return a.data[I, va] == b.data[q..., vb]
    end
end
# Siemens mosaic, 35 slices (dcm_qa_ts): the same volume uncompressed (1.dcm) and compressed with
# JPEG lossless (5), JPEG-LS (7) and JPEG 2000 (9)
d_ts = joinpath(testfiles_path, "mri", "dcm_qa_ts")
mri = import_dicom(d_ts)
@test size(mri.data) == (64, 64, 35, 4) && mri.header[:file_type] == "DICOM (mosaic)"
@test mri.header[:data_type] == "UInt16" && mri.header[:tr] ≈ 3
ref = import_nifti(joinpath(d_ts, "1.nii"))
@test all(v -> same_volume(mri, v, ref, 1), 1:4)
# edited copies: truncated image data, unknown number of slices, not supported compression
ts_b = read(joinpath(d_ts, "7.dcm"))
ts_f = joinpath(mkpath(joinpath(tmp, "dcm_ts")), "7.dcm")
ts_o = findfirst([0xff, 0xd8, 0xff, 0xf7], ts_b)[1]
ts_b2 = copy(ts_b)
ts_b2[(ts_o + 50000):(ts_o + 50001)] = [0xff, 0xd9]
write(ts_f, ts_b2)
@test_throws "cannot be read: image data are truncated" import_dicom(ts_f)
ts_s = String(copy(ts_b))
write(ts_f, replace(ts_s, "SIEMENS CSA HEADER" => "SIEMENS XXX HEADER", "SIEMENS MR HEADER " => "SIEMENS XX HEADER "))
@test_throws "unknown number of slices" import_dicom(ts_f)
write(ts_f, replace(ts_s, "1.2.840.10008.1.2.4.80" => "1.2.840.10008.1.2.4.99"))
@test_throws "compression is not supported" import_dicom(ts_f)
# lossy JPEG (sequential DCT): the decoder compared with the one of ImageIO
jpg_x = [
    clamp(0.5 + 0.4 * sin(c / 9) * cos(r / 13) + 0.05 * isodd(c ÷ 6 + r ÷ 5), 0, 1) for
    r = 1:61, c = 1:83
]
jpg_f = joinpath(tmp, "gray.jpg")
NA.FileIO.save(jpg_f, NA.GLMakie.Gray{NA.GLMakie.N0f8}.(jpg_x))
jpg_y = [round(Int64, 255 * v.val) for v in NA.FileIO.load(jpg_f)]
@test maximum(abs, permutedims(Int64.(NA._jpeg_decode(read(jpg_f), 83, 61))) - jpg_y) <= 1
@test maximum(abs, jpg_y ./ 255 - jpg_x) < 0.1
# classic: Siemens PD + T2 (2 echoes)
d_pdt2 = joinpath(testfiles_path, "mri", "dcm_qa_pdt2")
mri = import_dicom(joinpath(d_pdt2, "In"))
@test size(mri.data) == (64, 64, 35, 2) && mri.header[:manufacturer] == "SIEMENS"
for e = 1:2
    local ref =
        import_nifti(joinpath(d_pdt2, "Ref", "Siemens_pd+t2_tse_sag_ISO_1.8mm_3_e$e.nii"))
    @test same_volume(mri, e, ref, 1)
end
# enhanced (multi-frame): Siemens XA10 fMRI, 4 files of 6 frames (1 volume each)
d_enh = joinpath(testfiles_path, "mri", "dcm_qa_enh")
df = dicom_series(joinpath(d_enh, "In"))
@test df.files == [4] && df.frames == [24]
mri = import_dicom(joinpath(d_enh, "In"))
@test size(mri.data) == (64, 64, 6, 4) && mri.header[:file_type] == "DICOM (enhanced)"
@test mri.header[:frames] == 24 && mri.header[:tr] > 0
ref = import_nifti(joinpath(d_enh, "Ref", "Siemens_REST1_w_SMS_PF7-8_6.nii"))
@test all(v -> same_volume(mri, v, ref, v), 1:4)

# edited copies of the file: header of 7936 bytes, records of 0.1 s with 29 signals (20 samples)
# and the annotations (42 bytes); a record starts with the time-keeping annotation "+t\x14\x14"
edf_b = read(joinpath(testfiles_path, "eeg", "eeg-test-edfplus.edf"))
edf_rec = 29 * 20 * 2 + 42
edf_n = 20
f_edf = joinpath(tmp, "edited.edf")
# copy of the first edf_n records with the start times `t` and annotations `a` (record => text)
function edf_edited(t, a = Dict{Int64, String}(); reserved = "EDF+C")
    b = edf_b[1:(7936 + edf_n * edf_rec)]
    b[193:236] = codeunits(rpad(reserved, 44))
    b[237:244] = codeunits(rpad(edf_n, 8))
    for r = 1:edf_n
        tal = codeunits("+$(round(t[r]; digits = 3))\x14\x14\0" * get(a, r, ""))
        o = 7936 + r * edf_rec
        b[(o - 41):o] .= 0x00
        b[(o - 41):(o - 42 + length(tal))] = tal
    end
    write(f_edf, b)
    return nothing
end
t_edf = (0:(edf_n - 1)) ./ 10
# start of the first record: 0.4 s after the time of the header; UTF-8 annotation
edf_edited(t_edf .+ 0.4, Dict(3 => "+1.4\x15" * "0.5\x14仰卧 α\x14\0"))
eeg = import_edf(f_edf)
@test signal_len(eeg) == 400 && nrow(eeg.markers) == 1
@test eeg.markers.start[1] ≈ 1.0 && eeg.markers.length[1] == 0.5
@test eeg.markers.value[1] == "仰卧 α"
@test NA._tal_string(UInt8[0x4d, 0xfc]) == "Mü"
# EDF+D: a gap of 5 s after the 10th record; an event 0.05 s after the start of the 11th one
edf_edited(
    [t_edf[1:10]; t_edf[11:20] .+ 5],
    Dict(12 => "+6.05\x14A\x14\0", 2 => "+3\x14B\x14\0");
    reserved = "EDF+D",
)
eeg = import_edf(f_edf)
@test signal_len(eeg) == 400
@test eeg.markers.type[eeg.markers.value .== "gap: 5.0 s"] == ["boundary"]
@test eeg.markers.start[eeg.markers.value .== "gap: 5.0 s"] ≈ [1.0]
@test eeg.markers.start[eeg.markers.value .== "A"] ≈ [1.05]
# (an event in the gap: at the end of the last record before it)
@test eeg.markers.start[eeg.markers.value .== "B"] ≈ [1.0]
# EDF+D without gaps
edf_edited(t_edf; reserved = "EDF+D")
@test nrow(import_edf(f_edf).markers) == 0

@info "Test: import_edf_annotations()"
# annotation-only EDF+ (PhysioNet Sleep-EDF hypnogram SC4001EC), data record duration 0
ann =
    import_edf_annotations(joinpath(testfiles_path, "eeg", "eeg-test-edf-annotations.edf"))
@test ann[1:4, :start] == [0, 30630, 30750, 31140]
@test ann[1:4, :length] == [30630, 120, 390, 30]
@test ann[1:4, :value] ==
      ["Sleep stage W", "Sleep stage 1", "Sleep stage 2", "Sleep stage 3"]
@test ann[1:(end - 1), :start] .+ ann[1:(end - 1), :length] == ann[2:end, :start]
# a regular EDF with signals is rejected
@test_throws ArgumentError import_edf_annotations(
    joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"),
)
@test_throws ArgumentError import_edf_annotations(
    joinpath(testfiles_path, "locs", "locs.ced"),
)

@info "Test: import_bdf()"
eeg = import_bdf(joinpath(testfiles_path, "eeg", "eeg-test-bdf.bdf"))
@test eeg.header.recording[:data_type] == "eeg"
@test eeg.header.recording[:file_type] == "BDF"
@test (sr(eeg), nchannels(eeg), signal_len(eeg)) == (2048, 17, 122880)
@test eeg.data[1, pos(122880), 1] ≈ [
    -636.9844129672297,
    -449.9844018211604,
    -485.98440396692774,
    -489.9844042053463,
    -545.9844075432067,
] rtol = 1e-9
@test eeg.data[16, pos(122880), 1] ≈ [
    -261.9843906154865,
    -260.9843905558819,
    -245.98438966181217,
    -240.9843893637889,
    -201.9843870392076,
] rtol = 1e-9
# Status: trigger bits 0-15 only
@test eeg.header.recording[:channel_type][17] == "mrk"
@test all(0 .<= eeg.data[17, :, 1] .< 2^16)

@info "Test: import_bdf() - BDF+"
eeg = import_bdf(joinpath(testfiles_path, "eeg", "eeg-test-bdfplus.bdf"))
@test eeg.header.recording[:file_type] == "BDF+"
@test (sr(eeg), nchannels(eeg), signal_len(eeg)) == (200, 11, 120000)
@test eeg.data[1, pos(120000), 1] ≈ [
    99.99997019767581,
    99.99997019767581,
    99.99997019767581,
    99.99997019767581,
    -99.9998509883792,
] rtol = 1e-9
@test eeg.data[4, pos(120000), 1] ≈ [
    5.960464829968259e-05,
    5.960464829968259e-05,
    -0.0005364418349813624,
    5.960464829968259e-05,
    5.960464829968259e-05,
] rtol = 1e-6
@test eeg.markers[!, :start] == [0.0, 600.0]
@test eeg.markers[!, :value] == ["RECORD START", "REC STOP"]

@info "Test: import_gdf()"
eeg = import_gdf(joinpath(testfiles_path, "eeg", "eeg-test-gdf_1.25.gdf"))
@test eeg.header.recording[:file_type] == "GDF"
@test (sr(eeg), nchannels(eeg), signal_len(eeg)) == (128, 16, 34888)
@test eeg.data[1, pos(34888), 1] ≈ [
    -0.002365354838579789,
    -1.4558388368327606,
    -196819.04730317753,
    10.052126447075345,
    2.0511066003997165,
] rtol = 1e-9
@test eeg.data[16, pos(34888), 1] ≈ [
    -0.01143420344710269,
    -2.3150784839536866,
    -245748.8208853573,
    -2.714158265248663,
    -2.646438793674498,
] rtol = 1e-9
# 963 events; MNE: onsets 40.054688, 44.507812, 44.507812 s, codes 32769 (0x8001), 33025 (0x8101), 33286 (0x8206)
@test nrow(eeg.markers) == 963
@test eeg.markers[1:3, :start] ≈ [40.0546875, 44.5078125, 44.5078125]
@test eeg.markers[1:3, :value] == [
    "condition 1 (end)",
    "artifact:EOG (blinks, fast, large amplitude) (end)",
    "unknown code (0x8206)",
]
eeg = import_gdf(joinpath(testfiles_path, "eeg", "eeg-test-gdf_2.20.gdf"))
@test (sr(eeg), nchannels(eeg), signal_len(eeg)) == (2048, 65, 22477)
@test eeg.data[2, pos(22477), 1] ≈
      [-7210.375, -7190.124999999999, -7135.1875, -6964.8125, -7170.968749999999] rtol =
    1e-9
@test eeg.data[65, pos(22477), 1] ≈
      [8374.6875, 8395.625, 8438.593749999998, 8613.593749999998, 8330.9375] rtol = 1e-9

# GDF 1.99: header of GDF 2; positions of 3 of 6 channels (the others: NaN)
eeg = import_gdf(joinpath(testfiles_path, "eeg", "eeg-test-gdf_1.99.gdf"))
@test (sr(eeg), nchannels(eeg), signal_len(eeg)) == (250, 6, 250)
@test eeg.data[1:2, 1:3, 1] ≈
      [               4.150453955901427 4.446478980697337 2.200350957503624;
    0.19226367589837492 1.9134813458457314 3.3630884260318914] rtol = 1e-6
@test nrow(eeg.markers) == 1 && eeg.markers.start == [0.0]
@test nrow(eeg.locs) == 3 && eeg.locs.label == labels(eeg)[1:3]
@test Matrix(eeg.locs[:, [:loc_x, :loc_y, :loc_z]]) ≈
      [-sqrt(0.5) 0 sqrt(0.5); 0 0 1; sqrt(0.5) 0 sqrt(0.5)] atol = 1e-6
# GDF 2.20: no positions (only residues, e.g. 1e-40)
eeg = import_gdf(joinpath(testfiles_path, "eeg", "eeg-test-gdf_2.20.gdf"))
@test all(iszero, eeg.locs.loc_x)

@info "Test: import_bv()"
eeg = import_bv(joinpath(testfiles_path, "eeg", "eeg-test-bv.vhdr"))
# [Coordinates] on the unit sphere: no unit
@test nrow(eeg.locs) == 0 || locs_coord(eeg).unit == ""
@test eeg.header.recording[:file_type] == "BrainVision"
@test (sr(eeg), nchannels(eeg), signal_len(eeg)) == (1000, 2, 10000)
@test labels(eeg) == ["chan1", "chan2"]
@test eeg.data[1, pos(10000), 1] ≈ [
    2.129114723205566,
    -6.382275772094726,
    9.197168731689453,
    -1.579151916503906,
    -3.148046112060547,
] rtol = 1e-9
@test eeg.data[2, pos(10000), 1] ≈ [
    -23.854678344726562,
    16.196929931640625,
    -4.036828231811524,
    6.430135345458984,
    -8.600655364990235,
] rtol = 1e-9
@test nrow(eeg.markers) == 10
@test eeg.markers[1:3, :start] == [0.499, 1.499, 2.499]
@test eeg.markers[1:3, :length] == [0.001, 0.001, 0.001]
@test eeg.markers[1, :value] == "S  1"
# [Coordinates] (inclination, azimuth), given by channel number
bv_dir = mktempdir()
for f in ("eeg-test-bv.vhdr", "eeg-test-bv.eeg", "eeg-test-bv.vmrk")
    cp(joinpath(testfiles_path, "eeg", f), joinpath(bv_dir, f))
end
bv_hdr = read(joinpath(bv_dir, "eeg-test-bv.vhdr"), String)
bv_h2 = joinpath(bv_dir, "coord.vhdr")
write(bv_h2, bv_hdr * "\n[Coordinates]\n; AF7, FC4\nCh2=1,45,29\nCh1=1,-90,-54\n")
bv_l = import_bv(bv_h2)
# left anterior, at the level of the ears; right anterior superior
@test bv_l.locs.label == ["chan1", "chan2"] && locs_coord(bv_l).unit == ""
@test Vector(bv_l.locs[1, [:loc_x, :loc_y, :loc_z]]) ≈ [-cosd(54), sind(54), 0] atol = 1e-9
@test Vector(bv_l.locs[2, [:loc_x, :loc_y, :loc_z]]) ≈
      sqrt(0.5) .* [cosd(29), sind(29), 1] atol = 1e-9
# radius 0: no position; other radii: mm
write(bv_h2, bv_hdr * "\n[Coordinates]\nCh1=0,0,0\nCh2=85,90,90\n")
bv_l = import_bv(bv_h2)
@test bv_l.locs.label == ["chan2"] && locs_coord(bv_l).unit == "mm"
@test bv_l.locs.loc_y ≈ [85]
# segments of 1000 samples: epochs; one average
bv_seg(k) = replace(bv_hdr, "[Channel Infos]" => k * "\n[Channel Infos]"; count = 1)
write(bv_h2, bv_seg("SegmentationType=MARKERBASED\nSegmentDataPoints=1000\n"))
bv_l = import_bv(bv_h2)
@test size(bv_l.data) == (2, 1000, 10) && datatype(bv_l) == "eeg"
@test vec(bv_l.data) == vec(eeg.data)
write(bv_h2,
    bv_seg(
        "Averaged=YES\nAveragedSegments=12\nSegmentationType=MARKERBASED\nSegmentDataPoints=10000\n",
    ))
bv_l = import_bv(bv_h2)
@test size(bv_l.data) == (2, 10000, 1) && datatype(bv_l) == "avg"
@test occursin("Averaged segments: 12", bv_l.header.notes)
@test NA._nave(bv_l) == 12
write(bv_h2, bv_seg("SegmentationType=FIXTIME\nSegmentDataPoints=999\n"))
@test_throws ArgumentError import_bv(bv_h2)
# V-Amp (.ahdr): an additional channel that is not listed in the header
bv_x = read(joinpath(bv_dir, "eeg-test-bv.eeg"))
bv_b = length(bv_x) ÷ 20000
write(joinpath(bv_dir, "vamp.eeg"),
    vcat(
        [
            vcat(bv_x[((i - 1) * 2bv_b + 1):(i * 2bv_b)], zeros(UInt8, bv_b)) for
            i = 1:10000
        ]...,
    ))
write(joinpath(bv_dir, "vamp.ahdr"),
    replace(bv_hdr, r"DataFile=.*" => "DataFile=vamp.eeg"))
bv_l = import_bv(joinpath(bv_dir, "vamp.ahdr"))
@test labels(bv_l) == labels(eeg) && bv_l.data == eeg.data
# all samples of channel 1, then of channel 2
bv_v = reshape(bv_x, bv_b, 2, :)
write(joinpath(bv_dir, "vect.eeg"), permutedims(bv_v, (1, 3, 2)))
write(bv_h2,
    replace(bv_hdr, r"DataFile=.*" => "DataFile=vect.eeg", "MULTIPLEXED" => "VECTORIZED"))
@test import_bv(bv_h2).data == eeg.data
# signal as text: the numbers of the binary file, names of the channels in the first line
bv_t = Float64.(reshape(ltoh.(reinterpret(Float32, bv_x)), 2, :))
bv_row(x) = join(x, ' ')
bv_txt(k...) = replace(
    bv_hdr,
    r"DataFile=.*" => "DataFile=text.dat",
    "DataFormat=BINARY" => "DataFormat=ASCII",
    "[Binary Infos]" => "[ASCII Infos]\nSkipLines=1",
    k...,
)
bv_dat = joinpath(bv_dir, "text.dat")
write(bv_h2, bv_txt())
write(bv_dat, "chan1 chan2\n" * join(bv_row.(eachcol(bv_t)), '\n') * "\n")
bv_l = import_bv(bv_h2)
@test bv_l.data == eeg.data && bv_l.markers == eeg.markers
# decimal comma, Windows line ends, a column with the numbers of the samples
write(
    bv_h2,
    bv_txt("[Channel Infos]" => "DecimalSymbol=,\nSkipColumns=1\n[Channel Infos]"),
)
bv_c = ["$i\t" * replace(bv_row(x), "." => ",") for (i, x) in enumerate(eachcol(bv_t))]
write(bv_dat, "sample chan1 chan2\r\n" * join(bv_c, "\r\n"))
@test import_bv(bv_h2).data == eeg.data
# one line per channel, with the name of the channel (also with a space)
bv_vec = (
    "MULTIPLEXED" => "VECTORIZED",
    "[Channel Infos]" => "SkipColumns=1\nDataPoints=10000\n[Channel Infos]",
)
write(bv_h2, bv_txt(bv_vec...))
write(bv_dat, "\nchan1 $(bv_row(bv_t[1, :]))\nchan 2 $(bv_row(bv_t[2, :]))\n")
@test import_bv(bv_h2).data == eeg.data
# errors: missing channel, missing value, text instead of a number, frequency domain
write(bv_dat, "\nchan1 $(bv_row(bv_t[1, :]))\n")
@test_throws "contains 1 channels" import_bv(bv_h2)
write(bv_h2, bv_txt(bv_vec[2]))
@test_throws "2 expected" import_bv(bv_h2)
write(bv_h2, bv_txt())
write(bv_dat, "chan1 chan2\n1 2\n3\n")
@test_throws "line 3" import_bv(bv_h2)
write(bv_dat, "chan1 chan2\n1 2\n3 ?\n")
@test_throws "not a number" import_bv(bv_h2)
write(bv_h2, bv_txt("NumberOfChannels" => "DataType=FREQUENCYDOMAIN\nNumberOfChannels"))
@test_throws "frequencydomain" import_bv(bv_h2)

@info "Test: import_set()"
eeg = import_set(joinpath(testfiles_path, "eeg", "eeg-test-eeglab.set"))
# empty subject information (EEG.subject = '', EEG.session = [])
@test eeg.header.subject[:id] == "" && eeg.header.subject[:last_name] == ""
@test !haskey(eeg.header.subject, :group) && !haskey(eeg.header.recording, :session)
@test !occursin("String[]", eeg.header.notes)
@test NA._set_id("S01 ") == "S01"
@test NA._set_id(2.0) == "2"
@test NA._set_id(1.5) == "1.5"
@test NA._set_id(Matrix{Float64}(undef, 0, 0)) == ""
@test NA._set_id(String[]) == ""
@test NA._set_id(["a", "b"]) == "a b"
# reference: EEG.ref "common" without the reference of the channels
@test eeg.header.recording[:reference] == "common"
@test NA._set_ref(Dict{String, Any}("ref" => "averef")) == "average"
@test NA._set_ref(Dict{String, Any}("ref" => "Cz")) == "common (Cz)"
@test NA._set_ref(Dict{String, Any}("ref" => String[])) == ""
@test NA._set_ref(
    Dict{String, Any}(
        "ref" => "common",
        "chanlocs" => Dict{String, Any}("ref" => Any["average", "average"]),
    ),
) == "average"
# event field descriptions: strings or lines (char matrix rows)
@test NA._set_descriptions(Any[["Event type  ", "square or rt"], String[], "Latency"]) ==
      ["Event type square or rt", "Latency"]
# reference electrodes without data (EEG.chaninfo.nodatchans), locations file (ds004504)
eeg_ds = import_set(
    joinpath(testfiles_path, "bids", "ds004504", "sub-001", "eeg",
        "sub-001_task-eyesclosed_eeg.set"),
)
@test eeg_ds.header.recording[:reference] == "common (A1, A2)"
# recording date and time: EEG.etc.T0, EEG.etc.recordingtime (MATLAB date number)
@test (
    eeg_ds.header.recording[:recording_date],
    eeg_ds.header.recording[:recording_time],
) ==
      ("27.11.2014", "14:35:24")
@test NA._set_recording_time(
    Dict{String, Any}("etc" => Dict{String, Any}("recordingtime" => 738603.498561529)),
) == ("23.03.2022", "11:57:55")
@test NA._set_recording_time(
    Dict{String, Any}("etc" => Dict{String, Any}("T0" => [2022.0 4.0 25.0 9.0 31.0 41.5])),
) == ("25.04.2022", "09:31:41")
@test NA._set_recording_time(Dict{String, Any}("etc" => Any[])) == ("", "")
@test occursin("Channels without data: A1 (EEG), A2 (EEG)", eeg_ds.header.notes)
@test occursin("Channel locations file: standard_1005.elc", eeg_ds.header.notes)
nd = NA._set_nodatchans(
    NA.MAT.matread(
        joinpath(testfiles_path, "bids", "ds004504", "sub-001", "eeg",
            "sub-001_task-eyesclosed_eeg.set"),
    ),
)
@test [c.label for c in nd] == ["A1", "A2"] && nd[1].pos ≈ [-24.9897, 86.0761, -67.986]
@test nrow(eeg.locs) == 0 || locs_coord(eeg).system in ("EEGLAB", "")
@test eeg.header.recording[:file_type] == "SET"
@test (sr(eeg), nchannels(eeg), signal_len(eeg)) == (256, 24, 309760)
@test eeg.data[1, pos(309760), 1] ≈ [
    222.40752895399393,
    182.76960158693817,
    105.82538963912403,
    78.74246189059271,
    0.00467856870363903,
] rtol = 1e-6
# EEGLAB stores all channels in μV: the ECG channel is in μV (not mV)
@test eeg.header.recording[:unit][24] == "μV"
@test eeg.data[24, pos(309760), 1] ≈ [
    68.87781933318062,
    192.45488700694276,
    -103.48438971541934,
    174.33981612878603,
    0.00467856870363903,
] rtol = 1e-6
eeg = import_set(joinpath(testfiles_path, "eeg", "eeg-test-10events.set"))
@test (sr(eeg), nchannels(eeg), signal_len(eeg)) == (1000, 2, 10000)
@test eeg.data[1, pos(10000), 1] ≈ [
    2.1291146278381348,
    -6.382275581359863,
    9.197168350219727,
    -1.5791518688201904,
    -3.1480460166931152,
] rtol = 1e-6
@test nrow(eeg.markers) == 10
@test eeg.markers[1:3, :start] == [0.499, 1.499, 2.499]
@test eeg.markers[1, :value] == "S  1"
# other event fields: extra marker columns (empty fields skipped); channel 0: all channels
@test names(eeg.markers) ==
      ["type", "start", "length", "value", "channel", "bvmknum", "code"]
@test eeg.markers.bvmknum == 1:10 && all(==("Stimulus"), eeg.markers.code)
@test all(isempty, eeg.markers.channel)
@test NA._set_event_channels(2.0, ["Fp1", "Fp2"]) == ["Fp2"]
@test NA._set_event_channels(0.0, ["Fp1", "Fp2"]) == String[]
@test NA._set_event_channels(Any[], ["Fp1", "Fp2"]) == String[]
@test isequal(NA._set_event_column(Any[1.0, Any[], 3.0]), [1, missing, 3])
@test NA._set_event_column(Any[1.5, 2.0]) == [1.5, 2.0]
@test NA._set_event_column(Any["a", Any[], 2.0]) == ["a", "", "2"]
@test isnothing(NA._set_event_column(Any[Any[], ""]))
eeg = import_set(joinpath(testfiles_path, "eeg", "eeg-test-7epochs.set"))
@test nepochs(eeg) == 7
# rejection marks (EEG.reject, made by EEGLAB): manual (epochs 2, 5; channel 2 in epoch 5)
# and threshold (channel 1 in epochs 5–7) → rejected epochs, BAD markers of the channels
eeg_rej = import_set(joinpath(testfiles_path, "eeg", "eeg-test-reject.set"))
@test findall(eeg_rej.epochs.reject) == [2, 5, 6, 7]
bad = eeg_rej.markers[eeg_rej.markers.type .== "BAD", :]
@test bad.start == [12.0, 15.0, 18.0] && all(==(3.0), bad.length)
@test bad.channel == [["chan1", "chan2"], ["chan1"], ["chan1"]]
@test get_epochs(eeg_rej) == [1, 3, 4]
rej = NA._set_reject(
    Dict{String, Any}(
        "reject" => Dict{String, Any}(
            "rejkurt" => [0.0 1.0], "icarejthresh" => [1.0 0.0],
            "rejglobalE" => [1.0 0.0; 0.0 0.0], "rejjpE" => [0.0 0.0; 0.0 1.0],
        ),
    ), 2, 2,
)
# rejglobalE holds the marks of the components (icarej…): not channels
@test rej[1] == [true, true] && rej[2] == [false false; false true]
@test rej[3] == ["rejkurt" => 1, "icarejthresh" => 1]
# epoch metadata: conditions (time-locking events), onsets in the original recording
@test eeg.epochs.condition == fill("S  1", 7)
@test epoch_conditions(eeg) == ["S  1"]
@test eeg.epochs.onset ≈ 0.499:1:6.499
@test get_epochs(eeg; condition = "S  1") == 1:7
# several events per epoch, events at latency 0, single events as scalars
ds = Dict{String, Any}(
    "epoch" => Dict{String, Any}(
        "eventtype" => Any[Any["S255" "S  8"], "S  8", Any["a" "b" "c"], Any[]],
        "eventlatency" => Any[Any[0.0 79.0], 0.0, Any[-20.0 0.0 0.0], Any[]],
        "eventurevent" => Any[Any[16.0 17.0], 17.0, Any[1.0 2.0 3.0], Any[]],
    ),
    "urevent" => Dict{String, Any}("latency" => Any[101.0, 201.0, 301.0]),
)
c, o = NA._set_epochs(ds, 4, 100, -0.5)
@test c == ["S255", "S  8", "b/c", ""]
@test isnothing(o)
# onsets: urevent latency of the time-locking event (1-based samples) + xmin
ds = Dict{String, Any}(
    "epoch" => Dict{String, Any}(
        "eventtype" => Any[Any["a" "b"], "b"],
        "eventlatency" => Any[Any[0.0 1000.0], 0.0],
        "eventurevent" => Any[Any[1.0 2.0], 2.0],
    ),
    "urevent" => Dict{String, Any}("latency" => Any[101.0, 201.0]),
)
c, o = NA._set_epochs(ds, 2, 100, -0.5)
@test c == ["a", "b"]
@test o ≈ [0.5, 1.5]
# no epoch structure: no conditions
c, o = NA._set_epochs(Dict{String, Any}("epoch" => Any[]), 2, 100, 0.0)
@test c == ["", ""] && isnothing(o)

# one channel (its fields are scalars)
eeg = import_set(joinpath(testfiles_path, "eeg", "eeg-test-1channel.set"))
@test size(eeg.data) == (1, 513, 1) && labels(eeg) == ["Cz"]
@test eeg.data[1, 1:3, 1] ≈ [14.99077033996582, 34.18407440185547, 25.090263366699215]
@test eeg.markers.start ≈ [1.000068, 1.695381, 2.082407] atol = 1e-5
@test eeg.markers.length ≈ fill(0.5, 3)
@test [eeg.locs.loc_x[1], eeg.locs.loc_y[1], eeg.locs.loc_z[1]] ≈ [0, 0, 1] atol = 1e-9
# edited copies: one epoch starting at -0.5 s; polar coordinates only (T8: 90° to the right)
mat_s = NA.matread(joinpath(testfiles_path, "eeg", "eeg-test-1channel.set"))["EEG"]
mat_e = Dict{String, Any}(
    k => mat_s[k] for
    k in ["setname", "nbchan", "trials", "pnts", "srate", "xmax", "data", "chaninfo"]
)
mat_e["xmin"], mat_e["event"], mat_e["epoch"] = -0.5, zeros(0, 0), zeros(0, 0)
mat_e["ref"] = "common"
mat_e["chanlocs"] = Dict{String, Any}(
    "labels" => "T8", "theta" => 90.0, "radius" => 0.5,
    "X" => zeros(0, 0), "Y" => zeros(0, 0), "Z" => zeros(0, 0),
)
f_set1 = joinpath(tmp, "1epoch.set")
NA.MAT.matwrite(f_set1, Dict("EEG" => mat_e))
eeg = import_set(f_set1)
@test eeg.epoch_time[1] == -0.5 && eeg.time_pts[1] == 0
@test Vector(eeg.locs[1, [:loc_x, :loc_y, :loc_z]]) ≈ [1, 0, 0] atol = 1e-9

@info "Test: import_set_ica()"
# EEGLAB sample recording (30 s) with an ICA decomposition of the 30 scalp channels (without
# EOG1 and EOG2; 25 components), ICLabel classes and component 2 marked for rejection;
# reference values: EEGLAB (eeg_getica(), EEG.icawinv, eeg_pvaf())
f_sica = joinpath(testfiles_path, "eeg", "eeg-test-ica.set")
e_sica = import_set(f_sica)
@test occursin("ICA decomposition: 25 components, 30 channels", e_sica.header.notes)
@test !occursin(
    "ICA decomposition",
    import_set(joinpath(testfiles_path, "eeg", "eeg-test-7epochs.set")).header.notes,
)
d_sica = import_set_ica(e_sica; file_name = f_sica)
@test size(d_sica.ic) == (25, 3841) && size(d_sica.ic_mw) == (30, 25) &&
      size(d_sica.ic_uw) == (25, 30)
@test d_sica.ch == setdiff(labels(e_sica), ["EOG1", "EOG2"])
@test d_sica.ic[1:3, 1] ≈ [-1.14831662178, -0.399237364531, -0.835051774979] rtol = 1e-4
@test d_sica.ic[1:3, 3841] ≈ [2.08731794357, -3.50435638428, 1.81789922714] rtol = 1e-4
@test d_sica.ic_mw[1:3, 2] ≈ [4.172933804, 1.582733037, 1.330100248]
@test d_sica.ic_var[1:4] ≈ [28.45662223, 7.695939652, 6.705729917, 4.642976272] rtol = 1e-5
@test d_sica.reject == [2]
@test names(d_sica.iclabel) == [
    "component",
    "brain",
    "muscle",
    "eye",
    "heart",
    "line_noise",
    "channel_noise",
    "other",
    "class",
]
@test nrow(d_sica.iclabel) == 25 &&
      d_sica.iclabel.class[1:3] == ["line_noise", "eye", "brain"]
@test d_sica.iclabel[d_sica.iclabel.eye .>= 0.8, :component] == [2]
@test d_sica.iclabel.eye[2] ≈ 0.979676 atol = 1e-5
# the marked component removed: less eye activity in the frontal channel
c_sica = ica_remove(
    e_sica;
    ch = d_sica.ch,
    ic = d_sica.ic,
    ic_mw = d_sica.ic_mw,
    ic_idx = d_sica.reject,
)
@test c_sica.data[1, :, 1] ≈ e_sica.data[1, :, 1] .- d_sica.ic_mw[1, 2] .* d_sica.ic[2, :]
@test sum(abs2, c_sica.data[1, :, 1]) < 0.5 * sum(abs2, e_sica.data[1, :, 1])
# other order of the channels: the same components, rows of the mixing matrix as in the object
o_sica = deepcopy(e_sica)
p_sica = reverse(1:32)
o_sica.data = o_sica.data[p_sica, :, :]
o_sica.header.recording[:label] = o_sica.header.recording[:label][p_sica]
r_sica = import_set_ica(o_sica; file_name = f_sica)
@test r_sica.ch == reverse(d_sica.ch) && r_sica.ic ≈ d_sica.ic &&
      r_sica.ic_mw == reverse(d_sica.ic_mw; dims = 1)
# epoched signal: components of each epoch
o_sica = epoch(e_sica; ep_len = 5)
r_sica = import_set_ica(o_sica; file_name = f_sica)
@test size(r_sica.ic) == (25, 640, nepochs(o_sica)) &&
      r_sica.ic[:, :, 2] ≈ d_sica.ic[:, 641:1280]
# a channel of the decomposition is missing; a channel not used by it is not needed
@test_throws ArgumentError import_set_ica(
    delete_channel(e_sica; ch = "Fz");
    file_name = f_sica,
)
@test import_set_ica(delete_channel(e_sica; ch = "EOG1"); file_name = f_sica).ic ≈ d_sica.ic
# no decomposition, not a SET file
@test_throws ArgumentError import_set_ica(
    e_sica;
    file_name = joinpath(testfiles_path, "eeg", "eeg-test-7epochs.set"),
)
@test_throws ArgumentError import_set_ica(
    e_sica;
    file_name = joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"),
)
@test_throws ArgumentError import_set_ica(
    e_sica;
    file_name = joinpath(tmp, "no_such_file.set"),
)
# fields of the dataset: missing matrices are calculated, 1 × 1 matrices are numbers in MATLAB
w_sica = [2.0 0.0; 1.0 1.0]
sd_sica(kv...) = Dict{String, Any}("nbchan" => 2.0, kv...)
i_sica = NA._set_ica(
    sd_sica(
        "icaweights" => w_sica,
        "icasphere" => [1.0 0.0; 0.0 2.0],
        "icachansind" => [2.0 1.0],
    ),
)
@test i_sica.ic_uw == [2.0 0.0; 1.0 2.0] && i_sica.ic_mw ≈ inv(i_sica.ic_uw) &&
      i_sica.ch == [2, 1]
i_sica = NA._set_ica(sd_sica("icawinv" => w_sica))
@test i_sica.ic_uw ≈ inv(w_sica) && i_sica.ch == [1, 2]
i_sica = NA._set_ica(
    sd_sica(
        "icaweights" => 2.0,
        "icasphere" => 1.0,
        "icawinv" => 0.5,
        "icachansind" => 2.0,
    ),
)
@test i_sica.ic_uw == fill(2.0, 1, 1) && i_sica.ch == [2]
@test isnothing(NA._set_ica(sd_sica("icaweights" => zeros(0, 0), "icawinv" => zeros(0, 0))))
@test_throws ArgumentError NA._set_ica(
    sd_sica("icaweights" => w_sica, "icasphere" => ones(3, 3)),
)
@test_throws ArgumentError NA._set_ica(
    sd_sica("icaweights" => w_sica, "icachansind" => [1.0 2.0 3.0]),
)
@test NA._set_ica_reject(
    sd_sica("reject" => Dict{String, Any}("gcompreject" => [0.0 1.0 1.0])),
    3,
) == [2, 3]
@test isempty(
    NA._set_ica_reject(
        sd_sica("reject" => Dict{String, Any}("gcompreject" => zeros(0, 0))),
        3,
    ),
)
@test isnothing(NA._set_iclabel(sd_sica("etc" => zeros(0, 0)), 2))
il_sica = Dict{String, Any}(
    "ic_classification" => Dict{String, Any}(
        "ICLabel" => Dict{String, Any}(
            "classes" => Any["Brain" "Line Noise"],
            "classifications" => [0.9 0.1; 0.2 0.8],
        ),
    ),
)
@test NA._set_iclabel(sd_sica("etc" => il_sica), 2).class == ["brain", "line_noise"]
@test isnothing(NA._set_iclabel(sd_sica("etc" => il_sica), 3))

@info "Test: import_cnt()"
eeg = import_cnt(joinpath(testfiles_path, "eeg", "eeg-test-cnt.cnt"))
@test eeg.header.recording[:file_type] == "CNT"
@test (sr(eeg), nchannels(eeg), signal_len(eeg)) == (500, 34, 270800)
@test labels(eeg)[1:3] == ["O2", "O1", "Pz"]
@test eeg.data[1, pos(270800), 1] ≈ [
    -42.86018885235535,
    -43.15317089523887,
    -40.299264841887634,
    -46.16379861829046,
    -11.251637300738366,
] rtol = 1e-6
# all channels are scaled to μV: EKG in μV (not mV)
@test eeg.header.recording[:unit][32] == "μV"
@test eeg.data[32, pos(270800), 1] ≈ [
    -90.15840326523175,
    -93.32797671195294,
    -140.2630772467819,
    -13.405559434831957,
    -497.9152718267869,
] rtol = 1e-6
# 359 events; value = trigger code (StimType); MNE places the events 1 sample (2 ms) earlier
@test nrow(eeg.markers) == 359
@test eeg.markers[1:3, :value] == ["4", "4", "1"]
@test eeg.markers[1:3, :start] ≈ [12.996, 14.594, 16.194] .+ 1 / 500

# channel locations: display layout (EEG channels only), fitted to the sphere
@test nrow(eeg.locs) == count(==("eeg"), eeg.header.recording[:channel_type]) == 30
@test all(hypot.(eeg.locs.loc_x, eeg.locs.loc_y, eeg.locs.loc_z) .≈ 1)
l_cnt(l) = eeg.locs[findfirst(==(l), eeg.locs.label), :]
@test l_cnt("Cz").loc_z > 0.99 && l_cnt("Fz").loc_y > 0.8 && l_cnt("Oz").loc_y < -0.99
@test l_cnt("T7").loc_x < -0.99
@test l_cnt("T8").loc_x > 0.99
@test l_cnt("C3").loc_x ≈ -0.7 atol = 0.05
# sample width from the number of samples in the header; not given: 16-bit
f_cnt = joinpath(testfiles_path, "eeg", "eeg-test-cnt.cnt")
@test import_cnt(f_cnt; data_format = :i32).data == eeg.data
cnt_b = read(f_cnt)
cnt_b[865:868] .= 0x00
f_cnt2 = joinpath(tmp, "nosamples.cnt")
write(f_cnt2, cnt_b)
@test signal_len(import_cnt(f_cnt2)) == 2 * signal_len(eeg)
@test import_cnt(f_cnt2; data_format = :i32).data == eeg.data
# recognized by the contents (ANT Neuro files: import_ant())
@test detect_format(f_cnt) === :cnt
@test import_recording(f_cnt).data == eeg.data
@test_throws "import_ant()" import_cnt(
    joinpath(testfiles_path, "eeg", "ant", "eeg-test-ant.cnt"),
)

@info "Test: import_ant()"
# eego recordings (MNE test data); reference values: BrainVision files exported by the ANT software
# (not rounded to the resolution of the .cnt files, 0.0039 μV)
ant_dir = joinpath(testfiles_path, "eeg", "ant")
f_ant = joinpath(ant_dir, "eeg-test-ant.cnt")
@test detect_format(f_ant) === :ant
@test_logs min_level = Base.CoreLogging.Warn detect_format(f_ant)
# 64-bit container (RF64), two blocks of the signal
obj = import_ant(f_ant)
@test obj.header.recording[:file_type] == "ANT"
@test (sr(obj), nchannels(obj), signal_len(obj), nepochs(obj)) == (500, 64, 8216, 1)
@test labels(obj)[1:3] == ["1Z", "2Z", "3Z"]
@test obj.data[1:3, 1, 1] ≈ [-81932.41, 83886.07, -83886.08] atol = 0.02
@test obj.data[1, end, 1] ≈ -83886.08 atol = 0.02
@test sum(obj.data[1, :, 1]) / 8216 ≈ -83868.12823873 atol = 0.004
@test all(==("eeg"), obj.header.recording[:channel_type])
@test obj.header.recording[:reference] == "common (5Z)"
@test obj.header.recording[:recording_date] == "2024-08-29"
@test obj.header.recording[:recording_time] == "16:15:44"
@test obj.header.subject[:last_name] == "test"
# events: the first one is in the signal and in the event file, the second one in the event file
@test obj.markers.type == ["stim", "stim"] && obj.markers.value == ["1000", "1000"]
@test obj.markers.condition == ["user-annot", "user-annot-2"]
@test obj.markers.start ≈ [890, 2639] ./ 500
@test obj.markers.length ≈ [0, 0.2]
# electrodes not connected: impedances unknown
@test all(isnan, obj.header.recording[:impedance])
@test import_recording(f_ant).data == obj.data
# without the event file: triggers only
f_ant2 = joinpath(tmp, "ant_only.cnt")
write(f_ant2, read(f_ant)) # not cp(): the files of the artifacts are read-only
o = import_ant(f_ant2)
@test o.data == obj.data && o.markers.start ≈ [890 / 500] &&
      !hasproperty(o.markers, :condition)
# damaged files: cut, or with an invalid block
ant_b = read(f_ant)
write(f_ant2, ant_b[1:100_000])
@test_throws ArgumentError import_ant(f_ant2)
ant_b[first(NA._ant_chunks(ant_b)["raw3/data"])] = 0xff
write(f_ant2, ant_b)
@test_throws "damaged" import_ant(f_ant2)
@test_throws ArgumentError import_ant(joinpath(testfiles_path, "eeg", "eeg-test-cnt.cnt"))
@test_throws ArgumentError import_ant(f_ant; line_frequency = 0)

# 32-bit container (RIFF), channels with different references
obj = import_ant(joinpath(ant_dir, "eeg-test-ant-riff.cnt"))
@test (sr(obj), nchannels(obj), signal_len(obj)) == (500, 64, 1946)
@test obj.data[1:3, 1, 1] ≈ [-0.27860084, -0.24954273, 0.13562104] atol = 0.007
@test obj.data[(end - 2):end, end, 1] ≈ [-556.77277, -535.84204, -583.43866] atol = 0.007
@test obj.header.recording[:reference] == "common (CPz)"
@test occursin(
    "Channels with another reference: Fp1-Fz, Fpz-Fz, Fp2-Fz, CP3-Cz, CP4-Cz",
    obj.header.notes,
)

# pause of the recording (disconnected amplifier), impedances, bipolar channels
f_ant3 = joinpath(ant_dir, "eeg-test-ant-pause.cnt")
obj = import_ant(f_ant3)
@test (sr(obj), nchannels(obj), signal_len(obj)) == (1000, 88, 9572)
@test obj.data[1, [1, 6075, 6076], 1] ≈ [-3677.0598, -3627.35, -3937.76] atol = 0.004
@test obj.data[(end - 2):end, end, 1] ≈ [-6151.575, -6144.95, -10251.4] atol = 0.004
@test obj.markers.value ==
      ["Amplifier disconnected", "Amplifier reconnected", "gap: 6.345 s"]
@test obj.markers.type == ["annotation", "annotation", "boundary"]
@test obj.markers.start ≈ [6.073, 6.075, 6.075]
ant_imp = obj.header.recording[:impedance]
@test count(!isnan, ant_imp) == 64 && all(isnan, ant_imp[65:88])
@test maximum(ant_imp[1:64]) ≈ 42.43 atol = 0.001
@test all(==("other"), obj.header.recording[:channel_type][65:88])
@test import_ant(f_ant3; detect_type = false).header.recording[:channel_type] ==
      [fill("eeg", 64); fill("other", 24)]
# no segment file: the pause is known from the signal file, but not its duration
cp(f_ant3, f_ant2; force = true)
o = import_ant(f_ant2)
@test o.markers.start[o.markers.type .== "boundary"] ≈ [6.075]
@test o.markers.value[o.markers.type .== "boundary"] == [""]

# blocks of values that are not compressed (16 bits), or with an exception (1, 1 + 1, 2 + 300, 303;
# residuals of 2 bits, exceptions of 10 bits)
ant_x = zeros(Int64, 3)
@test NA._ant_block!(
    ant_x,
    zeros(Int64, 3),
    [0x00, 0x00, 0x05, 0xff, 0xfe, 0x01, 0x00, zeros(UInt8, 5)...],
    0,
) == 56
@test ant_x == [5, -2, 256]
ant_bits = "0001" * "0010" * "1010" * "0"^15 * "1" * "01" * "10" * "0100101100" * "01"
ant_bytes =
    [parse(UInt8, rpad(ant_bits, 48, '0')[(8 * k + 1):(8 * k + 8)]; base = 2) for k = 0:5]
ant_x = zeros(Int64, 4)
@test NA._ant_block!(ant_x, zeros(Int64, 4), [ant_bytes; zeros(UInt8, 5)], 0) == 48
@test ant_x == [1, 2, 302, 303]

@info "Test: import_nk()"
# Nihon Kohden EEG-1100C recordings (MNE test data); reference values: EDF exports
nk_dir = joinpath(testfiles_path, "eeg", "nk")
f_nk = joinpath(nk_dir, "eeg-test-nk.EEG")
@test detect_format(f_nk) === :nk
obj = import_nk(f_nk; encoding = "GBK")
@test obj.header.recording[:file_type] == "NK"
@test (sr(obj), nchannels(obj), signal_len(obj), nepochs(obj)) == (500, 32, 1000, 1)
@test labels(obj)[[1, 21, 23, 30, 32]] == ["Fp1", "M1", "X1", "\$M1", "Events"]
@test obj.header.recording[:channel_type][[1, 20, 21, 23, 30, 32]] ==
      ["eeg", "other", "ref", "other", "other", "mrk"]
@test obj.data[1, 1:3, 1] ≈ [-56.05485637, -52.53923156, -51.56266911] rtol = 1e-6
@test obj.data[19, (end - 2):end, 1] ≈ [-16.69938973, -14.16032737, -9.47282762] rtol = 1e-6
# mark channels: mV
@test obj.header.recording[:unit][[1, 30]] == ["μV", "mV"]
@test obj.data[30, 1, 1] ≈ -12002.9
@test obj.header.recording[:reference] == "common (C3, C4)"
@test obj.header.recording[:recording_date] == "2022-01-01"
@test obj.header.recording[:recording_time] == "04:54:51"
@test obj.header.subject[:id] == "2022010100"
@test occursin("JE-921A", obj.header.notes)
# events: texts in two parts (Chinese, GBK), microseconds, comments of the .cmt file
@test obj.markers.value ==
      ["REC START 16单导 EEG", "600ms", "R peak 1", "1.2s", "R peak 2", "REC END"]
@test obj.markers.start ≈ [0, 0.612, 0.751, 1.211, 1.783, 1.997]
@test all(==("annotation"), obj.markers.type)
# another file of the recording; unknown encoding of the texts
@test import_recording(joinpath(nk_dir, "eeg-test-nk.LOG")).data == obj.data
@test import_nk(joinpath(nk_dir, "eeg-test-nk.21E")).markers.value[2:end] ==
      obj.markers.value[2:end]
@test all(
    in(["eeg", "other", "mrk"]),
    import_nk(f_nk; detect_type = false).header.recording[:channel_type],
)
@test_throws ArgumentError import_nk(f_nk; encoding = "x")
@test_throws ArgumentError import_nk(f_nk; block = 2)
@test_throws ArgumentError import_nk(f_nk; line_frequency = 0)
@test_throws ArgumentError import_nk(joinpath(testfiles_path, "eeg", "eeg-test-bv.eeg"))

# signals and channels only
f_nk2 = joinpath(nk_dir, "eeg-test-nk-2.EEG")
obj = import_nk(f_nk2)
@test (sr(obj), nchannels(obj), signal_len(obj)) == (200, 26, 5800)
@test labels(obj)[1:2] == ["Fp2", "Fp1"]
@test obj.data[1, 1:3, 1] ≈ [-193.164224, -297.07046842, 109.277166] rtol = 1e-6
@test obj.data[19, (end - 2):end, 1] ≈ [71.77716802, 128.32013373, -56.93376257] rtol = 1e-6
@test nrow(obj.markers) == 0
# default labels (no .21e file)
nk_b = read(f_nk2)
f_nk3 = joinpath(tmp, "nk.eeg")
write(f_nk3, nk_b)
o = import_nk(f_nk3)
@test o.data == obj.data && labels(o)[[1, 2, 24]] == ["Fp1", "Fp2", "Mark1"]

# edited copies: a second part of the recording (copy of the first one, data block at 6142) that
# starts 40 s after the first one (29 s)
nk_u32(x) = reinterpret(UInt8, [UInt32(x)])
nk_part = nk_b[6143:end]
nk_part[21:26] = [0x19, 0x04, 0x03, 0x16, 0x00, 0x56]
nk_b2 = [nk_b; nk_part]
nk_b2[0x400 + 18] = 2
nk_b2[(0x400 + 39):(0x400 + 42)] = nk_u32(length(nk_b))
write(f_nk3, nk_b2)
o = import_nk(f_nk3)
@test signal_len(o) == 2 * 5800 && o.data[:, 5801:end, 1] == obj.data[:, :, 1]
@test o.markers.type == ["boundary"] && o.markers.start == [29] &&
      o.markers.value == ["gap: 11 s"]
o = import_nk(f_nk3; block = 2)
@test o.data == obj.data && o.header.recording[:recording_time] == "16:00:56"
# parts with different sampling rates
nk_b2[length(nk_b) + 27] = 100
write(f_nk3, nk_b2)
@test_throws "block" import_nk(f_nk3)
@test sr(import_nk(f_nk3; block = 1)) == 200
# incomplete signals
write(f_nk3, nk_b[1:(end - 52 * 800)])
@test import_nk(f_nk3).data == obj.data[:, 1:5000, :]
# EEG-1200A: the channels (16-bit numbers) and the signals are in extended blocks; a recording
# with two pauses (MNE test data, CC0); reference values: MNE-Python 1.14 (development version)
f_nk4 = joinpath(nk_dir, "eeg-test-nk-pause.EEG")
@test detect_format(f_nk4) === :nk
obj = import_nk(f_nk4)
@test (sr(obj), nchannels(obj), signal_len(obj)) == (1000, 67, 17000)
@test obj.header.recording[:recording_date] == "2026-09-18"
@test obj.header.recording[:recording_time] == "06:12:01"
@test obj.data[1, pos(17000), 1] ≈ [11.13264002, 4.78498412, 13.67170239, 28.61310784, 32.42170138] rtol = 1e-6
@test obj.data[65, pos(17000), 1] ≈ [39.15998227, 54.58966894, 61.32794983, 10.93732753, 21.28888948] rtol = 1e-6
# samples at the pauses
@test obj.data[1, [10000, 10001, 14000, 14001], 1] ≈ [31.83576391, 26.65998294, 34.37482628, 24.90217053] rtol = 1e-6
nk_m = obj.markers[obj.markers.type .== "boundary", :]
@test nk_m.start == [10, 14] && nk_m.value == ["gap: 1 s", "gap: 1 s"]
# events: time in the recording, without the pauses
nk_m = obj.markers[startswith.(obj.markers.value, "REC START"), :]
@test nk_m.start == [0, 10, 14]
o = import_nk(f_nk4; block = 2)
@test o.data == obj.data[:, 10001:14000, :]
@test o.header.recording[:recording_time] == "06:12:12"
# edited copy: the duration of the last part (data block at 1894867) was not saved
nk_b2 = read(f_nk4)
nk_b2[(1894867 + 45):(1894867 + 48)] .= 0x00
write(f_nk3, nk_b2)
@test import_nk(f_nk3).data == obj.data
# inputs without a label
@test NA._nk_channel_type(256, "Ch257", "", true) == "other"
@test NA._nk_channel_type(256, "LA1", "", true) == "eeg"

@info "Test: import_ctf()"
# public CTF datasets (MNE test data); reference values: MNE-Python
ctf_dir = joinpath(testfiles_path, "meg", "ctf")
f_ctf = joinpath(ctf_dir, "testdata_ctf_mc.ds")
@test detect_format(f_ctf) === :ctf
obj = import_ctf(f_ctf)
@test (sr(obj), nchannels(obj), signal_len(obj), nepochs(obj)) == (1200, 333, 6000, 1)
@test NA.datatype(obj) == "meg" && obj.header.recording[:file_type] == "CTF"
@test [
    count(==(t), obj.header.recording[:channel_type]) for
    t in ("grad", "meg_ref", "mrk", "other")
] ==
      [271, 27, 2, 33]
k = findfirst(==("MLC11"), labels(obj))
@test obj.header.recording[:unit][k] == "fT"
@test obj.data[k, [1, 2, 6000], 1] ≈ [0, 380.5379337660807, 437.05346848381544]
# sensor positions: head coordinates (mm)
@test Vector(obj.locs[1, [:loc_x, :loc_y, :loc_z]]) ≈ [-0.690353, 14.660381, 103.741877] atol =
    1e-5
# MarkerFile.mrk
@test nrow(obj.markers) == 36
@test obj.markers.start[1:3] ≈ [0, 0.1425, 0.285] && all(==("HDAC006"), obj.markers.value)
# a file of the dataset
@test import_recording(joinpath(f_ctf, "testdata_ctf_mc.meg4")).data == obj.data
# trials with a pause between them (99 s): epochs or a continuous signal
f_ctf = joinpath(ctf_dir, "testdata_ctf_short_discontinuous.ds")
obj = import_ctf(f_ctf)
@test (nchannels(obj), epoch_len(obj), nepochs(obj)) == (356, 1201, 2)
@test obj.epochs.onset ≈ [0, 100] atol = 0.002
o = import_ctf(f_ctf; continuous = true)
@test (signal_len(o), nepochs(o)) == (2402, 1)
@test o.data[:, 1202:2402, 1] == obj.data[:, :, 2]
@test o.markers.type == ["boundary"] && o.markers.value == ["gap: 99.0 s"]
@test o.markers.start ≈ [1201 / 1200]
k = findfirst(==("MLC11"), labels(o))
@test o.data[k, [1, 2, 2402], 1] ≈
      [-68633.87314589707, -68637.20767147891, -67313.40101548842]
@test_throws ArgumentError import_ctf(f_ctf; continuous = true, category = 1)
# averaged dataset (ERF); bad channels (the names of the subject and operator were removed)
f_ctf = joinpath(ctf_dir, "somMDYO-18av.ds")
obj = import_ctf(f_ctf)
@test NA.datatype(obj) == "avg" && size(obj.data) == (181, 313, 1)
@test obj.header.recording[:nave] == 302
@test labels(obj)[obj.header.recording[:bad_channel]] ==
      ["MRT11", "MRT12", "MRT21", "MRT22", "MRT23", "MRT31", "MRT32"]
k = findfirst(==("MLC11"), labels(obj))
@test obj.data[k, 1:2, 1] ≈ [160328.12334912224, 160327.05628097896]
@test obj.header.recording[:recording_date] == "2000-04-13"
@test_throws ArgumentError import_ctf(f_ctf; continuous = true)
@test_throws ArgumentError import_ctf(f_ctf; line_frequency = 0)
@test_throws ArgumentError import_ctf(joinpath(ctf_dir, "no_such.ds"))
# edited copy: a bad segment; signals missing
ctf_tmp = joinpath(tmp, "copy.ds")
mkpath(ctf_tmp)
for f in ("testdata_ctf_mc.res4", "testdata_ctf_mc.meg4")
    write(joinpath(ctf_tmp, f), read(joinpath(ctf_dir, "testdata_ctf_mc.ds", f)))
end
write(joinpath(ctf_tmp, "bad.segments"), "1\t\t1.5\t\t2.25\n")
o = import_ctf(ctf_tmp)
ctf_bad = o.markers[o.markers.type .== "BAD", :]
@test ctf_bad.start ≈ [1.5] && ctf_bad.length ≈ [0.75]
# without MarkerFile.mrk: events of the trigger channel
@test all(in(["BAD", "stim"]), o.markers.type) && nrow(o.markers) > 1
rm(joinpath(ctf_tmp, "testdata_ctf_mc.meg4"))
@test_throws ArgumentError import_ctf(ctf_tmp)

@info "Test: import_kit()"
# public KIT/Yokogawa recordings (MNE test data); reference values: MNE-Python
kit_dir = joinpath(testfiles_path, "meg", "kit")
f_kit = joinpath(kit_dir, "test_as-raw.con")
@test detect_format(f_kit) === :kit
obj = import_kit(f_kit)
@test (sr(obj), nchannels(obj), signal_len(obj), nepochs(obj)) == (1000, 256, 200, 1)
@test [
    count(==(t), obj.header.recording[:channel_type]) for t in ("grad", "meg_ref", "eeg")
] == [157, 3, 32]
@test obj.data[1, [1, 2, 200], 1] ≈ [54.081544921875, 21.0317119140625, 6.009060546875]
@test Vector(obj.locs[1, [:loc_x, :loc_y, :loc_z]]) ≈ [-24.261, 121.393, 39.18]
@test nrow(obj.markers) == 1
@test obj.header.recording[:recording_date] == "2012-04-16"
# head coordinates stored in the file, triggers
obj = import_kit(joinpath(kit_dir, "Example_PQA160C_1001-export_anonymyze.con"))
@test (sr(obj), nchannels(obj), signal_len(obj)) == (2000, 186, 2000)
@test obj.data[1, [1, 2, 2000], 1] ≈ [85.90809375, -59.39325, -242.87596875]
@test Vector(obj.locs[1, [:loc_x, :loc_y, :loc_z]]) ≈ [-22.168228, 118.902988, 100.30564] atol =
    1e-5
@test obj.header.recording[:dev_head_t][1:3, 4] ≈ [1.602094, 4.067823, 17.808398] / 1000 atol =
    1e-6
@test obj.markers.start ≈ [0.2055, 0.563, 0.9205]
@test all(==("TRIGGER 001"), obj.markers.value)
# head coordinates from the marker coils and the digitizer
f_kit2 = joinpath(kit_dir, "MQKIT_125_2sec.con")
kit_mrk, kit_elp = joinpath(kit_dir, "MQKIT_125.mrk"), joinpath(kit_dir, "MQKIT_125.elp")
obj = import_kit(f_kit2)
@test Vector(obj.locs[1, [:loc_x, :loc_y, :loc_z]]) ≈ [54.725, -41.582, 145.513]
obj = import_kit(f_kit2; mrk = kit_mrk, elp = kit_elp)
@test (nchannels(obj), signal_len(obj)) == (192, 2000)
@test obj.data[1, [1, 2, 2000], 1] ≈
      [1846.4257232666016, 1899.3759521484376, 4825.303115844727]
@test obj.header.recording[:dev_head_t][1:3, 4] ≈ [-11.584472, -30.517455, 37.71917] / 1000 atol =
    1e-6
@test_throws ArgumentError import_kit(f_kit2; mrk = kit_mrk)
@test_throws ArgumentError import_kit(joinpath(testfiles_path, "meg", "meg-test-fiff.fif"))
@test_throws ArgumentError import_kit(joinpath(kit_dir, "no_such.con"))
# averaged file (a marker measurement; the average of 8 epochs, 100 samples before the trigger);
# reference values: the stored numbers multiplied by the calibration read by MNE-Python
@test detect_format(kit_mrk) === :kit
obj = import_kit(kit_mrk)
@test datatype(obj) == "avg" && obj.header.recording[:nave] == NA._nave(obj) == 8
@test (sr(obj), nchannels(obj), epoch_len(obj), nepochs(obj)) == (1000, 192, 1700, 1)
@test obj.epoch_time[[1, 101]] ≈ [-0.1, 0] atol = 1e-9
@test obj.data[1, [1, 2, 101, 1700], 1] ≈
      [-114.76108074, -109.42335606, -104.08563137, -50.70838451] rtol = 1e-6
@test obj.data[101, [1, 2, 101, 1700], 1] ≈
      [-230.61346531, 106.86965466, -129.36852932, -269.98649597] rtol = 1e-6
# edited copies: 4 epochs of 50 samples, 10 of them before the trigger; an average without signal
kit_b = read(f_kit)
kit_o = Int64(reinterpret(UInt32, kit_b[129:132])[1])
kit_b2 = copy(kit_b)
kit_b2[(kit_o + 1):(kit_o + 4)] = reinterpret(UInt8, Int32[3])
kit_b2[(kit_o + 13):(kit_o + 28)] = reinterpret(UInt8, Int32[50, 10, 4, 4])
write(joinpath(tmp, "epochs.con"), kit_b2)
o = import_kit(joinpath(tmp, "epochs.con"))
obj = import_kit(f_kit)
@test (epoch_len(o), nepochs(o)) == (50, 4) && o.epoch_time[1] ≈ -0.01
@test reshape(o.data, 256, 200) == obj.data[:, :, 1]
kit_b2[(kit_o + 1):(kit_o + 4)] = reinterpret(UInt8, Int32[2])
write(joinpath(tmp, "epochs.con"), kit_b2)
@test_throws "averaged signal" import_kit(joinpath(tmp, "epochs.con"))

@info "Test: import_bti()"
# public BTi/4D phantom recording (MNE test data); reference values: MNE-Python
bti_dir = joinpath(testfiles_path, "meg", "bti")
@test detect_format(bti_dir) === detect_format(joinpath(bti_dir, "c,rfDC")) === :bti
obj = import_bti(bti_dir)
@test (sr(obj), nchannels(obj), signal_len(obj), nepochs(obj)) == (1018, 279, 458, 1)
@test [
    count(==(t), obj.header.recording[:channel_type]) for t in ("mag", "meg_ref", "mrk")
] == [248, 23, 2]
k = findfirst(==("A1"), labels(obj))
@test obj.data[k, [1, 2, 458], 1] ≈
      [24.91430015582035, 24.91430015582035, -24.91430015582035]
@test Vector(obj.locs[1, [:loc_x, :loc_y, :loc_z]]) ≈ [-27.596046, 27.444235, 101.708945] atol =
    1e-5
@test obj.markers.value == fill("4", 5)
@test obj.markers.start[2] ≈ 0.100196 atol = 1e-6
@test import_recording(joinpath(bti_dir, "c,rfDC")).data == obj.data
# signal file without config
write(joinpath(tmp, "c,rfDC"), read(joinpath(bti_dir, "c,rfDC")))
@test_throws ArgumentError import_bti(joinpath(tmp, "c,rfDC"))
@test import_bti(joinpath(tmp, "c,rfDC"); config = joinpath(bti_dir, "config")).data ==
      obj.data
@test_throws ArgumentError import_bti(joinpath(testfiles_path, "meg", "ctf"))

@info "Test: import_fil()"
# public FIL OPM-MEG recording (MNE test data; the first second); reference values: MNE-Python
fil_name = "sub-noise_ses-001_task-noise220622_run-001"
f_fil = joinpath(testfiles_path, "meg", "fil", "$(fil_name)_meg.bin")
@test detect_format(f_fil) === :fil
obj = import_fil(f_fil)
@test (sr(obj), nchannels(obj), signal_len(obj)) == (6000, 82, 6000)
@test [count(==(t), obj.header.recording[:channel_type]) for t in ("mag", "mrk")] == [74, 8]
k = findfirst(==("G2-DU-Y"), labels(obj))
@test obj.data[k, [1, 2, 6000], 1] ≈ [-303728.25, -303424.125, -299653.0]
@test Vector(obj.locs[1, [:loc_x, :loc_y, :loc_z]]) ≈ [50.876492, -42.843504, 43.450556] atol =
    1e-5
@test import_recording(f_fil).data == obj.data
@test import_bids(f_fil).data == obj.data
@test_throws ArgumentError import_fil(f_fil; precision = Int16)
write(joinpath(tmp, "x_meg.bin"), zeros(UInt8, 100))
@test_throws ArgumentError import_fil(joinpath(tmp, "x_meg.bin"))

@info "Test: import_artemis123()"
# public ARTEMIS123 phantom recording (MNE test data); reference values: MNE-Python
f_art = joinpath(
    testfiles_path, "meg", "artemis123",
    "Artemis_Data_2017-04-14-10h-38m-59s_Phantom_1k_HPI_1s",
)
@test detect_format(f_art * ".bin") === detect_format(f_art * ".txt") === :artemis123
obj = import_artemis123(f_art * ".bin")
@test (sr(obj), nchannels(obj), signal_len(obj)) == (1000, 176, 1000)
@test [count(==(t), obj.header.recording[:channel_type]) for t in ("grad", "meg_ref")] ==
      [123, 12]
k = findfirst(==("MEG_059"), labels(obj))
@test obj.data[k, [1, 2, 1000], 1] ≈
      [-23879.07207012177, -27610.13209819794, -30124.135315418247]
@test Vector(obj.locs[1, [:loc_x, :loc_y, :loc_z]]) ≈ [-50.209959, 39.764209, 74.038207] atol =
    1e-5
@test count(obj.header.recording[:bad_channel]) == 14
@test import_recording(f_art * ".txt").data == obj.data
@test_throws ArgumentError import_artemis123(
    joinpath(testfiles_path, "meg", "meg-test-fiff.fif"),
)

@info "Test: import_fiff()"
meg = import_fiff(joinpath(testfiles_path, "meg", "meg-test-fiff.fif"))
@test meg.header.recording[:data_type] == "meg"
@test meg.header.recording[:file_type] == "FIFF"
@test (sr(meg), nchannels(meg), signal_len(meg)) == (1000, 327, 32000)
@test labels(meg)[1] == "IASX+"
@test meg.header.recording[:channel_type][[12, 13]] == ["mag", "grad"]
@test meg.header.recording[:unit][[12, 13]] == ["fT", "fT/cm"]
@test nrow(meg.locs) == 0 || locs_coord(meg) == (system = "", unit = "m", guessed = false)
@test meg.data[12, pos(32000), 1] ≈ [
    37475.75757133061,
    47371.71169613672,
    37014.06476161138,
    -2739.7155741580623,
    -558.0902095507164,
] rtol = 1e-9
@test meg.data[13, pos(32000), 1] ≈ [
    -73.67706281630497,
    193.15338089679952,
    93.58978249638739,
    -304.6646111052611,
    205.10101270484896,
] rtol = 1e-9
# DACQ events = MNE find_events(STI101): 10 events, 17.944 … 26.985 s, codes 1-10
@test nrow(meg.markers) == 10
@test meg.markers[[1, 2, 10], :start] ≈ [17.944, 18.945, 26.985]
@test meg.markers[!, :value] == string.(1:10)
# durations: the same as of the pulses of the trigger channel
meg_t = deepcopy(meg)
meg_t.markers = meg.markers[1:0, :]
channel2marker!(meg_t; ch = labels(meg)[findfirst(contains(r"^STI ?101$"), labels(meg))])
@test meg.markers.length ≈ meg_t.markers.length && all(>(0), meg.markers.length)
@test meg.markers.value == meg_t.markers.value
@test meg.header.recording[:first_time] == 9.0
# labels: "MEG0111" in the file → "MEG 0111" (spacing only, leading zeros kept); raw labels with clean_labels = false
meg_raw =
    import_fiff(joinpath(testfiles_path, "meg", "meg-test-fiff.fif"); clean_labels = false)
@test labels(meg_raw) ==
      load_fiff(joinpath(testfiles_path, "meg", "meg-test-fiff.fif"); read_data = false)[1][:meas_info][:ch_names]
@test labels(meg)[12:13] == replace.(labels(meg_raw)[12:13], r"^MEG(?=\d)" => "MEG ")
@test all(
    occursin.(
        r"^MEG \d{4}$",
        labels(meg)[meg.header.recording[:channel_type] .∈ Ref(["mag", "grad"])],
    ),
)
@test meg_raw.data == meg.data
meg = import_fiff(joinpath(testfiles_path, "meg", "meg-test-fiff.fiff"))
# start of the acquisition (the first sample is `first_time` later)
@test meg.header.recording[:recording_date] == "2016-09-26" &&
      meg.header.recording[:recording_time] == "15:25:51"
@test NA._recording_start(meg) == 15 * 3600 + 25 * 60 + 51 + 9.0
@test nchannels(meg) == 327
# non-integer sampling rate (600.615 Hz): stored as 601 Hz without resampling (MEG data must not be
# resampled before Maxwell filtering); the markers stay at their samples
meg = import_fiff(joinpath(testfiles_path, "meg", "test_raw.fif"))
# low-pass and high-pass frequencies as stored in the file (MNE-Python: 172.176 Hz, 0.1 Hz)
@test all(≈(172.1763; atol = 1e-3), meg.header.recording[:lowpass])
@test all(≈(0.1; atol = 1e-6), meg.header.recording[:highpass])
@test length(meg.header.recording[:lowpass]) == nchannels(meg)
@test !haskey(meg.header.recording, :prefiltering)
@test (sr(meg), nchannels(meg), signal_len(meg)) == (601, 376, 14400)
# MNE: ch_names[:3] == ["MEG 0113", "MEG 0112", "MEG 0111"]
@test labels(meg)[1:3] == ["MEG 0113", "MEG 0112", "MEG 0111"]
@test meg.data[3, pos(14400), 1] ≈ [
    101.07422236953386,
    63.17138898095866,
    -12.634277796191732,
    12.634277796191732,
    -214.78272253525944,
] rtol = 1e-9
@test meg.data[1, pos(14400), 1] ≈
      [96.43554807784935, 0.0, -28.930664423354806, 57.86132884670961, -38.574219231139736] rtol =
    1e-9 atol = 1e-9
@test meg.data[316, pos(14400), 1] ≈ [
    11.398925963135298,
    9.850158848578872,
    -10.283813640654671,
    0.6195068458225705,
    29.05487106907856,
] rtol = 1e-9
# MNE find_events(STI 014): 32 events at samples 2177, 2545, 2971, 3419, 3852 (from the first sample), codes 2, 3, 1, 4, 2
@test nrow(meg.markers) == 32
@test round.(Int64, meg.markers[1:5, :start] .* sr(meg)) == [2177, 2545, 2971, 3419, 3852]
@test meg.markers[1:5, :value] == ["2", "3", "1", "4", "2"]
@test_throws ArgumentError import_fiff(joinpath(testfiles_path, "locs", "locs.ced"))

# epochs (MNE: 6 epochs, event 1)
f_ep = joinpath(testfiles_path, "eeg", "eeg-test-epochs.fif")
ep_fif = import_fiff(f_ep)
@test size(ep_fif.data) == (1, 35201, 6) && sr(ep_fif) == 16000
@test ep_fif.epoch_time[1] == -0.2 && all(==("1"), ep_fif.epochs.condition)
@test ep_fif.epochs.onset[1:2] ≈ [1022609, 2060515] ./ 16000 .- 0.2
@test nrow(ep_fif.markers) == 6
@test size(import_fiff(f_ep; category = "1").data, 3) == 6
@test_throws ArgumentError import_fiff(f_ep; category = "x")
# average (MNE: condition "3", 198 epochs, 94 channels)
av_fif = import_fiff(joinpath(testfiles_path, "meg", "meg-test-average.fif"))
@test datatype(av_fif) == "avg" && size(av_fif.data) == (94, 3001, 1) && sr(av_fif) == 6000
@test av_fif.epoch_time[1] ≈ -0.1 && av_fif.epoch_time[end] ≈ 0.4
@test av_fif.epochs.condition == ["3"] && occursin("198", av_fif.header.notes)
@test av_fif.header.recording[:nave] == NA._nave(av_fif) == 198
@test av_fif.data[1:2, 1:3, 1] ≈
      [               15.338127191869429 14.525825553180622 13.709545185229336;
    -30.654813877679636 -30.096822847823496 -29.542675125476414] rtol = 1e-6
# gap: copy of an exported file with a skip of one buffer (tag 301: Int32, 4 bytes) before the
# 3rd data buffer (tag 300)
skip_o = import_set(joinpath(testfiles_path, "eeg", "eeg-test-10events.set"))
f_skip = joinpath(tmp, "skip_raw.fif")
export_fiff(skip_o; file_name = f_skip)
skip_b = read(f_skip)
skip_pos = let pos_b = Int64[], o = 0
    while o + 16 <= length(skip_b)
        kind, _, sz, nxt = ntoh.(reinterpret(Int32, skip_b[(o + 1):(o + 16)]))
        kind == 300 && push!(pos_b, o)
        o += 16 + sz
        nxt == -1 && break
    end
    pos_b
end
skip_n = signal_len(skip_o) ÷ length(skip_pos)
write(
    f_skip,
    [
        skip_b[1:skip_pos[3]]
        reinterpret(UInt8, hton.(Int32[301, 3, 4, 0, 1]))
        skip_b[(skip_pos[3] + 1):end]
    ],
)
skip_f = import_fiff(f_skip)
@test signal_len(skip_f) == signal_len(skip_o) + skip_n
@test all(iszero, skip_f.data[:, (2 * skip_n + 1):(3 * skip_n), 1])
@test skip_f.data[:, (3 * skip_n + 1):end, 1] ≈ skip_o.data[:, (2 * skip_n + 1):end, 1] rtol =
    1e-6
skip_m = skip_f.markers[startswith.(skip_f.markers.value, "BAD_ACQ_SKIP"), :]
@test skip_m.type == ["BAD"] && skip_m.start ≈ [2 * skip_n / sr(skip_o)]
@test skip_m.length ≈ [skip_n / sr(skip_o)]
@test count(==("boundary"), skip_f.markers.type) == 2

@info "Test: load_fiff()"
fiff, fobj, fb = load_fiff(joinpath(testfiles_path, "meg", "meg-test-fiff.fif"))
@test fiff[:meas_info][:sfreq] == 1000.0
@test fiff[:meas_info][:nchan] == 327
@test size(fiff[:raw_data][:data]) == (327, 32000)
@test size(fb, 2) == 6
fiff, _, _ =
    load_fiff(joinpath(testfiles_path, "meg", "meg-test-fiff.fif"); read_data = false)
@test isnothing(fiff[:raw_data])

@info "Test: gzip-compressed FIFF files"
# compressed copies of the test files
gz_dir = mkpath(joinpath(tmp, "fif_gz"))
gz_bytes(f) = NA.CodecZlib.transcode(NA.CodecZlib.GzipCompressor, read(f))
function gz_copy(f, name = basename(f) * ".gz")
    write(joinpath(gz_dir, name), gz_bytes(f))
    return joinpath(gz_dir, name)
end
f_fif = joinpath(testfiles_path, "meg", "test_raw.fif")
f_gz = gz_copy(f_fif)
@test NA._ext_format("a.fif.gz") === NA._ext_format("a.FIFF.GZ") === :fiff
@test all(NA._is_fiff_name, ("a.fif", "a.fiff", "a.fif.gz", "a.FIF.GZ"))
@test !any(NA._is_fiff_name, ("a.gz", "a.fif.zip", "a_fif.gz", "a.csv.gz"))
@test NA._sniff_format(f_gz) === :fiff
@test detect_format(f_gz) === :fiff
meg, meg_gz = import_fiff(f_fif), import_recording(f_gz)
@test meg_gz.data == meg.data && meg_gz.locs == meg.locs && meg_gz.markers == meg.markers
@test import_locs(f_gz) == import_locs(f_fif)
# recognized by its content without the extension
@test load_fiff(gz_copy(f_fif, "noext"); read_data = false)[1][:meas_info][:nchan] == 376
@test detect_format(joinpath(gz_dir, "noext")) === :fiff
# epochs
@test import_fiff(gz_copy(joinpath(testfiles_path, "eeg", "eeg-test-epochs.fif"))).data ==
      import_fiff(joinpath(testfiles_path, "eeg", "eeg-test-epochs.fif")).data
# split files compressed after they were saved: the parts are linked by their original names;
# only some of the parts compressed
fs = export_fiff(meg; file_name = joinpath(gz_dir, "split_raw.fif"), split_size = 0.008)
@test length(fs) == 3
meg_split = import_fiff(fs[1])
fs_gz = gz_copy.(fs)
rm(fs[2])
@test import_fiff(fs[1]).data == meg_split.data
rm(fs[1]), rm(fs[3])
@test import_fiff(fs_gz[1]).data == meg_split.data
# source analysis files of MNE-Python
let d = joinpath(testfiles_path, "mesh")
    for (f, fn) in (
        ("sample_audvis_raw-trans.fif", import_trans),
        ("mne-test-info.fif", import_hpi),
        ("sample-320-bem.fif", f -> import_bem(f).conductivity),
        ("mne-test-loose-inv.fif", f -> import_inv(f).labels),
        ("mne-test-dig.fif", import_dig),
        ("mne-test-surf-src.fif", f -> import_src(f).vertices),
        ("mne-test-60ch-cov.fif", f -> import_cov(f).cov),
        ("mne-test-meg-eeg-fwd.fif", f -> import_fwd(f).labels),
        ("fsaverage-fiducials.fif", import_landmarks),
    )
        @test isequal(fn(gz_copy(joinpath(d, f))), fn(joinpath(d, f)))
    end
end
# not a FIFF file, damaged file
write(
    joinpath(gz_dir, "x_raw.fif.gz"),
    gz_bytes(joinpath(testfiles_path, "locs", "locs.ced")),
)
@test_throws ArgumentError import_fiff(joinpath(gz_dir, "x_raw.fif.gz"))
@test_throws ArgumentError load_fiff(joinpath(gz_dir, "x_raw.fif.gz"))
write(joinpath(gz_dir, "t_raw.fif.gz"), read(f_gz)[1:(end ÷ 2)])
@test_throws ArgumentError import_fiff(joinpath(gz_dir, "t_raw.fif.gz"))

@info "Test: FIFF import helpers"
fiff, fobj, fb = load_fiff(joinpath(testfiles_path, "meg", "test_raw.fif"))
mi = fiff[:meas_info]
@test NA._fiff_get(fobj, "nchan"; block = "meas_info") == 376
@test NA._fiff_get(fobj, "sfreq") ≈ 600.614990234375
@test length(NA._fiff_getall(fobj, "ch_info")) == 376
@test isnothing(NA._fiff_get(fobj, "no_such_tag_name_xyz"))
@test length(NA._fiff_instances(fobj, "meas_info")) == 1
@test NA._fiff_name_list("A:B{COLON}C") == ["A", "B:C"]
@test NA._fiff_name_list(nothing) == String[]
@test NA._fiff_vec(nothing) == Any[]
@test NA._fiff_vec(5) == [5]
@test NA._fiff_vec([1, 2]) == [1, 2]
@test isnothing(NA._fiff_nan2nothing(NaN))
@test NA._fiff_nan2nothing(1.5) == 1.5
@test NA._fiff_labels(mi) ==
      labels(import_fiff(joinpath(testfiles_path, "meg", "test_raw.fif")))
# sphere fit: points on a known sphere
θ = range(0.1, 3.0; length = 20)
φ = range(0, 2π; length = 20)
sp_pts = reduce(
    vcat,
    [
        [0.1 + 0.09 * sin(a) * cos(b) -0.02 + 0.09 * sin(a) * sin(b) 0.04 + 0.09 * cos(a)] for (a, b) in zip(θ, φ)
    ],
)
c_s, r_s = NA._fiff_fit_sphere(sp_pts)
@test c_s ≈ [0.1, -0.02, 0.04] && r_s ≈ 0.09
@test_throws ArgumentError NA._fiff_fit_sphere(sp_pts[1:3, :])
# MNE-Python: info["dev_head_t"], fit_sphere_to_headshape(info, dig_kinds = ("eeg", "extra"))
R_t, t_t = NA._fiff_dev_head_t(mi)
@test R_t ≈
      [                                                                  0.9914199709892273 -0.039936363697052 -0.12446729093790054;
    0.06066115200519562 0.984011709690094 0.1674562394618988;
    0.11578965932130814 -0.17356973886489868 0.9779911637306213] rtol = 1e-6
@test t_t ≈ [-0.006129309069365263, 6.360560655593872e-05, 0.06474152207374573] rtol = 1e-6
@test NA._fiff_head_origin(mi) ≈
      [-0.003430428724524391, 0.014118320507103961, 0.05298561185550042] atol = 1e-6
@test all(p -> length(p) == 3, NA._fiff_hsp(mi))
@test isnothing(
    NA._fiff_next_file(fobj, joinpath(testfiles_path, "meg", "test_raw.fif")),
)
@test NA._fiff_locs(mi, NA._fiff_labels(mi)) ==
      import_locs(joinpath(testfiles_path, "meg", "test_raw.fif"))
# raw data: uncalibrated buffers = the data read by load_fiff()
buf, fb2, insts =
    open(NA._create_fiff_block, joinpath(testfiles_path, "meg", "test_raw.fif"))
raw_inst = NA._fiff_instances(fobj, "raw_data")[1]
rd = NA._fiff_raw_data(buf, fb2, insts, raw_inst, 376)
@test rd[1] == fiff[:raw_data][:data]
# HPI coils: MNE-Python get_chpi_info(): 83, 143, 203, 263, 323 Hz
fiff_m, _, _ = load_fiff(joinpath(testfiles_path, "meg", "SSS", "test_move_anon_raw.fif"))
hpi = NA._fiff_hpi(fiff_m[:meas_info])
@test hpi[:freqs] == [83.0, 143.0, 203.0, 263.0, 323.0]
@test size(hpi[:dig]) == (5, 3)

@info "Test: import_locs() (FIFF)"
l = import_locs(joinpath(testfiles_path, "meg", "meg-test-fiff.fif"))
@test l isa DataFrame
@test all(
    in(labels(import_fiff(joinpath(testfiles_path, "meg", "meg-test-fiff.fif")))),
    l[!, :label],
)
# original labels
l2 = import_locs(joinpath(testfiles_path, "meg", "meg-test-fiff.fif"); clean_labels = false)
@test l2[!, Not(:label)] == l[!, Not(:label)] && nrow(l2) == nrow(l)
# locations of a FIFF file added to a recording
let m = import_fiff(joinpath(testfiles_path, "meg", "meg-test-fiff.fif"))
    m2 = load_locs(
        deepcopy(m); file_name = joinpath(testfiles_path, "meg", "meg-test-fiff.fif"),
    )
    @test issubset(m2.locs.label, labels(m)) && nrow(m2.locs) >= nrow(m.locs)
end
# centered, kept in meters: sensors lie roughly 5-20 cm from the head center
@test 0.05 < maximum(sqrt.(l.loc_x .^ 2 .+ l.loc_y .^ 2 .+ l.loc_z .^ 2)) < 0.2

@info "Test: import_digitrack()"
eeg = import_digitrack(joinpath(testfiles_path, "eeg", "eeg-test-digitrack.txt"))
@test eeg.header.recording[:file_type] == "Digitrack"
@test (sr(eeg), nchannels(eeg)) == (256, 24)
# first rows of the file: 230, 4,83e+03, … 193 / 339, …, -116
@test eeg.data[[1, 2, 24], 1, 1] == [230.0, 4830.0, 193.0]
@test eeg.data[24, 2, 1] == -116.0
# Digitrack exports all channels in μV
@test eeg.header.recording[:unit][24] == "μV"

@info "Test: import_dtee()"
dtee_dir = joinpath(testfiles_path, "eeg", "dtee")
dtee_base = joinpath(dtee_dir, "exam-\$ver{abb7c439-f499-4419-87a3-18640a2481e5}")
@test detect_format(dtee_dir) === :dtee
@test detect_format(dtee_base * ".eef") === :dtee
eeg = import_recording(dtee_dir)
@test eeg.data == import_dtee(dtee_base * ".eef").data
@test eeg.header.recording[:file_type] == "DigiTrack"
@test (sr(eeg), nchannels(eeg), epoch_len(eeg)) == (256, 25, 324751)
@test labels(eeg)[[1, 21, 22, 24, 25]] == ["Fp1", "Pz", "EOG1", "EKG", "Marker"]
@test eeg.header.recording[:channel_type][[1, 22, 24, 25]] == ["eeg", "eog", "ecg", "mrk"]
@test eeg.header.recording[:recording_date] == "2024-04-09"
@test eeg.header.recording[:recording_time] == "09:37:56.15"
# reference: raw EDF+ export of the same exam (common resolution 0.17936 μV, i.e. equal
# within one EDF step; the EDF is zero-padded to whole data records)
ref = import_edf(dtee_base * ".edf")
@test maximum(abs.(eeg.data[1:24, :, 1] .- ref.data[1:24, 1:epoch_len(eeg), 1])) < 0.18
# events: pauses are not stored in the signal; times relative to the exam start
@test DataFrames.nrow(eeg.markers) == 66
@test eeg.markers[1, :value] == "Technical_ExamStart" && eeg.markers[1, :start] == 0
@test eeg.markers[2, :value] == "Eyes_Opened"
@test eeg.markers[2, :start] ≈ 510.749 atol = 0.001
@test "Stimulation_HyperventilationIsGoing 10" in eeg.markers[!, :value]
# event codes in the marker channel (eyes opened: 0x0100) at the event time (± 1 sample)
@test any(
    abs.(findall(==(0x0100), eeg.data[25, :, 1]) ./ sr(eeg) .- 1 / sr(eeg) .- 510.749) .<
    1.5 / sr(eeg),
)
# the start time of the EDF export is truncated to whole seconds: its first data record starts at
# 0.151 s, the markers are relative to it
for row in eachrow(ref.markers)
    local idx
    ev_lbl = replace(row[:value], "@value:+" => " ", "@value:-" => " ")
    idx = findall(==(ev_lbl), eeg.markers[!, :value])
    isempty(idx) && continue
    @test minimum(abs.(eeg.markers[idx, :start] .- row[:start])) < 0.002
end
@test_throws ArgumentError import_dtee(joinpath(testfiles_path, "eeg"))
@test_throws ArgumentError import_recording(dtee_base * ".1")

@info "Test: import_besa(), import_bsa()"
# BESA averaged data (EEG.jl test files): 64 channels × 20 points, TSB = DI = 0.12207 ms
obj = import_besa(joinpath(testfiles_path, "eeg", "eeg-test-besa.avr"))
@test datatype(obj) == "avg" && size(obj.data) == (64, 20, 1) && sr(obj) == 8192
@test labels(obj)[[1, 2, 64]] == ["Fp1", "AF7", "O2"] &&
      all(==("eeg"), obj.header.recording[:channel_type])
@test isapprox(obj.epoch_time[1], 0.12207e-3; atol = 1e-9) &&
      isapprox(obj.epoch_time[end], 20 / 8192; atol = 1e-6)
@test obj.data[1, 1:2, 1] == [0.247085, 0.258438] && obj.data[1, end, 1] == 0.412131 &&
      obj.data[64, end, 1] == -0.091329
@test import_recording(joinpath(testfiles_path, "eeg", "eeg-test-besa.avr")).data ==
      obj.data
# without the line of labels: labels from the .elp file of the same name; negative TSB
lns = readlines(joinpath(testfiles_path, "eeg", "eeg-test-besa.avr"))
write(
    joinpath(tmp, "b.avr"),
    "Npts= 20   TSB= -1.220700 DI= 0.122070 SB= 1.000 SC= 200.0 Nchan= 2\n" * lns[3] *
    "\n" * lns[4] * "\n",
)
o = import_besa(joinpath(tmp, "b.avr"))
@test labels(o) == ["ch-1", "ch-2"] && isapprox(o.epoch_time[1], -1.2207e-3; atol = 1e-9)
cp(joinpath(testfiles_path, "locs", "locs.elp"), joinpath(tmp, "b.elp"))
@test labels(import_besa(joinpath(tmp, "b.avr"))) == ["Fpz", "Fp2"]
write(
    joinpath(tmp, "c.avr"),
    "Npts= 20   TSB= 0 DI= 0.122070 SB= 1.000 SC= 200.0 Nchan= 3\n" * lns[3] * "\n",
)
@test_throws ArgumentError import_besa(joinpath(tmp, "c.avr"))
@test_throws ArgumentError import_besa(joinpath(testfiles_path, "eeg", "eeg-test-besa.bsa"))
# multiplexed (.mul; synthetic: the data of the .avr file, one line per time point)
om = import_besa(joinpath(testfiles_path, "eeg", "eeg-test-besa.mul"))
@test om.data == obj.data && labels(om) == labels(obj) && om.epoch_time == obj.epoch_time &&
      sr(om) == 8192
@test om.header.recording[:recording_time] == "12:00:00" &&
      om.header.recording[:recording] == "Synthetic"
@test om.header.recording[:besa]["Bins/uV"] == "1.000" && datatype(om) == "avg"
@test import_recording(joinpath(testfiles_path, "eeg", "eeg-test-besa.mul")).data ==
      obj.data
lm = readlines(joinpath(testfiles_path, "eeg", "eeg-test-besa.mul"))
write(
    joinpath(tmp, "m.mul"),
    replace(lm[1], "BeginSweep[ms]= 0.122070" => "BeginSweep[ms]= -1.220700") * "\n" *
    join(lm[2:end], "\n"),
)
@test isapprox(import_besa(joinpath(tmp, "m.mul")).epoch_time[1], -1.2207e-3; atol = 1e-9)
write(
    joinpath(tmp, "n.mul"),
    replace(lm[1], "Channels= 64" => "Channels= 63") * "\n" * join(lm[2:end], "\n"),
)
@test_throws ArgumentError import_besa(joinpath(tmp, "n.mul"))
cp(joinpath(testfiles_path, "eeg", "eeg-test-besa.mul"), joinpath(tmp, "m.txt"))
@test_throws ArgumentError import_besa(joinpath(tmp, "m.txt"))
# source configuration: two single dipoles
d = import_bsa(joinpath(testfiles_path, "eeg", "eeg-test-besa.bsa"))
@test nrow(d) == 2 && d.type == ["SngDip", "SngDip"] &&
      metadata(d, "version") == "1.04.19990715"
@test collect(d[1, [:x, :y, :z]]) ≈ [47.5, -3.779997, 6.809999] &&
      collect(d[2, [:ori_x, :ori_y, :ori_z]]) ≈ [-0.873442, -0.458103, 0.165046]
@test d.color == [49152, 192] && d.state == [4, 2] && d.size == [4.5, 4.5]
@test_throws ArgumentError import_bsa(joinpath(testfiles_path, "eeg", "eeg-test-besa.avr"))
# BESA event file: time in μs, code 1 (trigger) → stim
m = import_markers(joinpath(testfiles_path, "events", "eeg-test-besa.evt"))
@test nrow(m) == 51 && all(==("stim"), m.type) && all(==(1), m.code)
@test m.start[1:2] ≈ [0.428711, 1.452637] && m.value[1:2] == ["2", "1"] &&
      m.start[end] ≈ 61.867676

# locations from the electrode file with the same name (.elp above: Fpz, Fp2; .sfp first)
o = import_besa(joinpath(tmp, "b.avr"))
@test o.locs.label == ["Fpz", "Fp2"] && o.locs.loc_y[1] ≈ sind(92)
write(joinpath(tmp, "b.sfp"), "Fpz'  -0.1  103.5  34.3\nFp2'  27.7  99.1  34.4\n")
o = import_besa(joinpath(tmp, "b.avr"))
@test o.locs.loc_x == [-0.1, 27.7] && o.locs.loc_y == [103.5, 99.1]
@test all(iszero, obj.locs.loc_x)

@info "Test: import_egi()"
# MFF, continuous (MNE-Python test files): 128 channels + VREF, 1000 Hz, 8 DIN events
egi_mff = joinpath(testfiles_path, "eeg", "eeg-test-egi.mff")
obj = import_egi(egi_mff)
@test size(obj.data) == (129, 21926, 1) && sr(obj) == 1000 && datatype(obj) == "eeg"
@test labels(obj)[[1, 2, 128, 129]] == ["E1", "E2", "E128", "VREF"]
@test all(==("eeg"), obj.header.recording[:channel_type]) &&
      all(==("μV"), obj.header.recording[:unit])
@test obj.header.recording[:file_type] == "EGI MFF" &&
      obj.header.recording[:reference] == "common (VREF)"
@test obj.header.recording[:recording_date] == "2017-02-23" &&
      obj.header.recording[:recording_time] == "11:35:13.22"
@test obj.header.subject[:id] == "testfile23022017" &&
      occursin("HydroCel GSN 128 1.0", obj.header.notes)
# samples of the file × gain calibration (GCAL), blocks 1 and 2; the reference is 0
@test obj.data[1, 1, 1] ≈ -8850.5947265625 * 1.0101287109375
@test obj.data[2, 4001, 1] ≈ -14586.9541015625 * 1.0095314453125
@test all(iszero, obj.data[129, :, 1])
@test sort(obj.markers.value) ==
      ["DIN1", "DIN1", "DIN2", "DIN3", "DIN4", "DIN5", "DIN7", "DIN7"]
@test obj.markers.start[1:2] ≈ [2.438, 5.45] && all(==(0.001), obj.markers.length) &&
      all(==("stim"), obj.markers.type)
@test obj.markers.gidx[1:2] == [1, 2] && obj.markers.description[1:2] == ["1", "2"]
# locations (cm, y towards the nose)
@test nrow(obj.locs) == 129 && locs_coord(obj).unit == "cm"
@test collect(obj.locs[1, [:loc_x, :loc_y, :loc_z]]) == [6.607, 6.302, -2.942]
@test obj.locs[129, :label] == "VREF" && obj.locs[129, :loc_z] == 10.159
@test import_recording(egi_mff * "/").data == obj.data
@test_throws ArgumentError import_egi(egi_mff; category = 1)

# MFF, averaged: 2 categories of 5 and 1 samples, 256 channels + VREF, ECG, EMG; reference
# values: text export of the file
egi_avg = joinpath(testfiles_path, "eeg", "eeg-test-egi-evoked.mff")
obj = import_egi(egi_avg)
@test datatype(obj) == "avg" && size(obj.data) == (259, 5, 1) && sr(obj) == 250
@test isapprox(obj.data[1:2, 1, 1], [-1842.684082, -1389.279663]; atol = 1e-6)
@test isapprox(
    obj.data[256:259, 5, 1],
    [-1423.95483, 0, -0.02502500, 1.765718];
    atol = 1e-5,
)
@test labels(obj)[256:259] == ["E256", "VREF", "ECG", "EMG"] &&
      obj.header.recording[:channel_type][257:259] == ["eeg", "ecg", "emg"]
# time 0: the event, 12 ms after the start of the segment
@test obj.epoch_time ≈ [-0.012, -0.008, -0.004, 0, 0.004]
@test findall(obj.header.recording[:bad_channel]) == [8, 11, 17, 28, 258]
@test obj.epochs.condition == ["Category 1"] &&
      occursin("Averaged segments: 3", obj.header.notes)
@test obj.header.recording[:nave] == 3
@test obj.markers.value == ["cat1", "cat1"] && obj.markers.start ≈ [0.012, 0.012]
o2 = import_egi(egi_avg; category = "Category 2")
@test size(o2.data) == (259, 1, 1) &&
      isapprox(o2.data[1:2, 1, 1], [-1841.940796, -1389.013184]; atol = 1e-6)
@test findall(o2.header.recording[:bad_channel]) == [257, 259] && nrow(o2.markers) == 0
@test import_egi(egi_avg; category = 2).data == o2.data
@test_throws ArgumentError import_egi(egi_avg; category = "Category 3")
@test_throws ArgumentError import_egi(egi_avg; category = 3)

# simple binary, continuous (version 4), 257 channels, 1000 Hz; reference values: MNE-Python
egi_raw = joinpath(testfiles_path, "eeg", "eeg-test-egi.raw")
obj = import_egi(egi_raw)
@test size(obj.data) == (257, 1586, 1) && sr(obj) == 1000 &&
      labels(obj)[[1, 257]] == ["E1", "E257"]
@test isapprox(
    obj.data[1:3, 1, 1],
    [-11114.76660156, -5163.89941406, 5353.13134766];
    atol = 1e-6,
)
@test all(==("eeg"), obj.header.recording[:channel_type]) &&
      obj.header.recording[:file_type] == "EGI simple binary"
@test obj.header.recording[:recording_date] == "2016-12-13" &&
      obj.header.recording[:recording_time] == "11:25:06.92"
@test nrow(obj.markers) == 269 &&
      obj.markers.value[1:5] == ["DIN2", "DIN3", "DIN6", "DIN7", "DIN1"]
@test obj.markers.start[1:5] ≈ [0, 0.001, 0.002, 0.003, 0.019]
@test import_recording(egi_raw).data == obj.data
@test_throws ArgumentError import_egi(egi_raw; category = 1)
@test_throws ArgumentError import_egi(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
@test_throws ArgumentError import_egi(joinpath(testfiles_path, "eeg"))
@test_throws ArgumentError import_egi(egi_raw; line_frequency = 0)

# truncated file: complete samples are imported
write(joinpath(tmp, "egi_cut.raw"), read(egi_raw)[1:(end - 20)])
o = import_egi(joinpath(tmp, "egi_cut.raw"))
@test size(o.data) == (257, 1585, 1) && o.data == obj.data[:, 1:1585, :]
# damaged MFF: copies of the file with invalid XML and with truncated signal
for (d_egi, f_egi) in (("egi_bad.mff", "info1.xml"), ("egi_cut.mff", "signal1.bin"))
    cp(egi_mff, joinpath(tmp, d_egi); force = true)
    chmod(joinpath(tmp, d_egi), 0o755; recursive = true)
    b_egi = read(joinpath(egi_mff, f_egi))
    write(joinpath(tmp, d_egi, f_egi), b_egi[1:(end - 20)])
    @test_throws ArgumentError import_egi(joinpath(tmp, d_egi))
end

@info "Test: import_curry()"
# Curry 7: signal, channels, positions, events (samples counted from 0)
curry7 = joinpath(testfiles_path, "eeg", "eeg-test-curry7.dat")
obj = import_curry(curry7)
@test obj.header.recording[:file_type] == "Curry 7"
@test obj.header.recording[:data_type] == "eeg"
@test obj.header.recording[:recording_date] == "2015-03-19"
@test (sr(obj), size(obj.data)) == (500, (3, 5000, 1))
@test labels(obj) == ["C3", "C4", "Cz"]
@test obj.header.recording[:unit] == ["μV", "μV", "μV"]
x_cur = reshape(reinterpret(Float32, read(curry7)), 3, :)
@test obj.data[:, :, 1] == x_cur
@test DataFrames.nrow(obj.markers) == 18
@test all(==("stim"), obj.markers.type)
@test obj.markers.start[1:3] ≈ [242, 243, 310] ./ 500
@test obj.markers.value[1:4] == ["4", "50000", "2", "50000"]
@test all(iszero, obj.markers.length)
# x to the right, y to the front
@test DataFrames.nrow(obj.locs) == 3
@test obj.locs.loc_x[1] < 0 < obj.locs.loc_x[2]
@test locs_coord(obj).unit == "mm"
# any file of the recording
for ext_cur in (".dap", ".rs3", ".cef")
    @test import_curry(replace(curry7, ".dat" => ext_cur)).data == obj.data
end
@test detect_format(curry7) === :curry
@test import_recording(curry7).data == obj.data
@test_throws ArgumentError import_curry(curry7; category = 1)
@test_throws ArgumentError import_curry(curry7; line_frequency = 0)
@test_throws ArgumentError import_curry(joinpath(testfiles_path, "eeg", "eeg-test-dat.dat"))
@test_throws ArgumentError import_curry(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))

# Curry 9 file with epochs
curry8 = joinpath(testfiles_path, "eeg", "eeg-test-curry8.cdt")
obj = import_curry(curry8)
@test obj.header.recording[:file_type] == "Curry 8"
@test (sr(obj), size(obj.data)) == (500, (40, 501, 26))
@test vec(obj.data) == reinterpret(Float32, read(curry8))
@test obj.epoch_time[[1, end]] ≈ [-0.5, 0.5]
@test all(==("2"), obj.epochs.condition) && !any(obj.epochs.reject)
@test obj.header.recording[:channel_type][[1, 11, 32, 33, 38]] ==
      ["eeg", "ref", "ref", "other", "ecg"]
@test import_curry(curry8; detect_type = false).header.recording[:channel_type] ==
      [fill("eeg", 31); fill("other", 9)]
@test DataFrames.nrow(obj.locs) == 31
@test obj.locs[1, :loc_x] == -29 && obj.locs[1, :loc_y] == 106.5
@test obj.header.recording[:recording_time] == "15:19:47.11"
@test import_curry(curry8; category = "2").data == obj.data
@test_throws ArgumentError import_curry(curry8; category = "3")
@test import_recording(curry8 * ".dpa").data == obj.data

# MEG (axial gradiometers) and EEG
curry_meg = joinpath(testfiles_path, "meg", "meg-test-curry8.cdt")
obj = import_recording(curry_meg)
@test obj.header.recording[:data_type] == "meg"
@test (sr(obj), size(obj.data)) == (125, (307, 1251, 1))
@test length(obj.header.recording[:gradiometers]) == 179
@test isempty(obj.header.recording[:magnetometers])
@test all(==("agrad"), obj.header.recording[:coil_type][1:179])
@test obj.header.recording[:unit][[1, 180]] == ["fT", "μV"]
@test DataFrames.nrow(obj.markers) == 10
@test obj.markers.length[1] ≈ (807 - 682) / 125
# geometry of the sensors: device coordinates (m), coil normals of the file, Compumedics coils
rec_cur = obj.header.recording
@test size(rec_cur[:coil_loc]) == (307, 12)
@test rec_cur[:coil_loc][1, 1:3] ≈ [-47.34, 132.5, 135.31] ./ 1000
@test rec_cur[:coil_loc][1, 10:12] ≈ [-0.348953, 0.885521, 0.30673] atol = 1e-5
@test rec_cur[:coil_loc][180, 1:3] ≈ [-20.6233, 98.8002, 48.0998] ./ 1000
@test rec_cur[:coil_id] == [fill(9101, 179); fill(1, 128)]
# landmarks and digitized points: head frame
lm_cur = import_landmarks(curry_meg)
@test lm_cur.label == ["nasion", "lpa", "rpa"] && landmarks_frame(lm_cur) === :head
@test Matrix(lm_cur[:, 2:4]) ≈ [0 99.4647 0; -65.5284 0 0; 73.7498 0 0] atol = 1e-9
dig_cur = import_dig(curry_meg * ".dpa")
@test [count(==(k), dig_cur.kind) for k in ("cardinal", "hpi", "eeg", "extra")] ==
      [3, 5, 128, 0]
@test landmarks_frame(dig_cur) === :head
# HPI coils: errors of the fit computed independently (NumPy)
hpi_cur = import_hpi(curry_meg)
@test hpi_cur.label == ["hpi_$i" for i = 1:5] && all(hpi_cur.used)
@test collect(hpi_cur[1, [:x, :y, :z]]) == [-50.3383, 47.4806, 96.383]
@test collect(hpi_cur[1, [:dev_x, :dev_y, :dev_z, :deviation]]) ==
      [-50.53, 62.27, 151.2, 0.002538]
@test import_hpi(curry_meg; measurement = 2).dev_x[1] == -50.54
@test_throws ArgumentError import_hpi(curry_meg; measurement = 3)
t_cur = hpi_dev_head(hpi_cur)
@test round.(t_cur.error; digits = 1) == [6.5, 23.5, 20.3, 9.1, 5.9]
@test rec_cur[:dev_head_t][1:3, 1:3] == t_cur.T[1:3, 1:3]
@test rec_cur[:dev_head_t][1:3, 4] ≈ t_cur.T[1:3, 4] ./ 1000
# MEG sensors in the head frame
@test collect(obj.locs[1, [:loc_x, :loc_y, :loc_z]]) ≈
      (t_cur.T * [-47.34, 132.5, 135.31, 1])[1:3] atol = 1e-3
@test collect(obj.locs[180, [:loc_x, :loc_y, :loc_z]]) ≈ [-20.6233, 98.8002, 48.0998] atol =
    1e-3
# the geometry is exported to FIFF
export_fiff(obj; file_name = joinpath(tmp, "cur_raw.fif"), overwrite = true)
rec_fif = import_fiff(joinpath(tmp, "cur_raw.fif")).header.recording
@test rec_fif[:coil_loc] ≈ rec_cur[:coil_loc] atol = 1e-6
@test rec_fif[:dev_head_t] ≈ rec_cur[:dev_head_t] atol = 1e-6
@test rec_fif[:coil_id] == rec_cur[:coil_id]
# copy without head positions: sensors in the coordinates of the device; invalid .hpi file;
# landmarks without labels (identified by their indices) and without known coordinates
for ext_cur in ("", ".dpa", ".hpi")
    write(joinpath(tmp, "cur_meg.cdt$ext_cur"), read(curry_meg * ext_cur))
end
cur_meg = joinpath(tmp, "cur_meg.cdt")
write(cur_meg * ".hpi", replace(read(curry_meg * ".hpi", String), "50.53" => "x"))
@test_throws ArgumentError import_hpi(cur_meg)
rm(cur_meg * ".hpi")
@test_throws ArgumentError import_hpi(cur_meg)
o = import_curry(cur_meg)
@test isempty(o.header.recording[:dev_head_t]) &&
      o.header.recording[:coil_loc] == rec_cur[:coil_loc]
@test collect(o.locs[1, [:loc_x, :loc_y, :loc_z]]) ≈ [-47.34, 132.5, 135.31] atol = 1e-3
cur_dpa = read(curry_meg * ".dpa", String)
write(
    cur_meg * ".dpa",
    replace(cur_dpa, r"^LPA\r?$"m => "", r"^Nas\r?$"m => "", r"^RPA\r?$"m => ""),
)
@test import_landmarks(cur_meg) == lm_cur
write(
    cur_meg * ".dpa",
    replace(
        cur_dpa,
        r"^LPA(?=\r?$)"m => "Left ear",
        "65.5284\t 8.43769e-15" => "65.5284\t 12.5",
    ),
)
@test import_landmarks(cur_meg).label == lm_cur.label
@test landmarks_frame(import_landmarks(cur_meg)) === :unknown

# truncated, compressed and incomplete recordings (copies of the Curry 7 file)
for ext_cur in (".dat", ".dap", ".rs3")
    # not cp(): the files of the artifacts are read-only
    write(joinpath(tmp, "cur$ext_cur"), read(replace(curry7, ".dat" => ext_cur)))
end
cur_tmp = joinpath(tmp, "cur.dat")
write(cur_tmp, read(curry7)[1:(12 * 100 + 4)])
@test import_curry(cur_tmp).data[:, :, 1] == x_cur[:, 1:100]
cur_dap = read(joinpath(tmp, "cur.dap"), String)
write(
    joinpath(tmp, "cur.dap"),
    replace(cur_dap,
        "{0B86B22B-1A49-411A-9657-4A4BDA3D3ED8}" => "{2912E8D8-F5C8-4E25-A8E7-A1385967DA09}",
    ),
)
@test_throws "not a compressed Curry file" import_curry(cur_tmp)
rm(joinpath(tmp, "cur.dap"))
@test_throws ArgumentError import_curry(cur_tmp)

# compressed signal (Compumedics Neuroscan, curry-python-reader, BSD-3-Clause; Curry 9, 32 EEG
# channels, 250 Hz); reference values: the same recording saved uncompressed (Float.cdt)
cur_c = joinpath(testfiles_path, "eeg", "eeg-test-curry-compressed.cdt")
obj = import_curry(cur_c)
@test size(obj) == (32, 3750, 1) && sr(obj) == 250
@test obj.data[1, [1, 2, 2500, 2501, 3750], 1] ==
      [2.1820068359375, 3.10516357421875, -8.81195068359375, -7.46917724609375, 3.5247802734375]
@test obj.data[32, [1, 2, 2500, 2501, 3750], 1] ==
      [11.5814208984375, 14.6026611328125, -7.30133056640625, -11.2457275390625, -2.685546875]
@test sum(abs, obj.data) ≈ 668706.54296875
# edited copies: the second block (from sample 2501) is truncated or damaged, unknown block type
cur_b = read(cur_c)
cur_o = 24 + 28 + reinterpret(Int32, cur_b[41:44])[1]
write(joinpath(tmp, "cur_c.cdt.dpa"), read(cur_c * ".dpa"))
cur_tmp = joinpath(tmp, "cur_c.cdt")
write(cur_tmp, cur_b[1:(cur_o + 1000)])
@test import_curry(cur_tmp).data == obj.data[:, 1:2500, :]
cur_b2 = copy(cur_b)
cur_b2[(cur_o + 1000):(cur_o + 1100)] .= 0xff
write(cur_tmp, cur_b2)
@test_throws "damaged" import_curry(cur_tmp)
cur_b2 = copy(cur_b)
cur_b2[29] = 0x03
write(cur_tmp, cur_b2)
@test_throws "unknown variant" import_curry(cur_tmp)
# recordings without landmarks or MEG
@test_throws ArgumentError import_landmarks(curry7)
@test_throws ArgumentError import_hpi(curry7)
@test import_dig(curry7).label == ["eeg_1", "eeg_2", "eeg_3"]

@info "Test: import_openbci()"
# first 10 s of the sample recording of the OpenBCI GUI (MIT license; Cyton, 8 channels) in the
# format of versions 6, 5 and 1-4 of the GUI (the last two: 2 s)
f_obci = joinpath(testfiles_path, "eeg", "eeg-test-openbci.txt")
obj = import_openbci(f_obci)
obci_l = readlines(f_obci)
obci_v = [split(l, ',') for l in obci_l[6:end]]
@test size(obj) == (11, 2500, 1) && sr(obj) == 250
@test labels(obj)[[1, 8, 9, 11]] == ["EXG 1", "EXG 8", "Accel X", "Accel Z"]
@test obj.header.recording[:channel_type] == [fill("eeg", 8); fill("accel", 3)]
@test obj.header.recording[:unit] == [fill("μV", 8); fill("m/s²", 3)]
@test all(k -> obj.data[1:8, k, 1] == parse.(Float64, obci_v[k][2:9]), 1:2500)
@test obj.data[1:8, 1, 1] ==
      [61379.36, 49492.89, -16597.06, -21309.75, 6703.91, -3284.86, 7223.1, 1740.11]
@test obj.data[9:11, 1, 1] ≈ [0.04, 0.42, 0.238] .* 9.80665
@test obj.header.recording[:recording_time] == "12:00:53"
@test obj.header.recording[:recording_date] == "2019-05-15"
@test DataFrames.nrow(obj.markers) == 0 && occursin("BoardCytonSerial", obj.header.notes)
for v in ("v5", "v4")
    local o = import_openbci(replace(f_obci, ".txt" => "-$v.txt"))
    @test size(o) == (11, 500, 1) && o.data[1:8, :, 1] == obj.data[1:8, 1:500, 1]
    # (version 4: accelerometer values only with some samples; one of them, at sample 389, is not in
    # the files of the later versions)
    @test o.data[9:11, 1:388, 1] == obj.data[9:11, 1:388, 1]
    @test o.header.recording[:recording_date] == "2019-05-15"
    @test o.header.recording[:recording_time] == "12:00:53"
end
@test detect_format(f_obci) === :openbci
@test import_recording(f_obci; line_frequency = 60).header.recording[:line_frequency] == 60
@test_throws ArgumentError import_openbci(f_obci; line_frequency = 0)
@test_throws ArgumentError import_openbci(joinpath(testfiles_path, "eeg", "eeg-test-digitrack.txt"))
@test_throws ArgumentError import_openbci(joinpath(tmp, "no_such.txt"))
# edited copies: the lines `v` (columns) with the header of the file
f_obci2 = joinpath(tmp, "openbci.csv")
function obci_edited(v; hdr = obci_l[1:5], tail = "")
    write(f_obci2, join([hdr; join.(v, ",")], "\r\n") * "\r\n" * tail)
    return import_openbci(f_obci2)
end
# markers, lost samples 101-104, a pause of 2 s before sample 301 (Unix time in s, as in the files
# written by the GUI), an incomplete last line, a damaged line
v = deepcopy(obci_v[1:500])
foreach(k -> v[k][23] = string(1557936053.329 + (k - 1) / 250 + 2 * (k > 300)), 1:500)
v[50][24] = "2.0"
v[401][24] = "17.5"
v[1][25] = " 2019-05-16 23:59:59.999"
o = obci_edited(v[[1:100; 105:500]]; tail = "1.0, 2.0")
@test o.data[:, :, 1] == obj.data[:, [1:100; 105:500], 1]
@test o.markers.type == ["stim", "boundary", "boundary", "stim"]
@test o.markers.value == ["2", "gap: 0.016 s", "gap: 2.0 s", "17.5"]
@test o.markers.start ≈ [49, 100, 296, 396] ./ 250
@test o.header.recording[:recording_date] == "2019-05-16"
@test @test_logs detect_format(f_obci2) === :openbci
v[200] = ["x"; v[200][2:end]]
@test size(obci_edited(v), 2) == 499
# pins: digital and analog mode (end byte 0xC1); the accelerometer mode: columns ignored
v = deepcopy(obci_v[1:20])
foreach(x -> x[13:22] = ["192", "3", "200", "0", "0", "7", "1", "0", "0", "0"], v)
@test nchannels(obci_edited(v)) == 11
foreach(x -> x[13:22] = ["193", "1", "0", "0", "1", "0", "1", "256", "1", "1"], v)
o = obci_edited(v)
@test labels(o)[12:16] == ["D11", "D12", "D13", "D17", "D18"]
@test o.data[12:16, 1, 1] == [1, 0, 0, 1, 1]
foreach(x -> x[13:22] = ["193", "3", "200", "0", "0", "1", "7", "968", "0", "263"], v)
o = obci_edited(v)
@test labels(o)[12:14] == ["A5", "A6", "A7"] && o.data[12:14, 20, 1] == [968, 0, 263]
# Cyton + Daisy: 16 channels, 125 Hz, even indices; the accelerometer is off
h = replace.(
    obci_l[1:5],
    "= 8" => "= 16", "= 250" => "= 125", "CytonSerial" => "CytonSerialDaisy",
    ", Accel Channel 0" =>
        join(", EXG Channel $k" for k = 8:15) * ", Accel Channel 0",
)
v = [
    [string(mod(2 * (k - 1), 256)); x[2:9]; x[9:-1:2]; "0"; "0"; "0"; x[13:25]] for
    (k, x) in enumerate(obci_v[1:300])
]
o = obci_edited(v[[1:127; 130:300]]; hdr = h)
@test size(o) == (16, 298, 1) && sr(o) == 125 && labels(o)[16] == "EXG 16"
@test o.data[16:-1:9, :, 1] == o.data[1:8, :, 1] == obj.data[1:8, [1:127; 130:300], 1]
@test o.markers.value == ["gap: 0.016 s"] && o.markers.start ≈ [127 / 125]
# Ganglion: 4 channels, 200 Hz, two samples have the same index
h = [obci_l[1], "%Number of channels = 4", "%Sample Rate = 200 Hz"]
h = [h; "%Board = OpenBCI_GUI\$BoardGanglionNative"]
h = [h; "Sample Index, EXG Channel 0, EXG Channel 1, EXG Channel 2, EXG Channel 3, Accel Channel 0, Accel Channel 1, Accel Channel 2, Other, Other, Other, Other, Other, Timestamp, Marker Channel, Timestamp (Formatted)"]
v = [
    [string(mod((k - 1) ÷ 2, 100)); x[2:5]; x[10:12]; fill("0", 5); x[23:25]] for
    (k, x) in enumerate(obci_v[1:500])
]
v[7][15] = "3"
o = obci_edited(v[[1:300; 303:500]]; hdr = h)
@test size(o) == (7, 498, 1) && sr(o) == 200
@test o.data[1:4, :, 1] == obj.data[1:4, [1:300; 303:500], 1]
@test o.markers.value == ["3", "gap: 0.01 s"] && o.markers.start ≈ [6, 300] ./ 200
# sample index of the Ganglion in the firmware 2 (0, 1, 1, …, 100, 100) and 3 and without the
# accelerometer: no gaps
i_2 = [0; repeat(1:100; inner = 2)]
i_3 = repeat(0:99; inner = 2)
for i in (i_2, i_3, [0; repeat(101:200; inner = 2)], i_3 .+ 100)
    @test all(iszero, NA._openbci_gaps(Float64.([i; i]), Float64[], 200.0, 4))
end
# the end of the previous recording before the first index 0
@test all(iszero, NA._openbci_gaps(Float64.([89; 89; i_2]), Float64[], 200.0, 4))
# no columns with names (the oldest files), auxiliary data, no signals
h = "%OpenBCI Raw EEG Data"
o = obci_edited([x[1:9] for x in obci_v[1:20]]; hdr = [h, "%", "%Sample Rate = 250.0 Hz"])
@test size(o) == (8, 20, 1) && o.data[:, :, 1] == obj.data[1:8, 1:20, 1]
@test o.header.recording[:recording_time] == ""
@test_throws "auxiliary" obci_edited(obci_v[1:20]; hdr = ["%OpenBCI Raw Aux Data"; obci_l[2:5]])
@test_throws "sampling rate" obci_edited(obci_v[1:20]; hdr = [h])
write(f_obci2, join(obci_l[1:5], "\n"))
@test_throws "no signals" import_openbci(f_obci2)

@info "Test: import_csv()"
# both files: the EEGLAB recording, time in ms (256 Hz); Fp1 = 222.4075, 182.7696, …
eeg = import_csv(joinpath(testfiles_path, "eeg", "eeg-test_txch.csv.gz"))
@test eeg.header.recording[:file_type] == "CSV"
@test (sr(eeg), nchannels(eeg)) == (256, 24)
@test eeg.data[1, 1:2, 1] == [222.4075, 182.7696]
eeg2 = import_csv(joinpath(testfiles_path, "eeg", "eeg-test_chxt.csv.gz"))
@test eeg2.data == eeg.data
@test labels(eeg2) == labels(eeg)

@info "Test: import_npy()"
n = import_npy(joinpath(testfiles_path, "eeg", "eeg-test-npy.npy"); sampling_rate = 256)
# numpy.load: shape (16, 34888); a[0, :3], a[-1, -1]
@test size(n.data) == (16, 34888, 1)
@test n.data[1, 1:3, 1] ==
      [-0.0023653548385797894, -1.4558388368327606, -28.302241687116272]
@test n.data[16, end, 1] == -2.646438793674498
@test sr(n) == 256
@test_throws ArgumentError import_npy(
    joinpath(testfiles_path, "eeg", "eeg-test-npy.npy");
    sampling_rate = 0,
)

# 1-D array: one channel; 3-D array: epochs × channels × samples (edited headers: 1.0, header
# of 118 bytes)
npy_file(shape, x) = begin
    h = "{'descr': '<f8', 'fortran_order': False, 'shape': $shape, }"
    write(
        joinpath(tmp, "x.npy"),
        [UInt8[0x93]; codeunits("NUMPY"); 0x01; 0x00; 0x76; 0x00;
            codeunits(rpad(h, 117) * "\n")
            reinterpret(UInt8, Float64.(x))],
    )
    return joinpath(tmp, "x.npy")
end
n = import_npy(npy_file("(500,)", 1:500); sampling_rate = 100)
@test size(n.data) == (1, 500, 1) && n.data[1, :, 1] == 1:500
n = import_npy(npy_file("(2, 3, 50)", 1:300); sampling_rate = 100)
@test size(n.data) == (3, 50, 2) && n.data[1, :, 1] == 1:50 && n.data[2, 1, 2] == 201
@test n.epoch_time[end] ≈ 0.49 && n.time_pts[end] ≈ 0.99

@info "Test: import_xdf()"
eeg = import_xdf(joinpath(testfiles_path, "eeg", "eeg-test-xdf.xdf"))
@test eeg.header.recording[:data_type] == "eeg"
@test eeg.header.recording[:file_type] == "XDF"
@test eeg.header.recording[:recording_date] == "2022-01-19" &&
      eeg.header.recording[:recording_time] == "15:29:16"
@test sr(eeg) > 0 && size(eeg.data, 2) == length(eeg.time_pts)
@test all(m -> 0 <= m <= eeg.time_pts[end], eeg.markers[!, :start])

# channels of a stream: labels, types, units, positions (mm), reference (XDF specification)
xdf_h = """<?xml version="1.0"?><info><name>amp</name><desc>
<channels>
<channel><label>C3</label><type>EEG</type><unit>microvolts</unit>
<location><X>-65.4</X><Y>-11.6</Y><Z>64.4</Z></location></channel>
<channel><label>VEOG</label><type>EOG</type><unit>millivolts</unit></channel>
<channel><label>TRG</label><type>Trigger</type></channel>
</channels>
<reference><label>TP9</label><label>TP10</label></reference>
</desc></info>"""
xdf_l, xdf_t, xdf_u, xdf_p, xdf_r = NA._xdf_channels(xdf_h, "amp", 3)
@test xdf_l == ["C3", "VEOG", "TRG"] && xdf_t == ["eeg", "eog", "mrk"] &&
      xdf_u[1:2] == ["μV", "mV"]
@test xdf_p[1, :] == [-65.4, -11.6, 64.4] && all(isnan, xdf_p[2:3, :])
@test xdf_r == "common (TP9, TP10)"
# no description of the channels, or of another number of channels
@test NA._xdf_channels("<info><desc/></info>", "s", 2)[1] == ["s-1", "s-2"]
@test NA._xdf_channels(xdf_h, "amp", 2)[1] == ["amp-1", "amp-2"]
# coordinates: channels without a position are left out
l = NA._xyz_locs(["a", "b", "c"], [1 0 0; NaN 0 0; 0 0 0])
@test l.label == ["a"] && l.loc_x == [1] && l.loc_radius_sph == [1]

@info "Test: import_ncs()"
eeg = import_ncs(joinpath(testfiles_path, "eeg", "eeg-test-ncs.ncs"))
@test eeg.header.recording[:data_type] == "ieeg"
@test eeg.header.recording[:file_type] == "CSC"
@test nchannels(eeg) == 1
@test eeg.header.recording[:unit] == ["μV"]
@test length(eeg.time_pts) == signal_len(eeg)
# name of the channel (older header), input not inverted
@test labels(eeg) == ["CSC4"] && eeg.data[1, 1, 1] ≈ -188.0802
# date and time: older header ("Time Opened"), newer header ("TimeCreated"), none
@test eeg.header.recording[:recording_date] == "2003-02-26" &&
      eeg.header.recording[:recording_time] == "13:09:58"
@test NA._ncs_date_time("-TimeCreated 2023/11/02 13:39:27") == ("2023-11-02", "13:39:27")
@test NA._ncs_date_time("## Time Opened (m/d/y): 1/2/2005  (h:m:s.ms) 9:5:3.1") ==
      ("2005-01-02", "09:05:03")
@test NA._ncs_date_time("-CheetahRev 3.0.6") == ("", "")

# gaps between blocks (neo: 3 gaps), events of Events.nev in the same folder
eeg = import_ncs(joinpath(testfiles_path, "eeg", "neuralynx", "eeg-test-gaps.ncs"))
@test sr(eeg) == 2000 && signal_len(eeg) == 11561
# inverted input (the signal is inverted back, as in neo), name of the channel
@test labels(eeg) == ["LAHC1"]
ncs_raw = reinterpret(
    Int16,
    read(joinpath(testfiles_path, "eeg", "neuralynx", "eeg-test-gaps.ncs"))[16405:16424],
)
@test eeg.data[1, 1:10, 1] ≈ -0.30517578 .* ncs_raw rtol = 1e-6
@test eeg.markers.type == ["boundary", "boundary", "boundary", "annotation", "annotation"]
@test eeg.markers.start[1:3] ≈ [2.51, 4.0425, 5.311]
@test eeg.markers.value[[1, 4]] == ["gap: 0.05 s", "Stopping Recording"]
@test eeg.markers.start[4] ≈ 5.7802 atol = 1e-3
# edited copy of the event file: the first record is a TTL input during the second block of the
# signal; the time stamps are relative to the first block of the signal
ncs_dir = mkpath(joinpath(tmp, "ncs"))
cp(
    joinpath(testfiles_path, "eeg", "neuralynx", "eeg-test-gaps.ncs"),
    joinpath(ncs_dir, "a.ncs"),
)
nev_b = read(joinpath(testfiles_path, "eeg", "neuralynx", "Events.nev"))
ncs_t0 = only(reinterpret(UInt64, read(joinpath(ncs_dir, "a.ncs"))[16385:16392]))
nev_b[(16384 + 7):(16384 + 14)] = reinterpret(UInt8, [ncs_t0 + UInt64(3_050_000)])
nev_b[(16384 + 17):(16384 + 18)] = reinterpret(UInt8, [UInt16(5)])
nev_b[(16384 + 57):(16384 + 184)] .= 0x00
nev_b[(16384 + 57):(16384 + 112)] =
    codeunits("TTL Input on AcqSystem1_0 board 0 port 1 value (0x0005).")
write(joinpath(ncs_dir, "Events.nev"), nev_b)
eeg = import_ncs(joinpath(ncs_dir, "a.ncs"))
# 3.05 s, after a gap of 0.05 s
@test eeg.markers.value[eeg.markers.type .== "stim"] == ["5"]
@test eeg.markers.start[eeg.markers.type .== "stim"] ≈ [3.0] atol = 1e-3
# (the end of the input is not in the file)
@test eeg.markers.length[eeg.markers.type .== "stim"] == [0.0]
# the second record: the input changes back to 0 after 20 ms
nev_b[(16384 + 185):(16384 + 368)] = nev_b[(16384 + 1):(16384 + 184)]
nev_b[(16384 + 191):(16384 + 198)] =
    reinterpret(UInt8, [ncs_t0 + UInt64(3_070_000)])
nev_b[(16384 + 201):(16384 + 202)] .= 0x00
nev_b[(16384 + 241):(16384 + 296)] =
    codeunits("TTL Input on AcqSystem1_0 board 0 port 1 value (0x0000).")
write(joinpath(ncs_dir, "Events.nev"), nev_b)
eeg = import_ncs(joinpath(ncs_dir, "a.ncs"))
@test eeg.markers.value[eeg.markers.type .== "stim"] == ["5"]
@test eeg.markers.length[eeg.markers.type .== "stim"] ≈ [0.02] atol = 1e-3
rm(joinpath(ncs_dir, "Events.nev"))
@test all(==("boundary"), import_ncs(joinpath(ncs_dir, "a.ncs")).markers.type)

@info "Test: import_snirf()"
# compared with the HDF5 contents of the file (nirs/data1/dataTimeSeries, time, stim1)
n = import_snirf(joinpath(testfiles_path, "nirs", "fnirs-test-snirf.snirf"))
@test n.header.recording[:data_type] == "nirs"
@test n.header.recording[:file_type] == "SNIRF"
@test (sr(n), nchannels(n), signal_len(n)) == (50, 72, 500)
@test n.data[1:2, 1:3, 1] == [4.81625 1.834 1.834; 4.81625 1.74825 1.74825]
@test n.markers[1, :start] == 4.98
@test n.markers[1, :value] == "test"
# a single event written as a column
f_col = joinpath(tmp, "stim_column.snirf")
cp(joinpath(testfiles_path, "nirs", "fnirs-test-snirf.snirf"), f_col)
# (files of artifacts are read-only)
chmod(f_col, 0o644)
NA.HDF5.h5open(f_col, "r+") do f
    x = read(f["nirs/stim1/data"])
    NA.HDF5.delete_object(f, "nirs/stim1/data")
    return f["nirs/stim1/data"] = reshape(x[1:3], 1, 3)
end
m = import_snirf(f_col).markers
@test nrow(m) == 1 && m.start == [4.98] && m.value == ["test"]

# Cortivision Photon Cap (CortiView; OpenNeuro ds008192, CC0; the first 3000 samples, one stimulus)
f_cor = joinpath(testfiles_path, "nirs", "fnirs-test-cortivision.snirf")
n = import_recording(f_cor)
r = n.header.recording
# 0.201 s → 5 Hz, the same duration
@test sr(n) == 5 && signal_len(n) == round(Int64, 3000 * 0.201 * 5)
@test r[:channel_type] == [fill("nirs_int", 52); fill("nirs_aux", 6)]
@test labels(n)[[1, 2, 27, 52, 53, 58]] ==
      [
    "F7_FFT7h-D 760",
    "F5_AFF5h 760",
    "F7_FFT7h-D 850",
    "TP8-S_TP8-D 850",
    "acc-x",
    "gyro-z",
]
# 4 names are used by a source and by a detector (short channels)
@test allunique(n.locs.label) && nrow(n.locs) == 26
@test nirs_distance(n).d[[1, 2, 23, 26]] ≈ [20.2, 21.9, 10, 10] atol = 0.06
@test count(
    ==("nirs_hbo"),
    od2conc(intensity2od(n); age = 30).header.recording[:channel_type],
) == 26
@test n.data[[1, 2, 52], 1, 1] ≈
      NA.HDF5.h5read(f_cor, "nirs/data1/dataTimeSeries")[[1, 2, 52], 1] rtol =
    0.05
# "14:19:51+01" in the file
@test (r[:recording_date], r[:recording_time]) == ("2023-11-22", "14:19:51")
@test locs_coord(n).unit == "mm"
@test Vector(n.locs[n.locs.label .== "F5", [:loc_x, :loc_y, :loc_z]][1, :]) ≈
      [-64.47, 48.04, 16.92]
@test n.markers.value == ["1.0"] && n.markers.start ≈ [598.746]
@test occursin("Device: Cortivision Photon Cap", n.header.notes)
n_lost = Int(sum(NA.HDF5.h5read(f_cor, "nirs/metaDataTags/missing_sample")))
@test n_lost == 17 && occursin("Interpolated samples: $n_lost of 3000", n.header.notes)
# the range of the cardiac pulsation (to 2.5 Hz) ends at half of the sampling rate
@test nrow(nirs_quality(n)) == 26

# Gowerlabs: source labels for each wavelength, time as [start, step] in ms
n = import_snirf(joinpath(testfiles_path, "nirs", "fnirs-test-gowerlabs.snirf"))
@test sr(n) == 10 && signal_len(n) == 274
@test n.header.recording[:src_labels][1:4] == ["N1-A", "N1-B", "N1-C", "N2-A"]
@test labels(n)[1:2] == ["N1-A_N1-1 735", "N1-A_N1-2 735"]
@test nrow(n.locs) == 21 && n.locs.loc_x[1] ≈ 35.502406173835354
@test n.markers.start[1] == 4.617 && count(==("Dog"), n.markers.value) == 2
# Kernel: time domain moments of order 0, 1, 2
n = import_snirf(joinpath(testfiles_path, "nirs", "fnirs-test-moments.snirf"))
@test n.header.recording[:channel_type][1:3] == ["nirs_int", "nirs_dmean", "nirs_dvar"]
@test allunique(labels(n)) && n.data[1, 1, 1] ≈ 2769.03515625 && nrow(n.markers) == 8
# time of the first sample: edited copy starting at 2 s
f_sn = joinpath(tmp, "t0.snirf")
cp(joinpath(testfiles_path, "nirs", "fnirs-test-snirf.snirf"), f_sn)
chmod(f_sn, 0o644)
NA.HDF5.h5open(f_sn, "r+") do f
    f["nirs/data1/time"][:] = f["nirs/data1/time"][:] .+ 2
    return nothing
end
n = import_snirf(f_sn)
@test n.markers.start[1] ≈ 2.98 && n.time_pts[1] == 0
# several data blocks: edited copy, the second block has the first 4 channels and starts at 4 s
@test_throws ArgumentError import_snirf(f_sn; block = 2)
f_sn2 = joinpath(tmp, "blocks.snirf")
cp(f_sn, f_sn2; force = true)
NA.HDF5.h5open(f_sn2, "r+") do f
    d, t = read(f["nirs/data1/dataTimeSeries"]), read(f["nirs/data1/time"])
    g = NA.HDF5.create_group(f, "nirs/data2")
    g["dataTimeSeries"] = d[1:4, 101:2:end]
    g["time"] = t[101:2:end]
    for j = 1:4
        NA.HDF5.copy_object(f["nirs/data1/measurementList$j"], g, "measurementList$j")
    end
    return nothing
end
@test import_snirf(f_sn2).data == n.data
n2 = import_snirf(f_sn2; block = 2)
@test sr(n) == 50 && sr(n2) == 25 && labels(n2)[1:4] == labels(n)[1:4]
@test n2.data[1:4, :, 1] == n.data[1:4, 101:2:end, 1]
# times of the markers: from the first sample of the block (n: 2 s, n2: 4 s)
@test n2.markers.start[1] ≈ n.markers.start[1] - 2
@test_throws ArgumentError import_snirf(f_sn2; block = 3)
# averages: edited copy, two conditions (dataTypeIndex) of the first 4 channels, from -1 s
NA.HDF5.h5open(f_sn, "r+") do f
    d, t = read(f["nirs/data1/dataTimeSeries"]), read(f["nirs/data1/time"])
    foreach(
        k -> NA.HDF5.delete_object(f, k),
        ["nirs/data1/dataTimeSeries", "nirs/data1/time"],
    )
    f["nirs/data1/dataTimeSeries"] = d[1:8, :]
    f["nirs/data1/time"] = t .- 3
    for j = 1:8
        g = f["nirs/data1/measurementList$j"]
        for (k, v) in (
            "dataTypeLabel" => "HRF HbO", "dataType" => Int32(99999),
            "dataTypeIndex" => Int32(j > 4 ? 2 : 1),
            "sourceIndex" =>
                read(f["nirs/data1/measurementList$((j - 1) % 4 + 1)/sourceIndex"]),
            "detectorIndex" =>
                read(f["nirs/data1/measurementList$((j - 1) % 4 + 1)/detectorIndex"]),
            "wavelengthIndex" =>
                read(f["nirs/data1/measurementList$((j - 1) % 4 + 1)/wavelengthIndex"]),
        )
            haskey(g, k) && NA.HDF5.delete_object(g, k)
            g[k] = v
        end
    end
    return nothing
end
n_raw = import_snirf(joinpath(testfiles_path, "nirs", "fnirs-test-snirf.snirf"))
n = import_snirf(f_sn)
@test size(n.data) == (4, 500, 2) && n.epoch_time[1] ≈ -1
@test all(==("nirs_hrf_hbo"), n.header.recording[:channel_type])
@test n.epochs.condition == ["test", "2"] && nrow(n.markers) == 0
@test n.data[:, :, 2] == n_raw.data[5:8, :, 1]
# averages of several conditions are not an averaged object; the average of one condition is
@test datatype(n) == "nirs"
a_hrf = average_epochs(n; condition = "test")
@test datatype(a_hrf) == "avg" && nepochs(a_hrf) == 1 && a_hrf.data == n.data[:, :, 1:1]
@test all(isnan, avg_measures(a_hrf; t = (0, 5)).se)
# two subjects: average over the subjects
n_s2 = deepcopy(n)
n_s2.data .*= 3
a_hrf = average_epochs(append_epochs(n, n_s2); condition = "2")
@test datatype(a_hrf) == "avg" && nepochs(a_hrf) == 3
@test a_hrf.data[:, :, 1] ≈ 2 .* n.data[:, :, 2]
@test all(isfinite, avg_measures(a_hrf; t = (0, 5)).se)
# channel types from the SNIRF data types
@test NA._snirf_type.(
    [1, 99999, 301, 410, 102, 99999],
    ["", "HbO", "x", "", "", "x"],
    [-1, -1, 3, -1, -1, -1],
) ==
      ["nirs_int", "nirs_hbo", "nirs_dskew", "nirs_bfi", "nirs_ph", "other"]

@info "Test: import_nirs()"
n = import_nirs(joinpath(testfiles_path, "nirs", "fnirs-test-nirs.nirs"))
@test n.header.recording[:data_type] == "nirs"
@test n.header.recording[:file_type] == "NIRS"
mat = NA.matread(joinpath(testfiles_path, "nirs", "fnirs-test-nirs.nirs"))
# 25.04 Hz (t) → resampled to 25 Hz, the same duration
@test 1 / (mat["t"][2] - mat["t"][1]) ≈ 25.040064102564102
@test sr(n) == 25
@test signal_len(n) == round(Int64, size(mat["d"], 1) * 25 / 25.040064102564102)
@test n.data[1:size(mat["d"], 2), 1, 1] ≈ mat["d"][1, :] rtol = 1e-3
# markers: one per non-zero stimulus sample; value = condition (column of s)
s_mat = mat["s"] isa AbstractVector ? reshape(mat["s"], :, 1) : mat["s"]
@test nrow(n.markers) == count(!iszero, s_mat)
@test all(in(string.(1:size(s_mat, 2))), n.markers[!, :value])
# stimuli of a file edited to a block of 100 samples and an onset (one sample)
mat["s"] = zeros(size(mat["d"], 1), 2)
mat["s"][51:150, 1] .= 1
mat["s"][201, 2] = 1
NA.MAT.matwrite(joinpath(tmp, "blocks.nirs"), mat)
n = import_nirs(joinpath(tmp, "blocks.nirs"))
@test n.markers.value == ["1", "2"]
@test n.markers.start ≈ [50, 200] ./ 25.040064102564102 rtol = 1e-3
@test n.markers.length ≈ [100 / 25.040064102564102, 0] rtol = 1e-3

# Aurora: motion sensors (samples × 4 sensors × 3 axes) as auxiliary channels
n = import_nirs(joinpath(testfiles_path, "nirs", "aurora", "2022-05-23_004.nirs"))
@test nchannels(n) == 40 + 12 &&
      labels(n)[41:45] == ["AUX1_1", "AUX2_1", "AUX3_1", "AUX4_1", "AUX1_2"]
@test n.markers.value == ["1", "2", "3"]

@info "Test: import_artinis()"
# .oxy4: OctaMon, 8 source-detector pairs (github.com/DenisMot/xdf_to_snirf, MIT license); compared
# with the SNIRF file of the same recording
f_oxy4 = joinpath(testfiles_path, "nirs", "artinis", "fnirs-test-artinis.oxy4")
n = import_artinis(f_oxy4)
@test n.header.recording[:data_type] == "nirs"
@test n.header.recording[:file_type] == "Artinis"
@test (sr(n), nchannels(n), signal_len(n)) == (10, 17, 28802)
@test labels(n)[[1, 8, 9, 16, 17]] ==
      ["S1_D1 757", "S8_D2 757", "S1_D1 852", "S8_D2 852", "Battery_id_16101"]
@test n.header.recording[:channel_type] == [fill("nirs_int", 16); "nirs_aux"]
@test n.header.recording[:wavelengths] == [757.0, 852.0]
@test n.header.recording[:wavelength_index] == repeat([1, 2]; inner = 8)
@test n.header.recording[:optode_pairs] == repeat([1:8 [1, 1, 1, 1, 2, 2, 2, 2]], 2)
@test n.header.recording[:recording_date] == "2021-08-02" &&
      n.header.recording[:recording_time] == "14:37:21"
# rows: channels 1, 8, 9 and 16 of the SNIRF file, aux1
@test n.data[[1, 8, 9, 16, 17], pos(28802), 1] ≈ [
    1.526686974e-5 0.194760105 0.1970153207 0.1907655724 0.2205464136
    1.526686974e-5 0.9544430063 0.9544430063 0.384591782 0.3899419867
    1.526686974e-5 0.1232395205 0.1263281104 0.1199499303 0.142724983
    1.526686974e-5 0.9544430063 0.9544430063 0.207252606 0.2055890596
    0.0 1.5085 1.494875 1.466 1.4645
] rtol = 1.0e-7
# events of the SNIRF file: names (stim1-stim4) and numbers of events, onsets of stim1 and stim4;
# the .oxy4 file has 58 events, 3 of them are repeated
@test nrow(n.markers) == 55 && all(==("stim"), n.markers.type)
@test [count(==(v), n.markers.value) for v in ("LSL 1", "LSL 100", "LSL 111", "LSL 2")] ==
      [2, 25, 27, 1]
@test n.markers[n.markers.value .== "LSL 1", :start] == [491.6, 966.2]
@test n.markers[n.markers.value .== "LSL 2", :start] == [1087.0]
# the template of the optodes is not in the file: no positions
@test all(iszero, n.locs.loc_x) && locs_coord(n).unit == ""
# templates in a separate file (the positions are those of the SNIRF file, in cm: S1 -2.47, 2.47;
# D1 0, 0)
f_tpl = joinpath(tmp, "optodetemplates.xml")
tpl_opt(t, id, x, y) =
    "<$(t)XOptode ID=\"$id\"><$(t)X_ID>$id</$(t)X_ID><X>$x</X><Y>$y</Y></$(t)XOptode>"
tpl_sub(g) =
    "<SubTemplate ID=\"$g\" name=\"Group$g\"><DistanceScale>30</DistanceScale>" *
    tpl_opt("R", g, 0, 0) *
    join(
        tpl_opt("T", 4 * (g - 1) + k, x, y) for (k, (x, y)) in enumerate((
            (-0.7071, 0.7071), (-0.7071, -0.7071), (0.7071, 0.7071), (0.7071, -0.7071),
        ))
    ) * "</SubTemplate>"
tpl_comb = join(
    "<combination ID=\"$k\"><RXOptodeID>$(k < 5 ? 1 : 2)</RXOptodeID>" *
    "<TXOptodeID>$k</TXOptodeID></combination>" for k = 1:8
)
write(
    f_tpl,
    "<OptodeTemplates xmlns=\"http://www.artinis.com/oxymon\">" *
    "<OptodeTemplate ID=\"74\" name=\"OctaMon\">$(tpl_sub(1))$(tpl_sub(2))$tpl_comb" *
    "</OptodeTemplate></OptodeTemplates>",
)
n2 = import_artinis(f_oxy4; template = f_tpl)
@test n2.data == n.data && labels(n2) == labels(n)
@test n2.header.recording[:optode_pairs] == n.header.recording[:optode_pairs]
@test locs_coord(n2).unit == "mm"
xy(l) = Vector(n2.locs[findfirst(==(l), n2.locs.label), [:loc_x, :loc_y]])
@test xy("S1") .- xy("D1") ≈ [-24.7485, 24.7485]
@test xy("S8") .- xy("D2") ≈ [24.7485, -24.7485]
@test xy("D1") ≈ -xy("D2")
# concentrations: the source-detector distance is 35 mm
hb = od2conc(intensity2od(n2); ppf = [6, 6])
@test length(get_channel(hb; type = "nirs_hbo")) == 8
@test_throws ArgumentError od2conc(intensity2od(n); ppf = [6, 6])
# a template that is not in the file
write(f_tpl, "<OptodeTemplates><OptodeTemplate ID=\"1\"/></OptodeTemplates>")
@test import_artinis(f_oxy4; template = f_tpl).data == n.data

# .oxy5: two Brite devices, 32 long and 4 short channels, template in the file (Zenodo 21203242, CC BY
# 4.0; the first 4500 samples in two blocks, the header is not changed: 52757 samples)
f_oxy5 = joinpath(testfiles_path, "nirs", "artinis", "fnirs-test-artinis.oxy5")
n = import_recording(f_oxy5)
@test (sr(n), signal_len(n)) == (75, 4500)
@test length(get_channel(n; type = "nirs_int")) == 72
@test labels(n)[[1, 17, 18, 72]] == ["S1_D1 762", "S2_D1 762", "S7_D5 762", "S17_D13 843"]
@test "25054_ACC DATA X" in labels(n)
@test length(n.header.recording[:src_labels]) == 20 &&
      length(n.header.recording[:det_labels]) == 16
# the first optical densities of the file (Float32): lasers 1 and 2 of receiver 1
@test -log10.(n.data[[1, 37], 1, 1]) ≈ reinterpret(Float32, [0x3fcd3f4a, 0x3fbfe0aa])
# markers: number of the sample (3424, 75 Hz); the other events are outside the signal
@test n.markers.value == ["B"] && n.markers.start ≈ [3424 / 75]
# distances in the template: 30 mm, short channels 10 mm
sd(l) = begin
    p = split(split(l)[1], "_")
    a, b = (n.locs[findfirst(==(x), n.locs.label), :] for x in p)
    hypot(a.loc_x - b.loc_x, a.loc_y - b.loc_y)
end
d = sd.(labels(n)[1:36])
@test count(≈(30; atol = 0.01), d) == 32 && count(≈(10; atol = 0.01), d) == 4
@test n.markers.type == ["stim"]

# incomplete file: the first block is imported
b = read(f_oxy5)
f_cut = joinpath(tmp, "cut.oxy5")
write(f_cut, b[1:(end - 1000)])
@test signal_len(import_artinis(f_cut)) == 2250
# lost samples: numbers of the samples of an uncompressed copy are changed
root, p0 = NA._artinis_header(b, f_oxy5)
raw = NA._artinis_blocks(b, p0, f_oxy5)
lay = NA._artinis_layout(root, raw, 5, f_oxy5)
@test (lay.n, lay.width, lay.rx, length.(lay.sources)) == (4500, 1388, [8, 8], [10, 10])
counter = NA._artinis_column(raw, lay, 0, Int32)
@test counter == 0:4499
m = NA._artinis_events(root, vcat(0:3000, 3011:4509), 75.0)
@test m.start ≈ [3414 / 75] && m.value == ["B"]
@test NA._artinis_sources([762.0, 842, 764, 844, 751, 841]) == [[1, 2], [3, 4], [5, 6]]
@test NA._artinis_sources([857.0, 763, 905]) == [[1, 2, 3]]

# errors
write(f_cut, b[1:3000])
@test_throws ArgumentError import_artinis(f_cut)
write(f_cut, b[1:5000])
@test_throws ArgumentError import_artinis(f_cut)
@test_throws ArgumentError import_artinis(joinpath(tmp, "missing.oxy5"))
@test_throws ArgumentError import_artinis(f_oxy4; template = joinpath(tmp, "missing.xml"))
@test_throws ArgumentError import_artinis(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))

@info "Test: import_hitachi()"
# ETG-4000, 3x11 probe (52 channels), oxy- and deoxyhemoglobin, without the header (DANS
# 10.17026/dans-zym-vewk, CC0; the first 600 samples)
f_oxy = joinpath(testfiles_path, "nirs", "hitachi", "fnirs-test-hitachi_Probe1_Oxy.csv")
n = import_hitachi(f_oxy)
@test n.header.recording[:data_type] == "nirs" && n.header.recording[:file_type] == "Hitachi"
@test (sr(n), nchannels(n), signal_len(n)) == (10, 104, 600)
@test n.header.recording[:channel_type] == [fill("nirs_hbo", 52); fill("nirs_hbr", 52)]
@test all(==("μM·mm"), n.header.recording[:unit])
# mM·mm in the files
v_oxy = [split(l, '\t') for l in readlines(f_oxy)]
v_deoxy = [split(l, '\t') for l in readlines(replace(f_oxy, "Oxy" => "Deoxy"))]
@test all(
    k -> n.data[:, k, 1] ≈
         1000 .* parse.(Float64, [v_oxy[k + 1][2:53]; v_deoxy[k + 1][2:53]]), 1:600,
)
@test n.data[[1, 52, 53, 104], 1, 1] ≈ [-56.8, -26.7, 8.6, 42.5]
@test n.markers.type == ["stim"] && n.markers.start == [10.0] && n.markers.value == ["1"]
# the same recording from the other file
@test import_recording(replace(f_oxy, "Oxy" => "Deoxy")).data == n.data
# probe: 17 sources, 16 detectors; pairs of neighboring optodes, 30 mm
r = n.header.recording
@test length(r[:src_labels]) == 17 && length(r[:det_labels]) == 16
@test labels(n)[[1, 2, 10, 11, 12, 52, 53]] ==
      ["S1_D1 HbO", "S2_D1 HbO", "S6_D5 HbO", "S1_D6 HbO", "S7_D1 HbO", "S17_D16 HbO", "S1_D1 HbR"]
opt_xy = Matrix(n.locs[:, [:loc_x, :loc_y]])
p_xy = [(opt_xy[a, :], opt_xy[17 + b, :]) for (a, b) in eachrow(r[:optode_pairs])]
@test all(x -> hypot((x[1] .- x[2])...) ≈ 30, p_xy) && locs_coord(n).unit == "mm"
@test allunique(eachrow(r[:optode_pairs][1:52, :]))
# coordinates of the channels measured on the head (KoordsRecoded.txt of the dataset): distances
# (mm) of channel 16 to channels 5, 6, 15, 17, 26, 27, 37 and to channels 1 and 52
mid = [(x[1] .+ x[2]) ./ 2 for x in p_xy[1:52]]
d16 = [hypot((mid[16] .- mid[k])...) for k in (5, 6, 15, 17, 26, 27, 37)]
@test d16 ≈ [fill(sqrt(450), 2); 30; 30; fill(sqrt(450), 2); 30]

# files with the header: copies of the files above, with invented contents of the header (as in version
# 1.08 and 1.25), all columns of the ETG-4000, 24 channels, two probes
function hitachi_copy(v, probe, type; ch = 24, mode = "3x3", eol = "\n", excl = 0)
    hdr = [
        "Header", "File Version,1.08", "Patient Information", "ID,P01", "Name,Test",
        "Comment,a comment, with commas", "Age, 25y", "Sex,Male", "Analyze Information",
        "AnalyzeMode,Continuous", "HPF[Hz],0.01", "LPF[Hz],No Filter",
        "Measure Information", "Date,2009/08/19 15:27", "Mode,$mode", "Wave[nm],695,830",
        "Sampling Period[s],0.1", "StimType,STIM",
        "Exception Ch," * join([Int(k == excl) for k = 1:ch], ","), "", "", "Data",
        "Probe$probe($type)," * join(["CH$k" for k = 1:ch], ",") *
        ",Mark,Time,BodyMovement,RemovalMark,PreScan",
    ]
    rows = [
        join(
            [
                x[1:(ch + 1)]; x[54]; "15:27:33.35"; k in 21:30 ? "1" : "0";
                k == 50 ? "1" : "0"; "0"
            ],
            ",",
        ) for (k, x) in enumerate(v[2:101])
    ]
    return join([hdr; rows], eol) * eol
end
d_hit = mkpath(joinpath(tmp, "hitachi"))
hit(p, t) = joinpath(d_hit, "x_HBA_Probe$(p)_$t.csv")
write(hit(1, "Oxy"), hitachi_copy(v_oxy, 1, "Oxy"; excl = 2))
write(hit(1, "Deoxy"), hitachi_copy(v_deoxy, 1, "Deoxy"; eol = "\r\n"))
write(hit(2, "Oxy"), hitachi_copy(v_oxy, 2, "Oxy"; ch = 22, mode = "3x5"))
write(hit(2, "Total"), hitachi_copy(v_oxy, 2, "Total"; ch = 22, mode = "3x5"))
@test detect_format(hit(1, "Oxy")) === :hitachi
m = import_hitachi(hit(2, "Total"))
r = m.header.recording
@test size(m) == (92, 100, 1) && sr(m) == 10
@test [count(==(t), r[:channel_type]) for t in ("nirs_hbo", "nirs_hbr", "nirs_hbt")] ==
      [46, 24, 22]
@test m.data[1:24, :, 1] ≈ n.data[1:24, 1:100, 1]
@test m.data[25:46, :, 1] ≈ n.data[1:22, 1:100, 1]
@test m.data[47:70, :, 1] ≈ n.data[53:76, 1:100, 1]
# 3x3: two grids of 5 sources and 4 detectors; 3x5: 8 and 7
@test length(r[:src_labels]) == 18 && length(r[:det_labels]) == 15
@test labels(m)[[1, 12, 13, 25, 46]] ==
      ["S1_D1 HbO", "S5_D4 HbO", "S6_D5 HbO", "S11_D9 HbO", "S18_D15 HbO"]
@test r[:optode_pairs][71:92, :] == r[:optode_pairs][25:46, :]
@test findall(r[:bad_channel]) == [2]
@test r[:highpass][1] == 0.01 && r[:lowpass][1] == 5
@test (r[:recording_date], r[:recording_time]) == ("2009-08-19", "15:27:33")
@test m.header.subject[:id] == "P01" && m.header.subject[:last_name] == "Test"
@test occursin("Comment: a comment, with commas", m.header.notes)
@test m.markers.value == ["BAD_MOVEMENT", "BAD_REMOVED"]
@test m.markers.start ≈ [2.0, 4.9] && m.markers.length ≈ [1.0, 0.1]
# a file with other samples is not added
write(hit(1, "Total"), join(readlines(hit(1, "Oxy"))[1:(end - 1)], "\n"))
write(hit(1, "Total"), replace(read(hit(1, "Total"), String), "(Oxy)" => "(Total)"))
@test !("nirs_hbt" in import_hitachi(hit(1, "Oxy")).header.recording[:channel_type][1:70])

# SNIRF: the same data
export_snirf(n; file_name = joinpath(tmp, "hitachi.snirf"))
@test import_snirf(joinpath(tmp, "hitachi.snirf")).data ≈ n.data

# grids: 3x5 (22 channels), 4x4 (24), 3x3 (12, 24); a number of channels that does not fit
@test size.(getfield.(NA._hitachi_grid.(["3x5", "4x4", "3x3", "3x3"], [22, 24, 12, 24]), :pairs), 1) ==
      [22, 24, 12, 24]
@test isnothing(NA._hitachi_grid("3x5", 24)) && isnothing(NA._hitachi_grid("", 24))
# dates; "3/4/20": the order of the day and month is not known
@test NA._hitachi_datetime("18/11/2016 15:07", "07:25.8") == ("2016-11-18", "15:07:00")
@test NA._hitachi_datetime("5/17/04 5:14", "") == ("2004-05-17", "05:14:00")
@test NA._hitachi_datetime("3/4/20 10:20", "") == ("3/4/20", "10:20:00")
# unknown probe: channels S1_D1, S2_D2, …, no positions; probe and sampling_rate arguments
f_u = joinpath(tmp, "unknown_Total.csv")
write(
    f_u,
    replace(
        join([join(x[1:25], ',') for x in v_oxy[1:21]], "\n"), "Probe1(Oxy)" => "Probe1(Total)",
    ),
)
u = import_hitachi(f_u; sampling_rate = 5)
@test sr(u) == 5 && labels(u)[24] == "S24_D24 HbT" && all(iszero, u.locs.loc_x)
@test labels(import_hitachi(f_u; probe = "4x4"))[24] == "S8_D8 HbT"

# errors
write(f_u, replace(hitachi_copy(v_oxy, 1, "Oxy"), "Probe1(Oxy)" => "Probe1"))
@test_throws ArgumentError import_hitachi(f_u)
write(f_u, replace(hitachi_copy(v_oxy, 1, "Oxy"), "\n5," => "\n5,x"))
@test_throws ArgumentError import_hitachi(f_u)
@test_throws ArgumentError import_hitachi(f_oxy; probe = "3")
@test_throws ArgumentError import_hitachi(f_oxy; sampling_rate = 0)
@test_throws ArgumentError import_hitachi(joinpath(tmp, "missing.csv"))
@test_throws ArgumentError import_hitachi(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))

@info "Test: import_shimadzu()"
# LABNIRS, hemoglobin (excerpt of a recording, 190-225 s; figshare 31839673, CC BY 4.0)
f_shi = joinpath(testfiles_path, "nirs", "shimadzu", "fnirs-test-shimadzu.txt")
n = import_recording(f_shi)
r = n.header.recording
@test r[:file_type] == "Shimadzu" && datatype(n) == "nirs"
@test r[:channel_type] == repeat(["nirs_hbo", "nirs_hbr", "nirs_hbt"]; inner = 35)
@test labels(n)[[1, 2, 36, 105]] == ["S1_D1 HbO", "S2_D1 HbO", "S1_D1 HbR", "S12_D12 HbT"]
@test (length(r[:src_labels]), length(r[:det_labels]), nrow(n.locs)) == (12, 12, 24)
# 0.039 s → 26 Hz
@test sr(n) == 26 && signal_len(n) == round(Int64, 898 * 0.039 * 26)
@test unique(r[:unit]) == ["μM·mm"]
@test maximum(abs, n.data[71:105, :, 1] .- n.data[1:35, :, 1] .- n.data[36:70, :, 1]) < 0.1
@test (r[:recording_date], r[:recording_time]) == ("2024-07-22", "15:36:44")
# tasks 11 and 12 (without marks) at 199.914 and 221.910 s, first sample: 190.008 s
@test n.markers.value == ["11", "12"] && all(==("stim"), n.markers.type)
@test n.markers.start ≈ [199.914, 221.910] .- 190.008 atol = 0.02
@test all(iszero, n.markers.length)
@test occursin("First sample (s): 190.008", n.header.notes)
@test occursin("ch-3 S2_D2", n.header.notes)

# absorbance and hemoglobin (labnirs2snirf, MIT; 8 samples)
f_abs = joinpath(testfiles_path, "nirs", "shimadzu", "fnirs-test-shimadzu_abs.txt")
@test detect_format(f_abs) === :shimadzu
n = import_shimadzu(f_abs)
r = n.header.recording
@test labels(n) == [
    "S2_D1 780", "S2_D2 780", "S2_D1 805", "S2_D2 805", "S2_D1 830", "S2_D2 830",
    "S2_D1 HbO", "S2_D2 HbO", "S2_D1 HbR", "S2_D2 HbR", "S2_D1 HbT", "S2_D2 HbT",
]
@test r[:src_labels] == ["S2"] && r[:det_labels] == ["D1", "D2"]
@test r[:optode_pairs][1:2, :] == [1 1; 1 2]
@test r[:wavelengths] == [780, 805, 830]
@test r[:wavelength_index] == [1, 1, 2, 2, 3, 3, 0, 0, 0, 0, 0, 0]
@test n.data[[1, 6], 1, 1] ≈ exp10.(-[0.770362, 0.635424])
@test n.markers.value == ["1", "2", "mark"]
@test n.markers.start ≈ [2, 4, 6] .* 0.021
# the concentrations of od2conc() agree with those of the system (other extinction coefficients)
n_od = delete_channel(n; ch = get_channel(n; type = ["nirs_hbo", "nirs_hbr", "nirs_hbt"]))
n_od = od2conc(intensity2od(n_od))
for t in ("nirs_hbo", "nirs_hbr")
    a, b = (
        vec(o.data[get_channel(o; ch = get_channel(o; type = t)), :, 1]') for
        o in (n_od, n)
    )
    a, b = (
        reduce(
            vcat,
            [x[k] .- x[k[1]] for k in (1:(length(x) ÷ 2), (length(x) ÷ 2 + 1):length(x))],
        ) for x in (a, b)
    )
    @test NA.Statistics.cor(a, b) > 0.99 && 0.8 < sum(a .* b) / sum(abs2, b) < 1.2
end

# edited copies
shi = read(f_abs, String)
f_e = joinpath(tmp, "shimadzu.txt")
# a task with a duration, Windows line ends, no "Comment" line
write(
    f_e,
    replace(
        shi, "\t00\t    0\t    1\t" => "\t01\t    0\t    1\t", "Comment\tcomment1\n" => "",
        "\n" => "\r\n",
    ),
)
m = import_shimadzu(f_e)
@test m.data == n.data
@test m.markers.value == ["1", "2", "mark"] && m.markers.length ≈ [2 * 0.021, 0, 0]
# time that starts again, a value that is not a number, a missing pair, another file
write(f_e, replace(shi, "     0.105\t" => "     0.000\t"))
@test_throws ArgumentError import_shimadzu(f_e)
write(f_e, replace(shi, "0.781117" => "abc"))
@test_throws ArgumentError import_shimadzu(f_e)
write(f_e, replace(shi, "(2,1)(2,2)" => "(2,1)"))
@test_throws ArgumentError import_shimadzu(f_e)
@test_throws ArgumentError import_shimadzu(joinpath(tmp, "missing.txt"))
@test_throws ArgumentError import_shimadzu(
    joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"),
)

@info "Test: import_boxy()"
# ISS Imagent, BOXY 0.84: 1 detector, 8 light sources (830 and 690 nm)
f_box = joinpath(testfiles_path, "nirs", "boxy", "boxy_0_84_triggers_unparsed.txt")
box = read(f_box, String)
n = import_recording(f_box)
r = n.header.recording
@test r[:file_type] == "BOXY" && datatype(n) == "nirs"
@test r[:channel_type] ==
      [fill("nirs_int", 8); fill("nirs_ac", 8); fill("nirs_ph", 8); "nirs_aux"]
@test labels(n)[[1, 2, 9, 24, 25]] ==
      ["S1_D1 830", "S2_D1 690", "S1_D1 AC 830", "S8_D1 Ph 690", "aux-1"]
@test r[:unit][[1, 9, 17]] == ["a.u.", "a.u.", "°"]
@test r[:wavelengths] == [690, 830] && r[:wavelength_index][1:4] == [2, 1, 2, 1]
@test nrow(n.locs) == 9
# 79.4722 Hz → 79 Hz
@test sr(n) == 79 && signal_len(n) == round(Int64, 552 * 79 / 79.4722)
# DC, AC and phase of the light sources 1 and 8 (first sample)
raw = NA._boxy_read(f_box)
val(d, l, s) = raw.data[
    findfirst(==((det = d, light = l, signal = s)), raw.columns), :,
]
@test val(1, 1, "DC")[1] == 62.7344 && val(1, 8, "AC")[1] == 0.908983
@test val(1, 1, "PH")[1:2] == [74.157, 253.982]
# phase: nearest sample, no interpolated values
@test all(in(Set(val(1, 1, "PH"))), n.data[17, :, 1])
# digital input: values 1-5, 0.5 s each
@test n.markers.value == string.(1:5)
@test n.markers.start ≈ [105, 185, 265, 344, 424] ./ 79.4722
@test n.markers.length ≈ [40, 40, 39, 40, 40] ./ 79.4722
@test occursin("Calibration: not applied", n.header.notes)
@test occursin("Source-detector distance (cm): 3.0", n.header.notes)
# the same recording, light sources in columns
m = import_boxy(joinpath(testfiles_path, "nirs", "boxy", "boxy_0_84_triggers_parsed.txt"))
@test m.data == n.data && labels(m) == labels(n) && m.markers == n.markers

# light sources at the same place: pairs with two wavelengths
m = import_boxy(f_box; sources = [1, 1, 2, 2, 3, 3, 4, 4])
@test labels(m)[1:3] == ["S1_D1 830", "S1_D1 690", "S2_D1 830"]
@test m.header.recording[:src_labels] == ["S1", "S2", "S3", "S4"]
@test m.header.recording[:optode_pairs][[1, 2, 3], :] == [1 1; 1 1; 2 1]
m_hb = od2conc(intensity2od(m))
@test count(==("nirs_hbo"), m_hb.header.recording[:channel_type]) == 4
@test_throws ArgumentError import_boxy(f_box; sources = [1, 1])
@test_throws ArgumentError import_boxy(f_box; sources = [0, 1, 2, 3, 4, 5, 6, 7])
@test_throws ArgumentError import_boxy(f_box; sources = fill(1, 8))
# amplitude and phase in a SNIRF file
f_e = joinpath(tmp, "boxy.snirf")
export_snirf(m; file_name = f_e)
m2 = import_snirf(f_e)
@test m2.header.recording[:channel_type] == m.header.recording[:channel_type]
@test labels(m2) == labels(m) && m2.data ≈ m.data
@test m2.header.recording[:unit][1:24] == m.header.recording[:unit][1:24]

# BOXY 0.40: 8 detectors, 10 light sources, no wavelengths, no digital input
f_b40 = joinpath(testfiles_path, "nirs", "boxy", "boxy_0_40_notriggers_unparsed.txt")
@test detect_format(f_b40) === :boxy
n = import_boxy(f_b40)
# 62.5 Hz → 125 Hz: the samples are kept
@test sr(n) == 125 && size(n) == (240, 376, 1)
@test labels(n)[[1, 80, 160, 240]] == ["S1_D1", "S10_D8", "S10_D8 AC", "S10_D8 Ph"]
@test isempty(n.header.recording[:wavelengths]) && nrow(n.markers) == 0
@test n.data[[1, 2, 11], 1, 1] ≈ [6.8906, -1.0156, 583.91]
@test n.data[161, 1, 1] == 138.645
m = import_boxy(f_b40; wavelengths = repeat([690, 830], 5))
@test labels(m)[1:2] == ["S1_D1 690", "S2_D1 830"] && m.data == n.data
@test_throws ArgumentError import_boxy(f_b40; wavelengths = [690, 830])

# edited copies: marks, the last sample not complete
f_e = joinpath(tmp, "boxy.txt")
l = split(box, '\n')
k = findlast(startswith("3\t1\t"), l)
v = split(l[k], '\t')
v[9] = "2"
write(f_e, join([l[1:(k - 1)]; join(v, '\t'); l[(k + 1):(end - 3)]], '\n'))
m = import_boxy(f_e)
@test m.markers.value[1] == "mark 2" && m.markers.start[1] ≈ 2 / 79.4722
@test epoch_len(m) == round(Int64, 551 * 79 / 79.4722)
# a missing light source, a value that is not a number, no signals, another file
write(f_e, join(deleteat!(copy(l), k + 1), '\n'))
@test_throws ArgumentError import_boxy(f_e)
write(f_e, replace(box, "0.878017" => "abc"))
@test_throws ArgumentError import_boxy(f_e)
write(f_e, first(split(box, "#DATA BEGINS")))
@test_throws ArgumentError import_boxy(f_e)
@test_throws ArgumentError import_boxy(joinpath(tmp, "missing.txt"))
@test_throws ArgumentError import_boxy(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))

@info "Test: import_nirx()"
# MNE read_raw_nirx: the same samples (12.5 Hz, NeuroAnalyzer: exact ×2 upsampling to 25 Hz), channels
# grouped by wavelength (MNE: S1_D2 760, S1_D2 850, S1_D9 760, …)
n = import_nirx(joinpath(testfiles_path, "nirs", "nirx", "NIRS-2020-08-18_001.hdr"))
@test n.header.recording[:data_type] == "nirs"
@test n.header.recording[:file_type] == "NIRX"
@test (sr(n), nchannels(n), signal_len(n)) == (25, 26, 440)
@test n.header.recording[:optode_pairs][1:2, :] == [1 2; 1 9]
@test n.header.recording[:wavelengths] == [760.0, 850.0]
# MNE: onsets 0.0, 7.52, 10.64 s, conditions 4, 2, 1
@test n.markers[!, :start] == [0.0, 7.52, 10.64]
@test n.markers[!, :value] == ["4", "2", "1"]
@test n.header.recording[:recording_date] == "2020-08-18" &&
      n.header.recording[:recording_time] == "14:26:39"
@test n.header.recording[:recording] == "NIRScoutX 64x32"
# NIRStar 15.0 (MNE: 20 channels, 92 samples at 6.25 Hz → 25 Hz)
n = import_nirx(joinpath(testfiles_path, "nirs", "nirx-15.0", "NIRS-2019-10-27_003.hdr"))
@test (sr(n), nchannels(n), signal_len(n)) == (25, 20, 368)
@test n.data[[1, 11], 1, 1] ≈ [0.9188149, 1.0090762]
@test n.markers.start == [33, 56, 73] ./ 6.25 && n.markers.value == ["1", "2", "2"]
@test occursin("Triggers are 1, 2, 2", n.header.notes)
# NIRSport, saturated samples (MNE: 3 segments): values of the .nosatflags files
n = import_nirx(joinpath(testfiles_path, "nirs", "nirsport", "NIRS-2021-04-28_009.hdr"))
@test nchannels(n) == 26 && !any(isnan, n.data)
sat_m = n.markers[n.markers.type .== "BAD", :]
@test sat_m.start ≈ [4.416, 4.8, 10.56] atol = 1e-3
@test sat_m.length ≈ [0.288, 0.96, 2.304] atol = 1e-3
@test sat_m.channel[1] == ["F7_F9 760", "F7_F9 850"]
@test n.header.recording[:recording_date] == "2021-04-28"
# Aurora (MNE: 40 channels, 10.17 Hz)
n = import_nirx(joinpath(testfiles_path, "nirs", "aurora", "2022-05-23_004_config.hdr"))
@test (sr(n), nchannels(n)) == (10, 40)
@test n.header.recording[:optode_pairs][1:4, :] == [1 1; 1 2; 1 3; 2 1]
@test n.data[[1, 21], 1, 1] ≈ [0.00827438, 0.00607373] rtol = 1e-3
@test n.markers.value == ["1", "2", "3"] &&
      n.markers.start ≈ [19, 25, 31] ./ 10.172526041666666
@test NA._nirx_datetime("mer. 2 déc. 2020 17:04:21.750") == ("2020-12-02", "17:04:21")
@test NA._nirx_datetime("x 10:00:00") == ("x", "10:00:00")

@info "Test: import_ft()"
# compared with the MATLAB contents (data.trial{1})
mat =
    NA.matread(joinpath(testfiles_path, "eeg", "eeg-test-fieldtrip.mat"))["data"]
eeg = import_ft(joinpath(testfiles_path, "eeg", "eeg-test-fieldtrip.mat"); type = :eeg)
@test eeg.header.recording[:data_type] == "eeg"
@test eeg.header.recording[:file_type] == "FT"
@test (sr(eeg), nchannels(eeg), signal_len(eeg)) == (256, 24, 308480)
@test eeg.data[:, :, 1] == mat["trial"][1]
@test labels(eeg)[1] == "Fp1"
meg = import_ft(joinpath(testfiles_path, "meg", "meg-test-fieldtrip.mat"); type = :meg)
# grad.coordsys (neuromag) and grad.unit (cm)
@test locs_coord(meg) == (system = "ElektaNeuromag", unit = "cm", guessed = false)
@test meg.header.recording[:data_type] == "meg"
@test meg.header.recording[:file_type] == "FT"
# the same recording as meg-test-fiff.fif: T → fT, T/m → fT/cm
@test meg.data[12, pos(32000), 1] ≈ [
    37475.75757133061,
    47371.71169613672,
    37014.06476161138,
    -2739.7155741580623,
    -558.0902095507164,
] rtol = 1e-9
@test meg.data[13, pos(32000), 1] ≈ [
    -73.67706281630497,
    193.15338089679952,
    93.58978249638739,
    -304.6646111052611,
    205.10101270484896,
] rtol = 1e-9
# fNIRS: 25.04 Hz → resampled to 25 Hz (the same duration)
nirs = import_ft(joinpath(testfiles_path, "nirs", "fnirs-test-fieldtrip.mat"); type = :nirs)
@test locs_coord(nirs).unit == "mm" && nirs.header.recording[:length_unit] == "mm"
@test nirs.header.recording[:data_type] == "nirs"
@test nirs.header.recording[:file_type] == "FT"
@test sr(nirs) == 25
@test signal_len(nirs) == round(Int64, 9015 * 25 / 25.040064102561335)
m = import_ft(
    joinpath(testfiles_path, "events", "events-test-fieldtrip.mat");
    type = :events,
)
@test m isa DataFrame
# start and length in samples
@test m[1:3, :start] == [0.0, 10528.0, 10742.0]
@test m[1:3, :value] == ["Impedance", "s111", "s130"]
m_new = markers_s2t(m; fs = 256)
@test m_new[2, :start] == NA.s2t(10528, 256)
@test m[2, :start] == 10528.0
eeg.markers = m
markers_s2t!(eeg)
@test eeg.markers[2, :start] == m_new[2, :start]
@test_throws ArgumentError import_ft(
    joinpath(testfiles_path, "eeg", "eeg-test-fieldtrip.mat");
    type = :x,
)

# epochs: conditions (trialinfo), onsets (sampleinfo), epoch time; also as a cell array of
# several datasets
f_ftep = joinpath(testfiles_path, "eeg", "eeg-test-fieldtrip-epochs.mat")
ftep = import_ft(f_ftep; type = :eeg)
@test size(ftep.data) == (125, 8, 3) && sr(ftep) == 400 && ftep.epoch_time[1] ≈ -0.01
@test ftep.epochs.condition == ["7", "7", "109"]
@test ftep.epochs.onset ≈ ([331, 1008, 1662] .- 1) ./ 400
@test ftep.data[1, 1:2, 1] == [60.5926513671875, 66.21551513671875]
ftc = import_ft(
    joinpath(testfiles_path, "eeg", "eeg-test-fieldtrip-cell.mat");
    type = :eeg,
    item = 2,
)
@test size(ftc.data)[1:2] == (125, 8)
@test_throws ArgumentError import_ft(
    joinpath(testfiles_path, "eeg", "eeg-test-fieldtrip-cell.mat"); type = :eeg, item = 3,
)
@test import_ft(f_ftep; type = :eeg, variable = "data").data == ftep.data
@test_throws ArgumentError import_ft(f_ftep; type = :eeg, variable = "x")
# averages
fta = import_ft(
    joinpath(testfiles_path, "eeg", "eeg-test-fieldtrip-average.mat");
    type = :eeg,
)
@test datatype(fta) == "avg" && size(fta.data) == (125, 8, 1) && fta.epoch_time[1] ≈ -0.01
@test fta.data[1, 1, 1] ≈ 25.6805419921875
fta = import_ft(
    joinpath(testfiles_path, "meg", "meg-test-fieldtrip-average.mat");
    type = :meg,
)
@test datatype(fta) == "avg" && nepochs(fta) == 1
# trials of different lengths (edited copy): joined, with markers
ft_mat = NA.matread(f_ftep)
ft_d = ft_mat["data"]
ft_d["trial"][2] = ft_d["trial"][2][:, 1:5]
ft_d["time"][2] = ft_d["time"][2][:, 1:5]
f_ftu = joinpath(tmp, "unequal.mat")
NA.MAT.matwrite(
    f_ftu, Dict(
    "data" => Dict(k => ft_d[k] for k in ["label", "fsample", "trial", "time"]),
),
)
ftu = import_ft(f_ftu; type = :eeg)
@test nepochs(ftu) == 1 && signal_len(ftu) == 8 + 5 + 8
@test ftu.markers.start[ftu.markers.type .== "boundary"] ≈ [8, 13] ./ 400
@test ftu.data[:, 14:21, 1] == ftep.data[:, :, 3]
# SSP projectors (edited copies)
ft_mat = NA.matread(joinpath(testfiles_path, "meg", "meg-test-fieldtrip.mat"))
ft_d = ft_mat["data"]
ft_d["trial"][1] = ft_d["trial"][1][:, 1:2000]
ft_d["time"][1] = ft_d["time"][1][:, 1:2000]
# (one channel type: SSP vectors are in SI units, the scale of "mag" and "grad" is different)
ft_ch = findall(any(!=(0), ft_d["trial"][1]; dims = 2)[:])
ft_ch = ft_ch[meg.header.recording[:channel_type][ft_ch] .== "grad"][1:10]
ft_l = labels(meg)[ft_ch]
ft_v = [Float64.(1:10)'; Float64.(10:-1:1)']
# projector: description, vectors × channels, channel names, type of the numbers
ft_proj(desc, v, l, T = Int32) = Dict{String, Any}(
    "kind" => T(1), "active" => T(0), "desc" => desc,
    "data" => Dict{String, Any}(
        "nrow" => T(size(v, 1)), "ncol" => T(size(v, 2)), "row_names" => "",
        "col_names" => Any[l...], "data" => v,
    ),
)
function ft_ssp(p)
    ft_d["hdr"]["orig"]["projs"] = p
    f_ssp = joinpath(mktempdir(), "ssp.mat")
    NA.MAT.matwrite(f_ssp, ft_mat)
    return import_ft(f_ssp; type = :meg)
end
ft_p1, ft_p2 = ft_proj("P1", ft_v[1:1, :], ft_l), ft_proj("P2", ft_v[2:2, :], ft_l)
for (p, l, v) in (
    # one: a structure; several: a structure array
    (ft_p1, ["P1"], ft_v[1:1, :]),
    (NA.MAT.MatlabStructArray([ft_p1, ft_p2]), ["P1", "P2"], ft_v),
    # numbers stored as double
    (
        NA.MAT.MatlabStructArray([ft_proj("P$i", ft_v[i:i, :], ft_l, Float64) for i = 1:2]),
        ["P1", "P2"], ft_v,
    ),
    # channels in a different order than in the recording
    (ft_proj("P1", ft_v[1:1, 10:-1:1], reverse(ft_l)), ["P1"], ft_v[1:1, :]),
    # a channel that is not in the recording
    (ft_proj("P1", [99.0 ft_v[1:1, :]], ["MEG 9999"; ft_l]), ["P1"], ft_v[1:1, :]),
    # different channels of the projectors
    (
        NA.MAT.MatlabStructArray([
            ft_proj("P1", ft_v[1:1, 1:6], ft_l[1:6]), ft_proj("P2", ft_v[2:2, 7:10], ft_l[7:10]),
        ]),
        ["P1", "P2"], [ft_v[1:1, 1:6] zeros(1, 4); zeros(1, 6) ft_v[2:2, 7:10]],
    ),
    # several vectors in one projector
    (ft_proj("P", ft_v, ft_l), ["P-1", "P-2"], ft_v),
)
    m_ssp = ft_ssp(p)
    r_ssp = m_ssp.header.recording
    @test r_ssp[:ssp_labels] == l
    @test findall(r_ssp[:ssp_channels]) == ft_ch
    @test r_ssp[:ssp_data] == v
    # the projected components are removed
    x_ssp = v * m_ssp.data[ft_ch, :, 1]
    y_ssp = v * apply_ssp_projectors(m_ssp).data[ft_ch, :, 1]
    @test maximum(abs, x_ssp) > 0 && maximum(abs, y_ssp) < 1e-9 * maximum(abs, x_ssp)
end

@info "Test: import_duomag()"
mep = import_duomag(joinpath(testfiles_path, "mep", "mep-duomag.m"))
@test datatype(mep) == "mep"
@test mep.header.recording[:file_type] == "DuoMAG"
# one channel, one epoch per pulse, the pulse at 0 s
@test size(mep) == (1, 8129, 19) && labels(mep) == ["MEP"]
@test mep.epoch_time[1755] == 0
@test names(mep.epochs) ==
      ["condition", "source", "reject", "onset", "stimulation_intensity", "coil_type"]
@test all(==("65%"), mep.epochs.condition) && all(==(65), mep.epochs.stimulation_intensity)
@test all(isempty, mep.epochs.coil_type) && all(isnan, mep.epochs.onset)
mep2 = import_duomag(joinpath(testfiles_path, "mep", "mep-duomag.ascii"))
@test datatype(mep2) == "mep"
# the same recording in both formats
@test size(mep2.data) == size(mep.data)
@test sr(mep2) == sr(mep)
@test mep2.data ≈ mep.data rtol = 1e-3
@test mep2.epochs.condition == mep.epochs.condition && mep2.epoch_time == mep.epoch_time
# pulses and peaks detected by the stimulator (13 pulses with peaks)
for o in (mep, mep2)
    m = o.markers
    @test m.start[m.type .== "stim"] ≈ (0:18) .* 8129 ./ sr(o) .+ 1754 / sr(o)
    @test count(m.value .== "positive") == count(m.value .== "negative") == 12
    @test all(==(["MEP"]), m.channel[m.type .== "peak"])
    # the first pulse: the peaks are the extrema of the signal around them
    for (v, f) in (("positive", argmax), ("negative", argmin))
        k = round(Int64, m.start[findfirst(==(v), m.value)] * sr(o)) + 1
        @test f(o.data[1, (k - 5):(k + 5), 1]) == 6
    end
end
@test mep.markers.start ≈ mep2.markers.start && mep.markers.value == mep2.markers.value
# edited copies: several channels; the pulse at different samples
f_mep = readlines(joinpath(testfiles_path, "mep", "mep-duomag.ascii"))
mep_copy(ed...) = begin
    l = copy(f_mep)
    for (k, v) in ed
        l[findfirst(startswith(k), l)] = v
    end
    f = joinpath(mktempdir(), "mep.ascii")
    write(f, join(l, "\r\n"))
    return import_duomag(f)
end
mep3 = mep_copy(
    "stimulation " => "stimulation" * " 1"^19,
    "channel " => "channel " * join(1:19, " "),
)
@test size(mep3) == (19, 8129, 1) && labels(mep3)[[1, 19]] == ["MEP1", "MEP19"]
@test mep3.data[:, :, 1] == permutedims(mep2.data[1, :, :])
@test mep3.markers.channel[mep3.markers.type .== "peak"] ⊆ [["MEP$i"] for i = 1:19]
@test_throws "different number of signals" mep_copy("channel " => "channel 2" * " 1"^18)
mep3 = mep_copy("stim_sample" => "stim_sample 1700" * " 1754"^18)
@test size(mep3) == (1, 1700 + 8129 - 1754, 19) && mep3.epoch_time[1701] == 0
@test mep3.data[1, :, 2] == mep2.data[1, 55:end, 2]
mep3 = mep_copy(
    "stim_intens" => "stim_intens" * " 50"^9 * " 65"^10,
    "coil_type" => "coil_type" * " D70"^19,
)
@test mep3.epochs.condition == [fill("50%", 9); fill("65%", 10)]
@test all(==("D70"), mep3.epochs.coil_type)
# averages of one intensity; common values of the epoch metadata
mep_avg = average_epochs(mep3; condition = "50%")
@test datatype(mep_avg) == "avg" && NA._modality(mep_avg) == "mep" && nepochs(mep_avg) == 10
@test mep_avg.epochs.stimulation_intensity[1] == 50 && mep_avg.epochs.coil_type[1] == "D70"
@test ismissing(average_epochs(mep3).epochs.stimulation_intensity[1])
@test mep_avg.data[1, :, 1] ≈ vec(NA.Statistics.mean(mep3.data[1, :, 1:9]; dims = 2))
@test datatype(delete_epoch(mep_avg; ep = 1)) == "mep"
# saved and loaded
f = joinpath(mktempdir(), "mep.hdf")
for o in (mep2, average_epochs(mep3))
    save_neuro(o; file_name = f, overwrite = true)
    o2 = load_neuro(f)
    @test o2.data == o.data && isequal(o2.epochs, o.epochs) && o2.markers == o.markers
end

@info "Test: MEP saved before v0.29.0 (one channel per pulse)"
let
    # object in the old layout
    old_mep(file_name) = begin
        o = deepcopy(mep2)
        n = nepochs(o)
        o.data = permutedims(o.data, (3, 2, 1))
        o.time_pts = copy(o.epoch_time)
        r = o.header.recording
        r[:label] = ["MEP$i" for i = 1:n]
        for (k, v) in (
            :channel_type => "mep", :unit => "μV", :bad_channel => false,
            :lowpass => sr(o) / 2, :highpass => 0.0, :notch => Float64[],
        )
            r[k] = fill(v, n)
        end
        r[:bad_channel][4] = true
        r[:channel_order] = collect(1:n)
        r[:file_name] = file_name
        r[:stimulation_intensity] = fill(65, n)
        r[:coil_type] = fill("----", n)
        r[:stimulation_sample] = fill(1754, n)
        # samples of the peaks; none: the sample after the pulse (.ascii), 0 (.m)
        s = Dict(v => fill(1755, n) for v in ("positive", "negative"))
        for m in eachrow(mep2.markers[mep2.markers.type .== "peak", :])
            e, k = fldmod1(round(Int64, m.start * sr(o)) + 1, 8129)
            s[m.value][e] = k
        end
        r[:markers_pos], r[:markers_neg] = s["positive"], s["negative"]
        if endswith(file_name, ".m")
            # 0-based samples, positive and negative interchanged
            r[:markers_pos], r[:markers_neg] =
                (replace(s[v] .- 1, 1754 => 0) for v in ("negative", "positive"))
        end
        o.markers = o.markers[1:0, :]
        o.epochs = NA._epochs_default(1, epoch_duration(o); source = file_name)
        return o
    end
    for file_name in ("x.ascii", "x.m")
        o = old_mep(file_name)
        save_neuro(o; file_name = f, overwrite = true)
        o2 = load_neuro(f)
        @test o2.data == mep2.data && labels(o2) == ["MEP"]
        @test o2.epoch_time == mep2.epoch_time && length(o2.time_pts) == 19 * 8129
        @test o2.markers.value == mep2.markers.value
        @test o2.markers.start ≈ mep2.markers.start
        @test o2.epochs.condition == mep2.epochs.condition
        @test all(==(file_name), o2.epochs.source)
        @test findall(o2.epochs.reject) == [4] && all(isempty, o2.epochs.coil_type)
        @test !any(
            haskey.(
                Ref(o2.header.recording),
                [:stimulation_sample, :markers_pos, :stimulation_intensity, :coil_type],
            ),
        )
        # some epochs
        @test load_neuro(f; ch = "MEP", ep = 2:3).data == mep2.data[:, :, 2:3]
    end
    # channels deleted in the old version: the peaks are those of the remaining pulses
    o = old_mep("x.ascii")
    NA._select_channels!(o, [2, 5])
    NA._migrate_mep!(o)
    @test o.data == mep2.data[:, :, [2, 5]]
    @test o.markers.start ≈ keep_epoch(mep2; ep = [2, 5]).markers.start
    # new objects are not changed
    o = deepcopy(mep2)
    NA._migrate_mep!(o)
    @test o.data == mep2.data && o.markers == mep2.markers
end

@info "Test: import_thymatron()"
eeg = import_thymatron(joinpath(testfiles_path, "thymatron/1.png"))
@test eeg.header.recording[:data_type] == "eeg"
@test eeg.header.recording[:file_type] == "Thymatron"
@test nchannels(eeg) >= 1 && signal_len(eeg) > 0

@info "Test: import_dat()"
d = import_dat(joinpath(testfiles_path, "eeg", "eeg-test-dat.dat"))
# columns from the file header: Trial, Resp, Type, Correct, Latency (ms); 320 trials (2 … 321)
@test names(d) == ["trial", "response", "type", "correct", "latency"]
@test nrow(d) == 320
@test d[1, :] == (trial = 2, response = 0, type = 4, correct = 1, latency = 1600)
@test d[4, [:trial, :response, :type, :latency]] ==
      (trial = 5, response = 2, type = 2, latency = 282)
@test d[end, :trial] == 321
@test_throws ArgumentError import_dat(joinpath(testfiles_path, "locs", "locs.ced"))

@info "Test: import_nwb()"
# minimal NWB file: acquisition/EEG (ElectricalSeries) data + timestamps, root datasets
# (more NWB tests: nwb.jl)
nwb = joinpath(tmp, "rec_eeg.nwb")
# (written with a 512 B userblock before the HDF5 signature)
NA.HDF5.h5open(nwb, "w"; userblock = 512) do f
    f["acquisition/EEG/data"] = [1.0 2.0 3.0 4.0; 5.0 6.0 7.0 8.0]
    f["acquisition/EEG/timestamps"] = [0.0, 0.01, 0.02, 0.03]
    NA._nwb_attrs!(f["acquisition/EEG"], "ElectricalSeries")
    f["session_start_time"] = "2020-01-01T10:00:00+02:00"
    f["file_create_date"] = ["2020-01-02T10:00:00+00:00"]
    f["identifier"] = "sub-01"
    return f["session_description"] = "test"
end
# userblock before the HDF5 signature: still detected by content
@test detect_format(nwb) === :nwb
n = import_nwb(nwb)
@test n.header.recording[:file_type] == "NWB"
@test sr(n) == 100 && labels(n) == ["ch_1", "ch_2"]
@test n.data[:, :, 1] == [1.0 2.0 3.0 4.0; 5.0 6.0 7.0 8.0]
@test n.header.subject[:id] == "sub-01"
# session start time, in UTC
@test (n.header.recording[:recording_date], n.header.recording[:recording_time]) ==
      ("2020-01-01", "08:00:00")
@test nrow(n.markers) == 0
@test_throws ArgumentError import_nwb(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))

@info "Test: electrode impedances"
# kΩ, NaN: unknown
imp_of(o) = o.header.recording[:impedance]
# EGI MFF: ICAL calibration of info1.xml
obj = import_egi(joinpath(testfiles_path, "eeg", "eeg-test-egi.mff"))
@test length(imp_of(obj)) == 129 && !any(isnan, imp_of(obj))
@test imp_of(obj)[[1, 2, 6, 129]] ≈
      [19.79130996769239, 21.61581720444222, 138.1330715462583, 15.94130787807577]
@test all(
    isnan,
    imp_of(import_egi(joinpath(testfiles_path, "eeg", "eeg-test-egi-evoked.mff"))),
)
# rejection of the electrodes with high impedance
b = channel_reject(obj; ch = ["E1", "E6", "VREF"], method = :imp)
@test b == [false, true, false]
@test channel_reject(obj; ch = ["E1", "E6", "VREF"], method = :imp, imp_t = 19) ==
      [true, true, false]

# CNT: one byte per channel
obj = import_cnt(joinpath(testfiles_path, "eeg", "eeg-test-cnt.cnt"))
@test imp_of(obj)[[1, 2, 3, 13, 34]] == [29, 3, 1, 0, 14]

# BrainVision: impedance table of BrainVision Recorder; ECG, HEOG, VEOG: bipolar (ECG+, ECG-)
f_imp = joinpath(testfiles_path, "eeg", "eeg-test-bv-impedance.vhdr")
obj = import_bv(f_imp)
@test imp_of(obj)[1:6] == [5, 2, 4, 1, 5, 0]
@test imp_of(obj)[65:67] == [36, 9, 5]
@test all(isnan, imp_of(import_bv(joinpath(testfiles_path, "eeg", "eeg-test-bv.vhdr"))))
l_imp = readlines(f_imp)
c_imp = ["Fp1", "Fp2", "ECG", "X"]
@test isequal(NA._bv_impedance(l_imp, c_imp), [5, 2, 36, NaN])
# entries that are not numbers, other units, no table
l_imp2 =
    replace.(l_imp, r"^Fp1: .*" => "Fp1:        ???", r"^ECG-: .*" => "ECG-: Out of Range!")
@test isequal(NA._bv_impedance(l_imp2, c_imp), [NaN, 2, NaN, NaN])
l_imp2 = replace.(l_imp, "Impedance [kOhm]" => "Impedance [Ohm]")
@test NA._bv_impedance(l_imp2, ["Fp1"]) ≈ [0.005]
l_imp2 = replace.(l_imp, "Impedance [kOhm]" => "Impedance [KOhm]")
@test NA._bv_impedance(l_imp2, ["Fp1"]) == [5]
@test all(isnan, NA._bv_impedance(l_imp[1:100], c_imp))

# GDF 2.20: copies of the file with impedances (Ω, Float32; first of 20 bytes per channel,
# after 256 + 236 × channels bytes); channel 1 is not a voltage
f_gdf = joinpath(testfiles_path, "eeg", "eeg-test-gdf_2.20.gdf")
@test all(isnan, imp_of(import_gdf(f_gdf)))
gdf_b = read(f_gdf)
gdf_n = Int64(reinterpret(UInt16, gdf_b[253:254])[1])
for (k, v) in ((1, 9000), (2, 5000), (3, 12500), (4, NaN))
    p0 = 256 + 236 * gdf_n + 20 * (k - 1)
    gdf_b[(p0 + 1):(p0 + 4)] = reinterpret(UInt8, [Float32(v)])
end
f_gdf2 = joinpath(tmp, "impedance.gdf")
write(f_gdf2, gdf_b)
@test isequal(imp_of(import_gdf(f_gdf2))[1:5], [NaN, 5, 12.5, NaN, NaN])
# versions before 2.19: 2^(byte / 8) Ω, 0 and 255: unknown
gdf_b[5:8] = codeunits("2.10")
p0 = 256 + 236 * gdf_n
gdf_b[(p0 + 1):(p0 + 4)] = [0x00, 0xff, 0x60, 0x68]
write(f_gdf2, gdf_b)
@test isequal(imp_of(import_gdf(f_gdf2))[1:4], [NaN, NaN, 4.096, 8.192])

# Curry: copy of the file with a list of impedances (Ω, the most recent measurement first,
# -1: not measured)
cur_n = 40
f_cur = joinpath(testfiles_path, "eeg", "eeg-test-curry8.cdt")
@test all(isnan, imp_of(import_curry(f_cur)))
cur_m = fill(-1, 10, cur_n)
cur_m[1, 1:3] = [5000, 12000, -1]
cur_m[2, 1:3] = [7000, 9000, 30000]
cur_l = [join(cur_m[k, :], "\t") for k = 1:10]
f_cur2 = joinpath(tmp, "impedance.cdt")
cp(f_cur, f_cur2; force = true)
for sep in ("\r\n", "\t")
    write(
        f_cur2 * ".dpa",
        read(f_cur * ".dpa", String) * "IMPEDANCE_VALUES START_LIST\r\n" *
        join(cur_l, sep) * "\r\nIMPEDANCE_VALUES END_LIST\r\n",
    )
    @test isequal(imp_of(import_curry(f_cur2)), [5; 12; 30; fill(NaN, cur_n - 3)])
end

# FieldTrip: impedances of a BrainVision header
@test isequal(
    NA._ft_impedance(
        Dict{String, Any}("impedances" => Dict{String, Any}("channels" => [5.0; NaN;;])),
        1:2,
    ),
    [5, NaN],
)
@test all(isnan, NA._ft_impedance(Dict{String, Any}(), 1:2))

@info "Test: import_recording()"
eeg = import_recording(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
@test eeg.data == import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf")).data
eeg = import_recording(joinpath(testfiles_path, "eeg", "eeg-test-bv.vhdr"))
@test eeg.header.recording[:file_type] == "BrainVision"
n = import_recording(
    joinpath(testfiles_path, "eeg", "eeg-test-npy.npy");
    sampling_rate = 256,
)
@test sr(n) == 256
@test_throws ArgumentError import_recording(
    joinpath(testfiles_path, "eeg", "eeg-test-npy.npy"),
)
@test import_recording(
    joinpath(testfiles_path, "eeg", "eeg-test-fieldtrip.mat");
    type = :eeg,
) isa NA.NEURO
@test import_recording(
    joinpath(testfiles_path, "events", "events-test-fieldtrip.mat");
    type = :events,
) isa DataFrame
# channel labels: cleaned by default, raw with clean_labels = false (also through import_recording)
edf_f = joinpath(testfiles_path, "eeg", "eeg-test-edf.edf")
@test labels(import_edf(edf_f))[1] == "Fp1"
@test labels(import_edf(edf_f; clean_labels = false))[1] == "EEG Fp1"
@test labels(import_recording(edf_f; clean_labels = false))[1] == "EEG Fp1"
gdf_raw = labels(
    import_gdf(
        joinpath(testfiles_path, "eeg", "eeg-test-gdf_1.25.gdf");
        clean_labels = false,
    ),
)
gdf_cln = labels(import_gdf(joinpath(testfiles_path, "eeg", "eeg-test-gdf_1.25.gdf")))
@test gdf_cln[findfirst(isequal("FP1"), gdf_raw)] == "Fp1"
@test labels(import_set(joinpath(testfiles_path, "eeg", "eeg-test-eeglab.set")))[(end - 2):end] ==
      ["EOG1", "EOG2", "ECG"]
@test labels(
    import_cnt(joinpath(testfiles_path, "eeg", "eeg-test-cnt.cnt"); clean_labels = false),
) ==
      labels(import_cnt(joinpath(testfiles_path, "eeg", "eeg-test-cnt.cnt")))
ft_meg =
    import_recording(joinpath(testfiles_path, "meg", "meg-test-fieldtrip.mat"); type = :meg)
@test "MEG 0113" in labels(ft_meg) && !isempty(ft_meg.locs)
@test "MEG0113" in labels(
    import_ft(
        joinpath(testfiles_path, "meg", "meg-test-fieldtrip.mat");
        type = :meg,
        clean_labels = false,
    ),
)
eeg = @test_logs (:warn, r"contents are :edf") match_mode = :any import_recording(
    joinpath(tmp, "edf.bdf");
    format = :edf,
)
@test eeg.header.recording[:file_type] == "EDF"
@test_throws ArgumentError import_recording(
    joinpath(testfiles_path, "eeg", "eeg-test-edf.edf");
    format = :xyz,
)
@test_throws ArgumentError import_recording(joinpath(tmp, "no_such_file.edf"))

@info "Test: import_locs()"
# EEGLAB polar convention (0° = nose, positive to the right) → NeuroAnalyzer (0° = right, 90° = nose):
# θ = 90° - θ_EEGLAB; x+ right, y+ nose, z+ up
l = import_locs(joinpath(testfiles_path, "locs", "locs.ced"))
@test nrow(l) == 19
# Fp1: theta -18, X 0.95 (nose), Y 0.309 (left), Z -0.0349
@test l[1, :label] == "Fp1"
@test l[1, :loc_theta] == 108.0
@test [l[1, :loc_x], l[1, :loc_y], l[1, :loc_z]] ≈ [-0.309, 0.95, -0.0349] rtol = 1e-2
locs2 = import_locs(joinpath(testfiles_path, "locs", "locs.locs"))
@test nrow(locs2) == 81
@test locs2[1, :label] == "Fp1" && locs2[1, :loc_theta] == 108.0
# spherical coordinates from the polar ones (radius 0.511 → elevation -2°): the same position as in .ced
@test locs2[1, :loc_theta_sph] == 108.0
@test locs2[1, :loc_phi_sph] ≈ 90 - 180 * 0.51111
@test [locs2[1, :loc_x], locs2[1, :loc_y], locs2[1, :loc_z]] ≈
      [l[1, :loc_x], l[1, :loc_y], l[1, :loc_z]] rtol = 1e-2
l = import_locs(joinpath(testfiles_path, "locs", "locs.tsv"))
# C3: x -0.5878, y 0, z 0.8090 (left)
@test l[1, :label] == "C3"
@test [l[1, :loc_x], l[1, :loc_y], l[1, :loc_z]] ≈ [-0.5878, 0.0, 0.809] rtol = 1e-3 atol =
    1e-6
@test l[1, :loc_theta] == 180.0
l = import_locs(joinpath(testfiles_path, "locs", "locs.csd"))
# Nose: theta 90 (front), phi -33.75, radius 1; Cartesian 0, 0.8315, -0.5556
@test nrow(l) == 465
@test l[1, :label] == "Nose"
@test (l[1, :loc_theta_sph], l[1, :loc_phi_sph], l[1, :loc_radius_sph]) ==
      (90.0, -33.75, 1.0)
@test [l[1, :loc_x], l[1, :loc_y], l[1, :loc_z]] ≈ [0.0, 0.8315, -0.5556] atol = 1e-3
l = import_locs(joinpath(testfiles_path, "locs", "locs.txt"))
@test nrow(l) == 67
@test l[1, :label] == "Fp1" && round(l[1, :loc_theta]) == 108.0
for (f, nr) in (
    ("locs.elc", 68),
    ("locs.sfp", 36),
    ("locs.geo", 80),
    ("locs.mat", 63),
    ("locs.dat", 120),
    ("locs.asc", 128),
)
    local lf
    lf = import_locs(joinpath(testfiles_path, "locs", f))
    @test lf isa DataFrame
    @test nrow(lf) == nr
    @test names(lf) == [
        "label",
        "loc_radius",
        "loc_theta",
        "loc_x",
        "loc_y",
        "loc_z",
        "loc_radius_sph",
        "loc_theta_sph",
        "loc_phi_sph",
    ]
    # polar and Cartesian coordinates agree
    @test lf.loc_radius .* cosd.(lf.loc_theta) ≈
          lf.loc_x .* lf.loc_radius ./ max.(hypot.(lf.loc_x, lf.loc_y), eps()) atol = 1e-3
end
# the left frontal electrodes lie in the left frontal quadrant
l = import_locs(joinpath(testfiles_path, "locs", "locs.geo"))
@test l[1, :label] == "Fp1" && l[1, :loc_x] < 0 && l[1, :loc_y] > 0
# a line that is not a position: clear error
mktempdir() do dir
    local f, txt
    f = joinpath(dir, "locs.geo")
    txt = read(joinpath(testfiles_path, "locs", "locs.geo"), String)
    write(f, replace(txt, r"\{\"Fp1\"\}" => ""; count = 1))
    @test_throws ArgumentError import_locs(f)
end
l = import_locs(joinpath(testfiles_path, "locs", "locs.sfp"))
@test l[1, :label] == "FidNz"
# coordinates as in the file
@test Vector(l[1, [:loc_x, :loc_y, :loc_z]]) == [0, 9.071585155, -2.359754454]
@test l.loc_x[2:3] == [-6.711765, 6.711765]
# BESA .elp: spherical (theta from the vertex, signed by hemisphere; phi from the right)
l = import_locs(joinpath(testfiles_path, "locs", "locs.elp"))
@test l.label == ["Fpz", "Fp2"] && l.loc_theta == [90.0, 72.0]
@test [l[2, :loc_x], l[2, :loc_y], l[2, :loc_z]] ≈
      [sind(92) * cosd(72), sind(92) * sind(72), cosd(92)]
write(joinpath(tmp, "std.elp"), "EEG T7 -90 0\nEEG Cz 0 0\nOz 90 -90\n")
l = import_locs(joinpath(tmp, "std.elp"))
@test l.label == ["T7", "Cz", "Oz"] && [l.loc_x[1], l.loc_z[2], l.loc_y[3]] ≈ [-1, 1, -1]
write(joinpath(tmp, "kit.elp"), "%N\tName\n3\t2\n")
@test_throws ArgumentError import_locs(joinpath(tmp, "kit.elp"))
# EGI coordinates.xml (HydroCel GSN 256): 256 electrodes and the vertex reference (cm), the
# fiducials are not channels
f_exml = joinpath(testfiles_path, "locs", "locs.xml")
l = import_locs(f_exml)
@test l.label == [["E$i" for i = 1:256]; "VREF"]
@test collect(l[1, [:loc_x, :loc_y, :loc_z]]) == [6.962, 5.382, -2.191]
@test collect(l[257, [:loc_x, :loc_y, :loc_z]]) == [0.0, 0.0, 9.683]
@test l.loc_radius_sph[1] ≈ hypot(6.962, 5.382, 2.191) atol = 1e-3
# the same labels and positions as those imported with the recording
@test import_locs(
    joinpath(testfiles_path, "eeg", "eeg-test-egi.mff", "coordinates.xml"),
) ==
      import_egi(joinpath(testfiles_path, "eeg", "eeg-test-egi.mff")).locs
# edited copies: named sensor 1, sensor 2 without x
x_exml = read(f_exml, String)
write(
    joinpath(tmp, "c1.xml"),
    replace(
        replace(x_exml, "<name></name>" => "<name>Fz</name>"; count = 1),
        "<x>6.484</x>" => "<x></x>";
        count = 1,
    ),
)
l1 = import_locs(joinpath(tmp, "c1.xml"))
@test l1.label == ["Fz"; l.label[3:end]] && l1.loc_x == l.loc_x[[1; 3:257]]
# invalid files: another root element, no electrodes, repeated labels, truncated
write(
    joinpath(tmp, "c2.xml"),
    replace(x_exml, "<coordinates " => "<layout ", "</coordinates>" => "</layout>"),
)
write(
    joinpath(tmp, "c3.xml"),
    replace(
        x_exml,
        "<type>0</type>" => "<type>2</type>",
        "<type>1</type>" => "<type>2</type>",
    ),
)
write(joinpath(tmp, "c4.xml"), replace(x_exml, "<name></name>" => "<name>A</name>"))
write(joinpath(tmp, "c5.xml"), first(x_exml, 500))
for i = 2:5
    @test_throws ArgumentError import_locs(joinpath(tmp, "c$i.xml"))
end
@test_throws ArgumentError import_locs(joinpath(tmp, "no_such_file.xml"))
@test_throws ArgumentError NA._import_locs_egi(
    joinpath(testfiles_path, "locs", "locs.ced"),
)
# generic importer: by extension
@test_throws ArgumentError import_locs(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
@test_throws ArgumentError NA._import_locs_ced(
    joinpath(testfiles_path, "locs", "locs.locs"),
)

@info "Test: load_locs()"
eeg = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
eeg = load_locs(
    eeg;
    file_name = joinpath(testfiles_path, "locs", "standard-10-20-cap19-elmiko.ced"),
)
# every locatable channel of the recording (EEG, EOG, reference, …) gets a row
@test all(in(labels(eeg)), eeg.locs[!, :label])
@test all(in(eeg.locs[!, :label]), get_channel(eeg; type = "eeg"))
eeg_tmp = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
load_locs!(
    eeg_tmp;
    file_name = joinpath(testfiles_path, "locs", "standard-10-20-cap19-elmiko.ced"),
)
@test eeg_tmp.locs == eeg.locs
# default positions of A1/A2/EOG are scaled to the file (.ced: EEGLAB polar radius, 0.5 =
# equator): after normalization the equator electrodes stay at the head circle
u = NA._locs_unit(eeg.locs)
@test u[findfirst(==("T3"), u[!, :label]), :loc_radius] > 0.95
@test eeg.locs[findfirst(==("A1"), eeg.locs[!, :label]), :loc_radius] ≈ 0.511
# EGI: simple binary recording (no locations in the file) with the coordinates of its net; the
# vertex reference is the last channel (E257)
e_egil = import_egi(joinpath(testfiles_path, "eeg", "eeg-test-egi.raw"))
load_locs!(e_egil; file_name = joinpath(testfiles_path, "locs", "locs.xml"))
@test e_egil.locs.label == labels(e_egil) && locs_coord(e_egil).unit == "cm"
@test e_egil.locs.loc_z[257] == 9.683
# a recording with the reference named VREF (another net: the matching sensors only)
e_egil = import_egi(joinpath(testfiles_path, "eeg", "eeg-test-egi.mff"))
load_locs!(e_egil; file_name = joinpath(testfiles_path, "locs", "locs.xml"))
@test nrow(e_egil.locs) == 129 && e_egil.locs[129, :label] == "VREF" &&
      e_egil.locs.loc_z[129] == 9.683

@info "Test: export_locs()"
@test_throws ArgumentError export_locs(eeg; file_name = joinpath(tmp, "locs_out.sfp"))
for ext in ("ced", "locs", "tsv", "csv")
    local f
    f = joinpath(tmp, "locs_out.$ext")
    export_locs(eeg; file_name = f)
    @test isfile(f)
    @test_throws ArgumentError export_locs(eeg; file_name = f)
    export_locs(eeg; file_name = f, overwrite = true)
end
# round trips: the coordinates are kept
l = import_locs(joinpath(tmp, "locs_out.ced"))
@test l[!, :label] == eeg.locs[!, :label]
# the same directions (the importer normalizes the radius)
unitrows(m) = m ./ sqrt.(sum(abs2, m; dims = 2))
@test unitrows(Matrix(l[!, [:loc_x, :loc_y, :loc_z]])) ≈
      unitrows(Matrix(eeg.locs[!, [:loc_x, :loc_y, :loc_z]])) atol = 1e-2
@test mod.(l[!, :loc_theta], 360) ≈ mod.(eeg.locs[!, :loc_theta], 360) atol = 1e-2
l = import_locs(joinpath(tmp, "locs_out.locs"))
@test mod.(l[!, :loc_theta], 360) ≈ mod.(eeg.locs[!, :loc_theta], 360) atol = 1e-2
l = import_locs(joinpath(tmp, "locs_out.tsv"))
@test unitrows(Matrix(l[!, [:loc_x, :loc_y, :loc_z]])) ≈
      unitrows(Matrix(eeg.locs[!, [:loc_x, :loc_y, :loc_z]])) atol = 1e-2
l = import_locs(joinpath(tmp, "locs_out.csv"))
@test l == eeg.locs
@test_throws ArgumentError import_locs(joinpath(tmp, "no_such_file.csv"))

@info "Test: save_neuro() / load_neuro()"
f = joinpath(tmp, "test.hdf")
save_neuro(eeg; file_name = f)
@test isfile(f)
@test_throws ArgumentError save_neuro(eeg; file_name = f)
eeg.header.notes = "Task: test\nnotes"
save_neuro(eeg; file_name = f, overwrite = true)
new = load_neuro(f)
@test new.header.notes == "Task: test\nnotes"
@test load_neuro(f; ep = :all).data == new.data
@test_throws ArgumentError load_neuro(f; ep = :first)
eeg.header.notes = ""
@test new.data == eeg.data
# (isequal: unknown impedances are NaN)
@test isequal(new.header.recording, eeg.header.recording)
@test new.locs == eeg.locs
@test new.markers == eeg.markers
@test new.time_pts == eeg.time_pts
@test_throws ArgumentError load_neuro(joinpath(tmp, "no_such_file.hdf"))
# HDF5 layout
@test NA.HDF5.h5open(f, "r") do h
    a = NA.HDF5.attributes(h)
    read(a["format"]) == "NeuroAnalyzer NEURO" && read(a["format_version"]) == 1 &&
        size(h["data"]) == size(eeg.data) && haskey(h, "header/recording/label")
end
@test !haskey(new.header.recording, :file_size_mb)
@test typeof(new.header.recording) == typeof(eeg.header.recording)
@test all(typeof(new.header.recording[k]) == typeof(v) for (k, v) in eeg.header.recording)
@test eltype.(eachcol(new.markers)) == eltype.(eachcol(eeg.markers))
save_neuro(eeg; file_name = f, overwrite = true, compress = 0)
@test load_neuro(f).data == eeg.data
@test_throws ArgumentError save_neuro(eeg; file_name = f, overwrite = true, compress = 10)
# chunks compressed in parallel: read by HDF5 as the dataset written by HDF5
for (h5c_n, h5c_l) in (((3, 2^17 + 5, 1), 1), ((2, 100, 40), 6), ((1, 1, 1), 9))
    local h5c_x, h5c_f
    h5c_x = randn(NA.Random.Xoshiro(1), h5c_n)
    h5c_x[1] = NaN
    h5c_f = tempname() * ".hdf"
    NA.HDF5.h5open(h5c_f, "w") do h
        for h5c_k in ("a", "b")
            ds = NA.HDF5.create_dataset(h, h5c_k, Float64, h5c_n;
                chunk = (1, min(h5c_n[2], 2^17), 1), shuffle = true, deflate = h5c_l)
            h5c_k == "a" ? write(ds, h5c_x) : NA._h5_write_chunks(ds, h5c_x, h5c_l)
        end
    end
    NA.HDF5.h5open(h5c_f, "r") do h
        @test isequal(read(h["a"]), h5c_x) && isequal(read(h["b"]), h5c_x)
    end
    rm(h5c_f)
end
# partial reading: channels and epochs
e10 = epoch(eeg; ep_len = 10)
save_neuro(e10; file_name = f, overwrite = true)
p = load_neuro(f; ch = ["Fp1", "Cz", "O2"], ep = [2, 4])
r = keep_epoch(keep_channel(e10; ch = ["Fp1", "Cz", "O2"]); ep = [2, 4])
@test p.data == r.data
@test labels(p) == labels(r)
@test p.markers == r.markers
@test p.epochs == r.epochs
@test p.time_pts == r.time_pts
@test startswith(p.history[end], "load_neuro(")
@test size(load_neuro(f; ep = 3).data) == (nchannels(e10), epoch_len(e10), 1)
@test_throws ArgumentError load_neuro(f; ep = 1000)
@test_throws ArgumentError load_neuro(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
# file shipped with the test data: NEURO object saved in the current HDF5 layout
e_hdf = load_neuro(joinpath(testfiles_path, "eeg", "eeg.hdf"))
@test nchannels(e_hdf) == 24
@test sr(e_hdf) == 256
@test NA._neuro_format_version(joinpath(testfiles_path, "eeg", "eeg.hdf")) == 1
# root layout of files saved with JLD2 by NeuroAnalyzer before v0.26.12 → clear error
f_jld2 = joinpath(tmp, "legacy_jld2.hdf")
NA.HDF5.h5open(f_jld2, "w") do h
    NA.HDF5.create_group(h, "_types")
    return h["single_stored_object"] = zeros(UInt8, 1)
end
@test_throws "not supported" load_neuro(f_jld2)

@info "Test: export_csv()"
f = joinpath(tmp, "eeg.csv")
export_csv(eeg; file_name = f, header = true, epoch_time = true, locs = true)
@test isfile(f)
@test isfile(joinpath(tmp, "eeg_header.txt"))
@test isfile(joinpath(tmp, "eeg_locs.csv"))
@test_throws ArgumentError export_csv(eeg; file_name = f)
# round trip: time × channels, with channel names
eeg_csv = import_csv(f)
@test labels(eeg_csv) == labels(eeg)
@test sr(eeg_csv) == sr(eeg)
@test eeg_csv.data ≈ eeg.data

@info "Test: export_markers()"
eeg = import_bdf(joinpath(testfiles_path, "eeg", "eeg-test-bdfplus.bdf"))
f = joinpath(tmp, "markers.csv")
export_markers(eeg; file_name = f)
@test isfile(f)
@test_throws ArgumentError export_markers(eeg; file_name = f)
m = NA.CSV.read(f, DataFrame; stringtype = String)
@test m[!, :start] == eeg.markers[!, :start]
@test m[!, :value] == eeg.markers[!, :value]

@info "Test: export_history()"
src = joinpath(testfiles_path, "eeg", "eeg-test-edf.edf")
e = import_edf(src)
filter!(e; ch = "eeg", fprototype = :butterworth, ftype = :hp, cutoff = 1, order = 4,
    report = false)
reference_avg!(e)
edit!(e, :channels; ch = "Fp1", name = "FP1")
keep_channel!(e; ch = r"^(FP1|F|C)")
edit!(e, :header; note = "test")
epoch!(e; ep_len = 2, reject = 1e6)
average_epochs!(e)
# one entry per call, nested calls are not recorded
@test length(e.history) == 7
@test startswith(e.history[1], "filter(obj; ch=\"eeg\", fprototype=:butterworth")
@test occursin(" # ", e.history[1])
@test e.history[3] == "edit(obj, :channels; ch=\"Fp1\", name=\"FP1\")"
@test startswith(e.history[4], "keep_channel(obj; ch=[\"FP1\", \"Fp2\"")
f = joinpath(tmp, "history.jl")
@test isnothing(export_history(e; file_name = f, source = src))
@test_throws ArgumentError export_history(e; file_name = f, source = src)
@test_throws ArgumentError export_history(e; file_name = joinpath(tmp, "h.txt"))
s = read(f, String)
@test occursin("obj = import_recording(\"$(escape_string(src))\")", s)
@test occursin("\nfilter!(obj; ch=\"eeg\"", s)
e2 = include(f)
@test e2.data == e.data
@test labels(e2) == labels(e)
@test e2.history == e.history
# entries that cannot be repeated are comments
add_signal!(e; ch = "FP1", s = zeros(epoch_len(e)))
push!(e.history, "pop_eegfiltnew(EEG, 1, 40)")
export_history(e; file_name = f, source = src, overwrite = true)
s = read(f, String)
@test occursin("# (not repeatable: values not stored in the history) add_signal(", s)
@test occursin("# (not repeatable: not a NeuroAnalyzer call of obj) pop_eegfiltnew", s)
@test NA._hist_val(e, :ch, 1) == "\"FP1\""
@test NA._hist_val(e, :x, zeros(1000)) == "<not stored: Array>"
@test NA._hist_val(e, :x, zeros(300)) == "<not stored: Array>"
@test NA._hist_val(e, :order, fill("a", 300)) == repr(fill("a", 300))

@info "Test: export_fiff()"
# MEG (+ EEG, EOG, stim) round trip: data, geometry, SSP, markers
meg = import_fiff(joinpath(testfiles_path, "meg", "test_raw.fif"))
f = joinpath(tmp, "meg_raw.fif")
@test export_fiff(meg; file_name = f) == [f]
@test_throws ArgumentError export_fiff(meg; file_name = f)
@test_throws ArgumentError export_fiff(meg; file_name = joinpath(tmp, "meg.edf"))
@test_throws ArgumentError export_fiff(meg; file_name = f, overwrite = true, split_size = 3)
@test_throws ArgumentError export_fiff(
    meg;
    file_name = f,
    overwrite = true,
    locs_unit = :km,
)
@test_throws ArgumentError export_fiff(
    epoch(meg; ep_len = 2);
    file_name = f,
    type = :raw,
    overwrite = true,
)
meg2 = import_fiff(f)
r1, r2 = meg.header.recording, meg2.header.recording
@test meg2.data ≈ meg.data rtol = 1e-6
@test labels(meg2) == labels(meg)
for k in (
    :channel_type, :unit, :coil_type, :coil_id, :bad_channel, :magnetometers, :gradiometers,
    :ssp_labels, :ssp_channels, :sampling_rate, :recording_date, :recording_time,
    :lowpass, :highpass,
)
    @test r2[k] == r1[k]
end
@test r2[:coil_loc] ≈ r1[:coil_loc] atol = 1e-6
@test r2[:dev_head_t] ≈ r1[:dev_head_t] atol = 1e-6
@test r2[:ssp_data] ≈ r1[:ssp_data] atol = 1e-6
@test r2[:first_time] ≈ r1[:first_time]
@test meg2.markers[!, :value] == meg.markers[!, :value]
@test meg2.markers[!, :start] ≈ meg.markers[!, :start] atol = 1e-5
# split files
f = joinpath(tmp, "split_raw.fif")
fs = export_fiff(meg; file_name = f, split_size = 0.008)
@test fs == [f, joinpath(tmp, "split_raw-1.fif"), joinpath(tmp, "split_raw-2.fif")]
@test all(x -> filesize(x) <= 0.008 * 1024^3, fs)
@test import_fiff(f).data ≈ meg.data rtol = 1e-6
# EEG round trip: locations from OBJ.locs (unit sphere → meters), bad channels, long labels
eeg_tmp = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
load_locs!(
    eeg_tmp;
    file_name = joinpath(testfiles_path, "locs", "standard-10-20-cap19-elmiko.ced"),
)
eeg_tmp.header.recording[:bad_channel][3] = true
eeg_tmp.header.recording[:label][1] = "Fp1_very_long_channel_label"
f = joinpath(tmp, "eeg_raw.fif")
export_fiff(eeg_tmp; file_name = f)
eeg2 = import_fiff(f; clean_labels = false)
@test datatype(eeg2) == "eeg"
@test labels(eeg2) == labels(eeg_tmp)
@test eeg2.data ≈ eeg_tmp.data rtol = 1e-6
@test eeg2.header.recording[:unit] == eeg_tmp.header.recording[:unit]
@test eeg2.header.recording[:bad_channel] == eeg_tmp.header.recording[:bad_channel]
@test nrow(eeg2.locs) == nrow(eeg_tmp.locs)
# head radius of 95 mm
@test 0.07 < maximum(eeg2.locs[!, :loc_radius_sph]) < 0.12
# marker channels ↔ channels of MNE annotations (also long labels); marker types and values are
# restored from the annotation extras (the description of a BAD marker is BAD_<value>)
eeg_m = add_marker(eeg_tmp; type = "BAD", start = 1.0, len = 1.0, value = "x",
    ch = ["Fp1_very_long_channel_label", "F3"])
add_marker!(eeg_m; type = "stim", start = 2.0, value = "s1")
eeg_m.markers[!, :rt] = [missing, 0.25]
export_fiff(eeg_m; file_name = f, overwrite = true)
eeg2 = import_fiff(f; clean_labels = false)
@test eeg2.markers[!, :channel] == eeg_m.markers[!, :channel]
@test eeg2.markers[!, :type] == ["BAD", "stim"]
@test eeg2.markers[!, :value] == ["x", "s1"]
@test isequal(eeg2.markers[!, :rt], [missing, 0.25])
# EEG-only FIFF (positions centered on the head sphere by import_fiff()): re-exported in the
# head frame, the positions of the file are kept
@test haskey(eeg2.header.recording, :locs_origin)
f3 = joinpath(tmp, "eeg3_raw.fif")
export_fiff(eeg2; file_name = f3)
mi2 = NA.load_fiff(f; read_data = false)[1][:meas_info]
mi3 = NA.load_fiff(f3; read_data = false)[1][:meas_info]
# (EEG channels, FIFF kind 2: positions of other channels, e.g. EOG, are not imported)
i_eeg = findall(ch -> ch.kind == 2 && !all(iszero, ch.loc[1:3]), mi2[:ch_info])
@test length(i_eeg) >= 19
@test all(i -> mi3[:ch_info][i].loc[1:3] ≈ mi2[:ch_info][i].loc[1:3], i_eeg)
# channels without a position stay at (0, 0, 0)
@test all(
    i -> all(iszero, mi3[:ch_info][i].loc[1:3]),
    setdiff(eachindex(mi3[:ch_info]), i_eeg),
)
@test NA._fiff_an_desc("BAD", "x") == "BAD_x"
@test NA._fiff_an_desc("BAD", "BAD_ACQ") == "BAD_ACQ"
@test NA._fiff_an_desc("boundary", "DELETED") == "BAD boundary"
@test NA._fiff_an_desc("stim", "") == "stim"
# helpers
@test NA._fiff_short_names(["A"^20, "A"^20 * "x", "B"]) ==
      ["A"^15, "A"^13 * "-1", "B"]
@test NA._fiff_meas_date("31.08.22", "12.32.53") ==
      round(
    Int64,
    NA.datetime2unix(NA.DateTime(2022, 8, 31, 12, 32, 53)),
)
@test NA._fiff_meas_date("3-12-2002", "19:1:10") ==
      round(
    Int64,
    NA.datetime2unix(NA.DateTime(2002, 12, 3, 19, 1, 10)),
)
@test isnothing(NA._fiff_meas_date("", ""))

# reference of the EEG channels: re-referenced signals
let f = joinpath(tmp, "ref_raw.fif"), o = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
    export_fiff(reference_avg(o); file_name = f)
    @test import_fiff(f).header.recording[:reference] == "custom"
    p = Dict{Symbol, Any}(:kind => Int32[10], :active => Int32[1])
    @test NA._fiff_reference([p], nothing) == "average"
    p[:active] = Int32[0]
    @test NA._fiff_reference([p], nothing) == ""
end

@info "Test: export_bv()"
e_bv = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edfplus.edf"))
NA.filter!(
    e_bv;
    ch = "all",
    fprototype = :butterworth,
    ftype = :hp,
    cutoff = 0.5,
    order = 4,
)
add_marker!(
    e_bv;
    type = "response",
    start = 1.0,
    len = 0.5,
    value = "a, b",
    ch = labels(e_bv)[3],
)
add_marker!(e_bv; type = "BAD", start = 2.0, len = 1.0, value = "noise")
edit!(e_bv, :channels; ch = labels(e_bv)[2], name = "x,y")
e_bv.header.recording[:notch][1] = [50.0, 60.0]
f = joinpath(tmp, "bv_test.vhdr")
fs_bv = export_bv(e_bv; file_name = f)
@test fs_bv == [f, joinpath(tmp, "bv_test.eeg"), joinpath(tmp, "bv_test.vmrk")] &&
      all(isfile, fs_bv)
@test filesize(fs_bv[2]) == 4 * nchannels(e_bv) * signal_len(e_bv)
b = import_bv(f)
@test labels(b) == labels(e_bv) && sr(b) == sr(e_bv)
@test b.data ≈ e_bv.data rtol = 1e-6
@test b.header.recording[:unit] == e_bv.header.recording[:unit]
# filters (channel table of the [Comment] section)
@test b.header.recording[:highpass] ≈ e_bv.header.recording[:highpass]
@test b.header.recording[:lowpass] ≈ e_bv.header.recording[:lowpass]
@test b.header.recording[:notch] == e_bv.header.recording[:notch]
# every row of the channel table has a unit (readers such as MNE-Python split rows at spaces;
# the test file has channels without a unit)
rows = Base.filter(l -> occursin(r"^\d+\s", l), readlines(f))
@test length(rows) == nchannels(e_bv) && length(unique(length.(split.(rows)))) == 1
# markers
mb = sort(b.markers, :start)
me = sort(e_bv.markers, :start)
@test nrow(mb) == nrow(me) && mb.type == me.type && mb.value == me.value
# (rounded to samples)
@test all(abs.(mb.start .- me.start) .<= 0.5 / sr(e_bv) + 1e-9)
@test all(abs.(mb.length .- me.length) .<= 0.5 / sr(e_bv) + 1e-9)
@test mb.channel == me.channel
# epochs: written one after another as segments, read back as epochs
e_ep = epoch(e_bv; ep_len = 2)
e_ep.epochs.condition .= ["c, $(isodd(i) ? 1 : 2)" for i = 1:nepochs(e_ep)]
e_ep.epoch_time .-= 0.5
f2 = joinpath(tmp, "bv_test_ep.vhdr")
export_bv(e_ep; file_name = f2)
b2 = import_bv(f2)
@test size(b2.data) == size(e_ep.data) && datatype(b2) == "eeg"
@test vec(b2.data) ≈ vec(e_ep.data) rtol = 1e-6
@test b2.epoch_time ≈ e_ep.epoch_time
@test b2.epochs.condition == e_ep.epochs.condition
@test b2.markers.value == sort(e_ep.markers, :start).value
@test count(startswith("Mk"), readlines(joinpath(tmp, "bv_test_ep.vmrk"))) ==
      2 * nepochs(e_ep) + nrow(e_ep.markers)
# an average
export_bv(keep_epoch(average_epochs(e_ep); ep = 1); file_name = f2, overwrite = true)
b2 = import_bv(f2)
@test datatype(b2) == "avg" && nepochs(b2) == 1
@test b2.epoch_time ≈ e_ep.epoch_time
@test b2.epochs.condition == ["c, 1;c, 2"]
@test occursin("SegmentDataPoints=$(epoch_len(e_ep))", read(f2, String))
# errors
@test_throws ArgumentError export_bv(e_bv; file_name = f)
@test length(export_bv(e_bv; file_name = f, overwrite = true)) == 3
@test_throws ArgumentError export_bv(e_bv; file_name = joinpath(tmp, "bv.eeg"))
@test_throws ArgumentError export_bv(
    import_snirf(joinpath(testfiles_path, "nirs", "fnirs-test-snirf.snirf"));
    file_name = joinpath(tmp, "n.vhdr"))
# filter table: columns found by position, time constants, other columns, µ before the columns
vh = [
    "#     Name      Phys. Chn.    Resolution / Unit   Low Cutoff [s]   High Cutoff [Hz]   Notch [Hz]    Series Res. [kOhm]",
    "1     Fp1       1                0.1 µV             10               1000               50            0",
    "2     Fp2       2                0.1 µV             DC               Off                Off           0",
    ""]
ft = NA._bv_filter_table(vh, 2)
@test NA._prefilter_freqs(ft[1], 5000) == (1000.0, 1 / (2π * 10))
@test NA._prefilter_notch(ft[1], 5000) == [50.0]
@test ft[2] == ""
@test isnothing(NA._bv_filter_table(["[Comment]"], 2))

@info "Test: export_edf(), export_bdf()"
e_ed = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edfplus.edf"))
NA.filter!(
    e_ed;
    ch = "all",
    fprototype = :butterworth,
    ftype = :hp,
    cutoff = 0.5,
    order = 4,
)
e_ed.header.recording[:notch][2] = [50.0]
add_marker!(e_ed; type = "BAD", start = 2.0, len = 1.0, value = "noise")
e_ed.data[5, :, :] .= 3.0   # constant channel
n_ed = signal_len(e_ed)
for (ext, exp_f, imp_f, steps) in ((".edf", export_edf, import_edf, 65535),
    (".bdf", export_bdf, import_bdf, 16777215))
    local f, b, err, mb, me, rng
    f = joinpath(tmp, "edf_test" * ext)
    exp_f(e_ed; file_name = f)
    b = imp_f(f)
    @test labels(b) == labels(e_ed) && sr(b) == sr(e_ed) && signal_len(b) == n_ed
    # quantization: at most half a step of the range of each channel
    rng = [
        max(maximum(e_ed.data[i, :, :]) - minimum(e_ed.data[i, :, :]), 2) for
        i = 1:nchannels(e_ed)
    ]
    err = vec(maximum(abs.(b.data .- e_ed.data); dims = (2, 3)))
    @test all(err .<= 0.5 .* rng ./ steps .* 1.001 .+ 1e-12)
    @test all(abs.(b.data[5, :, 1] .- 3.0) .< 1e-3)
    @test b.header.recording[:unit] == e_ed.header.recording[:unit]
    @test b.header.recording[:highpass] ≈ e_ed.header.recording[:highpass]
    @test b.header.recording[:lowpass] ≈ e_ed.header.recording[:lowpass]
    @test b.header.recording[:notch] == e_ed.header.recording[:notch]
    @test (b.header.recording[:recording_date], b.header.recording[:recording_time]) ==
          (e_ed.header.recording[:recording_date], e_ed.header.recording[:recording_time])
    # markers: values (BAD markers: BAD_ prefix), starts, lengths; types annotation and BAD
    mb = sort(b.markers, :start)
    me = sort(e_ed.markers, :start)
    @test nrow(mb) == nrow(me)
    @test mb.value == [t == "BAD" ? "BAD_" * v : v for (t, v) in zip(me.type, me.value)]
    @test mb.start ≈ me.start && mb.length ≈ me.length
    @test mb.type[mb.value .== "BAD_noise"] == ["BAD"]
end
# plain EDF: no annotations; the last record is padded
e_p = trim(e_ed; seg = (0, 10.003), keep = true)
f = joinpath(tmp, "edf_plain.edf")
export_edf(e_p; file_name = f, plus = false)
b = import_edf(f)
@test nrow(b.markers) == 0 && signal_len(b) == cld(signal_len(e_p), sr(e_p)) * sr(e_p)
@test b.data[1, 1:signal_len(e_p), 1] ≈ e_p.data[1, :, 1] rtol = 1e-3
# (padded samples: 0 within one quantization step)
@test maximum(abs.(b.data[1, (signal_len(e_p) + 1):end, 1])) <=
      (maximum(e_p.data[1, :, 1]) - minimum(e_p.data[1, :, 1])) / 65535
# epochs: written one after another, boundary annotations
e_ep = epoch(e_p; ep_len = 2)
f = joinpath(tmp, "edf_ep.edf")
export_edf(e_ep; file_name = f, record_duration = 0.5)
b = import_edf(f)
@test count(==("boundary"), b.markers.type) == nepochs(e_ep)
@test signal_len(b) == epoch_len(e_ep) * nepochs(e_ep)
# numbers of the header: at most 8 characters, rounded outwards
@test NA._edf_num(-123.4567891; down = true) == "-123.457"
@test NA._edf_num(123.4567891; down = false) == "123.4568"
@test NA._edf_num(1.14) == "1.14"
@test_throws ArgumentError NA._edf_num(1e12)
# errors
@test_throws ArgumentError export_edf(e_ed; file_name = joinpath(tmp, "edf_test.edf"))
@test_throws ArgumentError export_edf(e_ed; file_name = joinpath(tmp, "x.bdf"))
@test_throws ArgumentError export_edf(
    e_ed;
    file_name = joinpath(tmp, "x.edf"),
    record_duration = 0.003,
)
@test_throws ArgumentError export_bdf(
    import_snirf(joinpath(testfiles_path, "nirs", "fnirs-test-snirf.snirf"));
    file_name = joinpath(tmp, "n.bdf"))

@info "Test: export_fiff(): averages and epochs"
let f_av = joinpath(tmp, "t-ave.fif"), f_ep = joinpath(tmp, "t-epo.fif")
    m = keep_channel(meg; ch = labels(meg)[[1:6; 307:310]])
    e = epoch(m; marker_value = ["1", "2"], offset = 0.1, ep_len = 0.4)
    n = nepochs(e)
    e.epochs[!, :rt] = [k == 1 ? missing : 0.1 * k for k = 1:n]
    add_marker!(e; type = "BAD", start = 0.5, len = 0.05, value = "x", ch = [labels(e)[1]])
    e.epochs.reject[2] = true

    # averages: conditions, number of averaged epochs, epoch time, standard error
    erfs = [average_epochs(e; condition = c, bl = (-0.1, 0)) for c in ["1", "2"]]
    naves = [o.header.recording[:nave] for o in erfs]
    @test naves == [nepochs(o) - 1 for o in erfs] && sum(naves) == n - 1
    @test export_fiff(erfs; file_name = f_av, se = true) == [f_av]
    @test_throws ArgumentError export_fiff(erfs; file_name = f_av)
    for (k, c) in enumerate(["1", "2"])
        a = import_fiff(f_av; category = c)
        @test datatype(a) == "avg" && a.header.recording[:nave] == naves[k]
        @test labels(a) == labels(erfs[k]) && a.epochs.condition == [c]
        @test isapprox(a.data[:, :, 1], erfs[k].data[:, :, 1]; rtol = 1e-6)
        @test maximum(abs.(a.epoch_time .- erfs[k].epoch_time)) < 1 / sr(a)
    end
    ev = load_fiff(f_av)[1][:evoked]
    @test [x[:kind] for x in ev] == ["average", "std_err", "average", "std_err"]
    # (grad: T/m)
    @test ev[2][:data][1, 5] ≈
          NA.std(erfs[1].data[1, 5, 2:end]) / sqrt(naves[1]) * 1e-13 rtol = 1e-6
    # one object: the average is the default; a channel bad in any object is bad
    @test export_fiff(erfs[1]; file_name = f_av, overwrite = true) == [f_av]
    @test size(import_fiff(f_av).data, 3) == 1
    erfs[2].header.recording[:bad_channel][3] = true
    export_fiff(erfs; file_name = f_av, overwrite = true)
    @test findall(import_fiff(f_av).header.recording[:bad_channel]) == [3]
    # a single average (without its epochs) keeps the number of averaged epochs
    a = import_fiff(f_av; category = "2")
    export_fiff(a; file_name = f_av, overwrite = true)
    @test import_fiff(f_av).header.recording[:nave] == naves[2]

    # epochs: rejected epochs are skipped; conditions, metadata, markers are restored
    @test export_fiff(e; file_name = f_ep) == [f_ep]
    k = keep_epoch(e; ep = setdiff(1:n, 2))
    i = import_fiff(f_ep)
    @test isapprox(i.data, k.data; rtol = 1e-6)
    @test maximum(abs.(i.epoch_time .- k.epoch_time)) < 1 / sr(i)
    @test names(i.epochs) == names(k.epochs)
    for c in (:condition, :source, :reject, :rt)
        @test isequal(i.epochs[!, c], k.epochs[!, c])
    end
    # (from the start of the acquisition)
    @test i.epochs.onset ≈ k.epochs.onset .+ meg.header.recording[:first_time]
    mk = sort(k.markers, :start)
    @test i.markers.type == mk.type && i.markers.value == mk.value
    @test i.markers.channel == mk.channel
    @test isapprox(i.markers.start, mk.start; atol = 1e-4)
    # events: samples of the trigger in the recording (MNE find_events(): 2177, …), codes
    x = load_fiff(f_ep)[1][:epochs]
    i1 = findfirst(in(("1", "2")), meg.markers.value)
    first_samp = round(Int64, meg.header.recording[:first_time] * sr(meg))
    @test x[:events][1, 1] == round(Int64, meg.markers.start[i1] * sr(meg)) + first_samp
    @test x[:event_id] == Dict(1 => "1", 2 => "2")
    @test string.(x[:events][:, 3]) == k.epochs.condition && x[:raw_sfreq] == sr(meg)
    # split file, with the rejected epoch
    fs = export_fiff(
        e; file_name = f_ep, overwrite = true, rejected = true, split_size = 1e-4,
    )
    @test length(fs) > 1 && all(f -> filesize(f) <= 1e-4 * 1024^3, fs)
    i = import_fiff(f_ep)
    @test isapprox(i.data, e.data; rtol = 1e-6) && i.epochs.reject == e.epochs.reject
    # single epochs of an ERF object: without the average
    export_fiff(erfs[1]; file_name = f_ep, type = :epochs, overwrite = true)
    i = import_fiff(f_ep)
    @test isapprox(i.data, erfs[1].data[:, :, 2:end]; rtol = 1e-6)
    @test datatype(i) == "meg" && all(==("1"), i.epochs.condition)
    # epochs without conditions and markers; repeated onsets: consecutive epochs
    e2 = append_epochs(epoch(m; ep_len = 2), epoch(m; ep_len = 2))
    e2.markers = e2.markers[1:0, :]
    export_fiff(e2; file_name = f_ep, overwrite = true)
    i = import_fiff(f_ep)
    @test all(isempty, i.epochs.condition) && nrow(i.markers) == 0
    @test i.epochs.onset ≈ e2.epochs.onset .+ meg.header.recording[:first_time]
    @test load_fiff(f_ep)[1][:epochs][:events][:, 1] ==
          (0:(nepochs(e2) - 1)) .* epoch_len(e2)
    # a marker longer than its epoch is not repeated in the next epochs
    e2 = epoch(m; ep_len = 2)
    e2.markers = e2.markers[1:0, :]
    add_marker!(e2; type = "stim", start = 1.0, len = 5.0, value = "long")
    export_fiff(e2; file_name = f_ep, overwrite = true)
    i = import_fiff(f_ep)
    @test nrow(i.markers) == 1 && i.markers.value == ["long"]
    @test isapprox(i.markers.length[1], 5; atol = 1e-3)
    # names of the events: unique IDs, no separators
    ev = NA._fiff_epoch_events(
        DataFrame(:condition => ["a;b", "", "7"], :source => "", :onset => [0.0, 1, 2]),
        100, 50, -10, 5,
    )
    @test ev.event_id == ["a,b" => 1, "epoch" => 2, "7" => 3] && ev.sample == [15, 115, 215]

    # errors
    f = joinpath(tmp, "x.fif")
    @test_throws ArgumentError export_fiff(e; file_name = f, type = :raw)
    @test_throws ArgumentError export_fiff(erfs[1]; file_name = f, type = :raw)
    @test_throws ArgumentError export_fiff(e; file_name = f, type = :average)
    @test_throws ArgumentError export_fiff(e; file_name = f, type = :ave)
    @test_throws ArgumentError export_fiff(e; file_name = f, se = true)
    @test_throws ArgumentError export_fiff(a; file_name = f, type = :epochs)
    @test_throws ArgumentError export_fiff(a; file_name = f, se = true)
    @test_throws ArgumentError export_fiff([erfs[1], e]; file_name = f)
    @test_throws ArgumentError export_fiff(NA.NEURO[]; file_name = f)
    @test_throws ArgumentError export_fiff(
        [erfs[1], keep_channel(erfs[2]; ch = labels(m)[1:2])]; file_name = f,
    )
    e.epochs.reject .= true
    @test_throws ArgumentError export_fiff(e; file_name = f)
    @test !isfile(f)

    # number of averaged epochs: kept with the average, saved, restored for older files
    o = erfs[1]
    @test NA._nave(keep_epoch(o; ep = 1:2)) == naves[1]
    # without the average: MEG data
    o2 = keep_epoch(o; ep = 2:3)
    @test datatype(o2) == "meg" && o2.header.recording[:nave] == 0
    @test NA._nave(o2) == 1 && NA._nave(e) == 1
    f = joinpath(tmp, "nave.hdf")
    save_neuro(o; file_name = f)
    @test load_neuro(f; ep = 1).header.recording[:nave] == naves[1]
    o2 = load_neuro(f; ep = 2:3)
    @test datatype(o2) == "meg" && o2.header.recording[:nave] == 0
    delete!(o.header.recording, :nave)
    save_neuro(o; file_name = f, overwrite = true)
    @test load_neuro(f).header.recording[:nave] == naves[1]
    delete!(a.header.recording, :nave)
    @test NA._nave(a) == naves[2] # header notes
end

@info "Test: data types of the exporters"
erp_o = average_epochs(epoch(e_p; ep_len = 2))
@test datatype(erp_o) == "avg"
# data types of averages in files of v0.28.0 and older
let f = joinpath(tmp, "old_average.hdf"), x = deepcopy(erp_o)
    for t in ("erp", "erf", "nirs")
        x.header.recording[:data_type] = t
        delete!(x.header.recording, :nave)
        save_neuro(x; file_name = f, overwrite = true)
        y = load_neuro(f)
        @test datatype(y) == "avg" && y.data == x.data
        @test datatype(load_neuro(f; ep = 2:3)) == "eeg"
    end
    # not averages: epochs, averages of several conditions
    x.header.recording[:data_type] = "nirs"
    x.epochs[!, :onset] .= NaN
    save_neuro(x; file_name = f, overwrite = true)
    @test datatype(load_neuro(f)) == "nirs"
    x.epochs[!, :onset] .= 1.0
    save_neuro(x; file_name = f, overwrite = true)
    @test datatype(load_neuro(f)) == "nirs"
end
@test length(export_bv(erp_o; file_name = joinpath(tmp, "erp.vhdr"))) == 3
@test isfile(export_fiff(erp_o; file_name = joinpath(tmp, "erp-ave.fif"))[1])
@test isfile(
    export_fiff(
        keep_epoch(erp_o; ep = 1);
        file_name = joinpath(tmp, "erp_raw.fif"),
        type = :raw,
    )[1],
)
# the number of averaged epochs is written to the BrainVision header
export_bv(keep_epoch(erp_o; ep = 1); file_name = joinpath(tmp, "erp1.vhdr"))
@test import_bv(joinpath(tmp, "erp1.vhdr")).header.recording[:nave] == nepochs(erp_o) - 1
mep_o = import_duomag(joinpath(testfiles_path, "mep", "mep-duomag.ascii"))
export_edf(mep_o; file_name = joinpath(tmp, "mep.edf"))
@test isfile(joinpath(tmp, "mep.edf"))
@test_throws ArgumentError export_bv(mep_o; file_name = joinpath(tmp, "mep.vhdr"))
@test_throws ArgumentError export_fiff(mep_o; file_name = joinpath(tmp, "mep_raw.fif"))
@test_throws ArgumentError export_bv(meg; file_name = joinpath(tmp, "meg.vhdr"))
@test_throws ArgumentError export_edf(meg; file_name = joinpath(tmp, "meg.edf"))
# missing values are saved as 0, the last incomplete record is padded (with 0 if in the range of the channel)
let e_nan = keep_channel(
        import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"));
        ch = ["Fp1", "Fp2"],
    ), f_nan = tempname() * ".edf"

    e_nan = NA.trim(e_nan; seg = (0, 10.5), keep = true)
    n = signal_len(e_nan)
    e_nan.data[1, 5:7, 1] .= NaN
    export_edf(e_nan; file_name = f_nan)
    e_back = import_edf(f_nan)
    s = copy(e_nan.data[:, :, 1])
    s[isnan.(s)] .= 0
    # resolution of 16 bits
    @test maximum(abs, e_back.data[1:2, 1:n, 1] .- s) <=
          1.01 * maximum(maximum(s; dims = 2) .- minimum(s; dims = 2)) / 65535
    @test all(<(0.1), abs.(e_back.data[1, (n + 1):end, 1]))
    rm(f_nan)
end
@test_throws ArgumentError export_snirf(e_p; file_name = joinpath(tmp, "e.snirf"))

@info "Test: export_recording()"
f = joinpath(tmp, "rec_raw.fif")
@test export_recording(meg; file_name = f) == [f]
@test_throws ArgumentError export_recording(meg; file_name = f)
@test export_recording(meg; file_name = f, overwrite = true, split_size = 0.008) ==
      [f, joinpath(tmp, "rec_raw-1.fif"), joinpath(tmp, "rec_raw-2.fif")]
@test import_fiff(f).data ≈ meg.data rtol = 1e-6
f = joinpath(tmp, "rec.csv")
@test export_recording(eeg_tmp; file_name = f, markers = true, locs = true) ==
      [f, joinpath(tmp, "rec_locs.csv")]
f = joinpath(tmp, "rec.edf")
@test export_recording(eeg_tmp; file_name = f) == [f]
f = joinpath(tmp, "rec.bdf")
@test export_recording(eeg_tmp; file_name = f, plus = false) == [f]
f = joinpath(tmp, "rec.vhdr")
@test export_recording(eeg_tmp; file_name = f) ==
      [f, joinpath(tmp, "rec.eeg"), joinpath(tmp, "rec.vmrk")]
f = joinpath(tmp, "rec.hdf")
@test export_recording(eeg_tmp; file_name = f) == [f]
@test load_neuro(f).data == eeg_tmp.data
@test_throws ArgumentError export_recording(
    eeg_tmp;
    file_name = f,
    overwrite = true,
    locs = true,
)
nirs_tmp = import_snirf(joinpath(testfiles_path, "nirs", "fnirs-test-snirf.snirf"))
f = joinpath(tmp, "rec.snirf")
@test export_recording(nirs_tmp; file_name = f) == [f]
@test isfile(f)
# format forced; extension still checked by the exporter
@test_throws ArgumentError export_recording(eeg_tmp; file_name = joinpath(tmp, "rec.xyz"))
@test_throws ArgumentError export_recording(
    eeg_tmp;
    file_name = joinpath(tmp, "rec.xyz"),
    format = :edf,
)
@test_throws ArgumentError export_recording(
    eeg_tmp;
    file_name = joinpath(tmp, "rec.xyz"),
    format = :fiff,
)
# exporter-specific validation is kept
@test_throws ArgumentError export_recording(
    nirs_tmp;
    file_name = joinpath(tmp, "nirs_raw.fif"),
)

@info "Test: import_montage()"
ref_list, ref_name =
    import_montage(joinpath(NA._PATH, "montages", "bip_long.mnt"))
@test ref_list == [
    "Fz-Cz", "Cz-Pz", "Fp1-F7", "Fp1-F3", "F7-T3", "T3-T5", "T5-O1", "F3-C3", "C3-P3",
    "P3-O1", "Fp2-F8", "Fp2-F4", "F8-T4", "T4-T6", "T6-O2", "F4-C4", "C4-P4", "P4-O2",
]
@test ref_name == "longitudinal-BIP"
@test_throws ArgumentError import_montage(joinpath(tmp, "no_such_file.mnt"))

rm(tmp; recursive = true)

true
