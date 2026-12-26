using NeuroAnalyzer
using Test
using DataFrames
using Cairo
using Random

@info "Initializing"

Random.seed!(123)

eeg = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
eeg.data = rand(-100:0.01:100, nchannels(eeg), sr(eeg) * 100, nepochs(eeg))
eeg.time_pts = eeg.time_pts[1:(sr(eeg) * 100)]
eeg.epoch_time = eeg.time_pts[1:(sr(eeg) * 100)]

locs = import_locs(joinpath(testfiles_path, "locs", "locs.ced"))

add_locs!(eeg; locs = locs)

e10 = epoch(eeg; ep_len = 10)
keep_epoch!(e10; ep = 1:10)

v = [1, 2, 3, 4, 5]
v1 = [1, 2, 3, 4, 5]
v2 = [6, 5, 4, 3, 2]
m = [1 2 3; 4 5 6]
m1 = [1 2 3; 4 5 6]
m2 = [7 6 5; 4 3 2]
a = rand(2, 3, 4)
a1 = ones(2, 3, 4)
a2 = zeros(2, 3, 4)

##
## Channel Operations
##

@test NeuroAnalyzer._check_channels(a1, 1) === nothing
@test NeuroAnalyzer._check_channels(a1, 2) === nothing
@test NeuroAnalyzer._check_channels(e10, "F3") === nothing
@test NeuroAnalyzer._check_channels(e10, ["F3", "F4"]) === nothing
@test NeuroAnalyzer._check_channels(1:19, 2) === nothing
@test_throws ArgumentError NeuroAnalyzer._check_channels(a1, 0)
@test_throws ArgumentError NeuroAnalyzer._check_channels(e10, "InvalidChannel")

@test NeuroAnalyzer._ch_units(e10, "Pz") == "μV"
@test_throws ArgumentError NeuroAnalyzer._ch_units(e10, "PZ")

@test NeuroAnalyzer._ch_rename("nirs_hbo") == "NIRS HbO concentration"

@test NeuroAnalyzer._set_channel_types(["fp1", "stim"]) == ["eeg", "mrk"]
@test NeuroAnalyzer._sort_channels(["emg", "eeg"]) == [2, 1]

@test NeuroAnalyzer._select_channels(e10, 1) == 1

l = labels(e10)
@test NeuroAnalyzer._ch_idx(e10, l[2]) == [2]
@test NeuroAnalyzer._ch_idx(e10, "") == Int64[]
@test NeuroAnalyzer._ch_idx(e10, "all") == collect(1:length(l))
@test NeuroAnalyzer._ch_idx(e10, "eeg") ==
      NeuroAnalyzer._ch_idx(e10, get_channel(e10; type = "eeg"))
# regex selects full labels matching anywhere
@test NeuroAnalyzer._ch_idx(e10, r"Fp") == findall(occursin.(r"Fp", l))
@test NeuroAnalyzer._ch_idx(e10, r"^Fp1$") == [findfirst(isequal("Fp1"), l)]
@test NeuroAnalyzer._ch_idx(e10, r"no_such_channel") == Int64[]

ci(x) = findfirst(isequal(x), l)
# user order kept (not sorted into the object order)
@test NeuroAnalyzer._ch_pairs(e10, ["O1", "F3"], e10, ["O2", "F4"]) ==
      ([ci("O1"), ci("F3")], [ci("O2"), ci("F4")])
# a repeated (seed) channel is allowed
@test NeuroAnalyzer._ch_pairs(e10, ["O1", "O1"], e10, ["O2", "Fp1"]) ==
      ([ci("O1"), ci("O1")], [ci("O2"), ci("Fp1")])
# keywords expand in the object order
@test NeuroAnalyzer._ch_pairs(e10, "eeg", e10, "eeg")[1] ==
      findall(e10.header.recording[:channel_type] .== "eeg")
@test_throws ArgumentError NeuroAnalyzer._ch_pairs(e10, ["O1", "F3"], e10, "O2")
# with exclude_bad_channels, a pair with a bad channel is removed as a whole
e_bad = deepcopy(e10)
e_bad.header.recording[:bad_channel][ci("F3")] = true
eb0 = NeuroAnalyzer.exclude_bad_channels
Core.eval(NeuroAnalyzer, :(exclude_bad_channels = true))
try
    @test NeuroAnalyzer._ch_pairs(e_bad, ["O1", "F3", "C3"], e_bad, ["O2", "F4", "C4"]) ==
          ([ci("O1"), ci("C3")], [ci("O2"), ci("C4")])
finally
    Core.eval(NeuroAnalyzer, :(exclude_bad_channels = $eb0))
end
@test NeuroAnalyzer._ch_idx(l, r"Fp") == findall(occursin.(r"Fp", l))
@test NeuroAnalyzer._ch_idx(l, "all") == collect(1:length(l))
# keywords are expanded in place, every occurrence
e10_tmp = deepcopy(e10)
e10_tmp.header.recording[:bad_channel][[3, 5]] .= true
@test NeuroAnalyzer._ch_idx(e10_tmp, [l[1], "bad", l[2]]) == [1, 3, 5, 2]
@test NeuroAnalyzer._ch_idx(e10_tmp, ["bad", "bad"]) == [3, 5]
@test NeuroAnalyzer._ch_idx(e10, "bad") == Int64[]
@test_throws ArgumentError NeuroAnalyzer._ch_idx(e10, "no_such_channel")

##
## Epoch Operations
##

@test NeuroAnalyzer._check_epochs(e10, 1:10) === nothing
@test NeuroAnalyzer._check_segment(e10, 1, 10) === nothing
@test NeuroAnalyzer._check_segment(v1, 1, 2) === nothing
@test_throws ArgumentError NeuroAnalyzer._check_epochs(e10, 0:10)
@test_throws ArgumentError NeuroAnalyzer._check_segment(e10, 1, 0)
@test_throws ArgumentError NeuroAnalyzer._check_segment(e10, 1, 0)

@test NeuroAnalyzer._len(e10, 0, 20) == 2560

a = NeuroAnalyzer._make_epochs(rand(10, 1000); ep_len = 100)
@test size(a) == (10, 100, 10)
a = NeuroAnalyzer._make_epochs(rand(10, 1000, 2); ep_len = 100)
@test size(a) == (10, 100, 20)
@test NeuroAnalyzer._get_epoch_markers(e10) == 0.0:10.0:90.0

@test NeuroAnalyzer._s2epoch(e10, 256, 512) == 1
@test NeuroAnalyzer._s2epoch(e10, 3256, 3512) == 2
@test NeuroAnalyzer._epoch2s(e10, 2) == (2561, 5120)

@test NeuroAnalyzer._select_epochs(e10, 1) == 1

@test NeuroAnalyzer._s2epoch(e10, 1, 256) == 1
@test NeuroAnalyzer._epoch2s(e10, 1) == (1, 2560)

##
## Data Operations
##

@test NeuroAnalyzer._check_var(:a, [:a], "a") === nothing
@test NeuroAnalyzer._check_var("a", ["a"], "a") === nothing
@test NeuroAnalyzer._check_markers(["aa", "bb"], "aa") === nothing

@test NeuroAnalyzer._check_svec("[1, 2]") == true
@test NeuroAnalyzer._check_svec("[1, 2]]") == true
@test NeuroAnalyzer._check_svec("1.2") == false
@test NeuroAnalyzer._check_srange("1:2") == true
@test NeuroAnalyzer._check_srange("1:2:3") == false
@test NeuroAnalyzer._check_srange("1.2") == false
@test NeuroAnalyzer._check_stuplei("(1, 2)") == true
@test NeuroAnalyzer._check_stuplei("(1.1, 2)") == false
@test NeuroAnalyzer._check_stuplef("(1, 2)") == true
@test NeuroAnalyzer._check_stuplef("(1.1, 2.9)") == true
@test NeuroAnalyzer._check_sfloat("2.9") == true
@test NeuroAnalyzer._check_sfloat("2") == true
@test NeuroAnalyzer._check_sint("2.9") == false
@test NeuroAnalyzer._check_sint("2") == true

@test NeuroAnalyzer._tuple_max((2, 1)) == (-2, 2)

@test NeuroAnalyzer._in(1, (1, 2.0)) == true
@test NeuroAnalyzer._in(0.9, (1, 2.0)) == false
@test NeuroAnalyzer._bin(1.1, (1, 2.0)) == true
@test NeuroAnalyzer._bin(1, (1, 2.0)) == false
@test NeuroAnalyzer._bin(0.9, (1.0, 2)) == false

@test NeuroAnalyzer._zeros([1.0, 2.0, -1.0, 0.0, -1.0, 2.0, 0.0, 1.0, -1.0]) == 7

s, x, y = NeuroAnalyzer._interpolate2d(rand(10), rand(10), rand(10))
@test size(s) == (100, 100)
@test length(x) == 100
@test length(y) == 100
@test_throws ArgumentError NeuroAnalyzer._interpolate2d(rand(10), rand(10), rand(11))

@test NeuroAnalyzer._tlength((1, 1)) == 1
@test_throws ArgumentError NeuroAnalyzer._tlength((1, 0))
@test NeuroAnalyzer._tlength((1, 10)) == 10
@test NeuroAnalyzer._tlength((1, 10.5)) == 10

@test NeuroAnalyzer._s2i("1, 2, 3") == [1, 2, 3]
@test NeuroAnalyzer._i2s([1, 2, 3]) == "1, 2, 3"
@test NeuroAnalyzer._s2tf("(1,2)") == (1.0, 2.0)
@test NeuroAnalyzer._s2ti("(1, 2)") == (1, 2)
@test NeuroAnalyzer._v2r([1, 2, 3]) == 1:3
@test NeuroAnalyzer._v2r(1:3) == 1:3
@test NeuroAnalyzer._v2r(1) == 1

##
## Create Operations
##

s = NeuroAnalyzer._create_subject(;
    id = "001",
    first_name = "A",
    middle_name = "B",
    last_name = "C",
    head_circumference = 64,
    nasion_inion = 36,
    tragus_tragus = 37,
    handedness = "left",
    weight = 90,
    height = 180,
)
@test s isa Dict{Symbol, Any}

r = NeuroAnalyzer._create_recording_eeg(;
    data_type = "a",
    file_name = "a",
    file_type = "a",
    recording = "a",
    recording_date = "a",
    recording_time = "a",
    channel_type = ["a"],
    reference = "a",
    clabels = ["a"],
    transducers = ["a"],
    units = ["a"],
    prefiltering = ["a"],
    sampling_rate = 1,
    gain = [0.0],
    channel_order = [1],
    line_frequency = 50,
    bad_channels = [false],
)
@test r isa Dict{Symbol, Any}

r = NeuroAnalyzer._create_recording_meg(;
    data_type = "a",
    file_name = "a",
    file_type = "a",
    recording = "a",
    recording_date = "a",
    recording_time = "a",
    channel_type = ["a"],
    reference = "a",
    clabels = ["a"],
    units = ["a"],
    prefiltering = ["a"],
    sampling_rate = 1,
    magnetometers = [0],
    gradiometers = [0],
    coil_type = [""],
    channel_order = [1],
    line_frequency = 50,
    bad_channels = [false],
    ssp_labels = String[],
    ssp_data = Array{Float64}(undef, 0, 0),
    ssp_channels = Bool[],
)
@test r isa Dict{Symbol, Any}

hdr = NeuroAnalyzer._create_header(; subject = s, recording = r)
@test hdr isa NeuroAnalyzer.HEADER && hdr.notes == ""
hdr = NeuroAnalyzer._create_header(; subject = s, recording = r, notes = "a")
@test hdr.notes == "a"
@test NeuroAnalyzer._header_notes("Task" => "x", "" => " y ", "Design" => "") ==
      "Task: x\ny"
@test NeuroAnalyzer._header_notes("Task" => "") == ""

@info "Test: _h5_write(), _h5_read()"
Date = NeuroAnalyzer.Dates.Date
h5f = tempname() * ".h5"
vals = Dict{Symbol, Any}(
    :s => "x", :e => "", :i => 1, :f => 1.5, :b => true, :sym => :a, :c => 'z',
    :n => nothing, :m => missing, :v => [1.0, 2.0], :vs => String[], :bv => trues(3),
    :mat => [1 2; 3 4], :rag => [[1.0], Float64[], [2.0, 3.0]],
    :mis => [1, missing], :t => (1.0, "a"), :nt => (a = 1, b = [2]),
    :d => Dict{String, Tuple{Float64, Float64}}(), :d2 => Dict("a/b" => 1, "%" => 2),
    :any => Any[1, "a"], :r => r"^F"i, :date => Date(2026, 1, 2),
    :df => DataFrame(
        :a => [1, 2],
        :b => [["x"], String[]],
        Symbol("c/d") => [missing, 1.0],
    ),
)
NeuroAnalyzer.HDF5.h5open(h -> NeuroAnalyzer._h5_write(h, "v", vals), h5f, "w")
rv = NeuroAnalyzer.HDF5.h5open(h -> NeuroAnalyzer._h5_read(h["v"]), h5f, "r")
@test typeof(rv) == typeof(vals)
@test isequal(rv, vals)
@test all(typeof(rv[k]) == typeof(v) for (k, v) in vals)
@test NeuroAnalyzer._h5_type("Tuple{Float64, Float64, Float64}") == NTuple{3, Float64}
@test NeuroAnalyzer._h5_type("Vector{Int64}") == Vector{Int64}
@test isnothing(NeuroAnalyzer._h5_type("rm(\"x\")"))
@test isnothing(NeuroAnalyzer._h5_type("NoSuchType{Int64}"))
rm(h5f)

##
## Markers Operations
##

@test NeuroAnalyzer._has_markers(["eeg", "mrk"]) == (true, 2)

df = NeuroAnalyzer._a2df(["1.0\x14stim\x14"])
@test names(df) == ["type", "start", "length", "value", "channel"]

##
## Locs Operations
##

@test NeuroAnalyzer._initialize_locs(e10) isa DataFrame
@test NeuroAnalyzer._initialize_locs() isa DataFrame

add_locs!(e10; locs = locs)
@test nrow(NeuroAnalyzer._ch_locs(e10, 1)) == 1
@test NeuroAnalyzer._ch_locs(e10, 1)[1, :label] == labels(e10)[1]
x, y, z, = e10.locs[!, :loc_x], e10.locs[!, :loc_y], e10.locs[!, :loc_z]
xn, yn = NeuroAnalyzer._locs_norm(x, y)
@test xn[1] ≈ -0.31 atol = 0.01
@test yn[1] ≈ 0.95 atol = 0.01
xn, yn, zn = NeuroAnalyzer._locs_norm(x, y, z)
@test xn[1] ≈ -0.31 atol = 0.01
@test yn[1] ≈ 0.95 atol = 0.01
@test zn[1] ≈ -0.03 atol = 0.01
locs[1, :loc_theta] = 108.12
locs[1, :loc_theta] = 108.12

locs = NeuroAnalyzer._locs_round(locs)
@test locs[1, :loc_theta] == 108.12

@test NeuroAnalyzer._angle_quadrant(45) == 1
@test NeuroAnalyzer._angle_quadrant(90) == 1
@test NeuroAnalyzer._angle_quadrant(90+45) == 2
@test NeuroAnalyzer._angle_quadrant(180) == 2
@test NeuroAnalyzer._angle_quadrant(180+45) == 3
@test NeuroAnalyzer._angle_quadrant(270) == 3
@test NeuroAnalyzer._angle_quadrant(270+45) == 4

@test NeuroAnalyzer._locs_remove_nans(DataFrame(:a=>[0.0, 1.0, NaN])) ==
      DataFrame(:a=>[0.0, 1.0, 0.0])

@test NeuroAnalyzer._flipx([1.0, 2.0, -1.0, 0.0, -1.0, 2.0, 0.0, 1.0, -1.0]) == [
    -0.6666666666666667,
    -1.6666666666666667,
    1.3333333333333333,
    0.3333333333333333,
    1.3333333333333333,
    -1.6666666666666667,
    0.3333333333333333,
    -0.6666666666666667,
    1.3333333333333333,
]

@test NeuroAnalyzer._find_bylabel(eeg.locs, "fp1") == 1

##
## Plotting Operations
##

@test NeuroAnalyzer._xlims(1:10) == (1.0, 10.0)
@test NeuroAnalyzer._ticks(1:10) == [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
@test NeuroAnalyzer._ticks((1, 10)) == [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
@test NeuroAnalyzer._erpticks(1:10) ==
      [1.0, 0.5, 0.0, 1.25, 2.5, 3.75, 5.0, 6.25, 7.5, 8.75, 10.0]
@test NeuroAnalyzer._erpticks((1, 10)) ==
      [1.0, 0.5, 0.0, 1.25, 2.5, 3.75, 5.0, 6.25, 7.5, 8.75, 10.0]
@test NeuroAnalyzer._set_defaults("a", "b", "c", "d", "e", "f") == ("a", "b", "c")
@test NeuroAnalyzer._set_defaults("default", "default", "default", "a", "b", "c") ==
      ("a", "b", "c")

@test NeuroAnalyzer._def_ylabel("eeg", "μV") == "Amplitude [μV]"

@test NeuroAnalyzer._convert_t(1.0, 2.0) == (1.0, "1.0 s", 2.0, "2.0 s")
@test NeuroAnalyzer._convert_t(0.22, 11.0) == (0.22, "220.0 ms", 11.0, "11.0 s")

##
## Miscellaneous Operations
##

r = NeuroAnalyzer._fir_response(rand(100), range(0; stop = π, length = 1024))
@test r isa Vector{ComplexF64}
@test length(r) == 1024

lmt = NeuroAnalyzer._labeled_matrix2dict(["a"], [[1.0]])
@test lmt == Dict("a"=>[1.0])
@test NeuroAnalyzer._dict2labeled_matrix(lmt) == (["a"], [[1.0]])
@test NeuroAnalyzer._clean_labels(["eeg fp1"]) == ["Fp1"]

df1, df2 = NeuroAnalyzer._split(DataFrame(:a=>1:10))
@test nrow(df1) == 8
@test nrow(df2) == 2

@test NeuroAnalyzer._copy_lt2ut([1 0 0; 1 1 0; 1 1 1]) == ones(3, 3)

t, et = NeuroAnalyzer._get_t(e10)
@test length(t) == 25600
@test length(et) == 2560
@test NeuroAnalyzer._get_t(1, 10, 10) == [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]

@test NeuroAnalyzer._wl2ext(760) ≈ [645.5, 1669.0] .* 2.303
@test NeuroAnalyzer._wl2ext(761) ≈ [(645.5 + 650.0) / 2, (1669.0 + 1660.0) / 2] .* 2.303

# descriptions come verbatim from BioSig eventcodes.txt (whitespace runs collapsed)
@test NeuroAnalyzer._gdf_etp([0x01, 0x01]) == "artifact:EOG (blinks, fast, large amplitude)"
# event type is a little-endian UInt16: bytes [low, high]
@test NeuroAnalyzer._gdf_etp([0x04, 0x05]) == "ecg:R-point"
@test NeuroAnalyzer._gdf_etp([0x01, 0x03]) ==
      "class1, Left hand - cue onset (BCI experiment)"
@test NeuroAnalyzer._gdf_etp([0x84, 0x00]) == "condition 131"
# bit 0x8000 marks the end of an event
@test NeuroAnalyzer._gdf_etp([0x03, 0x81]) == "artifact:EMG/Muscle (end)"
# end codes with their own (reserved) name in the table
@test NeuroAnalyzer._gdf_etp([0x02, 0x85]) == "ecg:P-wave-end, MDC_ECG_TIME_END_P"
@test NeuroAnalyzer._gdf_etp([0x20, 0x84]) == "Lights off"
@test NeuroAnalyzer._gdf_etp([0x80, 0x85]) == "end"
# reserved code, and the range comment line is not parsed as a code
@test NeuroAnalyzer._gdf_etp([0x0f, 0x01]) == "calibration"
@test NeuroAnalyzer._gdf_etp([0x1b, 0x03]) == "unknown code (0x031b)"
@test NeuroAnalyzer._gdf_etp([0x99, 0x09]) == "unknown code (0x0999)"
@test length(NeuroAnalyzer._GDF_ETP_TABLE) == 200

@test NeuroAnalyzer._midxy(1, 1, 4, 4) == (2.5, 2.5)

@test NeuroAnalyzer._split(DataFrame(:a=>1:10); rng = NeuroAnalyzer.Random.Xoshiro(1)) ==
      NeuroAnalyzer._split(DataFrame(:a=>1:10); rng = NeuroAnalyzer.Random.Xoshiro(1))
@test length(NeuroAnalyzer._split(1:55, wlen = 32, wstep = 8)) == 4
@test length(NeuroAnalyzer._fsplit(1:55, wlen = 32, wstep = 8)) == 3

@test NeuroAnalyzer._chunks(55, wlen = 32, wstep = 8) == [1 32; 9 40; 17 48; 25 55]
@test NeuroAnalyzer._chunks(1:55, wlen = 32, wstep = 8) == [1 32; 9 40; 17 48; 25 55]
@test NeuroAnalyzer._fchunks(55, wlen = 32, wstep = 8) == [1 32; 9 40; 17 48]
@test NeuroAnalyzer._fchunks(1:55, wlen = 32, wstep = 8) == [1 32; 9 40; 17 48]

##
## Check helpers
##

@test NeuroAnalyzer._chk2d(rand(2, 2)) === nothing
@test NeuroAnalyzer._chk3d(rand(2, 2, 2)) === nothing
@test NeuroAnalyzer._chk4d(rand(2, 2, 2, 2)) === nothing
@test_throws ArgumentError NeuroAnalyzer._chk2d(rand(2))
@test_throws ArgumentError NeuroAnalyzer._chk3d(rand(2, 2))
@test_throws ArgumentError NeuroAnalyzer._chk4d(rand(2, 2, 2))
@test NeuroAnalyzer._check_tuple((1, 2), (0, 10)) === nothing
@test NeuroAnalyzer._check_tuple((0, 10), (0, 10), "t", :bin) === nothing
@test_throws ArgumentError NeuroAnalyzer._check_tuple((2, 1), (0, 10))
@test_throws ArgumentError NeuroAnalyzer._check_tuple((1, 1), (0, 10))
@test_throws ArgumentError NeuroAnalyzer._check_tuple((0, 11), (0, 10))
@test_throws ArgumentError NeuroAnalyzer._check_tuple((0, 5), (0, 10), "t", :bin)
@test_throws ArgumentError NeuroAnalyzer._check_tuple((1, 5), (0, 10), "t", :x)
@test NeuroAnalyzer._in(5, (1, 10), "x") === nothing
@test_throws ArgumentError NeuroAnalyzer._in(0, (1, 10), "x")
@test_throws ArgumentError NeuroAnalyzer._in(11, (1, 10), "x")
@test NeuroAnalyzer._bin(5, (1, 10), "x") === nothing
@test_throws ArgumentError NeuroAnalyzer._bin(1, (1, 10), "x")
@test_throws ArgumentError NeuroAnalyzer._bin(10, (1, 10), "x")
@test NeuroAnalyzer._check_datatype(e10, "eeg") === nothing
@test NeuroAnalyzer._check_datatype(e10, ["eeg", "erp"]) === nothing
@test_throws ArgumentError NeuroAnalyzer._check_datatype(e10, "meg")
@test_throws ArgumentError NeuroAnalyzer._check_datatype(e10, ["meg", "nirs"])
@test NeuroAnalyzer._check_channels(e10, "Fp1", "eeg") === nothing
@test_throws ArgumentError NeuroAnalyzer._check_channels(e10, "Fp1", "mag")
@test NeuroAnalyzer._check_channels(["a", "b"], r"a") === nothing
@test_throws ArgumentError NeuroAnalyzer._check_channels(["a", "b"], r"z")
@test_throws ArgumentError NeuroAnalyzer._check_channels(String[], "a")
@test_throws ArgumentError NeuroAnalyzer._check_segment(v1, 0, 2)
@test_throws ArgumentError NeuroAnalyzer._check_segment(v1, 2, 1)
@test_throws ArgumentError NeuroAnalyzer._check_segment(v1, 1, 6)
@test NeuroAnalyzer._check_segment(e10, (0, 10)) === nothing
@test_throws ArgumentError NeuroAnalyzer._check_segment(e10, (0, 1000))
@test_throws ArgumentError NeuroAnalyzer._check_var(:b, [:a], "a")
@test_throws ArgumentError NeuroAnalyzer._check_var("b", ["a"], "a")
@test_throws ArgumentError NeuroAnalyzer._check_markers(["aa", "bb"], "cc")
@test NeuroAnalyzer._check_sfloat(".5") == true
@test NeuroAnalyzer._check_sfloat(".") == false
@test NeuroAnalyzer._check_sfloat("") == false
@test NeuroAnalyzer._check_sint("") == false
@test NeuroAnalyzer._check_stuplei("(1,)") == false
@test NeuroAnalyzer._check_srange("2:1") == false

##
## Channel helpers
##

@test NeuroAnalyzer._ch_regex(["Fp1", "Fp2", "Cz"], r"Fp") == ["Fp1", "Fp2"]
@test NeuroAnalyzer._ch_units("csd") == "μV/m²"
@test NeuroAnalyzer._ch_units("mag") == "fT"
@test NeuroAnalyzer._ch_units("grad") == "fT/cm"
@test NeuroAnalyzer._ch_units("ecg") == "mV"
@test NeuroAnalyzer._ch_units("unknown_type") == ""
@test NeuroAnalyzer._ch_rename("eeg") == "EEG"
@test NeuroAnalyzer._ch_rename("unknown_type") == "unknown_type"
@test NeuroAnalyzer._def_ylabel("nirs_od", "") == "OD []"
@test NeuroAnalyzer._def_ylabel("nirs_hbo", "μM/mm") == "HbO concentration [μM/mm]"
@test NeuroAnalyzer._set_channel_types([
    "ecg",
    "eog",
    "emg",
    "a1",
    "acc x",
    "status",
    "760nm",
    "xyz",
    "Cz",
]) ==
      ["ecg", "eog", "emg", "ref", "accel", "mrk", "nirs_od", "other", "eeg"]
# priorities: eeg (3) < ecg (6) < unknown (8) < mrk (9)
@test NeuroAnalyzer._sort_channels(["mrk", "eeg", "ecg", "unknown"]) == [2, 3, 4, 1]
# NIRS: each data type forms its own block (od2conc() interleaves HbO/HbR/HbT by pair)
@test NeuroAnalyzer._sort_channels(
    ["nirs_hbo", "nirs_hbr", "nirs_hbt", "nirs_hbo", "nirs_hbr", "nirs_aux", "nirs_od"],
) == [7, 1, 4, 2, 5, 3, 6]
@test NeuroAnalyzer._ctype_label("nirs_hbo") == "HbO"
@test NeuroAnalyzer._ctype_label("nirs_hrf_hbr") == "HRF HbR"
@test NeuroAnalyzer._ctype_label("eeg") == "EEG"
@test NeuroAnalyzer._ch_idx(["a", "b", "c"], ["c", "a", "c"]) == [3, 1]
@test_throws ArgumentError NeuroAnalyzer._ch_idx(["a", "b"], "z")
@test NeuroAnalyzer._v2r([3, 1, 2]) == 1:3
@test NeuroAnalyzer._v2r([1, 3]) == [1, 3]
@test NeuroAnalyzer._v2r(Int64[]) == Int64[]

# labels
# format prefixes, duplicated prefixes, padding dots, reference suffixes, 10-20 capitalization
@test NeuroAnalyzer._clean_labels([
    "EEG Fp1",
    "EDF Cz",
    "EEG-O1",
    "EOG EOG",
    "ECG EKG",
    "Fc5.",
    "T9..",
    "EEG FP2-REF",
    "C3-LE",
    "PZ",
    "afz",
    "fpz",
]) ==
      ["Fp1", "Cz", "O1", "EOG", "ECG", "FC5", "T9", "Fp2", "C3", "Pz", "AFz", "Fpz"]
# numbered channels: spacing only, leading zeros kept
@test NeuroAnalyzer._clean_labels([
    "MEG0113",
    "MEG 2443",
    "MEG  0111",
    "EEG001",
    "EEG 060",
    "EOG061",
    "STI 014",
    "STI101",
    "MEG000",
]) ==
      [
    "MEG 0113",
    "MEG 2443",
    "MEG 0111",
    "EEG 001",
    "EEG 060",
    "EOG 061",
    "STI 014",
    "STI 101",
    "MEG 000",
]
# other labels unchanged (apart from surrounding whitespace)
@test NeuroAnalyzer._clean_labels([
    " Fp1 ",
    "A12",
    "Pulse",
    "EDF Annotations",
    "EEG",
    "ECG1",
    "EOG 2",
]) ==
      ["Fp1", "A12", "Pulse", "Annotations", "EEG", "ECG1", "EOG 2"]
# labels that would become identical keep their original form
@test NeuroAnalyzer._clean_labels(["EEG Fp1", "Fp1-REF", "Cz"]) ==
      ["EEG Fp1", "Fp1-REF", "Cz"]
@test NeuroAnalyzer._clean_labels(["MEG0113", "MEG 0113"]) == ["MEG0113", "MEG 0113"]
@test NeuroAnalyzer._clean_labels(String[]) == String[]
# layout labels renamed to the recording labels
@test NeuroAnalyzer._label_key("MEG 0113") == NeuroAnalyzer._label_key("meg113") == "MEG113"
@test NeuroAnalyzer._match_labels(["MEG 113", "MEG 2443", "X"], ["MEG 0113", "MEG 2443"]) ==
      ["MEG 0113", "MEG 2443", "X"]
@test NeuroAnalyzer._match_labels(["MEG 113"], ["MEG0113"]) == ["MEG0113"]

##
## Selection, mapping, conversion helpers
##

@test NeuroAnalyzer._select_indices(0, 5) == [1, 2, 3, 4, 5]
@test NeuroAnalyzer._select_indices(0, 5, 3) == [1, 2, 3]
@test NeuroAnalyzer._select_indices(0, 5, 9) == [1, 2, 3, 4, 5]
@test NeuroAnalyzer._select_indices(2, 5) == 2
@test NeuroAnalyzer._select_indices(2:4, 5) == [2, 3, 4]
sel = [3, 1]
@test NeuroAnalyzer._select_indices(sel, 5) == [1, 3]
# the caller's vector is not reordered
@test sel == [3, 1]
@test NeuroAnalyzer._select_epochs(e10, 0) == collect(1:10)
@test NeuroAnalyzer._select_epochs(e10, 0, 2) == [1, 2]
@test NeuroAnalyzer._select_channels(e10, 0, 3) == [1, 2, 3]
@test NeuroAnalyzer._map_channels([3, 5], [1, 3, 5]) == ([2, 3], [3, 5])
@test NeuroAnalyzer._map_channels(5, [1, 3, 5]) == (3, 5)
@test NeuroAnalyzer._map_channels(3:5, [3, 4, 5]) == ([1, 2, 3], [3, 4, 5])

@test NeuroAnalyzer._pl([1, 2]) == "s"
@test NeuroAnalyzer._pl([1]) == ""
@test NeuroAnalyzer._pl(2) == "s"
@test NeuroAnalyzer._pl(1) == ""
@test NeuroAnalyzer._get_range([1.2, 5.6]) == 4.0
@test NeuroAnalyzer._c(3) == [1, 2, 3]
@test NeuroAnalyzer._n2v(3) == [3]
@test NeuroAnalyzer._n2v([3, 4]) == [3, 4]
@test NeuroAnalyzer._n2v(1:3) == [1, 2, 3]
@test NeuroAnalyzer._v2s(["a", "b"]) == "ab"
@test NeuroAnalyzer._v2s([1, 2]) == "1, 2"
@test NeuroAnalyzer._swap(1, 2) == (2, 1)
@test NeuroAnalyzer._veqlen([1, 2], [1, 2, 3, 4]) == ([1, 2, 0, 0], [1, 2, 3, 4])
@test NeuroAnalyzer._veqlen([1, 2, 3], [1]) == ([1, 2, 3], [1, 0, 0])
@test NeuroAnalyzer._veqlen([1, 2], [3, 4]) == ([1, 2], [3, 4])
@test NeuroAnalyzer._vint2str([97, 98, 0, 32]) == "ab"
@test NeuroAnalyzer._fmem() > 0
# sample blocks: contiguous, covering 1:n exactly once; ≥ min_len samples per block
for (n, ep_n) in ((100_000, 1), (100_000, 64), (1_000, 1), (1, 1))
    local b
    b = NeuroAnalyzer._sample_blocks(n, ep_n)
    @test reduce(vcat, collect.(b)) == collect(1:n)
    @test length(b) <= max(1, cld(Threads.nthreads(), ep_n))
    length(b) > 1 && @test all(length.(b[1:(end - 1)]) .>= 4096)
end
# threaded map gives the same result as a comprehension, in order
@test NeuroAnalyzer._tmap(i -> i^2, 10) == [i^2 for i = 1:10]
@test NeuroAnalyzer._tmap(i -> i^2, 10; threaded = false) == [i^2 for i = 1:10]
@test NeuroAnalyzer._tmap(i -> 2i, 1) == [2]
@test NeuroAnalyzer._s2i("3") == 3
@test NeuroAnalyzer._s2i("[2:4]") == [2, 3, 4]
@test_throws ArgumentError NeuroAnalyzer._s2i("a")
@test NeuroAnalyzer._i2s(2:4) == "2, 3, 4"
# 3-D method: every slice is symmetrized in place
m3 = cat([1.0 0; 2 3], [4.0 0; 5 6]; dims = 3)
@test NeuroAnalyzer._copy_lt2ut(m3) == cat([1.0 2; 2 3], [4.0 5; 5 6]; dims = 3)
@test NeuroAnalyzer._common_ref_name("A1") == "common (A)"
@test NeuroAnalyzer._common_ref_name("m") == "common (M)"
@test NeuroAnalyzer._common_ref_name("avg") == "common"
@test NeuroAnalyzer._detect_montage(["Fp1-A1", "Fp2-A1"], ["eeg", "eeg"], "eeg") ==
      "common (A)"
@test NeuroAnalyzer._detect_montage(["Fp1-F3", "Fp2-F4"], ["eeg", "eeg"], "eeg") ==
      "bipolar"
@test NeuroAnalyzer._detect_montage(["Fp1M1", "Fp2M1"], ["eeg", "eeg"], "eeg") ==
      "common (M)"
@test NeuroAnalyzer._detect_montage(["Fp1", "Fp2"], ["eeg", "eeg"], "eeg") == "physical"
@test NeuroAnalyzer._detect_montage(["Fp1", "Fp2"], ["eeg", "eeg"], "meg") == "physical"

# _fread(): little-endian binary fields
io = IOBuffer()
write(
    io,
    htol(Int16(-2)),
    htol(Float32(1.5)),
    UInt8[0x61, 0x62, 0x63],
    htol(UInt32(7)),
    htol(Float64(-0.25)),
)
seekstart(io)
@test NeuroAnalyzer._fread(io, 1, :i16) == -2
@test NeuroAnalyzer._fread(io, 1, :f32) == 1.5
@test NeuroAnalyzer._fread(io, 3, :s) == [97, 98, 99]
@test NeuroAnalyzer._fread(io, 1, :ui32) == 7
@test NeuroAnalyzer._fread(io, 1, :f64) == -0.25
@test_throws ArgumentError NeuroAnalyzer._fread(io, 1, :x)

##
## Time and epochs
##

@test NeuroAnalyzer._time_axis(4, 2) == [0.0, 0.5, 1.0, 1.5]
@test NeuroAnalyzer._time_axis(3, 10; t0 = -0.1) ≈ [-0.1, 0.0, 0.1]
# exact: no accumulated step error
@test NeuroAnalyzer._time_axis(1001, 1000)[end] == 1.0
@test NeuroAnalyzer._time_axis(0, 10) == Float64[]
@test_throws ArgumentError NeuroAnalyzer._time_axis(-1, 10)
@test_throws ArgumentError NeuroAnalyzer._time_axis(3, 0)
@test_throws ArgumentError NeuroAnalyzer._s2epoch(e10, 2, 1)
@test NeuroAnalyzer._s2epoch(e10, 0, 2560) == 1
@test NeuroAnalyzer._s2epoch(e10, 2560, 2561) == 1:2
@test NeuroAnalyzer._make_epochs(reshape(1.0:12, 1, 12); ep_len = 5)[1, :, :] ==
      [1.0 6; 2 7; 3 8; 4 9; 5 10]
@test_throws ArgumentError NeuroAnalyzer._make_epochs(rand(2, 10); ep_len = 0)
@test_throws ArgumentError NeuroAnalyzer._make_epochs(rand(2, 10); ep_len = 11)

tps = NeuroAnalyzer._epochs_tps(e10)
@test size(tps) == (2, 10)
@test tps[:, 1] == [0.0, 2559 / 256]
@test tps[1, 2] == 10.0
e10_tmp = deepcopy(e10)
e10_tmp.markers = DataFrame(:type => ["1", "1"],
    :start => [5.0, 25.0],
    :length => [0.0, 0.0],
    :value => ["a", "a"],
    :channel => [0, 0])
@test NeuroAnalyzer._markers_epochs(e10_tmp) == [1, 3]

# epochs around markers: signal 1:20 at 10 Hz, markers at samples 5, 12 and 18
s_tmp = reshape(collect(1.0:20), 1, 20, 1)
mrk =
    DataFrame(:type => ["1", "1", "2"], :start => [0.4, 1.1, 1.7],
        :length => [0.0, 0.0, 0.0],
        :value => ["a", "a", "b"], :channel => [0, 0, 0])
ep_tmp, mrk_tmp = NeuroAnalyzer._make_epochs_bymarkers(
    s_tmp; marker = "a", markers = mrk, marker_start = [5, 12], offset = 2, ep_len = 5,
    fs = 10,
)
@test ep_tmp[1, :, 1] == 3:7
@test ep_tmp[1, :, 2] == 10:14
# the markers move to the epoched timeline (sample 3 of epoch 1, sample 3 of epoch 2); the marker
# outside every epoch is dropped
@test mrk_tmp[!, :start] ≈ [0.2, 0.7]
@test mrk_tmp[!, :value] == ["a", "a"]
# an epoch reaching beyond the signal is skipped
ep_tmp, _ = NeuroAnalyzer._make_epochs_bymarkers(
    s_tmp; marker = "a", markers = mrk, marker_start = [1, 12], offset = 2, ep_len = 5,
    fs = 10,
)
@test size(ep_tmp, 3) == 1
@test_throws ArgumentError NeuroAnalyzer._make_epochs_bymarkers(
    s_tmp; marker = "a", markers = mrk, marker_start = [5], offset = -1, ep_len = 5, fs = 10,
)

##
## Markers
##

mrk =
    DataFrame(:type => ["1", "2", "3"], :start => [0.5, 1.5, 3.0],
        :length => [0.0, 0.0, 0.0],
        :value => ["a", "b", "c"], :channel => [0, 0, 0])
@test NeuroAnalyzer._delete_markers(mrk, (1, 2))[!, :value] == ["a", "c"]
@test NeuroAnalyzer._shift_markers(mrk, (1, 2))[!, :start] == [0.5, 1.5, 2.0]
# input is not modified
@test mrk[!, :start] == [0.5, 1.5, 3.0]
# remapping by sample number: +10 samples at 10 Hz = +1 s; nothing drops the marker
@test NeuroAnalyzer._remap_markers(mrk, 10, s -> s + 10)[!, :start] ≈ [1.5, 2.5, 4.0]
@test NeuroAnalyzer._remap_markers(mrk, 10, s -> s > 20 ? nothing : s)[!, :value] ==
      ["a", "b"]
@test NeuroAnalyzer._has_markers(["eeg"]) == (false, 0)
@test NeuroAnalyzer._has_markers(e10) == false
@test NeuroAnalyzer._has_markers(e10_tmp) == true
# a single annotation record: start, duration, label
df = NeuroAnalyzer._a2df(["+0\x14\x14\0", "+1.5\x150.5\x14stim\x14"])
@test df[!, :start] == [1.5]
@test df[!, :length] == [0.5]
@test df[!, :value] == ["stim"]
# several records; records without a duration get length 0; types recognized in the text
df = NeuroAnalyzer._a2df([
    "+1\x14\x14stim\x14",
    "+2.5\x150.5\x14resp\x14",
    "+3\x14\x14stim\x14",
])
@test df[!, :start] == [1.0, 2.5, 3.0]
@test df[!, :length] == [0.0, 0.5, 0.0]
@test df[!, :type] == ["stim", "response", "stim"]
@test nrow(NeuroAnalyzer._a2df(["+0\x14\x14\0"])) == 0
# a data record with a time-keeping TAL followed by several TALs, one of them with
# two annotations sharing the onset (previously such records were dropped)
df = NeuroAnalyzer._a2df([
    "+616\x14\x14\0+617.5\x14pause\x14resume\x14\0+618\x152\x14hv\x14\0\0",
])
@test df[!, :start] == [617.5, 617.5, 618.0]
@test df[!, :length] == [0.0, 0.0, 2.0]
@test df[!, :value] == ["pause", "resume", "hv"]

##
## Vectors, signals
##

# the trailing partial window starts where the next step would
@test NeuroAnalyzer._window_indices(10, 4, 3, false) == [1 4; 4 7; 7 10; 10 10]
@test NeuroAnalyzer._window_indices(11, 4, 3, false) == [1 4; 4 7; 7 10; 10 11]
@test NeuroAnalyzer._window_indices(11, 4, 3, true) == [1 4; 4 7; 7 10]
@test size(NeuroAnalyzer._window_indices(3, 4, 1, true)) == (0, 2)
@test_throws ArgumentError NeuroAnalyzer._window_indices(10, 4, 0, true)
@test NeuroAnalyzer._split(collect(1:10); wlen = 4, wstep = 3)[end] == [10.0]
@test NeuroAnalyzer._fsplit(collect(1:10); wlen = 4, wstep = 3)[2] == [4.0, 5, 6, 7]
@test NeuroAnalyzer._flipx([1.0, 3.0]) == [1.0, -1.0]
@test NeuroAnalyzer._zeros([1.0, 1.0, 1.0]) == 0
@test NeuroAnalyzer._group_delay(ones(5)) == 2
@test NeuroAnalyzer._group_delay(ones(1)) == 0
@test NeuroAnalyzer._remove_kernel(collect(1:10), ones(5)) == 3:8
@test NeuroAnalyzer._remove_kernel(collect(1:10), ones(1)) == 1:10
@test NeuroAnalyzer._reflect([1, 2, 3]) == [3, 2, 1, 1, 2, 3, 3, 2, 1]
@test NeuroAnalyzer._chop(NeuroAnalyzer._reflect([1, 2, 3])) == [1, 2, 3]
@test NeuroAnalyzer._reflect([1, 2], [3, 4], [5, 6]) == [4, 3, 1, 2, 6, 5]
@test NeuroAnalyzer._chop(collect(1:10), 2) == 3:8
@test NeuroAnalyzer._chop(collect(1:10), 0) == 1:10
@test_throws ArgumentError NeuroAnalyzer._reflect(Int64[])
@test_throws ArgumentError NeuroAnalyzer._chop(Int64[])
@test_throws ArgumentError NeuroAnalyzer._chop(collect(1:10), -1)
# gradient of a linear ramp is constant
g, gl = NeuroAnalyzer._gradient(2.0 .* (1:5))
@test all(x -> x[1] ≈ 2, g)
@test all(gl .≈ 2)
g, gl = NeuroAnalyzer._gradient(2.0 .* (1:5); rev = true)
@test all(x -> x[1] ≈ -2, g)
g, gl = NeuroAnalyzer._gradient([i + 2.0 * j for i = 1:3, j = 1:3])
@test all(gl .≈ sqrt(5))
# FIR response: H(0) = sum of the coefficients, |H(π)| of a 2-tap average = 0
@test NeuroAnalyzer._fir_response([0.5, 0.5], [0.0, π]) ≈ [1.0 + 0im, 0.0 + 0im] atol =
    1e-12
@test NeuroAnalyzer._dict2labeled_matrix(Dict("a" => [1.0]); rev = false) ==
      (["a"], [[1.0]])
@test_throws ArgumentError NeuroAnalyzer._dict2labeled_matrix(Dict())
@test_throws ArgumentError NeuroAnalyzer._dict2labeled_matrix(Dict("a" => [1]))
@test_throws ArgumentError NeuroAnalyzer._labeled_matrix2dict(["a", "b"], [[1.0]])
@test_throws ArgumentError NeuroAnalyzer._wl2ext(600)
@test NeuroAnalyzer._wl2ext(650) ≈ [506.0, 3743.0] .* 2.303
@test NeuroAnalyzer._gdf_etp_desc(0x0101) == "artifact:EOG (blinks, fast, large amplitude)"
@test isnothing(NeuroAnalyzer._gdf_etp_desc(0x0999))
@test_throws ArgumentError NeuroAnalyzer._gdf_etp([0x01])

# mesh helpers: signed volume and outward winding (unit tetrahedron, inward triangles)
v_msh = [0.0 0 0; 1 0 0; 0 1 0; 0 0 1]
f_msh = [1 2 3; 1 4 2; 1 3 4; 2 4 3]
@test NeuroAnalyzer._mesh_signed_volume(v_msh, f_msh) ≈ -1 / 6
f_out, flipped = NeuroAnalyzer._mesh_outward(v_msh, f_msh)
@test flipped && NeuroAnalyzer._mesh_signed_volume(v_msh, f_out) ≈ 1 / 6
@test NeuroAnalyzer._mesh_outward(v_msh, f_out) == (f_out, false)
# ALS → RAS: x towards the nose → y, y to the left → -x
@test NeuroAnalyzer._als2ras([1.0 2 3]) == [-2.0 1 3]

# confusion matrix print-out
cm_out = mktemp() do path, io
    redirect_stdout(io) do
        return NeuroAnalyzer._cm([1 2; 3 4])
    end
    flush(io)
    return read(path, String)
end
@test occursin("prediction", cm_out)
@test occursin("│ 1 │ 2 │", replace(cm_out, r" +" => " "))

# timing helpers
@test NeuroAnalyzer._delay(0.01, 0.0) === nothing
@test (@elapsed NeuroAnalyzer._delay(0.05, 0.0)) >= 0.045
# a lag longer than the delay → no sleep
@test (@elapsed NeuroAnalyzer._delay(0.5, 1.0)) < 0.2
@test_throws ArgumentError NeuroAnalyzer._delay(0.01, -1)
@test NeuroAnalyzer._get_lag(2) >= 0
@test NeuroAnalyzer._mtime("1 + 1"; n = 2) >= 0
@test NeuroAnalyzer._nill() === nothing

##
## Record-based formats (EDF/BDF/GDF helpers)
##

@test NeuroAnalyzer._is_int_rate(256.0)
@test NeuroAnalyzer._is_int_rate(256.01)
@test !NeuroAnalyzer._is_int_rate(256.5)
# Fourier upsampling ×2 keeps the original samples
x = sin.(2π .* (0:63) ./ 16)
@test NeuroAnalyzer._resample_mirror(x, 128)[1:2:end] ≈ x atol = 1e-10
@test NeuroAnalyzer._resample_mirror(x, 64) == x
@test NeuroAnalyzer._resample_mirror([2.0], 3) == [2.0, 2.0, 2.0]
# nearest: sample-and-hold, every sample repeated k times
@test NeuroAnalyzer._resample_nearest([1, 2, 3, 4], 8) == [1, 1, 2, 2, 3, 3, 4, 4]
@test NeuroAnalyzer._resample_nearest([1, 2, 3, 4], 12) ==
      [1, 1, 1, 2, 2, 2, 3, 3, 3, 4, 4, 4]
@test NeuroAnalyzer._resample_nearest(1:8, 4) == [1, 3, 5, 7]
# 12.5 Hz → exact ×2 upsampling to 25 Hz; integer rates are not changed
d_tmp = reshape(sin.(2π .* (0:63) ./ 16), 1, 64, 1)
d_new, fs_new = NeuroAnalyzer._integer_rate(d_tmp, 12.5)
@test fs_new == 25
@test size(d_new) == (1, 128, 1)
@test d_new[1, 1:2:end, 1] ≈ d_tmp[1, :, 1] atol = 1e-10
d_new, fs_new = NeuroAnalyzer._integer_rate(d_tmp, 256)
@test fs_new == 256 && d_new == d_tmp
# 99.7337 Hz × 11 = 1097.07 Hz: integer within the relative tolerance → ×11 upsampling
@test NeuroAnalyzer._integer_rate(rand(1, 10, 1), 99.7337)[2] == 1097
# no integer multiple k ≤ 16 → approximate resampling to the nearest integer rate
d_new, fs_new = NeuroAnalyzer._integer_rate(rand(1, 1000, 1), 99.0413)
@test fs_new == 99
@test size(d_new, 2) == round(Int64, 1000 * 99 / 99.0413)
@test_throws ArgumentError NeuroAnalyzer._integer_rate(d_tmp, 0)
@test NeuroAnalyzer._normalize_unit("uV\0") == "μV"
@test NeuroAnalyzer._normalize_unit("µV") == "μV"
@test NeuroAnalyzer._normalize_unit("MV") == "mV"
@test NeuroAnalyzer._normalize_unit(" degC ") == "degC"
u, sc = NeuroAnalyzer._resolve_units(["mV", "", "uV", "mV"], ["eeg", "eeg", "ecg", "mrk"])
@test u == ["μV", "μV", "μV", ""]
@test sc == [1000.0, 1.0, 1.0, 1.0]
@test_throws ArgumentError NeuroAnalyzer._resolve_units(["mV"], ["eeg", "eeg"])
x = [0.0, 50.0, 100.0]
@test NeuroAnalyzer._phys_scale!(x, 0, 100, -1, 1) == 0.02
@test x == [-1.0, 0.0, 1.0]
x = [5.0]
@test NeuroAnalyzer._phys_scale!(x, 3, 3, -1, 1) == 1.0
@test x == [5.0]
@test NeuroAnalyzer._record_count(-1, 1000, 100, "f") == 10
@test NeuroAnalyzer._record_count(5, 1000, 100, "f") == 5
@test NeuroAnalyzer._record_count(12, 1000, 100, "f") == 10
@test_throws ArgumentError NeuroAnalyzer._record_count(5, 1000, 0, "f")
@test NeuroAnalyzer._int24(0xff, 0xff, 0xff) == -1
@test NeuroAnalyzer._int24(0x01, 0x00, 0x00) == 1
@test NeuroAnalyzer._int24(0x00, 0x00, 0x80) == -8388608
@test NeuroAnalyzer._int24(0xff, 0xff, 0x7f) == 8388607
# 2 records, channel 1: 2 samples/record, channel 2: 1 sample/record (EDF, 16-bit)
raw = collect(reinterpret(UInt8, htol.(Int16[1, 2, 3, 4, 5, -6])))
d_tmp, rs = NeuroAnalyzer._read_records(raw, [2, 1], 2, [Int16, Int16]; nearest = [2])
@test d_tmp[:, :, 1] == [1.0 2 4 5; 3 3 -6 -6]
@test rs
d_tmp, rs = NeuroAnalyzer._read_records(raw, [2, 1], 2, [Int16, Int16]; chs = [1])
@test d_tmp[:, :, 1] == [1.0 2 4 5]
@test !rs
# calibration: ((x - digital min) × gain + physical min) × scale of the unit
cal = [NeuroAnalyzer._calibration(0, 10, -1, 1, 1000), NeuroAnalyzer._NO_CALIBRATION]
d_tmp, _ = NeuroAnalyzer._read_records(raw, [2, 1], 2, [Int16, Int16]; chs = [1], cal)
@test d_tmp[1, :, 1] ≈ [-800, -600, -200, 0]
@test NeuroAnalyzer._calibration(3, 3, -1, 1, 2.0) ==
      (offset = 0.0, gain = 1.0, base = 0.0, scale = 2.0)
@test_throws ArgumentError NeuroAnalyzer._read_records(raw, [2, 1], 2, [Int16, Int16]; chs = Int64[])
# annotation channels: bytes of each record as text
raw = [codeunits("abcd"); codeunits("EFGH")]
@test vec(String.(NeuroAnalyzer._read_annotations(raw, [1, 1], 2, 2, [2]))) == ["cd", "GH"]
# BDF: 24-bit samples; the trigger channel keeps only bits 0-15
raw = UInt8[0xff, 0xff, 0xff, 0x01, 0x00, 0x00, 0x05, 0x00, 0xff]
d_tmp, _ = NeuroAnalyzer._read_records(
    raw, [2, 1], 1, [NeuroAnalyzer._Int24, NeuroAnalyzer._Trigger24]; nearest = [2],
)
@test d_tmp[:, :, 1] == [-1.0 1; 5 5]
# the data block is shorter than the declared records
@test_throws ArgumentError NeuroAnalyzer._read_records(raw, [4], 1, [NeuroAnalyzer._Int24])
# multiplexed samples: (x - offset) × gain, selected rows
x_tmp = hton.(Int16[1 2; 3 4; 5 6])
d_tmp = zeros(2, 2)
NeuroAnalyzer._scale_samples!(
    d_tmp, x_tmp, ntoh, [2.0, 10.0]; offset = [1.0, 0.0], rows = [3, 1],
)
@test d_tmp == [8.0 10; 10 20]
@test_throws DimensionMismatch NeuroAnalyzer._scale_samples!(d_tmp, x_tmp, ntoh, [1.0])
@test_throws ArgumentError NeuroAnalyzer._scale_samples!(d_tmp, x_tmp, ntoh, ones(2); rows = [1, 4])
# samples stored channel after channel
x_tmp = reshape(collect(Int32, 1:200), 100, 2)
d_tmp = zeros(2, 100)
NeuroAnalyzer._transpose_samples!(d_tmp, x_tmp, ltoh, [1.0, 0.5])
@test d_tmp == [1:100 (101:200) ./ 2]'
@test_throws DimensionMismatch NeuroAnalyzer._transpose_samples!(d_tmp, x_tmp, ltoh, ones(3))
d_tmp = ones(2, 3, 2)
NeuroAnalyzer._scale_channels!(d_tmp, [2.0, 3.0], [10.0, 1.0])
@test all(==(20), d_tmp[1, :, :]) && all(==(3), d_tmp[2, :, :])
@test_throws DimensionMismatch NeuroAnalyzer._scale_channels!(d_tmp, [2.0])
# numbers in a text
s_tmp = "a b\r\n \t\n\n1,-2.5e1,3\nx"
@test [s_tmp[r] for r in NeuroAnalyzer._line_ranges(s_tmp)] == ["a b", "1,-2.5e1,3", "x"]
@test isempty(NeuroAnalyzer._line_ranges(""))
x_tmp = zeros(3)
r_tmp = NeuroAnalyzer._line_ranges(s_tmp)[2]
@test NeuroAnalyzer._parse_numbers!(x_tmp, s_tmp, r_tmp, UInt8(','))
@test x_tmp == [1, -25, 3]
# more or fewer numbers than expected, empty fields, not a number
@test !NeuroAnalyzer._parse_numbers!(zeros(2), s_tmp, r_tmp, UInt8(','))
@test !NeuroAnalyzer._parse_numbers!(zeros(4), s_tmp, r_tmp, UInt8(','))
for l in ("1,,3", ",1,2", "1,2,", "1,2,x", "1,2,μ", "")
    @test !NeuroAnalyzer._parse_numbers!(zeros(3), l, 1:ncodeunits(l), UInt8(','))
end
# DigiTrack signals: decimal comma, trailing tab, blank lines
digi(s) = NeuroAnalyzer._digitrack_samples(Vector{UInt8}(s), 2, "f")
@test digi("1,5\t2\t\r\n\n-3\t4,25\n")[:, :, 1] == [1.5 -3; 2 4.25]
@test size(digi("\n")) == (2, 0, 1)
@test_throws "data line 2 has 1 values, expected 2" digi("1\t2\t\n\n3\t\n")
@test_throws ArgumentError digi("1\tx\t\n")
# CSV, channels in rows: read directly, or by CSV.jl (nothing): time points in rows, quoted or
# missing values
mktempdir() do d
    f = joinpath(d, "x.csv")
    rows(s) = (write(f, s); NeuroAnalyzer._csv_channel_rows(f))
    t_tmp, l_tmp, d_tmp = rows("time,0,4,8\nFp1,1,2,3\nEOG 1,-1,0.5,1e2\n")
    @test t_tmp == [0, 4, 8]
    @test l_tmp == ["Fp1", "EOG 1"]
    @test d_tmp[:, :, 1] == [1 2 3; -1 0.5 100]
    @test isnothing(rows("time,Fp1,Fp2\n0,1,2\n4,3,4\n"))
    @test isnothing(rows("time,1,2\n0,1,2\n4,3,4\n"))
    @test isnothing(rows("time,0,4\nFp1,1,\n"))
    s_tmp = "time,0,4\n\"Fp1\",1,2\nFp2,3,4\n"
    @test isnothing(rows(s_tmp))
    # (the same result by both ways)
    eeg1 = import_csv(f)
    write(f, replace(s_tmp, '"' => ""))
    eeg2 = import_csv(f)
    @test eeg1.data == eeg2.data == reshape([1.0 2; 3 4], 2, 2, 1)
    @test labels(eeg1) == labels(eeg2) == ["Fp1", "Fp2"]
    @test sr(eeg1) == sr(eeg2) == 250
end
d_tmp, rs =
    NeuroAnalyzer._merge_channels([[1.0, 2, 3, 4], [5.0, 6], Float64[]], [3]; nearest = [2])
@test rs
@test d_tmp[:, :, 1] == [1.0 2 3 4; 5 5 6 6; 0 0 0 0]
d_tmp, rs = NeuroAnalyzer._merge_channels([[1.0, 2], [3.0, 4]])
@test !rs
@test_throws ArgumentError NeuroAnalyzer._merge_channels([[1.0]], [1])

##
## FIFF low-level reader
##

bebytes(T, v) = collect(reinterpret(UInt8, hton.(T.(v))))
@test NeuroAnalyzer._i16i64(bebytes(Int16, [258])) == 258
@test NeuroAnalyzer._i32i64(bebytes(Int32, [-5])) == -5
@test NeuroAnalyzer._i32i32(bebytes(Int32, [7])) === Int32(7)
@test NeuroAnalyzer._ui32i32(bebytes(UInt32, [7])) === Int32(7)
@test NeuroAnalyzer._i8i8(UInt8[0xff]) === Int8(-1)
@test NeuroAnalyzer._f16f64(bebytes(Float16, [0.5])) == 0.5
@test NeuroAnalyzer._f32f64(bebytes(Float32, [1.5])) == 1.5
@test NeuroAnalyzer._f64f64(bebytes(Float64, [-2.25])) == -2.25
@test NeuroAnalyzer._i16f64(bebytes(Int16, [-3])) === -3.0
@test NeuroAnalyzer._i32f64(bebytes(Int32, [9])) === 9.0
@test NeuroAnalyzer._fiff_string(UInt8[0x61, 0x62, 0x00, 0x63]) == "ab"
@test NeuroAnalyzer._fiff_string(UInt8[0x61, 0x62]) == "ab"
# lookups: id ↔ name; unknown codes do not throw
@test NeuroAnalyzer._find_fiff_tag(200) == "nchan"
@test NeuroAnalyzer._find_fiff_tag("nchan") == 200
@test NeuroAnalyzer._find_fiff_tag(99999) == "unknown_99999"
@test_throws ArgumentError NeuroAnalyzer._find_fiff_tag("no_such_tag")
@test NeuroAnalyzer._find_fiff_block(101) == "meas_info"
@test NeuroAnalyzer._find_fiff_block("raw_data") == 102
@test NeuroAnalyzer._find_fiff_dt(4) == "float"
@test NeuroAnalyzer._find_fiff_dt(0x40000000 | 5) == "double"
@test NeuroAnalyzer._find_fiff_unit(107) == "V"
@test NeuroAnalyzer._find_fiff_mul(-6) == "μ"
@test NeuroAnalyzer._find_fiff_chtype(1) == "meg"
@test NeuroAnalyzer._find_fiff_chtype(2) == "eeg"
@test NeuroAnalyzer._find_fiff_gantry_type(2) == "free"
@test NeuroAnalyzer._find_fiff_dacq_system(4) == "triux"
@test NeuroAnalyzer._find_fiff_proj_item(10) == "eeg_avref"
@test NeuroAnalyzer._find_fiff_proj_by(1) == "space"
@test NeuroAnalyzer._find_fiff_coiltype(3012) == "vv_planar_t1"
# CTF coils: the upper 16 bits are the order of the gradient compensation
@test NeuroAnalyzer._find_fiff_coiltype(5001 + 3 << 16) == NeuroAnalyzer._find_fiff_coiltype(5001)
@test NeuroAnalyzer._find_fiff_aspect(100) == "average"
@test NeuroAnalyzer._find_fiff_sss_job(10) == "sss_job_st"
@test NeuroAnalyzer._fiff_lookup(NeuroAnalyzer.fiff_units, :id, :unit, 112) == "T"
@test isnothing(NeuroAnalyzer._fiff_lookup(NeuroAnalyzer.fiff_units, :id, :unit, -99))
@test NeuroAnalyzer._fiff_name(NeuroAnalyzer.fiff_units, :id, :unit, -99) == "unknown_-99"
@test NeuroAnalyzer._fiff_id(NeuroAnalyzer.fiff_units, :id, :unit, "T") == 112
tbl = NeuroAnalyzer._fiff_table([1 => "a", 2 => "b"], :id, :name)
@test tbl[:id] == [1, 2] && tbl[:name] == ["a", "b"]
@test NeuroAnalyzer._fiff_eltype(4) == Float32
@test NeuroAnalyzer._fiff_eltype(16) == Int16
@test isnothing(NeuroAnalyzer._fiff_eltype(30))
@test NeuroAnalyzer._fiff_elements(3, bebytes(Int32, [1, -2])) == [1, -2]
@test NeuroAnalyzer._fiff_elements(20, bebytes(Float32, [1, 2, 3, 4])) ==
      [1.0 + 2.0im, 3.0 + 4.0im]
@test isnothing(NeuroAnalyzer._fiff_elements(30, UInt8[]))
# matrix stored in rows (larger than the blocks in which it is read)
m_tmp = reshape(collect(1.0:3500.0), 70, 50)
@test NeuroAnalyzer._fiff_rows(Float32, bebytes(Float32, vec(m_tmp')), 70, 50) == m_tmp
@test_throws DimensionMismatch NeuroAnalyzer._fiff_rows(Int32, bebytes(Int32, 1:3), 2, 2)
@test NeuroAnalyzer._fiff_scalar([5]) == 5
@test NeuroAnalyzer._fiff_scalar([1, 2]) == [1, 2]
# payload decoding by data type
@test NeuroAnalyzer._fiff_decode(3, bebytes(Int32, [42])) == 42
@test NeuroAnalyzer._fiff_decode(5, bebytes(Float64, [1.0, 2.0])) == [1.0, 2.0]
@test NeuroAnalyzer._fiff_decode(10, UInt8[0x4d, 0x45, 0x47]) == "MEG"
@test isnothing(NeuroAnalyzer._fiff_decode(0, UInt8[0x00]))
@test isnothing(NeuroAnalyzer._fiff_decode(3, UInt8[]))
# Julian day 2451545 = 2000-01-01
@test NeuroAnalyzer._fiff_decode(6, bebytes(Int32, [2451545])) ==
      NeuroAnalyzer.Date(2000, 1, 1)
# old_pack: offset, scale, Int16 values
@test NeuroAnalyzer._fiff_decode(
    23,
    vcat(bebytes(Float32, [1.0, 2.0]), bebytes(Int16, [3, -1])),
) == [7.0, -1.0]
# dig_point: kind, ident, r
@test NeuroAnalyzer._fiff_decode(
    33,
    vcat(bebytes(Int32, [1, 2]), bebytes(Float32, [0.5, -0.5, 0.25])),
) ==
      (1, 2, 0.5, -0.5, 0.25)
# coord_trans: rotation (row-major), translation and their inverses
ct = NeuroAnalyzer._fiff_decode(
    35,
    vcat(
        bebytes(Int32, [1, 4]),
        bebytes(
            Float32,
            [0, -1, 0, 1, 0, 0, 0, 0, 1, 1, 2, 3, 0, 1, 0, -1, 0, 0, 0, 0, 1, -2, 1, -3],
        ),
    ),
)
@test ct[1:2] == (1, 4)
@test ct[3] == [0.0 -1 0; 1 0 0; 0 0 1]
@test ct[4] == [1.0, 2, 3]
@test ct[3] * ct[5] ≈ [1.0 0 0; 0 1 0; 0 0 1]
# ch_info: 96 bytes
chi = NeuroAnalyzer._fiff_decode(
    30,
    vcat(bebytes(Int32, [1, 2, 1]), bebytes(Float32, [1.0, 2.0]),
        bebytes(Int32, [3012]), bebytes(Float32, collect(1:12)),
        bebytes(Int32, [201, -15]), UInt8.(collect("MEG 0113")), zeros(UInt8, 8)),
)
@test chi.kind == 1 && chi.coil_type == 3012 && chi.cal == 2.0
@test chi.loc == collect(1.0:12)
@test chi.ch_name == "MEG 0113"
@test isnothing(NeuroAnalyzer._fiff_decode(30, zeros(UInt8, 10)))
# dense matrix (C order, dims stored reversed): 2 × 3
dm = vcat(bebytes(Int32, 1:6), bebytes(Int32, [3, 2]), bebytes(Int32, [2]))
@test NeuroAnalyzer._fiff_matrix(NeuroAnalyzer._FIFFT_MATRIX | 3, dm) == [1 2 3; 4 5 6]
@test NeuroAnalyzer._fiff_decode(NeuroAnalyzer._FIFFT_MATRIX | 3, dm) == [1 2 3; 4 5 6]
@test_throws ArgumentError NeuroAnalyzer._fiff_matrix(
    NeuroAnalyzer._FIFFT_MATRIX | 3,
    vcat(bebytes(Int32, 1:2), bebytes(Int32, [3, 2]), bebytes(Int32, [2])),
)
# sparse CCS: [1 0 0; 0 0 2] = values, row indices, column pointers, (nnz, nrow, ncol), ndim
sm = vcat(
    bebytes(Float64, [1, 2]),
    bebytes(Int32, [0, 1]),
    bebytes(Int32, [0, 1, 1, 2]),
    bebytes(Int32, [2, 2, 3]),
    bebytes(Int32, [2]),
)
@test NeuroAnalyzer._fiff_matrix(
    NeuroAnalyzer._FIFFT_MATRIX | NeuroAnalyzer._FIFFT_SPARSE_CCS | 5,
    sm,
) ==
      [1.0 0 0; 0 0 2]
# sparse RCS: same matrix = values, column indices, row pointers
sm = vcat(
    bebytes(Float64, [1, 2]),
    bebytes(Int32, [0, 2]),
    bebytes(Int32, [0, 1, 2]),
    bebytes(Int32, [2, 2, 3]),
    bebytes(Int32, [2]),
)
@test NeuroAnalyzer._fiff_matrix(
    NeuroAnalyzer._FIFFT_MATRIX | NeuroAnalyzer._FIFFT_SPARSE_RCS | 5,
    sm,
) ==
      [1.0 0 0; 0 0 2]
# FIFF tag stream: block_start(meas_info), nchan = 3, block_end; the last tag has next = -1
fiff_tag(kind, dt, data, nxt = 0) =
    vcat(bebytes(Int32, [kind, dt, length(data), nxt]), data)
fio = IOBuffer(
    vcat(
        fiff_tag(104, 3, bebytes(Int32, [101])),
        fiff_tag(200, 3, bebytes(Int32, [3])),
        fiff_tag(105, 3, bebytes(Int32, [101]), -1),
    ),
)
k, dt_tmp, sz, d_tmp, nxt = NeuroAnalyzer._read_fiff_tag(fio)
@test (k, dt_tmp, sz, nxt) == (104, 3, 4, 0)
@test NeuroAnalyzer._i32i64(d_tmp) == 101
@test_throws EOFError NeuroAnalyzer._read_fiff_tag(IOBuffer(UInt8[0x00, 0x01]))
fd, fb, finst = NeuroAnalyzer._create_fiff_block(fio)
# columns: position, kind, data type, size, block level, block type
@test fb[:, 2] == [104, 200, 105]
@test fb[:, 1] == [0, 20, 40]
@test fb[:, 5] == [2, 2, 2]
@test fb[:, 6] == [101, 101, 101]
@test finst == [1, 1, 1]
@test NeuroAnalyzer._i32i64(fd[2]) == 3
# tags that are not read
fd2, fb2, _ = NeuroAnalyzer._create_fiff_block(fio, [200])
@test isempty(fd2[2]) && fd2[[1, 3]] == fd[[1, 3]]
@test fb2 == fb
# (truncated file)
@test_throws EOFError NeuroAnalyzer._read_fiff_tag(IOBuffer(fiff_tag(200, 3, bebytes(Int32, [3]))[1:18]), [200])
bidx, btypes = NeuroAnalyzer._get_blocks(fb)
@test bidx == [[1, 2, 3]]
@test btypes == [101]
fobj = Any[(1, "nchan", "meas_info", 3), (2, "ch_info", "meas_info", :a),
    (3, "ch_info", "meas_info", :b),
    (4, "nchan", "raw_data", 9)]
pk = NeuroAnalyzer._pack_fiff_blocks(fobj, "meas_info", ["nchan", "ch_info", "sfreq"])
@test pk[:nchan] == 3
@test pk[:ch_info_1] == :a && pk[:ch_info_2] == :b
@test isnothing(pk[:sfreq])
tree_out = mktemp() do path, io
    redirect_stdout(io) do
        NeuroAnalyzer._fiff_tree(fobj)
        return NeuroAnalyzer._view_fiff_block(fb)
    end
    flush(io)
    return read(path, String)
end
@test occursin("meas_info - nchan", tree_out)
@test occursin("200 [nchan]", tree_out)

##
## Create header
##

common =
    (data_type = "x", file_name = "f", file_type = "t", recording = "r",
        recording_date = "d", recording_time = "12.30.00",
        channel_type = ["a"],
        channel_order = [1], clabels = ["a"], units = ["u"], sampling_rate = 100,
        bad_channels = [false])
c_tmp = NeuroAnalyzer._common_recording_fields(; common...)
@test c_tmp[:label] == ["a"] && c_tmp[:sampling_rate] == 100 &&
      c_tmp[:bad_channel] == [false]
for f in (NeuroAnalyzer._create_recording_seeg, NeuroAnalyzer._create_recording_ecog,
    NeuroAnalyzer._create_recording_eeg_like)
    local r_tmp =
        f(; common..., reference = "a", transducers = ["t"], prefiltering = ["p"],
            line_frequency = 50, gain = [1.0])
    @test r_tmp[:reference] == "a" && r_tmp[:gain] == [1.0] && !haskey(r_tmp, :epoch_id)
end
for f in (NeuroAnalyzer._create_recording_sensors, NeuroAnalyzer._create_recording_eda,
    NeuroAnalyzer._create_recording_tpt, NeuroAnalyzer._create_recording_prefiltered)
    local r_tmp = f(; common..., prefiltering = ["HP: 0.5 Hz; LP: 30 Hz"])
    @test r_tmp[:lowpass] == [30.0] && r_tmp[:highpass] == [0.5] && r_tmp[:data_type] == "x"
    @test !haskey(r_tmp, :prefiltering)
end
# all data types: low-pass and high-pass frequency of each channel (no filter: Nyquist, 0)
@test c_tmp[:lowpass] == [50.0] && c_tmp[:highpass] == [0.0]
P = NeuroAnalyzer._prefilter_freqs
@test P("HP:0.1Hz LP:70Hz N:50Hz", 256) == (70.0, 0.1)
@test P("HP:0,18Hz LP:104,0Hz", 256) == (104.0, 0.18)
@test P("HP: DC; LP: 500 Hz", 256) == (128.0, 0.0)
@test P("LP: 0.0 Hz; HP: 0.0 Hz", 256) == (128.0, 0.0)
@test P("No filtering", 256) == (128.0, 0.0)
@test P("HP: n/a, LP: 4 Hz", 256) == (4.0, 0.0)
@test P("HP: 0.3 s", 256)[2] ≈ 1 / (2π * 0.3)
@test P("LowPass: 35 Hz HighPass: 0.5 Hz", 256) == (35.0, 0.5)
# objects saved before v0.26.12: :prefiltering → :lowpass, :highpass
rec_old = Dict{Symbol, Any}(:label => ["a", "b"], :sampling_rate => 200,
    :prefiltering => ["HP: 1 Hz", ""])
NeuroAnalyzer._rec_filters!(rec_old)
@test rec_old[:lowpass] == [100.0, 100.0] && rec_old[:highpass] == [1.0, 0.0]
@test rec_old[:notch] == [Float64[], Float64[]]
@test !haskey(rec_old, :prefiltering)
# notch frequencies
N = NeuroAnalyzer._prefilter_notch
@test N("HP:0.1Hz LP:70Hz N:50Hz", 256) == [50.0]
@test N("LP: 100 Hz; HP: 0.1 Hz; N: 60.0 Hz", 256) == [60.0]
@test N("Notch: 50 Hz, Notch: 100 Hz", 256) == [50.0, 100.0]
@test N("No filtering", 256) == Float64[] && N("N: 0 Hz", 256) == Float64[]
@test N("N: 200 Hz", 256) == Float64[]
@test c_tmp[:notch] == [Float64[]]
rec_old = Dict{Symbol, Any}(
    :label => ["a"],
    :sampling_rate => 200,
    :prefiltering => ["HP:0.1Hz N:50Hz"],
)
NeuroAnalyzer._rec_filters!(rec_old)
@test rec_old[:notch] == [[50.0]]
r_tmp = NeuroAnalyzer._create_recording_nirs(; common..., wavelengths = [760.0, 850.0],
    wavelength_index = [1],
    optode_pairs = [1 1], src_labels = ["S1"], det_labels = ["D1"],
    opt_labels = ["S1", "D1"])
@test r_tmp[:wavelengths] == [760.0, 850.0] && r_tmp[:optode_labels] == ["S1", "D1"]
r_tmp = NeuroAnalyzer._create_recording_mep(; common..., stimulation_intensity = [50],
    coil_type = ["c"],
    stimulation_sample = [10], markers_pos = [1], markers_neg = [2])
@test r_tmp[:stimulation_intensity] == [50]
# MEG: time separator normalized, geometry validated
r_tmp =
    NeuroAnalyzer._create_recording_meg(; common..., reference = "", prefiltering = [""],
        line_frequency = 50,
        magnetometers = [1], gradiometers = Int64[], coil_type = [""],
        ssp_labels = String[], ssp_channels = Bool[],
        ssp_data = zeros(0, 0), first_time = 1.5)
@test r_tmp[:recording_time] == "12:30:00"
@test r_tmp[:first_time] == 1.5 && r_tmp[:sss] == false
@test_throws ArgumentError NeuroAnalyzer._create_recording_meg(; common..., reference = "",
    prefiltering = [""],
    line_frequency = 50, magnetometers = [1], gradiometers = Int64[], coil_type = [""],
    ssp_labels = String[],
    ssp_channels = Bool[], ssp_data = zeros(0, 0), coil_loc = zeros(2, 12))
@test_throws ArgumentError NeuroAnalyzer._create_recording_meg(; common..., reference = "",
    prefiltering = [""],
    line_frequency = 50, magnetometers = [1], gradiometers = Int64[], coil_type = [""],
    ssp_labels = String[],
    ssp_channels = Bool[], ssp_data = zeros(0, 0), head_origin = [0.0])

##
## Locations
##

@test NeuroAnalyzer._sph_distance_cart(0, 0, 0, 3, 4, 0) == 5.0
# same point → 0; antipodal points on the unit sphere → 2
@test NeuroAnalyzer._sph_distance_sph(1, 30, 20, 1, 30, 20) ≈ 0 atol = 1e-6
@test NeuroAnalyzer._sph_distance_sph(1, 0, 0, 1, 180, 0) ≈ 2
@test NeuroAnalyzer._xyz2r(1, 2, 2) == 3.0
@test NeuroAnalyzer._wrap180([190, -190, 180, 0]) == [-170, 170, -180, 0]
xs, ys, zs = NeuroAnalyzer._sph2cart_raw([1.0], [90.0], [0.0])
@test [xs[1], ys[1], zs[1]] ≈ [0, 1, 0] atol = 1e-12
r_tmp, th_tmp, ph_tmp = NeuroAnalyzer._cart2sph_raw([0.0, 0.0], [1.0, 0.0], [0.0, 0.0])
@test r_tmp == [1.0, 0.0] && th_tmp ≈ [90.0, 0.0] && ph_tmp == [0.0, 0.0]
# round trip spherical → Cartesian → spherical through an identity transformation
lt = DataFrame(
    :loc_radius_sph => [1.0, 0.8],
    :loc_theta_sph => [45.0, -120.0],
    :loc_phi_sph => [10.0, -30.0],
)
r_tmp, th_tmp, ph_tmp = NeuroAnalyzer._sph_transform(lt, (x, y, z) -> (x, y, z))
@test r_tmp ≈ lt.loc_radius_sph && th_tmp ≈ lt.loc_theta_sph && ph_tmp ≈ lt.loc_phi_sph
# a 90° rotation about z shifts the horizontal angle
r_tmp, th_tmp, ph_tmp = NeuroAnalyzer._sph_transform(lt, (x, y, z) -> (-y, x, z))
@test th_tmp ≈ [135.0, -30.0] && ph_tmp ≈ lt.loc_phi_sph
@test NeuroAnalyzer._has_locs(e10) === nothing
e_tmp = deepcopy(e10)
e_tmp.locs = NeuroAnalyzer._initialize_locs()
@test_throws ArgumentError NeuroAnalyzer._has_locs(e_tmp)
NeuroAnalyzer._initialize_locs!(e_tmp)
@test nrow(e_tmp.locs) == length(
    get_channel(
        e10;
        type = [
            "meg",
            "grad",
            "mag",
            "eeg",
            "ecog",
            "seeg",
            "ieeg",
            "nirs_int",
            "nirs_od",
            "eog",
            "ref",
        ],
    ),
)
@test all(e_tmp.locs[!, :loc_x] .== 0)
@test NeuroAnalyzer._check_ch_locs([1, 2], ["Fp1", "Fp2"], ["Fp1", "Fp2"]) === nothing
@test_throws ArgumentError NeuroAnalyzer._check_ch_locs(3, ["Fp1", "Fp2"], ["Fp1"])
@test_throws ArgumentError NeuroAnalyzer._check_ch_locs(2, ["Fp1", "Fp2"], ["Fp1"])
@test_throws ArgumentError NeuroAnalyzer._check_ch_locs(Int64[], ["Fp1"], ["Fp1"])
@test NeuroAnalyzer._check_locs_cols(e10.locs) === nothing
@test_throws ArgumentError NeuroAnalyzer._check_locs_cols(DataFrame(:label => ["a"]))
lbl1 = labels(e10)[1]
@test NeuroAnalyzer._loc_idx(e10, 1) == NeuroAnalyzer._find_bylabel(e10.locs, lbl1)
@test NeuroAnalyzer._loc_idx(e10, [lbl1]) == [NeuroAnalyzer._find_bylabel(e10.locs, lbl1)]
@test NeuroAnalyzer._idx2lab(e10, 1) == lbl1
@test NeuroAnalyzer._idx2lab(e10, [lbl1]) == [lbl1]
@test NeuroAnalyzer._ch_locs(e10, [1, 2])[!, :label] == labels(e10)[1:2]
@test NeuroAnalyzer._ch_locs(e10, labels(e10)[1:2]) == NeuroAnalyzer._ch_locs(e10, [1, 2])
@test NeuroAnalyzer._find_bylabel(e10.locs, "no_such_label") == Int64[]
@test NeuroAnalyzer._find_bylabel(e10.locs, ["FP2", "no_such_label"]) ==
      [NeuroAnalyzer._find_bylabel(e10.locs, "Fp2")]
@test_throws ArgumentError NeuroAnalyzer._find_bylabel(DataFrame(:a => [1]), "a")
lr = DataFrame(:label => ["a"], :loc_radius => [1.234], :loc_theta => [1.236],
    :loc_x => [0.111],
    :loc_y => [0.0], :loc_z => [0.0], :loc_radius_sph => [1.0],
    :loc_theta_sph => [1.005],
    :loc_phi_sph => [0.0])
NeuroAnalyzer._locs_round!(lr)
@test lr[1, :loc_radius] == 1.23 && lr[1, :loc_theta] == 1.24 && lr[1, :loc_x] == 0.11
e_tmp = deepcopy(e10)
e_tmp.locs[1, :loc_x] = 0.123456
NeuroAnalyzer._locs_round!(e_tmp)
@test e_tmp.locs[1, :loc_x] == 0.12
@test NeuroAnalyzer._locs_round(e10)[1, :loc_y] == round(e10.locs[1, :loc_y]; digits = 2)
lnan = DataFrame(:a => [NaN, 1.0], :b => ["x", "y"])
NeuroAnalyzer._locs_remove_nans!(lnan)
@test lnan[!, :a] == [0.0, 1.0]
@test_throws ArgumentError NeuroAnalyzer._locs_remove_nans(DataFrame())
# min-max normalization of all axes jointly: the largest |coordinate| maps to ±1
# (locations scaled to mm first, as imported coordinates keep their original units)
e_mm = deepcopy(e10)
e_mm.locs[!, [:loc_x, :loc_y, :loc_z]] .*= 85
e_tmp = NeuroAnalyzer._locs_norm(e_mm)
@test maximum(abs, Matrix(e_tmp.locs[!, [:loc_x, :loc_y, :loc_z]])) ≈ 1
@test e_mm.locs != e_tmp.locs
lnan = copy(e_mm.locs)
NeuroAnalyzer._locs_norm!(lnan)
@test lnan == NeuroAnalyzer._locs_norm(e_mm.locs)
# normalizing again changes nothing
NeuroAnalyzer._locs_norm!(e_tmp)
@test Matrix(e_tmp.locs[!, [:loc_x, :loc_y, :loc_z]]) ≈
      Matrix(NeuroAnalyzer._locs_norm(e_mm).locs[!, [:loc_x, :loc_y, :loc_z]])
# _locs_unit(): unit-sphere copy for plots / interpolation, independent of the units
lu = NeuroAnalyzer._locs_unit(e_mm.locs)
@test maximum(sqrt.(lu.loc_x .^ 2 .+ lu.loc_y .^ 2 .+ lu.loc_z .^ 2)) ≈ 1
@test Matrix(lu[!, 2:end]) ≈ Matrix(NeuroAnalyzer._locs_unit(e10.locs)[!, 2:end])
# stored locations are not modified
@test e_mm.locs.loc_x ≈ 85 .* e10.locs.loc_x
# a subset of an already scaled montage is not re-scaled
lu_sub = lu[1:3, :]
@test NeuroAnalyzer._locs_unit(lu_sub) === lu_sub
# topographic interpolation does not depend on the units of the locations
# (channels without a position, i.e. at the origin, excluded: coincident points are ill-posed)
has_loc =
    findall(i -> any(!iszero, e10.locs[i, [:loc_x, :loc_y, :loc_z]]), 1:nrow(e10.locs))
s_tmp = collect(1.0:length(has_loc))
@test plinterpolate(
    s_tmp;
    locs = e_mm.locs[has_loc, :],
    ch = 1,
    cart = true,
    ifactor = 20,
).int_s ≈
      plinterpolate(s_tmp; locs = e10.locs[has_loc, :], ch = 1, cart = true, ifactor = 20).int_s

##
## Interpolation
##

# Shepard and nearest-neighbor interpolators reproduce the data at the data points
for im in (:sh, :nn)
    local itp =
        NeuroAnalyzer._interpolator(im, [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 2.0, 3.0])
    @test itp([1.0], [0.0])[1] ≈ 2.0
end
# natural neighbour interpolators reproduce the data at the data points and
# evaluate several points at once
lx = [0.0, 1.0, 0.0, 1.0, 0.5, 0.2, 0.8]
ly = [0.0, 0.0, 1.0, 1.0, 0.5, 0.7, 0.3]
lv = lx .+ 2 .* ly
for im in (:sib, :sib1, :lap, :far, :hiy, :tri)
    local itp = NeuroAnalyzer._interpolator(im, lx, ly, lv)
    @test itp([1.0, 0.5], [0.0, 0.5]) ≈ [1.0, 1.5]
end
# spherical spline (almost) reproduces the data at the data points
itp = NeuroAnalyzer._interpolator(:sph, lx, ly, lv)
@test isapprox(itp(lx, ly), lv; atol = 1e-3)
# the vertex maps to the top of the sphere, r = 1 to the equator
@test NeuroAnalyzer._xy2sph([0.0, 1.0], [0.0, 0.0]) ≈ [0.0 0.0 1.0; 1.0 0.0 0.0] atol =
    1e-12
@test_throws ArgumentError NeuroAnalyzer._interpolator(:x, [0.0], [0.0], [1.0])
s, x, y = NeuroAnalyzer._interpolate2d(rand(10), rand(10), rand(10), 50)
@test size(s) == (50, 50) && x[1] == -1.2 && x[end] == 1.2
# grid is not rounded, so dense grids have no duplicate coordinates
s, x, y = NeuroAnalyzer._interpolate2d(rand(10), rand(10), rand(10), 500, :sib)
@test size(s) == (500, 500) && allunique(x) && !any(isnan, s)
@test_throws ArgumentError NeuroAnalyzer._interpolate2d(rand(3), rand(3), rand(3), 0)

##
## Plot helpers
##

@test NeuroAnalyzer._ylims([-3.2, 5.7]) == (-6, 6)
@test NeuroAnalyzer._ylims([0.0, 4.2]) == (-4, 4)
@test NeuroAnalyzer._ylims(zeros(3)) == (-1.0, 1.0)
@test NeuroAnalyzer._ylims([-150.456, 20.0]) == (-151, 151)
@test NeuroAnalyzer._log_flim([0.0, 1.0, 2.0], (0, 2), :lin) == (0, 2)
@test NeuroAnalyzer._log_flim([0.0, 1.0, 2.0], (0, 2), :log) == (1.0, 2)
@test_throws ArgumentError NeuroAnalyzer._log_flim([-1.0, 0.0], (0, 2), :log)
@test NeuroAnalyzer._trace_colors(3; mono = false, black = true) == fill(:black, 3)
@test length(NeuroAnalyzer._trace_colors(4; mono = true, black = false)) == 4
@test NeuroAnalyzer._bernstein(1, 2; steps = 3) ≈ [0.0, 0.5, 0.0]
# quadratic Bézier: the curve passes through the end points, midpoint = (P0 + 2 P1 + P2) / 4
bx, by = NeuroAnalyzer._bernstein_poly([0, 1, 2], [0, 2, 0]; steps = 3)
@test bx ≈ [0.0, 1.0, 2.0] && by ≈ [0.0, 1.0, 0.0]
@test_throws ArgumentError NeuroAnalyzer._bernstein_poly([0, 1], [0])
# Catmull-Rom spline passes through every input point
sp_tmp = NeuroAnalyzer._smooth_path([0.0, 1.0, 2.0], [0.0, 1.0, 0.0]; n = 4)
@test length(sp_tmp) == 9
@test Tuple(sp_tmp[1]) == (0.0f0, 0.0f0) && Tuple(sp_tmp[5]) == (1.0f0, 1.0f0) &&
      Tuple(sp_tmp[9]) == (2.0f0, 0.0f0)
dp = NeuroAnalyzer.DIPOLE([1.0 2.0 3.0], [1.0 2.0; 3.0 4.0; 5.0 6.0], [0.9], zeros(3), 1.0)
# show(DIPOLE)
@test repr(dp) == "DIPOLE(fixed, 2 time points, GOF 0.9)"
@test occursin("position: [1.0, 2.0, 3.0]", repr(MIME("text/plain"), dp))
@test occursin("moment magnitude: 5.92–7.48", repr(MIME("text/plain"), dp))
dpm = NeuroAnalyzer.DIPOLE([0.0 0 1; 0 0 2], ones(3, 2), [0.8, 0.9], zeros(3), 1.0)
@test repr(dpm) == "DIPOLE(moving, 2 time points, GOF 0.8–0.9)"
@test occursin("GOF: 0.8–0.9 (mean 0.85)", repr(MIME("text/plain"), dpm))
@test occursin("moment: [1.0, 2.0, 2.0] (magnitude 3.0)", repr(MIME("text/plain"), NeuroAnalyzer.DIPOLE((0, 0, 0), (1, 2, 2))))
@test NeuroAnalyzer._dipole_at(dp, 2) == ([1.0, 2.0, 3.0], [2.0, 4.0, 6.0])
@test_throws ArgumentError NeuroAnalyzer._dipole_at(dp, 3)
# head outline (circle, nose, two ears) and fiducial labels
fig = NeuroAnalyzer.GLMakie.Figure()
ax = NeuroAnalyzer.GLMakie.Axis(fig[1, 1])
NeuroAnalyzer._draw_head_outline!(ax)
@test length(ax.scene.plots) == 4
# :xz is seen from behind: IN, LPA and RPA (no NAS)
NeuroAnalyzer._draw_head_labels!(ax; plane = :xz)
@test length(ax.scene.plots) == 7
@test_throws ArgumentError NeuroAnalyzer._draw_head_labels!(ax; plane = :ab)
@test NeuroAnalyzer._main_axis(fig) === ax
# legend outside the plot, with an inset above it
NeuroAnalyzer.GLMakie.lines!(ax, 1:3, 1:3; label = "a")
NeuroAnalyzer._side_legend!(fig, ax)
@test NeuroAnalyzer._side_layout(fig) isa NeuroAnalyzer.GLMakie.GridLayout
@test count(c -> c isa NeuroAnalyzer.GLMakie.Legend, fig.content) == 1
NeuroAnalyzer._figure_inset!(
    fig,
    NeuroAnalyzer.GLMakie.Figure(; size = (50, 40));
    width = 25,
)
@test count(c -> c isa NeuroAnalyzer.GLMakie.Axis, fig.content) == 2
@test NeuroAnalyzer._fit_side_legend!(fig) === nothing
@test_throws ArgumentError NeuroAnalyzer._figure_inset!(
    fig,
    NeuroAnalyzer.GLMakie.Figure();
    pos = :x,
)
fig = NeuroAnalyzer.GLMakie.Figure()
NeuroAnalyzer.GLMakie.Axis(fig[1, 1])
NeuroAnalyzer._ch_locs_inset!(fig, e10, [1, 2], [:red, :blue]; pos = :rt)
@test count(c -> c isa NeuroAnalyzer.GLMakie.Axis, fig.content) == 2

##
## Misc
##

@test NeuroAnalyzer._locs_norm_scale([1.0 -3.0; 2.0 0.5]) == 3.0
@test NeuroAnalyzer._locs_norm_scale(zeros(2, 3)) == 1.0
# all-zero locations stay at the origin
@test NeuroAnalyzer._locs_norm([0.0, 0.0], [0.0, 0.0]) == ([0.0, 0.0], [0.0, 0.0])
# scale only: the origin is kept (an asymmetric layout is not shifted)
xn, yn = NeuroAnalyzer._locs_norm([0.0, 1.0, 2.0], [0.0, 0.5, 0.0])
@test xn == [0.0, 0.5, 1.0] && yn == [0.0, 0.25, 0.0]
ax = NeuroAnalyzer.GLMakie.Axis(NeuroAnalyzer.GLMakie.Figure()[1, 1])
@test NeuroAnalyzer._style_axis!(ax) === ax
@test ax.titlesize[] == 18 && ax.xticklabelsize[] == 12

rng_ps = NeuroAnalyzer.Random.MersenneTwister(1)
s_ps = 10 .* randn(rng_ps, 4, 10_000)
sc_ps = NeuroAnalyzer._plot_scale(s_ps)
@test isapprox(sc_ps, 60; rtol = 0.05)
# a large artifact and a flat channel do not change the scale
s_ps[1, 100:110] .= 1e4
@test isapprox(NeuroAnalyzer._plot_scale(vcat(s_ps, zeros(1, 10_000))), sc_ps; rtol = 0.01)
@test NeuroAnalyzer._plot_scale(zeros(3, 100)) == 1.0
# frequent large peaks on a flat baseline (e.g. accelerometer): the peaks fit in the row
s_pk = zeros(2, 1000)
s_pk[:, 1:20:end] .= 5.0
@test NeuroAnalyzer._plot_scale(s_pk) ≈ 6.0
# centers: the median for symmetric signals, the middle of the range for one-sided peaks
@test NeuroAnalyzer._plot_center(s_pk) ≈ [2.5; 2.5;;]
@test abs(NeuroAnalyzer._plot_center(10 .* randn(rng_ps, 1, 10_000))[1]) < 1
@test NeuroAnalyzer._plot_scale([1.0 NaN 2.0 3.0]) > 0

true

##
## Faster helpers: the same results as the definitions
##

rng_f = Random.Xoshiro(1)

s_f = round.(randn(rng_f, 1000); digits = 1)
@test NeuroAnalyzer._zeros(s_f) == count(!=(0), diff(sign.(s_f)))
@test NeuroAnalyzer._zeros([1.0, NaN, 1.0]) == 2
@test NeuroAnalyzer._split(@view(s_f[1:100]); wlen = 30, wstep = 25) ==
      [s_f[1:30], s_f[26:55], s_f[51:80], s_f[76:100]]
@test NeuroAnalyzer._fsplit(s_f[1:100]; wlen = 30, wstep = 25) ==
      [s_f[1:30], s_f[26:55], s_f[51:80]]
# steps larger than the window
@test NeuroAnalyzer._window_indices(10, 2, 5, false) == [1 2; 6 7]
@test NeuroAnalyzer._window_indices(11, 2, 5, false) == [1 2; 6 7; 11 11]

m_f = randn(rng_f, 5, 5, 3)
m_ref = cat((x + x' - NeuroAnalyzer.Diagonal(x) for x in eachslice(m_f; dims = 3))...; dims = 3)
@test NeuroAnalyzer._copy_lt2ut(m_f[:, :, 1]) == m_ref[:, :, 1]
@test NeuroAnalyzer._copy_lt2ut(copy(m_f)) == m_ref
c_f = randn(rng_f, ComplexF64, 4, 4)
@test NeuroAnalyzer._copy_lt2ut(c_f) == c_f + c_f' - NeuroAnalyzer.Diagonal(c_f)
# the 2-D method does not modify its argument
m2_f = copy(m_f[:, :, 1])
NeuroAnalyzer._copy_lt2ut(m2_f)
@test m2_f == m_f[:, :, 1]

# overlapping epochs, unsorted markers: markers are listed in the order of the table
mrk_f = DataFrame(
    :type => fill("stim", 4),
    :start => [0.5, 0.1, 0.3, 5.0], # samples 6, 2, 4 and 51
    :length => zeros(4),
    :value => ["a", "b", "c", "d"],
    :channel => [String[] for _ = 1:4],
)
d_f = randn(rng_f, 2, 20, 1)
ep_f, mrk_e = NeuroAnalyzer._make_epochs_bymarkers(
    d_f;
    marker = "",
    markers = mrk_f,
    marker_start = [-1, 1, 3, 13, 14],
    offset = 0,
    ep_len = 8,
    fs = 10,
)
@test ep_f == cat(d_f[:, 1:8, 1], d_f[:, 3:10, 1], d_f[:, 13:20, 1]; dims = 3)
@test mrk_e[!, :value] == ["a", "b", "c", "a", "c"]
@test_throws DimensionMismatch NeuroAnalyzer._make_epochs_bymarkers(
    randn(rng_f, 2, 20, 2);
    marker = "",
    markers = mrk_f,
    marker_start = [1],
    offset = 0,
    ep_len = 8,
    fs = 10,
)

# markers before the first epoch, at its ends and after the last epoch
o_f = deepcopy(e10)
tps_f = NeuroAnalyzer._epochs_tps(o_f)
t_f = [tps_f[1, 2], tps_f[2, 2], (tps_f[2, 1] + tps_f[1, 2]) / 2, -1.0, tps_f[2, end] + 1, NaN]
o_f.markers = DataFrame(
    :type => fill("stim", 6),
    :start => t_f,
    :length => zeros(6),
    :value => fill("x", 6),
    :channel => [String[] for _ = 1:6],
)
@test NeuroAnalyzer._markers_epochs(o_f) == [2, 2, 0, 0, 0, 0]

# peak-to-peak amplitude: NaN is neither above nor below the threshold, bad channels are ignored
o_f = deepcopy(e10)
o_f.data .= randn(rng_f, size(o_f.data))
eeg_f = findall(==("eeg"), o_f.header.recording[:channel_type])
o_f.header.recording[:bad_channel] .= false
o_f.header.recording[:bad_channel][eeg_f[2]] = true
o_f.data[eeg_f[1], 5, 2] = 1000
o_f.data[eeg_f[2], 5, 3] = 1000
o_f.data[eeg_f[1], :, 4] .= 0
o_f.data[eeg_f[1], 5, 5] = 1000
o_f.data[eeg_f[1], 6, 5] = NaN
@test NeuroAnalyzer._ptp_bad_epochs(o_f, Dict("eeg" => 500), Dict("eeg" => 0.1)) ==
      (ep = [2, 4], n_reject = 1, n_flat = 1)
@test isequal(
    NeuroAnalyzer._ptp(o_f.data, eeg_f),
    dropdims(
        maximum(o_f.data[eeg_f, :, :]; dims = 2) .- minimum(o_f.data[eeg_f, :, :]; dims = 2);
        dims = 2,
    ),
)

# differences between samples
@test NeuroAnalyzer._seg_diff(e10, [3, 1], true) == diff(e10.data[[3, 1], :, :]; dims = 2)
o_f = deepcopy(eeg)
o_f.markers = DataFrame(
    :type => ["BAD"], :start => [1.0], :length => [0.5], :value => [""], :channel => [String[]],
)
bad_f = NeuroAnalyzer._bad_samples(o_f, 1:2)
@test any(bad_f)
@test NeuroAnalyzer._seg_diff(o_f, 1:2, true) ==
      diff(o_f.data[1:2, :, :]; dims = 2)[:, .!bad_f[1:(end - 1)] .& .!bad_f[2:end], :]
@test NeuroAnalyzer._seg_diff(o_f, 1:2, false) == diff(o_f.data[1:2, :, :]; dims = 2)

# repeated labels: the first match; unknown labels: the first one is reported
@test NeuroAnalyzer._ch_idx(["a", "b", "a", "c"], ["c", "a", "c"]) == [4, 1]
@test_throws "x does not match" NeuroAnalyzer._ch_idx(["a", "b"], ["a", "x", "y"])
@test_throws "x does not match" NeuroAnalyzer._ch_idx(["a", "b"], "x")
@test NeuroAnalyzer._find_bylabel(DataFrame(:label => ["A", "b", "a"]), ["B", "x", "a"]) ==
      [2, 1]

# annotations padded with zeros
df_f = NeuroAnalyzer._a2df(["+0\x14\x14\0\0\0+1\x14BAD x\x14y\x14\0\0", "\0\0", "+2\x14y\x14\0"])
@test df_f[!, :value] == ["BAD x", "y", "y"]
@test df_f[!, :type] == ["BAD", "annotation", "annotation"]

# plot scale and center: rows with NaN and without finite values
p_f = randn(rng_f, 4, 1000)
p_f[2, 3] = NaN
p_f[3, :] .= NaN
fin_f = [filter(isfinite, r) for r in eachrow(p_f)]
q_f(x, p) = isempty(x) ? 0.0 : NeuroAnalyzer.quantile(x, p)
cen_f = [(q_f(x, 0.01) + q_f(x, 0.99)) / 2 for x in fin_f]
p_old = copy(p_f)
@test NeuroAnalyzer._plot_center(p_f) == reshape(cen_f, :, 1)
sc_f = NeuroAnalyzer._plot_scale(p_f[[1, 2, 4], :])
@test NeuroAnalyzer._plot_scale(p_f) == sc_f
@test isequal(p_f, p_old)
p_g = copy(p_f)
@test NeuroAnalyzer._plot_scale_group!(p_g, [true, true, true, false], "eeg", 2) ==
      2 * NeuroAnalyzer._plot_scale(p_f[1:3, :])
@test isequal(p_g[4, :], p_f[4, :])
@test isequal(
    p_g[1:3, :],
    .-(p_f[1:3, :] .- cen_f[1:3]) ./ (2 * NeuroAnalyzer._plot_scale(p_f[1:3, :])),
)
p_g = copy(p_f)
@test isnan(NeuroAnalyzer._plot_scale_group!(p_g, trues(4), "nirs_aux", 1))
rng_1 = q_f(fin_f[1], 0.99) - q_f(fin_f[1], 0.01)
@test p_g[1, :] == .-(p_f[1, :] .- cen_f[1]) ./ (1.2 * rng_1)

# spherical spline matrix: Legendre series, blocks of any size
u_f = randn(rng_f, 70, 3)
u_f ./= sqrt.(sum(abs2, u_f; dims = 2))
function g_ref(x, m, n)
    p0, p1 = 1.0, x
    s = 3 * p1 / 2.0^m
    for k = 2:n
        p0, p1 = p1, ((2k - 1) * x * p1 - (k - 1) * p0) / k
        s += (2k + 1) * p1 / (Float64(k) * (k + 1))^m
    end
    return s / (4π)
end
for (m, n) in ((4, 50), (2, 1), (3, 7))
    @test NeuroAnalyzer._sph_g(u_f, u_f; m = m, n = n) ==
          g_ref.(clamp.(u_f * u_f', -1.0, 1.0), m, n)
end
@test size(NeuroAnalyzer._sph_g(zeros(0, 3), u_f; m = 4, n = 50)) == (0, 70)
