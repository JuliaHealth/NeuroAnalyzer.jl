using CSV
using DataFrames
using GLMakie

rec_dir = mktempdir()

# simulated device: sample k (from 0) is available k / fs s after the first call; `block`: samples
# sent together; the values are k, 1000 + k, ...
function device(fs, nch; block = 1)
    t0 = Ref(NaN)
    k = Ref(0)
    return function ()
        isnan(t0[]) && (t0[] = time())
        time() - t0[] >= (k[] + block - 1) / fs || return nothing
        x = [1000.0 * (c - 1) + k[] + j for c = 1:nch, j = 0:(block - 1)]
        k[] += block
        return nch == 1 && block == 1 ? x[1] : block == 1 ? x[:, 1] : x
    end
end
ramp(n, nch) = [1000.0 * (c - 1) + k for c = 1:nch, k = 0:(n - 1)]
# time of a marker (s): between the beginning and the end of the call that added it (with code
# coverage the first call takes up to 0.3 s: it is compiled)
marker_at(t, t1, t2) = t1 - 0.05 <= t <= t2 + 0.05
# message shown by f()
function shown(f)
    file = tempname()
    v = NA.verbose
    NA.verbose = true
    r = try
        open(io -> redirect_stdout(f, io), file, "w")
    finally
        NA.verbose = v
    end
    return r, read(file, String)
end

@info "Test: recorder()"
file = joinpath(rec_dir, "rec.hdf")
raw = joinpath(rec_dir, "rec.rec")
f = device(200, 3)
r = recorder(
    f; fs = 200, nch = 3, label = ["a", "b", "c"], type = ["eda", "accel", "other"],
    duration = 1.5, file_name = file,
)
# markers: position in the signal according to the clock of the device
t1 = time()
recorder_marker!(r; value = "now")
t2 = time()
@test r isa NA.RECORDER && isfile(raw)
@test occursin("3 channel(s), 200 Hz", string(r))
out = tempname()
open(io -> redirect_stdout(() -> info(r), io), out, "w")
out = read(out, String)
@test occursin("length: 1.5 s", out) && occursin("markers: 1", out)
@test occursin(r"\n b +ACCEL", out)
sleep(1)
# the samples are in the file already during the recording
@test size(NA._rec_read(raw)[2], 2) >= 80
@test_throws ArgumentError recorder(device(1, 1); fs = 1, nch = 1, file_name = file)
wait(r.task)
@test_throws ArgumentError recorder_marker!(r; value = "late")
obj = recorder_stop!(r)
@test_throws ArgumentError recorder_stop!(r)
@test obj.data[:, :, 1] == ramp(300, 3)
@test sr(obj) == 200 && datatype(obj) == "sensors" && obj.time_pts[end] ≈ 299 / 200
@test labels(obj) == ["a", "b", "c"]
@test obj.header.recording[:channel_type] == ["eda", "accel", "other"]
@test obj.header.recording[:unit] == ["μS", "m/s²", ""]
@test obj.markers.type == ["stim"] && obj.markers.value == ["now"]
@test marker_at(obj.markers.start[1], t1 - f.t0[], t2 - f.t0[])
# saved, the files of the recording are deleted
@test readdir(rec_dir) == ["rec.hdf"]
@test load_neuro(file).data == obj.data
@test_throws ArgumentError recorder(device(1, 1); fs = 1, nch = 1, file_name = file)
# blocks of samples, stopped by the user
r = recorder(
    device(1000, 2; block = 10);
    fs = 1000,
    nch = 2,
    file_name = file,
    overwrite = true,
)
sleep(0.7)
obj = recorder_stop!(r)
@test size(obj.data, 2) >= 500 && obj.data[:, :, 1] == ramp(size(obj.data, 2), 2)
@test labels(obj) == ["ch1", "ch2"]
# `do` block; the file is in the folder of the user
withenv("HOME" => rec_dir, "USERPROFILE" => rec_dir) do
    local f = device(50, 1)
    local t1, t2 = NaN, NaN
    local obj = recorder(f; fs = 50, nch = 1, type = "eda", data_type = "eda") do r
        @test startswith(r.file_raw, joinpath(rec_dir, "NeuroAnalyzer", "recordings"))
        sleep(0.3)
        t1 = time()
        recorder_marker!(r; type = "annotation", value = "x, \"y\"")
        t2 = time()
        return sleep(0.3)
    end
    @test datatype(obj) == "eda" && obj.data[1, :, 1] == 0:(size(obj.data, 2) - 1)
    @test obj.markers.value == ["x, \"y\""]
    @test marker_at(obj.markers.start[1], t1 - f.t0[], t2 - f.t0[])
    @test_throws ArgumentError recover_recording()
    # an error in the block: the file is kept
    _, msg = shown() do
        @test_throws ErrorException recorder(device(50, 1); fs = 50, nch = 1) do r
            sleep(0.3)
            recorder_marker!(r; value = "before")
            error("test")
        end
    end
    @test occursin("recover_recording()", msg)
    obj = recover_recording()
    @test size(obj.data, 2) > 10 && obj.markers.value == ["before"]
end
# errors: arguments, source that cannot be read, device disconnected during the recording
for kw in (
    (; fs = 0, nch = 1), (; fs = 1, nch = 0), (; fs = 1, nch = 2, label = ["a"]),
    (; fs = 1, nch = 2, label = ["a", "a"]), (; fs = 1, nch = 1, type = "x"),
    (; fs = 1, nch = 1, duration = -1), (; fs = 1, nch = 1, data_type = "x"),
    (; fs = 1, nch = 1, file_name = "x.edf"),
)
    @test_throws ArgumentError recorder(device(1, 1); kw...)
end
n_files = length(readdir(rec_dir))
@test_throws ErrorException recorder(
    () -> 1; fs = 1, nch = 1, prepare = () -> error("no device"),
    file_name = joinpath(rec_dir, "x.hdf"),
)
f = device(100, 1)
closed = Ref(false)
r = recorder(
    () -> (x = f(); x == 30 ? error("disconnected") : x); fs = 100, nch = 1,
    close = () -> (closed[] = true), file_name = joinpath(rec_dir, "x.hdf"),
)
wait(r.task)
obj, msg = shown(() -> recorder_stop!(r))
@test occursin("disconnected", msg) && closed[]
@test obj.data[1, :, 1] == 0:29
rm(joinpath(rec_dir, "x.hdf"))
# wrong number of channels: an error at the start or, if the first sample comes later, at the end
@test_throws ArgumentError recorder(
    _ -> sleep(0.2), device(100, 2); fs = 100, nch = 3,
    file_name = joinpath(rec_dir, "x.hdf"),
)
@test length(readdir(rec_dir)) == n_files
# the file cannot be written: the samples stay in the memory
r = recorder(device(100, 1); fs = 100, nch = 1, file_name = joinpath(rec_dir, "x.hdf"))
_, msg = shown() do
    sleep(0.7)
    r.file_raw = joinpath(rec_dir, "none", "x.rec")
    return sleep(1.2)
end
@test occursin("continues in the memory", msg)
r.file_raw = joinpath(rec_dir, "x.rec")
obj = recorder_stop!(r)
@test size(obj.data, 2) > 150 && obj.data[1, :, 1] == 0:(size(obj.data, 2) - 1)

@info "Test: recover_recording()"
# a process killed during the recording
file = joinpath(rec_dir, "crash.hdf")
code = """
using NeuroAnalyzer
t0 = NaN; k = 0
f() = (global k, t0; isnan(t0) && (t0 = time()); time() - t0 < k / 100 ? nothing : (k += 1; [k - 1, 1000 + k - 1]))
r = recorder(f; fs = 100, nch = 2, type = "eda", file_name = $(repr(file)))
sleep(0.5)
t1 = time() - t0
recorder_marker!(r; value = "m1")
t2 = time() - t0
println(stdout, "started ", t1, " ", t2); flush(stdout)
sleep(60)
"""
p = open(`$(Base.julia_cmd()) -t 2 --project=$(Base.active_project()) -e $code`)
line = ""
while !startswith(line, "started")
    global line = readline(p)
end
sleep(1.5)
kill(p, Base.SIGKILL)
wait(p)
raw = joinpath(rec_dir, "crash.rec")
@test isfile(raw) && !isfile(file)
obj = recover_recording(raw)
n = size(obj.data, 2)
@test n > 120 && obj.data[:, :, 1] == ramp(n, 2)
@test obj.markers.value == ["m1"]
@test marker_at(obj.markers.start[1], parse.(Float64, split(line)[2:3])...)
@test obj.header.recording[:channel_type] == ["eda", "eda"] && sr(obj) == 100
# the files are kept and protected
@test isfile(raw)
@test_throws ArgumentError recorder(
    device(1, 1); fs = 1, nch = 1, file_name = file, overwrite = true,
)
# the last sample and the last marker are incomplete
x = read(raw)
write(raw, x[1:(end - 5)])
open(io -> write(io, "1.5,sti"), joinpath(rec_dir, "crash_markers.csv"), "a")
obj2 = recover_recording(raw)
@test obj2.data == obj.data[:, 1:(n - 1), :] && obj2.markers.value == ["m1"]
write(raw, x[1:20])
@test_throws ArgumentError recover_recording(raw)
write(raw, "text")
@test_throws ArgumentError recover_recording(raw)

@info "Test: recorder(): time"
# samples sent in packets every 16 ms, 25 samples lost after the sample 1000, clock 0.3% slow
n = 3000
k = [0:999; 1025:(n + 24)]
t = ceil.((k ./ 100 .* 1.003) ./ 0.016) .* 0.016
@test NA._rec_gaps(t, 100) == ([1001], [25])
@test NA._rec_rate(t, 100, 25) ≈ 100 / 1.003 atol = 0.05
h = Dict{String, Any}(
    "sampling_rate" => 100, "data_type" => "sensors", "label" => ["a"],
    "type" => ["other"],
    "unit" => [""], "date" => "2027-01-01T10:20:30",
)
m = @NamedTuple{time::Float64, type::String, value::String}[
    (time = 5 * 1.003, type = "stim", value = "a"),
    (time = 20.25 * 1.003, type = "stim", value = "b"),
    (time = 100.0, type = "stim", value = "late"),
]
obj, msg = shown(() -> NA._rec_object(h, [t'; k'], m))
@test occursin("interrupted 1 time", msg) && !occursin("sampling rate", msg)
@test obj.markers.type == ["stim", "boundary", "stim", "stim"]
@test obj.markers.start ≈ [5, 10, 20, 29.99] atol = 0.02
@test obj.header.recording[:recording_time] == "10:20:30"
# irregular times, but nothing is lost: packets of 0.3 s
@test isempty(NA._rec_gaps(ceil.((0:2999) ./ 100 ./ 0.3) .* 0.3, 100)[1])
_, msg = shown(() -> NA._rec_object(h, [((0:2999) ./ 95)'; (0:2999)'], empty(m)))
@test occursin("measured sampling rate is 95.0 Hz", msg)

@info "Test: plot_cont() of a recording"
r = NA._recorder(() -> nothing; fs = 1000, nch = 4, type = ["eeg", "eeg", "emg", "eda"])
w = NA._rec_window(r; l = 5, record = true)
@test isempty(w.points[]) && occursin("READY", w.lb_status.text[])
x = randn(4, 7000) .* [10, 20, 100, 0.001]
x[1, 5500] = 1000 # a single sample must not be lost
NA._rec_add!(r, x[:, 1:4000], 4.0)
w.refresh!()
@test count(p -> isnan(p[1]), w.points[]) == 4
@test maximum(p -> p[1], filter(p -> !isnan(p[1]), w.points[])) <= 4
NA._rec_marker!(r, "stim", "a", 6.0)
NA._rec_add!(r, x[:, 4001:7000], 7.0)
w.refresh!()
# the second segment, from 5 to 10 s
pts = filter(p -> !isnan(p[1]), w.points[])
@test extrema(p -> p[1], pts) == (5, Float32(6.999))
@test w.ax.limits[][1] == (5, 10) || w.ax.finallimits[].origin[1] ≈ 5
@test length(pts) <= 4 * 2 * 1000
# the label of the marker above the plot
@test any(
    c ->
        c isa GLMakie.Axis && c.xticks[] isa Tuple && c.xticks[][2] == ["stim / a"] &&
        isapprox(c.xticks[][1], [6.0]; atol = 0.01),
    w.fig.content,
)
# positive values point up (reversed axis): the peak of the first channel
@test minimum(p -> p[2], pts) < 0
# noise of a flat signal is not magnified
@test count(p -> abs(p[2] - 4) < 0.02, pts) == 2 * cld(2000, 3) # the last row
fig = plot_cont(r; ch = "eeg", l = 2, gui = false)
@test fig isa GLMakie.Figure
@test NA._live_channels(r, ["ch3", "ch1"]) == [3, 1] &&
      NA._live_channels(r, r"ch[12]") == [1, 2]
@test_throws ArgumentError plot_cont(r; ch = "ch9", gui = false)
@test_throws ArgumentError plot_cont(r; l = 100, gui = false)

@info "Test: eda()"
@test NA._parse_eda_sample("gsr:1.25") == 1.25
@test isnothing(NA._parse_eda_sample("noise"))
@test_throws ArgumentError eda(; duration = 0)
@test_throws ArgumentError eda(; port_name = "none")
r = NA._eda_recorder(
    device(50, 1);
    duration = 1,
    beep = false,
    file_name = joinpath(rec_dir, "eda.hdf"),
)
w = NA._rec_window(r; record = true, l = 1)
# the button starts the recording once
w.bt_record.clicks[] += 1
w.bt_record.clicks[] += 1
timedwait(() -> istaskdone(r.task), 10)
w.refresh!()
@test w.lb_status.text[] == "Status: FINISHED  1 s / 1 s"
obj = recorder_stop!(r)
@test datatype(obj) == "eda" && labels(obj) == ["eda1"] && sr(obj) == 50
@test obj.header.recording[:unit] == ["μS"] && obj.data[1, :, 1] == 0:49
# the window was closed before the recording
closed[] = false
r = NA._eda_recorder(device(50, 1); duration = 1, close = () -> (closed[] = true))
@test_throws ArgumentError recorder_stop!(r)
@test closed[]

@info "Test: recorder() during a test"
r = recorder(device(100, 1); fs = 100, nch = 1, file_name = joinpath(rec_dir, "test.hdf"))
sleep(0.2)
w = test_window(; visible = false) do w
    p = poly!(w.scene, Rect(-10, -10, 20, 20); visible = false)
    s = test_sound!(w; frequency = 500, duration = 0.1, label = "tone")
    test_prepare!(w) do w
        return test_show!(w, p; duration = 0.1, label = "rehearsal")
    end
    for i = 1:3
        test_show!(w, p; duration = 0.3, label = "square $i", sound = s)
        NA._test_key!(w, "space")
        test_show!(w; duration = 0.2)
    end
end
sleep(0.2)
t0 = (Int64(w.t0) - Int64(r.t0)) / 1e9
obj = recorder_stop!(r)
m = obj.markers
@test !("rehearsal" in m.value)
@test filter(:value => startswith("square"), m).value ==
      ["square 1", "square 2", "square 3"]
@test count(==("tone"), m.value) == 3 && count(==("space"), m.value) == 3 &&
      count(==("blank"), m.value) == 3 && nrow(m) == 12
@test filter(:value => ==("space"), m).type == fill("response", 3)
# the same times as in the log of the test
for (value, t) in (
    "square 1" => w.events.onset[1], "square 3" => w.events.onset[5],
    "space" => w.keys.time[1], "tone" => w.sounds.onset[1],
)
    @test m.start[findfirst(==(value), m.value)] ≈ t0 + t atol = 0.02
end
# no samples were lost while the main thread was busy
@test obj.data[1, :, 1] == 0:(size(obj.data, 2) - 1)
@test isempty(NA._RECORDERS)
