using CSV
using DataFrames
using FileIO
using GLMakie

# printed text of info(x)
function info_text(x; kwargs...)
    file = tempname()
    open(io -> redirect_stdout(() -> info(x; kwargs...), io), file, "w")
    return read(file, String)
end

@info "Test: TPT"
smp = NA._parse_tpt_sample("tpt: 1 -2 3 0.5 -1.25 9.81")
@test (smp.x, smp.y, smp.z, smp.accx, smp.accy, smp.accz) ==
      (1.0, -2.0, 3.0, 0.5, -1.25, 9.81)
@test isnothing(NA._parse_tpt_sample("tpt: 1 2"))
samples = [collect(values(smp)) .+ i for i = 0:49]
f = () -> isempty(samples) ? nothing : popfirst!(samples)
r = NA._tpt_recorder(
    f; duration = 1, beep = false, file_name = joinpath(mktempdir(), "tpt.hdf"),
)
# the window is built without displaying it (no serial device needed)
w = NA._tpt_window(r)
img0 = w.img[]
NA._rec_start!(r)
wait(r.task)
@atomic r.phase = NA._REC_RECORDING
w.refresh!()
@test w.img[] != img0
@test count(p -> isnan(p[1]), w.points[]) == 3 # acceleration only
@atomic r.phase = NA._REC_FINISHED
w.refresh!()
@test w.img[] == img0
o = recorder_stop!(r)
@test datatype(o) == "tpt"
@test o.data[:, 1, 1] == [1.0, -2.0, 3.0, 0.5, -1.25, 9.81] && size(o.data, 2) == 50
@test labels(o) == ["pos_x", "pos_y", "pos_z", "acc_x", "acc_y", "acc_z"]
@test o.header.recording[:unit] == ["", "", "", "m/s²", "m/s²", "m/s²"]
@test sr(o) == NA._TPT_FS
@test_throws ArgumentError tpt(; port_name = "none")

@info "Test: avh()"
# spatialization: symmetric in front, louder on the side of the source
d_l, d_r = NA._avh_weights(0.0, 0.3)
@test d_l == d_r > 0
d_l, d_r = NA._avh_weights(-0.3, 0.0)
@test d_l > d_r > 0
# inside the drawn head: equally loud in both ears, louder than any source in front of it
for (x, y) in ((0.0, 0.0), (-0.05, 0.0), (0.03, 0.05), (0.0, -0.07))
    @test NA._avh_weights(x, y) == (0.81, 0.81)
end
# next to the ear, outside the head
d_l, d_r = NA._avh_weights(0.07, 0.0)
@test d_r > 0.9 > d_l > 0
# the tool in a hidden window; `av_plan`: clicks on the options of the controls or on the picture
# (position of the source), one after another
function av_run(av_plan; language = "EN", size = (600, 425), seed = 1)
    av_s, av_a, av_seen = Ref{Any}(nothing), Ref{Any}(nothing), []
    av_click = function (w, x, y)
        GLMakie.events(w.scene).mouseposition[] =
            (x + Base.size(w.scene)[1] / 2, y + Base.size(w.scene)[2] / 2)
        for av_e in (GLMakie.Mouse.press, GLMakie.Mouse.release)
            GLMakie.events(w.scene).mousebutton[] =
                GLMakie.Makie.MouseButtonEvent(GLMakie.Mouse.left, av_e)
        end
        return nothing
    end
    av_w = test_window(; visible = false, size = size, bg = :white) do w
        a = av_a[] =
            NA._avh_build!(
                w,
                language;
                rng = NA.Random.Xoshiro(seed),
            )
        av_n, av_done = Ref(0), Ref(0)
        w.input = function ()
            # a click every 3 frames
            w.sync === :none && return nothing
            av_n[] == 0 && (av_n[] = length(w.flips))
            i = (length(w.flips) - av_n[]) ÷ 3
            i > av_done[] && av_done[] < length(av_plan) || return nothing
            av_done[] += 1
            push!(av_seen, a.settings())
            c = av_plan[av_done[]]
            if c === :esc
                GLMakie.events(w.scene).keyboardbutton[] =
                    GLMakie.Makie.KeyEvent(GLMakie.Keyboard.escape, GLMakie.Keyboard.press)
            elseif c[1] isa Symbol
                b = a.controls[c[1]].boxes[c[2]]
                av_click(w, (b.origin .+ b.widths ./ 2)...)
            else
                av_click(w, (a.area[1:2] .+ (c .+ 0.5) .* a.area[3])...)
            end
            return nothing
        end
        return av_s[] = NA._avh_run!(w, a)
    end
    return (w = av_w, s = av_s[], a = av_a[], seen = av_seen)
end
av = av_run(
    [
        (:softer, 1), (:softer, 1), (:louder, 1), (-0.25, 0.0), (:play, 1),
        (:gender, 2), (:character, 3), (:play, 1), (:type, 3), (:gender, 1), (:play, 1),
        (:stop, 1),
        (0.25, 0.0), (:type, 1), (:louder, 1), (:louder, 1), (:finish, 1),
    ]; language = "PL")
# at the start: a male voice in the center of the head
@test isequal(
    av.seen[1][[:type, :language, :gender, :character, :volume, :left, :right, :x, :y]],
    (
        type = "voice", language = "PL", gender = "male", character = "negative",
        volume = 1.0, left = 0.81, right = 0.81, x = 0.0, y = 0.0,
    ),
)
@test [s.volume for s in av.seen[2:4]] == [0.9, 0.8, 0.9]
# a change of the volume repeats the same utterance
@test allequal(s.utterance for s in av.seen[1:4])
@test av.seen[5].x ≈ -0.25 atol = 0.005
@test (av.seen[5].left, av.seen[5].right) ==
      NA._avh_weights(av.seen[5].x, av.seen[5].y)
@test all(startswith(s.utterance, "pl_m_0") for s in av.seen[1:6])
@test av.seen[9].utterance in ("pl_w_06", "pl_w_07", "pl_w_08", "pl_w_09", "pl_w_10")
# noise has no settings of a voice, and they cannot be changed
@test av.seen[10].type == "noise" && ismissing(av.seen[10].language)
@test all(ismissing, av.seen[12][[:language, :gender, :character, :utterance]])
@test av.seen[15].type == "voice" && av.seen[15].gender == "female"
# played: 3 changes of the volume, source, play, play, noise, source, 2 changes of the volume
@test nrow(av.w.sounds) == 10
@test av.w.sounds.label[7] == "noise_2s01fifo" && av.w.sounds.label[8] == "noise_2s01fifo"
@test av.w.sounds.left[1:3] ≈ 0.25 .* 0.81 .* [0.9, 0.8, 0.9]
@test av.w.sounds.left[4] ≈ 0.25 * 0.9 * av.seen[5].left > av.w.sounds.right[4]
# a new sound stops the previous one
@test all(av.w.sounds.duration .< 0.5)
@test isequal(av.s, av.a.settings()) && av.s.volume == 1.0 && av.s.right > av.s.left > 0
@test av.w.clicks.control[end] == "Finish" && "type: Noise" in av.w.clicks.control
# the same utterances for the same seed, in a window of another size
av_plan = [fill((:play, 1), 6); (0.1, 0.2); (:finish, 1)]
av = av_run(av_plan)
av_u = [s.utterance for s in av.seen]
@test !allequal(av_u) &&
      av_u == [s.utterance for s in av_run(av_plan; size = (900, 500)).seen]
# all boxes and the picture are in the window and do not overlap
av_b = [b for c in av.a.controls for b in c.boxes]
av_in(b) =
    all(abs.(b.origin) .<= (300, 212.5)) && all(abs.(b.origin .+ b.widths) .<= (300, 212.5))
@test all(av_in, av_b)
@test all(b -> b.origin[1] + b.widths[1] < av.a.area[1], av_b)
@test all(
    i == j || any(av_b[i].origin .+ av_b[i].widths .<= av_b[j].origin) ||
        any(av_b[j].origin .+ av_b[j].widths .<= av_b[i].origin) for i in eachindex(av_b),
    j in eachindex(av_b)
)
# ESC: no settings
av_e = av_run([(:play, 1), :esc])
@test av_e.w.aborted && isnothing(av_e.s)
# saved settings
av_f = joinpath(mktempdir(), "avh.csv")
NA._avh_save(av_f, av.s)
av_l = readlines(av_f)
@test length(av_l) == 10 && av_l[1:2] == ["\"AH type\",voice", "\"AVH language\",EN"]
@test "\"AVH utterance\",$(av.s.utterance)" in av_l && "\"distance L\",$(av.s.left)" in av_l
NA._avh_save(av_f, merge(av.s, (type = "noise", language = missing)))
@test readlines(av_f)[1:2] == ["\"AH type\",noise", "\"AVH language\",NA"]
# checked before the window opens
@test_throws "language must be" avh(; language = "FR")
@test_throws "already exists" avh(; file_name = av_f)
@test_throws "does not exist" avh(; file_name = joinpath(dirname(av_f), "none", "avh.csv"))

@info "Test: FTT"
# taps: the last press has no release (still pressed at the end) and is dropped
n_taps, t_ms, d_ms = NA._ftt_taps([0.1, 0.5, 0.9], [0.2, 0.65])
@test n_taps == 2 && t_ms ≈ [100.0, 500.0] && d_ms ≈ [100.0, 150.0]
res = NA._ftt_result(
    [[0.1], [0.2, 0.4]],
    [[0.2], [0.3, 0.5]],
    [Float64[], [0.1]],
    [Float64[], [0.2]],
    2,
)
@test res.taps == [1, 2] && res.taps_int == [0, 1]
@test res.tap_t[2] ≈ [200.0, 400.0] && res.tap_d_int[2] ≈ [100.0]
@test NA._ftt_check(5, 2, 1, -1, "") === nothing
@test_throws ArgumentError NA._ftt_check(0, 2, 1, -1, "")
@test_throws ArgumentError NA._ftt_check(5, 0, 1, -1, "")
@test_throws ArgumentError NA._ftt_check(5, 2, -1, -1, "")
@test_throws ArgumentError NA._ftt_check(5, 2, 1, -1, "/dev/ttyUSB0")
@test_throws ArgumentError NA._ftt_check(5, 2, 1, 28, "")
@test NA._ftt_check(5, 2, 1, 28, "/dev/ttyUSB0") === nothing
# taps of one period: those started before it or not released before its end are left out
fi_p, fi_r = NA._ftt_period(
    [0.9, 1.2, 1.5, 1.95, 2.5],
    [1.1, 1.3, 1.6, 2.05],
    1.0,
    1,
)
@test fi_p ≈ [0.2, 0.5] && fi_r ≈ [0.3, 0.6]
# the whole test in a hidden window with simulated taps; `fi_plan`: taps (press, release) in s
# after each beep, sent when the test reads the input
function fi_run(fi_plan; is_button = false, trials = 2, interval = 0.4)
    fi_t, fi_i, fi_p, fi_r = Float64[], Float64[], Float64[], Float64[]
    fi_ev = Tuple{Float64, Symbol}[]
    fi_beeps = Ref(0)
    fi_w = test_window(; visible = false, size = (200, 100)) do w
        # the first tap starts the test: when the start screen is visible (taps made during the
        # rehearsal are ignored)
        fi_started = false
        function fi_due!(send)
            if !fi_started && w.sync !== :none && !isempty(w.flips)
                fi_started = true
                append!(fi_ev, [(test_time(w) + 0.2, :down), (test_time(w) + 0.25, :up)])
            end
            while !isempty(fi_ev) && fi_ev[1][1] <= test_time(w)
                send(popfirst!(fi_ev)[2])
            end
        end
        fi_key = function (what)
            GLMakie.events(w.scene).keyboardbutton[] = GLMakie.Makie.KeyEvent(
                what === :esc ? GLMakie.Keyboard.escape : GLMakie.Keyboard.space,
                what === :up ? GLMakie.Keyboard.release :
                what === :repeat ? GLMakie.Keyboard.repeat : GLMakie.Keyboard.press,
            )
            return nothing
        end
        fi_button = (t, p, r) -> fi_due!(what -> push!(what === :up ? r : p, t))
        is_button || (w.input = () -> fi_due!(fi_key))
        fi_beep = function ()
            fi_beeps[] += 1
            t = test_time(w)
            append!(fi_ev, [(t + d, what) for (d, what) in get(fi_plan, fi_beeps[], [])])
            return nothing
        end
        return NA._ftt_run!(
            w, fi_t, fi_i, fi_p, fi_r;
            duration = 0.6,
            trials = trials,
            interval = interval,
            button! = is_button ? fi_button : nothing,
            beep = fi_beep,
        )
    end
    return (w = fi_w, t = fi_t, i = fi_i, p = fi_p, r = fi_r, beeps = fi_beeps[])
end
fi_plan = Dict(
    # a tap made during the beep, three taps (one with auto-repeat of the key) and one that is
    # still pressed at the end of the trial
    1 => [
        (0.0, :down), (0.0, :up), (0.15, :down), (0.2, :up), (0.25, :down),
        (0.28, :repeat),
        (0.31, :repeat), (0.35, :up), (0.4, :down), (0.45, :up), (0.55, :down),
        (0.75, :up),
    ],
    2 => [(0.25, :down), (0.3, :up)],
    3 => [(0.2, :down), (0.25, :up)],
)
fi = fi_run(fi_plan)
@test !fi.w.aborted && fi.beeps == 4 && length(fi.t) == length(fi.i) == 2
@test fi.w.events.label == ["start", "trial", "interval", "trial", "interval"]
@test fi.w.events.onset[2:5] == [fi.t[1], fi.i[1], fi.t[2], fi.i[2]]
@test all(fi.w.events.duration[[2, 4]] .>= 0.59)
fi_n(t, len) = length(NA._ftt_period(fi.p, fi.r, t, len)[1])
@test fi_n.(fi.t, 0.6) == [3, 1] && fi_n.(fi.i, 0.4) == [1, 0]
fi_p, fi_r = NA._ftt_period(fi.p, fi.r, fi.t[1], 0.6)
@test all(0 .< fi_p .< fi_r .< 0.6) && argmax(fi_r .- fi_p) == 2
# a button; no intervals
fi = fi_run(
    Dict(1 => [(0.2, :down), (0.3, :up)]);
    is_button = true,
    trials = 1,
    interval = 0,
)
@test fi.beeps == 2 && isempty(fi.i) && fi_n.(fi.t, 0.6) == [1]
# ESC in the second trial: only the first one is complete
fi = fi_run(Dict(1 => [(0.2, :down), (0.3, :up)], 3 => [(0.2, :esc)]))
@test fi.w.aborted && length(fi.t) == length(fi.i) == 1 && fi_n.(fi.t, 0.6) == [1]

@info "Test: presentation window"
# hidden window with a simulated 60 Hz display; frames may be dropped on a busy computer, so
# the durations are checked from below and against the dropped frames
tw_dir = mktempdir()
tw_file = joinpath(tw_dir, "test.csv")
tw_seen = Int64[]
tw = test_window(; visible = false, size = (200, 100), file_name = tw_file) do w
    @test w isa NA.TESTWINDOW
    @test w.sync === :timer && w.refresh_rate == 60
    # the warm-up is not logged
    @test isempty(w.flips) && nrow(w.events) == 0
    @test test_frames(w, 0.1) == 6 && test_frames(w, 0.001) == 1
    @test_throws ArgumentError test_frames(w, 0)
    # 1 unit = 1 pixel, origin at the center, colors not modified
    sq = poly!(w.scene, GLMakie.Rect(0, 0, 50, 20); color = :white)
    GLMakie.poll_updates(w.screen)
    px = GLMakie.colorbuffer(w.screen)
    @test size(px) == (100, 200)
    white = findall(==(GLMakie.RGBf(1, 1, 1)), GLMakie.RGBf.(px))
    @test length(white) == 50 * 20
    @test extrema(getindex.(white, 1)) == (31, 50) &&
          extrema(getindex.(white, 2)) == (101, 150)
    @test all(c -> c == px[1, 1], px[51:100, :])
    @test Float64(GLMakie.Makie.red(px[1, 1])) ≈ 0.5 atol = 1 / 255
    sq.visible = false
    # the rehearsal is not logged and restores the stimuli
    test_prepare!(w)
    test_prepare!(w) do w
        return test_show!(w, sq; frames = 100)
    end
    @test isempty(w.flips) && nrow(w.events) == 0 && w.sync === :timer
    @test sq.visible[] == false
    tw_t = test_show!(w, sq; duration = 0.1, label = "square") do i
        sq.visible[] && push!(tw_seen, i)
        return nothing
    end
    @test tw_t == w.events[1, :onset] && sq.visible[] == false
    @test isnan(w.events[1, :duration])
    test_show!(w; frames = 3)
    @test !isnan(w.events[1, :duration])
    @test test_time(w) > tw_t
    # a delay during the presentation: frames are dropped, the duration is kept
    test_show!(w, sq; frames = 30, label = "slow") do i
        i == 3 && Libc.systemsleep(0.1)
        return nothing
    end
    @test_throws ArgumentError test_show!(w, sq)
    @test_throws ArgumentError test_show!(w, sq; duration = 1, frames = 1)
    @test_throws ArgumentError test_show!(w, sq; frames = 0)
end
@test isnothing(tw.screen) && !tw.aborted
@test tw.events.label == ["square", "blank", "slow"] && tw.events.frames == [6, 3, 30]
@test tw_seen[1] == 0 && issorted(tw_seen) && tw_seen[end] <= 5
@test length(tw_seen) + tw.events.dropped[1] >= 6
@test all(tw.events.duration .* 60 .> tw.events.frames .- 0.5)
@test tw.events[3, :dropped] >= 4
@test all(diff(tw.flips) .> 0) && length(tw.flips) == length(tw.dropped)
# every refresh is either a flip or a dropped frame
@test sum(1 .+ tw.dropped[2:end]) ≈ (tw.flips[end] - tw.flips[1]) * 60 atol = 1
tw_s = test_timing(tw)
@test tw_s.n_flips == length(tw.flips) && tw_s.n_dropped == sum(tw.dropped)
@test tw_s.max >= 100
@test CSV.read(tw_file, DataFrame).label == tw.events.label
@test nrow(CSV.read(joinpath(tw_dir, "test_flips.csv"), DataFrame)) == length(tw.flips)
@test occursin("aborted = false", read(joinpath(tw_dir, "test_info.toml"), String))
# a closed window
@test isnothing(test_close!(tw))
@test_throws ArgumentError test_flip!(tw)
# the log is not overwritten
@test_throws ArgumentError test_window(; visible = false, file_name = tw_file)
@test_throws ArgumentError test_window(;
    visible = false,
    file_name = joinpath(tw_dir, "none", "test.csv"),
)
# ESC: the block is stopped, the log saved
tw_esc = GLMakie.Makie.KeyEvent(GLMakie.Keyboard.escape, GLMakie.Keyboard.press)
tw_after = Ref(false)
tw = test_window(; visible = false, file_name = tw_file, overwrite = true) do w
    test_show!(w; frames = 2, label = "first")
    test_show!(w; duration = 60, label = "interrupted") do i
        i >= 5 && (GLMakie.events(w.scene).keyboardbutton[] = tw_esc)
        return nothing
    end
    return tw_after[] = true
end
@test tw.aborted && isnothing(tw.screen) && !tw_after[]
@test tw.events.label == ["first", "interrupted"] && 0 < tw.events.duration[2] < 30
@test CSV.read(tw_file, DataFrame).label == tw.events.label
@test occursin("aborted = true", read(joinpath(tw_dir, "test_info.toml"), String))
# without the do block ESC throws an error and closes the window
tw = test_window(; visible = false)
GLMakie.events(tw.scene).keyboardbutton[] = tw_esc
@test_throws NA._TestAborted test_flip!(tw)
@test isnothing(tw.screen)
# an error in the test: rethrown, the log is saved
@test_throws ErrorException test_window(;
    visible = false,
    file_name = tw_file,
    overwrite = true,
) do w
    test_show!(w; frames = 2, label = "before error")
    return error("error in the test")
end
@test CSV.read(tw_file, DataFrame).label == ["before error"]
# the log is saved during the test: the files as they would be left by a crash
tl_dir = mktempdir()
tl_file = joinpath(tl_dir, "log.csv")
tl_read(name) = CSV.read(joinpath(tl_dir, name), DataFrame)
tl_info() = NA.TOML.parsefile(joinpath(tl_dir, "log_info.toml"))
write(joinpath(tl_dir, "log_trials.csv"), "old")
tl_w = test_window(; visible = false, file_name = tl_file, overwrite = true) do w
    # empty files without the warm-up and without those of the previous test
    @test nrow(tl_read("log.csv")) == nrow(tl_read("log_flips.csv")) == 0
    @test names(tl_read("log.csv")) == names(w.events)
    @test nrow(tl_read("log_keys.csv")) == nrow(tl_read("log_sounds.csv")) == 0
    @test !isfile(joinpath(tl_dir, "log_trials.csv"))
    @test tl_info()["interrupted"] && !haskey(tl_info(), "n_flips")
    s = test_sound!(w; frequency = 440, duration = 0.05)
    @test occursin("frequency: 440", info_text(s)) && occursin("0.05 s", string(s))
    @test occursin("TESTWINDOW (open)", info_text(w))
    test_prepare!(w -> test_show!(w; frames = 2, label = "rehearsal"), w)
    for i = 1:3
        w.block, w.trial = "a, \"b\"", i
        test_show!(w; frames = 5, label = "first", sound = s) do k
            k == 0 && for action in (GLMakie.Keyboard.press, GLMakie.Keyboard.release)
                GLMakie.events(w.scene).keyboardbutton[] =
                    GLMakie.Makie.KeyEvent(GLMakie.Keyboard.a, action)
            end
            return nothing
        end
        test_show!(w; frames = 10, label = "second")
    end
    # the third trial has not ended
    @test tl_read("log.csv") == w.events[1:4, :]
    @test isequal(tl_read("log_keys.csv"), w.keys[1:3, :]) # pressed before the first flip
    @test tl_read("log_sounds.csv") == w.sounds[1:2, :]
    d = tl_read("log_flips.csv")
    @test d.flip == 1:nrow(d) && d.time == w.flips[1:nrow(d)] &&
          15 < nrow(d) < length(w.flips)
    # a long stimulus: about every second
    test_show!(w; duration = 1.3, label = "long")
    @test tl_read("log.csv").label[end] == "second" && nrow(tl_read("log.csv")) == 6
    @test nrow(tl_read("log_keys.csv")) == 3
    # the disk is busy: the test does not wait, the rows are saved later
    n = nrow(tl_read("log_flips.csv"))
    busy = Base.Event()
    push!(w.log.tasks, @async (wait(busy); true))
    w.trial = 4
    test_show!(w; frames = 10, label = "busy")
    @test nrow(tl_read("log_flips.csv")) == n && !isempty(w.log.tasks)
    notify(busy)
    test_show!(w; frames = 10, label = "ready")
    @test nrow(tl_read("log_flips.csv")) > n && tl_read("log.csv").label[end] == "busy"
    # an error of the disk: the test goes on, everything is saved at the end
    push!(w.log.tasks, @async false)
    test_show!(w; frames = 10, label = "failed")
    return @test isnothing(w.log)
end
@test isnothing(tl_w.log) && !tl_info()["interrupted"]
@test tl_info()["n_flips"] == length(tl_w.flips)
@test tl_read("log.csv") == tl_w.events && nrow(tl_w.events) == 10
@test tl_read("log_flips.csv").time == tl_w.flips
@test tl_read("log_keys.csv") == tl_w.keys && tl_read("log_sounds.csv") == tl_w.sounds
@test !isfile(joinpath(tl_dir, "log_clicks.csv"))
@test !any(endswith(".tmp"), readdir(tl_dir))
# refresh rate from intervals with missed refreshes
@test NA._test_refresh_rate(cumsum([0, 1, 1, 2, 1, 1, 3, 1, 1] ./ 75)) ≈ 75
# the measured rate of the flips is saved, also if the display is not synchronized; whether the
# flips of a hidden window are synchronized depends on the driver
test_window(; visible = false, file_name = joinpath(tl_dir, "rate.csv")) do w
    @test !haskey(w.header, :flip_rate)
    w.sync = :swap
    NA._test_measure!(w, 60.0; n = 20)
    @test (w.sync === :timer) == (w.header[:flip_rate] > 90)
    w.sync === :timer && @test w.refresh_rate == 60
    @test issorted(w.header[:flip_intervals_ms]) &&
          length(w.header[:flip_intervals_ms]) == 3
    # rate of a display that is certainly slower than the flips
    w.sync = :swap
    NA._test_measure!(w, w.header[:flip_rate] / 100; n = 20)
    @test w.sync === :timer
    return w.sync = :none
end
# flip times reported by the X server: a hidden window has no flips; closing twice is not an error
test_window(; visible = false) do w
    p = NA._test_present(NA.GLMakie.to_native(w.screen))
    isnothing(p) && return nothing # not X11
    @test NA._test_present_read!(p) == 0 && p.requested == 0
    NA._test_present_close!(p)
    NA._test_present_close!(p)
    @test p.connection == C_NULL
end
tl_rate = NA.TOML.parsefile(joinpath(tl_dir, "rate_info.toml"))
@test tl_rate["flip_rate"] > 0 && length(tl_rate["flip_intervals_ms"]) == 3

# a key pressed during the rehearsal, read only after it, is not a response to the first stimulus
test_window(; visible = false) do w
    is_waiting = false
    w.input = function ()
        is_waiting && (is_waiting = false; NA._test_key!(w, "space"))
        return nothing
    end
    test_prepare!(w -> (is_waiting = true; nothing), w)
    @test !is_waiting && nrow(w.keys) == 0
    onset = test_show!(w; frames = 3, end_keys = ["space"])
    @test isnothing(test_response(w; keys = ["space"], from = onset))
end
# frames repeated after the rehearsal: not logged, stimuli that were not shown yet are hidden
test_window(; visible = false) do w
    a = poly!(w.scene, GLMakie.Rect(0, 0, 50, 20); color = :white)
    b = poly!(w.scene, GLMakie.Rect(0, 0, 50, 20); color = :white, visible = false)
    seen = Tuple{Int64, Bool, Bool}[]
    w.input = () -> (push!(seen, (length(w.flips), a.visible[], b.visible[])); nothing)
    # the window is hidden: synchronized with the driver only for this test
    w.sync = :swap
    test_prepare!(w)
    @test isempty(w.flips) && isempty(w.dropped) && nrow(w.events) == 0 && w.pending == 0
    @test a.visible[] && !b.visible[] && w.sync === :swap
    k = filter(x -> x[1] > 0, seen)
    @test maximum(first, k) == 9 && !any(x -> x[2] || x[3], k)
    # after a stimulus: the screen does not change
    test_show!(w, b; frames = 2, label = "b")
    empty!(seen)
    test_prepare!(w)
    @test length(w.flips) == length(w.dropped) == 3 && nrow(w.events) == 1
    k = filter(x -> x[1] > 3, seen)
    @test maximum(first, k) == 12 && all(x -> x[2] && !x[3], k)
    # after ESC: no more frames
    w.aborted = true
    NA._test_settle!(w, false)
    @test length(w.flips) == 3
    return w.aborted = false
end

@info "Test: test_response()"
tw = test_window(; visible = false) do w
    # keys pressed 3 and 6 flips after the onset
    n0 = length(w.flips)
    press(k) =
        (
            GLMakie.events(w.scene).keyboardbutton[] =
                GLMakie.Makie.KeyEvent(k, GLMakie.Keyboard.press)
        )
    # (a dropped frame is skipped: `i` may not take every value)
    a_pressed = Ref(false)
    t0 = test_show!(w; duration = 60, label = "keys", end_keys = ["1", "left"]) do i
        if i >= 3 && !a_pressed[]
            press(GLMakie.Keyboard.a)
            a_pressed[] = true
        elseif i >= 6
            press(GLMakie.Keyboard._1)
        end
        return nothing
    end
    @test length(w.flips) - n0 < 60
    r = test_response(w; keys = ["1", "left"], from = t0)
    @test r.key == "1" && r.rt == w.keys.time[2] - t0 && 0.08 < r.rt < 5
    r = test_response(w; from = t0)
    @test r.key == "a"
    @test isnothing(test_response(w; keys = ["left"], from = t0))
    @test isnothing(test_response(w; from = t0, to = t0))
    # no limit of time
    test_show!(w; duration = Inf, end_keys = ["any"]) do i
        return i >= 2 && press(GLMakie.Keyboard.space)
    end
    @test w.events.frames == [3600, 0]
    @test_throws ArgumentError test_show!(w; duration = Inf)
    @test_throws ArgumentError test_show!(w; duration = 1, end_keys = ["escape"])
    @test_throws ArgumentError test_response(w; keys = ["Left"])
end
@test tw.keys.key[1:2] == ["a", "1"] && tw.keys.key[end] == "space"

@info "Test: test_load()"
# the experiments are copied: the data are saved in their folder
te_dir = joinpath(mktempdir(), "tester")
cp(joinpath(testfiles_path, "tester"), te_dir; follow_symlinks = true)
te_file = joinpath(te_dir, "tester-test-gonogo.toml")
te_x = test_load(te_file)
out = info_text(te_x)
@test startswith(out, "NeuroAnalyzer EXPERIMENT: $(te_x.name)\n") &&
      occursin("\nBlocks:\n", out)
@test all(
    occursin(x, out) for x in [collect(keys(te_x.stimuli)); collect(keys(te_x.conditions))]
)
@test length(info_text(te_x; full = true)) > length(out)
te_toml = read(te_file, String)
te = test_load(te_file)
@test te isa NA.EXPERIMENT
@test te.name == "Go/NoGo test" && te.seed == 7 && length(te.blocks) == 3
te_df = test_trials(te)
@test nrow(te_df) == 13 && te_df.block == [fill("main", 12); "end"]
@test te_df.trial == [1:12; 1]
@test names(te_df) == [
    "block", "trial", "step", "response_number", "answer", "color", "kind", "letter", "no",
    "onset", "response", "rt", "response_duration", "correct",
]
# each condition 4 times, at most 2 of the same kind in a row
@test sort(te_df.no[1:12]) == repeat(1:3; inner = 4)
te_k = te_df.kind[1:12]
@test !any(i -> te_k[i] == te_k[i + 1] == te_k[i + 2], 1:10)
# the seed determines the order
@test isequal(test_trials(te), te_df)
@test any(s -> !isequal(test_trials(te; seed = s), te_df), 1:5)
# random order within each repetition
te_o = NA._test_order(
    4, 5, "random", Pair{Vector{Any}, Int64}[], NA.Random.Xoshiro(1), "",
)
@test all(i -> sort(te_o[(4i - 3):(4i)]) == 1:4, 1:5) && te_o != repeat(1:4; outer = 5)
@test NA._test_order(
    2, 2, "sequential", Pair{Vector{Any}, Int64}[], NA.Random.Xoshiro(1), "",
) == [1, 2, 1, 2]
# the same experiment in JSON
@test isequal(test_trials(test_load(joinpath(te_dir, "tester-test-gonogo.json"))), te_df)
# errors: each change must be reported, with the place in the file
for (te_from, te_to, te_msg) in (
    ("format = 1", "", "format"),
    ("format = 1", "format = 2", "unsupported format"),
    ("name = \"Go/NoGo test\"", "", "\"name\""),
    ("units = \"cm\"", "units = \"mm\"", "units"),
    ("background = \"black\"", "background = \"blakc\"", "unknown color"),
    ("size = 2\n", "siz = 2\n", "unknown field \"siz\""),
    ("\$letter", "\$leter", "column \"leter\""),
    ("tester-test-picture.png", "none.png", "not found"),
    ("[\"picture\", \"letter\"]", "\"lettre\"", "unknown stimulus \"lettre\""),
    ("[\"a\", \"b\"]", "[\"a\"]", "not in \"keys\""),
    ("[\"a\", \"b\"]", "[\"a\", \"spcae\"]", "Unknown key"),
    ("\"wait\", duration = 0.1", "\"wait\"", "must be given"),
    ("\"wait\", duration = 0.1", "\"wait\", duration = 0.1, frames = 3", "either"),
    ("\"wait\", duration = 0.1", "\"wait\", duration = -1", "duration"),
    ("\"wait\", duration = 0.1", "\"wait\", duration = 1, trigger = 3", "triggers"),
    (
        "\"wait\", duration = 0.1",
        "\"wait\", duration = 1, keys = [\"a\"]",
        "response period",
    ),
    ("[0.05, 0.1]", "[0.1, 0.05]", "random duration"),
    ("response_until = \"wait\"", "response_until = \"fixation\"", "response_until"),
    ("response_until = \"wait\"", "response_until = \"feedback\"", "feedback"),
    ("trials = \"passive\"", "trials = \"pasive\"", "unknown trials"),
    ("tester-test-gonogo.csv", "none.csv", "not found"),
    ("{ kind = 2 }", "{ kid = 2 }", "unknown column"),
    ("{ kind = 2 }", "{ kind = 1 }", "max_repeat"),
    ("\"full_random\"", "\"sequential\"", "random order"),
)
    @test occursin(te_from, te_toml)
    te_bad = joinpath(te_dir, "bad.toml")
    write(te_bad, replace(te_toml, te_from => te_to; count = 1))
    te_err = try
        test_load(te_bad)
        ""
    catch err
        err isa ArgumentError ? err.msg : "not an ArgumentError: $err"
    end
    @test occursin("bad.toml", te_err) && occursin(te_msg, te_err)
end
@test_throws ArgumentError test_load(joinpath(te_dir, "none.toml"))
@test_throws ArgumentError test_load(joinpath(te_dir, "tester-test-gonogo.csv"))
write(joinpath(te_dir, "old.json"), "[{\"type\": \"delay\", \"duration\": 500}]")
@test_throws ArgumentError test_load(joinpath(te_dir, "old.json"))

# Stroop: 4 conditions, each of them once in every repetition, at most 3 trials of a kind in a row
te_st = test_load(joinpath(te_dir, "tester-test-stroop.toml"))
te_df = test_trials(te_st)
@test nrow(te_df) == 40 && all(te_df.block .== "main") && all(te_df.step .== "target")
@test all(allunique(te_df[(4i - 3):(4i), [:word, :color]]) for i = 1:10)
te_k = te_df.condition
@test !any(i -> allequal(te_k[i:(i + 3)]), 1:37)
te_df = test_trials(te)

@info "Test: test_run()"
tr_w = test_run(te; subject = "01", session = "2", visible = false, size = (300, 200))
@test !tr_w.aborted && nrow(tr_w.trials) == 13
@test isequal(tr_w.trials[!, 1:9], te_df[!, 1:9])
# no keys were pressed: correct in the NoGo trials
@test all(ismissing, tr_w.trials.response)
@test isequal(tr_w.trials.correct[1:12], ismissing.(te_df.answer[1:12]))
@test ismissing(tr_w.trials.correct[13])
@test issorted(tr_w.trials.onset)
@test nrow(tr_w.events) == 1 + 12 * 4 + 1
@test tr_w.events.block == ["start"; fill("main", 48); "end"]
tr_t = tr_w.events[tr_w.events.label .== "target", :]
@test tr_t.trial == 1:12 && tr_t.onset == tr_w.trials.onset[1:12] && all(tr_t.frames .== 3)
tr_f = tr_w.events[tr_w.events.label .== "fixation", :frames]
@test all(3 .<= tr_f .<= 6) && !allequal(tr_f)
tr_out = readdir(joinpath(te_dir, "data"))
@test length(tr_out) == 6 &&
      all(startswith(f, "sub-01_ses-2_task-GoNoGotest_") for f in tr_out)
@test read(
    joinpath(te_dir, "data", tr_out[findfirst(endswith("_experiment.toml"), tr_out)]),
    String,
) == te_toml
tr_csv = CSV.read(
    joinpath(te_dir, "data", tr_out[findfirst(endswith("_trials.csv"), tr_out)]),
    DataFrame,
)
@test nrow(tr_csv) == 13 && isequal(tr_csv.no, tr_w.trials.no)
tr_info = NA.TOML.parsefile(
    joinpath(te_dir, "data", tr_out[findfirst(endswith("_info.toml"), tr_out)]),
)
@test tr_info["seed"] == 7 && tr_info["subject"] == "01" && !tr_info["aborted"]
@test !tr_info["interrupted"]
# the trials are saved during the experiment
tr_dir = mktempdir()
test_window(; visible = false, file_name = joinpath(tr_dir, "tr.csv")) do w
    plan, stimuli = NA._test_plan(te, NA.Random.Xoshiro(7))
    w.trials, rows = NA._test_trials(plan)
    conv = NA._test_units("px", 1.0, nothing)
    images = Dict{String, Any}(
        s.fields["file"] => load(s.fields["file"]) for
        s in stimuli if s.fields["type"] == "image"
    )
    foreach(s -> NA._test_plot!(w, s, images, conv), stimuli)
    NA._test_log_add!(w, :trials)
    read_trials() = CSV.read(joinpath(tr_dir, "tr_trials.csv"), DataFrame)
    @test nrow(read_trials()) == 0 && names(read_trials()) == names(w.trials)
    for i = 1:5
        NA._test_run_trial!(w, plan[i], rows[i])
    end
    # the first one is a screen with instructions, the last trial is not saved yet
    d = read_trials()
    @test nrow(d) == 3 && d.trial == 1:3 && d.onset == w.trials.onset[1:3]
    @test isequal(d.correct, w.trials.correct[1:3])
end
@test nrow(CSV.read(joinpath(tr_dir, "tr_trials.csv"), DataFrame)) == 4
@test_throws ArgumentError test_run(te; subject = "0_1", visible = false)

@info "Test: test_resume()"
# sessions that ended early are made from the complete one
tq_dir = joinpath(te_dir, "data")
tq_base = joinpath(
    tq_dir,
    replace(tr_out[findfirst(endswith("_info.toml"), tr_out)], "_info.toml" => ""),
)
tq_info = read(tq_base * "_info.toml", String)
tq_csv = readlines(tq_base * "_trials.csv"; keep = true)
# `n`: rows of the trials in the file; `last`: a part of the next one; `change`: of _info.toml
function tq_cut(n; last = "", change = "interrupted = false" => "interrupted = true")
    write(tq_base * "_trials.csv", join(tq_csv[1:(n + 1)]) * last)
    @test occursin(change[1], tq_info)
    write(tq_base * "_info.toml", replace(tq_info, change))
    return nothing
end
tq_run(f = tq_base * "_info.toml"; kwargs...) =
    test_resume(f; visible = false, size = (300, 200), kwargs...)
tq_new() = joinpath(
    tq_dir,
    only(
        f for f in readdir(tq_dir) if
        endswith(f, "_info.toml") && !occursin(basename(tq_base), f) && !(f in tq_old)
    ),
)
tq_old = String[]
@test occursin("n_finished = 13", tq_info)
@test_throws "All trials" tq_run()
# a crash in trial 6 of 12, with an incomplete row
tq_cut(5; last = tq_csv[7][1:8])
sleep(1.1) # the names of the files have the time in s
tq_w = tq_run()
@test !tq_w.aborted && tq_w.header[:resumed_rows] == 5
# the same trials in the same order, from the beginning of the unfinished one
tq_col = [:block, :trial, :step, :answer, :color, :kind, :letter, :no]
@test isequal(tq_w.trials[!, tq_col], tr_w.trials[6:13, tq_col])
@test all(!ismissing, tq_w.trials.onset) && issorted(tq_w.trials.onset)
# after the instructions, with the same random durations
@test tq_w.events.block[1:2] == ["start", "main"] && tq_w.events.trial[1:2] == [0, 6]
@test tq_w.events.frames[2:end] == tr_w.events.frames[(end - nrow(tq_w.events) + 2):end]
# a new set of files, the old one is not changed
@test length(readlines(tq_base * "_trials.csv")) == 7
tq_1 = tq_new()
tq_d = NA.TOML.parsefile(tq_1)
@test tq_d["resumed_from"] == basename(tq_base) && tq_d["resumed_rows"] == 5
@test tq_d["subject"] == "01" && tq_d["session"] == "2" && tq_d["n_finished"] == 8
@test nrow(CSV.read(replace(tq_1, "_info.toml" => "_trials.csv"), DataFrame)) == 8
# only once
@test_throws "already resumed" tq_run()
@test_throws "All trials" tq_run(tq_1)
# the resumed session was stopped with ESC in its third trial: resumed again
write(
    tq_1,
    replace(
        read(tq_1, String),
        "aborted = false" => "aborted = true",
        "n_finished = 8" => "n_finished = 2",
    ),
)
push!(tq_old, basename(tq_1))
sleep(1.1)
tq_w = tq_run(replace(tq_1, "_info.toml" => ".csv")) # any file of the session
@test tq_w.header[:resumed_rows] == 7 && nrow(tq_w.trials) == 6
@test tq_w.trials.trial == [8:12; 1] && tq_w.events.block[1] == "start"
@test NA.TOML.parsefile(tq_new())["resumed_from"] ==
      replace(basename(tq_1), "_info.toml" => "")
for f in readdir(tq_dir; join = true)
    startswith(f, tq_base) || rm(f)
end
# errors before the window opens
tq_cut(5)
tq_cond = joinpath(te_dir, "tester-test-gonogo.csv")
foreach(f -> chmod(f, 0o644), (te_file, tq_cond)) # copies of read-only files
write(te_file, te_toml * "\n# changed\n")
@test_throws "not the same" tq_run()
write(te_file, te_toml)
tq_cond0 = read(tq_cond, String)
write(tq_cond, replace(tq_cond0, "red" => "blue"; count = 1))
@test_throws "not the same" tq_run()
write(tq_cond, tq_cond0)
tq_cut(5; change = "trials_checksum" => "checksum")
@test_throws "can be resumed" tq_run()
@test_throws "not found" tq_run(joinpath(tq_dir, "none_info.toml"))
# another table of trials with the same settings
tq_cut(5)
write(tq_base * "_trials.csv", join(tq_csv[[1, 3, 2]]))
@test_throws "not the same" tq_run()
@test length(readdir(tq_dir)) == 6
write(tq_base * "_trials.csv", join(tq_csv))
write(tq_base * "_info.toml", tq_info)
# which trials are left: two blocks, the second one after a break; two rows in each trial
tq_plan = [
    NA._TestTrial(b, "", t, Dict{String, Any}(), NA._TestStep[]) for
    (b, t) in ((1, 0), (2, 1), (2, 2), (3, 0), (4, 0), (5, 1), (5, 2), (5, 3), (6, 0))
]
tq_rows = [1, 1, 3, 5, 5, 5, 7, 9, 11]
tq_left(n) = NA._test_left(tq_plan, tq_rows, 10, n)
@test tq_left(0) == tq_left(1) == (1:9, 0)
@test tq_left(2) == tq_left(3) == ([1; 3:9], 2)
@test tq_left(4) == (4:9, 4)
@test tq_left(6) == ([4, 5, 7, 8, 9], 6)
@test_throws "All trials" tq_left(10)
# names of the keys
@test isnothing(
    NA._test_check_keys(
        [
        "left",
        "right",
        "up",
        "down",
        "end",
        "home",
        "page_up",
        "1",
        "kp_1",
        "f1",
        "left_shift",
    ],
    ),
)
@test_throws ArgumentError NA._test_check_keys(["Left"])
@test_throws ArgumentError NA._test_check_keys(["escape"])
# settings
te_set = joinpath(te_dir, "tester-test-settings.toml")
@test NA._test_settings(te_set) ==
      (
    number = 0, size_cm = [51.9, 32.4], distance_cm = 60.0, gamma = [2.2, 2.2, 2.2],
    sound_device = "", sound_latency = 0.02, sound_output_delay = 0.0,
    sound_calibration = nothing,
)
write(joinpath(te_dir, "set.toml"), "[sound]\ndevice = \"pulse\"\nlatency = 0.05\n")
te_s = NA._test_settings(joinpath(te_dir, "set.toml"))
@test te_s.sound_device == "pulse" && te_s.sound_latency == 0.05
write(
    joinpath(te_dir, "set.toml"),
    "[sound]\noutput_delay = -0.01\ncalibration = [-20, 74.5]\n",
)
te_s = NA._test_settings(joinpath(te_dir, "set.toml"))
@test te_s.sound_output_delay == -0.01 && te_s.sound_calibration == (-20.0, 74.5)
for te_bad in ("output_delay = 20", "calibration = 94", "calibration = [3, 94]")
    write(joinpath(te_dir, "set.toml"), "[sound]\n$te_bad\n")
    @test_throws first(split(te_bad)) NA._test_settings(joinpath(te_dir, "set.toml"))
end
write(joinpath(te_dir, "set.toml"), "[sound]\nlatency = 0\n")
@test_throws "latency must be" NA._test_settings(joinpath(te_dir, "set.toml"))
write(joinpath(te_dir, "set.toml"), "[monitor]\nsize = [50, 30]\n")
@test_throws ArgumentError NA._test_settings(joinpath(te_dir, "set.toml"))
write(joinpath(te_dir, "deg.toml"), replace(te_toml, "\"cm\"" => "\"deg\""))
@test_throws ArgumentError test_run(
    joinpath(te_dir, "deg.toml");
    visible = false,
    save = false,
)
# at 57.3 cm 1 cm is 1 degree
tr_u = NA._test_units("deg", 40.0, 57.29)
@test tr_u.length(1) ≈ 40 atol = 0.01
@test tr_u.position(-10) ≈ -40 * 57.29 * tand(10)
@test NA._test_units("cm", 40.0, nothing).length(2) == 80

# shapes and fixation: the experiment is in the artifact
ts_toml = read(joinpath(te_dir, "tester-test-shapes.toml"), String)
ts_file = joinpath(te_dir, "shapes.toml") # with errors
ts = test_load(joinpath(te_dir, "tester-test-shapes.toml"))
_, ts_stim = NA._test_plan(ts, NA.Random.Xoshiro(1))
@test length(ts_stim) == 10
test_window(; visible = false, size = (200, 100), bg = :black) do w
    ts_plots = Dict{String, Any}()
    ts_u = NA._test_units("px", 1.0, nothing)
    for (k, d) in ts.stimuli
        s = NA._TestStimulus(
            NA._test_stimulus(d, Dict{String, Any}(), te_dir, ""),
            nothing,
        )
        NA._test_plot!(w, s, Dict{String, Any}(), ts_u)
        @test !s.plot.visible[]
        ts_plots[k] = s
    end
    # picture of the given stimuli, the later ones above the earlier ones
    function ts_shot(names...)
        p = NA._test_plots([ts_plots[n] for n in names])
        foreach(x -> x.visible = true, p)
        test_flip!(w)
        img = GLMakie.RGBf.(GLMakie.colorbuffer(w.screen))
        foreach(x -> x.visible = false, p)
        return img
    end
    white, black = GLMakie.RGBf(1, 1, 1), GLMakie.RGBf(0, 0, 0)
    red, blue = GLMakie.RGBf(1, 0, 0), GLMakie.RGBf(0, 0, 1)
    lit(img) = count(!=(black), img)
    # total intensity: area of the shapes with smoothed edges
    area(img) = sum(c -> Float64(max(c.r, c.g, c.b)), img)
    # cross: 20 × 20 px, lines of 4 px, sharp and symmetric
    img = ts_shot("cross")
    @test lit(img) == count(==(white), img) == 2 * 20 * 4 - 4 * 4
    @test img == reverse(img; dims = 1) == reverse(img; dims = 2)
    @test img[50, 91] == white && img[50, 90] == black && img[41, 100] == white
    # dot: diameter 20 px at (50, 0)
    img = ts_shot("dot")
    @test img[50, 150] == white && img[50, 100] == black
    @test pi * 9.5^2 < area(img) < pi * 11.2^2
    # bull's eye: dot, ring, empty cross hair
    img = ts_shot("bullseye")
    @test img[50, 100] == red && img[43, 107] == red
    @test img[50, 108] == black && img[42, 100] == black
    # rectangle: x -10 … 30, y -30 … -10
    img = ts_shot("rectangle")
    @test findall(==(blue), img) == vec(CartesianIndices((61:80, 91:130)))
    @test lit(img) == 40 * 20
    @test lit(ts_shot("rotated")) == 40 * 20 &&
          ts_shot("rotated")[31, 100] == white
    # outline only: line of 4 px centered on the edge
    img = ts_shot("frame")
    @test img[50, 100] == black && img[50, 80] == red && img[50, 85] == black
    @test 0.9 < area(img) / (44^2 - 36^2) < 1.1
    @test 0.95 < area(ts_shot("circle")) / (pi * 30^2) < 1.06
    @test 0.95 < area(ts_shot("ellipse")) / (pi * 40 * 10) < 1.1
    @test 0.95 < area(ts_shot("triangle")) / (60 * 40 / 2) < 1.1
    @test 0.9 < area(ts_shot("line")) / (40 * 6) < 1.1
    # the order of the names is the order of drawing
    @test ts_shot("circle", "bullseye")[50, 100] == red
    @test ts_shot("bullseye", "circle")[50, 100] == white
    @test ts_shot("circle", "cross", "bullseye")[43, 107] == red
end
ts_w = test_run(ts; visible = false, save = false, size = (200, 100))
@test ts_w.events.label == ["shapes", "others"]
for (ts_from, ts_to, ts_msg) in (
    ("type = \"circle\"", "type = \"disk\"", "unknown type \"disk\""),
    ("style = \"dot\"", "style = \"star\"", "unknown style"),
    ("style = \"dot\"", "style = \"dot\"\nline_width = 2", "line_width"),
    ("size = [40, 20]", "size = [40, 0]", "size must be"),
    ("size = 60\n", "", "\"size\" is missing"),
    ("line_color = \"red\"\n", "", "requires \"line_color\""),
    ("angle = 90", "angle = \"90\"", "angle must be"),
    ("[[-20, 0], [20, 0]]", "[[-20, 0]]", "at least 2 points"),
    ("[0, 40]]", "[0]]", "at least 3 points"),
)
    @test occursin(ts_from, ts_toml)
    write(ts_file, replace(ts_toml, ts_from => ts_to; count = 1))
    ts_err = try
        test_load(ts_file)
        ""
    catch err
        err isa ArgumentError ? err.msg : "not an ArgumentError: $err"
    end
    @test occursin(ts_msg, ts_err)
end

# power saving: state of the monitor
ts_drm = mktempdir()
for (d, st, on) in (
    ("card0-DP-1", "disconnected", "Off"), ("card1-DP-1", "connected", "Off"),
    ("card0-DP-2", "connected", "Off"), ("card1-DP-2", "connected", "On"),
    ("card1-HDMI-A-1", "disconnected", "Off"),
)
    mkdir(joinpath(ts_drm, d))
    write(joinpath(ts_drm, d, "status"), st * "\n")
    # as reported for a sleeping monitor
    write(joinpath(ts_drm, d, "enabled"), (on == "On" ? "enabled" : "disabled") * "\n")
    write(joinpath(ts_drm, d, "dpms"), on * "\n")
end
@test NA._test_monitor_asleep("DP-1"; dir = ts_drm) === true
@test NA._test_monitor_asleep("DP-2"; dir = ts_drm) === false
@test isnothing(NA._test_monitor_asleep("HDMI-A-1"; dir = ts_drm))
@test isnothing(NA._test_monitor_asleep("screen"; dir = ts_drm))
@test isnothing(NA._test_monitor_asleep("DP-1"; dir = joinpath(ts_drm, "none")))
# power saving: settings of the desktop
ts_kde = """
[AC][Display]
DimDisplayIdleTimeoutSec=120
TurnOffDisplayIdleTimeoutSec=300

[AC][SuspendAndShutdown]
AutoSuspendIdleTimeoutSec=60

[Battery][Display]
DimDisplayWhenIdle=false
TurnOffDisplayWhenIdle=false

[LowBattery][Display]
DimDisplayWhenIdle=false
"""
@test NA._test_idle_kde(ts_kde, "AC") == 120
@test NA._test_idle_kde(ts_kde, "Battery") == Inf
@test isnan(NA._test_idle_kde(ts_kde, "LowBattery"))
@test isnan(NA._test_idle_kde("", "AC"))
@test NA._test_idle_gnome("uint32 300\n") == 300
@test NA._test_idle_gnome("uint32 0\n") == Inf
@test NA._test_idle_gnome("") == Inf
ts_xset = "DPMS (Display Power Management Signaling):\n  Standby: 0    Suspend: 900    Off: 1200\n  DPMS is Enabled\n  Monitor is On\n"
@test NA._test_idle_x11(ts_xset) == 900
@test NA._test_idle_x11(replace(ts_xset, "Enabled" => "Disabled")) == Inf
@test NA._test_idle_x11("  Server does not have the DPMS Extension\n") == Inf
# state of the monitor with X11
@test !NA._test_asleep_x11(ts_xset)
@test NA._test_asleep_x11(replace(ts_xset, "is On" => "is Off"))
@test NA._test_asleep_x11(replace(ts_xset, "is On" => "is in Standby"))
@test !NA._test_asleep_x11("")
@test NA._test_read(`no-such-program-na`) == ""

# block of the power saving
@test contains(string(NA._test_block_cmd("KDE")), "systemd-inhibit")
@test contains(string(NA._test_block_cmd("ubuntu:GNOME")), "gnome-session-inhibit")
@test isnothing(NA._test_block_cmd("XFCE"))
withenv("XDG_CURRENT_DESKTOP" => "XFCE") do
    @test isnothing(NA._test_block_power())
end
# the program is not installed
withenv("XDG_CURRENT_DESKTOP" => "KDE", "PATH" => mktempdir()) do
    @test isnothing(NA._test_block_power())
end

# gamma correction
ts_g = test_load(joinpath(te_dir, "tester-test-gamma.toml"))
@test ts_g.window["gamma_correction"]
@test_throws "requires gamma of the monitor" test_run(ts_g; visible = false, save = false)
ts_w = test_run(ts_g; settings = joinpath(te_dir, "tester-test-settings.toml"),
    visible = false, size = (200, 100))
@test ts_w.header[:gamma] == [2.2, 2.2, 2.2] && nrow(ts_w.events) == 6
@test any(
    contains("gamma = [2.2, 2.2, 2.2]"),
    [
        read(f, String) for f in readdir(joinpath(te_dir, "data"); join = true) if
        endswith(f, "_info.toml")
    ],
)
# not used by experiments without gamma_correction
ts_w = test_run(ts; settings = joinpath(te_dir, "tester-test-settings.toml"),
    visible = false, save = false, size = (200, 100))
@test !haskey(ts_w.header, :gamma)
# values sent to the monitor: pixel of the back buffer at the center of the window and in its corner
# `(:)`: all pixels
function ts_sent(w, all = nothing)
    NA._test_render(w)
    px = zeros(UInt8, 3, 200, 100)
    GLMakie.glBindFramebuffer(GLMakie.GL_READ_FRAMEBUFFER, 0)
    GLMakie.glReadBuffer(GLMakie.GL_BACK)
    GLMakie.glPixelStorei(GLMakie.GL_PACK_ALIGNMENT, 1)
    GLMakie.glReadPixels(0, 0, 200, 100, GLMakie.GL_RGB, GLMakie.GL_UNSIGNED_BYTE, px)
    isnothing(all) || return Int64.(px)
    return Int64.(px[:, 100, 50]), Int64.(px[:, 1, 1])
end
_, ts_stim = NA._test_plan(ts_g, NA.Random.Xoshiro(1))
for ts_gamma in (nothing, 2.2, [1.8, 2.2, 2.6])
    test_window(; visible = false, size = (200, 100), bg = :gray50, gamma = ts_gamma) do w
        ts_e = isnothing(ts_gamma) ? ones(3) : ts_gamma .* ones(3)
        ts_f(c) = [round(Int64, 255 * (c[i] / 255)^(1 / ts_e[i])) for i = 1:3]
        for s in ts_stim
            s = NA._TestStimulus(s.fields, nothing)
            NA._test_plot!(
                w,
                s,
                Dict{String, Any}(),
                NA._test_units("px", 1.0, nothing),
            )
            s.plot.visible = true
            c = s.fields["color"]
            c = [parse(Int64, c[i:(i + 1)]; base = 16) for i in (2, 4, 6)]
            ts_px, ts_bg = ts_sent(w)
            @test ts_px == ts_f(c)
            @test ts_bg == ts_f([128, 128, 128]) || ts_bg == ts_f([127, 127, 127])
            s.plot.visible = false
        end
    end
end
@test_throws ArgumentError test_window(; visible = false, gamma = [2.2, 2.2])
@test_throws ArgumentError test_window(; visible = false, gamma = 0)
for (ts_from, ts_to) in ("= 2.2 " => "= [2.2, 2.1] ", "= 2.2 " => "= \"2.2\" ")
    write(
        joinpath(te_dir, "set.toml"),
        replace(
            read(joinpath(te_dir, "tester-test-settings.toml"), String),
            ts_from => ts_to,
        ),
    )
    @test_throws "gamma must be" NA._test_settings(joinpath(te_dir, "set.toml"))
end

# dithering: the mean of the values sent to the monitor is not limited to 256 levels
ts_g = test_load(joinpath(te_dir, "tester-test-dither.toml"))
@test ts_g.window["dither"] && ts_g.window["background"] == GLMakie.RGBf(0.5, 0.5, 0.5)
ts_w = test_run(ts_g; settings = joinpath(te_dir, "tester-test-settings.toml"),
    visible = false, save = false, size = (200, 100))
@test ts_w.header[:dither]
_, ts_stim = NA._test_plan(ts_g, NA.Random.Xoshiro(1))
for ts_dither in (true, false)
    test_window(; visible = false, size = (200, 100), bg = ts_g.window["background"],
        gamma = 2.2, dither = ts_dither) do w
        for s in ts_stim
            s = NA._TestStimulus(s.fields, nothing)
            NA._test_plot!(w, s, Dict{String, Any}(),
                NA._test_units("px", 1.0, nothing))
            s.plot.visible = true
            GLMakie.translate!(s.plot, 0, 0, s.fields["type"] == "grating" ? 1 : 2)
        end
        ts_px = zeros(3, 200, 100)
        for _ = 1:50
            ts_px .+= ts_sent(w, :) ./ 50
        end
        # columns of the grating below the patch
        ts_x = (1:200) .- 100.5
        ts_l = 0.5 .* (1 .+ 0.004 .* cospi.(2 .* 0.02 .* ts_x))
        ts_col = vec(sum(ts_px[1, :, 1:30]; dims = 2)) ./ 30
        ts_err = maximum(abs, ts_col .- 255 .* ts_l .^ (1 / 2.2))
        ts_patch = sum(ts_px[:, 91:110, 41:60]) / 1200
        if ts_dither
            # 5 SD of the mean of 1500 values, 0.5 levels at most
            @test ts_err < 5 * 0.5 / sqrt(1500)
            @test ts_patch ≈ 255 * 0.503^(1 / 2.2) atol = 0.02
            @test ts_px[1, :, :] == ts_px[2, :, :] == ts_px[3, :, :]
            # new noise in each frame
            @test ts_sent(w, :) != ts_sent(w, :)
        else
            @test all(isinteger, round.(ts_px; digits = 6)) && ts_err > 0.2
            @test ts_sent(w, :) == ts_sent(w, :)
        end
    end
end
# levels that can be shown exactly have no noise
test_window(; visible = false, size = (200, 100), bg = GLMakie.RGBf(100 / 255, 0, 1),
    dither = true) do w
    @test all(all(ts_sent(w, :) .== [100, 0, 255]) for _ = 1:20)
end

# gratings, Gabor patches, checkerboards and noise
ts = test_load(joinpath(te_dir, "tester-test-patterns.toml"))
ts_row = Dict{String, Any}("angle" => 45, "seed" => 1)
ts_u = NA._test_units("px", 1.0, nothing)
ts_field(k, x...) = NA._test_stimulus(
    merge(ts.stimuli[k], Dict{String, Any}(x...)), ts_row, te_dir, k)
ts_pattern(k, x...; kwargs...) =
    NA._test_pattern(ts_field(k, x...), ts_u, "gray50"; kwargs...)
ts_red(img) = Float64.(getfield.(img, :r))
ts_opacity(img) = Float64.(getfield.(img, :alpha))
ts_bg = Float64(GLMakie.to_color("gray50").r)
# grating: 4 cycles in 80 px, a bright bar in the center, vertical bars; Michelson contrast
ts_img = ts_red(ts_pattern("grating"))
@test size(ts_img) == (80, 40) && all(ts_img .== ts_img[:, 1])
@test ts_img ≈ reverse(ts_img; dims = 1) && ts_img[40, 1] > ts_bg > ts_img[30, 1]
@test ts_img[:, 1] ≈ ts_bg .* (1 .+ 0.5 .* cospi.(2 .* 0.05 .* ((1:80) .- 40.5))) atol =
    1e-6
# phase: 90° moves the bars by a quarter of a cycle (5 px) to the left
@test ts_red(ts_pattern("grating", "phase" => 90))[1:75, 1] ≈
      ts_red(ts_pattern("grating"))[6:80, 1] atol = 1e-6
# reversed: the same contrast with the opposite sign
@test ts_red(ts_pattern("grating")) .+ ts_red(ts_pattern("grating"; reversed = true)) ≈
      fill(2 * ts_bg, 80, 40) atol = 1e-4
# horizontal bars of 10 px, half red, half blue
ts_img = ts_pattern("bars")
@test all(ts_img .== ts_img[1:1, :])
@test count(==(GLMakie.RGBAf(1, 0, 0, 1)), ts_img[1, :]) == 20 ==
      count(==(GLMakie.RGBAf(0, 0, 1, 1)), ts_img[1, :])
@test all(ts_img[1, 17:24] .== GLMakie.RGBAf(1, 0, 0, 1))
# Gabor: SD of the mask 10 px; rotated counterclockwise: constant along the direction of 135°
ts_img = ts_pattern("gabor")
@test ts_opacity(ts_img)[40, 40] > 0.99
@test ts_opacity(ts_img)[50, 40] ≈ exp(-(9.5^2 + 0.5^2) / 200) atol = 1e-6
@test ts_red(ts_img)[30, 50] ≈ ts_red(ts_img)[40, 40] atol = 1e-6
@test abs(ts_red(ts_img)[44, 44] - ts_red(ts_img)[40, 40]) > 0.5
# checkerboard: four checks meet in the center, as many bright as dark pixels
ts_img = ts_red(ts_pattern("checkerboard"))
@test ts_img[41, 41] == ts_img[40, 40] == ts_img[50, 50] > 0.99
@test ts_img[40, 41] == ts_img[41, 40] == ts_img[51, 50] < 0.01
@test count(>(0.5), ts_img) == 3200
@test ts_red(ts_pattern("checkerboard"; reversed = true)) ≈ 2 * ts_bg .- ts_img
@test pi * 29^2 < sum(ts_opacity(ts_pattern("disk"))) < pi * 31^2
@test ts_opacity(ts_pattern("disk"))[1, 1] == 0
# noise: the same picture for the same seed
@test ts_pattern("binary") == ts_pattern("binary") != ts_pattern("binary", "seed" => 2)
ts_img = ts_red(ts_pattern("binary"))
@test all(ts_img[1:4, 1:4] .== ts_img[1, 1]) && length(unique(ts_img)) == 2
ts_img = ts_red(ts_pattern("uniform")) ./ ts_bg .- 1
@test 0.39 < maximum(ts_img) <= 0.4 + 1e-6 && abs(sum(ts_img) / 6400) < 0.02
ts_img = ts_red(ts_pattern("gauss")) ./ ts_bg .- 1
@test sqrt(sum(abs2, ts_img) / 6400) ≈ 0.2 atol = 0.01
# degrees: cycles per degree in the center of the screen
ts_deg = NA._test_units("deg", 40.0, 57.29)
ts_img = ts_red(
    NA._test_pattern(
        ts_field("grating", "size" => 4, "spatial_frequency" => 1), ts_deg, "gray50"))
@test size(ts_img) == (160, 160)
@test count(diff(ts_img[:, 1] .> ts_bg) .!= 0) == 8 # 4 cycles

# whole numbers of frames in a cycle
@test NA._test_cycle(59.94, 12.0, "flicker", 2) == 5
@test NA._test_cycle(59.94, 8.57, "flicker", 2) == 7
@test NA._test_cycle(60.0, 60.0, "reversal", 1) == 1
@test_throws "the closest: 12.0, 15.0" NA._test_cycle(60.0, 13.0, "flicker", 2)
@test_throws "the closest: 20.0, 30.0" NA._test_cycle(60.0, 25.0, "flicker", 2)
@test_throws ArgumentError NA._test_cycle(60.0, 60.0, "flicker", 2)

# flicker and reversal in the window, frame by frame (frames may be skipped on a busy computer:
# compared by their numbers)
test_window(; visible = false, size = (200, 100)) do w
    ts_shown(k, n) = begin
        s = NA._TestStimulus(ts_field(k), nothing)
        NA._test_plot!(w, s, Dict{String, Any}(), ts_u)
        p = NA._test_plots([s])
        frame, out = Int64[], Float64[]
        NA._test_show!(w, p, n, k, Returns(false)) do i
            NA._test_animate!([s], i)
            push!(frame, i)
            # pixel to the upper right of the center
            return push!(out, GLMakie.colorbuffer(w.screen)[50, 101].r)
        end
        @test !any(x -> x.visible[], p)
        @test frame[1] == 0 && length(unique(out .> 0.9)) == 2
        return frame, out .> 0.9
    end
    # 12 Hz: 3 frames on, 2 off
    frame, on = ts_shown("flicker", 30)
    @test on == (mod.(frame, 5) .< 3)
    # 10 reversals per second: every 6 frames
    frame, on = ts_shown("checkerboard", 48)
    @test on == (mod.(frame, 12) .< 6)
end
ts_w = test_run(ts; visible = false, save = false, size = (200, 100))
@test ts_w.events.label ==
      ["gabor", "noise", "gabor", "noise", "static", "reversal"]

# errors
for (k, x, msg) in (
    ("grating", ["contrast" => 1.5], "contrast must be"),
    ("grating", ["wave" => "saw"], "unknown wave"),
    ("grating", ["sd" => 5], "requires mask"),
    ("grating", ["mask" => "ring"], "unknown mask"),
    ("grating", ["phase" => "0"], "phase must be"),
    ("grating", ["colors" => Any["red"]], "2 colors"),
    ("grating", ["colors" => Any[0.2, 1.2]], "0 to 1"),
    ("gabor", ["mask" => "none"], "mask"),
    ("checkerboard", ["check" => 0], "check must be"),
    ("checkerboard", ["flicker" => 10], "cannot be used together"),
    ("binary", ["seed" => -1], "seed must be"),
    ("binary", ["style" => "pink"], "unknown style"),
    ("binary", ["reversal" => 2], "reversal"),
    ("flicker", ["flicker" => 0], "flicker must be"),
)
    @test_throws msg ts_field(k, x...)
end
@test_throws "2 pixels per cycle" ts_pattern("grating", "spatial_frequency" => 0.6)
@test_throws "black background" NA._test_pattern(ts_field("grating"), ts_u, "black")
@test_throws "must be ≤ 0.25" NA._test_pattern(
    ts_field("grating"), ts_u, GLMakie.RGBf(0.8, 0.8, 0.8))
# also when the file is loaded
write(
    joinpath(te_dir, "black.toml"),
    replace(
        read(joinpath(te_dir, "tester-test-patterns.toml"), String),
        "gray50" => "black",
    ),
)
@test_throws "black background" test_load(joinpath(te_dir, "black.toml"))

# stimuli in scripts
test_window(; visible = false, size = (200, 100)) do w
    p = test_stimulus!(
        w,
        "checkerboard";
        size = (80, 40),
        check = 10,
        colors = [:white, :black],
    )
    @test !p.visible[]
    p.visible = true
    @test GLMakie.colorbuffer(w.screen)[50, 101] == GLMakie.RGBf(1, 1, 1)
    p = test_stimulus!(w, "image"; file = joinpath(te_dir, "tester-test-picture.png"))
    @test p isa GLMakie.Image
    @test_throws "\"size\" is missing" test_stimulus!(w, "circle")
end

# gamma from measured luminances
ts_v = range(0, 1; length = 9)
ts_fit = test_gamma(ts_v, 0.5 .+ 120 .* ts_v .^ 2.3)
@test ts_fit.gamma ≈ 2.3 atol = 1e-4
@test ts_fit.l_min ≈ 0.5 atol = 1e-3
@test ts_fit.l_max ≈ 120.5 atol = 1e-3
@test ts_fit.max_error < 1e-5
# black darker than 0 is not possible; not a power function
@test test_gamma(ts_v, max.(0, 100 .* ts_v .- 5)).l_min == 0
@test test_gamma(ts_v, 100 ./ (1 .+ exp.(-10 .* (ts_v .- 0.5)))).max_error > 0.02
@test_throws ArgumentError test_gamma([0, 0.5, 1], [0, 20, 100])
@test_throws ArgumentError test_gamma(ts_v, reverse(ts_v))
@test_throws ArgumentError test_gamma(ts_v, [1, 2])
@test_throws ArgumentError test_gamma(255 .* ts_v, ts_v)

# responses: keys pressed at given steps of the trials; the screen is checked at the onset
tr_plan, tr_stim = NA._test_plan(te, NA.Random.Xoshiro(7))
tr_tab, tr_rows = NA._test_trials(tr_plan)
tr_shown = String[]
tr_w = test_window(; visible = false, size = (300, 200), bg = :black) do w
    img = Dict{String, Any}(
        joinpath(te_dir, "tester-test-picture.png") =>
            FileIO.load(joinpath(te_dir, "tester-test-picture.png")),
    )
    for s in tr_stim
        NA._test_plot!(w, s, img, NA._test_units("cm", 30.0, nothing))
    end
    test_prepare!(w)
    # the image: 1:1, upright, centered (top half red, left half green)
    p = only(s.plot for s in tr_stim if s.fields["type"] == "image")
    p.visible = true
    test_flip!(w)
    px = GLMakie.RGBf.(GLMakie.colorbuffer(w.screen))
    @test px[91, 131] == GLMakie.RGBf(1, 1, 0) && px[91, 170] == GLMakie.RGBf(1, 0, 0)
    @test px[110, 131] == GLMakie.RGBf(0, 1, 0)
    @test count(!=(GLMakie.RGBf(0, 0, 0)), px) == 20 * 40 - 10 * 20
    p.visible = false
    w.trials = tr_tab
    # trial 1: key a in the target, 2: key b in the next step, 3: a key that is not accepted
    done = Set{Int64}()
    GLMakie.on(w.screen.render_tick) do _
        nrow(w.events) == 0 && return nothing
        k = w.trial
        # stimuli of the feedback on the screen
        for s in tr_stim
            w.events.label[end] == "feedback" &&
                w.events.trial[end] == k &&
                s.plot.visible[] &&
                w.pending == 0 &&
                length(tr_shown) < k &&
                push!(tr_shown, s.fields["text"])
        end
        key, step =
            k == 1 ? (GLMakie.Keyboard.a, "target") :
            k == 2 ? (GLMakie.Keyboard.b, "wait") : (GLMakie.Keyboard.c, "target")
        # in the events the step is logged after the flip of its onset
        if k <= 3 && !(k in done) && w.events.label[end] == step && w.events.trial[end] == k
            push!(done, k)
            GLMakie.events(w.scene).keyboardbutton[] =
                GLMakie.Makie.KeyEvent(key, GLMakie.Keyboard.press)
        end
        return nothing
    end
    for i = 2:5
        NA._test_run_trial!(w, tr_plan[i], tr_rows[i])
    end
end
# only the trials that were run are kept
@test nrow(tr_w.trials) == 4
@test isequal(tr_w.trials.response, ["a", "b", missing, missing])
tr_ans = coalesce.(tr_w.trials.answer, "")
@test tr_w.trials.correct == (["a", "b", "", ""] .== tr_ans)
@test tr_shown == ifelse.(tr_w.trials.correct, "OK", "\$5 lost")
@test all(tr_w.trials.rt[1:2] .> 0) && tr_w.trials.rt[2] > 3 / 60
@test tr_w.keys.key == ["a", "b", "c"]

true

@info "Test: visual stimuli that change in time"
tv = test_load(joinpath(te_dir, "tester-test-motion.toml"))
tv_u = NA._test_units("px", 1.0, nothing)
tv_field(k, x...) = NA._test_stimulus(
    merge(tv.stimuli[k], Dict{String, Any}(x...)),
    Dict{String, Any}("direction" => 0, "seed" => 1), te_dir, k)
function tv_stim(w, k, x...)
    f = tv_field(k, x...)
    images = Dict{String, Any}()
    f["type"] == "image" && (images[f["file"]] = FileIO.load(f["file"]))
    f["type"] == "movie" && (images[f["file"]] = NA._test_movie_load(f["file"]))
    s = NA._TestStimulus(f, nothing)
    NA._test_plot!(w, s, images, tv_u)
    return s
end
# picture of the refresh `i` (nothing: not animated): colors × x × y, y upwards
function tv_shot(w, s, i = nothing)
    plots = NA._test_plots([s])
    foreach(p -> p.visible = true, plots)
    isnothing(i) || NA._test_animate!([s], i)
    img = GLMakie.colorbuffer(w.screen)
    foreach(p -> p.visible = false, plots)
    return [
        Float64(getfield(img[101 - y, x], c)) for c in (:r, :g, :b), x = 1:200, y = 1:100
    ]
end
tv_bg = Float64(GLMakie.to_color("gray50").r)
# x and y of the center of the pixels different from the background
function tv_center(img)
    k = findall(x -> abs(x - tv_bg) > 0.1, img[1, :, :])
    return (sum(i[1] for i in k), sum(i[2] for i in k)) ./ length(k) .- (100.5, 50.5)
end

test_window(; visible = false, size = (200, 100), bg = "gray50") do w
    # exact frequencies, independent of the measured refresh rate
    w.refresh_rate = 60.0

    # drifting gratings (graphics card) = static ones (calculated in Julia)
    # 5 Hz: 1/4 of a cycle in 3 frames, towards `angle`
    for (k, phase, sgn) in (("drift", 0, 1), ("gabor", 70, -1))
        s = tv_stim(w, k)
        for (i, deg) in ((0, 0), (3, 90), (6, 180), (12, 0))
            a = tv_shot(w, s, i)
            b = tv_shot(w, tv_stim(w, k, "drift" => 0, "phase" => phase - sgn * deg))
            @test maximum(abs, a .- b) <= 1.01 / 255
            @test maximum(abs, a .- tv_bg) > 0.4
        end
    end
    @test_throws "2 frames per cycle" tv_stim(w, "drift", "drift" => 31)

    # dynamic noise: a new picture each 3 frames, the same values as calculated in Julia
    s = tv_stim(w, "noise")
    tv_key(k) = NA._test_noise_key(1, k)
    for (i, k) in ((0, 0), (2, 0), (3, 1), (7, 2))
        img = tv_shot(w, s, i)[1, 61:140, 31:70]
        r = [NA._test_pcg3d(UInt32(x), UInt32(y), tv_key(k))[1] >> 31 for x = 0:19, y = 0:9]
        @test (img .> 0.5) == (repeat(r; inner = (4, 4)) .== 1)
    end
    # distribution
    img =
        tv_shot(w, tv_stim(w, "noise", "element" => 1, "style" => "uniform"), 0)[
            1,
            61:140,
            31:70,
        ] ./ tv_bg .- 1
    @test minimum(img) < -0.98 && maximum(img) > 0.98 && abs(sum(img) / 3200) < 0.04
    @test sum(abs2, img) / 3200 ≈ 1 / 3 atol = 0.03
    img =
        tv_shot(
            w,
            tv_stim(w, "noise", "element" => 1, "style" => "gauss", "contrast" => 0.2),
            0,
        )[
            1,
            61:140,
            31:70,
        ] ./ tv_bg .- 1
    @test sqrt(sum(abs2, img) / 3200) ≈ 0.2 atol = 0.01
    @test_throws "rate = 25.0 is not possible" tv_stim(w, "noise", "rate" => 25)

    # movie: 10 frames, 30 per second, gray levels 20 * k, a red square in the upper left corner
    s = tv_stim(w, "movie")
    @test length(s.movie.frames) == 10 && s.movie.fps == 30
    for (i, k) in ((0, 0), (1, 0), (2, 1), (7, 3), (18, 9), (40, 9))
        img = round.(Int64, 255 .* tv_shot(w, s, i))
        @test img[:, 100, 50] == fill(20 * k, 3)
        @test all(img[:, 85:92, 55:62] .== [255, 0, 0]) && img[:, 93, 62] == fill(20 * k, 3)
    end
    s = tv_stim(w, "movie", "loop" => true)
    @test round(Int64, 255 * tv_shot(w, s, 22)[1, 100, 50]) == 20
    # drawn with a mask: opacity 1/2 in the center, nothing in the corners
    s = tv_stim(w, "movie", "mask" => "circle", "opacity" => 0.5)
    img = tv_shot(w, s, 18)
    @test img[1, 100, 50] ≈ (180 / 255 + tv_bg) / 2 atol = 1.01 / 255
    @test img[1, 85, 62] ≈ tv_bg atol = 1.01 / 255
    # opacity and sinusoidal flicker together
    s = tv_stim(w, "movie", "opacity" => 0.5, "flicker" => 15, "flicker_wave" => "sin")
    for (i, a) in ((0, 0.25), (1, 0.5), (2, 0.25), (3, 0))
        @test tv_shot(w, s, i)[1, 88, 58] ≈ a + (1 - a) * tv_bg atol = 1.01 / 255
    end
    @test_throws "cannot be loaded" NA._test_movie_load(
        joinpath(te_dir, "tester-test-motion.csv"),
    )
    @test_throws "does not fit in the memory" NA._test_movie_load(
        joinpath(te_dir, "tester-test-movie.mkv"); memory = 5000.0)

    # sinusoidal flicker: 7 Hz (not a whole number of frames), starts at the maximum
    for (k, x) in (
        ("sin", ()),
        (
            "text",
            (
                "text" => "■",
                "size" => 60,
                "flicker" => 7,
                "flicker_wave" => "sin",
                "flicker_phase" => 90,
            ),
        ),
    )
        s = tv_stim(w, k, x...)
        img = [maximum(tv_shot(w, s, i)[1, :, :]) for i = 0:20]
        lev = tv_bg .+ (1 - tv_bg) .* (1 .+ cospi.(2 .* 7 .* (0:20) ./ 60)) ./ 2
        @test maximum(abs, img .- lev) <= 1.01 / 255
    end
    @test_throws "2 frames per cycle" tv_stim(w, "sin", "flicker" => 31)

    # motion: 1 px per frame to the right, a sinusoid of 20 px up and down
    s = tv_stim(w, "moving")
    for i in (0, 10, 15, 45)
        @test all(abs.(tv_center(tv_shot(w, s, i)) .- (i, 20 * sinpi(2 * i / 60))) .< 0.6)
    end
    # both pictures of a pattern reversal move
    s = tv_stim(
        w,
        "radial",
        "size" => 40,
        "motion" => Dict{String, Any}("velocity" => Any[60, 0]),
    )
    @test all(abs.(tv_center(tv_shot(w, s, 9)) .- (9, 0)) .< 0.6)

    # radial checkerboard: 8 sectors, 4 rings of 10 px
    s = tv_stim(w, "radial")
    img = tv_shot(w, s, 0)
    px(r, deg) =
        img[1, round(Int64, 100.5 + r * cosd(deg)), round(Int64, 50.5 + r * sind(deg))] >
        0.5
    @test [px(r, 22.5) for r in (5, 15, 25, 35)] == [true, false, true, false]
    @test [px(25, d) for d = 22.5:45:360] == repeat([true, false], 4)
    @test img[1, 100, 95] ≈ tv_bg atol = 1.01 / 255 # beyond the disk
    @test (tv_shot(w, s, 6)[1, 125, 58] > 0.5) != (img[1, 125, 58] > 0.5)

    # opacity of a shape: the outline does not add to the inside; the edges at 16 and 24 px
    img = tv_shot(w, tv_stim(w, "shape"))
    @test img[:, 100, 50] ≈ fill((1 + tv_bg) / 2, 3) atol = 1.01 / 255
    for x in (118, 122)
        @test img[:, x, 50] ≈ [1 + tv_bg, tv_bg, tv_bg] ./ 2 atol = 1.01 / 255
    end
    @test img[:, 126, 50] ≈ fill(tv_bg, 3) atol = 1.01 / 255
    # drawn from its outline (opacity < 1) = drawn by Makie, except for the edges
    for x in (("color" => "blue",), ("type" => "rectangle", "angle" => 30))
        a = tv_shot(w, tv_stim(w, "shape", "opacity" => 1, x...))
        b = tv_shot(w, tv_stim(w, "shape", "opacity" => 0.9999, x...))
        @test count(>(0.02), abs.(a .- b)) < 0.02 * length(a)
        @test maximum(abs, a .- b) < 0.6
    end
    img = tv_shot(w, tv_stim(w, "text", "opacity" => 0.5, "text" => "■", "size" => 60))
    @test maximum(img) ≈ (1 + tv_bg) / 2 atol = 1.01 / 255

    # masks and rotation of images
    a = tv_shot(w, tv_stim(w, "picture"))
    b = tv_shot(w, tv_stim(w, "picture", "mask" => "circle"))
    @test b[:, 95:106, 45:56] ≈ a[:, 95:106, 45:56] atol = 1.01 / 255
    @test b[1, 81, 50 + 19] ≈ tv_bg atol = 0.02
    # a quarter of a turn, counterclockwise
    s = tv_stim(w, "movie", "angle" => 90)
    img = tv_shot(w, s, 18)
    @test all(img[:, 90:94, 36:40] .≈ [1, 0, 0]) # upper left => lower left
    @test sort(unique(round.(first.(s.outline)))) == [-12, 12] &&
          sort(unique(round.(last.(s.outline)))) == [-16, 16]
    # text: vertical, also its outline
    s = tv_stim(w, "text")
    k = findall(>(0.8), tv_shot(w, s)[1, :, :])
    @test -(-)(extrema(i[2] for i in k)...) > 2 * -(-)(extrema(i[1] for i in k)...)
    @test -(-)(extrema(last, s.outline)...) > 2 * -(-)(extrema(first, s.outline)...)
end

# random dots: the state, without the window
function tv_dots(;
    n = 1000,
    n_signal = 500,
    lifetime = 0,
    position = false,
    different = false,
    seed = 1,
)
    d = NA._TestDots(GLMakie.Point2f(0, 0), (50.0, 50.0), true, n_signal, 0.0, 2.0,
        lifetime, position, different, fill((0.0, 0.0), n), zeros(n), zeros(Int64, n),
        collect(1:n),
        NA.Random.Xoshiro(0), 0)
    NA._test_dots_start!(d, seed)
    return d
end
# dots that moved by 2 px to the right
tv_right(a, b) = [
    isapprox(q[1] - p[1], 2; atol = 1e-9) && isapprox(q[2], p[2]; atol = 1e-9) for
    (p, q) in zip(a, b)
]
tv_step(d) = (a = copy(d.xy); NA._test_dots_step!(d); tv_right(a, d.xy))
d = tv_dots()
@test all(p -> all(abs.(p) .<= 50), d.xy)
a, b = tv_step(d), tv_step(d)
@test 470 <= count(a) <= 500 && count(a .!= b) < 40 # a few return at the opposite side
xy = copy(d.xy)
NA._test_dots_step!(d)
# all dots move by 2 px
@test count(hypot(q[1] - p[1], q[2] - p[2]) ≈ 2 for (p, q) in zip(xy, d.xy)) > 940
for _ = 1:500
    NA._test_dots_step!(d)
end
@test all(p -> all(abs.(p) .<= 50), d.xy)
# still uniform: visible part of the square = pi / 4
@test count(p -> !isnan(p[1]), NA._test_dots_points(d)) / 1000 ≈ pi / 4 atol = 0.05
@test all(k -> 200 < count(p -> 25 * k < p[1] + 50 <= 25 * (k + 1), d.xy) < 300, 0:3)
d = tv_dots(; different = true)
a, b = tv_step(d), tv_step(d)
@test 470 <= count(a) <= 500 && 400 < count(a .!= b) < 600
d = tv_dots(; n_signal = 0)
@test count(tv_step(d)) == 0
d = tv_dots(; n_signal = 0, position = true)
xy = copy(d.xy)
NA._test_dots_step!(d)
@test count(hypot(q[1] - p[1], q[2] - p[2]) < 3 for (p, q) in zip(xy, d.xy)) < 20
# lifetime 5 frames: 1/5 of the dots replaced in each frame
d = tv_dots(; n_signal = 1000, lifetime = 5)
@test all(740 < count(tv_step(d)) < 840 for _ = 1:10)

test_window(; visible = false, size = (200, 100), bg = "gray50") do w
    w.refresh_rate = 60.0
    s = tv_stim(w, "dots", "seed" => 5)
    @test s.dots.lifetime == 6 && s.dots.step == 1 &&
          s.dots.n_signal == round(0.5 * round(200 * 4 / pi))
    # after dropped frames: the same picture as without them; the same again
    a = tv_shot(w, s, 0)
    b = [tv_shot(w, s, i) for i = 1:5][end]
    @test a != b && maximum(a) == 1
    @test tv_shot(w, s, 0) == a && tv_shot(w, s, 5) == b
    # without a seed: different in each presentation
    s = tv_stim(w, "dots")
    NA._test_seed!([s], 1)
    a = tv_shot(w, s, 0)
    NA._test_seed!([s], 2)
    @test tv_shot(w, s, 0) != a
end

# whole experiment
tv_plan(seed) = NA._test_plan(tv, NA.Random.Xoshiro(seed))[1]
tv_seeds(plan) = [s.seed for t in plan for s in t.steps]
@test tv_seeds(tv_plan(3)) == tv_seeds(tv_plan(3)) != tv_seeds(tv_plan(4))
# only the steps with random stimuli without a seed
@test (tv_seeds(tv_plan(3)) .> 0) == [false, true, false, false, true, false, false]
tv_w = test_run(tv; visible = false, save = false, size = (200, 100))
@test tv_w.events.label == [repeat(["patterns", "dots", "click"], 2); "movie"]
@test tv_w.events.frames == [fill(6, 6); 24]
# clicks on a moving stimulus: 5 px to the right and 10 px up after 5 frames
test_window(; visible = false, size = (200, 100)) do w
    w.refresh_rate = 60.0
    plan, stimuli = NA._test_plan(tv, NA.Random.Xoshiro(3))
    images = Dict{String, Any}()
    for s in stimuli
        f = s.fields
        f["type"] == "movie" && (images[f["file"]] = NA._test_movie_load(f["file"]))
        f["type"] == "image" && (images[f["file"]] = FileIO.load(f["file"]))
        NA._test_plot!(w, s, images, tv_u)
    end
    step = plan[1].steps[3]
    o = test_show!(w; frames = 1)
    for (x, y, hit) in ((0.0, 0.0, false), (5.0, 10.0, true))
        t = o + 5.2 / 60
        empty!(w.clicks)
        empty!(w.keys)
        push!(w.clicks, ("left", x, y, t, ""))
        NA._test_key!(w, "mouse_left", t)
        r = NA._test_responses!(w, step, o)
        @test first.(r) == (hit ? ["moving"] : String[])
    end
end

# fonts
tv_font = GLMakie.Makie.assetpath("fonts", "TeXGyreHerosMakie-Bold.otf")
cp(tv_font, joinpath(te_dir, "bold.otf"))
tv_toml = read(joinpath(te_dir, "tester-test-motion.toml"), String)
write(
    joinpath(te_dir, "font.toml"),
    replace(
        tv_toml,
        "background = \"gray50\"" => "background = \"gray50\"\nfont = \"bold.otf\"",
    ),
)
tv_f = test_load(joinpath(te_dir, "font.toml"))
@test tv_f.window["font"] == joinpath(te_dir, "bold.otf")
test_window(; visible = false, size = (200, 100), bg = "gray50") do w
    a = tv_shot(w, tv_stim(w, "text"))
    b = tv_shot(w, tv_stim(w, "text", "font" => "bold.otf"))
    @test sum(b .> 0.8) > 1.2 * sum(a .> 0.8)
end
write(
    joinpath(te_dir, "font.toml"),
    replace(tv_toml, "background = \"gray50\"" => "font = \"No Such Font\""),
)
@test_throws "is not installed" test_load(joinpath(te_dir, "font.toml"))
@test_throws "not found" tv_field("text", "font" => "missing.ttf")

# scripts: animated by test_show!()
test_window(; visible = false, size = (200, 100), bg = "gray50") do w
    w.refresh_rate = 60.0
    at(x, y) = GLMakie.colorbuffer(w.screen)[101 - y, x].r > 0.9
    p = test_stimulus!(w, "circle"; size = 20, flicker = 12)
    out = Bool[]
    test_show!(i -> push!(out, at(100, 50)), w, p; frames = 10)
    @test out == repeat([true, true, true, false, false], 2)
    p = test_stimulus!(w, "checkerboard"; size = 40, check = 10, reversal = 10)
    out = Bool[]
    test_show!(i -> push!(out, at(101, 51)), w, p; frames = 24)
    @test out == repeat([true, false]; inner = 6, outer = 2)
    @test !any(
        s -> s[1].reversed isa GLMakie.AbstractPlot && s[1].reversed.visible[],
        values(w.animated),
    )
    p = test_stimulus!(w, "rectangle"; size = 10, motion = (velocity = (120, 0),))
    x = Float64[]
    test_show!(i -> push!(x, GLMakie.translation(p)[][1]), w, p; frames = 4)
    @test x ≈ [0, 2, 4, 6]
    # the same generator: the same dots; different in each presentation
    shown(rng) = begin
        p = test_stimulus!(w, "dots"; size = 80, speed = 60, rng)
        out = []
        for _ = 1:2
            test_show!(i -> i == 0 && push!(out, copy(p[1][])), w, p; frames = 2)
        end
        out
    end
    a, b = (shown(NA.Random.Xoshiro(1)) for _ = 1:2)
    @test isequal(a, b) && !isequal(a[1], a[2])
end

# errors
for (k, x, msg) in (
    ("drift", ["reversal" => 5], "cannot be used together"),
    ("drift", ["drift" => "fast"], "drift must be"),
    ("radial", ["sectors" => 7], "must be even"),
    ("radial", ["check" => 7], "cannot be used with"),
    ("radial", ["rings" => 0.5], "rings must be"),
    ("dots", ["coherence" => 50], "coherence must be"),
    ("dots", ["number" => 0], "number must be"),
    ("dots", ["noise" => "walk"], "unknown noise"),
    ("dots", ["lifetime" => 0], "lifetime must be"),
    ("sin", ["flicker_wave" => "square"], "requires flicker_wave"),
    ("shape", ["flicker_wave" => "sin"], "require \"flicker\""),
    ("shape", ["opacity" => 2], "opacity must be"),
    ("picture", ["sd" => 2], "requires mask"),
    ("moving", ["motion" => Dict{String, Any}()], "must be given"),
    ("moving", ["motion" => Dict{String, Any}("velocity" => 5)], "[x, y]"),
    ("moving", ["motion" => Dict{String, Any}("amplitude" => Any[5, 0])], "given together"),
)
    @test_throws msg tv_field(k, x...)
end

true

@info "Test: sounds"
# samples of the sounds of the experiment in the artifact, at 48 kHz
tn = test_load(joinpath(te_dir, "tester-test-sound.toml"))
@test tn.window["cursor"]
tn_field(k, x...) = NA._test_stimulus(
    merge(tn.stimuli[k], Dict{String, Any}(x...)),
    Dict{String, Any}("frequency" => 1000), te_dir, k,
)
tn_data(k, x...) = NA._test_sound_data(tn_field(k, x...), 48000.0)
tn_rms(x) = sqrt(sum(abs2, x) / length(x))
# tone: 0.05 s, amplitude -20 dB, both ears; ramps of 10 ms
tn_x = tn_data("tone")
@test tn_x isa Matrix{Float32} && size(tn_x) == (2, 2400) && tn_x[1, :] == tn_x[2, :]
@test maximum(abs, tn_x) ≈ 0.1 atol = 1e-4
@test tn_x[1, 481:1920] ≈ 0.1 .* sinpi.(2 .* 1000 .* (480:1919) ./ 48000) atol = 1e-5
@test maximum(abs, tn_x[1, 1:48]) < 0.005 && maximum(abs, tn_x[1, 2353:2400]) < 0.005
# half of the amplitude in the middle of the ramp (raised cosine)
@test maximum(abs, tn_x[1, 217:264]) ≈ 0.05 atol = 0.006
@test maximum(abs, tn_data("tone", "ramp" => 0)[1, 1:48]) ≈ 0.1 atol = 1e-4
# one ear
tn_x = tn_data("left")
@test maximum(abs, tn_x[1, :]) ≈ 10^(-6 / 20) atol = 1e-3
@test all(iszero, tn_x[2, :])
# modulation: minimum at the start and after each cycle (25 ms), depth 0.5: 1/3 of the maximum
tn_x = tn_data("modulated", "ramp" => 0)
@test maximum(abs, tn_x[1, 577:624]) ≈ 0.1 atol = 1e-3
@test maximum(abs, tn_x[1, 1177:1224]) ≈ 0.1 / 3 atol = 1e-3
# noise: RMS of a tone of the same level, the same samples for the same seed
tn_x = tn_data("white", "ramp" => 0)
@test tn_rms(tn_x) ≈ 0.1 / sqrt(2) atol = 1e-5
@test tn_x == tn_data("white", "ramp" => 0) != tn_data("white", "ramp" => 0, "seed" => 3)
tn_x = tn_data("pink", "ramp" => 0, "duration" => 4)
@test tn_rms(tn_x) ≈ 10^(-30 / 20) / sqrt(2) atol = 1e-5
# the same power in each octave; white noise: twice as much in the higher one (3 dB)
tn_oct(x, f) =
    sum(abs2, NA.rfft(Float64.(x))[(round(Int64, f * 4) + 1):round(Int64, 2f * 4)])
@test tn_oct(tn_x[1, :], 1000) / tn_oct(tn_x[1, :], 4000) ≈ 1 atol = 0.15
tn_x = tn_data("white", "ramp" => 0, "duration" => 4)
@test tn_oct(tn_x[1, :], 4000) / tn_oct(tn_x[1, :], 1000) ≈ 4 atol = 0.5
# clicks of 5 samples (0.1 ms); 40 per second
@test tn_data("click") ≈ fill(10^(-10 / 20), 2, 5)
tn_x = tn_data("train")
@test size(tn_x, 2) == 24000 && count(>(0), tn_x[1, :]) == 20 * 5
@test findall(i -> tn_x[1, i] > 0 && (i == 1 || tn_x[1, i - 1] == 0), 1:24000) ==
      1:1200:24000
# file: 1 channel, 44100 Hz, resampled to 48000 Hz without a change of the frequency
tn_x = tn_data("file")
@test size(tn_x, 2) == 4800 && all(iszero, tn_x[1, :])
@test maximum(abs, tn_x[2, 1000:3800] .- 0.5 .* sinpi.(2 .* 500 .* (999:3799) ./ 48000)) <
      1e-3
@test maximum(abs, tn_data("file", "level" => -20)) ≈ 0.05 atol = 3e-3

# default output: the sound server, also if PortAudio chooses a sound card
tn_hdmi, tn_usb = "HD-Audio Generic: HDMI 0 (hw:0,3)", "USB Audio (hw:1,0)"
@test NA._test_audio_default([tn_hdmi, tn_usb, "pulse"], 1) == 3
@test NA._test_audio_default([tn_hdmi, "pulse", "default"], 3) == 3
@test NA._test_audio_default([tn_hdmi, "", tn_usb], 3) == 3
@test NA._test_audio_default(["Speakers (Realtek)", "pulse"], 1) == 1
@test NA._test_audio_card(tn_hdmi) && !NA._test_audio_card("pulse")

# mixing: exact position of the onset, sum of the sounds, volume, limits
tn_play(x, t, l = 1, r = 1) = NA._TestPlay(
    Float32.(x), l, r, t, 1, 0, 0, NaN, NA._PLAY_WAITING, false,
)
function tn_mix(a, n, t)
    out = fill(9.0f0, 2, n)
    GC.@preserve out NA._test_mix!(a, pointer(out), n, t)
    return out
end
function tn_add!(a, p)
    i = findfirst(s -> isnothing(@atomic s.play), a.slots)
    @atomic a.slots[i].play = p
    return p
end
tn_a = NA._TestAudio(true, "", 1000.0, 0.02)
@test tn_mix(tn_a, 4, 0.0) == zeros(2, 4)
tn_p = tn_add!(tn_a, tn_play([1 2 3; 4 5 6] ./ 10, 5.006, 0.5, 1))
@test tn_mix(tn_a, 5, 5.0) == zeros(2, 5) && isnan(tn_p.onset)
tn_x = tn_mix(tn_a, 3, 5.005)
@test tn_x ≈ [0 0.05 0.1; 0 0.4 0.5] && tn_p.onset ≈ 5.006
@test (@atomic tn_p.state) == NA._PLAY_ON
@test tn_mix(tn_a, 3, 5.008) ≈ [0.15 0 0; 0.6 0 0]
@test (@atomic tn_p.state) == NA._PLAY_DONE && isnothing(@atomic tn_a.slots[1].play)
# too late: starts at once; two sounds are added and limited to 1
tn_p = tn_add!(tn_a, tn_play(fill(0.7, 2, 2), 1.0))
tn_add!(tn_a, tn_play(fill(0.7, 2, 1), 6.0))
@test tn_mix(tn_a, 3, 6.0) ≈ [1 0.7 0; 1 0.7 0] && tn_p.onset == 6.0
# stopped: fade out of 10 ms; a sound stopped before its onset is not played
tn_p = tn_add!(tn_a, tn_play(ones(2, 100), 7.0))
tn_q = tn_add!(tn_a, tn_play(ones(2, 100), 7.1))
@test tn_mix(tn_a, 5, 7.0) == ones(2, 5)
@atomic tn_p.stop = true
@atomic tn_q.stop = true
@test tn_mix(tn_a, 20, 7.005)[1, :] ≈ [0.9:-0.1:0.1; zeros(11)]
@test tn_p.pos == 14 && (@atomic tn_p.state) == NA._PLAY_DONE
@test isnan(tn_q.onset) && all(s -> isnothing(@atomic s.play), tn_a.slots)
# clock: wandering reports are averaged, a lasting shift is an interruption
tn_a = NA._TestAudio(true, "", 1000.0, 0.02)
for i = 0:2000
    NA._test_audio_clock!(tn_a, 3 + 0.01 * i + 0.004 * sinpi(2 * i / 200), 10)
    tn_a.n += 10
end
@test tn_a.t0 ≈ 3 atol = 1e-3
@test (@atomic tn_a.gaps) == 0
for i = 2001:2100
    NA._test_audio_clock!(tn_a, 3.05 + 0.01 * i, 10)
    tn_a.n += 10
end
@test tn_a.t0 ≈ 3.05 atol = 1e-3
@test (@atomic tn_a.gaps) == 1

# the experiment in a hidden window: sounds are not played, but logged
tn_w = test_run(tn; visible = false, size = (200, 100))
@test nrow(tn_w.sounds) == 4 + 7 && isnothing(tn_w.audio)
@test tn_w.sounds.label[5:11] ==
      ["left", "modulated", "white", "pink", "click", "train", "file"]
tn_e = tn_w.events[tn_w.events.label .== "sound", :]
@test all(tn_w.sounds.onset[1:4] .- tn_e.onset .≈ 0.04)
@test tn_w.sounds.trial[1:4] == 1:4 && all(tn_w.sounds.duration[1:4] .≈ 0.05)
# no clicks: correct for the standard tones
@test isequal(tn_w.trials.correct, ismissing.(tn_w.trials.answer))
tn_out = readdir(joinpath(te_dir, "data"); join = true)
tn_out = tn_out[findfirst(endswith("_sounds.csv"), tn_out)]
@test nrow(CSV.read(tn_out, DataFrame)) == 11
tn_toml = read(joinpath(te_dir, "tester-test-sound.toml"), String)
for (tn_from, tn_to, tn_msg) in (
    ("frequency = 500", "", "\"frequency\" is missing"),
    ("frequency = 500", "frequency = 500\nflicker = 10", "unknown field \"flicker\""),
    ("frequency = 500", "frequency = 500\nrate = 10", "not used by a tone"),
    ("ramp = 0.02", "ramp = 0.06", "half of the duration"),
    ("level = -6", "level = 3", "level must be"),
    ("level = -30", "level = -3", "level of noise"),
    ("ear = \"left\"", "ear = \"top\"", "unknown ear"),
    ("style = \"pink\"", "style = \"brown\"", "unknown style"),
    ("modulation = 40 ", "", "\"depth\" requires"),
    ("depth = 0.5", "depth = 1.5", "depth must be"),
    ("rate = 40\n", "", "train of clicks"),
    ("tester-test-sound.wav", "none.wav", "not found"),
    ("tester-test-sound.wav", "tester-test-sound.csv", "not a WAV file"),
    ("keys = [\"mouse_left\"]", "keys = [\"mouse_let\"]", "Unknown key"),
    ("level = -6", "level = -6\nlevel_spl = 60", "either \"level\""),
    ("level = -6", "volume = 2", "volume must be"),
    ("level = -6", "volume = [1, 0, 1]", "volume must be"),
    ("level = -6", "position = [0, 0]", "requires ear"),
    ("level = -30", "position = [0, 5]", "position of a sound"),
    ("level = -30", "position = [0, 0]\nvolume = [1, 0]", "one \"volume\""),
    ("level = -30", "delay = -1", "delay must be"),
)
    @test occursin(tn_from, tn_toml)
    write(joinpath(te_dir, "bad.toml"), replace(tn_toml, tn_from => tn_to; count = 1))
    @test_throws tn_msg test_load(joinpath(te_dir, "bad.toml"))
end

# sounds in a script
tn_w = test_window(; visible = false, size = (200, 100)) do w
    s = test_sound!(w; frequency = 440, duration = 0.05, label = "a4")
    @test s isa NA.TESTSOUND && s.rate == 48000 && size(s.data) == (2, 2400)
    l = test_sound!(w; style = :pink, duration = 5, level = -30)
    # the rehearsal does not play anything
    test_prepare!(w -> test_show!(w; frames = 2, sound = s), w)
    @test nrow(w.sounds) == 0
    t = test_show!(w; frames = 10, sound = [s, l])
    @test w.sounds.onset ≈ [t + 0.04, t + 0.04] && w.sounds.label == ["a4", "pink"]
    @test w.sounds.duration[1] ≈ 0.05 && isnan(w.sounds.duration[2])
    test_stop!(w)
    test_flip!(w)
    @test 0 < w.sounds.duration[2] < 5
    test_play!(w, s; volume = (0.5, 0), at = test_time(w) + 0.1)
    test_play!(w, s; at = test_time(w) + 100)
    test_show!(w; frames = 15)
    @test w.sounds.left == [1, 1, 0.5, 1] && w.sounds.right == [1, 1, 0, 1]
    @test_throws ArgumentError test_play!(w, s; volume = 1.5)
    @test_throws "duration" test_sound!(w; frequency = 440)
    @test_throws "unknown field" test_sound!(w; frequency = 440, duration = 1, freq = 3)
    @test_throws "test_sound!()" test_stimulus!(w, "sound"; frequency = 440)
    bad = NA.TESTSOUND("", s.data, 44100.0, s.fields)
    @test_throws "sampling rate" test_play!(w, bad)
end
# stopped before the onset by the end of the test
@test isnan(tn_w.sounds.onset[4]) && tn_w.sounds.onset[3] > tn_w.sounds.onset[1]
@test_throws ArgumentError test_window(; visible = false, sound_latency = 0)

# onset, volume, position and dB SPL: the experiment is in the artifact
to_file = joinpath(te_dir, "tester-test-onset.toml")
to_set = joinpath(te_dir, "onset.toml")
to_soa(w, name, step) =
    w.sounds.onset[w.sounds.label .== name] .- w.events.onset[w.events.label .== step]
for to_delay in (0.0, 0.03)
    write(to_set, "[sound]\noutput_delay = $to_delay\ncalibration = [-20, 70]\n")
    w = test_run(
        to_file;
        settings = to_set,
        visible = false,
        save = false,
        size = (200, 100),
    )
    @test nrow(w.sounds) == 4 * 5 && w.sounds.trial == repeat(1:4; inner = 5)
    @test w.header[:sound_output_delay] == to_delay
    # a frame dropped just before the onset (busy computer) is counted
    if w.header[:sound_shifted] == 0
        @test all(abs.(to_soa(w, "together", "target")) .< 0.008)
        @test all(abs.(to_soa(w, "right", "position")) .< 0.008)
        @test all(abs.(to_soa(w, "file", "after short") .- 0.02) .< 0.008)
    end
    @test to_soa(w, "later", "target") ≈ fill(0.1, 4) atol = 0.001
    @test to_soa(w, "standard", "position") ≈ fill(0.04 + to_delay, 4) atol = 0.001
    # requested during the preceding step, also in the preceding trial: its duration is not changed;
    # a step of 1 frame is too short and is prolonged
    @test w.header[:sound_prolonged] >= 4
    to_e = w.events[w.events.label .== "short", :]
    @test all((to_e.duration .* 60 .- to_e.dropped) .> 1.5)
    if w.header[:sound_prolonged] == 4
        to_e = w.events[w.events.label .== "target", :]
        @test all(abs.(to_e.duration .* 60 .- 12) .< to_e.dropped .+ 0.5)
    end
    # volume of the channels
    @test w.sounds.left[1:3] ≈ [1, 1, 0.5 * NA._avh_weights(0.2, 0.1)[1]]
    @test w.sounds.right[1:3] ≈ [0.5, 1, 0.5 * NA._avh_weights(0.2, 0.1)[2]]
    @test w.sounds.right[3] > w.sounds.left[3]
end
# level_spl without the calibration; too loud: before the window opens
@test_throws "calibration" test_run(to_file; visible = false, save = false)
write(to_set, "[sound]\ncalibration = [-20, 45]\n")
@test_throws "at most 55.0 dB SPL" test_run(
    to_file; settings = to_set, visible = false, save = false,
)
rm(to_set)
# a tone of -20 dB has 70 dB SPL
test_window(; visible = false, size = (200, 100), sound_calibration = (-20, 70)) do w
    rms(s) = sqrt(sum(abs2, s.data) / length(s.data))
    ref = rms(test_sound!(w; frequency = 1000, duration = 1, level = -30, ramp = 0))
    @test rms(test_sound!(w; frequency = 1000, duration = 1, level_spl = 60, ramp = 0)) ≈
          ref
    @test rms(test_sound!(w; style = "pink", duration = 1, level_spl = 60, ramp = 0)) ≈ ref rtol =
        1e-3
    s = test_sound!(w; file = joinpath(te_dir, "tester-test-sound.wav"), level_spl = 60)
    @test rms(s) ≈ ref rtol = 0.01
    @test maximum(test_sound!(w; style = "click", level_spl = 60).data) ≈ 10^(-30 / 20)
    @test test_sound!(w; frequency = 500, duration = 1, volume = (0.2, 0.4)).fields["volume"] ==
          (0.2, 0.4)
    @test_throws "at most 90.0" test_sound!(
        w;
        frequency = 500,
        duration = 1,
        level_spl = 91,
    )
    @test_throws "at most 80.0" test_sound!(
        w;
        style = "white",
        duration = 1,
        level_spl = 81,
    )
end
@test_throws "sound_output_delay" test_window(; visible = false, sound_output_delay = 20)
@test_throws "sound_calibration" test_window(;
    visible = false,
    sound_calibration = (10, 70),
)
# scripts
to_w = test_window(; visible = false, size = (200, 100)) do w
    sq = poly!(w.scene, GLMakie.Rect(-10, -10, 20, 20); color = :white, visible = false)
    a = test_sound!(w; frequency = 500, duration = 0.02, delay = 0, label = "a")
    b = test_sound!(w; frequency = 500, duration = 0.02, delay = 0, label = "b")
    test_prepare!(w) do w
        for _ = 1:2
            test_show!(w; frames = 10, next_sound = a)
            test_show!(w, sq; frames = 5, sound = a)
        end
        return test_show!(w, sq; frames = 5, sound = b)
    end
    @test nrow(w.sounds) == 0 && isempty(w.audio.next) && w.audio.prolonged == 0
    test_show!(w; frames = 10, next_sound = a, label = "before")
    w.trial = 1
    test_show!(w, sq; frames = 5, sound = a, label = "announced")
    @test w.audio.prolonged == 0 && w.sounds.trial == [1]
    # not announced: the last picture stays longer
    seen = Bool[]
    w.input =
        () -> (length(w.flips) > length(seen) && push!(seen, sq.visible[]); nothing)
    n = length(w.flips)
    append!(seen, falses(n))
    test_show!(w; frames = 10, sound = b, label = "not announced")
    w.input = nothing
    @test w.audio.prolonged == 1 && any(seen[(n + 1):end]) && !sq.visible[]
    @test w.events.duration[2] * 60 > 7
    # announced, but something else is shown: not taken for a later presentation
    k = w.audio.shifted
    test_show!(w; frames = 10, next_sound = a)
    test_show!(w; frames = 10, label = "other")
    @test w.audio.shifted == k + 1
    test_show!(w, sq; frames = 5, sound = a, label = "later")
    @test w.audio.prolonged == 2 && nrow(w.sounds) == 4
end
@test to_w.header[:sound_prolonged] == 2
if to_w.header[:sound_shifted] == 1
    @test to_w.sounds.onset[[1, 2, 4]] ≈
          [
        only(to_w.events.onset[to_w.events.label .== l]) for
        l in ("announced", "not announced", "later")
    ] atol =
        0.008
end

@info "Test: mouse and controls"
# click at (x, y) from the center of a hidden window of 400 × 300 px
function tc_click(w, x, y, button = GLMakie.Mouse.left)
    GLMakie.events(w.scene).mouseposition[] = (200.0 + x, 150.0 + y)
    for a in (GLMakie.Mouse.press, GLMakie.Mouse.release)
        GLMakie.events(w.scene).mousebutton[] = GLMakie.Makie.MouseButtonEvent(button, a)
    end
    return nothing
end
tc_dir = mktempdir()
tc_w = test_window(; visible = false, size = (400, 300),
    file_name = joinpath(tc_dir, "c.csv")) do w
    # the warm-up is not logged
    @test nrow(w.clicks) == nrow(w.keys) == 0
    # a click ends the presentation; "any" is the keyboard only
    t = test_show!(w; duration = 60, end_keys = ["mouse_right"]) do i
        i == 3 && tc_click(w, 10, -20)
        i == 6 && tc_click(w, -50, 30, GLMakie.Mouse.right)
        return nothing
    end
    @test w.keys.key == ["mouse_left", "mouse_right"] &&
          w.clicks.button == ["left", "right"]
    r = test_click(w; from = t)
    @test (r.button, r.x, r.y) == ("left", 10, -20) && r.rt == w.clicks.time[1] - t > 0
    @test test_click(w; button = "any", area = (-50, 30, 10, 10)).button == "right"
    @test isnothing(test_click(w; area = (-50, 30, 10, 10)))
    @test isnothing(test_click(w; button = "middle"))
    @test isnothing(test_response(w; from = t))
    @test test_response(w; keys = ["mouse_right"], from = t).key == "mouse_right"
    @test_throws ArgumentError test_click(w; button = "up")

    # controls: positions in the window
    log = Any[]
    lang = test_choice!(i -> push!(log, i), w, ["EN", "DE", "PL"];
        label = "language", position = (0, 100), size = (60, 30), gap = 10)
    @test [b.origin[1] for b in lang.boxes] == [-100, -30, 40]
    @test all(b.origin[2] == 85 for b in lang.boxes)
    grid = test_choice!(
        w,
        ["1", "2", "3"];
        columns = 2,
        size = (40, 20),
        gap = 0,
        selected = 0,
    )
    @test [Tuple(b.origin) for b in grid.boxes] == [(-40, 0), (0, 0), (-40, -20)]
    ok = test_button!(() -> push!(log, :ok), w, "OK"; position = (0, -60))
    off = test_button!(() -> push!(log, :off), w, "off"; position = (-120, -120),
        size = (80, 20), enabled = false)
    ending = test_button!(
        () -> push!(log, :end),
        w,
        "End";
        position = (120, -120),
        size = (80, 20),
    )
    items = (lang, grid, ok, off, ending)
    @test !any(p.visible[] for c in items for p in c.plots)
    tc_click(w, 120, -120) # before the controls appear: ignored
    acts = Dict(
        2 => (50, 100), 3 => (0, -60), 4 => (50, 100), 5 => (-120, -120),
        6 => (-180, 0),
        7 => (-20, -10), 9 => (120, -120),
    )
    seen = Int64[]
    n_acts = Ref(0)
    # sends the clicks and checks what is visible
    w.input = function ()
        isempty(w.events) && return nothing
        i = length(w.flips) - n0
        i > n_acts[] || return nothing
        n_acts[] = i
        push!(seen, count(p.visible[] for c in items for p in c.plots))
        haskey(acts, i) && tc_click(w, acts[i]...)
        return nothing
    end
    n0 = length(w.flips)
    r = test_controls!((x, y) -> push!(log, (x, y)), w, items...; end_buttons = ending)
    w.input = nothing
    @test r === ending
    # a click on the selected option and on a disabled button does nothing
    @test log == [3, :ok, (-180, 0), :end]
    @test lang.selected == 3 && grid.selected == 3 && ok.selected == 0
    @test maximum(seen) == 2 * (3 + 3 + 1 + 1 + 1)
    @test w.clicks.control[4:end] == [
        "language: PL", "OK", "language: PL", "", "", "choice: 3", "End",
    ]
    @test w.clicks.control[3] == ""
    test_flip!(w)
    @test !any(p.visible[] for c in items for p in c.plots)
    # colors: selected, disabled, hovered
    tc_box(c, i) = c.plots[2i - 1].color[]
    tc_col = NA._TEST_CONTROL_COLORS
    @test tc_box(lang, 3) == tc_col.selected[1] && tc_box(lang, 1) == tc_col.normal[1]
    NA._test_hover!([lang, off], -70.0, 100.0)
    @test tc_box(lang, 1) == tc_col.hovered[1] && lang.hovered == 1
    test_enable!(lang, false)
    @test tc_box(lang, 3) == tc_col.disabled[1] && lang.selected == 3
    test_enable!(lang, true)
    test_select!(lang, 2)
    @test tc_box(lang, 2) == tc_col.selected[1] && length(log) == 4
    # end of the time
    @test isnothing(test_controls!(w, ok; duration = 0.05, label = "short"))
    @test w.events.label[end] == "short"
    @test_throws ArgumentError test_controls!(w, ok)
    @test_throws ArgumentError test_controls!(w, ok; end_buttons = ending)
    @test_throws ArgumentError test_controls!(w; duration = 1)
    @test_throws ArgumentError test_select!(ok, 1)
    @test_throws ArgumentError test_select!(lang, 4)
    @test_throws ArgumentError test_choice!(w, ["1"])
    @test_throws ArgumentError test_button!(w, "x"; size = (0, 10))
end
@test nrow(CSV.read(joinpath(tc_dir, "c_clicks.csv"), DataFrame)) == nrow(tc_w.clicks) == 10
@test !isfile(joinpath(tc_dir, "c_sounds.csv"))
# ESC while the controls are shown
tc_w = test_window(; visible = false) do w
    b = test_button!(w, "End")
    w.input =
        () -> length(w.flips) > 3 &&
              (GLMakie.events(w.scene).keyboardbutton[] = tw_esc)
    return test_controls!(w, b; end_buttons = b)
end
@test tc_w.aborted && isnothing(tc_w.screen)

@info "Test: responses"
# experiments with a simulated participant: actions `(refreshes since the onset, action)` in the steps
# (block, trial, name of the step); stimuli shown in the steps are added to `shown`
rs_key(w, k, action = GLMakie.Keyboard.press) =
    GLMakie.events(w.scene).keyboardbutton[] = GLMakie.Makie.KeyEvent(k, action)
rs_release(w, k) = rs_key(w, k, GLMakie.Keyboard.release)
rs_type(w, c) = GLMakie.events(w.scene).unicode_input[] = c
rs_move(w, x, y) =
    GLMakie.events(w.scene).mouseposition[] = size(w.scene) ./ 2 .+ Float64.((x, y))
rs_button(w, action) =
    GLMakie.events(w.scene).mousebutton[] =
        GLMakie.Makie.MouseButtonEvent(GLMakie.Mouse.left, action)
function rs_click(w, x, y)
    rs_move(w, x, y)
    rs_button(w, GLMakie.Mouse.press)
    return rs_button(w, GLMakie.Mouse.release)
end
function rs_participant(w, acts, f = Returns(nothing))
    n_done = Dict{Any, Int64}()
    n_events, n_flips = 0, 0
    w.input = function ()
        w.pending == 0 && nrow(w.events) > 0 && isnan(w.events.duration[end]) ||
            return nothing
        nrow(w.events) == n_events ||
            ((n_events, n_flips) = (nrow(w.events), length(w.flips)))
        id = (w.block, w.trial, w.events.label[end])
        f(id)
        a = get(acts, id, [])
        k = get(n_done, id, 0) + 1
        k <= length(a) && length(w.flips) - n_flips >= a[k][1] || return nothing
        n_done[id] = k
        a[k][2](w)
        return nothing
    end
    return nothing
end
K = GLMakie.Keyboard
rs_e = test_load(joinpath(te_dir, "tester-test-responses.toml"))
rs_dir = mktempdir()
rs_saved() = CSV.read(joinpath(rs_dir, "rs_trials.csv"), DataFrame)
rs_acts = Dict(
    # not on the stimulus, then on it
    ("start", 0, "start") =>
        [(1, w -> rs_click(w, 0, 0)), (3, w -> rs_click(w, 200, 0))],
    ("search", 1, "target") =>
        [(1, w -> rs_click(w, 0, 100)), (3, w -> rs_click(w, -280, 0))],
    # the upper one of two stimuli
    ("search", 2, "target") => [(2, w -> rs_click(w, -150, 0))],
    # beside the circle, within the square around it
    ("search", 3, "target") =>
        [(1, w -> rs_click(w, 255, 55)), (2, w -> rs_click(w, 0, -200))],
    # released in the next trial: the trial is saved after the release
    ("search", 4, "target") => [(2, w -> rs_key(w, K.space))],
    ("position", 1, "flash") => [
        (1, w -> (@test nrow(rs_saved()) == 3; rs_release(w, K.space))),
    ],
    # the stimulus is not visible any more
    ("position", 1, "delay") => [
        (3, w -> rs_click(w, 200, 0)),
        (4, w -> @test rs_saved().response_duration == w.trials.response_duration[1:4]),
    ],
    ("series", 1, "sequence") => [
        (1, w -> rs_key(w, K._1)), (3, w -> rs_release(w, K._1)),
        (3, w -> rs_key(w, K.a)),
        (4, w -> rs_key(w, K._2)), (6, w -> rs_key(w, K._3)),
        (7, w -> rs_key(w, K._1)),
    ],
    ("series", 1, "feedback") => [(1, w -> (rs_release(w, K._3); rs_release(w, K._2)))],
    ("series", 2, "sequence") => [(1, w -> rs_key(w, K._3)), (4, w -> rs_key(w, K._1))],
    ("rating", 1, "mood") => [(2, w -> rs_click(w, 110, 0))],
    # "Done" without a value, click, drag, "Done"
    ("rating", 1, "pain") => [
        (1, w -> rs_click(w, 0, -80)), (2, w -> rs_move(w, 0, 0)),
        (3, w -> rs_button(w, GLMakie.Mouse.press)), (4, w -> rs_move(w, 126, 5)),
        (5, w -> rs_button(w, GLMakie.Mouse.release)),
        (6, w -> rs_move(w, -100, 0)),
        (8, w -> rs_click(w, 0, -80)),
    ],
    ("rating", 1, "recall") => [
        (1, w -> foreach(c -> rs_type(w, c), " Óxx")),
        (2, w -> rs_key(w, K.backspace)),
        (2, w -> rs_key(w, K.backspace, K.repeat)),
        (3, w -> foreach(c -> rs_type(w, c), "smałego")),
        (4, w -> rs_key(w, K.backspace)), (4, w -> rs_type(w, 'a')),
        (5, w -> rs_key(w, K.enter)),
    ],
    # not confirmed
    ("rating", 1, "late") => [(2, w -> rs_click(w, -250, 0))],
)
function rs_run(e, acts; file_name = "")
    plan, stimuli = NA._test_plan(e, NA.Random.Xoshiro(e.seed))
    feedback = Dict{Any, String}()
    w = test_window(; visible = false, size = (800, 600), file_name) do w
        conv = NA._test_units("px", 1.0, nothing)
        foreach(s -> NA._test_plot!(w, s, Dict{String, Any}(), conv), stimuli)
        w.trials, rows = NA._test_trials(plan)
        isempty(file_name) || NA._test_log_add!(w, :trials)
        # the rehearsal is not saved
        trials = w.trials
        w.trials = copy(trials)
        test_prepare!(w) do w
            for i in eachindex(plan)
                NA._test_run_trial!(w, plan[i], rows[i])
            end
        end
        @test !any(ismissing, w.trials.onset) && !any(ismissing, w.trials.response[1:7])
        w.trials = trials
        @test isempty(w.held) && nrow(w.keys) == nrow(w.clicks) == 0 && isnothing(w.typed)
        rs_participant(
            w,
            acts,
            function (id)
                id[3] == "feedback" || return nothing
                for s in stimuli
                    s.fields["type"] == "text" && s.plot.visible[] &&
                        (feedback[id] = s.fields["text"])
                end
            end,
        )
        for i in eachindex(plan)
            NA._test_run_trial!(w, plan[i], rows[i])
        end
        NA._test_wait_release!(w)
        w.input = nothing
        # nothing is left on the screen
        @test !any(p -> p.visible[], NA._test_plots(stimuli))
        return nothing
    end
    return w, feedback, stimuli
end
rs_w, rs_fb, rs_stim = rs_run(rs_e, rs_acts; file_name = joinpath(rs_dir, "rs.csv"))
rs_t = rs_w.trials
rs_row(b, s = "") = rs_t[(rs_t.block .== b) .&& (s == "" .|| rs_t.step .== s), :]
@test !rs_w.aborted && nrow(rs_t) == nrow(test_trials(rs_e)) == 21
@test rs_w.events.trial[1] == 0 && rs_w.clicks.control[1:2] == ["", "sun"]
d = rs_row("search")
@test d.response == ["house", "tree", "word", "space"] &&
      d.correct == [true, true, false, true]
@test all(0 .< d.rt .< 1) && all(d.response_duration .> 0) && all(d.response_number .== 1)
@test d.response_duration[4] == only(rs_w.keys.duration[rs_w.keys.key .== "space"]) > 0.01
@test [rs_fb[("search", i, "feedback")] for i = 1:4] ==
      ["correct", "correct", "incorrect", "correct"]
@test only(rs_row("position").response) == "sun" && only(rs_row("position").correct)
@test only(rs_row("position").rt) > 0.05
d = rs_row("series")
@test d.response_number == repeat(1:3, 4)
@test isequal(d.response, ["1", "2", "3", "3", "1", fill(missing, 7)...])
@test d.correct ==
      [true, true, true, true, false, false, false, false, false, true, true, true]
@test all(diff(d.rt[1:3]) .> 0) && all(ismissing, d.rt[6:12])
@test all(d.response_duration[1:3] .> 0) && ismissing(d.response_duration[4])
@test d.onset[1] == d.onset[3] < d.onset[4]
@test [rs_fb[("series", i, "feedback")] for i = 1:4] ==
      ["correct", "incorrect", "no response", "correct"]
# the step ended with the third response; without all responses: after its duration
@test rs_w.events.duration[(rs_w.events.block .== "series") .&& (rs_w.events.label .== "sequence")] ≈
      [8 / 60, 0.4, 0.4, 0.4] atol = 0.04
d = rs_row("rating")
@test d.response == ["good", "7.5", "Ósma", "0.0"]
@test isequal(d.correct, [missing, missing, true, missing])
@test all(d.rt[1:3] .> 0) && ismissing(d.rt[4]) && all(ismissing, d.response_duration)
@test rs_w.clicks.control[(end - 4):end] ==
      ["mood: good", "", "pain: 5.0", "Done", "pain: 0.0"]
# files
rs_csv = CSV.read(
    joinpath(rs_dir, "rs_trials.csv"),
    DataFrame;
    types = Dict(:response => String),
)
@test isequal(rs_csv.response, rs_t.response) &&
      isequal(rs_csv.response_duration, rs_t.response_duration)
@test isequal(
    CSV.read(joinpath(rs_dir, "rs_keys.csv"), DataFrame).duration,
    rs_w.keys.duration,
)
# areas that can be clicked
rs_in(name, x, y) = NA._test_inside(
    only(
        last(c) for
        c in NA._test_plan(rs_e, NA.Random.Xoshiro(5))[1][2].steps[1].click if
        first(c) == name
    ) |>
    s -> only(p.outline for p in rs_stim if p.fields == s.fields), Float64(x),
    Float64(y),
)
@test rs_in("gabor", 48, 248) && !rs_in("gabor", 52, 200)
@test rs_in("ring", 200, 248) && !rs_in("ring", 240, 240)
@test rs_in("fixation", -200, 218) && !rs_in("fixation", -184, 216)
@test rs_in("word", 30, -200) && !rs_in("word", 0, -240) && !rs_in("word", 60, -200)

# errors in experiment files
rs_toml = read(joinpath(te_dir, "tester-test-responses.toml"), String)
for (rs_from, rs_to, rs_msg) in (
    (
        "click = [\"house\", \"sun\"]",
        "click = [\"house\", \"moon\"]",
        "\"moon\" is not in \"show\"",
    ),
    ("click = [\"house\", \"sun\"], correct = \"sun\"", "click = []", "\"click\" is empty"),
    ("correct = \"sun\"", "correct = \"Sun\"", "or \"click\""),
    (
        "type = \"rectangle\"\nsize = [200, 100]",
        "type = \"line\"\npoints = [[0, 0], [5, 5]]",
        "cannot be clicked",
    ),
    ("responses = 3", "responses = 0", "responses must be"),
    ("responses = 3", "responses = 2", "one value or 2"),
    ("correct = \"\$sequence\"", "correct = [\"1\", \"2\"]", "one value or 3"),
    (
        "correct = \"\$sequence\"",
        "correct = [\"1\", \"2\", \"9\"]",
        "\"9\" is not in \"keys\"",
    ),
    (
        "{ name = \"pain\", show = \"pain\" }",
        "{ name = \"pain\", show = \"pain\", keys = \"a\" }",
        "not allowed with \"scale\"",
    ),
    (
        "{ name = \"pain\", show = \"pain\" }",
        "{ name = \"pain\", show = \"pain\", responses = 2 }",
        "requires",
    ),
    (
        "{ name = \"pain\", show = \"pain\" }",
        "{ name = \"pain\", show = \"pain\", correct = 5 }",
        "\"correct\" is not allowed",
    ),
    (
        "{ name = \"pain\", show = \"pain\" }",
        "{ name = \"pain\", show = [\"pain\", \"mood\"] }",
        "only one",
    ),
    (
        "[\"question\", \"mood\"]",
        "[\"question\", \"mood\"], correct = \"god\"",
        "not in \"options\"",
    ),
    ("missed = \"none\"", "missed = \"pain\"", "cannot collect"),
    ("show = [\"sun\", \"none\"]\nclick = \"sun\"", "show = \"pain\"", "not saved"),
    ("[\"bad\", \"neutral\", \"good\"]", "[\"bad\"]", "at least 2"),
    ("[\"bad\", \"neutral\", \"good\"]", "[\"bad\", \"bad\"]", "different"),
    ("gap = 10", "columns = 4", "columns"),
    ("gap = 10", "flicker = 10", "unknown field"),
    ("range = [0, 10]", "range = [10, 0]", "range"),
    ("step = 0.5", "step = 11", "step"),
    ("labels = [\"no pain\", \"worst pain\"]", "labels = [\"pain\"]", "2 labels"),
    ("size = [500, 40]", "size = 500", "[width, height]"),
    ("max_length = 5", "max_length = 0", "max_length"),
)
    @test occursin(rs_from, rs_toml)
    write(joinpath(te_dir, "bad.toml"), replace(rs_toml, rs_from => rs_to; count = 1))
    rs_err = try
        test_load(joinpath(te_dir, "bad.toml"))
        ""
    catch err
        err isa ArgumentError ? err.msg : "not an ArgumentError: $err"
    end
    @test occursin("bad.toml", rs_err) && occursin(rs_msg, rs_err)
end

# controls and durations of the keys in scripts
rs_dir = mktempdir()
test_window(;
    visible = false,
    size = (800, 600),
    file_name = joinpath(rs_dir, "k.csv"),
) do w
    log = Any[]
    vas =
        test_scale!(v -> push!(log, v), w; label = "vas", range = (-1, 1), size = (400, 20),
            position = (0, 50), labels = ["a", "b", "c"], value = 0.12345678)
    @test vas.value == 0.1235 && length(vas.plots) == 5
    @test occursin("scale: -1 – 1\n  value: 0.1235", info_text(vas))
    @test string(vas) == "TESTCONTROL(scale, \"vas\")"
    @test NA._test_scale_value(test_scale!(w; range = (0, 1), step = 0.1), 0.32) == 0.3
    a = test_input!(t -> push!(log, t), w; label = "a", max_length = 3, position = (0, -50))
    b = test_input!(w; label = "b", text = "x", position = (0, -150), characters = "ąż")
    @test isempty(a.text) && b.text == "x"
    acts = Dict(
        ("", 0, "form") => [
            (1, w -> rs_type(w, 'q')), (1, w -> rs_type(w, '\U10FFFF')), # no font has it
            (2, w -> (rs_move(w, -100, 50); rs_button(w, GLMakie.Mouse.press))),
            (3, w -> rs_move(w, 999, 0)),
            (5, w -> rs_button(w, GLMakie.Mouse.release)),
            (6, w -> rs_click(w, 0, -150)), (7, w -> rs_type(w, 'ż')),
            (8, w -> rs_click(w, 0, -50)), (9, w -> rs_type(w, 'r')),
            (10, w -> rs_key(w, K.kp_enter)),
        ],
    )
    rs_participant(w, acts)
    @test test_controls!(w, vas, a, b; end_buttons = [a, b], label = "form") === a
    rs_release(w, K.kp_enter)
    w.input = nothing
    @test (a.text, b.text, vas.value) == ("qr", "xż", 1.0) && log == [-0.5, 1.0, "qr"]
    @test w.clicks.control == ["vas: -0.5", "b", "a"] && isnothing(w.typed)
    # the first click on a scale ends the presentation
    rs_participant(w, Dict(("", 0, "quick") => [(2, w -> rs_click(w, 0, 50))]))
    @test test_controls!(w, vas; end_buttons = vas, label = "quick") === vas &&
          vas.value == 0
    w.input = nothing
    test_select!(vas, -1)
    test_select!(a, "abc")
    @test vas.value == -1 && a.text == "abc" && length(log) == 4
    test_select!(vas, NaN)
    @test vas.plots[2].color[].alpha == 0
    test_enable!(a, false)
    @test NA._test_focus([a]) === nothing
    for f in (
        () -> test_select!(vas, 2), () -> test_select!(vas, "a"), () -> test_select!(a, 1),
        () -> test_select!(a, "abcd"), () -> test_scale!(w; range = (1, 0)),
        () -> test_scale!(w; labels = ["a"]), () -> test_scale!(w; value = 101),
        () -> test_scale!(w; step = 200), () -> test_input!(w; max_length = 0),
        () -> test_input!(w; text = "ab", max_length = 1),
        () -> test_input!(w; characters = "\U10FFFF"),
        () -> test_stimulus!(w, "scale"),
    )
        @test_throws ArgumentError f()
    end

    # keys: durations; saved after the release
    n = nrow(w.keys)
    keys_saved() = nrow(CSV.read(joinpath(rs_dir, "k_keys.csv"), DataFrame))
    t = test_show!(w; frames = 30, label = "taps") do i
        i == 2 && rs_key(w, K.a)
        i == 5 && rs_key(w, K.b)
        i == 7 && rs_key(w, K.a, K.repeat) # held down: not a new key
        i == 8 && rs_release(w, K.a)
        i == 9 && rs_release(w, K.c) # was not pressed
        return nothing
    end
    d = test_responses(w; from = t)
    @test names(d) == ["key", "rt", "duration"] && d.key == ["a", "b"]
    @test d.duration[1] ≈ 6 / w.refresh_rate atol = 0.01
    @test isnan(d.duration[2]) && length(w.held) == 1 && w.keys.time[n + 1] ≈ d.rt[1] + t
    @test test_responses(w; keys = ["b"], from = t).key == ["b"]
    r = test_response(w; from = t)
    @test r.key == "a" && r.duration == d.duration[1]
    w.trial += 1
    test_show!(w; frames = 3)
    @test keys_saved() == n + 1
    rs_release(w, K.b)
    w.trial += 1
    test_show!(w; frames = 10)
    @test keys_saved() == n + 2 && w.keys.duration[end] > 0.3
    # a key held for a long time does not stop the saving
    rs_key(w, K.a)
    rs_key(w, K.b)
    rs_release(w, K.b)
    w.trial += 1
    test_show!(w; frames = 10)
    @test keys_saved() == n + 2
    w.keys.time[n + 3] -= 11
    w.trial += 1
    test_show!(w; frames = 10)
    return @test keys_saved() == n + 4
end
