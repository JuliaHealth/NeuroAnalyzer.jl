using NeuroAnalyzer
using Test
using CSV
using DataFrames
using FileIO
using GLMakie

@info "Test: TPT"
smp = NeuroAnalyzer._parse_tpt_sample("tpt: 1 -2 3 0.5 -1.25 9.81")
@test (smp.x, smp.y, smp.z, smp.accx, smp.accy, smp.accz) ==
      (1.0, -2.0, 3.0, 0.5, -1.25, 9.81)
@test isnothing(NeuroAnalyzer._parse_tpt_sample("tpt: 1 2"))
o = NeuroAnalyzer._build_tpt_object(
    [1.0, 2.0],
    [3.0, 4.0],
    [5.0, 6.0],
    [7.0, 8.0],
    [9.0, 10.0],
    [11.0, 12.0],
)
@test datatype(o) == "tpt"
@test o.data[:, :, 1] == [1.0 2.0; 3.0 4.0; 5.0 6.0; 7.0 8.0; 9.0 10.0; 11.0 12.0]
@test labels(o) == ["pos_x", "pos_y", "pos_z", "acc_x", "acc_y", "acc_z"]
@test sr(o) == NeuroAnalyzer._TPT_FS
# the window is built without displaying it (no serial device needed)
w = NeuroAnalyzer._itpt_build(2)
acc = ([0.1, 0.2], [0.3, 0.4], [-0.5, 9.8])
w.show!(acc, 2)
@test all(length(p[]) == 2 for p in w.pts) && w.pts[3][][2][2] ≈ 9.8f0
img0 = w.img[]
w.pinch!(true)
@test w.img[] != img0
w.pinch!(false)
@test w.img[] == img0

@info "Test: iAVH"
# spatialization: symmetric in front, louder on the side of the source, silent in the head
d_l, d_r = NeuroAnalyzer._avh_weights(0.0, 0.3)
@test d_l == d_r > 0
d_l, d_r = NeuroAnalyzer._avh_weights(-0.3, 0.0)
@test d_l > d_r > 0
@test NeuroAnalyzer._avh_weights(0.0, 0.0) == (0.0, 0.0)
played = []
w = NeuroAnalyzer._iavh_build((snd, vol, l, r) -> push!(played, (vol, l, r)))
c = w.ctl
c[:vol_down].clicks[] += 1
@test w.vol[] == 0.9 && length(played) == 1
c[:vol_up].clicks[] += 1
c[:vol_up].clicks[] += 1
@test w.vol[] == 1.0
c[:type].i_selected[] = 3
@test w.labels[1].color[] == GLMakie.to_color(:gray70)
c[:type].i_selected[] = 1
@test w.labels[1].color[] == GLMakie.to_color(:black)
# a source on the left of the head diagram (800 × 800 px)
w.place!(100, 400)
@test w.d_l[] > w.d_r[] && played[end] == (1.0, w.d_l[], w.d_r[])
f = joinpath(mktempdir(), "avh.csv")
c[:file].displayed_string[] = f
c[:save].clicks[] += 1
@test isfile(f) && occursin("\"distance L\",$(w.d_l[])", read(f, String))
# an existing file is overwritten only after a second click
c[:type].i_selected[] = 2
c[:save].clicks[] += 1
@test occursin("voice", read(f, String))
c[:save].clicks[] += 1
@test occursin("whisper", read(f, String)) &&
      occursin("\"AVH language\",NA", read(f, String))

@info "Test: FTT"
# taps: the last press has no release (still pressed at the end) and is dropped
n_taps, t_ms, d_ms = NeuroAnalyzer._ftt_taps([0.1, 0.5, 0.9], [0.2, 0.65])
@test n_taps == 2 && t_ms ≈ [100.0, 500.0] && d_ms ≈ [100.0, 150.0]
res = NeuroAnalyzer._ftt_result(
    [[0.1], [0.2, 0.4]],
    [[0.2], [0.3, 0.5]],
    [Float64[], [0.1]],
    [Float64[], [0.2]],
    2,
)
@test res.taps == [1, 2] && res.taps_int == [0, 1]
@test res.tap_t[2] ≈ [200.0, 400.0] && res.tap_d_int[2] ≈ [100.0]
@test NeuroAnalyzer._ftt_check(5, 2, 1, -1, "") === nothing
@test_throws ArgumentError NeuroAnalyzer._ftt_check(0, 2, 1, -1, "")
@test_throws ArgumentError NeuroAnalyzer._ftt_check(5, 0, 1, -1, "")
@test_throws ArgumentError NeuroAnalyzer._ftt_check(5, 2, -1, -1, "")
@test_throws ArgumentError NeuroAnalyzer._ftt_check(5, 2, 1, -1, "/dev/ttyUSB0")

@info "Test: presentation window"
# hidden window with a simulated 60 Hz display; frames may be dropped on a busy computer, so
# the durations are checked from below and against the dropped frames
tw_dir = mktempdir()
tw_file = joinpath(tw_dir, "test.csv")
tw_seen = Int64[]
tw = test_window(; visible = false, size = (200, 100), file_name = tw_file) do w
    @test w isa NeuroAnalyzer.TESTWINDOW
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
@test_throws NeuroAnalyzer._TestAborted test_flip!(tw)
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
# refresh rate from intervals with missed refreshes
@test NeuroAnalyzer._test_refresh_rate(cumsum([0, 1, 1, 2, 1, 1, 3, 1, 1] ./ 75)) ≈ 75

@info "Test: test_response()"
tw = test_window(; visible = false) do w
    # keys pressed 3 and 6 flips after the onset
    n0 = length(w.flips)
    press(k) =
        (
            GLMakie.events(w.scene).keyboardbutton[] =
                GLMakie.Makie.KeyEvent(k, GLMakie.Keyboard.press)
        )
    t0 = test_show!(w; duration = 60, label = "keys", end_keys = ["1", "left"]) do i
        i == 3 && press(GLMakie.Keyboard.a)
        i >= 6 && press(GLMakie.Keyboard._1)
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
        return i == 2 && press(GLMakie.Keyboard.space)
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
cp(joinpath(testfiles_path, "tester"), te_dir)
te_file = joinpath(te_dir, "tester-test-gonogo.toml")
te_toml = read(te_file, String)
te = test_load(te_file)
@test te isa NeuroAnalyzer.EXPERIMENT
@test te.name == "Go/NoGo test" && te.seed == 7 && length(te.blocks) == 3
te_df = test_trials(te)
@test nrow(te_df) == 13 && te_df.block == [fill("main", 12); "end"]
@test te_df.trial == [1:12; 1]
@test names(te_df) == [
    "block", "trial", "step", "answer", "color", "kind", "letter", "no",
    "onset", "response", "rt", "correct",
]
# each condition 4 times, at most 2 of the same kind in a row
@test sort(te_df.no[1:12]) == repeat(1:3; inner = 4)
te_k = te_df.kind[1:12]
@test !any(i -> te_k[i] == te_k[i + 1] == te_k[i + 2], 1:10)
# the seed determines the order
@test isequal(test_trials(te), te_df)
@test any(s -> !isequal(test_trials(te; seed = s), te_df), 1:5)
# random order within each repetition
te_o = NeuroAnalyzer._test_order(
    4, 5, "random", Pair{Vector{Any}, Int64}[], NeuroAnalyzer.Random.Xoshiro(1), "",
)
@test all(i -> sort(te_o[(4i - 3):(4i)]) == 1:4, 1:5) && te_o != repeat(1:4; outer = 5)
@test NeuroAnalyzer._test_order(
    2, 2, "sequential", Pair{Vector{Any}, Int64}[], NeuroAnalyzer.Random.Xoshiro(1), "",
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
@test isequal(tr_w.trials[!, 1:8], te_df[!, 1:8])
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
tr_info = NeuroAnalyzer.TOML.parsefile(
    joinpath(te_dir, "data", tr_out[findfirst(endswith("_info.toml"), tr_out)]),
)
@test tr_info["seed"] == 7 && tr_info["subject"] == "01" && !tr_info["aborted"]
@test_throws ArgumentError test_run(te; subject = "0_1", visible = false)
# settings
te_set = joinpath(te_dir, "tester-test-settings.toml")
@test NeuroAnalyzer._test_settings(te_set) ==
      (number = 0, size_cm = [51.9, 32.4], distance_cm = 60.0)
write(joinpath(te_dir, "set.toml"), "[monitor]\nsize = [50, 30]\n")
@test_throws ArgumentError NeuroAnalyzer._test_settings(joinpath(te_dir, "set.toml"))
write(joinpath(te_dir, "deg.toml"), replace(te_toml, "\"cm\"" => "\"deg\""))
@test_throws ArgumentError test_run(
    joinpath(te_dir, "deg.toml");
    visible = false,
    save = false,
)
# at 57.3 cm 1 cm is 1 degree
tr_u = NeuroAnalyzer._test_units("deg", 40.0, 57.29)
@test tr_u.length(1) ≈ 40 atol = 0.01
@test tr_u.position(-10) ≈ -40 * 57.29 * tand(10)
@test NeuroAnalyzer._test_units("cm", 40.0, nothing).length(2) == 80

# responses: keys pressed at given steps of the trials; the screen is checked at the onset
tr_plan, tr_stim = NeuroAnalyzer._test_plan(te, NeuroAnalyzer.Random.Xoshiro(7))
tr_tab, tr_rows = NeuroAnalyzer._test_trials(tr_plan)
tr_shown = String[]
tr_w = test_window(; visible = false, size = (300, 200), bg = :black) do w
    img = Dict{String, Any}(
        joinpath(te_dir, "tester-test-picture.png") =>
            FileIO.load(joinpath(te_dir, "tester-test-picture.png")),
    )
    for s in tr_stim
        NeuroAnalyzer._test_plot!(w, s, img, NeuroAnalyzer._test_units("cm", 30.0, nothing))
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
        NeuroAnalyzer._test_run_trial!(w, tr_plan[i], tr_rows[i])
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
