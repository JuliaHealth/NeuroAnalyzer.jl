using Cairo
using DataFrames
using GLMakie

@info "Initializing"
eeg = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
e10 = epoch(eeg; ep_len = 10)
keep_epoch!(e10; ep = 1:10)
load_locs!(
    e10;
    file_name = joinpath(testfiles_path, "locs", "standard-10-20-cap19-elmiko.ced"),
)

isfile("test.png") && rm("test.png")

@info "Test: plot_compose()"
p1 = NA.plot(e10; ch = "Fp1", ep = 1, n_epochs = 1, xlabel = "", gui = false);
p2 = NA.plot(e10; ch = "Fp2", ep = 1, n_epochs = 1, xlabel = "", gui = false);
p3 = NA.plot(e10; ch = "Cz", ep = 1, n_epochs = 1, xlabel = "", gui = false);
pp = [p1, p2, p3]
l = (2, 2)
p = NA.plot_compose(pp; layout = l)
@test p isa GLMakie.Figure
# one image per plot, filled row by row; the last cell is empty
@test size(p.scene) == 2 .* size(p1.scene)
@test count(c -> c isa GLMakie.Axis, p.content) == 3
@test_throws ArgumentError plot_compose(pp; layout = (1, 2))

@info "Test: add_plot!()"
# upper half red, lower half blue: the image is neither rotated nor mirrored
p_rb = GLMakie.Figure(; size = (200, 100), figure_padding = 0)
GLMakie.Box(p_rb[1, 1]; color = :red, strokevisible = false)
GLMakie.Box(p_rb[2, 1]; color = :blue, strokevisible = false)
GLMakie.rowgap!(p_rb.layout, 0)
p = GLMakie.Figure(; size = (400, 400), figure_padding = 0)
@test add_plot!(p[1, 1:2], p_rb) === nothing
add_plot!(p[2, 1], p1)
add_plot!(p[2, 2][1, 1], p2)
@test count(c -> c isa GLMakie.Axis, p.content) == 3
# the image is as wide as both columns
img_rb = GLMakie.RGBf.(GLMakie.colorbuffer(p))
rows_red = findall(==(GLMakie.RGBf(1, 0, 0)), img_rb[:, end ÷ 4])
rows_blue = findall(==(GLMakie.RGBf(0, 0, 1)), img_rb[:, end ÷ 4])
@test !isempty(rows_red) && !isempty(rows_blue)
@test maximum(rows_red) < minimum(rows_blue)
@test img_rb[rows_red[end ÷ 2], 3 * end ÷ 4] == GLMakie.RGBf(1, 0, 0)

@info "Test: plot_connections()"
p = plot(e10, :locs; ch = "eeg", connections = rand(19, 19), threshold = 0.5, gui = false)
@test p isa GLMakie.Figure
p = plot(
    e10,
    :locs;
    ch = "eeg",
    connections = rand(-10:1:10, 19, 19),
    threshold = 12,
    threshold_type = :g,
    gui = false,
)
@test p isa GLMakie.Figure
@test plot(
    e10,
    :locs;
    ch = "eeg",
    connections = rand(19, 19),
    threshold = 0.5,
    plane = :yz,
    slabels = false,
    gui = false,
) isa GLMakie.Figure
# labels of the connections: separated (crossing lines with the same midpoint), the strongest
# at its midpoint; no label for a line shorter than a marker
lx = [-1.0, 1.0, -1.0, 1.0, 0.5]
ly = [-1.0, 1.0, 1.0, -1.0, 0.5]
lp = NA._connection_label_pos(
    lx,
    ly,
    [(1, 2), (3, 4), (2, 5)],
    [0.5, 0.9, 0.7],
    14,
    12,
    0.003,
    nothing,
)
@test lp[2] == (0.0, 0.0) && lp[1] != (0.0, 0.0)
@test abs(lp[1][1] - lp[2][1]) > 0.06 || abs(lp[1][2] - lp[2][2]) > 0.03
lp = NA._connection_label_pos(
    [0.0, 0.01],
    [0.0, 0.0],
    [(1, 2)],
    [0.5],
    14,
    12,
    0.003,
    ["A", "B"],
)
@test all(isnan, lp[1])

@info "Test: plot()"
e10_erp = average_epochs(e10)
p = plot(e10_erp; ch = "Fp1", gui = false)
@test p isa GLMakie.Figure
# the time axis is in milliseconds
@test NA._main_axis(p).xlabel[] == "Time [ms]"
@test maximum(
    first.(only(filter(x -> x isa Lines, NA._main_axis(p).scene.plots))[1][]),
) ≈
      1000 * e10_erp.epoch_time[end]
# number of averaged epochs in the title: also without single epochs (from the header)
@test endswith(NA._main_axis(p).title[], ", avgₑ: $(nepochs(e10))")
let x = delete_epoch(e10_erp; ep = 2:nepochs(e10_erp))
    ttl() = NA._main_axis(plot(x; ch = "Fp1", gui = false)).title[]
    @test endswith(ttl(), ", avgₑ: $(nepochs(e10))")
    x.header.recording[:nave] = 0
    @test endswith(ttl(), "Fp1")
end
p = plot(e10_erp; ch = "Fp1", tm = 200, peaks = false, gui = false)
@test only(
    only(
        filter(x -> x isa VLines && x.linewidth[] == 0.5,
            NA._main_axis(p).scene.plots),
    )[1][],
) ≈ 200 atol = 1000 / sr(e10_erp)
p = plot(e10_erp; ch = ["Fp1", "Fp2"], avg = true, gui = false)
@test p isa GLMakie.Figure
p = plot(e10_erp; ch = ["Fp1", "Fp2"], avg = false, gui = false)
@test p isa GLMakie.Figure
p = plot(e10_erp; ch = ["Fp1", "Fp2"], ci95 = true, gui = false)
@test p isa GLMakie.Figure
p = plot(e10_erp; ch = "Fp1", ci95 = true, gui = false)
@test p isa GLMakie.Figure
p = plot(e10_erp; ch = r"^Fp[12]$", ci95 = true, gui = false)
@test p isa GLMakie.Figure
@test_throws ArgumentError plot(
    keep_epoch(e10_erp; ep = 1:2);
    ch = "Fp1",
    ci95 = true,
    gui = false,
)
p = plot(e10_erp; ch = ["Fp1", "Fp2"], ci95 = true, ci_over = :epochs, gui = false)
@test p isa GLMakie.Figure
@test_throws ArgumentError plot(e10_erp; ch = "Fp1", ci_over = :x, gui = false)
@test_throws ArgumentError plot(extract_epoch(e10_erp; ep = 1); ch = "Fp1", ci95 = true,
    gui = false)
p = plot(e10_erp; ch = ["Fp1", "Fp2"], type = :stack, gui = false)
@test p isa GLMakie.Figure
p = plot(e10_erp; ch = "Fp1", type = :stack, gui = false)
@test first(c for c in p.content if c isa GLMakie.Axis).ylabel[] == "Epoch"
@test p isa GLMakie.Figure
p = plot(e10_erp; ch = ["Fp1", "Fp2"], type = :topo, gui = false)
@test p isa GLMakie.Figure
p = plot(e10_erp; ch = ["Fp1", "Fp2"], type = :gfp, gui = false)
@test p isa GLMakie.Figure
p = plot(e10_erp; ch = "eeg", tm = [100, 250, 400], tm_topo = true, gui = false)
@test p isa GLMakie.Figure
p = plot(e10_erp; ch = "Fp1", tm = 200, tm_topo = true, gui = false)
@test p isa GLMakie.Figure
p = plot(e10_erp; ch = "eeg", tm = [100, 300], tm_topo = true, type = :gfp, gui = false)
@test p isa GLMakie.Figure
@test_throws ArgumentError plot(e10_erp; ch = "eeg", tm_topo = true, gui = false)
@test_throws ArgumentError plot(
    e10_erp; ch = "eeg", tm = 100, tm_topo = true, type = :stack, gui = false,
)
# name, time and amplitude under the mouse cursor
@test NA._hover_line([0.0, 10.0, 20.0], [1.0 2.0 3.0; 5.0 6.0 7.0], 11, 5) == (2, 2)
@test NA._hover_line([0.0, 10.0, 20.0], [1.0 2.0 3.0; NaN 6.0 7.0], -5, 5) == (1, 1)
@test isnothing(NA._hover_line([0.0, 10.0], [NaN 2.0], 0, 0))
@test NA._hover_text("Cz", 100.04, -1.23456, "μV") == "Cz\n100.0 ms\n-1.235 μV"
@test NA._hover_text("Cz", 10.256, 0.5, ""; xunits = "Hz") == "Cz\n10.26 Hz\n0.5"
@test NA._label_units("Power [dB μV^2/Hz]") == "dB μV^2/Hz"
@test NA._label_units("Magnitude") == ""
hover_label(ax::GLMakie.Axis) = filter(x -> x isa GLMakie.TextLabel, ax.scene.plots)
hover_label(fig) = hover_label(NA._main_axis(fig))
no_hover(fig) = all(ax -> isempty(hover_label(ax)), NA._axes(fig))
# text of the readout with the cursor at (x, y) of the axis, `nothing` if it is hidden
function hover_at(fig, x, y; ax = NA._main_axis(fig))
    GLMakie.Makie.update_state_before_display!(fig)
    lim = ax.finallimits[]
    # (the axes may be logarithmic)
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
e10_h = keep_epoch(e10_erp; ep = 1:4)
e10_h.data[:, :, 1] = NA.Statistics.mean(e10_h.data[:, :, 2:4]; dims = 3)
k_h = 300
t_h = 1000 * e10_h.epoch_time[k_h]
hover_text(n, v) = NA._hover_text(n, t_h, v, "μV")
@test isempty(hover_label(plot(e10_h; ch = "Fp1", gui = false)))
for yrev in (false, true)
    p = plot(e10_h; ch = "Fp1", yrev = yrev)
    @test p isa GLMakie.Figure
    v_h = e10_h.data[1, k_h, 1]
    # the readout does not change the limits of the axis
    p0 = plot(e10_h; ch = "Fp1", yrev = yrev, gui = false)
    GLMakie.Makie.update_state_before_display!(p0)
    lim_h = NA._main_axis(p0).finallimits[]
    @test hover_at(p, t_h, v_h) == hover_text("Fp1", v_h)
    @test NA._main_axis(p).finallimits[] == lim_h
    # outside of the axis
    @test isnothing(hover_at(p, t_h, lim_h.origin[2] + 1.1 * lim_h.widths[2]))
end
p = plot(e10_h; ch = "Fp1", epochs = true)
for i = 1:3
    @test hover_at(p, t_h, e10_h.data[1, k_h, i + 1]) ==
          hover_text("epoch $i", e10_h.data[1, k_h, i + 1])
end
@test hover_at(p, t_h, e10_h.data[1, k_h, 1]) ==
      hover_text("average", e10_h.data[1, k_h, 1])
p = plot(e10_h; ch = "Fp1", ci95 = true)
@test hover_at(p, t_h, 0) == hover_text("mean", e10_h.data[1, k_h, 1])
p = plot(e10_h; ch = ["Fp1", "Fp2"], avg = true)
for i = 1:2
    @test hover_at(p, t_h, e10_h.data[i, k_h, 1]) ==
          hover_text(["Fp1", "Fp2"][i], e10_h.data[i, k_h, 1])
end
@test startswith(hover_at(p, t_h, sum(e10_h.data[1:2, k_h, 1]) / 2), "average")
# stacked channels and epochs (sorted by the response time)
p = plot(e10_h; ch = ["Fp1", "Fp2"], type = :stack)
for i = 1:2
    @test hover_at(p, t_h, i) ==
          hover_text(["Fp1", "Fp2"][i], e10_h.data[i, k_h, 1])
end
p = plot(e10_h; ch = "Fp1", type = :stack, rt = [300, 100, 200], sort_epochs = true)
for (i, ep) in enumerate([2, 3, 1])
    @test hover_at(p, t_h, i) == hover_text("epoch $ep", e10_h.data[1, k_h, ep + 1])
end
p = plot(e10_h; ch = "eeg", tm = [100, 300], tm_topo = true, type = :gfp)
@test hover_at(p, t_h, 0) ==
      hover_text("GFP", avg_gfp(e10_h; ch = "eeg")[k_h])
# the text is on the side of the marked point (not of the cursor) with more space
@test only(hover_label(p)).text_align[] == (:left, :top)

@info "Test: plot(): several averages"
let e = keep_epoch(e10; ep = 1:10), kw = (; gui = false)
    e.epochs.condition = repeat(["a", "b"]; inner = 5)
    a = [average_epochs(e; condition = c) for c in ("a", "b")]
    axs(fig) = NA._axes(fig)
    lns(ax) = filter(p -> p isa GLMakie.Lines, ax.scene.plots)
    leg_txt(fig) = [
        x.label[] for l in fig.content if l isa GLMakie.Legend for
        x in l.entrygroups[][1][2]
    ]
    p = plot(a; ch = "Fp1", kw...)
    x = lns(axs(p)[1])
    c = get_channel(a[1]; ch = "Fp1")[1]
    for k = 1:2
        @test last.(x[k][1][]) ≈ a[k].data[c, :, 1]
        @test first.(x[k][1][]) ≈ a[k].epoch_time .* 1000
    end
    @test leg_txt(p) == ["a (n = 5)", "b (n = 5)"]
    @test axs(p)[1].title[] == "ERP amplitude, Fp1 (± SE)"
    # symmetric y-axis; reversed
    lim(ax) = extrema(ax.finallimits[])
    @test lim(axs(p)[1])[1][2] ≈ -lim(axs(p)[1])[2][2]
    @test axs(plot(a; ch = "Fp1", yrev = true, mono = true, leg = false, kw...))[1].yreversed[]
    # name and amplitude under the mouse cursor
    p = plot(a; ch = "Fp1", names = ["x", "y"])
    v = a[2].data[c, 100, 1]
    @test startswith(hover_at(p, a[2].epoch_time[100] * 1000, v), "y (n = 5)\n")

    # bands: of the trials, without the baseline of each trial
    z = a[1].data[c, :, 2:end]
    s = NA.Statistics.std(z; dims = 2)[:] ./ sqrt(5)
    g = NA._avg_band(a[1], [c], (0, 0), :se)
    @test g.ul .- g.m ≈ s && g.m .- g.ll ≈ s && g.n == 5 && !g.differs
    g = NA._avg_band(a[1], [c], (0, 0), :ci95)
    @test g.ul .- g.m ≈ s .* 2.7764451 rtol = 1e-6
    z = z .- NA.Statistics.mean(z[1:257, :]; dims = 1)
    b = average_epochs(e; condition = "a", bl = (0, 1))
    @test sr(b) == 256
    g = NA._avg_band(b, [c], (0, 1), :sd)
    @test g.ul .- g.m ≈ NA.Statistics.std(z; dims = 2)[:] && !g.differs
    @test NA._avg_band(b, [c], (0, 0), :se).differs
    # mean of the channels
    p = plot(a; ch = ["Fp1", "Fp2"], band = :none, kw...)
    i = get_channel(a[1]; ch = ["Fp1", "Fp2"])
    @test last.(lns(axs(p)[1])[1][1][]) ≈
          NA.Statistics.mean(a[1].data[i, :, 1]; dims = 1)[:]
    b = deepcopy(a)
    b[1].header.recording[:bad_channel][i[1]] = true
    p = plot(b; ch = ["Fp1", "Fp2"], exclude_bad_channels = true, kw...)
    @test last.(lns(axs(p)[1])[1][1][]) ≈ a[1].data[i[2], :, 1]

    # small plots: the same scale, symmetric around 0
    p = plot(a; ch = "eeg", type = :topo, band = :none, kw...)
    y = maximum(o -> maximum(abs, o.data[get_channel(o; ch = "eeg"), :, 1]), a)
    @test lim(axs(p)[2])[2][2] ≈ 1.05 * y rtol = 1e-5
    @test lim(axs(p)[2])[1][2] ≈ -1.05 * y rtol = 1e-5
    @test leg_txt(p) == ["a (n = 5)", "b (n = 5)"]
    n = count(q -> q isa GLMakie.Scatter, axs(p)[1].scene.plots)
    @test n == length(get_channel(a[1]; ch = "eeg"))
    # scale in the upper left, legend in the upper right corner; the figure is higher if the
    # legend is long: small plots and the head outline are never covered
    topo(n, name) = plot(
        repeat(a, 6)[1:n]; ch = "eeg", type = :topo, band = :none,
        names = ["$name $k" for k = 1:n], kw...,
    )
    long = "a long name of a condition, number"
    q, q5, q12 = topo(12, long), topo(5, long), topo(12, "name")
    @test size(p.scene) == (1000, 1000)
    @test all(f -> size(f.scene)[1] == 1000 && size(f.scene)[2] < 1150, (q, q5, q12))
    # legend: at most 4 rows and 3 columns, as few columns as possible, read from top to bottom
    @test NA._column_order(4, 1) == 1:4 && NA._column_order(5, 2) == [1, 4, 2, 5, 3]
    @test NA._column_order(4, 3) == [1, 3, 4, 2]
    @test all(sort(NA._column_order(n, k)) == 1:n for k = 1:3 for n = k:13)
    nbanks(f) = only(x for x in f.content if x isa GLMakie.Legend).nbanks[]
    @test nbanks(p) == 1 && nbanks(topo(4, long)) == 1
    @test nbanks(q5) == 2 && nbanks(q12) == 3 && nbanks(q) == 3
    @test leg_txt(q5) == ["$long $k (n = 5)" for k in NA._column_order(5, 2)]
    @test leg_txt(q12) == ["name $k (n = 5)" for k in NA._column_order(12, 3)]
    # names too long for the legend
    @test leg_txt(q) == ["cond. $k (n = 5)" for k in NA._column_order(12, 3)]
    @test leg_txt(topo(2, long^6)) == ["cond. 1 (n = 5)", "cond. 2 (n = 5)"]
    for f in (p, q, q5, q12)
        ax, sc = axs(f)
        l = only(x for x in f.content if x isa GLMakie.Legend)
        bs = (sc.layoutobservables.computedbbox[], l.layoutobservables.computedbbox[])
        @test maximum(bs[1])[1] < minimum(bs[2])[1]
        vp, fl = ax.scene.viewport[], ax.finallimits[]
        u = GLMakie.widths(vp) ./ GLMakie.widths(fl)
        @test u[1] ≈ u[2] rtol = 0.01
        px(pt) = (pt .- minimum(fl)) .* u .+ minimum(vp)
        for m in filter(x -> x isa GLMakie.Scatter, ax.scene.plots)
            c, w = px(only(m[1][])), m.markersize[] .* u ./ 2
            @test !any(b -> all(minimum(b) .< c .+ w) && all(maximum(b) .> c .- w), bs)
        end
        @test !any(b -> any(t -> px((cosd(t), sind(t))) in b, 0:180), bs)
        @test !any(b -> px((0, 1.1)) in b, bs)
    end
    @test plot(b; ch = ["Fp1", "Cz"], type = :topo, ylim = :channel, yrev = true,
        leg = false, kw...) isa GLMakie.Figure
    p = plot(a[1:1]; ch = ["Fp1", "Cz"], type = :topo, ylim = (-10, 20), band = :ci95,
        kw...)
    @test lim(axs(p)[2])[1][2] ≈ -10 && lim(axs(p)[2])[2][2] ≈ 20

    # averages without single epochs; standard errors of ERPLAB
    f = joinpath(testfiles_path, "eeg", "avg-test-erplab.erp")
    b, se = import_erpset(f)[1:4], import_erpset(f; sem = true)
    p = plot(b; se = se, ch = "PO8", kw...)
    @test leg_txt(p)[1] == "Faces, Correct (n = 52)"
    bnd = filter(q -> q isa GLMakie.Band, axs(p)[1].scene.plots)
    c = get_channel(b[1]; ch = "PO8")[1]
    @test length(bnd) == 4
    @test last.(bnd[1][2][]) ≈ b[1].data[c, :, 1] .+ se[1].data[c, :, 1] rtol = 1e-5
    @test plot(b; ch = ["PO7", "PO8"], type = :topo, se = se, band = :ci95, kw...) isa
          GLMakie.Figure

    @test_throws ArgumentError plot(NA.NEURO[]; ch = "Fp1", kw...)
    @test plot(repeat(a, 6); ch = "Fp1", kw...) isa GLMakie.Figure
    @test_throws ArgumentError plot(repeat(a, 7); ch = "Fp1", kw...)
    @test_throws ArgumentError plot(a; ch = "Fp1", names = ["a"], kw...)
    @test_throws ArgumentError plot(a; ch = "Fp1", type = :stack, kw...)
    @test_throws ArgumentError plot(a; ch = "Fp1", band = :x, kw...)
    @test_throws ArgumentError plot(a; ch = "eeg", type = :topo, ylim = :x, kw...)
    @test_throws ArgumentError plot(a; ch = "eeg", type = :topo, ylim = (1, 0), kw...)
    @test_throws ArgumentError plot(b; ch = "PO8", se = se[1:2], kw...)
    @test_throws ArgumentError plot(b; ch = "PO8", se = se, band = :sd, kw...)
    @test_throws ArgumentError plot(b; ch = ["PO7", "PO8"], se = se, kw...)
    @test_throws "time axis" plot([a[1], b[1]]; ch = "Fp1", kw...)
    @test_throws "Channels not in all" plot(
        [a[1], keep_channel(a[2]; ch = "Cz")]; ch = "Fp1", kw...,
    )
end

@info "Test: plot_avg_measures()"
# the points under the mouse cursor are the values of avg_measures()
w_m = (t = (0.2, 0.8), peak = :pos)
p = plot_avg_measures(e10_h; ch = ["Fp1", "Fp2"], w_m...)
r_m = avg_measures(e10_h; ch = ["Fp1", "Fp2"], w_m...)
@test [ax.title[] for ax in NA._axes(p)] == ["Fp1", "Fp2"]
for i = 1:2
    ax = NA._axes(p)[i]
    @test hover_at(p, 1000 * r_m.t_peak[i], r_m.peak[i]; ax = ax) ==
          NA._hover_text("peak", 1000 * r_m.t_peak[i], r_m.peak[i], "μV")
    @test occursin("no onset", ax.subtitle[]) == isnan(r_m.t_onset[i])
    @test occursin("peak at the edge", ax.subtitle[]) == r_m.edge[i]
end
# y-axis: symmetric around 0, the same in all plots
lim_m = [ax.finallimits[] for ax in NA._axes(p)]
@test lim_m[1] == lim_m[2] && lim_m[1].origin[2] ≈ -lim_m[1].widths[2] / 2
# other measures, baseline
bl_m = (0, 0.1)
p = plot_avg_measures(e10_h; ch = "Fp1", w_m..., bl = bl_m, measures = [:ptp, :auc, :mean])
r_m = avg_measures(e10_h; ch = "Fp1", w_m..., bl = bl_m)
@test hover_at(p, 1000 * r_m.t_min[1], r_m.min[1]) ==
      NA._hover_text("minimum", 1000 * r_m.t_min[1], r_m.min[1], "μV")
@test hover_at(p, 500, r_m.mean[1]) == "mean\n" * NA._hover_value(r_m.mean[1], "μV")
@test count(x -> x isa GLMakie.Band, NA._main_axis(p).scene.plots) == 2
# time point
p = plot_avg_measures(e10_h; ch = "Fp1", t = t_h / 1000)
@test hover_at(p, t_h, e10_h.data[1, k_h, 1]) ==
      hover_text("amplitude", e10_h.data[1, k_h, 1])
# single epochs, plot options
p = plot_avg_measures(e10_h; ch = "Fp1", ep = 2:4, w_m..., measures = :t_area, gui = false,
    yrev = true, ylink = false, leg = false, mono = true, title = "x")
@test [split(ax.title[], ", ")[2] for ax in NA._axes(p)] ==
      ["epoch 2", "epoch 3", "epoch 4"]
@test all(ax -> isempty(hover_label(ax)), NA._axes(p))
# no local peak
p = plot_avg_measures(e10_h; ch = "Fp1", t = (0.2, 0.22), neighbors = 1000)
@test startswith(NA._main_axis(p).subtitle[], "no peak") ||
      isfinite(avg_measures(e10_h; ch = "Fp1", t = (0.2, 0.22), neighbors = 1000).peak[1])
@test_throws ArgumentError plot_avg_measures(e10_h; ch = "Fp1", measures = Symbol[])
@test_throws ArgumentError plot_avg_measures(e10_h; ch = "Fp1", measures = :x)
@test_throws ArgumentError plot_avg_measures(e10_h; ch = "Fp1", ep = 9)
@test_throws ArgumentError plot_avg_measures(e10_h; ch = "Fp1", t = (0, 1000))

@info "Test: plots: the same ticks in all plots of one type"
f_tk = collect(0:0.5:50)
for p in (
    plot_psd(f_tk, sin.(f_tk)), plot_psd(f_tk, rand(3, 101)),
    plot_coherence(rand(101), f_tk), plot_coherence(rand(3, 101), f_tk),
)
    ax = NA._main_axis(p)
    @test ax.xticks[] == NA._frq_axis_kwargs(:lin).xticks
    @test ax.xminorticksvisible[] && ax.yminorticksvisible[]
    @test ax.xminorticks[] == ax.yminorticks[] == NA.IntervalsBetween(5)
end
for p in (
    plot(e10_h; ch = "Fp1", gui = false),
    plot(e10_h; ch = ["Fp1", "Fp2"], gui = false),
    plot(e10_h; ch = ["Fp1", "Fp2"], type = :gfp, gui = false),
    plot_avg_measures(e10_h; ch = "Fp1", gui = false),
)
    ax = NA._main_axis(p)
    for (k, v) in pairs(merge(NA._TIME_AXIS_KWARGS, NA._VALUE_AXIS_KWARGS))
        @test getproperty(ax, k)[] == v
    end
end

@info "Test: plot_filter()"
p = plot_filter(;
    fs = 256,
    fprototype = :butterworth,
    ftype = :hp,
    cutoff = 10,
    order = 8,
    gui = false,
)
@test p isa GLMakie.Figure
p = plot_filter(;
    fs = 256,
    fprototype = :chebyshev1,
    ftype = :hp,
    cutoff = 10,
    order = 8,
    gui = false,
)
@test p isa GLMakie.Figure
p = plot_filter(;
    fs = 256,
    fprototype = :chebyshev2,
    ftype = :hp,
    cutoff = 10,
    order = 8,
    gui = false,
)
@test p isa GLMakie.Figure
p = plot_filter(;
    fs = 256,
    fprototype = :elliptic,
    ftype = :hp,
    cutoff = 10,
    order = 8,
    rs = 4,
    rp = 2,
    gui = false,
)
@test p isa GLMakie.Figure
p = plot_filter(;
    fs = 256,
    fprototype = :iirnotch,
    ftype = :lp,
    cutoff = 10,
    bw = 0.5,
    gui = false,
)
@test p isa GLMakie.Figure
p = plot_filter(;
    fs = 256,
    fprototype = :fir,
    ftype = :lp,
    cutoff = 10,
    order = 11,
    bw = 0.5,
    gui = false,
)
@test p isa GLMakie.Figure
p = plot_filter(;
    fs = 256,
    fprototype = :fir,
    ftype = :hp,
    cutoff = 10,
    order = 11,
    bw = 0.5,
    gui = false,
)
@test p isa GLMakie.Figure
p = plot_filter(;
    fs = 256,
    fprototype = :firls,
    ftype = :bp,
    cutoff = (10, 12),
    order = 11,
    bw = 0.5,
    gui = false,
)
@test p isa GLMakie.Figure
p = plot_filter(;
    fs = 256,
    fprototype = :remez,
    ftype = :bs,
    cutoff = (10, 12),
    order = 11,
    bw = 0.5,
    gui = false,
)
@test p isa GLMakie.Figure

@info "Test: plot_locs()"
p = plot(e10, :locs; ch = "eeg", gui = false)
@test p isa GLMakie.Figure
p = plot(e10, :locs; ch = "eeg", sch = ["Fp1", "Fp2"], gui = false)
@test p isa GLMakie.Figure

@info "Test: plot_psd()"
# log frequency axis: the x-axis ends at the highest plotted frequency (not at the next decade)
f_log = collect(0:0.5:128.0)
p_log = abs.(randn(NA.Random.MersenneTwister(1), 3, length(f_log))) .+ 1
for fig in (plot_psd(f_log, p_log[1, :]; frq = :log), plot_psd(f_log, p_log; frq = :log),
    plot_phs(f_log, p_log[1, :]; frq = :log), plot_phs(f_log, p_log; frq = :log))
    ax_log = first(c for c in fig.content if c isa GLMakie.Axis)
    @test ax_log.limits[][1] == (0.5, 128.0)
end
@test plot_spectrogram(f_log, p_log; frq = :log) isa GLMakie.Figure
p = plot(psd(e10; ch = "Fp1"); ep = 1, gui = false)
@test p isa GLMakie.Figure
p = plot(psd(e10; ch = "Fp1", method = :mw); ep = 1, gui = false)
@test p isa GLMakie.Figure
p = plot(psd(e10; ch = "Fp1", method = :mt); ep = 1, gui = false)
@test p isa GLMakie.Figure
p = plot(psd(e10; ch = "Fp1", method = :stft); ep = 1, gui = false)
@test p isa GLMakie.Figure
p = plot(psd(e10; ch = "Fp1", method = :fft); ep = 1, gui = false)
@test p isa GLMakie.Figure
p = plot(psd(e10; ch = "Fp1", method = :gh); ep = 1, gui = false)
@test p isa GLMakie.Figure
p = plot(psd_rel(e10; ch = "Fp1", flim = band_frq(e10; band = :delta)); ep = 1, gui = false)
@test p isa GLMakie.Figure
p = plot(psd(e10; ch = ["Fp1", "Fp2"]); ep = 1, avg = true, gui = false)
@test p isa GLMakie.Figure
p = plot(psd(e10; ch = ["Fp1", "Fp2"]); ep = 1, avg = false, gui = false)
@test p isa GLMakie.Figure
p = plot(psd(e10; ch = ["Fp1", "Fp2"]); ep = 1, ci95 = true, gui = false)
@test p isa GLMakie.Figure
p = plot(psd(e10; ch = ["Fp1", "Fp2"]); ep = 1, type = :w3d, gui = false)
@test p isa GLMakie.Figure
p = plot(psd(e10; ch = ["Fp1", "Fp2"]); ep = 1, type = :s3d, gui = false)
@test p isa GLMakie.Figure
p = plot(psd(e10; ch = ["Fp1", "Fp2"]); ep = 1, type = :topo, gui = false)
@test p isa GLMakie.Figure

@info "Test: plot_save()"
p = NA.plot(e10; ch = "Fp1", gui = false)
NA.plot_save(p; file_name = "test.png")
@test isfile("test.png")
isfile("test.png") && rm("test.png")
# size of the page in points (in a compressed stream of objects); embedded raster images
function pdf_page(f)
    pdf = String(Char.(read(f))) # one character for each byte
    for m in eachmatch(r"/Type /ObjStm.*?\nstream\n(.*?)\nendstream"s, pdf)
        s = transcode(NA.CodecZlib.ZlibDecompressor, UInt8.(collect(m[1])))
        b = match(r"/MediaBox \[ 0 0 ([\d.]+) ([\d.]+) \]", String(s))
        isnothing(b) || return parse.(Float64, b.captures)
    end
    return nothing
end
pdf_image(f) = occursin("/Subtype /Image", read(f, String))
svg_page(f) = parse.(
    Float64,
    match(r"<svg [^>]*?width=\"([\d.]+)\" height=\"([\d.]+)\"", read(f, String)).captures,
)
png_size(f) = reverse(size(NA.FileIO.load(f)))
mktempdir() do d
    p = plot_signal(collect(0:0.01:1), sin.(0:0.01:1))
    w, h = size(p.scene)
    pdf, svg, png = joinpath.(d, ("p.pdf", "p.svg", "p.png"))
    # vector graphics, 1 pixel is 1 point
    @test plot_save(p; file_name = pdf) === nothing
    @test pdf_page(pdf) == [w, h]
    @test !pdf_image(pdf)
    @test GLMakie.Makie.current_backend() === GLMakie
    # size in mm, the aspect ratio is kept; the figure is not changed
    plot_save(p; file_name = pdf, width = 90, font_size = 8)
    @test pdf_page(pdf) ≈ [90, 90 * h / w] .* 72 ./ 25.4 atol = 1
    @test size(p.scene) == (w, h)
    plot_save(p; file_name = pdf, height = 50)
    @test pdf_page(pdf) ≈ [50 * w / h, 50] .* 72 ./ 25.4 atol = 1
    plot_save(p; file_name = pdf, width = 90, height = 90)
    @test pdf_page(pdf) ≈ [90, 90] .* 72 ./ 25.4 atol = 1
    # SVG: CSS pixels, 96 per inch
    plot_save(p; file_name = svg, width = 90)
    @test svg_page(svg) ≈ [90, 90 * h / w] .* 96 ./ 25.4 atol = 1
    @test !occursin("<image", read(svg, String))
    # raster images
    plot_save(p; file_name = pdf, width = 90, raster = true)
    @test pdf_page(pdf) ≈ [90, 90 * h / w] .* 72 ./ 25.4 atol = 1
    @test pdf_image(pdf)
    plot_save(p; file_name = svg, width = 90, raster = true)
    @test svg_page(svg) ≈ [90, 90 * h / w] .* 96 ./ 25.4 atol = 1
    @test occursin("<image", read(svg, String))
    # PNG: size of the figure or dots per inch
    plot_save(p; file_name = png)
    @test png_size(png) == (w, h)
    plot_save(p; file_name = png, width = 90)
    @test png_size(png)[1] ≈ 90 / 25.4 * 300 atol = 1
    plot_save(p; file_name = png, width = 90, dpi = 600)
    @test png_size(png)[1] ≈ 90 / 25.4 * 600 atol = 1
    @test size(p.scene) == (w, h)
    # 3D plots are always raster images
    p3 = plot(psd(e10; ch = ["Fp1", "Fp2"]); ep = 1, type = :w3d, gui = false)
    plot_save(p3; file_name = pdf, width = 90)
    @test pdf_image(pdf)
    # too large text
    out = joinpath(d, "out.txt")
    v = NA.verbose
    NA.verbose = true
    open(out, "w") do io
        redirect_stdout(io) do
            plot_save(p; file_name = joinpath(d, "s.pdf"), width = 90, font_size = 8)
            println("---")
            return plot_save(
                p;
                file_name = joinpath(d, "l.pdf"),
                width = 90,
                font_size = 40,
            )
        end
    end
    NA.verbose = v
    @test occursin.("does not fit", split(read(out, String), "---")) == [false, true]
    @test size(p.scene) == (w, h)
    @test_throws ArgumentError plot_save(p; file_name = joinpath(d, "p.jpg"))
    @test_throws ArgumentError plot_save(p; file_name = pdf, width = 0)
    @test_throws ArgumentError plot_save(p; file_name = pdf, height = -1)
    @test_throws ArgumentError plot_save(p; file_name = pdf, font_size = 0)
    @test_throws ArgumentError plot_save(p; file_name = pdf, dpi = 0)
end
# the text has the same number of units in the layout, whatever the size
@test NA._figure_layout((900, 450), 14) == (size = (900, 450), pt = 1.0)
@test NA._figure_layout((900, 450), 14; font_size = 7) == (size = (900, 450), pt = 0.5)
l = NA._figure_layout((900, 450), 14; width = 90, font_size = 8)
@test l.size == (446, 223)
@test l.pt * 446 ≈ 90 / 25.4 * 72
@test l.pt ≈ 8 / 14 rtol = 0.01

@info "Test: plot_signal() / plot()"
t = 0:0.1:1
s = sin.(t)
p = plot_signal(t, s)
@test p isa GLMakie.Figure
p = NA.plot(e10; ch = "Fp1", gui = false)
@test p isa GLMakie.Figure
p = NA.plot(e10; ch = ["Fp1", "Fp2"], type = :butterfly, gui = false)
@test p isa GLMakie.Figure
# epoched signal: the view starts at epoch `ep` (clamped so that n_epochs epochs are shown)
view_x0(f) = [a.targetlimits[].origin[1] for a in f.content if a isa GLMakie.Axis][1]
@test view_x0(NA.plot(e10; ch = "Fp1", ep = 3, gui = false)) ≈
      2 * epoch_duration(e10)
@test view_x0(NA.plot(e10; ch = "Fp1", ep = nepochs(e10), gui = false)) ≈
      (nepochs(e10) - 5) * epoch_duration(e10)
p = NA.plot(
    e10;
    ch = ["Fp1", "Fp2"],
    type = :butterfly,
    avg = false,
    gui = false,
)
@test p isa GLMakie.Figure
p = NA.plot(
    e10;
    ch = ["Fp1", "Fp2"],
    type = :butterfly,
    avg = false,
    ci95 = true,
    gui = false,
)
@test p isa GLMakie.Figure

@info "Test: plot_spectrogram()"
p = plot(spectrogram(e10; ch = "Fp1"); ep = 1, gui = false)
@test p isa GLMakie.Figure
p = plot(spectrogram(e10; ch = "Fp1", method = :stft); ep = 1, gui = false)
@test p isa GLMakie.Figure
p = plot(spectrogram(e10; ch = "Fp1", method = :mt); ep = 1, gui = false)
@test p isa GLMakie.Figure
p = plot(spectrogram(e10; ch = "Fp1", method = :mw); ep = 1, gui = false)
@test p isa GLMakie.Figure
p = plot(spectrogram(e10; ch = "Fp1", method = :gh); ep = 1, gui = false)
@test p isa GLMakie.Figure
p = plot(spectrogram(e10; ch = "Fp1", method = :cwt); ep = 1, gui = false)
@test p isa GLMakie.Figure
# flim between the (non-uniform) CWT frequencies
p = plot(spectrogram(e10; ch = "Fp1", method = :cwt); ep = 1, flim = (0, 40), gui = false)
@test p isa GLMakie.Figure
p = plot(spectrogram(e10; ch = "Fp1", method = :cwt); ep = 1, coi = false, gui = false)
@test p isa GLMakie.Figure
# markers: only those in the segment or the epoch, in the time of the plot, labels within the axis;
# one plot of all lines and one of all labels
function spec_markers(obj; seg = nothing, kwargs...)
    isnothing(seg) || (obj = crop(obj; seg = seg))
    ax = first(
        filter(
            x -> x isa GLMakie.Axis,
            plot(spectrogram(obj; ch = "Fp1"); gui = false, kwargs...).content,
        ),
    )
    pl(T) = [p[1][] for p in ax.scene.plots if p isa T]
    x, lbl = pl(GLMakie.Makie.VLines), pl(GLMakie.Makie.TextLabel)
    @test length(x) == length(lbl) <= 1
    return (x = reduce(vcat, x; init = Float64[]), lbl = reduce(vcat, lbl; init = []))
end
mrk = DataFrame(
    :type => "stim",
    :start => [4.0, 25.0],
    :length => 0.0,
    :value => "x",
    :channel => [String[], String[]],
)
eeg_mrk = deepcopy(eeg)
eeg_mrk.markers = copy(mrk)
e10_mrk = deepcopy(e10)
e10_mrk.markers = copy(mrk)
for frq in (:lin, :log)
    local m
    m = spec_markers(eeg_mrk; seg = (20, 30), flim = (0, 40), frq = frq)
    # (the time of the cropped signal starts at 0)
    @test m.x == [5.0]
    @test m.lbl[1][1] == 5.0 && 0 < m.lbl[1][2] < 40
end
@test spec_markers(e10_mrk; ep = 1, flim = (0, 40)).x == [4.0]
@test isempty(spec_markers(e10_mrk; ep = 2, flim = (0, 40)).x)
@test spec_markers(e10_mrk; ep = 3, flim = (0, 40)).x ≈ [5.0 + e10.epoch_time[1]] atol =
    0.01
m = spec_markers(eeg_mrk; seg = (0, 30), flim = (0, 40))
@test m.x == [4.0, 25.0] && first.(m.lbl) == [4.0, 25.0]
# signal plot: labels above the plot (ticks of the top axis), none without markers
function sig_markers(obj; kwargs...)
    p = NA.plot(obj; ch = ["Fp1", "Fp2"], gui = false, kwargs...)
    ax = [c for c in p.content if c isa GLMakie.Axis]
    lin = [p for p in ax[1].scene.plots if p isa GLMakie.Makie.VLines]
    return (
        ticks = [a.xticks[] for a in ax[2:end] if a.xticklabelrotation[] ≈ pi / 2],
        x = [p[1][] for p in lin],
        color = [p.color[] for p in lin],
        title = [a.title[] for a in ax],
    )
end
m = sig_markers(eeg_mrk; title = "t")
@test m.ticks == [([4.0, 25.0], ["stim / x", "stim / x"])] && m.x == [[4.0, 25.0]]
# the title above the labels
@test m.title == ["", "t"]
# colors of the lines: the same for the same value
eeg_mrk.markers.value = ["x", "y"]
c = only(sig_markers(eeg_mrk).color)
@test c[1] != c[2]
c = only(sig_markers(eeg_mrk; marker_color = :type).color)
@test c[1] == c[2] == GLMakie.RGBAf(NA._marker_type_color("stim"))
c = only(sig_markers(eeg_mrk; mono = true).color)
@test all(==(GLMakie.RGBAf(0, 0, 0, 1)), c)
@test_throws ArgumentError sig_markers(eeg_mrk; marker_color = :x)
# epochs: labels of the markers and numbers of the epochs
m = sig_markers(e10_mrk; title = "t")
@test m.ticks == [([4.0, 25.0], ["stim / x", "stim / x"])]
# (axes: plot, epoch numbers, labels of the markers)
@test m.title == ["", "", "t"]
m = sig_markers(e10_mrk; title = "t", ep_labels = false)
@test m.title == ["", "t"]
eeg_mrk.markers = eeg_mrk.markers[1:0, :]
m = sig_markers(eeg_mrk; title = "t")
@test isempty(m.ticks) && isempty(m.x) && m.title == ["t"]
# a label that would be drawn over the previous one is left out; long labels are shortened
@test NA._marker_ticks([5.0, 1.0, 1.01], ["c", "a", "b"], 10) == ([1.0, 5.0], ["a", "c"])
@test NA._marker_labels(
    ["stim", "annotation", "annotation"],
    ["s71", "eyes closed", "a"^30],
) == ["stim / s71", "eyes closed", "a"^19 * "…"]
# epoch numbers: at the epoch centers, moved aside if the label of a marker is there
@test NA._epoch_number_pos(2, 1.0, 5, Float64[]) == [0.5, 1.5]
@test NA._epoch_number_pos(3, 1.0, 5, [0.2, 1.5, 2.48]) ≈ [0.5, 1.58, 2.56]
@test NA._epoch_number_pos(1, 1.0, 5, [0.5, 0.6]) ≈ [0.42]
# the color of a value does not change when markers are added
d = Dict{String, GLMakie.RGBAf}()
c1 = NA._marker_colors!(d, ["stim"], ["b"], :value)
c2 = NA._marker_colors!(d, ["stim", "stim"], ["a", "b"], :value)
@test c1[1] == c2[2] != c2[1]
# more than 6 values: colors for the most frequent ones, the others are black
val = [string.(1:8); "8"]
c = NA._marker_colors!(empty(d), fill("stim", 9), val, :value)
@test c[8] == c[9] == GLMakie.RGBAf(NA._group_colors(6)[1])
@test allunique(c[1:6]) && c[6] == c[7] == GLMakie.RGBAf(0, 0, 0, 1)
# cone of influence: shaded on linear and log frequency axes
cw = cwtspectrogram(e10.data[1, :, 1]; fs = sr(e10))
for frq in (:lin, :log)
    local p
    p = plot_spectrogram(cw.t, cw.f, cw.m; frq = frq, coi = cw.coi)
    @test p isa GLMakie.Figure
end
@test_throws ArgumentError plot_spectrogram(cw.t, cw.f, cw.m; coi = cw.coi[2:end])
p = plot(spectrogram(e10; ch = "Fp1", method = :hht); ep = 1, gui = false)
@test p isa GLMakie.Figure
p = plot(spectrogram(e10; ch = ["Fp1", "Fp2"]); ep = 1, gui = false)
@test p isa GLMakie.Figure
p = plot(spectrogram(e10; ch = "eeg"); ep = 1, type = :topo, gui = false)
@test p isa GLMakie.Figure

@info "Test: plot_topo()"
p = plot(e10, :topo; ch = "eeg", tpos = 0)
@test p isa GLMakie.Figure
p = plot(e10, :topo; ch = "eeg", tpos = 0, imethod = :nn)
# extrapolation beyond the channels: local (extended convex hull), head (circle), box
for e in (:local, :head, :box)
    @test plot(e10, :topo; ch = "eeg", tpos = 0, extrapolate = e) isa GLMakie.Figure
end
@test_throws ArgumentError plot(e10, :topo; ch = "eeg", tpos = 0, extrapolate = :circle)
xe = [0.0, 0.5, -0.5, 0.0, 0.0, 0.5, 0.5];
ye = [0.0, 0.0, 0.0, 0.5, -0.5, 0.5, 0.5]
r = NA._topo_extrapolate(collect(1.0:7), xe, ye, :local)
@test length(r.x) > 7 && r.s[1:7] == 1:7 && !isempty(r.polygon) &&
      all(v -> 1 <= v <= 7, r.s)
@test NA._in_polygon(0.0, 0.0, r.polygon) && !NA._in_polygon(2.0, 0.0, r.polygon)
r = NA._topo_extrapolate(collect(1.0:7), xe, ye, :head)
@test isempty(r.polygon) && r.radius == 1 &&
      all(x -> hypot(x...) > 1.1, zip(r.x[8:end], r.y[8:end]))
@test NA._topo_polygon_out([(1.0, 0.0), (-1.0, 0.0), (0.0, 1.0), (0.0, -1.0)], 0.5)[1] ==
      (1.5, 0.0)
@test length(NA._topo_extrapolate(collect(1.0:7), xe, ye, :box).x) == 11
# channels at the same position, one with a coordinate of -0.0
r = NA._topo_extrapolate(collect(1.0:8), [xe; -0.0], [ye; 0.5], :local)
@test r.s[1:8] == 1:8 && all(isfinite, r.s)
# several time points: one map per time point, shared colorbar
@test plot(e10, :topo; ch = "eeg", tpos = [0, 0.5, 1], ps = :s) isa GLMakie.Figure
@test plot(
    e10,
    :topo;
    ch = "eeg",
    tpos = [0, 0.5, 1, 1.5],
    nr = 2,
    ps = :s,
    nmethod = :none,
) isa GLMakie.Figure
@test plot(
    e10,
    :topo;
    ch = "eeg",
    tpos = [0, 0.5],
    ps = :s,
    nmethod = :zscore,
    title = "maps",
) isa GLMakie.Figure
# time points in later epochs, common color range of the values
@test plot(e10, :topo; ch = "eeg", tpos = [1, 15], ps = :s, nmethod = :none) isa
      GLMakie.Figure
# matrix of values: one map per column, shared colorbar (range of the values, without bad channels)
let c = labels(e10)[get_channel(e10; ch = "eeg")], n = length(c), d = [1:n -(1:n) zeros(n)]
    # limits of the shared colorbar (a colorbar with no map in its own axis)
    lims(p) = [Tuple(x.limits[]) for x in p.content if x isa GLMakie.Colorbar]
    kw = (; ch = "eeg", amethod = :none, ps = :m)
    @test lims(plot(e10, :topo; data = d, nmethod = :none, kw...)) == [(-n, n)]
    @test lims(plot(e10, :topo; data = d, kw...)) == [(-1, 1)]
    @test lims(plot(e10, :topo; data = d, crange = (-50, 50), nr = 3, kw...)) == [(-50, 50)]
    @test isempty(lims(plot(e10, :topo; data = d, cb = false, kw...)))
    # as many maps as columns, in nr rows
    sz(p) = size(p.scene)
    p1 = plot(e10, :topo; data = d[:, 1:1], cb = false, kw...)
    p3 = plot(e10, :topo; data = d, cb = false, kw...)
    p2 = plot(e10, :topo; data = d, cb = false, nr = 2, kw...)
    @test sz(p3)[1] > 2.5 * sz(p1)[1]
    @test sz(p3)[2] ≈ sz(p1)[2] atol = 2
    @test sz(p2)[1] < sz(p3)[1] && sz(p2)[2] > 1.8 * sz(p3)[2]
    # each map is that of its column, with its title: a change of the 2nd one changes the image
    # only in the middle (copies: the buffer of the screen is used again)
    img(p) = copy(GLMakie.colorbuffer(p))
    changed(a, b) = findall(vec(any(a .!= b; dims = 1))) ./ size(a, 2)
    kw3 = (; nmethod = :none, crange = (-n, n), kw...)
    t = ["C1", "C2", "C3"]
    p = img(plot(e10, :topo; data = d, title = t, kw3...))
    @test isempty(changed(p, img(plot(e10, :topo; data = d, title = t, kw3...))))
    for q in (
        plot(e10, :topo; data = [d[:, 1] d[:, 1] d[:, 3]], title = t, kw3...),
        plot(e10, :topo; data = d, title = ["C1", "X", "C3"], kw3...),
    )
        x = changed(p, img(q))
        @test !isempty(x) && 0.25 < minimum(x) && maximum(x) < 0.7
    end
    # averaged by default
    p = plot(e10, :topo; ch = "eeg", data = d, ps = :m)
    @test sz(p) ==
          sz(plot(e10, :topo; ch = "eeg", data = vec(sum(d; dims = 2)) .+ 0, ps = :m))
    @test plot(e10, :topo; ch = "eeg", tpos = [0, 0.5], title = ["a", "b"], ps = :m) isa
          GLMakie.Figure
    @test_throws ArgumentError plot(e10, :topo; data = d, title = ["a", "b"], kw...)
    @test_throws ArgumentError plot(e10, :topo; data = d[1:(n - 1), :], kw...)
    @test_throws ArgumentError plot(e10, :topo; data = d, file_name = "x.gif", kw...)
    @test_throws ArgumentError plot(
        e10,
        :topo;
        ch = "eeg",
        tpos = [0, 1],
        title = ["a", "b"],
        file_name = "x.gif",
    )
    # color of the sensor markers, not of the highlighted ones
    cols(p) = [
        GLMakie.to_color(x.color[]) for
        x in p.content[1].scene.plots if x isa GLMakie.Scatter
    ]
    m = GLMakie.to_color(:blue)
    # (without the marker of the point under the mouse cursor)
    kw_c = (; ch = "eeg", tpos = 0, gui = false)
    p = plot(e10, :topo; smarker_color = :blue, slabels = false, kw_c...)
    @test cols(p) == fill(m, n)
    p = plot(e10, :topo; smarker_color = :blue, sch = "Cz", kw_c...)
    @test count(==(m), cols(p)) == n - 1
    p = plot(e10, :topo; kw_c...)
    @test cols(p) == fill(GLMakie.to_color(:black), n)
end
# animation: one frame per time point, common color range
tmp_t = mktempdir()
frames(f) = NA._test_movie_load(f).frames
f_t = joinpath(tmp_t, "topo.mp4")
@test isnothing(
    plot(
        e10,
        :topo;
        ch = "eeg",
        tpos = [1, 2, 15],
        ps = :m,
        nmethod = :none,
        file_name = f_t,
    ),
)
f = frames(f_t)
@test length(f) == 3 && f[1] != f[2] != f[3]
# maps of an odd height (267 px) are extended to an even one, without a line of random pixels
@test all(x -> size(x) == (300, 268), f)
@test all(x -> all(c -> NA.GLMakie.red(c) > 0.9, x[:, [1, end]]), f)
# a frame is the map of its time point (also its orientation)
c_t = get_channel(e10; ch = "eeg")
r = NA._topo_crange(e10, c_t, [1, 2, 15])
t = NA._topo_values(e10, c_t, [1, 2, 15]).t[2]
p = plot(
    e10,
    :topo;
    ch = "eeg",
    tpos = t,
    ps = :m,
    nmethod = :none,
    crange = r,
    title = NA._topo_frame_title("default", t),
)
x = rotr90(GLMakie.colorbuffer(p; px_per_unit = 1))
@test NA.mean(abs.(Float64.(GLMakie.red.(x)) .- Float64.(GLMakie.red.(f[2][:, 2:end])))) <
      0.03
f_t = joinpath(tmp_t, "topo.gif")
@test isnothing(
    plot(e10, :topo; ch = "eeg", tpos = 0:0.1:0.3, ps = :s, file_name = f_t, fps = 5),
)
@test length(frames(f_t)) == 4
@test isnothing(
    plot(
        e10,
        :topo;
        ch = "eeg",
        tpos = [0, 1],
        ps = :s,
        nmethod = :zscore,
        crange = (-3, 3),
        title = "",
        file_name = f_t,
    ),
)
@test length(frames(f_t)) == 2
# without crange, the wrong type of file, one time point, no time points, time out of range
for (kw, f) in (
    ((; tpos = [0, 1], nmethod = :zscore), "topo.mp4"),
    ((; tpos = [0, 1]), "topo.png"),
    ((; tpos = [0, 1], fps = 0), "topo.mp4"),
    ((; tpos = 1), "topo.mp4"),
    ((; data = rand(19)), "topo.mp4"),
    ((; tpos = [0, 1e6]), "topo.mp4"),
)
    @test_throws ArgumentError plot(
        e10,
        :topo;
        ch = "eeg",
        file_name = joinpath(tmp_t, f),
        kw...,
    )
end
@test NA._topo_frame_title("default", 0.1) == "0.100 s"
@test NA._topo_frame_title("P300", 0.1) == "P300: 0.100 s"
@test NA._topo_frame_title("", 0.1) == ""
# common color range: values of the time points, without bad channels
r = NA._topo_values(e10, c_t, [0, 15])
@test r.values[:, 1] == e10.data[c_t, 1, 1]
@test r.t[2] ≈ 15 atol = 1 / sr(e10)
@test NA._topo_crange(e10, c_t, [0, 15]) == extrema(r.values)
e_b = deepcopy(e10)
e_b.data[c_t[1], :, :] .= 1e6
e_b.header.recording[:bad_channel][c_t[1]] = true
@test NA._topo_crange(e_b, c_t, [0, 15])[2] == 1e6
@test NA._topo_crange(e_b, c_t, [0, 15]; exclude_bad_channels = true) ==
      extrema(r.values[2:end, :])
# planar gradiometers: the sensors of each pair are combined
m_g = import_fiff(joinpath(testfiles_path, "meg", "test_raw.fif"))
g_idx = findall(==("grad"), m_g.header.recording[:channel_type])
g_lbl = labels(m_g)[g_idx]
g_l = NA._locs_unit(m_g.locs)
g_l = g_l[[findfirst(==(l), g_l.label) for l in g_lbl], :]
g_v = m_g.data[g_idx, 1:2, 1]
g_i, g_j = findfirst(==("MEG 0112"), g_lbl), findfirst(==("MEG 0113"), g_lbl)
r = NA._topo_grad_pairs(g_l, g_v, trues(204))
@test size(r.values) == (102, 2) && DataFrames.nrow(r.locs) == 102
@test all(g -> length(g) == 2 && allequal(chop.(g_lbl[g])), r.rows)
k = findfirst(==("MEG 011x"), r.locs.label)
@test sort(r.rows[k]) == sort([g_i, g_j])
@test r.values[k, 2] ≈ sqrt((g_v[g_i, 2]^2 + g_v[g_j, 2]^2) / 2)
r = NA._topo_grad_pairs(g_l, g_v[:, 1], trues(204); method = :mean)
@test r.values isa Vector{Float64} && r.values[k] ≈ (g_v[g_i, 1] + g_v[g_j, 1]) / 2
# a single sensor is processed as the pairs; one orientation or no gradiometers: no change
k1 = setdiff(1:204, g_j)
r = NA._topo_grad_pairs(g_l[k1, :], g_v[k1, 1], trues(203))
@test r.values[findfirst(==("MEG 0112"), r.locs.label)] == abs(g_v[g_i, 1])
k1 = findall(endswith("2"), g_lbl)
r = NA._topo_grad_pairs(g_l[k1, :], g_v[k1, 1], trues(102))
@test r.values == g_v[k1, 1] && r.locs.label == g_lbl[k1]
r = NA._topo_grad_pairs(g_l, g_v, falses(204))
@test r.values == g_v && length(r.rows) == 204
# markers of the sensors: size of each
topo_m(p) = [
    x.markersize[] for
    x in first(c for c in p.content if c isa GLMakie.Axis).scene.plots if
    x isa GLMakie.Scatter
]
kw_g = (; tpos = 1, slabels = false, gui = false)
@test length(topo_m(plot(m_g, :topo; ch = "grad", kw_g...))) == 102
@test length(topo_m(plot(m_g, :topo; ch = r"^MEG.*2$", kw_g...))) == 102
@test plot(m_g, :topo; ch = "grad", data = rand(204), gmethod = :mean) isa GLMakie.Figure
@test plot(
    m_g,
    :topo;
    ch = "grad",
    tpos = [1, 2],
    ps = :s,
    nmethod = :none,
    slabels = false,
) isa
      GLMakie.Figure
f_t = joinpath(tmp_t, "grad.gif")
plot(
    m_g,
    :topo;
    ch = "grad",
    tpos = [1, 2],
    ps = :s,
    nmethod = :none,
    slabels = false,
    file_name = f_t,
)
@test length(frames(f_t)) == 2
@test NA._topo_crange(m_g, g_idx, [1, 2])[1] >= 0
# a pair is bad or significant if any of its sensors is
m_b = deepcopy(m_g)
m_b.header.recording[:bad_channel][g_idx[g_i]] = true
for e in (true, false)
    f = plot_topo(
        m_b; ch = "grad", tpos = 1, sch = "MEG 0122", exclude_bad_channels = e,
        gui = false,
    )
    # larger markers: the significant pair and the bad pair
    n = topo_m(f)
    @test length(n) == (e ? 101 : 102) + 1
    @test count(==(maximum(n)), n) == 2
end
# significant channels are found by their rows, also if a bad channel before them is not used
e_b = deepcopy(e10)
e_b.header.recording[:bad_channel][1] = true
p = plot(e_b, :topo; ch = "eeg", tpos = 1, sch = "Cz", exclude_bad_channels = true)
x = [
    c for c in first(c for c in p.content if c isa GLMakie.Axis).scene.plots if
    c isa GLMakie.Scatter && c.strokewidth[] > 0 && c.color[] == GLMakie.to_color(:gray)
]
@test length(x) == 1 && all(abs.(x[1][1][][1]) .< 0.05)
@test_throws ArgumentError plot(m_g, :topo; ch = "meg", tpos = 1)
@test_throws ArgumentError plot(m_g, :topo; ch = "grad", tpos = 1, gmethod = :max)
# ERF: maps above the plot; ICA maps
m_e = average_epochs(epoch(m_g; ep_len = 1))
@test plot(m_e; ch = "MEG 0112", tm = [100, 300], tm_topo = true, gui = false) isa
      GLMakie.Figure
r = NA._ica_maps(m_g, g_idx, g_v, :tp)
@test length(r.maps) == 2 && length(r.loc_x) == 204
@test all(x -> 0 <= x <= 1.5 * maximum(abs, g_v[:, 1]) || isnan(x), abs.(r.maps[1]))
@test p isa GLMakie.Figure

@info "Test: plot_matrix()"
channels = get_channel(e10; ch = get_channel(e10; type = datatype(e10)))
c = corm(e10; ch = "eeg").cor
p = plot_matrix(
    c[:, :, 1, 1];
    xlabels = labels(e10)[channels],
    ylabels = labels(e10)[channels],
)
@test p isa GLMakie.Figure

@info "Test: plot_xac()"
ac, lags = acov(e10; ch = "eeg")
p = plot_xac(ac[1, :, 1], lags)
@test p isa GLMakie.Figure
xc, lags = xcov(e10, e10; ch1 = "Fp1", ch2 = "Fp2")
p = plot_xac(xc[1, :, 1], lags)
@test p isa GLMakie.Figure

@info "Test: plot_acf()"
p = plot(acor(e10; ch = ["Fz", "O2"]); xlim = 0.2, markers = [:acw50, :acw0])
@test p isa GLMakie.Figure
p = plot(
    acor(e10; ch = "eeg");
    ep = 1:3,
    markers = [:acw50, :acwe, :acw0],
    mono = true,
    leg = false,
)
@test p isa GLMakie.Figure
p = plot(acor(e10; ch = "Fz"))
@test p isa GLMakie.Figure
@test_throws ArgumentError plot(acor(e10; ch = "Fz"); markers = [:tau])
@test_throws ArgumentError plot(acor(e10; ch = "Fz"); ep = 100, markers = [:acw50, :acw0])

@info "Test: plot_histogram()"
stats = rand(2, 100)
p = plot_histogram(stats[1, :], 0.8)
@test p isa GLMakie.Figure

@info "Test: plot_bar()"
p = plot_bar([1, 2, 3, 4, 5]; glabels = ["G1", "G2", "G3", "G4", "G5"])
@test p isa GLMakie.Figure

@info "Test: plot_line()"
p = plot_line([1, 2, 1, 4.1, 1.5]; glabels = ["G1", "G2", "G3", "G4", "G5"])
@test p isa GLMakie.Figure
p = plot_line(
    rand(2, 5);
    rlabels = ["pre", "post"],
    glabels = ["G1", "G2", "G3", "G4", "G5"],
)
@test p isa GLMakie.Figure

@info "Test: plot_box()"
s = rand(3, 10)
s[1, :] .*= 2
p = plot_box(s; glabels = ["G1", "G2", "G3"])
@test p isa GLMakie.Figure

@info "Test: plot_violin()"
s = rand(3, 10)
s[1, :] .*= 2
p = plot_violin(s; glabels = ["G1", "G2", "G3"])
@test p isa GLMakie.Figure

@info "Test: plot_dots()"
s = rand(2, 10)
p = plot_dots(s; glabels = ["G1", "G2"])
@test p isa GLMakie.Figure

@info "Test: plot_paired()"
s = rand(3, 10)
p = plot_paired(s; glabels = ["V1", "V2", "V3"])
@test p isa GLMakie.Figure

@info "Test: plot_polar()"
s = rand(0:0.1:10, 10, 2)
p = plot_polar(s)
@test p isa GLMakie.Figure
s = rand(10)
p = plot_polar(s)
@test p isa GLMakie.Figure
p = plot_polar(s; m = (1, 1))
@test p isa GLMakie.Figure
s = rand(0:0.1:10, 10, 2)
p = plot_polar(s; m = (1, 1))
@test p isa GLMakie.Figure

@info "Test: plot_weights()"
p = plot(e10, :locs; weights = rand(19), ch = "eeg", gui = false)
@test p isa GLMakie.Figure

@info "Test: plot(dipole)"
# moving dipole in the head frame (mm, nAm): 3 time points, GOF per position
dm = NA.DIPOLE([0.0 10 50; 0 20 50; 0 30 50], [10.0 0 0; 0 10 0; 0 0 20],
    [0.5, 0.9, 0.7], zeros(3), 80.0, :head, Dict{Symbol, Any}())
dp = NA._dipole_points(dm, 0, :head)
@test dp.pos == dm.pos && dp.q == permutedims(dm.q) && dp.gof == dm.gof
dp = NA._dipole_points(dm, 2, :head)
@test dp.pos == dm.pos[2:2, :] && dp.q == [0.0 10 0] && dp.gof == [0.9]
# fixed dipole: one position; t = 0: the moment of the largest magnitude
df = NA.DIPOLE([5.0 0 40], [1.0 0 3; 0 2 0; 0 0 0], [0.8], zeros(3), 80.0,
    :head, Dict{Symbol, Any}())
dp = NA._dipole_points(df, 0, :head)
@test dp.pos == df.pos && dp.q == [3.0 0 0] && dp.gof == [0.8]
@test NA._dipole_points(df, 2, :head).pos == df.pos
# head → other frame: transform, or landmarks of the anatomy
T_d = [1.0 0 0 1; 0 1 0 2; 0 0 1 3; 0 0 0 1]
dp = NA._dipole_points(dm, 1, :tkr; trans = T_d)
@test dp.pos == [1.0 12 53] && dp.q == [10.0 0 0]
lm_d = import_landmarks(joinpath(testfiles_path, "mesh", "fsaverage-fiducials.fif"))
dp = NA._dipole_points(dm, 1, :tkr; landmarks = lm_d)
@test dp.pos ≈ NA._apply_transform(inv(head_frame(lm_d)), dm.pos[1:1, :])
@test_throws ArgumentError NA._dipole_points(dm, 4, :head)
@test_throws ArgumentError NA._dipole_points(dm, 1, :tkr)
@test_throws ArgumentError NA._dipole_points(dm, 1, :tkr; trans = T_d, landmarks = lm_d)
# arrows: 20 mm for the largest moment
@test NA._dipole_arrows([3.0 4 0; 0 0 1], 20) ≈ [12.0 16 0; 0 0 4]
# spherical model (unit sphere) → head frame of the template, as the locations of plot_locs3d()
du = NA.DIPOLE((0, 0, 0.5), (1, 0, 0))
dh = NA._dipole_head(du)
@test dh.frame === :head && NA._locs3d_sphere(dh.pos) ≈ [0 0 0.5]
@test NA._dipole_head(dm) === dm
# ICBM152 template: MRI, cortex and scalp in the head frame of the landmarks
tpl = NA._dipole_template()
@test tpl.mri.frame === :head && tpl.brain.frame === :head && tpl.head.frame === :head
p = plot(du; gui = false)
@test p isa GLMakie.Figure
p = plot(dm; t = 0, alpha = 0.0, title = "moving", gui = false)
@test p isa GLMakie.Figure
p = plot(df; type = :slices)
@test p isa GLMakie.Figure
@test_throws ArgumentError plot(du; type = :xyz, gui = false)
@test_throws ArgumentError plot(du; t = 2, gui = false)
d_tkr = NA.DIPOLE([0.0 0 50], [1.0; 0; 0;;], [0.9], zeros(3), 80.0, :tkr,
    Dict{Symbol, Any}())
@test_throws ArgumentError plot(d_tkr; gui = false)

@info "Test: plot(stc, srf)"
src_p = import_src(joinpath(testfiles_path, "mesh", "mne-test-surf-src.fif"))
stc_p = import_stc(
    joinpath(testfiles_path, "mesh", "mne-test-lh.stc"),
    src_p;
    measure = :current,
    units = "A·m",
)
srf_p = [
    NA.SURFACE(src_p.pos[src_p.space .== h, :], src_p.triangles[h]; frame = src_p.frame) for h = 1:2
]
@test plot(stc_p, srf_p; t = 2, gui = false) isa GLMakie.Figure
srf_ph = deepcopy(srf_p[1]);
srf_ph.header[:hemisphere] = "lh"
@test plot(
    stc_p,
    srf_ph;
    smooth = :nearest,
    cmap = :viridis,
    clim = (-1e-9, 1e-9),
    gui = false,
) isa GLMakie.Figure
stc_pv = NA.SOURCEESTIMATE(repeat(stc_p.data; inner = (1, 3, 1)), stc_p.src, stc_p.time)
@test plot(stc_pv, srf_p; component = 0, gui = false) isa GLMakie.Figure
@test plot(stc_pv, srf_p; component = 2, gui = false) isa GLMakie.Figure
@test NA._stc_label(stc_p) == "current [A·m]"
@test NA._stc_label(stc_p; units = false) == "current"
@test_throws ArgumentError plot(stc_p, srf_p; component = 2, gui = false)
@test_throws ArgumentError plot(stc_pv, srf_p; component = 4, gui = false)
# over time: time course of the peak source, animation
p = plot(stc_p, srf_p; t = 3, gui = false)
@test length(p.content) == 3 && p.content[3] isa GLMakie.Axis &&
      p.content[1].title[] == "current at $(round(1000 * stc_p.time[3]; digits = 1)) ms"
@test length(plot(stc_p, srf_p; timecourse = false, gui = false).content) == 2
tmp_p = mktempdir()
plot(stc_p, srf_p; t = 1:2, file_name = joinpath(tmp_p, "stc.gif"), fps = 5)
@test isfile(joinpath(tmp_p, "stc.gif"))
@test_throws ArgumentError plot(stc_p, srf_p; file_name = joinpath(tmp_p, "stc.png"))
@test_throws ArgumentError plot(stc_p, srf_p; t = [1, 1000], gui = false)
@test_throws ArgumentError plot(stc_p, srf_p; fps = 0, gui = false)

@info "Test: plot(mri)"
# qform with rotation and qfac = -1, 3 volumes
mri = import_nifti(joinpath(testfiles_path, "mri", "mri-test-nifti-qform.nii.gz"))
v, a = NA._mri_ras(mri, 2)
@test all(>(0), [a[d, d] for d = 1:3]) && sort(collect(size(v))) == [4, 5, 6]
# every voxel keeps its coordinates and value
@test all(CartesianIndices(v)) do I
    ijk = round.(Int, (inv(mri.affine) * a * [[Tuple(I)...] .- 1; 1])[1:3]) .+ 1
    return v[I] == mri.data[ijk..., 2]
end
p = plot(mri; volume = 2, cb = true, title = "qform")
@test p isa GLMakie.Figure
p = plot(mri; pos = [1000, 0, 0], crosshair = false, clim = (0, 100))
@test p isa GLMakie.Figure
@test_throws ArgumentError plot(mri; volume = 4)
@test_throws ArgumentError plot(mri; pos = [0, 0])
@test_throws ArgumentError plot(mri; clim = (1, 0))
# dipole: slices through its position (frame of the volume: transform)
mri_d = NA.MRI(rand(20, 20, 20); affine = [2.0 0 0 -20; 0 2 0 -20; 0 0 2 -20; 0 0 0 1],
    frame = :tkr)
p = plot(mri_d; dipole = dm, t = 0, trans = T_d)
@test p isa GLMakie.Figure
@test plot(mri_d; dipole = df, trans = T_d, pos = [0, 0, 0]) isa GLMakie.Figure
@test_throws ArgumentError plot(mri_d; dipole = dm)
@test_throws ArgumentError plot(mri_d; type = :x)
# readout of the position and the intensity
p = plot(mri_d)
@test all(NA._axes(p)) do ax
    return occursin(r"^.+ mm\n.+ mm\n.*\d", hover_at(p, 0, 0; ax = ax))
end
@test no_hover(plot(mri_d; gui = false))

@info "Test: plot(srf)"
# inner skull mask (binary) → closed surface
srf = scalp_surface(import_nifti(joinpath(testfiles_path, "mri", "mri-test-nifti.nii")))
c = sum(srf.vertices; dims = 1) ./ size(srf.vertices, 1)
srf.values[:dist] = sqrt.(sum((srf.vertices .- c) .^ 2; dims = 2))
srf.values[:vec] = srf.vertices .- c
@test plot(srf; gui = false) isa GLMakie.Figure
@test plot(srf; values = :dist, axes = true, title = "x", gui = false) isa
      GLMakie.Figure
@test plot(srf; values = :vec, gui = false) isa GLMakie.Figure
p = plot(
    srf;
    values = :vec,
    component = 3,
    clim = (-50, 50),
    alpha = 0.5,
    gui = false,
)
@test p isa GLMakie.Figure
@test_throws ArgumentError plot(srf; values = :nope, gui = false)
@test_throws ArgumentError plot(srf; values = :vec, component = 4, gui = false)
@test_throws ArgumentError plot(srf; alpha = 2.0, gui = false)
# NaN values (nan_color) and weights blended with nan_color
srf.values[:nan] = copy(srf.values[:dist])
srf.values[:nan][1:10] .= NaN
@test plot(srf; values = :nan, nan_color = :black, gui = false) isa GLMakie.Figure
w_s = rand(size(srf.vertices, 1))
@test plot(srf; values = :nan, weights = w_s, gui = false) isa GLMakie.Figure
@test_throws ArgumentError plot(srf; weights = w_s, gui = false)
@test_throws ArgumentError plot(
    srf;
    values = :dist,
    weights = w_s[1:5],
    gui = false,
)
@test_throws ArgumentError plot(
    srf;
    values = :dist,
    weights = w_s .+ 1,
    gui = false,
)
# merged surfaces with atlas labels: regions of both surfaces in their colors
srf_a = import_surf(
    joinpath(testfiles_path, "mesh", "fsaverage3", "surf", "lh.white");
    tkr = true,
)
surface_annot!(
    srf_a,
    joinpath(testfiles_path, "mesh", "fsaverage3", "label", "lh.aparc.annot"),
)
p = plot(merge_surfaces(srf_a, srf_a); values = :aparc, gui = false)
msh_c = first(pl for pl in p.content[1].scene.plots if pl isa GLMakie.Mesh).color[]
@test length(msh_c) == 1284 && msh_c[1] == msh_c[643] && eltype(msh_c) <: GLMakie.RGBAf
srf.values[:allnan] = fill(NaN, size(srf.vertices, 1), 1)
@test_throws ArgumentError plot(srf; values = :allnan, gui = false)
# dipole: with the surface (frame of the surface: transform, or the same frame)
srf_d = NA.SURFACE(srf.vertices, srf.faces; frame = :head)
@test plot(srf_d; dipole = dm, t = 0, alpha = 0.4, gui = false) isa GLMakie.Figure
srf_d.frame = :tkr
@test plot(srf_d; dipole = df, trans = T_d, gui = false) isa GLMakie.Figure
@test_throws ArgumentError plot(srf_d; dipole = df, gui = false)

@info "Test: plot(bem), plot(src), plot(cov)"
let fl = joinpath(testfiles_path, "mesh", "sample-320-320-320-bem-sol.fif")
    leg_txt(fig) = [
        x.label[] for l in fig.content if l isa GLMakie.Legend for
        x in l.entrygroups[][1][2]
    ]
    bem = import_bem(fl)
    p = plot(bem; title = "x", axes = true, gui = false)
    @test p isa GLMakie.Figure
    @test leg_txt(p) ==
          ["inner skull (0.3 S/m)", "outer skull (0.006 S/m)", "scalp (0.3 S/m)"]
    p = plot(bem; surfaces = [3, 1], alpha = 1, gui = false)
    @test leg_txt(p) == ["inner skull (0.3 S/m)", "scalp (0.3 S/m)"]
    @test isempty(leg_txt(plot(bem; leg = false, gui = false)))
    @test_throws ArgumentError plot(bem; surfaces = [4], gui = false)
    @test_throws ArgumentError plot(bem; surfaces = Int64[], gui = false)
    @test_throws ArgumentError plot(bem; alpha = 2, gui = false)
    # source space
    n = [count(==(i), src_p.space) for i in eachindex(src_p.spaces)]
    p = plot(src_p; gui = false)
    @test leg_txt(p) == ["$l ($k sources)" for (l, k) in zip(src_p.spaces, n)]
    @test plot(src_p; normals = true, alpha = 0, leg = false, gui = false) isa
          GLMakie.Figure
    @test_throws ArgumentError plot(src_p; markersize = 0, gui = false)
    @test_throws ArgumentError plot(src_p; alpha = -1, gui = false)
    # noise covariance
    c = noise_cov(e10; ch = "eeg")
    hm(fig) = only(
        filter(x -> x isa GLMakie.Heatmap, NA._main_axis(fig).scene.plots),
    )
    p = plot(c; gui = false)
    @test hm(p)[3][] ≈ c.cov' && all(hm(p).colorrange[] .≈ maximum(abs, c.cov) .* (-1, 1))
    @test no_hover(p)
    p = plot(c; type = :cor, ch = c.labels[3:-1:1], title = "x")
    r = hm(p)[3][]
    @test size(r) == (3, 3) && all(i -> r[i, i] ≈ 1, 1:3) &&
          all(hm(p).colorrange[] .== (-1, 1))
    @test NA._main_axis(p).title[] == "x"
    @test occursin(c.labels[2], hover_at(p, 2, 1)) &&
          occursin(c.labels[3], hover_at(p, 2, 1))
    @test_throws ArgumentError plot(c; type = :x)
    @test_throws ArgumentError plot(c; ch = String[])
    @test_throws "Channels not in the covariance" plot(c; ch = ["X1"])
end

@info "Test: plot(mri; type = :volume)"
# oblique 4D volume; synthetic segmentation (two labelled boxes) and mask on one grid
mri = import_nifti(joinpath(testfiles_path, "mri", "mri-test-nifti-qform.nii.gz"))
aff = [1.0 0 0 -10; 0 1 0 -10; 0 0 1 -10; 0 0 0 1]
lab = zeros(Float32, 20, 20, 20, 1)
lab[3:8, 3:8, 3:8, 1] .= 17
lab[12:18, 10:15, 5:9, 1] .= 53
seg = NA.MRI(lab, aff, :ras, Dict{Symbol, Any}(), String[])
t1 = NA.MRI(lab .+ 10, aff, :ras, Dict{Symbol, Any}(), String[])
@test plot(mri; type = :volume, volume = 2, cb = true, title = "slices", gui = false) isa
      GLMakie.Figure
@test plot(mri; type = :volume, mode = :mip, axes = false, gui = false) isa GLMakie.Figure
@test plot(
    mri;
    type = :volume,
    mode = :volume,
    clim = (0, 100),
    alpha = 0.5,
    gui = false,
) isa
      GLMakie.Figure
@test plot(t1; type = :volume, mask = seg, gui = false) isa GLMakie.Figure
@test plot(t1; type = :volume, mode = :volume, mask = lab[:, :, :, 1] .> 0, gui = false) isa
      GLMakie.Figure
@test plot(seg; type = :volume, labels = true, gui = false) isa GLMakie.Figure
p = plot(
    seg; type = :volume,
    mode = :volume,
    labels = true,
    lut = Dict(17 => :gold),
    select = [17],
    gui = false,
)
@test p isa GLMakie.Figure
@test_throws ArgumentError plot(mri; type = :volume, mode = :surface, gui = false)
@test_throws ArgumentError plot(mri; type = :volume, volume = 4, gui = false)
@test_throws ArgumentError plot(mri; type = :volume, pos = [0, 0], gui = false)
@test_throws ArgumentError plot(mri; type = :volume, alpha = 2.0, gui = false)
@test_throws ArgumentError plot(
    seg;
    type = :volume,
    mode = :mip,
    labels = true,
    gui = false,
)
@test_throws ArgumentError plot(seg; type = :volume, select = [17], gui = false)
@test_throws ArgumentError plot(
    seg;
    type = :volume,
    labels = true,
    select = [99],
    gui = false,
)
t1h = NA.MRI(lab .+ 0.5f0, aff, :ras, Dict{Symbol, Any}(), String[])
@test_throws ArgumentError plot(t1h; type = :volume, labels = true, gui = false)
@test_throws ArgumentError plot(t1; type = :volume, mask = mri, gui = false)
@test_throws ArgumentError plot(t1; type = :volume, mask = falses(20, 20, 20), gui = false)

@info "Test: plot_eros()"
eros_data = eros(e10; ch = "Fp1")
s, f, t = eros_data.s, eros_data.f, eros_data.t
p = plot_eros(s, f, t; tm = 1000)
@test p isa GLMakie.Figure
ax_e = p.content[1]
@test ax_e.xlabel[] == "Time [ms]"
# the time marker is drawn at its exact time (the time axis is in milliseconds)
vl_e = only(filter(x -> x isa VLines, ax_e.scene.plots))
@test only(vl_e[1][]) == 1000.0
# the spectrogram is drawn on the millisecond axis
hm_e = only(filter(x -> x isa Heatmap, ax_e.scene.plots))
# (heatmap cell edges: half a time step beyond the first and the last time point)
dt_e = 1000 * (t[2] - t[1])
@test all(extrema(hm_e[1][]) .≈ (1000 * t[1] - dt_e / 2, 1000 * t[end] + dt_e / 2))
# the color range ignores values outside flim (e.g. -300 dB above a low-pass cutoff)
sp_c = randn(41, 21, 1)
sp_c[31:end, :, 1] .= -300
p = plot_eros(sp_c, collect(0.0:40.0), collect(0.0:0.1:2.0); flim = (0, 20))
hm_c = only(filter(x -> x isa Heatmap, p.content[1].scene.plots))
@test hm_c.colorrange[][1] > -10
e10_erp = average_epochs(e10)
s, f, t = eros(e10_erp; ch = "Fp1")
p = plot_eros(s, f, t)
@test p isa GLMakie.Figure

@info "Test: plot_erds(), plot_erds_topo()"
# 10 Hz power drops after the event in Fp1
ed = epoch_ts(e10; ts = -5.0)
rng_ed = NA.Random.Xoshiro(1)
for ep = 1:nepochs(ed), c = 1:nchannels(ed)
    amp_ed =
        c == 1 ? [0 <= x < 3 ? 2.0 : 10.0 for x in ed.epoch_time] :
        fill(10.0, epoch_len(ed))
    ed.data[c, :, ep] = amp_ed .* sin.(2π * 10 .* ed.epoch_time .+ 2π * rand(rng_ed))
end
p = plot(
    erds(ed; ch = "Fp1", flim = (8, 12), bl = (-4, -1), nboot = 100, correction = :none),
)
@test p isa GLMakie.Figure
# the time course and its significant segments
ax_ed = only(c for c in p.content if c isa GLMakie.Axis)
@test count(x -> x isa GLMakie.Lines, ax_ed.scene.plots) == 2
p = plot(
    erds(ed; ch = ["Fp1", "Fp2", "Cz"], flim = (8, 12), bl = (-4, -1), tlim = (-4, 4));
    avg = true,
)
@test p isa GLMakie.Figure
@test plot(
    erds_tf(ed; ch = "Fp1", bl = (-4, -1), flim = (2, 30), nboot = 20, correction = :none);
    frq = :log,
) isa GLMakie.Figure
@test plot(
    erds(ed; ch = "eeg", flim = (8, 12), bl = (-4, -1));
    type = :topo,
    lim = (-1, 4),
    width = 1,
) isa GLMakie.Figure
@test plot(
    erds(ed; ch = "eeg", flim = (8, 12), bl = (-4, -1), nboot = 20, correction = :none);
    type = :topo,
    windows = [(0, 1), (3, 4)],
) isa GLMakie.Figure
@test_throws ArgumentError plot(erds_tf(ed; ch = ["Fp1", "Fp2"], bl = (-4, -1)))
@test_throws ArgumentError plot(
    erds(ed; ch = ["Fp1", "Fp2"], flim = (8, 12), bl = (-4, -1));
    type = :topo,
)
@test_throws ArgumentError plot(
    erds(ed; ch = "Fp1", flim = (8, 12), bl = (-4, -1));
    type = :x,
)
# values
r = erds(ed; ch = ["Fp1", "Fp2"], flim = (8, 12), bl = (-4, -1))
@test plot_erds(r.t, r.erds[1, :]; mask = r.erds[1, :] .< -50, bl = (-4, -1)) isa
      GLMakie.Figure
@test plot_erds(r.t, r.erds; mask = r.erds .< -50, clabels = ["a", "b"]) isa GLMakie.Figure
@test_throws ArgumentError plot_erds(r.t[1:10], r.erds)
@test_throws ArgumentError plot_erds(r.t, r.erds; mask = trues(1, 3))
@test_throws ArgumentError plot_erds(r.t, r.erds; bl = (1, 0))
tf = erds_tf(ed; ch = "Fp1", bl = (-4, -1), flim = (2, 30))
p = plot_erds(tf.f, tf.t, tf.erds[:, :, 1]; mask = tf.erds[:, :, 1] .< -50, bl = (-4, -1))
ax_ed = only(c for c in p.content if c isa GLMakie.Axis)
hm = only(filter(x -> x isa Heatmap, ax_ed.scene.plots))
# symmetric color range: 0 % in the middle
@test hm.colorrange[][1] ≈ -hm.colorrange[][2]
@test any(x -> x isa LineSegments, ax_ed.scene.plots)
@test plot_erds(tf.f, tf.t, tf.erds[:, :, 1]; crange = (-50, 50), frq = :log,
    flim = (4, 30)) isa GLMakie.Figure
@test_throws ArgumentError plot_erds(tf.f, tf.t, tf.erds[1:3, :, 1])
@test_throws ArgumentError plot_erds(tf.f, tf.t, tf.erds[:, :, 1]; crange = (1, 0))
r = erds(ed; ch = "eeg", flim = (8, 12), bl = (-4, -1))
locs_ed = NA._plot_obj_locs(ed, get_channel(ed; ch = "eeg"))
@test plot_erds_topo(locs_ed, r.t, r.erds; mask = r.erds .< -50, lim = (0, 3)) isa
      GLMakie.Figure
@test_throws ArgumentError plot_erds_topo(locs_ed[1:3, :], r.t, r.erds)
@test_throws ArgumentError plot_erds_topo(locs_ed, r.t, r.erds; windows = [(1, 0)])
@test_throws ArgumentError plot_erds_topo(locs_ed, r.t, r.erds; windows = [(0, 1)],
    width = 1)

@info "Test: plot_erop()"
sp, sf = erop(e10; ch = "Fp1")
p = plot_erop(sp, sf)
@test p isa GLMakie.Figure
e10_erp = average_epochs(e10)
sp, sf = erop(e10_erp; ch = "Fp1")
p = plot_erop(sp, sf)
@test p isa GLMakie.Figure

@info "Test: plot(obj1, obj2)"
p = NA.plot(eeg, eeg; ch = "all", gui = false)
@test p isa GLMakie.Figure
# traces of the first axis: channels in rows, obj1 and obj2 in turn
cmp_lines(f) = [
    last.(l[1][]) for
    l in Base.filter(x -> x isa GLMakie.Lines, GLMakie.contents(f[1, 1])[1].scene.plots)
]
cmp_half(obj) = (o = deepcopy(obj); o.data .*= 0.5; o)
# both signals have the scale of the first one: half of the amplitude is drawn as half
function cmp_is_half(f, ch_n, n)
    l = cmp_lines(f)
    return length(l) == 2 * ch_n && all(length.(l) .== n) &&
           all(k -> isapprox(l[2k] .- k, (l[2k - 1] .- k) ./ 2; atol = 1e-4), 1:ch_n)
end
chs_cmp = ["Fp1", "Fp2", "Cz"]
@test cmp_is_half(
    NA.plot(eeg, cmp_half(eeg); ch = chs_cmp, gui = false), 3, signal_len(eeg),
)
# resampled
@test cmp_is_half(
    NA.plot(eeg, cmp_half(eeg); ch = chs_cmp, res = 4, gui = false),
    3,
    length(1:4:signal_len(eeg)),
)
# epoched signals
e10_h = cmp_half(e10)
@test cmp_is_half(NA.plot(e10, e10_h; ch = chs_cmp, gui = false), 3, signal_len(e10))
p = NA.plot(e10, e10_h; ch = chs_cmp, res = 7, ep = 3, n_epochs = 2, gui = false)
@test cmp_is_half(p, 3, nepochs(e10) * length(1:7:epoch_len(e10)))
@test view_x0(p) ≈ 2 * epoch_duration(e10)
@test GLMakie.contents(p[1, 1])[1].targetlimits[].widths[1] ≈ 2 * epoch_duration(e10)
p = NA.plot(e10, e10_h; ch = "Fp1", ep = nepochs(e10), n_epochs = 100, gui = false)
@test view_x0(p) == 0
# the same rows and scale as in the plot of a single object
@test cmp_lines(NA.plot(e10, e10_h; ch = chs_cmp, gui = false))[1:2:end] ≈
      cmp_lines(NA.plot(e10; ch = chs_cmp, gui = false))
# other channel types: NIRS with auxiliary channels (scaled separately), MEP, ERP
nirs_cmp = import_nirs(joinpath(testfiles_path, "nirs", "fnirs-test-nirs.nirs"))
@test "nirs_aux" in nirs_cmp.header.recording[:channel_type]
n_cmp = nchannels(nirs_cmp)
@test cmp_is_half(
    NA.plot(nirs_cmp, cmp_half(nirs_cmp); gui = false), n_cmp, signal_len(nirs_cmp),
)
nirs_ep = epoch(nirs_cmp; ep_len = 20)
@test cmp_is_half(
    NA.plot(nirs_ep, cmp_half(nirs_ep); gui = false), n_cmp, signal_len(nirs_ep),
)
mep_cmp = import_duomag(joinpath(testfiles_path, "mep", "mep-duomag.m"))
@test cmp_is_half(
    NA.plot(mep_cmp, cmp_half(mep_cmp); gui = false),
    nchannels(mep_cmp),
    signal_len(mep_cmp),
)
erp_cmp = average_epochs(e10)
# averaged NIRS response; channels of several types: as other signals
nirs_cmp_avg = average_epochs(epoch(od2conc(intensity2od(nirs_cmp)); ep_len = 10))
@test plot(nirs_cmp_avg; ch = "nirs_hbo", gui = false) isa GLMakie.Figure
@test plot(nirs_cmp_avg; ch = "all", gui = false) isa GLMakie.Figure
@test plot(nirs_cmp_avg; ch = "nirs_hbo", type = :gfp, gui = false) isa GLMakie.Figure
# (source-detector pairs have no locations)
@test_throws "does not have a location" plot(
    nirs_cmp_avg; ch = "nirs_hbo", type = :topo, gui = false,
)
@test NA.plot(erp_cmp, cmp_half(erp_cmp); gui = false) isa GLMakie.Figure
# objects that cannot be compared
@test_throws ArgumentError NA.plot(eeg, e10; gui = false)
@test_throws ArgumentError NA.plot(e10, keep_epoch(e10; ep = 1:9); gui = false)
@test_throws ArgumentError NA.plot(e10, e10; ep = 11, gui = false)
@test_throws ArgumentError NA.plot(e10, e10; n_epochs = 0, gui = false)
@test_throws ArgumentError NA._plot_cont(e10, e10; gui = false)
@test_throws ArgumentError NA._plot_ep(eeg, eeg; gui = false)
e10_t0 = deepcopy(e10)
e10_t0.epoch_time .-= 1
@test_throws ArgumentError NA.plot(e10, e10_t0; gui = false)

@info "Test: plot_icatopo()"
eeg_new = keep_epoch(e10; ep = 1)
ica_data = ica_decompose(eeg_new; ch = "eeg", iter = 10)
p = plot_icatopo(
    eeg_new;
    ch = "eeg",
    ic = ica_data.ic,
    ic_mw = ica_data.ic_mw,
    ic_idx = 2:3,
    tpos = 8.01,
)
@test p isa GLMakie.Figure

@info "Test: plot_ica()"
# the window is built without displaying it; widgets are driven programmatically
pv = NA._plot_ica_build(
    eeg_new;
    ch = "eeg",
    ic = ica_data.ic,
    ic_mw = ica_data.ic_mw,
    ic_var = ica_data.ic_var,
    wlen = 2,
)
c = pv.ctl
ic_n = size(ica_data.ic, 1)
@test pv.cur_ic[] == 1
c[:ic_next].clicks[] += 1
@test pv.cur_ic[] == 2
c[:ic_prev].clicks[] += 1
c[:ic_prev].clicks[] += 1
@test pv.cur_ic[] == ic_n
# no marked components: the cleaned signal is the original one
@test c[:clean][] == c[:orig][]
c[:mark].clicks[] += 1
@test findall(pv.marked[]) == [ic_n]
# the preview matches ica_remove()
chn = get_channel(eeg_new; ch = "eeg")
ref = ica_remove(
    eeg_new;
    ch = "eeg",
    ic = ica_data.ic,
    ic_mw = ica_data.ic_mw,
    ic_idx = ic_n,
)
n = length(c[:clean][])
@test Float32.(ref.data[chn[1], 1:n, 1]) ≈ last.(c[:clean][]) rtol = 1e-4
c[:ch_next].clicks[] += 1
@test pv.cur_ch[] == 2 && c[:menu_ch].i_selected[] == 2
c[:menu_ch].i_selected[] = 3
@test pv.cur_ch[] == 3
t1 = first(c[:orig][])[1]
c[:fwd].clicks[] += 1
@test first(c[:orig][])[1] ≈ t1 + 2 atol = 0.05
c[:end].clicks[] += 1
@test last(c[:orig][])[1] ≈ eeg_new.time_pts[end] atol = 0.1
c[:start].clicks[] += 1
@test first(c[:orig][])[1] ≈ eeg_new.time_pts[1]
c[:clear].clicks[] += 1
@test !any(pv.marked[])
c[:apply].clicks[] += 1
@test pv.applied[]
p = plot_ica(eeg_new; ch = "eeg", ic = ica_data.ic, ic_mw = ica_data.ic_mw, gui = false)
@test p isa GLMakie.Figure
@test_throws ArgumentError plot_ica(
    e10;
    ch = "eeg",
    ic = ica_data.ic,
    ic_mw = ica_data.ic_mw,
    gui = false,
)

@info "Test: plot_ica(obj) / plot_icatopo(obj) without ic and ic_mw"
# the decomposition is calculated (ica_decompose(), deterministic for a given rng)
r_ica = NA._plot_obj_ica(eeg_new, "eeg", nothing, nothing, nothing; iter = 10)
@test r_ica[4] && r_ica[1] == ica_data.ic && r_ica[2] == ica_data.ic_mw &&
      r_ica[3] == ica_data.ic_var
r_ica = NA._plot_obj_ica(eeg_new, "eeg", ica_data.ic, ica_data.ic_mw, nothing)
@test !r_ica[4] && r_ica[1] === ica_data.ic
@test plot_ica(eeg_new; ch = "eeg", iter = 10, gui = false) isa GLMakie.Figure
@test plot_icatopo(eeg_new; ch = "eeg", iter = 10, ic_idx = 2, tpos = 8.01) isa
      GLMakie.Figure
@test_throws ArgumentError plot_ica(eeg_new; ch = "eeg", ic = ica_data.ic, gui = false)
@test_throws ArgumentError plot_ica(eeg_new; ch = "eeg", ic = ica_data.ic,
    ic_mw = ica_data.ic_mw,
    iter = 10, gui = false)
@test_throws ArgumentError plot_icatopo(
    eeg_new;
    ch = "eeg",
    ic_mw = ica_data.ic_mw,
    tpos = 8.01,
)

@info "Test: plot_ica() / plot_icatopo() of epoched objects"
e_icp = epoch(eeg_new; ep_len = 2)
d_icp = ica_decompose(e_icp; ch = "eeg", n = 5, iter = 10)
v_icp = NA._plot_ica_build(
    e_icp; ch = "eeg", ic = d_icp.ic, ic_mw = d_icp.ic_mw, ic_var = d_icp.ic_var,
    wlen = 5,
)
c_icp = get_channel(e_icp; ch = "eeg")
s_icp = reshape(e_icp.data[c_icp[1], :, :], :)
@test last.(v_icp.ctl[:orig][]) ≈ Float32.(s_icp[1:(5 * sr(e_icp))])
# the preview crosses the epoch boundaries and matches ica_remove()
v_icp.marked[] = [true, false, true, false, false]
r_icp = ica_remove(e_icp; ch = "eeg", ic = d_icp.ic, ic_mw = d_icp.ic_mw, ic_idx = [1, 3])
@test last.(v_icp.ctl[:clean][]) ≈
      Float32.(reshape(r_icp.data[c_icp[1], :, :], :)[1:(5 * sr(e_icp))]) rtol = 1e-4
# the power spectrum: average over the epochs
p_icp = NA._psd(permutedims(d_icp.ic[1, :, :]); fs = sr(e_icp))
@test last.(v_icp.ctl[:psd][]) ≈
      Float32.(10 .* log10.(vec(NA.Statistics.mean(p_icp.p; dims = 1))[p_icp.f .<= 80]))
# epochs shorter than 1 s
@test plot_ica(epoch(eeg_new; ep_len = 0.5); ch = "eeg", n = 5, iter = 10, gui = false) isa
      GLMakie.Figure
@test plot_icatopo(
    e_icp;
    ch = "eeg",
    ic = d_icp.ic,
    ic_mw = d_icp.ic_mw,
    ic_idx = 2,
    tpos = 8.01,
) isa GLMakie.Figure
@test_throws ArgumentError plot_ica(
    e_icp;
    ch = "eeg",
    ic = reshape(d_icp.ic, 5, :),
    ic_mw = d_icp.ic_mw,
    gui = false,
)

@info "Test: plot_pca(obj) / plot_scree(obj)"
pca_axes(f) = [c for c in f.content if c isa GLMakie.Axis]
pca_r = pca_decompose(e10; ch = "eeg", n = length(get_channel(e10; type = "eeg")))
pca_v =
    100 .* NA.MultivariateStats.principalvars(pca_r.pc_model) ./
    NA.MultivariateStats.var(pca_r.pc_model)
p = plot_scree(e10; ch = "eeg")
bars = [only(b[1][])[2] for b in pca_axes(p)[1].scene.plots if b isa GLMakie.BarPlot]
@test bars ≈ pca_v
# no Kaiser line (eigenvalue 1 is meaningful only for standardized variables)
@test !any(x -> x isa GLMakie.HLines, pca_axes(p)[2].scene.plots)
p = plot_pca(e10; ch = "eeg", ep = 2)
sc = only(x for x in pca_axes(p)[1].scene.plots if x isa GLMakie.Scatter)
@test first.(sc[1][]) ≈ pca_r.pc[1, :, 2] && last.(sc[1][]) ≈ pca_r.pc[2, :, 2]
@test occursin("[epoch: 2]", pca_axes(p)[1].title[])
p = plot_pca(eeg; ch = ["Fp1", "Fp2", "F3"], seg = (0, 5))
@test length(only(x for x in pca_axes(p)[1].scene.plots if x isa GLMakie.Scatter)[1][]) ==
      vsearch(5, eeg.time_pts)
@test_throws ArgumentError plot_pca(e10; ch = "Fp1", ep = 1)
@test_throws ArgumentError plot_pca(e10; ch = "eeg", n = 1, ep = 1)
@test_throws ArgumentError plot_scree(e10; ch = "Fp1")

@info "Test: add_inset()"
p = NA.plot(e10; ep = 1, gui = false)
pl = plot(eeg, :locs; ch = "eeg", sch = "eeg", ps = :s, gui = false)
pp = add_inset(p, pl)
@test pp isa GLMakie.Figure

@info "Test: plot2canvas()"
@test plot2canvas(p) isa Cairo.CairoSurfaceBase{UInt32}

@info "Test: resize_canvas()"
c = plot2canvas(p)
@test resize_canvas(c, r = 2) isa Cairo.CairoSurfaceBase{UInt32}

@info "Test: add_topmargin_canvas()"
c = plot2canvas(p)
@test add_topmargin_canvas(c, c) isa Cairo.CairoSurfaceBase{UInt32}

@info "Test: add_to_canvas()"
c = plot2canvas(p)
@test add_to_canvas(c, c, x = 0, y = 0) isa Cairo.CairoSurfaceBase{UInt32}

@info "Test: plot(): MEP, single epochs"
mep = import_duomag(joinpath(testfiles_path, "mep", "mep-duomag.m"))
mep_avg = average_epochs(mep)
p = plot(mep_avg; ch = "MEP", gui = false)
@test startswith(NA._main_axis(p).title[], "MEP amplitude")
# the pulses and their average
lines_of(p) = filter(x -> x isa Lines, NA._main_axis(p).scene.plots)
p = plot(mep_avg; ch = "MEP", epochs = true, gui = false)
@test length(lines_of(p)) == 20
@test last.(lines_of(p)[1][1][]) ≈ mep.data[1, :, 1]
@test last.(lines_of(p)[end][1][]) ≈ mep_avg.data[1, :, 1]
# baseline subtracted from the average only: the average is epoch 1
erp_bl = average_epochs(e10; bl = (0, 1))
p = plot(erp_bl; ch = "Fp1", epochs = true, gui = false)
@test last.(lines_of(p)[end][1][]) ≈ erp_bl.data[1, :, 1]
@test startswith(NA._main_axis(p).title[], "ERP amplitude")
@test plot(mep_avg; ch = "MEP", ci95 = true, gui = false) isa GLMakie.Figure
@test plot(mep_avg; ch = "MEP", type = :stack, gui = false) isa GLMakie.Figure
@test_throws ArgumentError plot(erp_bl; ch = ["Fp1", "Fp2"], epochs = true)
@test_throws ArgumentError plot(erp_bl; ch = "Fp1", epochs = true, ci95 = true)
@test_throws ArgumentError plot(keep_epoch(erp_bl; ep = 1); ch = "Fp1", epochs = true)
# peaks: by default only of MEP
n_peaks(fig) = count(x -> x isa GLMakie.Scatter, NA._main_axis(fig).scene.plots)
@test n_peaks(plot(mep_avg; ch = "MEP", gui = false)) == 2
@test n_peaks(plot(mep_avg; ch = "MEP", peaks = false, gui = false)) == 0
@test n_peaks(plot(erp_bl; ch = "Fp1", gui = false)) == 0
@test n_peaks(plot(erp_bl; ch = "Fp1", peaks = true, gui = false)) == 2
@test n_peaks(plot(erp_bl; ch = ["Fp1", "Fp2"], gui = false)) == 0
@test n_peaks(plot(erp_bl; ch = ["Fp1", "Fp2"], peaks = true, gui = false)) == 2
# single pulses, not averaged
@test NA.plot(mep; ep = 2, n_epochs = 1, gui = false) isa GLMakie.Figure
@test plot(mep; ch = "MEP", gui = false) isa GLMakie.Figure

@info "Test: plot_markers()"
mrk = DataFrame(
    :type => ["stim", "stim", "stim", "response", "annotation"],
    :start => [1.0, 3.0, 5.0, 5.5, 6.0],
    :length => [0.0, 0.5, 0.0, 0.0, 3.0],
    :value => ["10", "2", "10", "key", "eyes open"],
    :channel => [String[] for _ = 1:5],
    :trial_type => ["a", "b", missing, "a", "a"],
)
p = plot_markers(mrk)
@test p isa GLMakie.Figure
# rows: codes in the numerical order, then texts
@test NA._main_axis(p).yticks[][2] ==
      ["2 (n = 1)", "10 (n = 2)", "eyes open (n = 1)", "key (n = 1)"]
@test all(NA._main_axis(p).limits[][1] .≈ (-0.09, 9.09))
@test count(x -> x isa GLMakie.Legend, p.content) == 1
# bars: only the markers with a duration (stim, annotation)
@test count(x -> x isa GLMakie.Poly, NA._main_axis(p).scene.plots) == 2
p = plot_markers(mrk; by = "type", mono = true)
@test NA._main_axis(p).yticks[][2] ==
      ["annotation (n = 1)", "response (n = 1)", "stim (n = 3)"]
@test !any(x -> x isa GLMakie.Legend, p.content)
p = plot_markers(mrk; by = "trial_type", type = "stim")
@test NA._main_axis(p).yticks[][2] == ["(missing) (n = 1)", "a (n = 1)", "b (n = 1)"]
# markers at least partially within the time limits
p = plot_markers(mrk; tlim = (3.2, 7), title = "t")
@test NA._main_axis(p).yticks[][2] ==
      ["2 (n = 1)", "10 (n = 1)", "eyes open (n = 1)", "key (n = 1)"]
@test_throws ArgumentError plot_markers(mrk; by = "start")
@test_throws ArgumentError plot_markers(mrk; by = "x")
@test_throws ArgumentError plot_markers(mrk; value = "x")
@test_throws ArgumentError plot_markers(mrk; tlim = (2, 1))
@test sort(["s111", "b", "s70", "10", "9"]; by = NA._marker_row_key) ==
      ["9", "10", "b", "s70", "s111"]
# many values: only the most frequent ones
mrk_n = DataFrame(
    :type => fill("stim", 60),
    :start => 1.0:60.0,
    :length => zeros(60),
    :value => string.([1:50; fill(50, 10)]),
    :channel => [String[] for _ = 1:60],
)
p = plot_markers(mrk_n)
@test length(NA._main_axis(p).yticks[][2]) == NA._EVENT_ROWS_MAX
@test NA._main_axis(p).yticks[][2][end] == "50 (n = 11)"
# object: the time range of the signal
mrk_o = deepcopy(eeg)
mrk_o.markers = mrk[1:0, 1:5]
@test_throws ArgumentError plot_markers(mrk_o)
mrk_o.markers = mrk[:, 1:5]
p = plot_markers(mrk_o)
@test NA._main_axis(p).limits[][1][2] ≈ 1.01 * mrk_o.time_pts[end]
@test plot_markers(mrk_o; value = r"^1", tlim = (0, 4)) isa GLMakie.Figure

@info "Test: plot_ci()"
# over the epochs
s = e10.data[1, 1:100, :]
t = e10.epoch_time[1:100]
s_avg, _, s_l, s_u = NA._msci95(permutedims(s))
p = plot_ci(s_avg, s_l, s_u, t)
@test p isa GLMakie.Figure

@info "Test: plot_phs()"
p = plot(phs(e10; ch = "Fp1"); ep = 1, gui = false)
@test p isa GLMakie.Figure
p = plot(phs(e10; ch = "eeg"); ep = 1, avg = true, gui = false)
@test p isa GLMakie.Figure
p = plot(phs(e10; ch = "eeg"); ep = 1, avg = false, gui = false)
@test p isa GLMakie.Figure
p = plot(phs(e10; ch = "eeg"); ep = 1, ci95 = true, gui = false)
@test p isa GLMakie.Figure
p = plot(phs(e10; ch = "eeg"); ep = 1, type = :w3d, gui = false)
@test p isa GLMakie.Figure
p = plot(phs(e10; ch = "eeg"); ep = 1, type = :topo, gui = false)
@test p isa GLMakie.Figure

@info "Test: plot_granger()"
g_tmp = granger(e10; ch = ["Fp1", "Fp2", "C3"], order = 2, nperm = 9)
@test plot_granger(g_tmp) isa GLMakie.Figure
@test plot_granger(g_tmp; values = false, sig = false, mono = true) isa GLMakie.Figure
gs_tmp = granger_spectral(e10; ch = ["Fp1", "Fp2"], order = 2, nfrq = 32, nperm = 9)
@test plot_granger(gs_tmp; flim = (0, 40)) isa GLMakie.Figure
@test_throws ArgumentError plot_granger(g_tmp; labels = ["a"])
@test_throws ArgumentError plot_granger((x = 1,))

@info "Test: plot_coherence()"
coh, imcoh, mscoh, f = NA.coherence(
    e10,
    e10;
    ch1 = ["Fp1", "Fp2"],
    ch2 = ["Fp1", "Fp2"],
    flim = (15, 25),
)
p = plot_coherence(abs.(coh[1, :, 1]), f)
@test p isa GLMakie.Figure
p = plot_coherence(abs.(coh[:, :, 1]), f)
@test p isa GLMakie.Figure
p = plot_coherence(abs.(coh[:, :, 1]), f; avg = true)
@test p isa GLMakie.Figure
p = plot_coherence(abs.(coh[:, :, 1]), f; avg = false)
@test p isa GLMakie.Figure
p = plot_coherence(abs.(coh[:, :, 1]), f; ci95 = true)
@test p isa GLMakie.Figure

@info "Test: plot_heatmap()"
m = rand(nchannels(e10), epoch_len(e10))
p = plot_heatmap(m; x = e10.epoch_time, y = 1:nchannels(e10))
@test p isa GLMakie.Figure
# equal units on both axes: data aspect ratio of the axis
s = -80:80
p = plot_heatmap(
    [hypot(i, j) <= 80 ? hypot(i, j) : NaN for j in s, i in s];
    x = s,
    y = s,
    aspect = :equal,
    cmap = :inferno,
)
@test p isa GLMakie.Figure && p.content[1].aspect[] isa GLMakie.DataAspect
@test plot_heatmap(m; x = e10.epoch_time, y = 1:nchannels(e10)).content[1].aspect[] ===
      nothing
@test_throws ArgumentError plot_heatmap(
    m;
    x = e10.epoch_time,
    y = 1:nchannels(e10),
    aspect = :square,
)

@info "Test: plot_connectivity_circle()"
l = get_channel(eeg; type = "eeg")
m = rand(-10:0.1:10, length(l), length(l))
p = plot_connectivity_circle(m; clabels = l)
@test p isa GLMakie.Figure
# line widths are proportional to the absolute values (scaled by the largest one, without the diagonal)
circle_widths(m) = [
    pl.linewidth[] for pl in
    plot_connectivity_circle(m; clabels = string.(1:size(m, 1))).content[1].scene.plots if
    pl isa GLMakie.Lines
]
@test circle_widths([1 0.1 0.25; 0.1 1 0.5; 0.25 0.5 1]) ≈ [2, 5, 10]
@test circle_widths([1 0.1 -0.25; 0.1 1 0.05; -0.25 0.05 1]) ≈ [4, 10, 2]
@test circle_widths([1.0 0 0; 0 1 0; 0 0 1]) == zeros(3)
circle_plots(p, T) = [x for x in p.content[1].scene.plots if x isa T]
# missing values are not drawn
@test circle_widths([1 NaN 0.5; NaN 1 1; 0.5 1 1]) == [5, 10]
# directed: from the row to the column, both directions, without zeros
g_c = [0 1 0.5; 0.2 0 0; 0 -0.4 0]
p = plot_connectivity_circle(g_c; clabels = ["a", "b", "c"], directed = true)
@test [x.linewidth[] for x in circle_plots(p, GLMakie.Lines)] == [10, 5, 2, 4]
@test length(circle_plots(p, GLMakie.Poly)) == 4
@test [x.color[] for x in circle_plots(p, GLMakie.Poly)] == [:red, :red, :red, :blue]
p = plot_connectivity_circle(
    [0 1; -1 0.0]; clabels = ["a", "b"], directed = true, threshold = 0,
    threshold_type = :g,
)
@test length(circle_plots(p, GLMakie.Poly)) == 1
# the line starts at the first channel, the head points to the second one; the opposite connection
# is bent to the other side
r1 = NA._circle_connection((-1.0, 0.0), (0.0, 1.0), 0.01, true)
r2 = NA._circle_connection((0.0, 1.0), (-1.0, 0.0), 0.01, true)
@test (r1.x[1], r1.y[1]) == (-1, 0)
@test hypot(r1.head[1][1], r1.head[1][2] - 1) ≈ 0.03 atol = 1e-6
@test hypot(r1.x[25] - r2.x[25], r1.y[25] - r2.y[25]) > 0.1
@test isempty(NA._circle_connection((-1.0, 0.0), (0.0, 1.0), 0.01, false).head)
# regions: left channels on the left, right on the right, front at the top, midline at the bottom
l_c = ["O2", "Fp1", "Cz", "F7", "F8", "O1", "Fp2", "ECG"]
r = NA._circle_layout(l_c, :region)
xy = Dict(l => (cos(a), sin(a)) for (l, a) in zip(l_c, r.ang))
@test all(l -> xy[l][1] < 0, ["Fp1", "F7", "O1"]) &&
      all(l -> xy[l][1] > 0, ["Fp2", "F8", "O2"])
@test xy["Fp1"][2] > xy["F7"][2] > xy["O1"][2]
@test xy["Fp1"][1] ≈ -xy["Fp2"][1] && xy["Fp1"][2] ≈ xy["Fp2"][2]
@test xy["Cz"][2] < 0
@test [(a.name, a.side) for a in r.arcs] == [
    ("occipital", :left), ("frontal", :left), ("frontal", :right), ("occipital", :right),
    ("midline", :midline), ("other", :other),
]
# groups given by the user; each arc contains only its channels
r = NA._circle_layout(["1", "2", "3", "4"], ["a", "b", "a", "b"])
@test [a.name for a in r.arcs] == ["a", "b"]
@test r.ang[1] > r.ang[3] > r.ang[2] > r.ang[4]
@test r.arcs[1].from > r.ang[1] && r.ang[3] > r.arcs[1].to > r.arcs[2].from > r.ang[2]
@test NA._circle_layout(["1", "2", "3", "4"], nothing).ang ≈ [π, π / 2, 0, -π / 2]
# colors of the values
circle_cb(p) = only(x for x in p.content if x isa GLMakie.Colorbar)
p = plot_connectivity_circle(
    m;
    clabels = l,
    groups = :region,
    cmap = :bluesreds,
    cb_title = "x",
)
@test all(
    circle_cb(p).limits[] .≈
    (-1, 1) .* maximum(abs(m[i, j]) for j in axes(m, 2) for i = 1:(j - 1)),
)
p = plot_connectivity_circle(
    [0 1 2; 0 0 3; 0 0 0.0];
    clabels = ["a", "b", "c"],
    cmap = :viridis,
)
@test circle_cb(p).limits[] == (1, 3)
@test [x.color[] for x in circle_plots(p, GLMakie.Lines)][[1, 3]] ==
      GLMakie.to_colormap(:viridis)[[1, end]]
p = plot_connectivity_circle(g_c; clabels = ["a", "b", "c"], cmap = :viridis, cb = false)
@test !any(x -> x isa GLMakie.Colorbar, p.content)
@test_throws ArgumentError plot_connectivity_circle(m; clabels = l, groups = :lobe)
@test_throws ArgumentError plot_connectivity_circle(m; clabels = l, groups = ["a", "b"])
@test_throws ArgumentError plot_connectivity_circle(
    m;
    clabels = l,
    cmap = :viridis,
    crange = (1, 0),
)

@info "Test: plot_imf()"
imf = rand(5, 100)
t = collect(1:100)
p = plot_imf(imf; t = t)
@test p isa GLMakie.Figure

@info "Test: plot_gridlocs()"
p = plot_gridlocs()
@test p isa GLMakie.Figure
@test plot_gridlocs(; system = "10-10") isa GLMakie.Figure
@test plot_gridlocs(; system = "10-5", mono = true) isa GLMakie.Figure
@test_throws ArgumentError plot_gridlocs(; system = "10-30")
# grid positions (column, row) of 10-10 / 10-5 labels
@test NA._gridlocs_pos("Cz") == (0.0, 4.0) && NA._gridlocs_pos("C3") == (-2.0, 4.0)
@test NA._gridlocs_pos("C1h") == (-0.5, 4.0) && NA._gridlocs_pos("FTT10h") == (4.5, 3.5)
@test NA._gridlocs_pos("T7") == NA._gridlocs_pos("C7") &&
      NA._gridlocs_pos("Iz") == (0.0, 9.0)
@test length(NA._GRIDLOCS_1010) == 73 && length(NA._gridlocs_1005()) == 336
@test_throws ArgumentError NA._gridlocs_pos("XYZ1")
# MEG helmet in channel-grid topographical plots: polar radius = angle from the vertex / 90°
lh = NA._locs_helmet(
    DataFrame(; label = ["a", "b", "c"], loc_radius = zeros(3), loc_theta = zeros(3),
        loc_x = [0.0, 1.0, 0.0], loc_y = [0.0, 0.0, 0.5], loc_z = [1.0, 0.0, -0.5],
        loc_radius_sph = zeros(3),
        loc_theta_sph = zeros(3), loc_phi_sph = zeros(3)),
)
@test lh.loc_radius ≈ [0.0, 1.0, 1.5] && lh.loc_theta[2:3] ≈ [0.0, 90.0]
# positions rotated back to the orientation of the helmet (inverse rotation of the device → head
# transform): a sensor in front in the head frame is at the vertex of the helmet
dh = [1.0 0 0 0; 0 0 1 0; 0 -1 0 0; 0 0 0 1]
lh = NA._locs_helmet(
    DataFrame(; label = ["a"], loc_radius = [0.0], loc_theta = [0.0], loc_x = [0.0],
        loc_y = [1.0], loc_z = [0.0], loc_radius_sph = [0.0], loc_theta_sph = [0.0],
        loc_phi_sph = [0.0]); dev_head = dh)
@test lh.loc_radius ≈ [0.0] atol = 1e-12
@test NA._topo_grid_box([0.0, 1.0], [0.0, 0.0]) == (0.3, 0.15)
@test NA._topo_grid_box([0.0, -0.0], [0.0, 0.0]) ==
      NA._topo_grid_box([0.0, 0.0], [0.0, 0.0])
@test all(NA._topo_grid_box([0.0, 0.1, 0.2], [0.0, 0.0, 0.0]) .≈ (0.105, 0.0525))

@info "Test: plot_fi()"
t = e10.epoch_time
fi = frqinst(e10; ch = "Fp1")
p = plot_fi(fi[1, :, 1], t)
@test p isa GLMakie.Figure

@info "Test: plot_phase()"
s = e10.data[1, :, 1]
X = ftransform(s)
f, _ = NA._freqs(s, sr(e10))
p = plot_phase(rad2deg.(X.ph[1:100]), f[1:100]; unit = :rad, type = :stem)
@test p isa GLMakie.Figure
p = plot_phase(rad2deg.(X.ph[1:100]), f[1:100]; unit = :deg, type = :stem)
@test p isa GLMakie.Figure
p = plot_phase(rad2deg.(X.ph[1:100]), f[1:100]; unit = :rad, type = :line)
@test p isa GLMakie.Figure
p = plot_phase(rad2deg.(X.ph[1:100]), f[1:100]; unit = :deg, type = :line)
@test p isa GLMakie.Figure

@info "Test: plot_locs3d()"
p = plot(e10, :locs3d; ch = "eeg", mesh_type = :disabled, gui = false)
@test p isa GLMakie.Figure
p = plot(e10, :locs3d; ch = "eeg", mesh_type = :brain, gui = false)
@test p isa GLMakie.Figure
p = plot(e10, :locs3d; ch = "eeg", mesh_type = :head, gui = false)
@test p isa GLMakie.Figure
# location DataFrame with the default head labels
p = plot_locs3d(e10.locs; gui = false)
@test p isa GLMakie.Figure
# template: fit to the unit sphere (T7/T8, Oz/Fpz on the equator, Cz on top), cortex inside
# the scalp
f_1005 = joinpath(NA._PATH, "locs", "standard_1005.elc")
l_1005 =
    locs_transform(import_locs(f_1005), head_frame(import_landmarks(f_1005)); unit = "mm")
_q1005(l) =
    vec(NA._locs3d_sphere(Matrix(l_1005[l_1005.label .== l, [:loc_x, :loc_y, :loc_z]])))
c = _q1005("Cz")[3]   # scale of the unit sphere (< 1: the scalp bulges out of the sphere)
@test 0.9 < c < 1
@test _q1005("T7")[1] ≈ -c && _q1005("T8")[1] ≈ c && _q1005("Oz")[2] ≈ -c &&
      _q1005("Fpz")[2] ≈ c
@test _q1005("T7")[3] + _q1005("T8")[3] + _q1005("Oz")[3] + _q1005("Fpz")[3] ≈ 0 atol = 1e-9
tmpl = NA._locs3d_template()
@test maximum(abs, tmpl.brain.vertices) < maximum(abs, tmpl.head.vertices)
@test tmpl.landmarks["NAS"][2] > 0.8 &&
      tmpl.landmarks["LPA"][1] < -0.8 < 0.8 < tmpl.landmarks["RPA"][1]
# external surface with its landmarks (fsaverage scalp, MRI surface RAS) or in the head frame
sk = import_surf(joinpath(testfiles_path, "mesh", "outer_skin.surf"); tkr = true)
lm = import_landmarks(joinpath(testfiles_path, "mesh", "fsaverage-fiducials.fif"))
p = plot(
    e10,
    :locs3d;
    ch = "eeg",
    mesh = sk,
    landmarks = lm,
    head_labels = true,
    gui = false,
)
@test p isa GLMakie.Figure
v, l = NA._locs3d_external(sk, lm)
@test v ≈ NA._locs3d_sphere(surface_transform(sk, head_frame(lm)).vertices)
@test sort(collect(keys(l))) == ["LPA", "NAS", "RPA"]
# the nasion is on the y axis of the head frame
@test l["NAS"][1] ≈ NA._locs3d_sphere([0.0 0 0])[1]
p = plot(
    e10,
    :locs3d;
    ch = "eeg",
    mesh = surface_transform(sk, head_frame(lm)),
    gui = false,
)
@test p isa GLMakie.Figure
p = plot_locs3d(e10.locs; landmarks = lm, gui = false)
@test p isa GLMakie.Figure
# head frame: locations and surface with the same transform
l_h = locs_transform(
    import_locs(joinpath(testfiles_path, "mesh", "standard_1020.elc")),
    head_frame(import_landmarks(joinpath(testfiles_path, "mesh", "standard_1020.elc"))),
)
p = plot_locs3d(
    l_h;
    frame = :head,
    mesh = surface_transform(sk, head_frame(lm)),
    mesh_alpha = 0.6,
    slabels = false,
    gui = false,
)
@test p isa GLMakie.Figure
p = plot_locs3d(l_h; frame = :head, mesh_type = :head, gui = false)
@test p isa GLMakie.Figure
e_h = load_locs(e10; file_name = joinpath(testfiles_path, "mesh", "standard_1020.elc"))
locs_transform!(
    e_h,
    head_frame(import_landmarks(joinpath(testfiles_path, "mesh", "standard_1020.elc"))),
)
p = plot(e_h, :locs3d; ch = "eeg", frame = :head, mesh_type = :head, gui = false)
@test p isa GLMakie.Figure
# FIFF: positions moved back to the head frame automatically (locs_head_frame())
m_fif = import_fiff(joinpath(testfiles_path, "meg", "test_raw.fif"))
@test NA._locs_head_frame_t(m_fif) isa Matrix
@test NA._locs_head_frame_t(locs_head_frame(m_fif)) isa String
p = plot_locs3d(
    m_fif;
    ch = ["mag", "eeg"],
    sch = "eeg",
    frame = :head,
    mesh_type = :brain,
    slabels = false,
    gui = false,
)
@test p isa GLMakie.Figure
p = plot_locs3d(
    locs_head_frame(m_fif);
    ch = "mag",
    frame = :head,
    mesh_type = :head,
    gui = false,
)
@test p isa GLMakie.Figure
@test_throws ArgumentError plot_locs3d(l_h; frame = :xyz, gui = false)
@test_throws ArgumentError plot_locs3d(l_h; frame = :head, unit = "km", gui = false)
@test_throws ArgumentError plot(e10, :locs3d; ch = "eeg", mesh = sk, gui = false)
@test_throws ArgumentError plot(
    e10,
    :locs3d;
    ch = "eeg",
    mesh = sk,
    landmarks = lm,
    mesh_type = :head,
    gui = false,
)

@info "Test: plot_topo3d()"
p = plot(e10, :topo3d; ch = "eeg", tpos = 1.0, gui = false)
@test p isa GLMakie.Figure
@test plot(
    e10,
    :topo3d;
    ch = "eeg",
    seg = (1.0, 1.5),
    amethod = :median,
    head_labels = true,
    gui = false,
) isa GLMakie.Figure
@test plot(
    e10,
    :topo3d;
    ch = "eeg",
    data = rand(19),
    coverage = Inf,
    cb = false,
    gui = false,
) isa GLMakie.Figure
@test plot(
    e10,
    :topo3d;
    ch = "eeg",
    data = rand(19, 5),
    crange = (0, 1),
    smarkers = false,
    slabels = false,
    gui = false,
) isa GLMakie.Figure
# subject scalp with its landmarks; bad channel (marked, not interpolated)
e_b = deepcopy(e10)
e_b.header.recording[:bad_channel][get_channel(e_b; ch = "C3")] .= true
@test plot(
    e_b,
    :topo3d;
    ch = "eeg",
    tpos = 1.0,
    mesh = sk,
    landmarks = lm,
    exclude_bad_channels = true,
    gui = false,
) isa GLMakie.Figure
@test plot(
    e_b,
    :topo3d;
    ch = "eeg",
    tpos = 1.0,
    exclude_bad_channels = false,
    gui = false,
) isa GLMakie.Figure
# head frame: real positions on the template or on the subject scalp
@test plot(e_h, :topo3d; ch = "eeg", tpos = 1.0, frame = :head, gui = false) isa
      GLMakie.Figure
@test plot(
    e_h,
    :topo3d;
    ch = "eeg",
    tpos = 1.0,
    frame = :head,
    mesh = surface_transform(sk, head_frame(lm)),
    gui = false,
) isa GLMakie.Figure
@test plot_topo3d(
    m_fif;
    ch = "eeg",
    seg = (1.0, 1.1),
    frame = :head,
    slabels = false,
    gui = false,
) isa GLMakie.Figure
# measure-level: the spline passes through the values at the electrodes
@test plot_topo3d(collect(1.0:19.0); locs = e10.locs[1:19, :], gui = false) isa
      GLMakie.Figure
u_t = NA._topo3d_unit([1.0 0 0; 0 2 0; 0 0 3; 1 1 1])
@test u_t ≈ [1 0 0; 0 1 0; 0 0 1; 1 1 1] ./ [1, 1, 1, sqrt(3)]
s_t = rand(4)
@test NA._sph_fit(u_t, s_t)(u_t) ≈ s_t atol = 1e-4
@test_throws ArgumentError plot(e10, :topo3d; ch = "eeg", gui = false)
@test_throws ArgumentError plot(
    e10,
    :topo3d;
    ch = "eeg",
    tpos = 1.0,
    seg = (1, 2),
    gui = false,
)
@test_throws ArgumentError plot(e10, :topo3d; ch = "eeg", tpos = -1.0, gui = false)
@test_throws ArgumentError plot(e10, :topo3d; ch = "eeg", seg = (2, 1), gui = false)
@test_throws ArgumentError plot(e10, :topo3d; ch = "eeg", data = rand(3), gui = false)
@test_throws ArgumentError plot(
    e10,
    :topo3d;
    ch = "eeg",
    tpos = 1.0,
    coverage = 0,
    gui = false,
)
@test_throws ArgumentError plot(
    e10,
    :topo3d;
    ch = "eeg",
    tpos = 1.0,
    landmarks = lm,
    gui = false,
)
@test_throws ArgumentError plot(
    e10,
    :topo3d;
    ch = "eeg",
    tpos = 1.0,
    frame = :xyz,
    gui = false,
)
@test_throws ArgumentError plot(e10, :topo3d; ch = ["Fp1", "Fp2"], tpos = 1.0, gui = false)
@test_throws ArgumentError plot_topo3d(rand(3); locs = e10.locs, ch = 1:4, gui = false)
# animation
f_t = joinpath(tmp_t, "topo3d.mp4")
@test isnothing(plot(e10, :topo3d; ch = "eeg", tpos = [1, 2, 15], file_name = f_t))
@test length(frames(f_t)) == 3
@test_throws ArgumentError plot(e10, :topo3d; ch = "eeg", tpos = [1, 2], gui = false)
@test_throws ArgumentError plot(e10, :topo3d; ch = "eeg", tpos = 1, file_name = f_t)
@test_throws ArgumentError plot(e10, :topo3d; ch = "eeg", seg = (1, 2), file_name = f_t)
@test_throws ArgumentError plot(
    e10,
    :topo3d;
    ch = "eeg",
    tpos = [1, 2],
    file_name = joinpath(tmp_t, "topo3d.avi"),
)

@info "Test: plot_polezero()"
p = plot_polezero(rand(ComplexF64, 2), rand(ComplexF64, 2))
@test p isa GLMakie.Figure

@info "Test: plot_dwc()"
dc = rand(16, 100)
t = collect(1:100)
p = plot_dwc(dc; t = t, n = 4)
@test p isa GLMakie.Figure

@info "Test: plot regressions"
# frequency range / log axis in 3-D and topographic PSD and phase plots
@test plot(psd(e10; ch = ["Fp1", "Fp2"]); ep = 1, type = :w3d, frq = :log, gui = false) isa
      GLMakie.Figure
@test plot(psd(e10; ch = "eeg"); ep = 1, type = :topo, frq = :log, gui = false) isa
      GLMakie.Figure
@test plot(phs(e10; ch = ["Fp1", "Fp2"]); ep = 1, type = :s3d, frq = :log, gui = false) isa
      GLMakie.Figure
# relative PSD keeps the plotted range; Morlet wavelets with a band starting below 1 Hz
@test plot(
    psd_rel(e10; ch = "Fp1", method = :mw, flim = band_frq(e10; band = :delta));
    ep = 1,
    gui = false,
) isa
      GLMakie.Figure
@test plot(
    spectrogram(e10; ch = "eeg", method = :gh);
    ep = 1,
    type = :topo,
    gui = false,
) isa
      GLMakie.Figure
@test NA.plot(e10_erp; ch = ["Fp1", "Fp2"], type = :butterfly, gui = false) isa
      GLMakie.Figure
@test plot(e10, :topo; ch = "eeg", tpos = 1, sch = r"^Fp") isa GLMakie.Figure
# ERP: tpos is the epoch time of the averaged waveform (epoch 1); with nearest-neighbour
# interpolation every map value is one of the channel values at that time point
tp_idx = 100
p = plot(
    e10_erp,
    :topo;
    ch = "eeg",
    tpos = e10_erp.epoch_time[tp_idx],
    nmethod = :none,
    imethod = :nn,
)
hm_tp = only(filter(x -> x isa Heatmap, p.content[1].scene.plots))
v_tp = Float32.(e10_erp.data[get_channel(e10_erp; ch = "eeg"), tp_idx, 1])
@test all(x -> isnan(x) || any(isapprox(x; atol = 1e-3), v_tp), hm_tp[3][])
# vector method with the default channels (all rows of locs)
@test plot_topo(rand(NA.DataFrames.nrow(e10.locs)); locs = e10.locs) isa
      GLMakie.Figure
# fixed color range
p = plot_topo(
    rand(NA.DataFrames.nrow(e10.locs));
    locs = e10.locs,
    nmethod = :none,
    crange = (-2, 2),
)
hm_cr = only(filter(x -> x isa Heatmap, p.content[1].scene.plots))
@test hm_cr.colorrange[] == [-2, 2]
@test_throws ArgumentError plot_topo(
    rand(NA.DataFrames.nrow(e10.locs));
    locs = e10.locs,
    crange = (1, 0),
)
@test plot(e10, :locs; ch = "eeg", head_labels = true, gui = false) isa GLMakie.Figure
@test plot_efield2d([1, -1], [-1.0, 1.0], [0.0, 0.0]) isa GLMakie.Figure
f = collect(0.0:0.5:50.0)
@test plot_coherence(rand(length(f)), f; frq = :log) isa GLMakie.Figure
# logarithmic frequency axes are base 10
@test first(
    c for c in plot_coherence(rand(length(f)), f; frq = :log).content if c isa GLMakie.Axis
).xscale[] === log10
@test plot_eros(rand(41, 21, 2), collect(0.0:40.0), collect(0.0:0.1:2.0); frq = :log) isa
      GLMakie.Figure
m = rand(19, 19)
@test plot_connectivity_circle(
    m;
    clabels = labels(e10)[1:19],
    threshold = (0.2, 0.8),
    threshold_type = :in,
) isa GLMakie.Figure
v = [plot_empty(), plot_empty()]
plot_compose(v; layout = (2, 2))
@test length(v) == 2
for fn in ("test.pdf", "test.PNG")
    isfile(fn) && rm(fn)
    plot_save(plot_empty(); file_name = fn)
    @test isfile(fn)
    rm(fn)
end
@info "Test: ch_locs head inset"
@test plot(psd(e10; ch = ["Fp1", "Cz", "O2"]); ep = 1, ch_locs = true, gui = false) isa
      GLMakie.Figure
@test plot(psd(e10; ch = "T3"); ep = 1, ch_locs = true, gui = false) isa GLMakie.Figure
@test plot(phs(e10; ch = ["Fp1", "Cz"]); ep = 1, ch_locs = true, gui = false) isa
      GLMakie.Figure
@test plot(e10_erp; ch = ["F3", "F4", "P3"], ch_locs = true, gui = false) isa
      GLMakie.Figure
@test plot(e10_erp; ch = "Cz", ch_locs = true, gui = false) isa GLMakie.Figure
@test NA.plot(
    e10_erp;
    ch = ["F3", "F4"],
    ci95 = true,
    avg = false,
    ch_locs = true,
    gui = false,
) isa GLMakie.Figure
# the inset is the second layout cell, next to the plot
p = plot(psd(e10; ch = ["Fp1", "Cz"]); ep = 1, ch_locs = true, gui = false)
@test count(c -> c isa GLMakie.Axis, p.content) == 2
@test count(c -> c isa GLMakie.Legend, p.content) == 1
# inside the plot: the inset shares the plot's cell; the legend stays outside
for pos in (:rt, :lt, :rb, :lb)
    local p = plot(
        psd(e10; ch = ["Fp1", "Cz"]);
        ep = 1,
        ch_locs = true,
        ch_locs_pos = pos,
        gui = false,
    )
    @test count(c -> c isa GLMakie.Axis, p.content) == 2
    @test count(c -> c isa GLMakie.Legend, p.content) == 1
end
@test plot(
    e10_erp;
    ch = ["F3", "F4"],
    ch_locs = true,
    ch_locs_pos = :lb,
    gui = false,
) isa GLMakie.Figure
@test plot(phs(e10; ch = "Cz"); ep = 1, ch_locs = true, ch_locs_pos = :lt, gui = false) isa
      GLMakie.Figure
@test_throws ArgumentError plot(
    psd(e10; ch = "Cz");
    ep = 1,
    ch_locs = true,
    ch_locs_pos = :middle,
    gui = false,
)
@info "Test: legends outside the plot"
nleg(p) = count(c -> c isa GLMakie.Legend, p.content)
f = collect(0.0:1.0:50.0)
p = plot_psd(f, rand(3, length(f)); clabels = ["a", "b", "c"])
@test nleg(p) == 1
# the legend is in the side column, not in the plot
@test any(c -> c isa GLMakie.GridLayout, GLMakie.contents(p[1, 2]))
@test nleg(plot_psd(f, rand(3, length(f)); leg = false)) == 0
# too many channels: no legend
@test nleg(plot_psd(f, rand(80, length(f)))) == 0
# fits in 2 columns
p = plot_psd(f, rand(25, length(f)))
@test nleg(p) == 1 && only(c for c in p.content if c isa GLMakie.Legend).nbanks[] == 2
@test nleg(plot_phs(f, rand(3, length(f)))) == 1
@test nleg(plot_coherence(rand(3, length(f)), f)) == 1
@test nleg(plot(e10_erp; ch = ["F3", "F4"], gui = false)) == 1
@test nleg(plot(mep_avg; ch = "MEP", epochs = true, gui = false)) == 1
# legend below an outside head inset
p = plot(psd(e10; ch = ["Fp1", "Cz", "O2"]); ep = 1, ch_locs = true, gui = false)
@test nleg(p) == 1 && count(c -> c isa GLMakie.Axis, p.content) == 2

@info "Test: add_inset()"
for pos in (:outside, :rt, :lt, :rb, :lb)
    local p = plot(psd(e10; ch = "Cz"); ep = 1, gui = false)
    @test add_inset(p, plot(e10, :locs; ch = "eeg", ps = :s, gui = false); pos = pos) === p
    @test count(c -> c isa GLMakie.Axis, p.content) == 2
end
p = plot(psd(e10; ch = "Cz"); ep = 1, gui = false)
add_inset(p, plot(e10, :locs; ch = "eeg", ps = :m, gui = false); pos = :rb, width = 150)
@test any(c -> c isa GLMakie.Axis && c.width[] == 150 && c.height[] == 150, p.content)
@test_throws ArgumentError add_inset(plot_empty(), plot_empty(); pos = :middle)
@test_throws ArgumentError add_inset(plot_empty(), plot_empty(); width = 0)
# no locations: the plot is drawn without the inset
e_noloc = epoch(eeg; ep_len = 10)
e_noloc.locs = e_noloc.locs[1:0, :]
p = plot(psd(e_noloc; ch = ["Fp1", "Cz"]); ep = 1, ch_locs = true, gui = false)
@test count(c -> c isa GLMakie.Axis, p.content) == 1
@test plot(e10, :locs; ch = "Cz", gui = false) isa GLMakie.Figure
nirs = import_nirs(joinpath(testfiles_path, "nirs", "fnirs-test-nirs.nirs"))
r = nirs.header.recording
@test plot_locs_nirs(
    nirs.locs,
    r[:optode_pairs],
    length(r[:src_labels]),
    length(r[:det_labels]),
) isa GLMakie.Figure
# optodes are looked up by label (rows of locs in any order), each pair drawn once
nl = nirs.locs[end:-1:1, :]
f1 = plot_locs_nirs(nl, r[:optode_pairs], length(r[:src_labels]), length(r[:det_labels]);
    src_names = r[:src_labels], det_names = r[:det_labels])
@test f1 isa GLMakie.Figure
nl_lines(f) = count(p -> p isa GLMakie.Lines, f.content[1].scene.plots)
op2 = vcat(r[:optode_pairs], r[:optode_pairs])
f2 = plot_locs_nirs(nl, op2, length(r[:src_labels]), length(r[:det_labels]);
    src_names = r[:src_labels], det_names = r[:det_labels], head = false)
f3 = plot_locs_nirs(nl, r[:optode_pairs][1:1, :], length(r[:src_labels]),
    length(r[:det_labels]);
    src_names = r[:src_labels], det_names = r[:det_labels], head = false)
@test nl_lines(f2) == 2
@test nl_lines(f3) == 1
@test_throws ArgumentError plot_locs_nirs(nl, r[:optode_pairs], 1, 2;
    src_names = ["S9"], det_names = r[:det_labels])
@test_throws ArgumentError plot_locs_nirs(nl, r[:optode_pairs], 1, 2;
    src_names = r[:src_labels], det_names = r[:det_labels],
    weights = [1.0])
@test plot(
    nirs,
    :locs;
    ch = "all",
    sch = "S1_D1 690",
    weights = [1.0, -1.0],
    gui = false,
) isa
      GLMakie.Figure
@test_throws ArgumentError plot(nirs, :locs; ch = "AUX1", gui = false)

@info "Test: plot_hb() / plot_topo() (NIRS) / auxiliary channels"
n_hb = od2conc(intensity2od(nirs))
@test plot_hb(n_hb) isa GLMakie.Figure
@test plot_hb(n_hb; pair = "S1_D2", hbt = true, title = "t") isa GLMakie.Figure
@test_throws ArgumentError plot_hb(n_hb; pair = "S9_D9")
@test_throws ArgumentError plot_hb(nirs)
ch_hbo = get_channel(n_hb; type = "nirs_hbo")
@test plot(n_hb, :topo; ch = ch_hbo, data = [1.0, 2.0]) isa GLMakie.Figure
# auxiliary channels are scaled one by one (each within its row)
p = NA.plot(nirs; ch = "all", gui = false)
@test p isa GLMakie.Figure
sg = zeros(3, 100)
sg[1, :] = sin.(1:100)
sg[2, :] = 100 .* sin.(1:100)
sg[3, :] = 0.01 .* sin.(1:100)
@test isnan(NA._plot_scale_group!(sg, [true, true, true], "nirs_aux", 1))
# bad channels are drawn in gray in the rows where they are shown (rows are display
# positions: channel subsets and type grouping reorder the channels)
n_bad = od2conc(intensity2od(nirs))
n_bad.header.recording[:bad_channel][get_channel(n_bad; ch = "S1_D2 HbR")] .= true
p = NA.plot(n_bad; ch = ["S1_D2 HbR", "S1_D1 HbO", "S1_D2 HbO"], gui = false)
bad_lines = [
    x for x in p.content[1].scene.plots if x isa GLMakie.Lines && length(x[1][]) > 2
]
bad_gray = [x.color[] == GLMakie.to_color(NA._BAD_CH_COLOR) for x in bad_lines]
@test count(bad_gray) == 1
# HbO rows first, then HbR (the bad channel): the last row
@test bad_gray[end]
@test all(r -> maximum(abs, r) <= 1, eachrow(sg))

##
## untested plot functions and helpers; content checks (labels, plotted data)
##

axes_of(fig) = [c for c in fig.content if c isa GLMakie.Axis]
# the (x, y) data of every Lines plot in an axis
line_data(ax) = [p[1][] for p in ax.scene.plots if p isa GLMakie.Lines]

@info "Test: plot(): continuous and epoched signals"
p = plot(eeg; ch = ["Fp1", "Fp2"], seg = (0, 5), gui = false)
@test p isa GLMakie.Figure
p = plot(eeg; ch = "Fp1", seg = (0, 5), type = :butterfly, gui = false)
@test p isa GLMakie.Figure
p = plot(eeg, eeg; ch = ["Fp1", "Fp2"], seg = (0, 5), gui = false)
@test p isa GLMakie.Figure
@test_throws ArgumentError plot(eeg; ch = "Fp1", res = 0, gui = false)
@test_throws ArgumentError plot(eeg, e10; ch = "Fp1", gui = false)
p = plot(e10; ch = ["Fp1", "Fp2"], ep = 2, gui = false)
@test p isa GLMakie.Figure
@test_throws ArgumentError plot(e10; ch = "Fp1", ep = 11, gui = false)
# epoch numbers: twin axis with the numbers of the epochs, linked to the signal axis
p = plot(e10; ch = ["Fp1", "Fp2"], ep = 2, gui = false)
ax_ep = axes_of(p)[2]
@test ax_ep.xaxisposition[] === :top
@test axes_of(p)[1].xlabel[] == "Time [s]"
@test ax_ep.finallimits[].origin[1] == axes_of(p)[1].finallimits[].origin[1]
p = plot(e10; ch = ["Fp1", "Fp2"], ep_labels = false, gui = false)
@test length(axes_of(p)) == 1

@info "Test: plot(): rejected epochs and bad segments"
# x-ranges of the rectangles drawn in the color `col`
function shaded(ax, col)
    ps = [p for p in ax.scene.plots if p isa GLMakie.Poly && p.color[] == col]
    return [
        round.((r.origin[1], r.origin[1] + r.widths[1]); digits = 3) for
        p in ps for r in p[1][]
    ]
end
e_rj = keep_epoch(e10; ep = 1:6)
e_rj.markers = e_rj.markers[1:0, :]
p = plot(e_rj; ch = "eeg", gui = false)
@test isempty(shaded(axes_of(p)[1], NA._REJECTED_COLOR))
NA._reject_epochs!(e_rj, [2, 4], true)
@test findall(e_rj.epochs.reject) == [2, 4]
NA._reject_epochs!(e_rj, [4], false)
@test findall(e_rj.epochs.reject) == [2]
@test_throws ArgumentError NA._reject_epochs!(e_rj, [7], true)
# the marks are repeated by the exported script
@test e_rj.history[end] == "obj.epochs[[4], :reject] .= false"
@test NA._hist_script(e_rj.history[end]) == (e_rj.history[end], true)
@test !NA._hist_script("obj.epochs[[4], :reject] .= f()")[2]
add_marker!(e_rj; type = "BAD", start = 32.0, len = 2.0, value = "manual")
add_marker!(
    e_rj;
    type = "BAD", start = 41.0, len = 3.0, value = "manual", ch = ["Fp2", "O1"],
)
p = plot(e_rj; ch = ["Fp1", "Fp2"], gui = false)
@test shaded(axes_of(p)[1], NA._REJECTED_COLOR) == [(10.0, 20.0)]
@test shaded(axes_of(p)[1], NA._BAD_SEG_COLOR) == [(32.0, 34.0), (41.0, 44.0)]
@test GLMakie.colorbuffer(p) isa AbstractMatrix
# rows: all, or those of the channels of the marker (O1 is not plotted)
ch_rj = get_channel(e_rj; ch = ["Fp1", "Fp2"])
r = NA._bad_segment_rects(e_rj, c -> findfirst(==(c), ch_rj), 2)
@test [(x.origin[2], x.widths[2]) for x in r.rects] == [(0.5, 2.0), (1.5, 1.0)]
@test length(r.spans) == 2
p = plot(e_rj; ch = "eeg", type = :butterfly, mono = true, gui = false)
@test p isa GLMakie.Figure
# a segment longer than its epoch: continued only in the next epoch of the recording
e_rj2 = keep_epoch(e10; ep = [1, 2, 5])
e_rj2.markers = e_rj2.markers[1:0, :]
add_marker!(e_rj2; type = "BAD", start = 8.0, len = 15.0, value = "manual")
@test shaded(axes_of(plot(e_rj2; ch = "Fp1", gui = false))[1], NA._BAD_SEG_COLOR) ==
      [(8.0, 20.0)]

# markers with a duration: shaded in the colors of their lines (also those of some channels),
# not the instantaneous ones (0 or 1 sample) nor the bad segments (red)
# (x-range, y-range) and colors of the rectangles with one color each
function segments(ax)
    ps = [p for p in ax.scene.plots if p isa GLMakie.Poly && p.color[] isa Vector]
    isempty(ps) && return (rects = [], color = [])
    rr = map(only(ps)[1][]) do r
        (x, y), (w, h) = r.origin, r.widths
        return round.((x, x + w, y, h); digits = 3)
    end
    return (rects = rr, color = only(ps).color[])
end
rgb(c) = (c.r, c.g, c.b)
e_seg = deepcopy(eeg)
e_seg.markers = e_seg.markers[1:0, :]
add_marker!(e_seg; type = "stim", start = 1.0, len = 2.0, value = "A")
add_marker!(e_seg; type = "stim", start = 4.0, len = 1.5, value = "B", ch = ["Fp2", "O1"])
add_marker!(e_seg; type = "stim", start = 6.0, value = "A")
add_marker!(e_seg; type = "stim", start = 7.0, len = 1 / sr(eeg), value = "A")
add_marker!(e_seg; type = "BAD", start = 8.0, len = 1.0, value = "manual")
p = plot(e_seg; ch = ["Fp1", "Fp2"], gui = false)
g = segments(axes_of(p)[1])
@test g.rects == [(1.0, 3.0, 0.5, 2.0), (4.0, 5.5, 1.5, 1.0)]
lin = only(p for p in axes_of(p)[1].scene.plots if p isa GLMakie.Makie.VLines).color[]
@test rgb.(g.color) == rgb.(lin[1:2]) && all(c -> c.alpha ≈ NA._MARKER_SEG_ALPHA, g.color)
@test shaded(axes_of(p)[1], NA._BAD_SEG_COLOR) == [(8.0, 9.0)]
@test isempty(
    segments(axes_of(plot(e_seg; ch = "Fp1", markers = false, gui = false))[1]).rects,
)
# black segments are paler than the rejected epochs
g = segments(axes_of(plot(e_seg; ch = "Fp1", mono = true, gui = false))[1])
@test only(g.color).alpha < NA._REJECTED_COLOR[2]
# epochs: cut at the end of the epoch, unless the next one is its continuation
add_marker!(e_seg; type = "stim", start = 18.0, len = 15.0, value = "C")
e_seg2 = epoch(e_seg; ep_len = 10, exclude_bad_segments = false)
keep_epoch!(e_seg2; ep = [1, 2, 5])
g = segments(axes_of(plot(e_seg2; ch = ["Fp1", "Fp2"], gui = false))[1])
@test g.rects ==
      [(1.0, 3.0, 0.5, 2.0), (4.0, 5.5, 1.5, 1.0), (18.0, 20.0, 0.5, 2.0)]
add_marker!(e_rj; type = "stim", start = 5.0, len = 1.0, value = "A")
add_marker!(e_rj; type = "stim", start = 52.0, len = 3.0, value = "B")

# interactive: epochs are selected with a click, marked with b, unmarked with u, deleted with d
wnd = @async plot(e_rj; ch = ["Fp1", "Fp2"], n_epochs = 5)
timedwait(60) do
    scr = GLMakie.Makie.getscreen(GLMakie.current_figure().scene)
    return istaskdone(wnd) || !isnothing(scr)
end
fig = GLMakie.current_figure()
sleep(1)
function click_epoch(n)
    vp = axes_of(fig)[1].scene.viewport[]
    x = vp.origin[1] + (n - 0.5) / 5 * vp.widths[1]
    y = vp.origin[2] + vp.widths[2] / 2
    GLMakie.events(fig).mouseposition[] = (x, y)
    for a in (GLMakie.Mouse.press, GLMakie.Mouse.release)
        GLMakie.events(fig).mousebutton[] =
            GLMakie.Makie.MouseButtonEvent(GLMakie.Mouse.left, a)
    end
end
function press_key(k)
    for a in (GLMakie.Keyboard.press, GLMakie.Keyboard.release)
        GLMakie.events(fig).keyboardbutton[] = GLMakie.Makie.KeyEvent(k, a)
    end
end
# epoch bar: the axis below the signals
ax_bar = only(a for a in axes_of(fig) if a.xlabel[] == "Epochs")
@test shaded(ax_bar, NA._REJECTED_COLOR) == [(1.0, 2.0)]
@test shaded(ax_bar, NA._BAD_SEG_BAR_COLOR) == [(3.2, 3.4), (4.1, 4.4)]
# nothing selected: no change
press_key(GLMakie.Keyboard.b)
@test findall(e_rj.epochs.reject) == [2]
click_epoch(1)
click_epoch(3)
press_key(GLMakie.Keyboard.b)
@test findall(e_rj.epochs.reject) == [1, 2, 3]
@test shaded(axes_of(fig)[1], NA._REJECTED_COLOR) ==
      [(0.0, 10.0), (10.0, 20.0), (20.0, 30.0)]
# the selection was cleared: only epoch 2 is unmarked
click_epoch(2)
press_key(GLMakie.Keyboard.u)
@test findall(e_rj.epochs.reject) == [1, 3]
click_epoch(1)
press_key(GLMakie.Keyboard.d)
@test nepochs(e_rj) == 5 && findall(e_rj.epochs.reject) == [2]
@test shaded(axes_of(fig)[1], NA._REJECTED_COLOR) == [(10.0, 20.0)]
@test shaded(axes_of(fig)[1], NA._BAD_SEG_COLOR) == [(22.0, 24.0), (31.0, 34.0)]
@test shaded(ax_bar, NA._BAD_SEG_BAR_COLOR) == [(2.2, 2.4), (3.1, 3.4)]
@test segments(axes_of(fig)[1]).rects == [(42.0, 45.0, 0.5, 2.0)]
close(GLMakie.Makie.getscreen(fig.scene))
@test isnothing(fetch(wnd))

@info "Test: channel labels colored by channel type"
# labels and their colors drawn on the axis of the signal
function label_colors(p)
    GLMakie.colorbuffer(p)
    return [
        l isa String ? l => nothing : only(l.children) => l.attributes[:color] for
        l in axes_of(p)[1].yaxis.ticklabels[]
    ]
end
let ch = ["Fp1", "EOG1", "Fp2", "ECG"]
    e_cc = deepcopy(eeg)
    e_cc.header.recording[:channel_type][NA._ch_idx(e_cc, "Fp2")] .= "mag"
    e_cc.header.recording[:channel_type][NA._ch_idx(e_cc, ["EOG1", "ECG"])] = ["eog", "ecg"]
    ep_cc = epoch(e_cc; ep_len = 10)
    lbl, types = ["Fp2", "Fp1", "EOG1", "ECG"], ["mag", "eeg", "eog", "ecg"]
    ref = lbl .=> NA._ctype_color.(types)
    @test allunique(last.(ref))
    for o in (e_cc, ep_cc)
        @test label_colors(NA.plot(o; ch, gui = false)) == (lbl .=> nothing)
        @test label_colors(NA.plot(o; ch, color_ch = true, gui = false)) == ref
        @test label_colors(NA.plot(o, o; ch, gui = false)) == (lbl .=> nothing)
        @test label_colors(NA.plot(o, o; ch, color_ch = true, gui = false)) == ref
        @test label_colors(NA.plot(o; ch, color_ch = true, mono = true, gui = false)) ==
              (lbl .=> nothing)
        # butterfly: labels of the types
        @test label_colors(
            NA.plot(o; ch, type = :butterfly, color_ch = true, gui = false),
        ) == (uppercase.(types) .=> last.(ref))
    end
    # the object order of the channels
    @test Set(
        label_colors(NA.plot(e_cc; ch, group_ch = false, color_ch = true, gui = false)),
    ) ==
          Set(ref)
end
@test NA._ctype_color("nirs_hrf_hbo") == NA._ctype_color("nirs_hbo") !=
      GLMakie.RGBf(0, 0, 0)
@test NA._ctype_color("ref") == NA._ctype_color("other") == GLMakie.RGBf(0, 0, 0)
# readable on a white background: contrast of at least 4.5
let l(x) = x <= 0.04045 ? x / 12.92 : ((x + 0.055) / 1.055)^2.4
    @test all(values(NA._CTYPE_COLORS)) do c
        return 1.05 / (0.2126 * l(c.r) + 0.7152 * l(c.g) + 0.0722 * l(c.b) + 0.05) >= 4.5
    end
end
@test all(in(NA._CHANNEL_TYPES), keys(NA._CTYPE_COLORS))

@info "Test: time axis of the signal plots"
# labels drawn on the axis of the signal
tick_labels(p) = (GLMakie.colorbuffer(p); axes_of(p)[1].xaxis.ticklabels[])
e_ta = deepcopy(eeg)
e_ta.markers = e_ta.markers[1:0, :]
e_ta.header.recording[:recording_time] = "22:59:58"
p = plot(e_ta; ch = "Fp1", seg = (60, 70), time_axis = :hms, gui = false)
@test tick_labels(p)[[1, end]] == ["00:01:00", "00:01:10"]
@test axes_of(p)[1].xlabel[] == "Time [hh:mm:ss]"
p = NA.plot(e_ta; ch = "Fp1", seg = (0, 10), time_axis = :clock, gui = false)
@test tick_labels(p)[[1, end]] == ["22:59:58", "23:00:08"]
p2 = NA.plot(e_ta, e_ta; ch = "Fp1", time_axis = :clock, gui = false)
@test tick_labels(p2) == tick_labels(p)
@test axes_of(NA.plot(e_ta; ch = "Fp1", gui = false))[1].xlabel[] == "Time [s]"
# deleted beginning: the onset is used; a segment cut out: its length is not known
start_ta = 22 * 3600 + 59 * 60 + 58
@test NA._time_parts(trim(e_ta; seg = (0, 30)), :clock)[1][3] ≈ start_ta + 30 atol = 0.01
msg_ta = tempname()
open(msg_ta, "w") do io
    # (the warning is shown whatever the preferences of the user)
    return redirect_stdout(io) do
        return with_prefs(; verbose = true) do
            return NA._time_parts(trim(e_ta; seg = (30, 40)), :clock)
        end
    end
end
@test occursin("discontinuities of an unknown length", read(msg_ta, String))
# a pause of a known length
e_gap = deepcopy(e_ta)
add_marker!(e_gap; type = "boundary", start = 20.0, value = "gap: 100.5 s")
@test NA._time_parts(e_gap, :clock) ==
      [(0.0, 20.0, start_ta), (20.0, e_ta.time_pts[end] + 1 / sr(e_ta), start_ta + 100.5)]
# the same parts after epoching: the pause at the joint of epochs, inside an epoch
for ep_len in (10, 8)
    e_gap2 = epoch(e_gap; ep_len = ep_len)
    x2 = nepochs(e_gap2) * ep_len
    @test all(
        all(a .≈ b) for (a, b) in zip(
            NA._time_parts(e_gap2, :clock),
            [(0.0, 20.0, start_ta), (20.0, x2, start_ta + 100.5)],
        )
    )
    @test length(NA._time_parts(e_gap2, :clock)) == 2
end
# deleted beginning, with the pause
@test NA._time_parts(trim(e_gap; seg = (0, 30)), :clock)[1][3] ≈ start_ta + 130.5 atol =
    0.01
# epochs: consecutive epochs are one part, others have their own times
e_ta10 = epoch(e_ta; ep_len = 10)
@test length(NA._time_parts(e_ta10, :clock)) == 1
keep_epoch!(e_ta10; ep = [1, 2, 7])
@test NA._time_parts(e_ta10, :clock) ==
      [(0.0, 20.0, start_ta), (20.0, 30.0, start_ta + 40)]
p = plot(e_ta10; ch = "Fp1", n_epochs = 3, time_axis = :clock, gui = false)
@test tick_labels(p) ==
      ["23:00:00", "23:00:05", "23:00:10", "23:00:15", "23:01:00", "23:01:05"]
@test plot(e_ta10, e_ta10; ch = "Fp1", time_axis = :hms, gui = false) isa GLMakie.Figure
# not known: start time, onsets, several recordings
e_no = deepcopy(e_ta)
e_no.header.recording[:recording_time] = ""
@test_throws ArgumentError plot(e_no; ch = "Fp1", time_axis = :clock, gui = false)
@test plot(e_no; ch = "Fp1", time_axis = :hms, gui = false) isa GLMakie.Figure
e_ta10.epochs.source[3] = "other"
@test_throws ArgumentError plot(e_ta10; ch = "Fp1", time_axis = :clock, gui = false)
@test_throws ArgumentError plot(e_ta; ch = "Fp1", time_axis = :x, gui = false)
# interactive: the times are updated after the beginning of the signal is deleted (two clicks, d)
e_del = deepcopy(e_ta)
wnd = @async plot(e_del; ch = ["Fp1", "Fp2"], seg = (0, 10), time_axis = :clock)
timedwait(60) do
    scr = GLMakie.Makie.getscreen(GLMakie.current_figure().scene)
    return istaskdone(wnd) || !isnothing(scr)
end
fig = GLMakie.current_figure()
sleep(1)
for x in (0.001, 0.5)
    vp = axes_of(fig)[1].scene.viewport[]
    GLMakie.events(fig).mouseposition[] =
        (vp.origin[1] + x * vp.widths[1], vp.origin[2] + 0.5 * vp.widths[2])
    GLMakie.events(fig).mousebutton[] =
        GLMakie.Makie.MouseButtonEvent(GLMakie.Mouse.left, GLMakie.Mouse.press)
end
GLMakie.events(fig).keyboardbutton[] =
    GLMakie.Makie.KeyEvent(GLMakie.Keyboard.d, GLMakie.Keyboard.press)
@test signal_len(e_del) == signal_len(e_ta) - 5 * sr(e_ta) - 1
@test NA._time_parts(e_del, :clock)[1][3] ≈ start_ta + 5 atol = 0.01
@test tick_labels(fig)[[1, end]] == ["23:00:04", "23:00:13"]
close(GLMakie.Makie.getscreen(fig.scene))
@test isnothing(fetch(wnd))

@info "Test: plot_gfp() / plot_avg_stack() / plot_avg_topo()"
tg = collect(0.0:0.01:1.0)
g = sin.(2π .* tg) .^ 2
p = plot_gfp(tg, g; title = "GFP test", xlabel = "Time [ms]", ylabel = "GFP")
ax = axes_of(p)[1]
@test ax.title[] == "GFP test" && ax.xlabel[] == "Time [ms]"
@test any(d -> [q[2] for q in d] ≈ g, line_data(ax))
# time in seconds is displayed in milliseconds
@test any(d -> [q[1] for q in d] ≈ tg .* 1000, line_data(ax))
@test any(d -> [q[1] for q in d] ≈ tg .* 1000, line_data(axes_of(plot_avg(tg, g))[1]))
# response time (in milliseconds) between two samples is drawn at its time; outside the epoch it is not
rt_vl(p) = [
    only(v[1][]) for v in axes_of(p)[1].scene.plots if v isa VLines && v.linewidth[] == 1.5
]
@test rt_vl(plot_avg(tg, g; rt = 333)) == [333]
@test rt_vl(plot_gfp(tg, g; rt = 333)) == [333]
@test isempty(rt_vl(plot_avg(tg, g; rt = 2000)))
p = plot_avg_stack(tg, repeat(g', 3); rt = [333, 505, 2000])
@test sort([first(l[1][])[1] for l in axes_of(p)[1].scene.plots if l isa Lines]) ==
      [333, 505]
# row i of the matrix must be drawn at y = i (the row labelled clabels[i])
s_st = repeat([1.0, 2.0, 3.0], 1, length(tg))
p = plot_avg_stack(tg, s_st; clabels = ["a", "b", "c"])
@test p isa GLMakie.Figure
hm_st = only(filter(x -> x isa Heatmap, axes_of(p)[1].scene.plots))
@test hm_st[3][][1, :] == [1.0, 2.0, 3.0]
e_erp = average_epochs(e10)
ch_eeg = get_channel(e_erp; ch = get_channel(e_erp; type = "eeg"))
locs_e = e_erp.locs[NA._find_bylabel(e_erp.locs, labels(e_erp)[ch_eeg]), :]
p = plot_avg_topo(
    locs_e,
    e_erp.epoch_time,
    e_erp.data[ch_eeg, :, 1];
    clabels = labels(e_erp)[ch_eeg],
    gui = false,
)
# one trace per channel, placed at the channel locations
@test p isa GLMakie.Figure

@info "Test: plot_psd() / plot_spectrogram(): values under the mouse cursor"
ch_h = ["Fp1", "Fp2"]
db_h = "dB μV²/Hz"
hover_psd(n, f, v, u = db_h) = NA._hover_text(n, f, v, u; xunits = "Hz")
p_h, f_h = NA._psd(e10.data[1:2, :, 1]; fs = sr(e10), db = true)
@test isempty(hover_label(plot(psd(e10; ch = "Fp1"); ep = 1, gui = false)))
for frq in (:lin, :log)
    local kw = (; ep = 1, flim = (1, 40), frq = frq)
    local p = plot(psd(e10; ch = "Fp1"); kw...)
    for k in findall(in((1.0, 3.0, 10.0, 39.0)), f_h)
        @test hover_at(p, f_h[k], p_h[1, k]) == hover_psd("Fp1", f_h[k], p_h[1, k])
        # the marked point
        @test only(hover_label(p))[1][] ≈ [GLMakie.Point2f(f_h[k], p_h[1, k])]
    end
    # the text is on the side with more space, also on the log axis
    hover_at(p, 2, 0)
    @test only(hover_label(p)).text_align[][1] === :left
    hover_at(p, 30, 0)
    @test only(hover_label(p)).text_align[][1] === :right
    # the readout does not change the limits of the axis
    local p0 = plot(psd(e10; ch = "Fp1"); kw..., gui = false)
    GLMakie.Makie.update_state_before_display!(p0)
    @test NA._main_axis(p).finallimits[] == NA._main_axis(p0).finallimits[]
    local k = findfirst(==(10.0), f_h)
    p = plot(psd(e10; ch = ch_h); avg = true, kw...)
    for i = 1:2
        @test hover_at(p, 10, p_h[i, k]) == hover_psd(ch_h[i], 10.0, p_h[i, k])
    end
    m = sum(p_h[:, k]) / 2
    @test hover_at(p, 10, m) == hover_psd("average", 10.0, m)
    p = plot(psd(e10; ch = ch_h); ci95 = true, kw...)
    @test hover_at(p, 10, m) == hover_psd("mean", 10.0, m)
    # map of several channels: power averaged over time, the first channel is at the top
    p = plot(spectrogram(e10; ch = ch_h, method = :mt); kw...)
    local sm = NA._spectrogram(e10.data[1:2, :, 1]; fs = sr(e10), db = false, method = :mt)
    k = findfirst(==(10.0), sm.f)
    ps = NA.pow2db.(permutedims(dropdims(NA.mean(sm.p; dims = 2); dims = 2)))
    for i = 1:2
        @test hover_at(p, 10, 2.5 - i) == hover_psd(ch_h[i], 10.0, ps[i, k])
    end
end
# relative power: no units
p = plot(psd_rel(e10; ch = "Fp1"); ep = 1)
@test endswith(hover_at(p, 10, 0), r"10\.0 Hz\n[-0-9.e]+")
# spectrogram: frequency, time and power, linear and log frequency axis
sp_h = NA._spectrogram(e10.data[1, :, 1]; fs = sr(e10), db = false, method = :stft)
i_h, j_h = findfirst(==(10.0), sp_h.f), 20
hover_spec(v, u = db_h) = NA._hover_text("10.0 Hz", sp_h.t[j_h], v, u; xunits = "s")
for frq in (:lin, :log), db in (true, false)
    local p = plot(spectrogram(e10; ch = "Fp1"); ep = 1, flim = (1, 40), frq = frq, db = db)
    local v = db ? NA.pow2db(sp_h.p[i_h, j_h]) : sp_h.p[i_h, j_h]
    @test hover_at(p, sp_h.t[j_h], 10) == hover_spec(v, db ? db_h : "μV²/Hz")
end
# the value drawn: smoothed; nothing where the values are not drawn (threshold)
p = plot(spectrogram(e10; ch = "Fp1"); ep = 1, smooth = true)
v_h = NA.imfilter(NA.pow2db.(sp_h.p), NA.Kernel.gaussian(3))[i_h, j_h]
@test hover_at(p, sp_h.t[j_h], 10) == hover_spec(v_h)
v_h = NA.pow2db(sp_h.p[i_h, j_h])
for (thr, shown) in ((v_h - 1, true), (v_h + 1, false))
    local p =
        plot(spectrogram(e10; ch = "Fp1"); ep = 1, threshold = thr, threshold_type = :geq)
    @test !isnothing(hover_at(p, sp_h.t[j_h], 10)) == shown
end
# scaleogram: irregular frequencies, no units
p = plot(spectrogram(e10; ch = "Fp1", method = :cwt); ep = 1, flim = (1, 40))
@test occursin(r"^[0-9.]+ Hz\n5\.0 s\n-?[0-9.]+ dB$", hover_at(p, 5, 10))
@test isempty(hover_label(plot(spectrogram(e10; ch = "Fp1"); ep = 1, gui = false)))

@info "Test: plot_psd_3d() / plot_psd_topo() / plot_phs_3d() / plot_phs_topo() / plot_spectrogram_topo()"
pw, fw = NA._psd(e10.data[ch_eeg, :, 1]; fs = sr(e10))
ph_3d, fp_3d = NA._phs(e10.data[ch_eeg, :, 1]; fs = sr(e10))
p = plot_psd_3d(fw, pw; clabels = labels(e10)[ch_eeg])
@test p isa GLMakie.Figure
p = plot_psd_3d(fw, pw; clabels = labels(e10)[ch_eeg], db = false, flim = (0, 40))
@test p isa GLMakie.Figure
# log frequency scale: log10-transformed frequencies, ticks labeled in Hz
@test NA._log_freq_ticks(1, 40) ==
      (log10.([1.0, 2.0, 5.0, 10.0, 20.0]), ["1", "2", "5", "10", "20"])
@test NA._log_freq_ticks(0.5, 3)[2] == ["0.5", "1", "2"]
@test NA._log_freq_ticks(3, 9)[2] == ["3", "4", "5", "6", "7", "8", "9"]
@test_throws ArgumentError NA._log_freq_ticks(0, 40)
for (fun, ff, v) in ((plot_psd_3d, fw, pw), (plot_phs_3d, fp_3d, ph_3d)),
    variant in (:w, :s)

    local p = fun(ff, v; clabels = labels(e10)[ch_eeg], flim = (0, 40), frq = :log,
        variant = variant)
    local ax = only(filter(x -> x isa Axis3, p.content))
    local pl = ax.scene.plots[1]
    local x = variant === :w ? [pt[1] for pt in pl[1][]] : collect(pl[1][])
    @test minimum(x) ≈ log10(ff[2]) && maximum(x) ≈ log10(40)
    @test ax.xticks[] == NA._log_freq_ticks(ff[2], 40)
end
p = plot_psd_topo(locs_e, fw, pw; gui = false)
@test p isa GLMakie.Figure
ph, fp = NA._phs(e10.data[ch_eeg, :, 1]; fs = sr(e10))
p = plot_phs_3d(fp, ph; clabels = labels(e10)[ch_eeg])
@test p isa GLMakie.Figure
p = plot_phs_topo(locs_e, fp, ph; gui = false)
@test p isa GLMakie.Figure
sp = NA._spectrogram(
    e10.data[ch_eeg, :, 1];
    fs = sr(e10),
    method = :stft,
    db = false,
)
p = plot_spectrogram_topo(locs_e, sp.t, sp.f, sp.p; gui = false)
@test p isa GLMakie.Figure

@info "Test: plot_topo_grid()"
n_grid(p) = count(x -> x isa GLMakie.Makie.Scatter, axes_of(p)[1].scene.plots)
# any per-channel values over x: one small plot per channel
p = plot_topo_grid(locs_e, fw, pw; gui = false)
@test p isa GLMakie.Figure && n_grid(p) == length(ch_eeg)
p = plot_topo_grid(locs_e, fw[2:end], pw[:, 2:end]; xscale = :log, ylim = :channel,
    bad = [i == 1 for i in eachindex(ch_eeg)], cart = true, head = false, gui = false)
@test p isa GLMakie.Figure && n_grid(p) == length(ch_eeg)
@test plot_topo_grid(locs_e, fw, pw; ylim = (0, 1), gui = false) isa GLMakie.Figure
# any per-channel maps
p = plot_topo_grid(locs_e, sp.t, sp.f, sp.p; cb_title = "power", gui = false)
@test p isa GLMakie.Figure && n_grid(p) == length(ch_eeg)
@test plot_topo_grid(locs_e, sp.t, sp.f[2:end], sp.p[2:end, :, :]; yscale = :log,
    crange = :channel, mono = true, gui = false) isa GLMakie.Figure
# common range of the values; full plots of the channels
@test NA._topo_grid_range([1.0 2.0; 3.0 NaN], :common) == (1.0, 3.0)
@test isnothing(NA._topo_grid_range([1.0 2.0], :channel))
@test NA._topo_grid_range([1.0 2.0], (0, 5)) == (0.0, 5.0)

@info "Test: general plot types (_plot_lines, _plot_3d, _plot_tfmap, _polar_rays!)"
# lines: one channel; x-axis limits, log scale (x ≤ 0 truncated), y-axis limits
p = NA._plot_lines(fw, pw[1, :]; xlim = (0, 40), xaxis = :frq, xscale = :log,
    ylim = (0, 1), title = "t", wtitle = "w")
ax = axes_of(p)[1]
@test ax.title[] == "t" && ax.xscale[] == log10
@test first(only(line_data(ax)))[1] == fw[2] &&
      last(only(line_data(ax)))[1] == fw[vsearch(40, fw)]
@test NA._plot_lines(e10.epoch_time, e10.data[1, :, 1]; xaxis = :time) isa GLMakie.Figure
@test_throws ArgumentError NA._plot_lines(fw, pw[1, 1:10])
@test_throws ArgumentError NA._plot_lines(fw, pw[1, :]; xaxis = :angle)
@test_throws ArgumentError NA._plot_lines(fw, pw[1, :]; xscale = :ln)
# lines: several channels (one line per channel; average; mean and 95% CI)
p = NA._plot_lines(fw, pw[1:3, :]; clabels = ["a", "b", "c"], avg = true)
@test length(line_data(axes_of(p)[1])) == 4
p = NA._plot_lines(fw, pw[1:3, :]; bad = [true, false, false], exclude_bad = true,
    ci95 = true)
@test length(line_data(axes_of(p)[1])) == 1
@test_throws ArgumentError NA._plot_lines(fw, pw[1:3, :]; avg = true, ci95 = true)
@test_throws ArgumentError NA._plot_lines(fw, pw[1:3, :]; clabels = ["a"])
@test_throws ArgumentError NA._plot_lines(fw, pw[1:2, :]; bad = [true, true],
    exclude_bad = true)
# 3D
@test NA._plot_3d(fw, pw; variant = :s, xscale = :log, xlim = (0, 40)) isa GLMakie.Figure
@test_throws ArgumentError NA._plot_3d(fw, pw; variant = :x)
# time-frequency map: color range, thresholding
p = NA._plot_tfmap(sp.t, sp.f, sp.p[:, :, 1]; crange = (0, 1), cb_title = "p")
hm = only(filter(x -> x isa Heatmap, axes_of(p)[1].scene.plots))
@test collect(hm.colorrange[]) == [0, 1]
p = NA._plot_tfmap(sp.t, sp.f, sp.p[:, :, 1]; threshold = sort(vec(sp.p[:, :, 1]))[end ÷ 2],
    threshold_type = :g, smooth = true, yscale = :log, ylim = (0, 20))
@test p isa GLMakie.Figure
@test_throws ArgumentError NA._plot_tfmap(sp.t, sp.f[1:3], sp.p[:, :, 1])
# time-frequency map: outlined points
p = NA._plot_tfmap(sp.t, sp.f, sp.p[:, :, 1];
    mask = sp.p[:, :, 1] .> sort(vec(sp.p[:, :, 1]))[end ÷ 2], yscale = :log)
@test any(x -> x isa LineSegments, axes_of(p)[1].scene.plots)
@test_throws ArgumentError NA._plot_tfmap(sp.t, sp.f, sp.p[:, :, 1];
    mask = trues(2, 2))
# windows of a topographic series
w, pw_t = NA._topo_windows(collect(0.0:0.1:1.0); width = 0.5)
@test w == [(0.0, 0.5), (0.5, 1.0)] && pw_t == [1:5, 6:11]
w, pw_t = NA._topo_windows(collect(0.0:0.1:1.0); windows = [(0.2, 0.4)])
@test pw_t == [[3, 4]]
@test_throws ArgumentError NA._topo_windows(collect(0.0:0.1:1.0);
    windows = [(2, 3)])
@test_throws ArgumentError NA._plot_topo_series([("a", zeros(2, 2), (0, 1), "")],
    ["w1"], locs_ed)
# polar: one ray per phase, of the given lengths
pf = GLMakie.Figure()
pax = NA._polar_axis(pf[1, 1])
pl = NA._polar_rays!(pax, [0.0, π / 2]; r = [1.0, 0.5])
@test count(isnan, first.(pl[1][])) == 2
@test_throws ArgumentError NA._polar_rays!(pax, [0.0, π / 2]; r = [1.0])
# errors
@test_throws ArgumentError plot_topo_grid(locs_e[1:3, :], fw, pw; gui = false)
@test_throws ArgumentError plot_topo_grid(locs_e, fw[1:10], pw; gui = false)
@test_throws ArgumentError plot_topo_grid(locs_e, fw, pw; xscale = :log, gui = false)
@test_throws ArgumentError plot_topo_grid(locs_e, fw, pw; ylim = :all, gui = false)
@test_throws ArgumentError plot_topo_grid(locs_e, fw, pw; bad = [true], gui = false)
@test_throws ArgumentError plot_topo_grid(locs_e, sp.t, sp.f[1:3], sp.p; gui = false)
@test_throws ArgumentError plot_topo_grid(
    locs_e,
    sp.t,
    sp.f,
    sp.p;
    yscale = :log,
    gui = false,
)

@info "Test: plot_filter() helpers"
f = filter_create(;
    fprototype = :butterworth,
    ftype = :lp,
    cutoff = 30,
    fs = 256,
    order = 4,
)
fr = collect(0.0:1.0:128.0)
H = NA._filter_freqz(f, fr, 256)
@test H ≈ NA.DSP.freqresp(f, 2π .* fr ./ 256)
@test abs(H[1]) ≈ 1
g1, ph1, gd1 = NA._filter_response(f, fr, 256, :onepass)
g2, ph2, gd2 = NA._filter_response(f, fr, 256, :twopass)
# two-pass: squared magnitude (dB × 2), zero phase
@test g2 ≈ 2 .* g1
@test all(iszero, ph2)
@test g1[31] ≈ -3.01 atol = 0.02
# FIR (symmetric, N taps): constant group delay (N - 1) / 2
fir = filter_create(; fprototype = :fir, ftype = :lp, cutoff = 30, fs = 256, order = 51)
Hf = NA._filter_freqz(fir, fr, 256)
gd = NA._group_delay(Hf, fr, 256)
@test all(x -> isnan(x) || isapprox(x, 25; atol = 1e-3), gd[2:20])
@test NA._bw_effective(fir, :fir, 256, :hamming, false, nothing) ≈ 3.3 * 256 / 51
@test isnothing(NA._bw_effective(f, :butterworth, 256, :hamming, false, nothing))
@test NA._bw_effective(fir, :remez, 256, :hamming, false, 4) == 4
@test NA._fmt(1.234) == "1.23"
@test NA._fmt((1.0, 2.555)) == "(1.0, 2.56)"
@test NA._fmt(Float64[]) == "not reached"
ttl = NA._filter_title(f; fprototype = :butterworth, ftype = :lp, cutoff = 30,
    order = 4, bw = nothing,
    bw_eff = nothing, rp = nothing, rs = nothing, fs = 256, dir = :twopass,
    window = :hamming, custom_w = false, status = "")
@test occursin("Butterworth", ttl) && occursin("LP", ttl) && occursin("order: 4", ttl)
# short lines: the header must fit when the figure is scaled down
@test maximum(length, split(ttl, '\n')) <= 80
fig = GLMakie.Figure()
ax = NA._filter_axis(fig, (1, 1), "t", "Gain [dB]", (0, 128))
@test ax isa GLMakie.Axis && ax.ylabel[] == "Gain [dB]" && ax.xlabel[] == "Frequency [Hz]"

@info "Test: plot helpers (varia, locs)"
@test NA._ylims_padded([1.0, 4.0]) == (0, 6)
@test NA._ylims_padded([-2.0, 4.0]) == (-3, 6)
@test NA._passes_threshold(5, 3, :g)
@test !NA._passes_threshold(5, 3, :l)
@test NA._passes_threshold(3, 3, :eq)
@test NA._passes_threshold(3, 4, :neq)
@test NA._passes_threshold(3, 3, :geq) &&
      NA._passes_threshold(3, 3, :leq)
@test NA._passes_threshold(3, (1, 5), :in) &&
      !NA._passes_threshold(5, (1, 5), :bin)
fig = GLMakie.Figure()
ax = GLMakie.Axis(fig[1, 1])
GLMakie.current_axis!(ax)
n0 = length(ax.scene.plots)
NA._draw_connection!([0.0, 1.0], [0.0, 1.0], 1, 2, 0.5, 2.0, false, true)
@test length(ax.scene.plots) > n0
n0 = length(ax.scene.plots)
NA._draw_connection_label!((0.5, 0.5), 0.5, 8, false)
@test length(ax.scene.plots) > n0

@info "Test: plot_env()"
r = envelope(e10; ch = "Fp1")
p = plot_env(r.t, r.e[1, :, 1]; title = "env")
@test p isa GLMakie.Figure
ax = axes_of(p)[1]
@test ax.title[] == "env" && ax.xlabel[] == "Time [s]"
@test any(d -> [q[2] for q in d] ≈ r.e[1, :, 1], line_data(ax))
r = envelope(e10; ch = "Fp1", average = :mean, dims = 3)
p = plot_env(r.t, r.em[:, 1]; el = r.el[:, 1], eu = r.eu[:, 1])
# the mean and its 95% CI band
@test count(x -> x isa GLMakie.Band, axes_of(p)[1].scene.plots) == 1
@test_throws ArgumentError plot_env(r.t, r.em[1:10, 1])
@test_throws ArgumentError plot_env(r.t, r.em[:, 1]; el = r.el[:, 1])

@info "Test: plot_ispc() / plot_pli()"
r = ispc(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = 1, ep2 = 1)
p = plot_ispc(e10.epoch_time, e10.data[1, :, 1], e10.data[2, :, 1]; ispcv = r.ispcv[1],
    ispca = r.ispca[1],
    sd = r.sd[1, :, 1], phd = r.phd[1, :, 1], s1ph = r.s1ph[1, :, 1],
    s2ph = r.s2ph[1, :, 1], unit = "μV")
@test p isa GLMakie.Figure
# 4 time-course axes (signals, difference, phases, phase difference) + 2 polar axes
@test length(axes_of(p)) == 4
@test count(c -> c isa GLMakie.PolarAxis, p.content) == 2
@test axes_of(p)[1].ylabel[] == "Amplitude [μV]"
@test any(
    c ->
        c isa GLMakie.PolarAxis &&
        occursin("ISPC = $(round(r.ispcv[1]; digits = 2))", c.title[]),
    p.content,
)
r = pli(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = 1, ep2 = 1)
p = plot_pli(e10.epoch_time, e10.data[1, :, 1], e10.data[2, :, 1]; pv = r.pv[1],
    sd = r.sd[1, :, 1],
    phd = r.phd[1, :, 1], s1ph = r.s1ph[1, :, 1], s2ph = r.s2ph[1, :, 1])
@test any(
    c ->
        c isa GLMakie.PolarAxis &&
        occursin("PLI = $(round(r.pv[1]; digits = 2))", c.title[]),
    p.content,
)
@test_throws ArgumentError plot_pli(e10.epoch_time, e10.data[1, 1:10, 1], e10.data[2, :, 1];
    pv = r.pv[1],
    sd = r.sd[1, :, 1], phd = r.phd[1, :, 1], s1ph = r.s1ph[1, :, 1], s2ph = r.s2ph[
    1,
    :,
    1,
])

@info "Test: plot_pac()"
r = pac(e10, e10; ch1 = "Fp1", ch2 = "Fp1", ep1 = 1, ep2 = 1, flo = (4, 8), fhi = (20, 40))
p = plot_pac(r.bins, r.pacd[1, :, 1]; pacv = r.pacv[1], paca = r.paca[1])
@test p isa GLMakie.Figure
@test any(c -> c isa GLMakie.PolarAxis && occursin("MI = ", c.title[]), p.content)
@test any(c -> c isa GLMakie.Axis && c.xticks[] == -180:90:180, p.content)
kw_p = (; flo = (4, 8), fhi = (20, 40))
p = plot(pac(e10; ch = "Fp1", kw_p..., method = :mvl); ep = 1:3, mono = true)
@test any(c -> c isa GLMakie.PolarAxis && occursin("MVL = ", c.title[]), p.content)
@test any(
    c -> c isa GLMakie.Label && occursin("channel Fp1\n[average of 3 epochs]", c.text[]),
    p.content,
)
p = plot(pac(e10, e10; ch1 = "Fp1", ch2 = "O1", kw_p...); ep = 1, title = "x")
@test any(c -> c isa GLMakie.Label && c.text[] == "x", p.content)
@test_throws ArgumentError plot_pac(r.bins, r.pacd[1, 1:5, 1]; pacv = 0.1, paca = 0.0)
@test_throws ArgumentError plot_pac(e10; ch = ["Fp1", "Fp2"], flo = (4, 8), fhi = (20, 40))

@info "Test: plot_itpc() / plot_itpc_spec() / plot_itpc_frq()"
r = itpc(e10; ch = "Fp1", t = 256)
p = plot_itpc(r.itpcph[1, :]; itpcv = r.itpcv[1], itpca = r.itpca[1])
@test p isa GLMakie.Figure
@test any(
    c ->
        c isa GLMakie.PolarAxis &&
        occursin("ITPC = $(round(r.itpcv[1]; digits = 2))", c.title[]),
    p.content,
)
p = plot_itpc(r.itpcph[1, :]; itpcv = r.itpcz[1], itpca = r.itpca[1], label = "ITPCz")
@test any(c -> c isa GLMakie.PolarAxis && occursin("ITPCz", c.title[]), p.content)
@test_throws ArgumentError plot_itpc(Float64[]; itpcv = 0.5, itpca = 0.0)
r = itpc_spec(e10; ch = "Fp1", flim = (2, 20), nfrq = 10)
p = plot_itpc_spec(e10.epoch_time, r.f, r.itpcs)
@test p isa GLMakie.Figure
p = plot_itpc_frq(e10.epoch_time, r.itpcs[5, :]; title = "ITPC at $(r.f[5]) Hz")
ax = axes_of(p)[1]
@test ax.title[] == "ITPC at $(r.f[5]) Hz"
@test any(d -> [q[2] for q in d] ≈ r.itpcs[5, :], line_data(ax))
@test_throws ArgumentError plot_itpc_frq(e10.epoch_time, r.itpcs[5, 1:10])

@info "Test: plot_itpc_topo()"
it_ch = ["Fp1", "Fp2", "Cz", "O1", "O2"]
it_locs = e10.locs[[findfirst(==(c), e10.locs.label) for c in it_ch], :]
it_s = cat(
    (itpc_spec(e10; ch = c, flim = (2, 20), nfrq = 5).itpcs for c in it_ch)...;
    dims = 3,
)
# ITPC over time at one frequency: (channels, time points)
p = plot_itpc_topo(it_locs, e10.epoch_time, permutedims(it_s[3, :, :]); gui = false)
@test p isa GLMakie.Figure
@test count(x -> x isa GLMakie.Makie.Scatter, axes_of(p)[1].scene.plots) == length(it_ch)
p = plot_itpc_topo(it_locs, e10.epoch_time, 10 .* permutedims(it_s[3, :, :]);
    ylabel = "ITPCz", cart = true, head = false, gui = false)
@test p isa GLMakie.Figure
# time-frequency maps: (frequencies, time points, channels)
it_f = itpc_spec(e10; ch = "Fp1", flim = (2, 20), nfrq = 5).f
p = plot_itpc_topo(it_locs, e10.epoch_time, it_f, it_s; gui = false)
@test p isa GLMakie.Figure
p = plot_itpc_topo(
    it_locs,
    e10.epoch_time,
    it_f,
    it_s;
    flim = (5, 20),
    frq = :log,
    mono = true,
    gui = false,
)
@test p isa GLMakie.Figure
@test_throws ArgumentError plot_itpc_topo(
    it_locs[1:4, :],
    e10.epoch_time,
    permutedims(it_s[3, :, :]),
)
@test_throws ArgumentError plot_itpc_topo(
    it_locs,
    e10.epoch_time[1:10],
    permutedims(it_s[3, :, :]),
)
@test_throws ArgumentError plot_itpc_topo(it_locs, e10.epoch_time, it_f[1:4], it_s)
@test_throws ArgumentError plot_itpc_topo(it_locs, e10.epoch_time, it_f, it_s; frq = :ln)

@info "Test: plot_itpc(obj)"
# ITPC at one frequency: the row of the ITPC spectrogram at this frequency
it_r = itpc_spec(e10; ch = "Fp1", flim = (2, 20), nfrq = 5)
# the number of wavelet cycles of this row (ncyc = (3, 10) over flim)
it_nc = NA._itpc_ncyc(it_r.f[3], (3, 10); flim = (it_r.f[1], it_r.f[end]))
@test NA._itpc_frq(e10, get_channel(e10; ch = "Fp1")[1], it_r.f[3]; ncyc = it_nc).itpcv ≈
      it_r.itpcs[3, :]
p = plot(itpc(e10; ch = "Fp1", t = 2))
@test any(c -> c isa GLMakie.PolarAxis && occursin("ITPC = ", c.title[]), p.content)
p = plot(itpc(e10; ch = "Fp1", t = 2); value = :itpcz)
@test any(c -> c isa GLMakie.PolarAxis && occursin("ITPCz = ", c.title[]), p.content)
p = plot(itpc_spec(e10; ch = "Fp1", flim = (2, 20), nfrq = 5))
@test p isa GLMakie.Figure
p = plot(itpc_spec(e10; ch = "Fp1", flim = (2, 20), nfrq = 5); f = it_r.f[3])
@test any(d -> [q[2] for q in d] ≈ it_r.itpcs[3, :], line_data(axes_of(p)[1]))
@test axes_of(p)[1].title[] == "ITPC at $(it_r.f[3]) Hz, channel Fp1"
p = plot(
    itpc_spec(e10; ch = it_ch, flim = (2, 20), nfrq = 5);
    type = :topo,
    f = 10,
    gui = false,
)
@test p isa GLMakie.Figure
@test count(x -> x isa GLMakie.Makie.Scatter, axes_of(p)[1].scene.plots) == length(it_ch)
p = plot(
    itpc_spec(e10; ch = it_ch, flim = (2, 20), nfrq = 3);
    type = :topo,
    gui = false,
    value = :itpcz,
)
@test p isa GLMakie.Figure
@test_throws ArgumentError plot(it_r; f = 1000)
@test_throws ArgumentError plot(itpc(e10; ch = it_ch, t = 2))
@test_throws ArgumentError plot(it_r; type = :line)
@test_throws ArgumentError plot(it_r; value = :x)
@test_throws ArgumentError plot(itpc(eeg; ch = "Fp1", t = 2))

@info "Test: object-level plots of measures (plot_*(obj))"
@test plot(eros(e10; ch = "Fp1"); tm = 1000) isa GLMakie.Figure
@test plot(eros(average_epochs(e10); ch = "Fp1", method = :mt); flim = (0, 40)) isa
      GLMakie.Figure
@test plot(erop(e10; ch = "Fp1"); flim = (0, 40), frq = :log) isa GLMakie.Figure
@test plot_imf(e10; ch = "Fp1", ep = 2, max_imf = 4) isa GLMakie.Figure
p = plot_fi(e10; ch = "Fp1", ep = 2)
@test any(
    d -> [q[2] for q in d] ≈ frqinst(e10; ch = "Fp1")[1, :, 2],
    line_data(axes_of(p)[1]),
)
@test plot_dwc(e10; ch = "Fp1", l = 3) isa GLMakie.Figure
for tp in (:amp, :pow, :spec, :hilbert)
    @test plot_env(e10; ch = "Fp1", type = tp) isa GLMakie.Figure
end
p = plot_env(e10; ch = "Fp1", ep = 3)
@test any(
    d -> [q[2] for q in d] ≈ envelope(e10; ch = "Fp1").e[1, :, 3],
    line_data(axes_of(p)[1]),
)
@test occursin("[epoch: 3]", axes_of(p)[1].title[])
p = plot_ispc(e10; ch1 = "Fp1", ch2 = "Fp2", ep = 2)
r = ispc(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = 2, ep2 = 2)
@test any(
    c ->
        c isa GLMakie.PolarAxis &&
        occursin("ISPC = $(round(r.ispcv[1]; digits = 2))", c.title[]),
    p.content,
)
p = plot_pli(e10; ch1 = "Fp1", ch2 = "Fp2")
@test count(c -> c isa GLMakie.PolarAxis, p.content) == 2
@test plot(coherence(e10, e10; ch1 = "Fp1", ch2 = "Fp2", flim = (0, 40))) isa GLMakie.Figure
p = plot(
    coherence(e10, e10; ch1 = ["Fp1", "F3"], ch2 = ["Fp2", "F4"], flim = (0, 40));
    value = :imcoh,
)
@test p isa GLMakie.Figure
@test plot(granger(e10; ch = ["Fp1", "Fp2", "C3"], order = 2)) isa GLMakie.Figure
@test plot(granger_spectral(e10; ch = ["Fp1", "Fp2"], order = 2, nfrq = 32)) isa
      GLMakie.Figure
p = plot(acor(e10; ch = "Fp1"); ep = 2, negative = true)
@test any(
    d -> [q[2] for q in d] ≈ acor(e10; ch = "Fp1").autocor[1, :, 2],
    line_data(axes_of(p)[1]),
)
p = plot(xcov(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = 3, ep2 = 3))
@test any(
    d ->
        [q[2] for q in d] ≈
        xcov(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = 3, ep2 = 3).xc[1, :, 1],
    line_data(axes_of(p)[1]),
)
@test occursin("[epoch: 3]", axes_of(p)[1].title[])
@test plot_connectivity_circle(e10; ch = "eeg", ep = 2) isa GLMakie.Figure
p = plot_connectivity_circle(e10; ch = "eeg", groups = :region, cmap = :viridis)
@test only(x for x in p.content if x isa GLMakie.Colorbar).label[] == "PLI"
@test plot_connectivity_circle(
    e10;
    ch = ["Fp1", "Fp2", "C3"],
    measure = :ispc,
    threshold = 0.5,
    threshold_type = :g,
) isa GLMakie.Figure
# errors: several channels where one is required, wrong types and epochs
@test_throws ArgumentError plot(eros(e10; ch = "eeg"))
@test_throws ArgumentError plot_env(e10; ch = "Fp1", type = :x)
@test_throws ArgumentError plot_fi(e10; ch = "Fp1", ep = 100)
@test_throws ArgumentError plot_ispc(e10; ch1 = "eeg", ch2 = "Fp2")
@test_throws ArgumentError plot(coherence(e10, e10; ch1 = "Fp1", ch2 = "Fp2"); value = :x)
@test_throws ArgumentError plot(granger(e10; ch = "Fp1"))
@test_throws ArgumentError plot_connectivity_circle(e10; ch = "Fp1")
@test_throws ArgumentError plot_connectivity_circle(e10; ch = "eeg", measure = :x)

@info "Test: values under the mouse cursor (other plots)"
# without `gui` there is no readout
@test NA._hover_names(["a", "b"]) == ["a", "b"]
@test NA._hover_names(["a", "b"]; avg = true) == ["a", "b", "average"]
@test NA._hover_names(["a", "b"]; ci95 = true) == ["mean"]
k_h = 300
t_h = e10.epoch_time[k_h]
t_txt = NA._hover_pos(t_h, "s")
# matrices: rows and columns are not swapped
m_h = [1.0 2.0 3.0; 4.0 5.0 6.0; 7.0 8.0 9.0]
kw_h = (; xlabels = ["x1", "x2", "x3"], ylabels = ["y1", "y2", "y3"], cb_title = "r [a.u.]")
p = plot_matrix(m_h; kw_h...)
@test all(hover_at(p, j, i) == "y$i\nx$j\n$(Int(m_h[i, j])) a.u." for i = 1:3, j = 1:3)
@test no_hover(plot_matrix(m_h; kw_h..., gui = false))
p = plot_heatmap([1.0 2.0; 3.0 4.0; 5.0 NaN]; x = [10, 20], y = [1, 2, 3])
@test hover_at(p, 20, 2) == "2.0\n20.0\n4"
@test isnothing(hover_at(p, 20, 3))
p = plot(granger(e10; ch = ["Fp1", "Fp2", "C3"], order = 2))
g_h = granger(e10; ch = ["Fp1", "Fp2", "C3"], order = 2)
gc_h = ndims(g_h.gc) == 3 ? NA.Statistics.mean(g_h.gc; dims = 3)[:, :, 1] : g_h.gc
@test hover_at(p, 3, 1) == "from Fp1\nto C3\n$(round(gc_h[1, 3]; sigdigits = 4))"
@test hover_at(p, 1, 3) == "from C3\nto Fp1\n$(round(gc_h[3, 1]; sigdigits = 4))"
p = plot(granger_spectral(e10; ch = ["Fp1", "Fp2"], order = 2, nfrq = 32))
@test startswith(hover_at(p, 40, 0; ax = NA._axes(p)[2]), "Fp1 → Fp2\n")
@test startswith(hover_at(p, 40, 0; ax = NA._axes(p)[3]), "Fp2 → Fp1\n")
# lines
t_ci = collect(0:0.1:1)
p = plot_ci(t_ci, t_ci .- 1, t_ci .+ 1, t_ci)
@test hover_at(p, 0.5, 0.9) == "mean\n0.5\n0.5"
p = plot_fi(e10; ch = "Fp1", ep = 2)
v_h = frqinst(e10; ch = "Fp1")[1, k_h, 2]
@test hover_at(p, t_h, NA.Statistics.mean(NA._axes(p)[1].yaxis.tickvalues[])) ==
      NA._hover_text("Fp1", t_txt, v_h, "Hz")
@test no_hover(plot_fi(e10; ch = "Fp1", ep = 2, gui = false))
p = plot_env(e10; ch = "Fp1", ep = 3)
v_h = envelope(e10; ch = "Fp1").e[1, k_h, 3]
@test hover_at(p, t_h, v_h) == NA._hover_text("Fp1", t_txt, v_h, "μV")
# (the power envelope is linear, not in dB)
p = plot_env(e10; ch = "Fp1", ep = 3, type = :pow)
r = envelope(e10; ch = "Fp1", type = :pow)
@test hover_at(p, r.f[11], r.e[1, 11, 3]) ==
      NA._hover_text("Fp1", r.f[11], r.e[1, 11, 3], "μV²/Hz"; xunits = "Hz")
p = plot(acor(e10; ch = "Fp1"); ep = 2, negative = true)
r = acor(e10; ch = "Fp1")
v_h = r.autocor[1, end ÷ 2 + 5, 2]
@test hover_at(p, 1000 * r.lags[end ÷ 2 + 5], v_h) ==
      NA._hover_text("Fp1", NA._hover_pos(1000 * r.lags[end ÷ 2 + 5], "ms"), v_h, "")
@test startswith(
    hover_at(plot(xcor(e10, e10; ch1 = "Fp1", ch2 = "Fp2")), 0, 0),
    "Fp1–Fp2\n0.0 ms",
)
p = plot(acor(e10; ch = ["Fz", "O2"]); xlim = 0.2, markers = [:acw50, :acw0])
@test occursin(r"^(Fz|O2)\n0\.0 ms\n1$", hover_at(p, 0, 1))
@test no_hover(plot(acor(e10; ch = "Fz"); gui = false, markers = [:acw50, :acw0]))
p = plot(coherence(e10, e10; ch1 = "Fp1", ch2 = "Fp2", flim = (1, 40)); frq = :log)
@test occursin(r"^Fp1–Fp2\n10\.0 Hz\n0\.\d+$", hover_at(p, 10, 0.5))
p = plot(
    coherence(e10, e10; ch1 = ["Fp1", "F3"], ch2 = ["Fp2", "F4"], flim = (0, 40));
    avg = true,
)
@test hover_at(p, 10, 0) != hover_at(p, 10, 1)
@test all(startswith(r"Fp1–Fp2|F3–F4|average"), (hover_at(p, 10, 0), hover_at(p, 10, 1)))
p = plot(phs(e10; ch = "Fp1"); ep = 1)
@test occursin(r"^Fp1\n10\.0 Hz\n.+ rad$", hover_at(p, 10, 0))
p = plot(phs(e10; ch = ["Fp1", "Fp2"]); ep = 1, ci95 = true)
@test startswith(hover_at(p, 10, 0), "mean\n10.0 Hz\n")
p = plot(itpc_spec(e10; ch = "Fp1", flim = (2, 20), nfrq = 5); f = it_r.f[3])
@test hover_at(p, t_h, it_r.itpcs[3, k_h]) ==
      NA._hover_text("Fp1", t_txt, it_r.itpcs[3, k_h], "")
# several axes: signals and phases with their differences, components
for p in (plot_ispc(e10; ch1 = "Fp1", ch2 = "Fp2"), plot_pli(e10; ch1 = "Fp1", ch2 = "Fp2"))
    ax = NA._axes(p)
    v1, v2 = e10.data[1:2, k_h, 1]
    @test length(ax) == 4
    @test hover_at(p, t_h, v1; ax = ax[1]) == NA._hover_text("Fp1", t_txt, v1, "μV")
    @test hover_at(p, t_h, v2; ax = ax[1]) == NA._hover_text("Fp2", t_txt, v2, "μV")
    d12 = parse(Float64, split(hover_at(p, t_h, 0; ax = ax[2]))[4])
    @test abs(d12) ≈ abs(v1 - v2) rtol = 1e-3
    @test startswith(hover_at(p, t_h, 0; ax = ax[4]), "difference\n$t_txt\n")
end
p = plot_imf(e10; ch = "Fp1", ep = 2, max_imf = 3)
@test all(ax -> length(hover_label(ax)) == 1, NA._axes(p))
@test no_hover(plot_imf(e10; ch = "Fp1", ep = 2, max_imf = 3, gui = false))
p = plot_dwc(e10; ch = "Fp1", l = 2)
@test all(ax -> length(hover_label(ax)) == 1, NA._axes(p))
v_h = e10.data[1, k_h, 1]
@test hover_at(p, t_h, v_h; ax = NA._axes(p)[end]) ==
      NA._hover_text("Fp1", t_txt, v_h, "μV")
# frequencies × time
p = plot(itpc_spec(e10; ch = "Fp1", flim = (2, 20), nfrq = 5))
@test hover_at(p, t_h, it_r.f[3]) ==
      NA._hover_text(NA._hover_pos(it_r.f[3], "Hz"), t_txt, it_r.itpcs[3, k_h], "")
for frq in (:lin, :log)
    local p
    p = plot(eros(e10; ch = "Fp1"); tm = 1000, flim = (1, 40), frq = frq)
    @test occursin(r"^10\.0 Hz\n.+ ms\n.+ dB μV²/Hz$", hover_at(p, 5000, 10))
    p = plot(erop(e10; ch = "Fp1"); flim = (1, 40), frq = frq)
    @test occursin(r"^Fp1\n10\.0 Hz\n.+ dB μV²/Hz$", hover_at(p, 10, 0))
end
@test no_hover(plot(eros(e10; ch = "Fp1"); gui = false))
@test no_hover(plot(erop(e10; ch = "Fp1"); gui = false))
p = plot(erds(ed; ch = "Fp1", flim = (8, 12), bl = (-4, -1)))
@test occursin(r"^Fp1\n1000\.0 ms\n-.+ %$", hover_at(p, 1000, -50))
p = plot(erds_tf(ed; ch = "Fp1", bl = (-4, -1), flim = (2, 30)); frq = :log)
@test occursin(r"^10\.0 Hz\n1000\.0 ms\n-.+ %$", hover_at(p, 1000, 10))
# electrodes: the nearest one, at most 20 pixels from the cursor
d_h = collect(1.0:length(ch_eeg))
l_h = labels(e10)[get_channel(e10; ch = "eeg")]
p = plot(e10, :topo; ch = "eeg", data = d_h, nmethod = :none, cb_title = "E [V/m]")
xy_h = NA._topo_grid_xy(NA._locs_unit(e10.locs), false)
for i in (1, 10, 19)
    j = findfirst(==(l_h[i]), e10.locs.label)
    @test hover_at(p, xy_h[1][j], xy_h[2][j]) == "$(l_h[i])\n$(Int(d_h[i])) V/m"
    @test isnothing(hover_at(p, xy_h[1][j] + 0.09, xy_h[2][j]))
end
@test no_hover(plot(e10, :topo; ch = "eeg", tpos = 0, gui = false))
# (pairs of gradiometers: name and amplitude of the pair)
p = plot(m_g, :topo; ch = "grad", data = g_v[:, 1], slabels = false)
r = NA._topo_grad_pairs(g_l, g_v[:, 1], trues(204))
# (the last marker is that of the readout)
xy_h = [q[1][][1] for q in NA._main_axis(p).scene.plots if q isa GLMakie.Scatter][1:102]
@test sort([hover_at(p, q...) for q in xy_h]) ==
      sort(r.locs.label .* "\n" .* NA._hover_value.(r.values, ""))
@test no_hover(plot(e10, :topo; ch = "eeg", tpos = [0, 1], ps = :s))
# phase bins
kw_h = (; ch = "Fp1", flo = (4, 8), fhi = (20, 40))
p = plot(pac(e10; kw_h...); ep = 1)
r = pac(e10, e10; ch1 = "Fp1", ch2 = "Fp1", ep1 = 1, ep2 = 1, flo = (4, 8), fhi = (20, 40))
for i in (1, 5, 18)
    b = rad2deg(r.bins[i])
    @test hover_at(p, b, 0) ==
          NA._hover_text("Fp1", "$(round(b; digits = 1))°", r.pacd[1, i, 1], "")
end
r = pac(e10; kw_h..., ch = ["Fp1", "O1"])
@test startswith(hover_at(plot(r; ch = "Fp1", ch2 = "O1", ep = 1), 0, 0), "Fp1–O1\n")
@test no_hover(plot(r; ch = "Fp1", ep = 1, gui = false))
# electric field: 1/3² + 1/1² between the charges +1 (x = -2) and -1 (x = 2), at x = 1
p = plot_efield2d([1, -1], [-2.0, 2.0], [0.0, 0.0])
@test hover_at(p, 1, 0) == "field strength\nx: 1.0, y: 0.0\n1.111"
@test hover_at(p, -2, 0) == "charge\n+1"
@test hover_at(p, 2.05, 0) == "charge\n-1"
@test isnothing(hover_at(p, 6, 0))
@test no_hover(plot_efield2d([1, -1], [-2.0, 2.0], [0.0, 0.0]; gui = false))
p = plot_hb(n_hb; hbt = true)
@test occursin(r"^Hb[OR]\n10\.0 s\n", hover_at(p, 10, 0; ax = NA._axes(p)[1]))
# the data of the caller are not changed
s_h = rand(NA.Random.Xoshiro(1), 30, 21)
s_h0 = copy(s_h)
f_h, t_h = collect(1.0:30), collect(0:0.1:2)
plot_spectrogram(t_h, f_h, s_h)
@test s_h == s_h0
s_h = reshape(s_h, 30, 21, 1)
plot_eros(s_h, f_h, t_h; smooth = true)
@test vec(s_h) == vec(s_h0)

@info "Test: bad channels in plots (marked; excluded from averages, maps and GFP)"
e_bc = deepcopy(e10)
for c in ("Fp1", "O1")
    e_bc.header.recording[:bad_channel][get_channel(e_bc; ch = c)[1]] = true
end
plots_of(f) = reduce(vcat, [ax.scene.plots for ax in f.content if ax isa GLMakie.Axis])
n_scatter(f) = count(x -> x isa GLMakie.Makie.Scatter, plots_of(f))
# locations: all channels shown, bad channels marked (one more marker each)
@test n_scatter(plot(e_bc, :locs; ch = "eeg", gui = false)) ==
      n_scatter(plot(e10, :locs; ch = "eeg", gui = false)) + 2
# topographic map: bad channels marked; with exclude_bad_channels they are not interpolated
# (19 channels: 17 electrodes + 2 bad marks, or 19 electrodes + 2 bad marks)
kw_bc = (; ch = "eeg", tpos = 1, gui = false)
@test n_scatter(plot(e_bc, :topo; exclude_bad_channels = true, kw_bc...)) == 19
@test n_scatter(plot(e_bc, :topo; exclude_bad_channels = false, kw_bc...)) == 21
# ERP and PSD: bad traces labeled, the average without them
n_badlbl(f) = count(
    x -> x isa GLMakie.Makie.Lines && x.color[] == GLMakie.Makie.to_color(:lightgray),
    plots_of(f),
)
erp_bc = average_epochs(e_bc)
@test n_badlbl(
    plot(erp_bc; ch = "eeg", avg = true, exclude_bad_channels = true, gui = false),
) == 2
@test plot(
    erp_bc;
    ch = "eeg",
    type = :gfp,
    exclude_bad_channels = true,
    gui = false,
) isa GLMakie.Figure
@test plot(erp_bc; ch = "eeg", type = :topo, gui = false) isa GLMakie.Figure
@test n_badlbl(
    plot(
        psd(e_bc; ch = "eeg");
        ep = 1,
        avg = true,
        gui = false,
        exclude_bad_channels = true,
    ),
) == 2
# butterfly average: the scale bar is not changed by the selection of the averaged channels
# scale values: text plot in the figure scene (one string per row with a scale bar)
scale_txt(f) = [
    filter(!isempty, t.text[]) for
    t in f.scene.plots if t isa GLMakie.Makie.Text && occursin("μV", string(t.text[]))
]
eeg_bc = deepcopy(eeg)
eeg_bc.header.recording[:bad_channel] .= e_bc.header.recording[:bad_channel]
for o in (eeg_bc, e_bc)
    sbar = [
        scale_txt(
            NA.plot(o; ch = "eeg", type = :butterfly, avg = true,
                exclude_bad_channels = x, gui = false),
        ) for x in (false, true)
    ]
    @test sbar[1] == sbar[2] && parse(Float64, split(only(only(sbar[1])))[1]) > 0
end

@info "Test: cmap"
# value color maps of the plots: heatmaps, topographical maps, surfaces (a color map that is not a
# default of any of them)
cm = :viridis
heatmap_cmap(f) = [x.colormap[] for x in f.content[1].scene.plots if x isa GLMakie.Heatmap]
c_cm = corm(e10; ch = "eeg").cor[:, :, 1, 1]
@test heatmap_cmap(
    plot_matrix(
        c_cm;
        xlabels = labels(e10)[channels],
        ylabels = labels(e10)[channels],
        cmap = cm,
    ),
) == [cm]
@test plot(e10, :topo; ch = "eeg", tpos = 0, cmap = cm) isa GLMakie.Figure
@test plot(e10, :topo; ch = "eeg", tpos = [0, 0.5], ps = :s, cmap = cm) isa GLMakie.Figure
@test plot_icatopo(
    eeg_new;
    ch = "eeg",
    ic = ica_data.ic,
    ic_mw = ica_data.ic_mw,
    ic_idx = 2:3,
    tpos = 8.01,
    cmap = cm,
) isa GLMakie.Figure
@test plot_ica(
    eeg_new;
    ch = "eeg",
    ic = ica_data.ic,
    ic_mw = ica_data.ic_mw,
    cmap = cm,
    gui = false,
) isa GLMakie.Figure
@test plot(e10_erp; ch = ["Fp1", "Fp2"], type = :stack, cmap = cm, gui = false) isa
      GLMakie.Figure
@test plot(
    e10_erp;
    ch = "eeg",
    tm = [100, 250],
    tm_topo = true,
    cmap = cm,
    gui = false,
) isa GLMakie.Figure
@test plot(spectrogram(e10; ch = "Fp1"); ep = 1, cmap = cm, gui = false) isa GLMakie.Figure
@test plot(spectrogram(e10; ch = ["Fp1", "Fp2"]); ep = 1, cmap = cm, gui = false) isa
      GLMakie.Figure
@test plot(spectrogram(e10; ch = "eeg"); ep = 1, type = :topo, cmap = cm, gui = false) isa
      GLMakie.Figure
@test plot(psd(e10; ch = ["Fp1", "Fp2"]); ep = 1, type = :s3d, cmap = cm, gui = false) isa
      GLMakie.Figure
@test plot(phs(e10; ch = ["Fp1", "Fp2"]); ep = 1, type = :s3d, cmap = cm, gui = false) isa
      GLMakie.Figure
er_cm = eros(e10_erp; ch = "Fp1")
@test plot_eros(er_cm.s, er_cm.f, er_cm.t; cmap = cm) isa GLMakie.Figure
@test plot(mep_avg; ch = "MEP", type = :stack, cmap = cm, gui = false) isa
      GLMakie.Figure
@test heatmap_cmap(plot_granger(g_tmp; cmap = cm)) == [cm]
@test plot_efield2d([1, -1], [-2.0, 2.0], [0.0, 0.0]; cmap = cm) isa GLMakie.Figure

true

@info "Test: save file dialog"
# commands of the systems; the preferred program of the desktop first
sd_prog(; kwargs...) =
    [first(c.exec) for c in NA._save_dialog_cmds("/tmp/a b.png"; kwargs...)]
@test sd_prog(os = :linux, desktop = "KDE") == ["kdialog", "zenity"]
@test sd_prog(os = :linux, desktop = "ubuntu:GNOME") == ["zenity", "kdialog"]
@test sd_prog(os = :macos) == ["osascript"]
@test sd_prog(os = :windows) == ["powershell"]
@test "/tmp/a b.png" in
      NA._save_dialog_cmds("/tmp/a b.png"; os = :linux, desktop = "KDE")[1].exec
if !Sys.iswindows()
    sd_dir = mktempdir()
    sd_file = joinpath(sd_dir, "a b")
    sd_dialog(cmds...) = NA._save_dialog("x.png"; cmds = Cmd[cmds...])
    @test sd_dialog(`echo $sd_file.png`) == sd_file * ".png"
    @test sd_dialog(`echo $sd_file.PNG`) == sd_file * ".PNG"
    @test sd_dialog(`echo $sd_file`) == sd_file * ".png"
    @test sd_dialog(`echo`) == ""                               # cancelled
    @test isnothing(sd_dialog())                                # no program
    @test isnothing(sd_dialog(`no-such-program-na`, `false`))   # not installed, failed
    @test sd_dialog(`no-such-program-na`, `echo $sd_file`) == sd_file * ".png"
    sd_fig = plot(srf; gui = false)
    NA._save_figure(sd_fig; cmds = [`echo $sd_file`])
    @test isfile(sd_file * ".png")
    # the extension was added: the dialog did not ask about overwriting this file
    @test_throws ArgumentError sd_dialog(`echo $sd_file`)
    # no dialog: the proposed file
    NA._save_figure(sd_fig; path = joinpath(sd_dir, "c.png"), cmds = Cmd[])
    @test isfile(joinpath(sd_dir, "c.png"))
    # cancelled: nothing is saved
    NA._save_figure(sd_fig; path = joinpath(sd_dir, "d.png"), cmds = [`echo`])
    @test !isfile(joinpath(sd_dir, "d.png"))
end

@info "Test: _cell_edges(), _rbf_eval()"
@test NA._cell_edges(1:4) == (0.5, 4.5) && NA._cell_edges([0.0, 0.5, 1.0]) == (-0.25, 1.25)
# not equally spaced, decreasing, one point: heat map
@test all(isnothing, NA._cell_edges.(([1.0, 2.0, 4.0], [3.0, 2.0, 1.0], [1.0])))
# the splines pass through the data; grid (threads) and single points: the same values
let x = [0.0, 0.5, -0.4, 0.1, -0.6], y = [0.7, -0.2, 0.1, -0.5, -0.6],
    s = [1.0, -2.0, 3.0, 0.5, 2.0]

    for m in (:tp, :mq, :imq, :ga)
        itp = NA._interpolator(m, x, y, s)
        @test itp(x, y) ≈ s
        gx, gy = repeat(collect(-1:0.05:1), 41), repeat(collect(-1:0.05:1); inner = 41)
        @test itp(gx, gy)[1:7:end] == itp(gx[1:7:end], gy[1:7:end])
    end
end

@info "Test: outline of the significant regions of a map"
mc_seg(M; x = 1:size(M, 1), y = 1:size(M, 2)) = NA._mask_edges(x, y, M)
@test isempty(mc_seg(falses(3, 3)))
mc_m = falses(3, 3);
mc_m[2, 2] = true
mc_p = mc_seg(mc_m)
@test length(mc_p) == 8 &&
      Set(Tuple.(mc_p)) ==
      Set([(1.5f0, 1.5f0), (1.5f0, 2.5f0), (2.5f0, 1.5f0), (2.5f0, 2.5f0)])
# all cells: the border of the map, 4 segments
@test length(mc_seg(trues(4, 2))) == 8
@test extrema(first, mc_seg(trues(4, 2); x = [0, 1, 2, 3])) == (-0.5f0, 3.5f0)
# two cells that touch at a corner
@test length(mc_seg(Bool[1 0; 0 1])) == 2 * 6
