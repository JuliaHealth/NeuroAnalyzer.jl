# structures of the results of the analysis functions and their plots: plot(psd(obj)), etc.

using NeuroAnalyzer: GLMakie

eeg = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
load_locs!(
    eeg;
    file_name = joinpath(testfiles_path, "locs", "standard-10-20-cap19-elmiko.ced"),
)
c20 = crop(eeg; seg = (0, 20))
e4 = epoch(eeg; ep_len = 4)
keep_epoch!(e4; ep = 1:5)
edit!(e4, :channels; ch = "F3", bad = true)
a4 = average_epochs(e4)
axes_of(f) = [c for c in f.content if c isa GLMakie.Axis]
lines_of(ax) = [x for x in ax.scene.plots if x isa GLMakie.Lines]
title_of(f) = axes_of(f)[1].title[]
yvals(ax) = [[q[2] for q in l[1][]] for l in lines_of(ax)]
is_fig(f) = f isa GLMakie.Figure

@info "Test: structures of the results"
r = psd(e4; ch = "eeg", exclude_bad_channels = false)
@test r isa NA.SPECTRUM && r isa NA.RESULT
@test r.measure === :psd && r.labels == labels(e4)[get_channel(e4; ch = "eeg")]
@test r.labels[r.bad] == ["F3"] && all(==("eeg"), r.channel_type)
@test length(r.units) == size(r.p, 1) == 19 && size(r.p, 3) == 5
@test r.header[:epochs] == 5 && !r.header[:averaged] && r.header[:db] == false
# used as the named tuple of the values
p, f = r
@test p === r.p === r[:p] === r[1] && f === r.f === r[end]
@test keys(r) == (:p, :f) && haskey(r, :p) && !haskey(r, :x) && length(r) == 2
@test collect(pairs(r))[2] == (:f => f) && values(r) == NamedTuple(r) |> values
@test merge(r, (; x = 1)) == (; p, f, x = 1) && (; r...) == (; p, f)
@test :p in propertynames(r) && :labels in propertynames(r)
@test_throws Exception r.x
r2 = psd(e4; ch = "eeg", exclude_bad_channels = false)
@test r == r2 && isequal(r, r2) && hash(r) == hash(r2)
@test r != psd(e4; ch = "Cz")
@test deepcopy(r) == r
@test sprint(show, psd(e4; ch = "Cz")) == "NeuroAnalyzer.SPECTRUM (psd(), 1 channel)"
s = sprint(show, MIME"text/plain"(), r)
@test occursin("p: 19 × $(length(f)) × 5 Float64", s) && occursin("bad: F3", s)
@test occursin("f: $(length(f)) values, 0.0 to 128.0 Hz", s)
# the result is not changed by later changes of the object
e_x = deepcopy(e4)
r2 = psd(e_x; ch = "Cz")
edit!(e_x, :channels; ch = "Cz", name = "X")
@test r2.labels == ["Cz"] && "Cz" in r2.locs.label
# pairs of channels
r = coherence(e4, e4; ch1 = ["F3", "C3"], ch2 = ["F4", "C4"])
@test r isa NA.CONNECTIVITY && r.labels == ["F3–F4", "C3–C4"] && r.bad == [true, false]
@test occursin("2 pairs", sprint(show, r))

@info "Test: structures returned by the analysis functions"
kw1, kw2 = (; ch = "Cz"), (; ch1 = "Fz", ch2 = "Cz")
for (T, res) in (
    (NA.SPECTRUM, psd(e4; kw1...)), (NA.SPECTRUM, psd_rel(e4; kw1...)),
    (NA.SPECTRUM, phs(e4; kw1...)), (NA.SPECTRUM, snr(e4; kw1...)),
    (NA.SPECTRUM, erop(a4; kw1...)), (NA.SPECTRUM, hmspectrum(c20; kw1...)),
    (NA.SPECTROGRAM, spectrogram(e4; kw1...)), (NA.SPECTROGRAM, eros(a4; kw1...)),
    (NA.SPECTROGRAM, erds_tf(e4; kw1..., bl = (0, 1), flim = (2, 30))),
    (NA.SPECTROGRAM, itpc_spec(e4; kw1..., flim = (2, 30), nfrq = 5)),
    (NA.SPECTROGRAM, wcoherence(e4, e4; kw2..., flim = (2, 30))),
    (NA.TIMECOURSE, erds(e4; kw1..., bl = (0, 1), flim = (8, 13))),
    (NA.CORRELATION, acor(e4; kw1...)), (NA.CORRELATION, acov(e4; kw1...)),
    (NA.CORRELATION, pacor(e4; kw1...)), (NA.CORRELATION, xcor(e4, e4; kw2...)),
    (NA.CORRELATION, xcov(e4, e4; kw2...)), (NA.CONNECTIVITY, ispc(e4; ch = ["Fz", "Cz"])),
    (NA.CONNECTIVITY, granger(e4; ch = ["Fz", "Cz"], order = 2)),
    (NA.CONNECTIVITY, granger_spectral(e4; ch = ["Fz", "Cz"], order = 2)),
    (NA.CONNECTIVITY, transfer_entropy(keep_epoch(e4; ep = 1); ch = ["Fz", "Cz"])),
    (
        (NA.CONNECTIVITY, f(e4, e4; kw2...)) for f in
        (ispc, pli, plv, wpli, dpli, iplv, aecor, escor, mutual_information, corr, cosim,
            psa, psi)
    )...,
    (NA.PHASES, itpc(e4; kw1..., t = 1)),
)
    @test res isa T
    fig = plot(res; gui = false)
    @test is_fig(fig)
    @test occursin(string(res.measure), sprint(show, res))
end

@info "Test: plot(psd(obj))"
r = psd(e4; ch = ["Fz", "Cz", "Pz", "F3"], exclude_bad_channels = false)
# the labels are in the order of the rows (the order of the channels of the object)
i_cz = findfirst(==("Cz"), r.labels)
@test r.p[i_cz, :, :] ≈ psd(e4; ch = "Cz").p[1, :, :]
yv(fig, v) = any(y -> length(y) == length(v) && y ≈ v, yvals(axes_of(fig)[1]))
# epochs: one, several, all (the mean of the powers, then dB)
fig = plot(r; ch = "Cz", ep = 2, gui = false)
@test yv(fig, NA.pow2db.(r.p[i_cz, :, 2])) && occursin("[epoch: 2]", title_of(fig))
fig = plot(r; ch = "Cz", ep = 2:3, db = false, gui = false)
@test yv(fig, vec(NA.mean(r.p[i_cz, :, 2:3]; dims = 2)))
@test occursin("[average of 2 epochs]", title_of(fig))
m_db = NA.pow2db.(vec(NA.mean(r.p[i_cz, :, :]; dims = 2)))
@test yv(plot(r; ch = "Cz", gui = false), m_db)
# the same plot of the powers calculated in dB
r_db = psd(e4; ch = ["Fz", "Cz"], db = true)
@test yv(plot(r_db; ch = "Cz", gui = false), m_db)
@test yv(plot(r_db; ch = "Cz", db = false, gui = false), NA.db2pow.(m_db))
# units of the axis, continuous and averaged signals
@test occursin("[dB μV^2/Hz]", replace(axes_of(fig)[1].ylabel[], "²" => "^2")) == false
fig = plot(psd(c20; ch = "Cz"); gui = false)
@test occursin("dB", axes_of(fig)[1].ylabel[]) && occursin("[time window:", title_of(fig))
@test occursin("[averaged signal]", title_of(plot(psd(a4; ch = "Cz"); gui = false)))
# channels: names, types, regular expressions, all
n_lines(fig) = length(lines_of(axes_of(fig)[1]))
@test n_lines(plot(r; gui = false)) == n_lines(plot(r; ch = "eeg", gui = false))
@test n_lines(plot(r; ch = r"z$", gui = false)) == n_lines(plot(r; gui = false)) - 1
@test n_lines(plot(r; ch = ["Cz", "Pz"], gui = false)) ==
      n_lines(plot(r; ch = r"z$", gui = false)) - 1
for type in (:normal, :map, :w3d, :s3d, :topo)
    @test is_fig(plot(r; type, flim = (1, 40), gui = false))
end
@test_throws ArgumentError plot(r; ch = "O1")
@test_throws ArgumentError plot(r; ch = r"^X")
@test_throws ArgumentError plot(r; ep = 6)
@test_throws ArgumentError plot(r; ep = Int64[])
@test_throws ArgumentError plot(r; type = :x)
@test_throws ArgumentError plot(r; ch = "Cz", type = :w3d)
@test_throws ArgumentError plot(r; avg = true, ci95 = true)
@test_throws ArgumentError plot(r; flim = (0, 1000))
@test_throws ArgumentError plot(snr(e4; ch = "Cz"); ep = 1)
@test_throws ArgumentError plot(erop(a4; ch = "Cz"); type = :topo)
# Hilbert marginal spectrum: linear, as many powers are 0
fig = plot(hmspectrum(c20; ch = "Cz"); gui = false)
@test axes_of(fig)[1].ylabel[] == "Power"

@info "Test: plot(spectrogram(obj)), plot(itpc_spec(obj))"
r = spectrogram(e4; ch = ["Fz", "Cz", "Pz"])
for kw in ((; ch = "Cz"), (; ch = "Cz", ep = 2), (;), (; type = :topo))
    @test is_fig(plot(r; kw..., flim = (1, 40), gui = false))
end
@test_throws ArgumentError plot(r; type = :x)
# several channels: the same values as of each channel
r = itpc_spec(e4; ch = ["Fz", "Cz", "Pz"], flim = (2, 30), nfrq = 5)
@test size(r.itpcs) == (5, epoch_len(e4), 3) && length(r.t) == epoch_len(e4)
@test itpc_spec(e4; ch = "Cz", flim = (2, 30), nfrq = 5).itpcs ≈ r.itpcs[:, :, 2]
for kw in ((; ch = "Cz"), (; ch = "Cz", f = 10), (; type = :topo), (; type = :topo, f = 10))
    @test is_fig(plot(r; kw..., gui = false)) &&
          is_fig(plot(r; kw..., value = :itpcz, gui = false))
end
@test_throws ArgumentError plot(r; ch = "Cz", value = :x)

@info "Test: plot() of correlations and connectivity"
r = acor(e4; ch = ["Fz", "Cz"])
fig = plot(r; ch = "Cz", ep = 2, negative = true, gui = false)
@test yv(fig, r.autocor[2, :, 2])
@test is_fig(
    plot(r; markers = [:acw50, :acwe, :acw0], mono = true, leg = false, gui = false),
)
@test_throws ArgumentError plot(r; markers = [:x])
@test_throws ArgumentError plot(xcor(e4, e4; kw2...); markers = [:acw0])
r = ispc(e4; ch = ["Fz", "Cz", "Pz"])
# without a direction
@test axes_of(plot(r; gui = false))[1].xlabel[] == ""
@test is_fig(plot(r; ep = 2, values = false, gui = false))
# phase synchronization of the channels of one object
for (f, name) in
    (pli => "PLI", plv => "PLV", wpli => "wPLI", dpli => "dPLI", iplv => "iPLV")
    r = f(e4; ch = ["Fz", "Cz", "Pz"])
    @test r isa NA.CONNECTIVITY && r.measure === nameof(f) && r.labels == ["Fz", "Cz", "Pz"]
    @test size(first(r)) == (3, 3, nepochs(e4))
    ax = axes_of(plot(r; gui = false))[1]
    @test startswith(ax.title[], "$name\n") && ax.ylabel[] == (f === dpli ? "Leading" : "")
    @test first(x for x in ax.scene.plots if x isa GLMakie.Heatmap)[3][][1, 2] ≈
          NA.mean(first(r)[2, 1, :])
end
r = wpli(e4; ch = ["Fz", "Cz", "Pz"], across_epochs = true)
@test size(r.pv) == (3, 3, 1)
@test endswith(axes_of(plot(r; gui = false))[1].title[], "[across $(nepochs(e4)) epochs]")
# envelope correlation, mutual information, correlation and covariance
hm_of(fig) = first(x for x in axes_of(fig)[1].scene.plots if x isa GLMakie.Heatmap)
cb_of(fig) = first(x for x in fig.content if x isa GLMakie.Colorbar).label[]
for (f, field, name, unit) in (
    (aecor, :aec, "AEC", ""), (escor, :esc, "ESC", ""), (corm, :cor, "Correlation", ""),
    (mutual_information, :mi, "Mutual information", " [bits]"),
    (covm, :cov, "Covariance", " [μV²]"), (corr, :cor, "Correlation", ""),
    (cosim, :cs, "Cosine similarity", ""), (psa, :ps, "PSA", ""), (psi, :psi, "PSI", ""),
)
    local r, fig, v, hm
    r = f(e4; ch = ["Fz", "Cz", "Pz"])
    @test r isa NA.CONNECTIVITY && r.measure === nameof(f) && keys(r) == (field,)
    v = r[field]
    @test size(v) == (3, 3, nepochs(e4))
    fig = plot(r; ep = 2, gui = false)
    @test axes_of(fig)[1].title[] == "$name\n[epoch: 2]" && cb_of(fig) == name * unit
    hm = hm_of(fig)
    @test hm[3][][1, 2] ≈ v[2, 1, 2]
    # diagonal: variances, correlations and similarities of 1 only
    @test isnan(hm[3][][1, 1]) == !(f in (corm, covm, corr, cosim))
    # signed values: 0 in the middle of the colors
    f === mutual_information || @test hm.colorrange[][1] == -hm.colorrange[][2]
    @test axes_of(fig)[1].ylabel[] == (f === escor ? "Signal" : f === psi ? "From" : "")
    @test is_fig(plot(r; cmap = :turbo, values = false, mono = true))
end
@test hm_of(plot(corm(e4; ch = ["Fz", "Cz"]); gui = false)).colorrange[] == [-1, 1]
@test cb_of(plot(covm(e4; ch = ["Fz", "Cz"], norm = true); gui = false)) ==
      "Normalized covariance"
@test startswith(
    axes_of(
        plot(aecor(e4; ch = ["Fz", "Cz"], orthogonalize = true); gui = false),
    )[1].title[],
    "Orthogonalized AEC\n",
)
@test is_fig(plot(covm(e4; ch = "Fz"); gui = false))
# amplitude-amplitude coupling: bands on the axes, the diagonal: within the channel
let r = aac(e4; ch = ["Fz", "Cz"], flo = (4, 8), fhi = (15, 30))
    local fig = plot(r; gui = false)
    @test r isa NA.CONNECTIVITY && size(r.aacv) == (2, 2, nepochs(e4))
    @test axes_of(fig)[1].xlabel[] == "Amplitude, 15–30 Hz"
    @test axes_of(fig)[1].ylabel[] == "Amplitude, 4–8 Hz"
    @test hm_of(fig)[3][][1, 1] ≈ NA.mean(r.aacv[1, 1, :])
    r = aac(e4, e4; kw2..., flo = (4, 8), fhi = (15, 30))
    @test axes_of(plot(r; gui = false))[1].ylabel[] == "AAC"
end
# phase-phase coupling
let k = (; flo = (4, 8), fhi = (10, 14)), r = ppc(e4; ch = ["Fz", "Cz"], k...)
    local fig = plot(r; ep = 1, gui = false)
    @test r isa NA.CONNECTIVITY && keys(r) == (:ppcv, :ppca, :nm)
    @test axes_of(fig)[1].title[] == "PPC 1:2\n[epoch: 1]"
    @test axes_of(fig)[1].xlabel[] == "Phase, 10–14 Hz"
    @test hm_of(fig)[3][][1, 2] ≈ r.ppcv[2, 1, 1]
    r = ppc(e4; ch = ["Fz", "Cz"], k..., across_epochs = true, debiased = true)
    @test axes_of(plot(r; gui = false))[1].title[] ==
          "PPC 1:2, debiased\n[across $(nepochs(e4)) epochs]"
    @test axes_of(plot(ppc(e4, e4; kw2..., k...); gui = false))[1].ylabel[] == "PPC 1:2"
end
# phase-amplitude coupling: values of the pairs or phase bins of one pair
let k = (; flo = (4, 8), fhi = (20, 40)), r = pac(e4; ch = ["Fz", "Cz"], k...)
    local fig = plot(r; gui = false)
    ttl(f) = first(c for c in f.content if c isa GLMakie.Label).text[]
    ptl(f) = first(c for c in f.content if c isa GLMakie.PolarAxis).title[]
    @test r isa NA.CONNECTIVITY && keys(r) == (:pacv, :paca, :pacd, :bins)
    @test axes_of(fig)[1].title[] == "PAC (MI)\n[average of $(nepochs(e4)) epochs]"
    @test axes_of(fig)[1].ylabel[] == "Phase, 4–8 Hz"
    @test axes_of(fig)[1].xlabel[] == "Amplitude, 20–40 Hz"
    fig = plot(r; ch = "Fz", ep = 2)
    @test ttl(fig) == "PAC, 4–8 Hz × 20–40 Hz, channel Fz\n[epoch: 2]"
    @test ptl(fig) == "Preferred phase, MI = $(round(r.pacv[1, 1, 2]; digits = 3))"
    fig = plot(r; ch = "Fz", ch2 = "Cz", gui = false)
    @test occursin("phase: Fz, amplitude: Cz", ttl(fig))
    @test ptl(fig) == "Preferred phase, MI = $(round(NA.mean(r.pacv[1, 2, :]); digits = 3))"
    # one channel or one pair: phase bins
    local q = pac(e4, e4; ch1 = ["Fz", "Cz"], ch2 = ["Cz", "Cz"], k..., method = :mvl)
    @test axes_of(plot(q; gui = false))[1].ylabel[] == "PAC (MVL)"
    fig = plot(q; ch = "Fz–Cz", gui = false)
    @test occursin("phase: Fz, amplitude: Cz", ttl(fig)) &&
          startswith(ptl(fig), "Preferred")
    @test occursin("channel Cz", ttl(plot(pac(e4; ch = "Cz", k...); gui = false)))
    @test hm_of(plot(pac(e4; ch = "Cz", k...); type = :normal, gui = false)) isa
          GLMakie.Heatmap
    @test_throws ArgumentError plot(r; type = :x)
    @test_throws ArgumentError plot(r; type = :phase)
    @test_throws ArgumentError plot(r; type = :normal, ch = "Fz")
    @test_throws ArgumentError plot(r; ch = "Fz", values = false)
    @test_throws ArgumentError plot(q; ch = "Fz–Cz", ch2 = "Cz")
end
@test_throws ArgumentError plot(aecor(e4; ch = "Fz"))
let r = mutual_information(e4, e4; kw2...)
    @test axes_of(plot(r; gui = false))[1].ylabel[] == "Mutual information [bits]"
    @test r.mi ≈ mutual_information(e4, e4; kw2...).mi
end
r = coherence(e4, e4; ch1 = ["F3", "C3"], ch2 = ["F4", "C4"], flim = (1, 40))
for value in (:msc, :coh, :imcoh)
    @test is_fig(plot(r; value, avg = true, gui = false))
end
# negative values are within the axis
ax = axes_of(plot(r; value = :imcoh, gui = false))[1]
GLMakie.Makie.update_state_before_display!(ax.parent)
@test ax.finallimits[].origin[2] < minimum(r.imcoh)
@test_throws ArgumentError plot(r; value = :x)
# pairs have no locations
@test_throws ArgumentError NA._result_locs(r, [1])
r = pli(e4, e4; ch1 = ["F3", "C3"], ch2 = ["F4", "C4"])
@test is_fig(plot(r; ep = 1, gui = false)) && is_fig(plot(r; ch = "C3–C4", gui = false))
@test_throws ArgumentError plot(r; ep = 6)

@info "Test: plot(obj, element)"
for (k, kw) in (
    (:locs, (; ch = "eeg")), (:locs3d, (; ch = "eeg")), (:topo, (; ch = "eeg", tpos = 1)),
    (:topo3d, (; ch = "eeg", tpos = 1)),
)
    @test is_fig(plot(e4, k; kw..., gui = false))
end
add_marker!(c20; type = "stim", start = 1, len = 0, value = "x")
@test is_fig(plot(c20, :markers)) && is_fig(plot(c20, :markers; tlim = (0, 5)))
@test_throws ArgumentError plot(e4, :x)
