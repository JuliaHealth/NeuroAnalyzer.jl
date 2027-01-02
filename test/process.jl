using DataFrames
using Wavelets
using ContinuousWavelets
using LinearAlgebra: LinearAlgebra

@info "Initializing"
eeg = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
nirs = import_nirs(joinpath(testfiles_path, "nirs", "fnirs-test-nirs.nirs"))
meg = import_fiff(joinpath(testfiles_path, "meg", "meg-test-fiff.fif"))
e10 = epoch(eeg; ep_len = 10)
keep_epoch!(e10; ep = 1:10)
epoch!(meg; ep_len = 2)
keep_epoch!(meg; ep = 1:10)
load_locs!(
    e10;
    file_name = joinpath(testfiles_path, "locs", "standard-10-20-cap19-elmiko.ced"),
)
v = [1, 2, 3, 4, 5]
v1 = [1, 2, 3, 4, 5]
v2 = [6, 5, 4, 3, 2]
m = [1 2 3; 4 5 6]
m1 = [1 2 3; 4 5 6]
m2 = [7 6 5; 4 3 2]
a1 = ones(2, 3, 2)
a2 = zeros(2, 3, 2)

@info "Test: add_signal()"
@test NA._add_signal(v1, v2) == v1 + v2
x = rand(epoch_len(e10))
e10_tmp = add_signal(e10; ch = "Fp1", s = x)
e10_tmp.data[1, :, 1] == e10.data[1, :, 1] + x

@info "Test: cbp()"
@test length(NA._cbp(rand(100), fs = 10, frq = 4)) == 100
@test length(NA._cbp(rand(100), fs = 10, frq = 4, pad = 20)) == 100
# zero-phase, unit gain at frq (away from the edges)
x = cos.(2π * 4 .* (0:999) ./ 100)
@test NA._cbp(x, fs = 100, frq = 4)[300:700] ≈ x[300:700] atol = 0.05
e10_tmp = cbp(e10; ch = "all", frq = 4)
@test size(e10_tmp) == size(e10)

@info "Test: cwd()"
s = rand(100)
NA._log_off()
ct = NA._cwd(s; wt = wavelet(Morlet(π); β = 32, Q = 128))
NA._log_on()
@test size(ct) == (130, 100)
ct = NA.cwd(e10; ch = "Fp1", wt = wavelet(Morlet(π); β = 32, Q = 128));
@test size(ct) == (1, 131, 2560, 10)

@info "Test: icwd()"
# accurate reconstruction from complex coefficients
x = sin.(2π * 10 .* (0:1023) ./ 256) .+ 0.5 .* sin.(2π * 40 .* (0:1023) ./ 256)
r = icwd(NA._cwd(x; complex = true); type = :pd)
@test NA.norm(r .- x) / NA.norm(x) < 0.05
# artrem_cwd(): removing a band outside the signal leaves it (nearly) unchanged
r = NA._artrem_cwd(
    x,
    collect(0:1023) ./ 256;
    fs = 256,
    tseg = (1, 2),
    fseg = (60, 70),
)
@test NA.norm(r .- x) / NA.norm(x) < 0.02
# artrem_cwd(): the artifact is reconstructed and subtracted, the signal far from it is not changed
tb = collect(0:1023) ./ 256
xb = x .+ 5 .* exp.(-(tb .- 2) .^ 2 ./ (2 * 0.1^2))
r = NA._artrem_cwd(xb, tb; fs = 256, tseg = (1.5, 2.5), fseg = (0, 5))
far = (tb .< 1) .| (tb .> 3)
@test maximum(abs.(r[far] .- xb[far])) < 0.01
@test maximum(abs.(r .- x)) < 0.5
NA._log_off()
ct = NA._cwd(s; wt = wavelet(Morlet(π); β = 32, Q = 128))
s_new = icwd(ct; wt = wavelet(Morlet(π); β = 32, Q = 128), type = :nd)
@test length(s_new) == 100
s_new = icwd(ct; wt = wavelet(Morlet(π); β = 32, Q = 128), type = :pd)
@test length(s_new) == 100
s_new = icwd(ct; wt = wavelet(Morlet(π); β = 32, Q = 128), type = :df)
@test length(s_new) == 100
NA._log_on()

@info "Test: denoise(; method = :fft)"
s = rand(100)
s2, f = NA._denoise_fft(s)
@test length(s2) == 100
@test length(f) == 100
# the sign of the signal is kept (no bin exceeds the threshold → the signal is unchanged)
x = sin.(2π .* (1:100) ./ 10)
@test NA._denoise_fft(x; t = 1e10).s ≈ x
e10_tmp = denoise(e10; ch = "all", method = :fft)
@test size(e10_tmp) == size(e10)

@info "Test: denoise(; method = :dwd)"
s = NA._denoise_dwd(rand(100); wt = wavelet(WT.haar))
# :undersmooth keeps the lowest-frequency subspace (Haar: the means of 2^l samples)
dn_x = randn(NA.Random.Xoshiro(1), 64) .+ 5
dn_m(x) = vec(sum(reshape(x, 8, :); dims = 1)) ./ 8
dn_u = NA._denoise_dwd(dn_x; l = 3, smooth = :undersmooth)
dn_r = NA._denoise_dwd(dn_x; l = 3)
@test dn_m(dn_u) ≈ dn_m(dn_x)
@test !(dn_m(dn_r) ≈ dn_m(dn_x))
@test sum(abs2, dn_u .- 5) < sum(abs2, dn_x .- 5)
@test length(s) == 100
e10_tmp = denoise(e10; ch = "all", method = :dwd, wt = wavelet(WT.haar))
@test size(e10_tmp) == size(e10)

@info "Test: denoise(; method = :wien)"
s = NA._denoise_wien(a1; fs = 10)
@test size(s) == (2, 3, 2)
xw = randn(NA.Random.MersenneTwister(1), 3, 256, 2)
@test NA._denoise_wien(xw; fs = 256) == NA._denoise_wien(xw; fs = 256)
# a signal common to all channels is kept, independent noise is removed, and activity
# present in one channel only is attenuated
rng_w = NA.Random.MersenneTwister(2)
t_w = (0:2559) ./ 256
common_w = 10 .* sin.(2π * 10 .* t_w)
xw = zeros(8, 2560, 1)
for idx = 1:8
    xw[idx, :, 1] = common_w .+ 10 .* randn(rng_w, 2560)
end
xw[1, :, 1] .+= 10 .* sin.(2π * 6 .* t_w)
yw = NA._denoise_wien(xw; fs = 256)
@test sqrt(sum(abs2, yw[2, :, 1] .- common_w) / 2560) < 3
fw_in = abs.(NA.rfft(xw[1, :, 1]))
fw_out = abs.(NA.rfft(yw[1, :, 1]))
@test fw_out[61] / fw_in[61] < 0.1      # 6 Hz, channel 1 only
@test fw_out[101] / fw_in[101] > 0.9    # 10 Hz, all channels
# ref = :epochs: noisy trials of the same response
xe = zeros(1, 256, 30)
for idx = 1:30
    xe[1, :, idx] = common_w[1:256] .+ 10 .* randn(rng_w, 256)
end
ye = NA._denoise_wien(xe; fs = 256, ref = :epochs)
@test sqrt(sum(abs2, ye[1, :, 1] .- common_w[1:256]) / 256) <
      sqrt(sum(abs2, xe[1, :, 1] .- common_w[1:256]) / 256) / 2
@test_throws ArgumentError NA._denoise_wien(xw[1:1, :, :]; fs = 256)
@test_throws ArgumentError NA._denoise_wien(xw; fs = 256, ref = :epochs)
@test_throws ArgumentError NA._denoise_wien(xw; fs = 256, ref = :x)
@test_throws ArgumentError NA._denoise_wien(xw; fs = 256, fsmooth = -1)
e10_tmp = denoise(e10; ch = "all", method = :wien)
@test size(e10_tmp) == size(e10)
@test size(denoise(e10; ch = "all", method = :wien, ref = :epochs)) == size(e10)

@info "Test: derivative()"
@test NA._derivative(v1) == [0.5, 1.0, 1.0, 1.0, 0.5]
@test NA._derivative(a1) ==
      [0.0 0.0 0.0; 0.0 0.0 0.0;;; 0.0 0.0 0.0; 0.0 0.0 0.0]
e10_tmp = NA.derivative(e10; ch = "all")
@test size(e10_tmp) == size(e10)

@info "Test: detrend()"
@test round.(NA._detrend(v1)) == [0.0, 0.0, 0.0, 0.0, 0.0]
let s = e10.data[1, :, 1], A = hcat(1:length(s), ones(length(s)))
    @test NA._detrend(s) ≈ s .- A * (A \ s)
end
e10_tmp = detrend(e10; ch = "all", type = :ls)
@test size(e10_tmp) == size(e10)
e10_tmp = detrend(e10; ch = "all", type = :linear)
@test size(e10_tmp) == size(e10)
e10_tmp = detrend(e10; ch = "all", type = :constant)
@test size(e10_tmp) == size(e10)
e10_tmp = detrend(e10; ch = "all", type = :poly)
@test size(e10_tmp) == size(e10)
e10_tmp = detrend(e10; ch = "all", type = :loess)
@test size(e10_tmp) == size(e10)
# loess: the same trend as that of Loess.jl
s = cumsum(randn(NA.Random.Xoshiro(1), 500)) .+ 10
for n in (3, 10, 57, 500), f in (0.1, 0.35, 1.0)
    t = 1.0:n
    trend = NA.Loess.predict(NA.Loess.loess(t, s[1:n]; span = f), t)
    @test NA._detrend(s[1:n]; type = :loess, f = f) ≈ s[1:n] .- trend atol = 1e-8
end
# each channel and epoch separately
s = randn(NA.Random.Xoshiro(2), 3, 200, 4)
dt = NA._detrend(s; type = :loess, f = 0.4)
@test all(
    dt[ch, :, ep] ≈ NA._detrend(s[ch, :, ep]; type = :loess, f = 0.4) for ch = 1:3, ep = 1:4
)
# long signals: a quadratic trend is removed exactly
t = range(-1, 1, 400_000)
@test maximum(abs, NA._detrend(100 .+ 5 .* t .- 20 .* t .^ 2; type = :loess)) < 1e-8
@test_throws ArgumentError NA._detrend(s; type = :loess, f = 1.1)

@info "Test: dwd()"
NA._log_off()
s = rand(100)
dt = NA._dwd(s; type = :sdwt)
@test size(dt) == (7, 100)
dt = NA._dwd(s; type = :acdwt)
@test size(dt) == (7, 100)
NA._log_on()
dt = dwd(e10; ch = "all", type = :sdwt, l = 2)
@test size(dt) == (24, 7, 2560, 10)
dt = dwd(e10; ch = "all", type = :acdwt, l = 2)
@test size(dt) == (24, 7, 2560, 10)

@info "Test: idwd()"
NA._log_off()
s = rand(256)
dt = NA._dwd(s; type = :sdwt, l = 2)
s_new = idwd(dt; type = :sdwt)
@test length(s_new) == 256
s = rand(256)
dt = NA._dwd(s; type = :acdwt, l = 2)
s_new = idwd(dt; type = :acdwt)
@test length(s_new) == 256
# exact reconstruction from the full packet decomposition
for ty in (:sdwt, :acdwt)
    @test idwd(NA._dwd(s; type = ty, l = 3); type = ty) ≈ s
    for w in (WT.db4, WT.sym8, WT.coif2), n in (8, 96, 256)
        wp_d = NA._dwd(s[1:n]; wt = wavelet(w), type = ty, l = 3)
        @test idwd(wp_d; wt = wavelet(w), type = ty) ≈ s[1:n]
        # the reconstructions from single nodes add up to the signal
        @test sum(idwd(wp_d; wt = wavelet(w), type = ty, c = k) for k = 8:15) ≈ s[1:n]
    end
end
# Haar wavelet: scaled sums and differences of neighboring samples (autocorrelation: weighted
# with the previous and the next sample), at level 2 of samples 2 apart
wp_x = [1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0]
wp_p(k) = circshift(wp_x, k)
wp_d = NA._dwd(wp_x; type = :sdwt, l = 2)
@test wp_d[1, :] == wp_x
@test wp_d[2, :] ≈ (wp_x .+ wp_p(1)) ./ sqrt(2)
@test abs.(wp_d[3, :]) ≈ abs.(wp_x .- wp_p(1)) ./ sqrt(2)
@test wp_d[4, :] ≈ (wp_x .+ wp_p(1) .+ wp_p(2) .+ wp_p(3)) ./ 2
wp_d = NA._dwd(wp_x; type = :acdwt, l = 1)
@test wp_d[2, :] ≈ (wp_x .+ (wp_p(1) .+ wp_p(-1)) ./ 2) ./ sqrt(2)
@test wp_d[3, :] ≈ (wp_x .- (wp_p(1) .+ wp_p(-1)) ./ 2) ./ sqrt(2)
NA._log_on()

@info "Test: average_epochs()"
e_erp = average_epochs(e10)
@test size(e_erp.data) == (19, 2560, 11)
m_erf = average_epochs(meg)
@test size(m_erf.data) == (306, 2000, 11)
# plus-minus average: the response cancels out, the noise is as large as in the average
e_pm = keep_epoch(e10; ep = 1:9)
pm_noise = randn(NA.Random.Xoshiro(1), size(e_pm.data))
pm_resp = 50 .* sin.(2π .* e_pm.epoch_time)'
for cond in (fill("a", 8), fill("", 9), ["a", "b", "a", "b", "a", "b", "b", "b"])
    local n, e, a
    n = length(cond)
    e = keep_epoch(e_pm; ep = 1:n)
    e.epochs.condition = cond
    # (the response of condition b is different)
    pm_gain = reshape([x == "b" ? -2 : 1 for x in cond], 1, 1, :)
    e.data = pm_noise[:, :, 1:n] .+ pm_resp .* pm_gain
    a = average_epochs(e; plus_minus = true)
    @test nepochs(a) == n + 1 && datatype(a) == "avg"
    @test a.header.recording[:nave] == n
    @test a.data[:, :, 2:end] == e.data[indexin(labels(a), labels(e)), :, :]
    # the noise that is left in the average
    @test NA.std(a.data[:, :, 1]) ≈ 1 / sqrt(n) rtol = 0.05
    e.data .-= pm_noise[:, :, 1:n]
    @test maximum(abs, average_epochs(e; plus_minus = true).data[:, :, 1]) < 1e-10
end
@test NA._pm_weights(fill("", 4)) == [1, -1, 1, -1] ./ 4
@test NA._pm_weights(fill("", 3)) == [1, -2, 1] ./ 4
@test NA._pm_weights(["a", "b", "a", "b"]) == [1, 1, -1, -1] ./ 4
@test_throws ArgumentError NA._pm_weights(["a", "b", "a"])
@test_throws ArgumentError average_epochs(keep_epoch(e10; ep = 1); plus_minus = true)
# from the single epochs of an averaged object, with the baseline
a_pm = average_epochs(e10; plus_minus = true, bl = (0, 1))
@test average_epochs(average_epochs(e10); plus_minus = true, bl = (0, 1)).data == a_pm.data
@test maximum(abs, NA.mean(a_pm.data[:, 1:257, 1]; dims = 2)) < 1e-6
@test occursin("plus_minus=true", a_pm.history[end])

@info "Test: bpsplit()"
s, bn, bf = bpsplit(e10; ch = "all")
@test length(bn) == 13
@test length(bf) == 13
@test size(s) == (13, 24, 2560, 10)
# band clamped to Nyquist (fs = 256 Hz): extracted with a high-pass filter
@test bf[findfirst(==(:gamma), bn)] == (30.0, 127.9)
s, bn, bf =
    bpsplit(e10; ch = "Fp1", band = [:alpha, :gamma], fprototype = :butterworth, order = 4)
@test bn == [:alpha, :gamma]
@test size(s) == (2, 1, 2560, 10)
# 10 Hz + 20 Hz sines: each band keeps its own component (std of a unit sine = 1/√2)
e_tmp = deepcopy(e10)
e_tmp.data[1, :, :] .=
    sin.(2π * 10 .* e_tmp.epoch_time) .+ sin.(2π * 20 .* e_tmp.epoch_time)
std_mid(x) = (m = x[600:1960]; sqrt(sum((m .- sum(m) / length(m)) .^ 2) / (length(m) - 1)))
for (p, kw) in ((:fir, (;)), (:firls, (;)), (:remez, (;)), (:butterworth, (order = 6,)))
    local s =
        bpsplit(e_tmp; ch = "Fp1", band = [:alpha, :beta, :gamma], fprototype = p, kw...).s
    @test std_mid(s[1, 1, :, 1]) ≈ 1 / sqrt(2) atol = 0.01
    @test std_mid(s[2, 1, :, 1]) ≈ 1 / sqrt(2) atol = 0.01
    @test std_mid(s[3, 1, :, 1]) < 0.01
end
@test_throws ArgumentError bpsplit(e10; ch = "Fp1", fprototype = :iirnotch)
@test_throws ArgumentError bpsplit(e10; ch = "Fp1", band = [:foo])
@test_throws ArgumentError bpsplit(e10; ch = "Fp1", fprototype = :butterworth)

@info "Test: fconv()"
@test NA._fconv(v1, kernel = v2) ≈ ComplexF64[
    1.5999999999999996 + 4.13548630602436e-17im,
    2.4999999999999996 + 0.0im,
    3.499999999999999 + 7.236218295908405e-17im,
    2.6999999999999997 - 2.632430811870764e-17im,
    1.8999999999999997 + 0.0im,
]
@test NA._fconv(a1, kernel = [0.5, 1.0, 0.5]) == ComplexF64[
    0.75 + 0.0im 1.0 + 0.0im 0.75 + 0.0im; 0.75 + 0.0im 1.0 + 0.0im 0.75 + 0.0im;;;
    0.75 + 0.0im 1.0 + 0.0im 0.75 + 0.0im; 0.75 + 0.0im 1.0 + 0.0im 0.75 + 0.0im
]
s_conv = fconv(e10; ch = "all", kernel = [0.0, 0.5, 1.0, 0.5, 0.0])
@test size(s_conv) == size(e10)

@info "Test: smooth(; method = :mavg)"
# centered windows, truncated at the edges
@test NA._filter_mavg(vcat(v1, v1), k = 2) ==
      [2.0, 2.5, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.5, 4.0]
# weighted mean: a constant signal is unchanged
@test NA._filter_mavg(fill(2.0, 20), k = 3, ww = NA.DSP.hanning(7)) ≈
      fill(2.0, 20)
e10_tmp = smooth(e10; ch = "all", method = :mavg, k = 2)
@test size(e10_tmp) == size(e10)

@info "Test: smooth(; method = :mmed)"
@test NA._filter_mmed(vcat(v1, v1), k = 2) ==
      [2.0, 2.5, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.5, 4.0]
# weighted median: values are not rescaled by the weights
@test NA._filter_mmed(fill(2.0, 20), k = 3, ww = NA.DSP.hanning(7)) ≈
      fill(2.0, 20)
e10_tmp = smooth(e10; ch = "all", method = :mmed, k = 2)
@test size(e10_tmp) == size(e10)

@info "Test: smooth(; method = :poly)"
s = NA._filter_poly(rand(20))
@test length(s) == 20
e10_tmp = smooth(e10; ch = "all", method = :poly)
@test size(e10_tmp) == size(e10)

@info "Test: smooth(; method = :sg)"
s = NA._filter_sg(rand(20))
@test length(s) == 20
e10_tmp = smooth(e10; ch = "all", method = :sg)
@test size(e10_tmp) == size(e10)

@info "Test: denoise(), smooth(): methods and their arguments"
let o = keep_epoch(e10; ep = 1:2), x = o.data[1, :, 1], N = NA
    @test_throws UndefKeywordError denoise(o; ch = "eeg")
    @test_throws UndefKeywordError smooth(o; ch = "eeg")
    @test_throws ArgumentError denoise(o; ch = "eeg", method = :mavg)
    @test_throws ArgumentError smooth(o; ch = "eeg", method = :xyz)
    @test_throws "available: pad, t" denoise(o; ch = "eeg", method = :fft, nf = 50)
    @test_throws "available: k, t, ww" smooth(o; ch = "eeg", method = :mavg, order = 3)
    ch = labels(o)[1]
    for (method, y, kw) in (
        (:fft, N._denoise_fft(x; t = 5).s, (; t = 5)),
        (:cwd, N._denoise_cwd(x; fs = sr(o), nf = 50, w = 10), (; nf = 50, w = 10)),
        (:dwd, N._denoise_dwd(x; l = 3), (; l = 3)),
    )
        r = denoise(o; ch, method, kw...)
        @test r.data[1, :, 1] ≈ y && r.data[2:end, :, :] == o.data[2:end, :, :]
        @test startswith(r.history[end], "denoise(obj; ch=[\"$ch\"], method=:$method, ")
    end
    for (method, y, kw) in (
        (:mavg, N._filter_mavg(x; k = 3), (; k = 3)),
        (:mmed, N._filter_mmed(x; k = 3, t = 1), (; k = 3, t = 1)),
        (:sg, N._filter_sg(x; order = 3, window = 9), (; order = 3, window = 9)),
        (:poly, N._filter_poly(x; order = 3, window = 9), (; order = 3, window = 9)),
    )
        r = smooth(o; ch, method, kw...)
        @test r.data[1, :, 1] ≈ y && r.data[2:end, :, :] == o.data[2:end, :, :]
        @test startswith(r.history[end], "smooth(obj; ch=[\"$ch\"], method=:$method, ")
    end
    # the same function as in Wavelets.jl: no conflict of the names after `using Wavelets`
    @test NA.denoise === NA.Wavelets.denoise
end

@info "Test: filter()"
# low-pass and high-pass frequencies of the channels follow the filters (EDF: HP 0.18 Hz, LP 104 Hz)
rec0 = eeg.header.recording
@test rec0[:lowpass][1] == 104.0 && rec0[:highpass][1] == 0.18 &&
      !haskey(rec0, :prefiltering)
f_tmp = NA.filter(eeg; ch = "Fp1", fprototype = :butterworth, ftype = :lp,
    cutoff = 40, order = 4)
i1, i2 = get_channel(f_tmp; ch = ["Fp1", "Fp2"])
@test f_tmp.header.recording[:lowpass][i1] == 40.0
@test f_tmp.header.recording[:lowpass][i2] == 104.0 && rec0[:lowpass][i1] == 104.0
f_tmp = NA.filter(f_tmp; ch = "Fp1", fprototype = :butterworth, ftype = :bp,
    cutoff = (1, 80), order = 4)
@test f_tmp.header.recording[:lowpass][i1] == 40.0 &&
      f_tmp.header.recording[:highpass][i1] == 1.0
@test all(isempty, rec0[:notch])
f_tmp2 =
    NA.filter(f_tmp; ch = "Fp1", fprototype = :iirnotch, cutoff = 50, bw = 2)
@test f_tmp2.header.recording[:lowpass] == f_tmp.header.recording[:lowpass]
@test f_tmp2.header.recording[:highpass] == f_tmp.header.recording[:highpass]
# notch filters are recorded in :notch (once per frequency)
@test f_tmp2.header.recording[:notch][i1] == [50.0] &&
      isempty(f_tmp2.header.recording[:notch][i2])
NA.filter!(f_tmp2; ch = "Fp1", fprototype = :iirnotch, cutoff = 50, bw = 2)
@test f_tmp2.header.recording[:notch][i1] == [50.0]
# resampling: notches above the new Nyquist frequency are dropped
@test isempty(resample(f_tmp2; new_sr = 64).header.recording[:notch][i1])
f_tmp2 = NA.filter(f_tmp; ch = "Fp1", fprototype = :butterworth, ftype = :hp,
    cutoff = 0.5, order = 4)
@test f_tmp2.header.recording[:highpass][i1] == 1.0
# resampling: no frequencies above the new Nyquist frequency
@test all(==(64.0), resample(eeg; new_sr = 128).header.recording[:lowpass])
@test all(==(104.0), resample(eeg; new_sr = 512).header.recording[:lowpass])
eeg_tmp = NA.filter(
    e10;
    ch = "all",
    fprototype = :butterworth,
    ftype = :lp,
    cutoff = 40,
    order = 8,
)
@test size(eeg_tmp) == size(e10)
eeg_tmp = NA.filter(
    e10;
    ch = "all",
    fprototype = :butterworth,
    ftype = :hp,
    cutoff = 1,
    order = 4,
)
@test size(eeg_tmp) == size(e10)
eeg_tmp = NA.filter(
    e10;
    ch = "all",
    fprototype = :butterworth,
    ftype = :bs,
    cutoff = (49, 51),
    order = 2,
)
@test size(eeg_tmp) == size(e10)
eeg_tmp = NA.filter(
    e10;
    ch = "all",
    fprototype = :butterworth,
    ftype = :bp,
    cutoff = (49, 51),
    order = 4,
)
@test size(eeg_tmp) == size(e10)
eeg_tmp = NA.filter(
    e10;
    ch = "all",
    fprototype = :chebyshev1,
    ftype = :lp,
    cutoff = 40,
    order = 8,
    rs = 35,
)
@test size(eeg_tmp) == size(e10)
eeg_tmp = NA.filter(
    e10;
    ch = "all",
    fprototype = :chebyshev1,
    ftype = :hp,
    cutoff = 1,
    order = 4,
    rs = 2,
)
@test size(eeg_tmp) == size(e10)
eeg_tmp = NA.filter(
    e10;
    ch = "all",
    fprototype = :chebyshev1,
    ftype = :bs,
    cutoff = (49, 51),
    order = 2,
    rs = 50,
)
@test size(eeg_tmp) == size(e10)
eeg_tmp = NA.filter(
    e10;
    ch = "all",
    fprototype = :chebyshev1,
    ftype = :bp,
    cutoff = (49, 51),
    order = 4,
    rs = 50,
)
@test size(eeg_tmp) == size(e10)
eeg_tmp = NA.filter(
    e10;
    ch = "all",
    fprototype = :chebyshev2,
    ftype = :lp,
    cutoff = 40,
    order = 8,
    rs = 35,
)
@test size(eeg_tmp) == size(e10)
eeg_tmp = NA.filter(
    e10;
    ch = "all",
    fprototype = :chebyshev2,
    ftype = :hp,
    cutoff = 1,
    order = 12,
    rs = 2,
)
@test size(eeg_tmp) == size(e10)
eeg_tmp = NA.filter(
    e10;
    ch = "all",
    fprototype = :chebyshev2,
    ftype = :bs,
    cutoff = (49, 51),
    order = 2,
    rs = 50,
)
@test size(eeg_tmp) == size(e10)
eeg_tmp = NA.filter(
    e10;
    ch = "all",
    fprototype = :chebyshev2,
    ftype = :bp,
    cutoff = (49, 51),
    order = 4,
    rs = 50,
)
@test size(eeg_tmp) == size(e10)
eeg_tmp = NA.filter(
    e10;
    ch = "all",
    fprototype = :elliptic,
    ftype = :lp,
    cutoff = 40,
    order = 8,
    rs = 35,
)
@test size(eeg_tmp) == size(e10)
eeg_tmp = NA.filter(
    e10;
    ch = "all",
    fprototype = :elliptic,
    ftype = :hp,
    cutoff = 1,
    order = 12,
    rs = 2,
)
@test size(eeg_tmp) == size(e10)
eeg_tmp = NA.filter(
    e10;
    ch = "all",
    fprototype = :elliptic,
    ftype = :bs,
    cutoff = (49, 51),
    order = 2,
    rs = 50,
)
@test size(eeg_tmp) == size(e10)
eeg_tmp = NA.filter(
    e10;
    ch = "all",
    fprototype = :elliptic,
    ftype = :bp,
    cutoff = (49, 51),
    order = 4,
    rs = 50,
)
@test size(eeg_tmp) == size(e10)
eeg_tmp = NA.filter(
    e10;
    ch = "all",
    fprototype = :fir,
    ftype = :lp,
    cutoff = 40,
    bw = 1,
)
@test size(eeg_tmp) == size(e10)
eeg_tmp = NA.filter(
    e10;
    ch = "all",
    fprototype = :fir,
    ftype = :hp,
    cutoff = 1,
    bw = 0.5,
)
@test size(eeg_tmp) == size(e10)
eeg_tmp = NA.filter(
    e10;
    ch = "all",
    fprototype = :fir,
    ftype = :bs,
    cutoff = (49, 51),
    bw = 1,
)
@test size(eeg_tmp) == size(e10)
eeg_tmp = NA.filter(
    e10;
    ch = "all",
    fprototype = :fir,
    ftype = :bp,
    cutoff = (49, 51),
    bw = 1,
)
@test size(eeg_tmp) == size(e10)
eeg_tmp = NA.filter(
    e10;
    ch = "all",
    fprototype = :firls,
    ftype = :lp,
    cutoff = 40,
    order = 32,
    bw = 2,
)
@test size(eeg_tmp) == size(e10)
eeg_tmp = NA.filter(
    e10;
    ch = "all",
    fprototype = :firls,
    ftype = :hp,
    cutoff = 10,
    order = 31,
    bw = 2,
)
@test size(eeg_tmp) == size(e10)
eeg_tmp = NA.filter(
    e10;
    ch = "all",
    fprototype = :firls,
    ftype = :bs,
    cutoff = (49, 51),
    bw = 0.5,
)
@test size(eeg_tmp) == size(e10)
eeg_tmp = NA.filter(
    e10;
    ch = "all",
    fprototype = :firls,
    ftype = :bp,
    cutoff = (49, 51),
    bw = 0.5,
)
@test size(eeg_tmp) == size(e10)
eeg_tmp = NA.filter(
    e10;
    ch = "all",
    fprototype = :remez,
    ftype = :lp,
    cutoff = 40,
    order = 32,
    bw = 10,
)
@test size(eeg_tmp) == size(e10)
eeg_tmp = NA.filter(
    e10;
    ch = "all",
    fprototype = :remez,
    ftype = :hp,
    cutoff = 10,
    order = 31,
    bw = 0.5,
)
@test size(eeg_tmp) == size(e10)
eeg_tmp = NA.filter(
    e10;
    ch = "all",
    fprototype = :remez,
    ftype = :bs,
    cutoff = (49, 51),
    order = 31,
    bw = 0.1,
)
@test size(eeg_tmp) == size(e10)
eeg_tmp = NA.filter(
    e10;
    ch = "all",
    fprototype = :remez,
    ftype = :bp,
    cutoff = (49, 51),
    order = 31,
    bw = 0.5,
)
@test size(eeg_tmp) == size(e10)

@info "Test: filter_g()"
s = NA._filter_g(rand(10); fs = 10, f = 4)
@test length(s) == 10
# envelope of a sine at f equals its amplitude
@test NA._filter_g(2 .* cos.(2π * 10 .* (0:999) ./ 100); fs = 100, f = 10)[200:800] ≈
      fill(2.0, 601) atol = 1e-3
e10_tmp = filter_g(e10; ch = "all", f = 20)
@test size(e10_tmp) == size(e10)

@info "Test: interpolate_channel(; method = :lr)"
e10_tmp = deepcopy(e10)
e10_tmp.data[1, :, 1] = zeros(epoch_len(e10))
e10_int = interpolate_channel(e10_tmp; method = :lr, ch = "Fp1", ep = 1)
@test e10_int.data[1, :, 1] != e10_tmp.data[1, :, 1]
# segment of epoch 1 only, trained on the rest of the epoch; the samples outside the
# segment are not changed
e10_seg = deepcopy(e10)
r_seg = NA._epoch_seg(e10_seg, (2, 4))
e10_seg.data[1, r_seg, 1] .= 0
e10_int = interpolate_channel(
    e10_seg;
    method = :lr,
    ch = "Fp1",
    ep = 1,
    ep_ref = Int64[],
    seg = (2, 4),
)
@test all(!iszero, e10_int.data[1, r_seg, 1])
@test e10_int.data[1, setdiff(1:epoch_len(e10), r_seg), 1] ==
      e10.data[1, setdiff(1:epoch_len(e10), r_seg), 1]
@test_throws ArgumentError interpolate_channel(
    e10_tmp;
    method = :lr,
    ch = "Fp1",
    ep = 1,
    ep_ref = Int64[],
)
@test_throws ArgumentError interpolate_channel(
    e10_tmp;
    method = :lr,
    ch = "Fp1",
    ep = 1,
    seg = (4, 2),
)
@test_throws ArgumentError interpolate_channel(
    e10_tmp;
    method = :lr,
    ch = "Fp1",
    ep = 1,
    ep_ref = 1,
)
# bad channels are not used as predictors
e10_bad = deepcopy(e10_tmp)
e10_bad.data[2, :, :] .= 1e6 .* randn(size(e10_bad.data, 2), size(e10_bad.data, 3))
e10_bad.header.recording[:bad_channel][2] = true
@test interpolate_channel(e10_bad; method = :lr, ch = "Fp1", ep = 1).data[1, :, 1] ≈
      interpolate_channel(
    delete_channel(e10_tmp; ch = "Fp2");
    method = :lr,
    ch = "Fp1",
    ep = 1,
).data[
    1,
    :,
    1,
]

@info "Test: normalize()"
@test normalize(v1, :none) == v1
# without the method: the function of LinearAlgebra (unit length)
@test normalize([3.0, 4.0]) ≈ [0.6, 0.8]
@test_throws ArgumentError normalize(v1, :xyz)
@test_throws ArgumentError normalize(ones(2, 2, 2, 2), :zscore)
# scaling
@test normalize(v1, :minmax; n = 5) == [-5.0, -2.5, 0.0, 2.5, 5.0]
@test normalize(v1, :n; n = 10) == [0.0, 2.5, 5.0, 7.5, 10.0]
@test normalize(m1, :n; n = 10, bych = true) == [0.0 5.0 10.0; 0.0 5.0 10.0]
@test normalize(m1, :none) == m1
@test normalize(a1, :none) == a1
@test normalize(v1, :zscore) == [
    -1.2649110640673518,
    -0.6324555320336759,
    0.0,
    0.6324555320336759,
    1.2649110640673518,
]
@test normalize(m1, :zscore; bych = true) == [-1 0 1; -1 0 1]
@test normalize(m1, :zscore; bych = false) == [
    -1.3363062095621219 -0.8017837257372732 -0.2672612419124244;
    0.2672612419124244 0.8017837257372732 1.3363062095621219
]
@test normalize(v1, :minmax) == [-1.0, -0.5, 0.0, 0.5, 1.0]
@test normalize(m1, :minmax; bych = true) == [-1 0 1; -1 0 1]
@test normalize(m1, :minmax; bych = false) ==
      [                                                    -1.0 -0.6 -0.19999999999999996;
    0.19999999999999996 0.6000000000000001 1.0]
@test normalize(v1, :n) == [0.0, 0.25, 0.5, 0.75, 1.0]
@test normalize(m1, :n; bych = true) == [0.0 0.5 1.0; 0.0 0.5 1.0]
@test normalize(m1, :n; bych = false) == [0.0 0.2 0.4; 0.6 0.8 1.0]
@test normalize(v1, :log) == [
    1.0986122886681098,
    1.3862943611198906,
    1.6094379124341003,
    1.791759469228055,
    1.9459101490553132,
]
@test normalize(m1, :log; bych = true) == [
    1.0986122886681098 1.3862943611198906 1.6094379124341003;
    2.1972245773362196 2.302585092994046 2.3978952727983707
]
@test normalize(m1, :log; bych = false) == [
    1.0986122886681098 1.3862943611198906 1.6094379124341003;
    1.791759469228055 1.9459101490553132 2.0794415416798357
]
# rank-based inverse normal transform: Φ⁻¹(rank / (n + 1))
@test normalize(v1, :gauss) ≈ norminv.((1:5) ./ 6)
@test normalize(v1, :gauss)[1] ≈ -0.9674215661017014
@test normalize(m1, :gauss; bych = true) ≈ [
    -0.6744897501960818 0.0 0.6744897501960818;
    -0.6744897501960818 0.0 0.6744897501960818
]
@test normalize(m1, :gauss; bych = false) ≈ norminv.(m1 ./ 7)
@test normalize(v1, :log10) == [
    0.47712125471966244,
    0.6020599913279624,
    0.6989700043360189,
    0.7781512503836436,
    0.8450980400142568,
]
@test normalize(m1, :log10; bych = true) == [
    0.47712125471966244 0.6020599913279624 0.6989700043360189;
    0.9542425094393249 1.0 1.0413926851582251
]
@test normalize(m1, :log10; bych = false) == [
    0.47712125471966244 0.6020599913279624 0.6989700043360189;
    0.7781512503836436 0.8450980400142568 0.9030899869919435
]
@test normalize(v1, :neglog) == [
    -0.0,
    -0.6931471805599453,
    -1.0986122886681098,
    -1.3862943611198906,
    -1.6094379124341003,
]
@test normalize(m1, :neglog; bych = true) == [
    -0.0 -0.6931471805599453 -1.0986122886681098;
    -1.3862943611198906 -1.6094379124341003 -1.791759469228055
]
@test normalize(m1, :neglog; bych = false) == [
    -0.0 -0.6931471805599453 -1.0986122886681098;
    -1.3862943611198906 -1.6094379124341003 -1.791759469228055
]
@test normalize(v1, :neglog10) == [
    -0.0,
    -0.3010299956639812,
    -0.47712125471966244,
    -0.6020599913279624,
    -0.6989700043360189,
]
@test normalize(m1, :neglog10; bych = true) == [
    -0.0 -0.3010299956639812 -0.47712125471966244;
    -0.6020599913279624 -0.6989700043360189 -0.7781512503836436
]
@test normalize(m1, :neglog10; bych = false) == [
    -0.0 -0.3010299956639812 -0.47712125471966244;
    -0.6020599913279624 -0.6989700043360189 -0.7781512503836436
]
@test normalize(v1, :neg) == [-4, -3, -2, -1, 0]
@test normalize(m1, :neg; bych = true) == [-2.0 -1.0 0.0; -2.0 -1.0 0.0]
@test normalize(m1, :neg; bych = false) == [-5 -4 -3; -2 -1 0]
@test normalize(v1, :pos) == [2, 3, 4, 5, 6]
@test normalize(m1, :pos; bych = true) == [2.0 3.0 4.0; 8.0 9.0 10.0]
@test normalize(m1, :pos; bych = false) == [2 3 4; 5 6 7]
@test normalize(v1, :perc) == [0.0, 0.25, 0.5, 0.75, 1.0]
@test normalize(m1, :perc; bych = true) == [0.0 0.5 1.0; 0.0 0.5 1.0]
@test normalize(m1, :perc; bych = false) == [0.0 0.2 0.4; 0.6 0.8 1.0]
@test normalize(v1, :invroot) ==
      [1.0, 0.7071067811865475, 0.5773502691896258, 0.5, 0.4472135954999579]
@test normalize(m1, :invroot; bych = true) ==
      [                                                    1.0 0.7071067811865475 0.5773502691896258;
    0.5 0.4472135954999579 0.4082482904638631]
@test normalize(m1, :invroot; bych = false) ==
      [                                                    1.0 0.7071067811865475 0.5773502691896258;
    0.5 0.4472135954999579 0.4082482904638631]
@test normalize(v1, :softmax) ≈ [
    0.011656230956039607,
    0.03168492079612427,
    0.0861285444362687,
    0.23412165725273662,
    0.6364086465588308,
]
@test normalize(m1, :softmax; bych = true) ≈ [
    0.0042697785452821095 0.011606461431184656 0.03154963320110001;
    0.08576079462509834 0.23312200962361299 0.6336913225737218
]
@test normalize(m1, :softmax; bych = false) ≈ [
    0.0042697785452821095 0.011606461431184656 0.03154963320110001;
    0.08576079462509834 0.23312200962361299 0.6336913225737218
]
@test normalize(v1, :sigmoid) == [
    0.7310585786300049,
    0.8807970779778823,
    0.9525741268224334,
    0.9820137900379085,
    0.9933071490757153,
]
@test normalize(m1, :sigmoid; bych = true) == [
    0.7310585786300049 0.8807970779778823 0.9525741268224334;
    0.9820137900379085 0.9933071490757153 0.9975273768433653
]
@test normalize(m1, :sigmoid; bych = false) == [
    0.7310585786300049 0.8807970779778823 0.9525741268224334;
    0.9820137900379085 0.9933071490757153 0.9975273768433653
]
# (x − median) / (1.4826 × MAD): v1 median 3, MAD 1; rows of m1 median 2/5, MAD 1; m1 median 3.5, MAD 1.5
@test normalize(v1, :mad) ≈ (v1 .- 3) ./ 1.4826
@test normalize(m1, :mad; bych = true) ≈ [-1 0 1; -1 0 1] ./ 1.4826
@test normalize(m1, :mad; bych = false) ≈ (m1 .- 3.5) ./ (1.4826 * 1.5)
@test normalize(v1, :rank) == 1.0:5.0
@test normalize(m1, :rank; bych = true) == [1.0 2.0 3.0; 1.0 2.0 3.0]
@test normalize(m1, :rank; bych = false) == [1.0 2.0 3.0; 4.0 5.0 6.0]
@test normalize(v1, :fisher) ==
      [-18.36840028483855, -0.5493061443340549, 0.0, 0.5493061443340549, 18.36840028483855]
@test normalize(m1, :fisher; bych = true) == [
    -18.36840028483855 -0.6931471805599453 -0.20273255405408216;
    0.20273255405408216 0.6931471805599454 18.36840028483855
]
@test normalize(m1, :fisher; bych = false) == [
    -18.36840028483855 -0.6931471805599453 -0.20273255405408216;
    0.20273255405408216 0.6931471805599454 18.36840028483855
]
e10_tmp = NA.normalize(e10; ch = "all", method = :zscore)
@test size(e10_tmp) == size(e10)

@info "Test: interpolate_channel(; method = :pl)"
e10_tmp = deepcopy(e10)
e10_tmp.data[1, :, 1] = zeros(epoch_len(e10))
e10_int = interpolate_channel(e10_tmp; method = :pl, ch = "Fp1", ep = 1)
@test e10_int.data[1, :, 1] != e10_tmp.data[1, :, 1]
# all epochs by default; segment only
@test interpolate_channel(e10_tmp; method = :pl, ch = "Fp1").data[1, :, :] !=
      e10_tmp.data[1, :, :]
e10_int = interpolate_channel(e10_tmp; method = :pl, ch = "Fp1", ep = 1, seg = (2, 4))
r_seg = NA._epoch_seg(e10_tmp, (2, 4))
@test all(!iszero, e10_int.data[1, r_seg, 1])
@test all(iszero, e10_int.data[1, setdiff(1:epoch_len(e10), r_seg), 1])
@test_throws ArgumentError interpolate_channel(
    e10_tmp;
    method = :pl,
    ch = "Fp1",
    seg = (0, 100),
)
# imethod = :sph is the same as method = :sph
@test interpolate_channel(
    e10_tmp;
    method = :pl,
    ch = "Fp1",
    ep = 1,
    seg = (2, 4),
    imethod = :sph,
).data ==
      interpolate_channel(e10_tmp; method = :sph, ch = "Fp1", ep = 1, seg = (2, 4)).data

@info "Test: interpolate_channel(; method = :sph)"
# G matrix: the same as in gh() (CSD) for the same parameters
ch_eeg_sph = get_channel(e10; ch = "eeg")
locs_sph = e10.locs[[findfirst(==(l), e10.locs.label) for l in labels(e10)[ch_eeg_sph]], :]
p_sph = Matrix{Float64}(locs_sph[:, [:loc_x, :loc_y, :loc_z]])
p_sph ./= sqrt.(sum(abs2, p_sph; dims = 2))
@test NA._sph_g(p_sph, p_sph; m = 4, n = 8) ≈ gh(locs_sph; m = 4, n = 8).G
# a constant field is reproduced exactly (the spline has a constant term)
e10_c = deepcopy(e10)
e10_c.data[ch_eeg_sph, :, :] .= 7.0
@test interpolate_channel(e10_c; method = :sph, ch = "C3").data[
    get_channel(e10; ch = "C3")[1],
    :,
    :,
] ≈
      fill(7.0, epoch_len(e10), nepochs(e10)) atol = 1e-6
# only the interpolated channels (and epochs) change; several channels at once
e10_tmp = deepcopy(e10)
c34 = get_channel(e10; ch = ["C3", "C4"])
e10_tmp.data[c34, :, :] .= 0
e10_int = interpolate_channel(e10_tmp; method = :sph, ch = ["C3", "C4"], ep = 1:2)
@test all(!iszero, e10_int.data[c34, :, 1:2])
@test all(iszero, e10_int.data[c34, :, 3:end])
@test e10_int.data[setdiff(1:nchannels(e10), c34), :, :] ==
      e10_tmp.data[setdiff(1:nchannels(e10), c34), :, :]
# segment only
e10_int = interpolate_channel(e10_tmp; method = :sph, ch = "C3", ep = 1, seg = (2, 4))
r_seg = NA._epoch_seg(e10_tmp, (2, 4))
@test all(!iszero, e10_int.data[c34[1], r_seg, 1])
@test all(iszero, e10_int.data[c34[1], setdiff(1:epoch_len(e10), r_seg), 1])
# bad channels are not used
e10_bad = deepcopy(e10)
fp2 = get_channel(e10; ch = "Fp2")[1]
e10_bad.data[fp2, :, :] .= 1e6
e10_bad.header.recording[:bad_channel][fp2] = true
@test interpolate_channel(e10_bad; method = :sph, ch = "C3").data[c34[1], :, :] ≈
      interpolate_channel(delete_channel(e10; ch = "Fp2"); method = :sph, ch = "C3").data[
    get_channel(delete_channel(e10; ch = "Fp2"); ch = "C3")[1],
    :,
    :,
]
# in-place
e10_tmp2 = deepcopy(e10_tmp)
interpolate_channel!(e10_tmp2; method = :sph, ch = "C3")
@test e10_tmp2.data == interpolate_channel(e10_tmp; method = :sph, ch = "C3").data
@test_throws ArgumentError interpolate_channel(e10; method = :sph, ch = "ECG")
@test_throws ArgumentError interpolate_channel(e10; method = :sph, ch = "C3", m = 1)
@test_throws ArgumentError interpolate_channel(
    e10;
    method = :sph,
    ch = "C3",
    seg = (0, 100),
)

@info "Test: interpolation, reset_bads"
e10_rb = deepcopy(e10)
c3 = get_channel(e10_rb; ch = "C3")[1]
e10_rb.header.recording[:bad_channel][c3] = true
for method in (:sph, :pl)
    local r = interpolate_channel(e10_rb; ch = "C3", method, ep = 1)
    @test r.header.recording[:bad_channel][c3]
    r = interpolate_channel(e10_rb; ch = "C3", method, ep = 1, reset_bads = true)
    @test !r.header.recording[:bad_channel][c3]
end
@test interpolate_channel(e10_rb; method = :lr, ch = "C3", ep = 1).header.recording[:bad_channel][c3]
@test !interpolate_channel(e10_rb; method = :lr, ch = "C3", ep = 1, reset_bads = true).header.recording[:bad_channel][c3]
for method in (:sph, :pl)
    e_rb = deepcopy(e10_rb)
    interpolate_channel!(e_rb; ch = "C3", method, ep = 1, reset_bads = true)
    @test !e_rb.header.recording[:bad_channel][c3]
end
e_tmp = deepcopy(e10_rb)
interpolate_channel!(e_tmp; method = :lr, ch = "C3", ep = 1, reset_bads = true)
@test !e_tmp.header.recording[:bad_channel][c3]

@info "Test: remove_dc()"
@test NA._remove_dc(v1) == [-2.0, -1.0, 0.0, 1.0, 2.0]
e10_tmp = remove_dc(e10; ch = "all")
@test size(e10_tmp) == size(e10)

@info "Test: reference()"
e10_tmp = reference(e10; method = :ce, ch = "Fp1")
@test size(e10_tmp) == size(e10)
e10_tmp = reference(e10; method = :ce, ch = labels(e10)[1:5])
@test size(e10_tmp) == size(e10)
e10_tmp = reference(e10; method = :ce, ch = "Fp1", med = true)
@test size(e10_tmp) == size(e10)
ch_eeg = get_channel(e10; ch = get_channel(e10; type = "eeg"))
fp1 = get_channel(e10; ch = "Fp1")[1]
e10_tmp = reference(e10; method = :ce, ch = "Fp1")
@test e10_tmp.data[ch_eeg, :, :] ≈ e10.data[ch_eeg, :, :] .- e10.data[fp1:fp1, :, :]
@test all(iszero, e10_tmp.data[fp1, :, :])
# the labels are not changed
@test labels(e10_tmp) == labels(e10) && e10_tmp.locs == e10.locs
@test e10_tmp.header.recording[:reference] == "common (Fp1)"
r5 = get_channel(e10; ch = labels(e10)[1:5])
e10_tmp = reference(e10; method = :ce, ch = labels(e10)[1:5])
@test e10_tmp.data[ch_eeg, :, :] ≈
      e10.data[ch_eeg, :, :] .- NA.mean(e10.data[r5, :, :]; dims = 1)
e10_tmp = reference(e10; method = :ce, ch = labels(e10)[1:5], med = true)
@test e10_tmp.data[ch_eeg, :, :] ≈
      e10.data[ch_eeg, :, :] .- NA.median(e10.data[r5, :, :]; dims = 1)
# regex selects all matching labels (Fp1, Fp2)
fp = get_channel(e10; ch = r"^Fp")
@test length(fp) == 2
@test reference(e10; method = :ce, ch = r"^Fp").data ≈
      reference(e10; method = :ce, ch = labels(e10)[fp]).data

@info "Test: reference(; method = :a)"
e10_tmp = reference(e10; method = :a)
@test size(e10_tmp) == size(e10)
e10_tmp = reference(e10; method = :a, type = :c)
@test size(e10_tmp) == size(e10)
e10_tmp = reference(e10; method = :a, type = :i)
@test size(e10_tmp) == size(e10)
# header: also the midline channels, which have the linked reference
@test reference(e10; method = :a).header.recording[:reference] == "auricular (linked)"
@test e10_tmp.header.recording[:reference] == "auricular (ipsilateral; linked: Fz, Cz, Pz)"
@test reference(e10; method = :a, type = :c).header.recording[:reference] ==
      "auricular (contralateral; linked: Fz, Cz, Pz)"
@test labels(e10_tmp) == labels(e10)

@info "Test: reference(; method = :m)"
edit!(e10, :channels; ch = "A1", name = "M1")
edit!(e10, :channels; ch = "A2", name = "M2")
e10_tmp = reference(e10; method = :m)
@test size(e10_tmp) == size(e10)
e10_tmp = reference(e10; method = :m, type = :c)
@test size(e10_tmp) == size(e10)
e10_tmp = reference(e10; method = :m, type = :i)
@test size(e10_tmp) == size(e10)

@info "Test: reference(; method = :avg)"
e10_tmp = reference(e10; method = :avg)
@test size(e10_tmp) == size(e10)
e10_tmp = reference(e10; method = :avg, exclude_fpo = true)
@test size(e10_tmp) == size(e10)
e10_tmp = reference(e10; method = :avg, exclude_current = true)
@test size(e10_tmp) == size(e10)
e10_tmp = reference(e10; method = :avg, average = false)
@test size(e10_tmp) == size(e10)
e10_tmp = reference(e10; method = :avg, weighted = true)
@test size(e10_tmp) == size(e10)
# weighted CAR: locs row order does not matter; constant signal → 0
e10_shuf = deepcopy(e10)
e10_shuf.locs = e10_shuf.locs[reverse(1:size(e10_shuf.locs, 1)), :]
for md in (false, true)
    @test reference(e10_shuf; method = :avg, weighted = true, med = md).data ≈
          reference(e10; method = :avg, weighted = true, med = md).data
end
ch_eeg = get_channel(e10; ch = get_channel(e10; type = "eeg"))
e10_sim = deepcopy(e10)
e10_sim.data[ch_eeg, :, :] .= 5.0
@test all(
    isapprox.(
        reference(e10_sim; method = :avg, weighted = true).data[ch_eeg, :, :],
        0;
        atol = 1e-10,
    ),
)
# weights follow the polar (topographic) layout: out_i = x_i - Σ_j w_ij x_j / Σ_j w_ij, w_ij = 1/d_ij
e10_sim.data[ch_eeg, :, :] .= 0.0
e10_sim.data[ch_eeg[1], :, :] .= 1.0
out = reference(e10_sim; method = :avg, weighted = true).data[ch_eeg, 1, 1]
locs = e10.locs[NA._find_bylabel(e10.locs, labels(e10)[ch_eeg]), :]
px = locs[!, :loc_radius] .* cosd.(locs[!, :loc_theta])
py = locs[!, :loc_radius] .* sind.(locs[!, :loc_theta])
n = length(ch_eeg)
w = [i == j ? 0.0 : 1 / hypot(px[i] - px[j], py[i] - py[j]) for i = 1:n, j = 1:n]
w[.!isfinite.(w)] .= 0.0
expected = [(i == 1 ? 1.0 : 0.0) - w[i, 1] / sum(w[i, :]) for i = 1:n]
@test out ≈ expected
e10_nopol = deepcopy(e10)
e10_nopol.locs[!, :loc_radius] .= 0.0
@test_throws ArgumentError reference(e10_nopol; method = :avg, weighted = true)
# bad channels: not used for the reference, but re-referenced
e10_bad = deepcopy(e10)
e10_bad.header.recording[:bad_channel][ch_eeg] .= false
e10_bad.header.recording[:bad_channel][ch_eeg[3]] = true
e10_bad.data[ch_eeg[3], :, :] .+= 1000.0
ch_good = setdiff(ch_eeg, ch_eeg[3])
car_good = sum(e10_bad.data[ch_good, :, :]; dims = 1) ./ length(ch_good)
e10_tmp = reference(e10_bad; method = :avg, exclude_bad_channels = true)
@test e10_tmp.data[ch_eeg, :, :] ≈ e10_bad.data[ch_eeg, :, :] .- car_good
@test e10_tmp.header.recording[:bad_channel] == e10_bad.header.recording[:bad_channel]
@test occursin("exclude_bad_channels", e10_tmp.history[end])
car_all = sum(e10_bad.data[ch_eeg, :, :]; dims = 1) ./ length(ch_eeg)
@test reference(e10_bad; method = :avg, exclude_bad_channels = false).data[ch_eeg, :, :] ≈
      e10_bad.data[ch_eeg, :, :] .- car_all
# the value of the bad channel does not change the other channels, with any type of the reference
e10_bad2 = deepcopy(e10_bad)
e10_bad2.data[ch_eeg[3], :, :] .*= -3
for kw in
    ((; med = true), (; weighted = true), (; exclude_current = true), (; average = false))
    @test reference(e10_bad; method = :avg, exclude_bad_channels = true, kw...).data[
        ch_good,
        :,
        :,
    ] ≈
          reference(e10_bad2; method = :avg, exclude_bad_channels = true, kw...).data[
        ch_good,
        :,
        :,
    ]
end
e10_bad.header.recording[:bad_channel][ch_eeg] .= true
@test_throws ArgumentError reference(e10_bad; method = :avg, exclude_bad_channels = true)

@info "Test: reference(; method = :plap), reference(; method = :slap)"
r_plap(o; kw...) = reference(o; method = :plap, kw...)
r_slap(o; kw...) = reference(o; method = :slap, kw...)
e10_tmp = reference(e10; method = :plap)
@test size(e10_tmp) == size(e10)
e10_tmp = reference(e10; method = :plap, weighted = true)
@test size(e10_tmp) == size(e10)

e10_tmp = reference(e10; method = :slap)
@test size(e10_tmp) == size(e10)
e10_tmp = reference(e10; method = :slap, weighted = true)
@test size(e10_tmp) == size(e10)
# Laplacian: result does not depend on the order of rows in locs
e10_shuf = deepcopy(e10)
e10_shuf.locs = e10_shuf.locs[reverse(1:size(e10_shuf.locs, 1)), :]
for f in (r_plap, r_slap), wt in (false, true), md in (false, true)
    @test f(e10_shuf; weighted = wt, med = md).data ≈ f(e10; weighted = wt, med = md).data
end
# constant signal → 0; impulse at one channel → 1 there, 0 or -1/nn elsewhere
ch_eeg = get_channel(e10; ch = get_channel(e10; type = "eeg"))
e10_sim = deepcopy(e10)
e10_sim.data[ch_eeg, :, :] .= 5.0
for f in (r_plap, r_slap)
    @test all(isapprox.(f(e10_sim; nn = 3).data[ch_eeg, :, :], 0; atol = 1e-10))
end
e10_sim.data[ch_eeg, :, :] .= 0.0
e10_sim.data[ch_eeg[1], :, :] .= 1.0
for f in (r_plap, r_slap)
    local out = f(e10_sim; nn = 3).data[ch_eeg, 1, 1]
    @test out[1] ≈ 1.0
    @test all(v -> isapprox(v, 0; atol = 1e-12) || isapprox(v, -1 / 3), out[2:end])
    @test any(v -> isapprox(v, -1 / 3), out[2:end])
end
@test_throws ArgumentError reference(e10; method = :slap, nn = length(ch_eeg))
# large Laplacian: next-nearest electrodes in the directions of the nearest ones
locs81 = import_locs(joinpath(NA._PATH, "locs", "standard-10-20-cap81.locs"))
lbl81 = String.(locs81.label)
c3 = findfirst(==("C3"), lbl81)
for sph in (false, true)
    local _, nb = NA._laplacian_neighbours(
        locs81;
        nn = 4,
        large = false,
        spherical = sph,
        lbl = lbl81,
    )
    @test sort(lbl81[nb[c3]]) == sort(["C5", "C1", "FC3", "CP3"])
    _, nb =
        NA._laplacian_neighbours(locs81; nn = 4, large = true, spherical = sph, lbl = lbl81)
    @test sort(lbl81[nb[c3]]) == sort(["T7", "Cz", "F3", "P3"])
    @test all(
        i -> !(i in nb[i]) && allunique(nb[i]) && 1 <= length(nb[i]) <= 4,
        eachindex(nb),
    )
end
for f in (r_plap, r_slap)
    local e10_l = f(e10; large = true)
    @test size(e10_l) == size(e10)
    @test occursin("large", e10_l.header.recording[:reference])
    @test labels(e10_l) == labels(e10)
    # constant signal → 0
    e10_sim.data[ch_eeg, :, :] .= 5.0
    @test all(isapprox.(f(e10_sim; large = true).data[ch_eeg, :, :], 0; atol = 1e-10))
    @test f(e10; large = true).data != f(e10).data
end

@info "Test: reference(; method = :rest)"
# shell factors: equal conductivities → homogeneous sphere
@test NA._shell_factors([0.87, 0.92, 1.0], [0.33, 0.33, 0.33], 50) ≈ ones(50)
@test NA._shell_factors([1.0], [0.33], 10) ≈ ones(10)
e10_tmp = reference(e10; method = :rest, ndip = 500)
@test size(e10_tmp) == size(e10)
@test all(isfinite, e10_tmp.data)
@test startswith(e10_tmp.header.recording[:reference], "REST")
# REST does not depend on the original common reference
@test reference(reference(e10; method = :ce, ch = "Cz"); method = :rest, ndip = 500).data[
    ch_eeg,
    :,
    :,
] ≈
      e10_tmp.data[ch_eeg, :, :]
@test reference(reference(e10; method = :avg); method = :rest, ndip = 500).data[
    ch_eeg,
    :,
    :,
] ≈
      e10_tmp.data[ch_eeg, :, :]
# non-EEG channels are not modified
ch_other = setdiff(1:nchannels(e10), ch_eeg)
@test e10_tmp.data[ch_other, :, :] == e10.data[ch_other, :, :]
e10_tmp = reference(e10; method = :rest, ndip = 500, model = :sphere, rdip = 0.9)
@test all(isfinite, e10_tmp.data)
@test_throws ArgumentError reference(e10; method = :rest, rdip = 0.9)
@test_throws ArgumentError reference(e10; method = :rest, model = :foo)
@test_throws ArgumentError reference(e10; method = :rest, ndip = 0)

@info "Test: csd()"
g, h = gh(e10.locs)
@test size(g) == (23, 23)
@test size(h) == (23, 23)
e10_tmp = csd(e10)
@test size(e10_tmp) == size(e10)
# the surface Laplacian of a constant potential is zero
e_tmp = deepcopy(e10)
ch_eeg = get_channel(e_tmp; ch = get_channel(e_tmp; type = "eeg"))
e_tmp.data[ch_eeg, :, :] .= 5.0
@test maximum(abs.(csd(e_tmp).data[ch_eeg, :, :])) < 1e-6

@info "Test: standardize()"
m_s, sc = NA._standardize(a1)
@test length(sc) == 2
m_s, sc = NA.standardize(e10; ch = "all")
@test length(sc) == 10

@info "Test: taper()"
@test NA._taper(v1, t = v1) == [1, 4, 9, 16, 25]
e10_tmp = taper(e10; ch = "all", t = e10.data[1, :, 1])
@test size(e10_tmp) == size(e10)

@info "Test: tconv()"
@test round.(NA._tconv(v1, kernel = [0.2, 0.1, 0.2]), digits = 2) ==
      [0.5, 1.0, 1.5, 2.0, 1.3]
@test round.(NA._tconv(a1, kernel = [0.2, 0.1, 0.2]), digits = 2) ==
      [0.3 0.5 0.3; 0.3 0.5 0.3;;; 0.3 0.5 0.3; 0.3 0.5 0.3]
e10_tmp = tconv(e10; ch = "all", kernel = [0.2, 0.1, 0.2])
@test size(e10_tmp) == size(e10)
# "same" convolution for kernels of any length; a symmetric kernel does not shift the signal
x_imp = zeros(50)
x_imp[25] = 1
for k = 1:6
    @test length(NA._tconv(x_imp; kernel = ones(k))) == 50
    @test length(NA._fconv(x_imp; kernel = ones(k))) == 50
end
@test argmax(NA._tconv(x_imp; kernel = [1.0, 2, 3, 2, 1])) == 25
@test size(tconv(e10; ch = "all", kernel = ones(4))) == size(e10)
# kernels of other types than Float64 and ComplexF64
e10_tmp = tconv(e10; ch = "all", kernel = [1.0, 2.0, 1.0])
@test tconv(e10; ch = "all", kernel = [1, 2, 1]).data == e10_tmp.data
@test tconv(e10; ch = "all", kernel = Float32[1, 2, 1]).data == e10_tmp.data
@test tconv(e10; ch = "all", kernel = trues(3)).data ==
      tconv(e10; ch = "all", kernel = ones(3)).data
@test tconv(e10; ch = "Fp1", kernel = ComplexF32[1, 2im, 1]) ==
      tconv(e10; ch = "Fp1", kernel = ComplexF64[1, 2im, 1])
@test NA._tconv([1, 2, 3]; kernel = [0, 1, 0]) == [1.0, 2.0, 3.0]
@test size(fconv(e10; ch = "all", kernel = ones(4))) == size(e10.data)

@info "Test: wbp()"
@test length(NA._wbp(e10.data[1, :, 1], fs = 10, frq = 4)) == 2560
@test length(NA._wbp(e10.data[1, :, 1], fs = 10, frq = 4, pad = 100)) == 2560
# unit gain at frq
x = cos.(2π * 10 .* (0:2559) ./ 256)
@test NA._wbp(x, fs = 256, frq = 10)[500:2000] ≈ x[500:2000] atol = 1e-6
e10_tmp = wbp(e10; ch = "all", frq = 4)
@test size(e10_tmp) == size(e10)

@info "Test: intensity2od()"
n_tmp = intensity2od(nirs)
@test size(n_tmp.data) == (16, 9001, 1)  # 25.04 Hz resampled to 25 Hz on import

@info "Test: od2conc()"
n_tmp2 = od2conc(n_tmp)
@test size(n_tmp2.data) == (22, 9001, 1)
# intensities: zero → error, negative → absolute value
n_bad = deepcopy(nirs)
n_bad.data[1, 10, 1] = 0
@test_throws ArgumentError intensity2od(n_bad)
n_neg = deepcopy(nirs)
n_neg.data[1, :, :] .*= -1
@test intensity2od(n_neg).data[5:end, :, :] ≈ n_tmp.data[5:end, :, :]
# the optode position unit is read from the file
@test nirs.header.recording[:length_unit] == "mm"
# concentration channels: after the optical channels, before the auxiliary channels, with
# their optode pairs (wavelength index 0)
r2 = n_tmp2.header.recording
n_opt = 8
@test r2[:channel_type][(n_opt + 1):(n_opt + 6)] ==
      repeat(["nirs_hbo", "nirs_hbr", "nirs_hbt"], 2)
@test all(==("nirs_aux"), r2[:channel_type][(n_opt + 7):end])
@test length(r2[:wavelength_index]) == n_opt + 6
@test all(iszero, r2[:wavelength_index][(n_opt + 1):end])
@test r2[:optode_pairs][(n_opt + 1):(n_opt + 3), :] == repeat(r2[:optode_pairs][5:5, :], 3)
@test all(==("μM·mm"), r2[:unit][(n_opt + 1):(n_opt + 6)])
# the OD → concentration conversion can be repeated after the concentration channels
@test od2conc(n_tmp2) isa NA.NEURO
# DPF (Scholkmann & Wolf 2013)
@test nirs_dpf(; age = 30, wl = 760) ≈ 6.30 atol = 0.01
@test nirs_dpf(; age = 30, wl = [760, 850]) isa Vector{Float64}
@test_throws ArgumentError nirs_dpf(; age = -1, wl = 760)
# path length: ppf (or DPF) × source-detector distance (3-D, in mm) → μM
src =
    n_tmp.locs[findfirst(==(r2[:src_labels][r2[:optode_pairs][5, 1]]), n_tmp.locs.label), :]
det =
    n_tmp.locs[findfirst(==(r2[:det_labels][r2[:optode_pairs][5, 2]]), n_tmp.locs.label), :]
rho =
    sqrt((src.loc_x - det.loc_x)^2 + (src.loc_y - det.loc_y)^2 + (src.loc_z - det.loc_z)^2)
n_ppf = od2conc(n_tmp; ppf = [2.0, 2.0])
@test n_ppf.data[n_opt + 1, :, 1] ≈ n_tmp2.data[n_opt + 1, :, 1] ./ (2 * rho)
@test all(==("μM"), n_ppf.header.recording[:unit][(n_opt + 1):(n_opt + 6)])
dpf = nirs_dpf(; age = 30, wl = nirs.header.recording[:wavelengths])
@test od2conc(n_tmp; age = 30).data ≈ od2conc(n_tmp; ppf = dpf).data
@test_throws ArgumentError od2conc(n_tmp; ppf = [1.0, 1.0], age = 30)
# OD channels of one wavelength only
@test_throws ArgumentError od2conc(
    n_tmp;
    ch = labels(n_tmp)[findfirst(==("nirs_od"), n_tmp.header.recording[:channel_type])],
)
# long signal: the results are always the same (threaded BLAS calls gave wrong samples)
n_long = deepcopy(n_tmp)
n_long.data = repeat(n_tmp.data, 1, 20, 1)
n_long_hb = od2conc(n_long).data[(n_opt + 1):(n_opt + 6), :, 1]
@test n_long_hb == repeat(n_tmp2.data[(n_opt + 1):(n_opt + 6), :, 1], 1, 20)

@info "Test: nirs_distance() / nirs_sci() / nirs_cv() / nirs_quality()"
@test nirs_distance(nirs).d ≈ fill(30.0, 4)
sc = nirs_sci(nirs)
@test sc.pair == ["S1_D1", "S1_D2"] && all(0.9 .< sc.sci .<= 1)
cvn = nirs_cv(nirs)
@test size(cvn.cv) == (4, 1) && all(0 .< cvn.cv .< 15)
q = nirs_quality(nirs)
@test q.pair == ["S1_D1", "S1_D2"] && !any(q.bad)
@test nirs_quality(nirs; sci_t = 0.99).bad == [true, true]
# a pair whose wavelengths do not share the cardiac pulsation (one replaced by noise)
n_q = deepcopy(nirs)
n_q.data[3, :, 1] .=
    NA.Statistics.mean(n_q.data[3, :, 1]) .+
    randn(NA.Random.MersenneTwister(1), size(n_q.data, 2))
@test nirs_sci(n_q).sci[1] < 0.3
# low sampling rate: the range of the cardiac pulsation ends at half of the sampling rate
n_low = resample(nirs; new_sr = 5)
@test sr(n_low) == 5 && all(0.8 .< nirs_sci(n_low).sci .<= 1)
@test nirs_sci(n_low; flim = (0.5, 2.5)).sci == nirs_sci(n_low; flim = (0.5, 4)).sci
@test_throws ArgumentError nirs_sci(n_low; flim = (3, 4))
@test_throws ArgumentError nirs_sci(n_low; flim = (2, 1))

@info "Test: tddr()"
n_m = deepcopy(n_tmp)
# baseline shift (motion) in an OD channel: removed by TDDR
n_m.data[5, 4000:end, 1] .+= 1.0
n_t = tddr(n_m; ch = "S1_D1 690 OD")
@test abs(
    NA.Statistics.mean(n_t.data[5, 4100:4500, 1]) -
    NA.Statistics.mean(n_t.data[5, 3500:3900, 1]),
) < 0.2
@test n_t.data[6, :, :] == n_m.data[6, :, :]
n_t2 = deepcopy(n_m)
tddr!(n_t2; ch = "S1_D1 690 OD")
@test n_t2.data ≈ n_t.data

# simulated task and short-separation channel: S1_D2 is moved 8 mm from S1
function _nirs_sim(n0)
    n = deepcopy(n0)
    s = findfirst(==("S1"), n.locs.label)
    d = findfirst(==("D2"), n.locs.label)
    n.locs[d, :loc_x] = n.locs[s, :loc_x]
    n.locs[d, :loc_y] = n.locs[s, :loc_y] + 8
    fs = sr(n)
    onsets = 30:45:330
    for o in onsets
        add_marker!(n; type = "stim", start = Float64(o), len = 15.0, value = "task")
    end
    h = nirs_hrf(; fs = fs).h
    u = zeros(epoch_len(n))
    for o in onsets
        u[(round(Int, o * fs) + 1):round(Int, (o + 15) * fs)] .= 1
    end
    reg = NA.DSP.conv(u, h)[1:epoch_len(n)]
    ho, hr, ht = get_channel(n; ch = ["S1_D1 HbO", "S1_D1 HbR", "S1_D1 HbT"])
    a = NA.Statistics.std(n.data[ho, :, 1])
    n.data[ho, :, 1] .+= a .* reg
    n.data[hr, :, 1] .-= a / 3 .* reg
    n.data[ht, :, 1] .+= 2a / 3 .* reg
    return n, a
end
n_sim, sim_amp = _nirs_sim(n_tmp2)

@info "Test: nirs_hrf()"
hrf = nirs_hrf(; fs = 10)
@test sum(hrf.h) ≈ 1
@test 4 < hrf.t[argmax(hrf.h)] < 6

@info "Test: nirs_glm()"
g = nirs_glm(n_sim)
@test g.channel == ["S1_D1 HbO", "S1_D1 HbR", "S1_D2 HbO", "S1_D2 HbR"]
@test g.p[1] < 1e-6 && g.beta[1] > 0 && g.p[2] < 0.05 && g.beta[2] < 0
@test g.beta[1] ≈ sim_amp rtol = 0.3
@test g.p[3] > 0.01
@test_throws ArgumentError nirs_glm(n_tmp2)
# several marker values modeled as one condition
n_c = deepcopy(n_sim)
n_c.markers[1:2:end, :value] .= "task_b"
g_c = nirs_glm(n_c; condition = Dict("task_b" => "task"))
@test g_c.beta ≈ g.beta && all(==("task"), g_c.condition)
@test nrow(nirs_glm(n_c)) == 2 * nrow(g)
@test_throws ArgumentError nirs_glm(n_c; cond = "x")
@test_throws ArgumentError nirs_glm(n_sim; marker_type = "response")

# whitened cross-products: as from the filtered design matrix
glm_n, glm_a = 2000, [0.5, 0.2, -0.1]
glm_dct = NA._dct_drift(glm_n, 10, 0.05)
glm_X = hcat(sin.((1:glm_n) ./ 7), cos.((1:glm_n) .^ 1.1), ones(glm_n), glm_dct)
glm_e = sin.((1:glm_n) .^ 1.3)
glm_f(x) = x[4:end] .- sum(glm_a[j] .* x[(4 - j):(end - j)] for j = 1:3)
glm_Xw = reduce(hcat, glm_f.(eachcol(glm_X)))
glm_w = NA._glm_whitened(
    glm_X, NA._dct_basis(sin, glm_n, size(glm_dct, 2)), glm_e, glm_a,
)
@test glm_w[1] ≈ glm_Xw' * glm_Xw
@test glm_w[2] ≈ glm_Xw' * glm_f(glm_e)
@test glm_w[3] ≈ sum(abs2, glm_f(glm_e))
# least squares: well- and ill-conditioned design (QR)
@test NA._ols(glm_X, [glm_e glm_X[:, 1]]) ≈ glm_X \ [glm_e glm_X[:, 1]]
glm_X2 = hcat(glm_X, glm_X[:, 1] .+ 1e-5 .* glm_e)
@test NA._ols(glm_X2, [glm_e;;]) == glm_X2 \ [glm_e;;]

@info "Test: nirs_ssr()"
n_s = nirs_ssr(n_sim)
# the short channels are not changed, the long channels are
@test n_s.data[get_channel(n_s; ch = "S1_D2 HbO"), :, :] ==
      n_sim.data[get_channel(n_sim; ch = "S1_D2 HbO"), :, :]
@test n_s.data[get_channel(n_s; ch = "S1_D1 HbO"), :, :] !=
      n_sim.data[get_channel(n_sim; ch = "S1_D1 HbO"), :, :]
# the systemic signal is removed: smaller standard error of the activation
g_s = nirs_glm(n_s)
@test g_s.se[1] < g.se[1]
@test_throws ArgumentError nirs_ssr(n_tmp2)
n_s2 = deepcopy(n_sim)
nirs_ssr!(n_s2)
@test n_s2.data == n_s.data

@info "Test: average_epochs() (NIRS)"
e_n = epoch(n_s; marker_value = "task", offset = 5, ep_len = 30)
a_n = average_epochs(e_n; bl = (-5, 0))
@test datatype(a_n) == "avg"
@test nepochs(a_n) == nepochs(e_n) + 1
@test !("nirs_aux" in a_n.header.recording[:channel_type])
ho = get_channel(a_n; ch = "S1_D1 HbO")[1]
@test maximum(a_n.data[ho, :, 1]) > 0.5 * sim_amp

@info "Test: export_snirf()"
f_snirf = joinpath(mktempdir(), "test.snirf")
export_snirf(n_s; file_name = f_snirf)
@test_throws ArgumentError export_snirf(n_s; file_name = f_snirf)
r_s = import_snirf(f_snirf)
# written with HDF5.jl: strings are variable-length (SNIRF specification)
@test NA.HDF5.h5open(f_snirf, "r") do h
    all(
        k -> NA.HDF5.API.h5t_is_variable_str(NA.HDF5.datatype(h[k])),
        ("formatVersion", "nirs/metaDataTags/SubjectID", "nirs/probe/sourceLabels"),
    )
end
@test labels(r_s) == labels(n_s)
@test r_s.header.recording[:channel_type] == n_s.header.recording[:channel_type]
@test r_s.data ≈ n_s.data
@test r_s.header.recording[:optode_pairs] == n_s.header.recording[:optode_pairs]
@test r_s.markers[!, :start] == n_s.markers[!, :start] &&
      all(==("task"), r_s.markers[!, :value])
@test_throws ArgumentError export_snirf(e_n; file_name = joinpath(mktempdir(), "e.snirf"))

@info "Test: npl()"
e = average_epochs(e10)
npl!(e)
@test size(e.data) == (19, 2560, 11)

@info "Test: remove_powerline()"
e10_tmp = keep_epoch(e10; ep = 1)
remove_powerline!(e10_tmp; pl_frq = 50, ch = "Fp1")
@test size(e10_tmp) == (24, 2560, 1)

@info "Test: ica_decompose()"
ica_data = NA._ica_decompose(rand(10, 1000); n = 5)
@test size(ica_data.ic) == (5, 1000)
@test size(ica_data.ic_mw) == (10, 5)
ica_data = ica_decompose(eeg; ch = "all", n = 5, iter = 10)
@test size(ica_data.ic) == (5, 308480)
@test size(ica_data.ic_mw) == (24, 5)
@test length(ica_data.ic_var) == 5
# removing no component keeps the data (including channel means)
e_tmp =
    ica_remove(eeg; ch = "all", ic_idx = Int64[], ic = ica_data.ic, ic_mw = ica_data.ic_mw)
@test e_tmp.data == eeg.data
# keeping all components keeps the data
e_tmp = ica_remove(
    eeg;
    ch = "all",
    ic_idx = 1:5,
    keep = true,
    ic = ica_data.ic,
    ic_mw = ica_data.ic_mw,
)
@test e_tmp.data ≈ eeg.data

# reproducible by default and with a seeded generator; the global generator is not changed
x_rng = rand(NA.Random.Xoshiro(3), 5, 2000)
f_rng_ica = (; kw...) -> NA._ica_decompose(x_rng; n = 3, iter = 20, kw...).ic
@test f_rng_ica() == f_rng_ica()
@test f_rng_ica(; rng = NA.Random.Xoshiro(1)) == f_rng_ica(; rng = NA.Random.Xoshiro(1))
@test f_rng_ica(; rng = NA.Random.Xoshiro(1)) != f_rng_ica(; rng = NA.Random.Xoshiro(2))
g_rng = copy(NA.Random.default_rng())
f_rng_ica()
# (not compared directly: starting threads changes the part of its state used to seed the tasks)
@test rand(copy(NA.Random.default_rng()), 4) == rand(g_rng, 4)

@info "Test: ica_decompose(method = :infomax)"
# known sources: 2 super-Gaussian (Laplace), 1 sub-Gaussian (uniform), 1 sinusoid (sub-Gaussian),
# mixed into 6 channels
rng_ica = NA.Random.MersenneTwister(7)
n_ica = 20_000
lap_ica() = (u = rand(rng_ica, n_ica) .- 0.5; -sign.(u) .* log.(1 .- 2 .* abs.(u)))
src_ica = permutedims(
    hcat(lap_ica(), lap_ica(), rand(rng_ica, n_ica) .- 0.5,
        sin.(2π * 50 .* (0:(n_ica - 1)) ./ 500)),
)
x_ica = randn(rng_ica, 6, 4) * src_ica
best_r(ic) = [
    maximum(
        abs(NA.Statistics.cor(ic[i, :], src_ica[j, :])) for i in axes(ic, 1)
    ) for j = 1:4
]
# extended Infomax separates sub- and super-Gaussian sources (PCA reduction 6 → 4)
r_ica = NA._ica_infomax(x_ica; n = 4)
@test size(r_ica.ic) == (4, n_ica) && size(r_ica.ic_mw) == (6, 4)
@test all(best_r(r_ica.ic) .> 0.99)
# the components reconstruct the (demeaned) data
@test r_ica.ic_mw * r_ica.ic ≈ x_ica .- NA.Statistics.mean(x_ica; dims = 2)
# logistic Infomax separates only the super-Gaussian sources
r_ica = NA._ica_infomax(x_ica; n = 4, extended = false)
@test all(best_r(r_ica.ic)[1:2] .> 0.99) && minimum(best_r(r_ica.ic)[3:4]) < 0.9
# reproducible
@test NA._ica_infomax(x_ica; n = 4).ic ==
      NA._ica_infomax(x_ica; n = 4).ic
# rank: 6 channels mixing 4 sources
@test NA._data_rank(x_ica) == 4
@test NA._ica_infomax(x_ica; n = 4, iter = 5, rng = NA.Random.Xoshiro(1)).ic !=
      NA._ica_infomax(x_ica; n = 4, iter = 5, rng = NA.Random.Xoshiro(2)).ic
@test_throws ArgumentError NA._ica_infomax(x_ica; n = 5)
# a single component: the first principal component
r_ica = NA._ica_infomax(x_ica; n = 1)
@test size(r_ica.ic) == (1, size(x_ica, 2))
pc1 = LinearAlgebra.svd(x_ica .- NA.Statistics.mean(x_ica; dims = 2)).Vt[1, :]
@test abs(NA.Statistics.cor(vec(r_ica.ic), pc1)) ≈ 1
ica_data = ica_decompose(eeg; ch = "all", n = 5, method = :infomax, iter = 10)
@test size(ica_data.ic) == (5, 308480) && size(ica_data.ic_mw) == (24, 5)
@test issorted(ica_data.ic_var; rev = true)
# rank-deficient data: the number of components is reduced to the rank
e_rk = keep_channel(eeg; ch = ["Fp1", "Fp2", "F3"])
e_rk.data[3, :, 1] = e_rk.data[1, :, 1] .+ e_rk.data[2, :, 1]
ica_data = ica_decompose(e_rk; ch = "all", method = :infomax, iter = 10)
@test size(ica_data.ic, 1) == 2
@test_throws ArgumentError ica_decompose(eeg; ch = "all", n = 5, method = :x)

@info "Test: ica_find_artifacts()"
# synthetic components: IC 3 follows EOG1, IC 6 follows the ECG (with a little noise), the others are noise
e_fa = crop(eeg; seg = (10, 70))
rng_fa = NA.Random.MersenneTwister(1)
ic_fa = randn(rng_fa, 12, epoch_len(e_fa))
eog_fa = e_fa.data[get_channel(e_fa; ch = "EOG1")[1], :, 1]
ecg_fa = e_fa.data[get_channel(e_fa; ch = "ECG")[1], :, 1]
ic_fa[3, :] = eog_fa ./ NA.Statistics.std(eog_fa) .+ 0.05 .* ic_fa[3, :]
ic_fa[6, :] = ecg_fa ./ NA.Statistics.std(ecg_fa) .+ 0.05 .* ic_fa[6, :]
a_fa = ica_find_artifacts(e_fa; ic = ic_fa, eog = "EOG1", ecg = "ECG")
@test a_fa.ic_idx == [3, 6] && a_fa.eog == [3] && a_fa.ecg == [6]
@test size(a_fa.r_eog) == (12, 1) && size(a_fa.r_ecg) == (12, 1)
@test a_fa.r_eog[3, 1] > 0.8 && a_fa.r_ecg[6, 1] > 0.8
# reference channels by channel type (EOG1, EOG2, ECG)
a_fa = ica_find_artifacts(e_fa; ic = ic_fa)
@test size(a_fa.r_eog) == (12, 2) && 3 in a_fa.eog && a_fa.ecg == [6]
# EOG only; absolute threshold only; the sign of a component is arbitrary
ic_fa[3, :] .*= -1
a_fa = ica_find_artifacts(e_fa; ic = ic_fa, eog = "EOG1", z = nothing, r = 0.5)
@test a_fa.ic_idx == [3] && a_fa.r_eog[3, 1] < -0.8 && size(a_fa.r_ecg) == (12, 0)
# no artifact components
@test isempty(
    ica_find_artifacts(
        e_fa;
        ic = randn(rng_fa, 12, epoch_len(e_fa)),
        eog = "EOG1",
        ecg = "ECG",
    ).ic_idx,
)
# bad segments are not used
e_fa2 = add_marker(e_fa; type = "BAD", start = 5.0, len = 20.0, value = "bad")
@test ica_find_artifacts(e_fa2; ic = ic_fa, eog = "EOG1", exclude_bad_segments = true).r_eog !=
      ica_find_artifacts(e_fa; ic = ic_fa, eog = "EOG1", exclude_bad_segments = true).r_eog
@test ica_find_artifacts(e_fa2; ic = ic_fa, eog = "EOG1", exclude_bad_segments = false).r_eog ==
      ica_find_artifacts(e_fa; ic = ic_fa, eog = "EOG1").r_eog
# adaptive z-score: the second outlier is found after the first one is excluded
@test NA._z_outliers([1.0; zeros(11)], 3) == [1]
@test NA._z_outliers([1.0; 0.9; zeros(20)], 3) == [1, 2]
@test NA._z_outliers([1.0; 0.9; zeros(20)], 3; max_iter = 1) == [1]
@test isempty(NA._z_outliers(zeros(5), 3))
@test_throws ArgumentError ica_find_artifacts(e_fa; ic = ic_fa[:, 1:100], eog = "EOG1")
@test_throws ArgumentError ica_find_artifacts(e_fa; ic = ic_fa, eog = "EOG1", z = nothing)
@test_throws ArgumentError ica_find_artifacts(e_fa; ic = ic_fa, eog = "EOG1", r = 1.5)
@test_throws ArgumentError ica_find_artifacts(e_fa; ic = ic_fa, eog = "XX")
@test_throws ArgumentError ica_find_artifacts(
    e_fa;
    ic = ic_fa,
    eog = "EOG1",
    eog_flim = (10, 1),
)
@test_throws ArgumentError ica_find_artifacts(keep_channel(e_fa; ch = "eeg"); ic = ic_fa)
@test_throws ArgumentError ica_find_artifacts(e10; ic = ic_fa, eog = "EOG1")

@info "Test: ica_decompose(method = :amica)"
@test_throws ArgumentError ica_decompose(
    e_rk;
    ch = "all",
    method = :amica,
    amica = "no_such_amica_program",
)
# the AMICA program must be installed by the user: tested if amica is in the PATH
if isnothing(Sys.which("amica"))
    @info "amica not found: AMICA run not tested"
else
    e_am = create_object(; data_type = "eeg")
    e_am.header.recording[:sampling_rate] = 500
    for c = 1:6
        add_channel!(
            e_am;
            data = reshape(x_ica[c, :], 1, n_ica, 1),
            label = "E$c",
            type = "eeg",
            unit = "μV",
        )
    end
    create_time!(e_am; fs = 500)
    am_dir = joinpath(mktempdir(), "amicaout")
    ica_data = ica_decompose(
        e_am;
        ch = "all",
        n = 4,
        method = :amica,
        iter = 300,
        amica_threads = 2,
        amica_outdir = am_dir,
    )
    @test size(ica_data.ic) == (4, n_ica) && size(ica_data.ic_mw) == (6, 4)
    @test all(best_r(ica_data.ic) .> 0.98)
    # the AMICA output is kept and gives the same components with import_amica()
    @test isfile(joinpath(am_dir, "W"))
    @test import_amica(e_am; ch = "all", path = am_dir).ic ≈ ica_data.ic
end

@info "Test: ica_remove()"
ica_data = ica_decompose(eeg; ch = "all", n = 5, iter = 10)
eeg_tmp =
    ica_remove(eeg; ch = "all", ic_idx = 1:2, ic = ica_data.ic, ic_mw = ica_data.ic_mw)
@test size(eeg_tmp) == size(eeg)
eeg_tmp = ica_remove(
    eeg;
    ch = "all",
    ic_idx = 1:2,
    ic = ica_data.ic,
    ic_mw = ica_data.ic_mw,
    keep = true,
)
@test size(eeg_tmp) == size(eeg)

@info "Test: ICA of epoched objects"
# the epochs are joined: the same decomposition as that of the continuous signal
c_ie = keep_channel(
    crop(eeg; seg = (10, 70));
    ch = ["Fp1", "Fp2", "F3", "F4", "Cz", "O1", "O2", "EOG1", "ECG"],
)
e_ie = epoch(c_ie; ep_len = 2)
c_ie = trim(c_ie; seg = (signal_len(e_ie) / sr(c_ie), c_ie.time_pts[end]))
@test signal_len(c_ie) == signal_len(e_ie)
sz_ie = (epoch_len(e_ie), nepochs(e_ie))
for m_ie in (:fastica, :infomax)
    local d_c, d_e
    d_c = ica_decompose(c_ie; ch = "eeg", n = 5, iter = 20, method = m_ie)
    d_e = ica_decompose(e_ie; ch = "eeg", n = 5, iter = 20, method = m_ie)
    @test d_c.ic isa Matrix{Float64} && size(d_e.ic) == (5, sz_ie...)
    @test reshape(d_e.ic, 5, :) ≈ d_c.ic
    @test d_e.ic_mw ≈ d_c.ic_mw
    @test d_e.ic_var ≈ d_c.ic_var
end
dc_ie = ica_decompose(c_ie; ch = "eeg", n = 5, iter = 20)
de_ie = ica_decompose(e_ie; ch = "eeg", n = 5, iter = 20)
# removal: the same signal as after the removal from the continuous signal
rc_ie = ica_remove(c_ie; ch = "eeg", ic = dc_ie.ic, ic_mw = dc_ie.ic_mw, ic_idx = [1, 3])
re_ie = ica_remove(e_ie; ch = "eeg", ic = de_ie.ic, ic_mw = de_ie.ic_mw, ic_idx = [1, 3])
@test size(re_ie) == size(e_ie) && !(re_ie.data ≈ e_ie.data)
@test reshape(re_ie.data, nchannels(e_ie), :) ≈ rc_ie.data[:, :, 1]
@test re_ie.data[8:9, :, :] == e_ie.data[8:9, :, :]
@test occursin("ica_remove", re_ie.history[end])
re_ie = ica_remove(
    e_ie;
    ch = "eeg",
    ic = de_ie.ic,
    ic_mw = de_ie.ic_mw,
    ic_idx = 1:5,
    keep = true,
)
@test re_ie.data ≈ e_ie.data
# matrices
rm_ie = ica_remove(; ic = de_ie.ic, ic_mw = de_ie.ic_mw, ic_idx = 2)
@test size(rm_ie) == (7, sz_ie...)
@test reshape(rm_ie, 7, :) ≈ ica_remove(; ic = dc_ie.ic, ic_mw = dc_ie.ic_mw, ic_idx = 2)
# the size of the components must match the object
@test_throws ArgumentError ica_remove(
    e_ie;
    ch = "eeg",
    ic = dc_ie.ic,
    ic_mw = dc_ie.ic_mw,
    ic_idx = 1,
)
@test_throws ArgumentError ica_remove(
    c_ie;
    ch = "eeg",
    ic = de_ie.ic,
    ic_mw = de_ie.ic_mw,
    ic_idx = 1,
)
@test_throws ArgumentError ica_remove(
    e_ie;
    ch = "eeg",
    ic = de_ie.ic[:, :, 1:5],
    ic_mw = de_ie.ic_mw,
    ic_idx = 1,
)
# artifact components: IC 3 follows EOG1, IC 6 follows the ECG
rng_ie = NA.Random.MersenneTwister(3)
ic_ie = randn(rng_ie, 12, sz_ie...)
eog_ie, ecg_ie = e_ie.data[8, :, :], e_ie.data[9, :, :]
ic_ie[3, :, :] = eog_ie ./ NA.Statistics.std(eog_ie) .+ 0.05 .* ic_ie[3, :, :]
ic_ie[6, :, :] = -ecg_ie ./ NA.Statistics.std(ecg_ie) .+ 0.05 .* ic_ie[6, :, :]
a_ie = ica_find_artifacts(e_ie; ic = ic_ie, eog = "EOG1", ecg = "ECG")
@test a_ie.ic_idx == [3, 6] && a_ie.r_eog[3, 1] > 0.8 && a_ie.r_ecg[6, 1] < -0.8
# short epochs of a filtered signal: the correlations are close to those of the continuous
# signal (no edge effects of the filter)
f_ie =
    NA.filter(eeg; ch = ["Fp1", "F3", "Cz", "O1", "EOG1", "ECG"], fprototype = :butterworth,
        ftype = :bp, cutoff = (1, 40), order = 4)
f_ie = crop(
    keep_channel(f_ie; ch = ["Fp1", "F3", "Cz", "O1", "EOG1", "ECG"]);
    seg = (100, 160),
)
g_ie = epoch(f_ie; ep_len = 2)
af_ie =
    ica_find_artifacts(f_ie; ic = f_ie.data[1:4, :, 1], eog = "EOG1", ecg = "ECG", r = 0.9)
ag_ie =
    ica_find_artifacts(g_ie; ic = g_ie.data[1:4, :, :], eog = "EOG1", ecg = "ECG", r = 0.9)
@test ag_ie.r_eog ≈ af_ie.r_eog atol = 0.05
@test ag_ie.r_ecg ≈ af_ie.r_ecg atol = 0.05
# signal with strong line noise and an offset: no transients at the ends
x_ie = 500 .+ 100 .* cos.(2π * 50 .* (0:999) ./ 250) .+ sin.(2π * 5 .* (0:999) ./ 250)
flt_ie = filter_create(;
    fprototype = :butterworth,
    ftype = :bp,
    cutoff = (1, 10),
    fs = 250,
    order = 4,
)
s_ie = sin.(2π * 5 .* (0:999) ./ 250)
@test maximum(abs, (NA._filter_mirror(x_ie; flt = flt_ie) .- s_ie)[26:975]) < 2
@test maximum(abs, (NA._filter_apply(x_ie; flt = flt_ie) .- s_ie)[26:975]) > 20
# rejected epochs are not used: an epoch with a large artifact of another component
b_ie = deepcopy(e_ie)
ic_ie[9, :, 4] = 1000 .* sin.(2π * 3 .* (1:sz_ie[1]) ./ sr(e_ie))
b_ie.data[8, :, 4] = ic_ie[9, :, 4]
b_ie.epochs.reject[4] = true
rej_ie(x) =
    ica_find_artifacts(b_ie; ic = ic_ie, eog = "EOG1", exclude_bad_segments = x).r_eog
@test abs(rej_ie(false)[9, 1]) > 0.9 && abs(rej_ie(true)[9, 1]) < 0.2
@test rej_ie(true)[3, 1] > 0.8
b_ie.epochs.reject .= true
@test_throws ArgumentError rej_ie(true)
# overlapping epochs (also marker-based ones), unknown onsets
@test !NA._ica_overlap(c_ie) && !NA._ica_overlap(e_ie)
o_ie = epoch(c_ie; ep_len = 2, overlap = 1)
@test NA._ica_overlap(o_ie)
o_ie.epochs.onset .= 0
@test !NA._ica_overlap(o_ie)
# averaged epochs cannot be decomposed
@test_throws ArgumentError ica_decompose(average_epochs(e_ie); ch = "eeg", n = 5)

@info "Test: pca_decompose()"
pc, pcv, pcm, pc_model = NA._pca_decompose(rand(4, 4, 2); n = 2)
@test size(pc) == (2, 4, 2)
@test size(pcv) == (2, 2)
@test length(pcm) == 4
pc, pcv, pcm, _ = pca_decompose(e10; ch = "all", n = 4)
@test size(pc) == (4, 2560, 10)
@test size(pcv) == (4, 10)
@test length(pcm) == 24

@info "Test: pca_reconstruct()"
pc, pcv, pcm, pc_model = NA._pca_decompose(rand(4, 4, 2); n = 2)
s = NA._pca_reconstruct(rand(4, 4, 2); pc = pc, pc_model = pc_model)
@test size(s) == (4, 4, 2)
pc, pcv, pcm, pc_model = pca_decompose(e10; ch = "all", n = 4)
e10_rec = pca_reconstruct(e10; ch = "all", pc = pc, pc_model = pc_model)
@test size(e10_rec.data) == size(e10)
# all components: exact reconstruction of every epoch
x = rand(4, 50, 3)
pc, _, _, pc_model = NA._pca_decompose(x; n = 4)
@test NA._pca_reconstruct(x; pc = pc, pc_model = pc_model) ≈ x

@info "Test: reference(; method = :custom)"
e10_tmp = reference(e10; method = :custom)
@test size(e10_tmp) == (23, 2560, 10)
@test length(e10_tmp.header.recording[:lowpass]) ==
      length(e10_tmp.header.recording[:highpass]) == 23

@info "Test: normpower()"
@test NA._rms(NA._normpower(1:10)) ≈ 1
@test NA._normpower(zeros(5)) == zeros(5)
@test size(normpower(e10, ch = "all")) == size(e10)

@info "Test: sort_epochs()"
e10_erp = average_epochs(e10)
e = sort_epochs(e10_erp; s = collect((nepochs(e10_erp)):-1:2))
@test size(e.data) == (19, 2560, 11)

@info "Test: denoise(; method = :cwd)"
s = NA._denoise_cwd(rand(100); fs = 10, nf = 2)
@test length(s) == 100
e10_tmp = denoise(e10; ch = "all", method = :cwd, nf = 50)
@test size(e10_tmp) == size(e10)

@info "Test: artrem_cwd())"
e10_tmp = artrem_cwd(e10; ch = "Fp1", ep = 1, tseg = (0.2, 0.4), fseg = (10, 12.5))
@test size(e10_tmp) == size(e10)

@info "Test: emd()"
# 20 Hz + 4 Hz + linear trend: two IMFs and the trend as the residual
t_emd = collect(0:(1 / 256):(4 - 1 / 256))
x_emd = 5 .* sin.(2π * 20 .* t_emd) .+ 10 .* sin.(2π * 4 .* t_emd) .+ 2 .* t_emd
imf_emd = NA._emd(x_emd, t_emd)
@test size(imf_emd) == (3, length(t_emd))
@test vec(sum(imf_emd; dims = 1)) ≈ x_emd
@test NA.Statistics.cor(imf_emd[1, :], 5 .* sin.(2π * 20 .* t_emd)) > 0.99
@test NA.Statistics.cor(imf_emd[2, :], 10 .* sin.(2π * 4 .* t_emd)) > 0.99
@test maximum(abs.(imf_emd[3, :] .- 2 .* t_emd)) < 1
# the rows (IMFs and residual) always sum to the signal
imf_emd = emd(e10; ch = "Fp1", ep = 1)
@test vec(sum(imf_emd; dims = 1)) ≈ e10.data[1, :, 1]
@test size(emd(e10; ch = "Fp1", ep = 1, max_imf = 2), 1) == 3
# a trend (no oscillation) is returned as the residual only
@test size(NA._emd(t_emd, t_emd), 1) == 1
@test_throws ArgumentError NA._emd(x_emd, t_emd; epsilon = 0)
@test_throws ArgumentError NA._emd(x_emd, t_emd[1:10])

@info "Test: process regressions"
# resample: time axes use the new sampling rate; epoch offset is kept; markers unchanged
r = resample(eeg; new_sr = 128)
@test sr(r) == 128 && r.time_pts[2] == 1 / 128 && length(r.time_pts) == size(r.data, 2)
@test r.markers == eeg.markers
e_off = deepcopy(e10);
e_off.epoch_time .-= 1.0
@test resample(e_off; new_sr = 512).epoch_time[1] == -1.0
@test resample(e10; new_sr = sr(e10)) !== e10
@test_throws ArgumentError downsample(e10; new_sr = 512)
@test_throws ArgumentError upsample(e10; new_sr = 128)
# average_epochs: markers shifted by one epoch (in seconds); in-place version keeps locs in sync
e_avg = average_epochs(e10)
isempty(e10.markers) || @test e_avg.markers[!, :start] ≈ e10.markers[!, :start] .+ 10
e_tmp = deepcopy(e10);
average_epochs!(e_tmp)
@test e_tmp.locs == e_avg.locs
# sort_epochs: s must be a permutation
@test_throws ArgumentError sort_epochs(e_avg; s = fill(2, nepochs(e_avg) - 1))
# planar interpolation: any channel, all channels kept
e_pl = interpolate_channel(e10; method = :pl, ch = "Cz", ep = 1)
@test labels(e_pl) == labels(e10)
cz = findfirst(==("Cz"), labels(e10))
@test e_pl.data[cz, :, 1] != e10.data[cz, :, 1] && e_pl.data[cz, :, 2] == e10.data[cz, :, 2]
# linear regression: deterministic
@test interpolate_channel(e10; method = :lr, ch = "Cz", ep = 1).data ==
      interpolate_channel(e10; method = :lr, ch = "Cz", ep = 1).data
# standardize!, tconv! with a complex kernel
e_tmp = deepcopy(e10)
@test standardize!(e_tmp; ch = "Fp1") isa Vector
@test tconv!(deepcopy(e10); ch = "Fp1", kernel = ComplexF64[0.2 + 0.1im, 0.5, 0.2]) isa
      Array{ComplexF64, 3}
# normalize: :fisher available; rank keeps shape; softmax does not overflow
@test size(normalize(rand(3, 4), :fisher)) == (3, 4)
@test normalize(ones(2, 3), :rank) == fill(3.5, 2, 3)
@test normalize(ones(2, 3), :rank; bych = true) == fill(2.0, 2, 3)
@test normalize(ones(2, 3, 2), :rank; bych = true) == fill(2.0, 2, 3, 2)
@test sum(normalize([1000.0, 1001.0], :softmax)) ≈ 1
# weighted median with equal weights is the median
X = rand(6, 50)
@test NA._wmedian_cols(X, ones(6)) ≈
      vec(NA.Statistics.median(X; dims = 1))

@info "Test: maxwell_filter()"
# reference: MaxFilter output (MNE-Python testing data); per-channel SNR of the MEG channels,
# ‖ref‖ / ‖out - ref‖ (as MNE-Python's assert_meg_snr); maxwell_filter() reproduces
# MNE-Python's output, which deviates from MaxFilter by the same amount
sss_path = joinpath(testfiles_path, "meg", "SSS")
function _mf_snr(out, ref_file)
    ref = import_fiff(joinpath(sss_path, ref_file))
    rr = ref.header.recording
    r = Float64[]
    for i in sort(vcat(rr[:magnetometers], rr[:gradiometers]))
        j = findfirst(==(labels(ref)[i]), labels(out))
        n = min(size(out.data, 2), size(ref.data, 2))
        x = out.data[j, 1:n, 1]
        y = ref.data[i, 1:n, 1]
        push!(r, NA.norm(y) / NA.norm(x .- y))
    end
    return minimum(r), NA.Statistics.median(r)
end
raw = import_fiff(joinpath(sss_path, "test_move_anon_raw.fif"); allow_maxshield = true)
# the references are 1 s long
raw = crop(raw; seg = (0, 1))
erm = import_fiff(joinpath(sss_path, "test_move_anon_erm_raw.fif"); allow_maxshield = true)
o = [0.0, 0.0, 0.04]
e_o = (; coord_frame = :meg, origin = [0.0, 0.013, -0.006])
s = maxwell_filter(raw; origin = o, regularize = :none)
mn, md = _mf_snr(s, "test_move_anon_stdOrigin_raw_sss.fif")
@test mn > 10 && md > 100
@test s.header.recording[:sss] && !s.header.recording[:maxshield]
@test_throws ArgumentError maxwell_filter(s)
mn, md = _mf_snr(maxwell_filter(raw; origin = o), "test_move_anon_regIn_raw_sss.fif")
@test mn > 20 && md > 200
# fine calibration: channel names "MEG 0113" (data) and "MEG0113" (file) must match
cal = read_fine_calibration(joinpath(sss_path, "sss_cal_3053.dat"))
@test haskey(cal, NA._sss_name("MEG 0113")) &&
      NA._sss_name("MEG0113") == "MEG113"
mn, md = _mf_snr(
    maxwell_filter(
        raw;
        origin = o,
        regularize = :none,
        calibration = joinpath(sss_path, "sss_cal_3053.dat"),
    ),
    "test_move_anon_fineCal_raw_sss.fif",
)
@test md > 50
mn, md = _mf_snr(
    maxwell_filter(
        erm;
        regularize = :none,
        cross_talk = joinpath(sss_path, "ct_sparse.fif"),
        e_o...,
    ),
    "test_move_anon_erm_crossTalk_raw_sss.fif",
)
@test mn > 40 && md > 200
# tSSS with MaxFilter-like (non-overlapping) buffers
mn, md = _mf_snr(
    maxwell_filter(erm; regularize = :none, st_duration = 1, st_overlap = false, e_o...),
    "test_move_anon_erm_st1_raw_sss.fif",
)
@test mn > 100 && md > 150
# movement compensation with MaxFilter head positions (times from the start of the acquisition)
hp = [
    parse.(Float64, split(l)) for
    l in readlines(joinpath(sss_path, "test_move_anon_raw.pos"))[2:end] if
    !isempty(strip(l))
]
hp = reduce(vcat, permutedims.(hp))
hp[:, 1] .-= raw.header.recording[:first_time]
mn, md = _mf_snr(
    maxwell_filter(raw; origin = o, regularize = :none, head_pos = hp, mc_interp = :zero),
    "test_move_anon_movecomp_raw_sss.fif",
)
@test mn > 10 && md > 100
@test maxwell_filter(raw; origin = o, regularize = :none, head_pos = hp).header.recording[:sss_info][:movement_compensation]
# destination: translation without rotation
mn, md = _mf_snr(
    maxwell_filter(raw; origin = o, regularize = :none, destination = o),
    "test_move_anon_transDefault_raw_sss.fif",
)
@test mn > 5 && md > 100
# internal helpers: Hann window is COLA at 50% overlap, quaternion average of one position
@test all(NA._sss_hann(8)[1:4] .+ NA._sss_hann(8)[5:8] .≈ 1)
R = NA._vec_rotation([1.0, 0.0, 0.0], [0.0, 0.0, -1.0])
@test R * [1.0, 0.0, 0.0] ≈ [0.0, 0.0, -1.0] && R' * R ≈ NA.I(3)

@info "Test: chpi_head_positions()"
c = import_fiff(joinpath(sss_path, "chpi5_raw.fif"))
c = crop(c; seg = (0, 3))
hp = chpi_head_positions(c)
@test size(hp, 2) == 10 && all(hp[:, 8] .> 0.98)
ref = [
    parse.(Float64, split(l)) for
    l in readlines(joinpath(sss_path, "chpi5_raw_mc.pos"))[2:end] if !isempty(strip(l))
]
ref = reduce(vcat, permutedims.(ref))
ref[:, 1] .-= c.header.recording[:first_time]
for r in eachrow(ref)
    0 < r[1] < 3 || continue
    local k = argmin(abs.(hp[:, 1] .- r[1]))
    @test NA.norm(hp[k, 5:7] .- r[5:7]) < 0.002
end

@info "Test: apply_ssp_projectors()"
# average reference of the EEG channels stored as a projector: the reference in the header
let o = import_fiff(joinpath(testfiles_path, "meg", "test_raw.fif"))
    @test apply_ssp_projectors(o).header.recording[:reference] == ""
    o.header.recording[:ssp_labels][3] = "Average EEG reference"
    @test apply_ssp_projectors(o).header.recording[:reference] == "average"
    @test apply_ssp_projectors(o; pidx = 3).header.recording[:reference] == "average"
    @test apply_ssp_projectors(o; pidx = [1, 2]).header.recording[:reference] == ""
end
m_ssp = import_fiff(joinpath(testfiles_path, "meg", "test_raw.fif"))
p_ssp = generate_ssp_projectors(m_ssp)
@test size(p_ssp.U, 2) == 3 &&
      p_ssp.ssp_projectors * p_ssp.ssp_projectors ≈ p_ssp.ssp_projectors
m_p = apply_ssp_projectors(m_ssp)
@test apply_ssp_projectors(m_p).data ≈ m_p.data

##
## values: SciPy 1.17 / MNE-Python 1.13.2 references, synthetic signals, formulas
##

eeg = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
eb = epoch(eeg; ep_len = 10)
keep_epoch!(eb; ep = 1:10)
load_locs!(
    eb;
    file_name = joinpath(testfiles_path, "locs", "standard-10-20-cap19-elmiko.ced"),
)
fs = 256
tt = (0:(4 * fs - 1)) ./ fs
xm = sin.(2π * 5 .* tt) .+ 0.5 .* sin.(2π * 60 .* tt) .+ 0.3 .* cos.(2π * 90 .* tt)
# amplitude of a sinusoid at f in the middle of a signal (least squares)
sine_amp(s, f) = (
    mid = 257:768;
    A = [sin.(2π * f .* tt[mid]) cos.(2π * f .* tt[mid])];
    hypot((A \ s[mid])...)
)

@info "Test: filter_create() / _filter_apply() vs SciPy / MNE"
# MNE filter_data(method = "iir", iir_params = (order = 4, ftype = "butter", output = "sos"), phase = "zero")
f = filter_create(; fprototype = :butterworth, ftype = :lp, cutoff = 30, fs = fs, order = 4)
@test NA._filter_apply(xm; flt = f)[[401, 513, 601]] ≈
      [-0.9244172619059996, 6.06058617302202e-07, -0.98116451395666] atol = 1e-12
f = filter_create(; fprototype = :butterworth, ftype = :hp, cutoff = 40, fs = fs, order = 4)
@test NA._filter_apply(xm; flt = f)[[401, 513, 601]] ≈
      [-0.704915844879155, 0.2999917628471555, -0.07129865301596978] atol = 1e-12
# scipy.signal.firwin(101, 30, window = "hamming", fs = 256)
f = filter_create(; fprototype = :fir, ftype = :lp, cutoff = 30, fs = fs, order = 101)
@test length(f) == 101
@test f[1:3] ≈ [-0.00039415085773660165, -0.0005255662713842926, -0.0003925985049683375] atol =
    1e-15
@test sum(f) ≈ 1.0
# scipy.signal.remez(101, [0, 28, 32, 128], [1, 0], fs = 256)
f = filter_create(;
    fprototype = :remez,
    ftype = :lp,
    cutoff = 30,
    fs = fs,
    order = 101,
    bw = 4,
)
@test f[1:3] ≈ [-0.0010783991016224733, -0.011648688737594769, -0.0011394905586340003] atol =
    1e-12
# scipy.signal.iirnotch(50, 25, fs = 256)
f = filter_create(; fprototype = :iirnotch, cutoff = 50, fs = fs, bw = 2)
@test [f.b0, f.b1, f.b2] ≈ [0.9760395733504627, -0.6576356575420848, 0.9760395733504627]
@test [f.a1, f.a2] ≈ [-0.6576356575420848, 0.9520791467009253]
# |H(f)| of scipy.signal.cheby1(4, 0.5, 30), cheby2(4, 20, 30), ellip(4, 0.5, 20, 30) at 5, 20, 29, 31, 45, 80 Hz
fr = [5.0, 20, 29, 31, 45, 80]
for (p, ref) in (
    (
        :chebyshev1,
        [
            0.9629080387446526,
            0.9490149558771923,
            0.9868240257223284,
            0.867296802722799,
            0.08728069796786471,
            0.0016906547989606268,
        ],
    ),
    (
        :chebyshev2,
        [
            0.9999996629508234,
            0.9383994834987681,
            0.1648264095457529,
            0.04838851547390617,
            0.09073270752540165,
            0.050573680748433526,
        ],
    ),
    (
        :elliptic,
        [
            0.9541360941244506,
            0.9824598868041596,
            0.9999988024626586,
            0.7061632202106207,
            0.07599550817942868,
            0.06624646323565964,
        ],
    ))
    local f = filter_create(;
        fprototype = p,
        ftype = :lp,
        cutoff = 30,
        fs = fs,
        order = 4,
        rp = 0.5,
        rs = 20,
    )
    @test abs.(NA.DSP.freqresp(f, 2π .* fr ./ fs)) ≈ ref atol = 1e-10
end
@test_throws ArgumentError filter_create(;
    fprototype = :butterworth,
    ftype = :lp,
    cutoff = 30,
    fs = fs,
)
@test_throws ArgumentError filter_create(;
    fprototype = :firls,
    ftype = :lp,
    cutoff = 30,
    fs = fs,
    order = 101,
)
@test_throws ArgumentError filter_create(;
    fprototype = :fir,
    ftype = :hp,
    cutoff = 30,
    fs = fs,
    order = 100,
)
@test_throws ArgumentError filter_create(;
    fprototype = :iirnotch,
    cutoff = 127,
    fs = fs,
    bw = 4,
)

@info "Test: filter() responses (all prototypes and types)"
# synthetic mixture of 5, 30 and 60 Hz sines: pass bands kept, stop bands removed (two-pass)
xs = sin.(2π * 5 .* tt) .+ sin.(2π * 30 .* tt) .+ sin.(2π * 60 .* tt)
designs = Dict(
    :lp => (40, [5], [60]),
    :hp => (20, [30, 60], [5]),
    :bp => ((20, 40), [30], [5, 60]),
    :bs => ((20, 40), [5, 60], [30]),
)
for p in (:butterworth, :chebyshev1, :chebyshev2, :elliptic, :fir, :firls, :remez),
    (ft, (c, keep, stop)) in designs

    local kw, lo
    kw =
        p in (:butterworth, :chebyshev1, :chebyshev2, :elliptic) ?
        (order = 6, rp = 0.5, rs = 40) :
        p === :fir ? (order = 151,) : (order = 151, bw = 6)
    p in (:butterworth,) && (kw = (order = 6,))
    local f = filter_create(; fprototype = p, ftype = ft, cutoff = c, fs = fs, kw...)
    local y = NA._filter_apply(xs; flt = f)
    # Chebyshev I / elliptic: pass-band ripple rp = 0.5 dB (twice for two-pass filtering); Chebyshev II:
    # the cutoff is the stop-band edge, so frequencies near it are in the transition band
    lo = p in (:chebyshev1, :elliptic) ? 10^(-2 * 0.5 / 20) - 0.02 : 0.9
    for k in keep
        p === :chebyshev2 && ft === :hp && k == 30 && continue
        @test lo <= sine_amp(y, k) <= 1.02
    end
    for s in stop
        @test sine_amp(y, s) < 0.05
    end
end

@info "Test: two-pass FIR filtering of long signals"
# DSP.filtfilt(b, x) filtered in place and was corrupted when filt! used FFT overlap-save (DSP.jl ≤ 0.8.6)
# reference: forward and reverse convolution (the middle is unaffected by the edge extension)
xl = randn(NA.Random.MersenneTwister(1), 100_000) .+ 100
f = filter_create(; fprototype = :fir, ftype = :hp, cutoff = 0.5, fs = fs, bw = 0.5)
fc(v) =
    NA.DSP.conv(v, f)[((length(f) - 1) ÷ 2 + 1):((length(f) - 1) ÷ 2 + length(
        v,
    ))]
yl = NA._filter_apply(xl; flt = f)
@test yl[20_000:80_000] ≈ reverse(fc(reverse(fc(xl))))[20_000:80_000] atol = 1e-9
@test_throws ArgumentError NA._filter_apply(xl[1:(length(f) - 1)]; flt = f)

@info "Test: filter() / filter_apply() / filter!() on objects"
f = filter_create(; fprototype = :butterworth, ftype = :lp, cutoff = 30, fs = fs, order = 4)
e_f = filter_apply(eb; ch = "Fp1", flt = f, report = false)
@test e_f.data[1, :, 3] ≈ NA._filter_apply(eb.data[1, :, 3]; flt = f)
@test e_f.data[2, :, :] == eb.data[2, :, :]
e_tmp = deepcopy(eb)
filter_apply!(e_tmp; ch = "Fp1", flt = f, report = false)
@test e_tmp.data == e_f.data
@test NA._filter_one(eb, 1, 3, f, :twopass) ≈ e_f.data[1, :, 3]
@test NA._filter_one(eb, 1, 3, f, :onepass) ≈
      NA.DSP.filt(f, eb.data[1, :, 3])
e_f2 = NA.filter(
    eb;
    ch = "Fp1",
    fprototype = :butterworth,
    ftype = :lp,
    cutoff = 30,
    order = 4,
    report = false,
)
@test e_f2.data ≈ e_f.data
e_tmp = deepcopy(eb)
NA.filter!(
    e_tmp;
    ch = "Fp1",
    fprototype = :butterworth,
    ftype = :lp,
    cutoff = 30,
    order = 4,
    report = false,
)
@test e_tmp.data ≈ e_f.data

@info "Test: filter_order() / filter_report() / filter helpers"
# FIR: N = ⌈k fs / bw⌉ (Hamming k = 3.3), odd; FIRLS/Remez: harris' rule ⌈A/22 · fs / bw⌉
@test filter_order(; fprototype = :fir, fs = 256, bw = 2) == 423
@test filter_order(; fprototype = :fir, fs = 256, bw = 2, window = :blackman) == 705
@test filter_order(; fprototype = :firls, fs = 256, bw = 2) == 309
@test filter_order(; fprototype = :remez, fs = 256, bw = 2, rs = 44) == 257
@test_throws ArgumentError filter_order(; fprototype = :butterworth, fs = 256, bw = 2)
@test_throws ArgumentError filter_order(; fprototype = :fir, fs = 256, bw = 0)
f = filter_create(; fprototype = :butterworth, ftype = :lp, cutoff = 30, fs = fs, order = 4)
rep = filter_report(
    f;
    fs = fs,
    ftype = :lp,
    cutoff = 30,
    bw = 10,
    fcheck = [5.0, 30.0, 60.0],
    verbose = false,
)
# two-pass Butterworth: -6 dB at the cutoff
@test rep.gain_at[30.0] ≈ -6.02 atol = 0.05
@test rep.gain_at[5.0] ≈ 0 atol = 0.01
@test rep.gain_at[60.0] < -40
@test rep.summary isa String
@test_throws ArgumentError filter_report(f; fs = fs, fcheck = [200.0], verbose = false)
@test NA._fir_window(:hamming, 11) == NA.DSP.hamming(11)
@test NA._fir_window(:rect, 4) == ones(4)
@test NA._transition_edges(:lp, 30, 4) == [(28.0, 32.0)]
@test NA._transition_edges(:bp, (10, 20), 2) == [(9.0, 11.0), (19.0, 21.0)]
@test NA._check_edges(:lp, 30, 4, 128; strict = true) === nothing
@test_throws ArgumentError NA._check_edges(:lp, 126, 8, 128; strict = true)

@info "Test: csd() vs MNE"
# MNE compute_current_source_density(sphere = (0, 0, 0, 1), lambda2 = 1e-5, stiffness = 4,
# n_legendre_terms = 8), EEG channels on the unit sphere; V/m² × 10⁶ (μV)
e2 = keep_epoch(eb; ep = 1:2)
c = csd(e2)
@test c.data[1, [1, 2, 101, 512], 1] ≈
      [-1692.0568207927302, -1775.5717618275437, 659.987805703435, 603.4875914557678] rtol =
    1e-9
@test c.data[10, [1, 2, 101, 512], 1] ≈
      [-1962.2371848290109, -545.3811613543534, -136.083974881286, -1501.146212469763] rtol =
    1e-9
@test c.header.recording[:data_type] == "csd"
@test c.header.recording[:unit][1] == "μV/m²"
# electrode positions are projected onto the unit sphere: the radius does not matter
e_tmp = deepcopy(e2)
e_tmp.locs[!, :loc_x] .*= 2;
e_tmp.locs[!, :loc_y] .*= 2;
e_tmp.locs[!, :loc_z] .*= 2
@test csd(e_tmp).data ≈ c.data
G, H = gh(e2.locs)
@test G ≈ G' && H ≈ H'
@test_throws ArgumentError csd(e2; m = 1)

@info "Test: reference values"
ch_eeg = get_channel(eb; ch = get_channel(eb; type = "eeg"))
e_r = reference(eb; method = :avg)
@test e_r.data[ch_eeg, :, :] ≈
      eb.data[ch_eeg, :, :] .- sum(eb.data[ch_eeg, :, :]; dims = 1) ./ length(ch_eeg)
# MNE set_eeg_reference("average"): Fp1, sample 101 of the first 2 s
@test e_r.data[1, 101, 1] ≈ 27.5266006673819 rtol = 1e-10
@test e_r.header.recording[:reference] == "average"
a1 = get_channel(eb; ch = "A1")[1]
a2 = get_channel(eb; ch = "A2")[1]
e_r = reference(eb; method = :a)
@test e_r.data[1, :, :] ≈ eb.data[1, :, :] .- (eb.data[a1, :, :] .+ eb.data[a2, :, :]) ./ 2
e_r = reference(eb; method = :custom, ref_list = ["Fp1-F3", "Cz"], ref_name = "test")
@test e_r.data[1, :, :] ≈ eb.data[1, :, :] .- eb.data[3, :, :]
@test labels(e_r)[1] == "Fp1-F3"
@test e_r.header.recording[:reference] == "test"
e_r = reference(e10; method = :custom, ref_list = ["Fp1-F3", "Cz"])
lfp1 = e10.locs[NA._find_bylabel(e10.locs, "Fp1"), :]
lf3 = e10.locs[NA._find_bylabel(e10.locs, "F3"), :]
lm = e_r.locs[NA._find_bylabel(e_r.locs, "Fp1-F3"), :]
pm = [lm.loc_x, lm.loc_y, lm.loc_z]
p1 = [lfp1.loc_x, lfp1.loc_y, lfp1.loc_z]
p2 = [lf3.loc_x, lf3.loc_y, lf3.loc_z]
@test LinearAlgebra.norm(pm) ≈ (LinearAlgebra.norm(p1) + LinearAlgebra.norm(p2)) / 2
@test LinearAlgebra.normalize(pm) ≈ LinearAlgebra.normalize(p1 .+ p2)
@test lm.loc_radius_sph ≈ LinearAlgebra.norm(pm)
@test e_r.locs[NA._find_bylabel(e_r.locs, "Cz"), :loc_x] ==
      e10.locs[NA._find_bylabel(e10.locs, "Cz"), :loc_x]
@test isempty(NA._find_bylabel(e_r.locs, "Fp1"))
e_r = reference(e10; method = :custom, ref_list = ["Fp1-F3", "Cz"], loc = :first)
lm = e_r.locs[NA._find_bylabel(e_r.locs, "Fp1-F3"), :]
@test lm.loc_x == lfp1.loc_x && lm.loc_theta == lfp1.loc_theta
@test_throws ArgumentError reference(e10; method = :custom, loc = :last)
@test NA._parse_montage_entry("Fp1-F3", ["Fp1", "F3"]) == ("Fp1", "F3")
@test NA._parse_montage_entry("Fp1", ["Fp1", "F3"]) == ("Fp1", nothing)
@test NA._parse_montage_entry("A-B-C", ["A-B", "C"]) == ("A-B", "C")
@test_throws ArgumentError NA._parse_montage_entry("X-Y", ["Fp1"])
@test NA._eeg_ch_idx(eb) == ch_eeg
@test NA._inv_dist_weights([0.0 2.0; Inf 0.5]) == [0.0 0.5; 0.0 2.0]
@test NA._lap_name("planar", 4, true, true) ==
      "weighted planar Laplacian (median, 4)"
lo = NA._locs_ch_order(eb, [3, 1])
@test lo[!, :label] == ["F3", "Fp1"]
d = NA._locs_gc_dist(lo)
@test d[1, 1] ≈ 0 atol = 1e-7
@test d[1, 2] ≈ acos(
    clamp(
        sum(
            collect(lo[1, [:loc_x, :loc_y, :loc_z]]) .*
            collect(lo[2, [:loc_x, :loc_y, :loc_z]]),
        ) /
        (
            NA.norm(collect(lo[1, [:loc_x, :loc_y, :loc_z]])) *
            NA.norm(collect(lo[2, [:loc_x, :loc_y, :loc_z]]))
        ), -1, 1),
)
px, py = NA._locs_polar_xy(lo)
@test px ≈ lo.loc_radius .* cosd.(lo.loc_theta) && py ≈ lo.loc_radius .* sind.(lo.loc_theta)
ch_l, s_l = NA._laplacian_reference(
    eb;
    nn = 3,
    weighted = false,
    med = false,
    spherical = true,
)
@test ch_l == ch_eeg && size(s_l) == (length(ch_eeg), 2560, 10)
# methods and their arguments
@test_throws UndefKeywordError reference(eb)
@test_throws ArgumentError reference(eb; method = :xyz)
@test_throws "available: type" reference(eb; method = :a, med = true)
@test_throws ArgumentError interpolate_channel(eb; ch = "Cz", method = :xyz)
@test_throws "available: ep, seg" interpolate_channel(
    eb;
    ch = "Cz",
    method = :sph,
    ep_ref = 2,
)
@test_throws "one channel" interpolate_channel(eb; ch = ["Cz", "Pz"], method = :pl)
# default method: spherical splines
let r = interpolate_channel(eb; ch = "Cz")
    @test r.data == interpolate_channel(eb; ch = "Cz", method = :sph).data
    @test startswith(r.history[end], "interpolate_channel(obj; ch=\"Cz\", method=:sph, ep=")
end
@test reference(eb; method = :a).history[end] == "reference(obj; method=:a, type=:l)"
# the labels and locations are kept, the reference is in the header
for (f, r) in (
    (o -> reference(o; method = :avg), "average"),
    (o -> reference(o; method = :avg, med = true), "median"),
    (o -> reference(o; method = :avg, average = false), "sum"),
    (
        o -> reference(o; method = :avg, exclude_fpo = true),
        "average (without Fp1, Fp2, O1, O2)",
    ),
    (
        o -> reference(o; method = :avg, weighted = true, exclude_current = true),
        "average (weighted; without the current channel)",
    ),
    (o -> reference(o; method = :ce, ch = ["A1", "A2"]), "common (A1, A2 averaged)"),
    (r_plap, "planar Laplacian (4)"),
    (
        o -> reference(o; method = :slap, nn = 3, weighted = true),
        "weighted spherical Laplacian (3)",
    ),
    (o -> reference(o; method = :rest, ndip = 500), "REST (3-shell sphere, 500 dipoles)"),
    (csd, "none (CSD)"),
)
    local o
    o = f(eb)
    @test labels(o) == labels(eb) && o.locs == eb.locs
    @test o.header.recording[:reference] == r
    @test o.data != eb.data
end
# twice: no change
@test reference(reference(eb; method = :avg); method = :avg).data ≈
      reference(eb; method = :avg).data
# montages: names of the channels are the pairs of electrodes
@test reference(eb; method = :custom).header.recording[:reference] == "longitudinal-BIP"
@test reference(eb; method = :custom, ref_list = ["Fp1-F3"]).header.recording[:reference] ==
      "bipolar"
@test reference(eb; method = :custom, ref_list = ["Fp1-F3", "Cz"]).header.recording[:reference] ==
      "custom"
e_tmp = deepcopy(eb)
NA._copy_into!(e_tmp, reference(eb; method = :avg))
@test e_tmp.data == reference(eb; method = :avg).data

@info "Test: resample() values"
# 10 Hz sine: down- and upsampling keep the waveform (away from the edges)
x = sin.(2π * 10 .* (0:2559) ./ 256)
y = NA._resample(x; old_sr = 256, new_sr = 128)
@test length(y) == 1280
@test maximum(abs.(y[200:1080] .- sin.(2π * 10 .* (199:1079) ./ 128))) < 1e-3
y = NA._resample(x; old_sr = 256, new_sr = 512)
@test length(y) == 5120
@test maximum(abs.(y[400:4700] .- sin.(2π * 10 .* (399:4699) ./ 512))) < 1e-3
@test NA._resample(x; old_sr = 256, new_sr = 256) == x
@test_throws ArgumentError NA._resample(x; old_sr = 0, new_sr = 256)
r = NA._resample_obj(eb, 128, "resample")
@test sr(r) == 128 && size(r.data, 2) == 1280
@test r.history[end] == "resample(obj; new_sr=128)"

@info "Test: detect_powerline()"
x =
    0.2 .* randn(NA.Random.MersenneTwister(3), 2560) .+
    sin.(2π * 50 .* (0:2559) ./ 256)
@test NA._detect_powerline(x; fs = 256) == 50.0
e_tmp = keep_epoch(eb; ep = 1)
e_tmp.data[1, :, 1] = x
@test detect_powerline(keep_channel(e_tmp; ch = "Fp1")) == 50.0
# only 50 or 60 Hz: a stronger 10 Hz rhythm is not power-line noise; 0 if there is none
tt_pl = (0:2559) ./ 256
x_pl =
    5 .* sin.(2π * 10 .* tt_pl) .+
    0.5 .* randn(NA.Random.MersenneTwister(4), 2560)
@test NA._detect_powerline(x_pl; fs = 256) == 0.0
@test NA._detect_powerline(x_pl .+ 0.5 .* sin.(2π * 60 .* tt_pl); fs = 256) ==
      60.0
@test NA._detect_powerline(x_pl .+ 0.5 .* sin.(2π * 50 .* tt_pl); fs = 256) ==
      50.0
@test NA._detect_powerline(
    x_pl .+ 0.5 .* sin.(2π * 50 .* tt_pl);
    fs = 256,
    pr = 100,
) == 0.0
@test NA._line_prominence(fill(1.0, 21), collect(40.0:60.0), 50) == 0
@test_throws ArgumentError NA._detect_powerline(x_pl; fs = 1)
e_tmp.data[1, :, 1] = x_pl
@test detect_powerline(keep_channel(e_tmp; ch = "Fp1")) == 0.0

@info "Test: interpolate_channel(; method = :ml)"
# constant model: the interpolated epoch = the mean of the channel in the reference epochs
cr = (x, y, x_new) -> fill(sum(y) / length(y), size(x_new, 1))
e_ml = interpolate_channel(eb; method = :ml, ch = "Cz", ep = 1, ep_ref = 2:4, model = cr)
cz = get_channel(eb; ch = "Cz")[1]
@test all(e_ml.data[cz, :, 1] .≈ sum(eb.data[cz, :, 2:4]) / (3 * 2560))
@test e_ml.data[cz, :, 2] == eb.data[cz, :, 2]
e_tmp = deepcopy(eb)
interpolate_channel!(e_tmp; method = :ml, ch = "Cz", ep = 1, ep_ref = 2:4, model = cr)
@test e_tmp.data == e_ml.data
@test_throws ArgumentError interpolate_channel(
    eb;
    method = :ml,
    ch = "Cz",
    ep = 1,
    ep_ref = 1:3,
    model = cr,
)
@test_throws ArgumentError interpolate_channel(
    eb;
    method = :ml,
    ch = "ECG",
    ep = 1,
    model = cr,
)
e_tmp = deepcopy(eb)
e_tmp.header.recording[:bad_channel][get_channel(eb; ch = "Cz")[1]] = true
@test !interpolate_channel(
    e_tmp;
    method = :ml,
    ch = "Cz",
    ep = 1,
    ep_ref = 2:4,
    model = cr,
    reset_bads = true,
).header.recording[:bad_channel][get_channel(eb; ch = "Cz")[1]]
interpolate_channel!(
    e_tmp;
    method = :ml,
    ch = "Cz",
    ep = 1,
    ep_ref = 2:4,
    model = cr,
    reset_bads = true,
)
@test !e_tmp.header.recording[:bad_channel][get_channel(eb; ch = "Cz")[1]]
# random forest: reproducible with the same rng, better than the mean of the channel
e_rf = interpolate_channel(
    eb; method = :ml, ch = "Cz", ep = 1, ntrees = 20, rng = NA.Random.Xoshiro(1),
)
@test e_rf.data ==
      interpolate_channel(
    eb; method = :ml, ch = "Cz", ep = 1, ntrees = 20, rng = NA.Random.Xoshiro(1),
).data
@test sum(abs2, e_rf.data[cz, :, 1] .- eb.data[cz, :, 1]) <
      0.5 * sum(abs2, eb.data[cz, :, 1] .- sum(eb.data[cz, :, 1]) / 2560)
@test_throws ArgumentError interpolate_channel(
    eb;
    method = :ml,
    ch = "Cz",
    ep = 1,
    model = :x,
)
@test_throws ArgumentError interpolate_channel(
    eb;
    method = :ml,
    ch = "Cz",
    ep = 1,
    ntrees = 0,
)
@test_throws ArgumentError interpolate_channel(
    eb;
    method = :ml,
    ch = "Cz",
    ep = nepochs(eb) + 1,
)
@test_throws ArgumentError interpolate_channel(
    eb; method = :ml, ch = "Cz", ep = 1, model = (x, y, x_new) -> [0.0],
)

@info "Test: _rf_fit(), _rf_predict()"
rf_rng = NA.Random.Xoshiro(1)
rf_x = randn(rf_rng, 3000, 5)
# step function of one feature: found by a tree that tries all features
rf_y = ifelse.(rf_x[:, 2] .> 0, 1.0, -1.0)
rf_t = NA._rf_fit(rf_x, rf_y; ntrees = 10, mtry = 5, rng = rf_rng)
@test all(t.feature[1] == 2 for t in rf_t)
@test all(abs(t.threshold[1]) < 0.05 for t in rf_t)
@test NA._rf_predict(rf_t, [0.0 2.0 0.0 0.0 0.0; 0.0 -2.0 0.0 0.0 0.0]) ≈
      [1, -1]
# non-linear function with an interaction: new samples; a large offset has no effect
rf_f(x) = @. sin(2 * x[:, 1]) + x[:, 2] * x[:, 3]
rf_xn = randn(rf_rng, 1000, 5)
rf_t = NA._rf_fit(
    rf_x, rf_f(rf_x); mtry = 3, rng = NA.Random.Xoshiro(2),
)
rf_p = NA._rf_predict(rf_t, rf_xn)
@test sum(abs2, rf_p .- rf_f(rf_xn)) < 0.3 * sum(abs2, rf_f(rf_xn))
rf_t = NA._rf_fit(
    rf_x, rf_f(rf_x) .+ 1e6; mtry = 3, rng = NA.Random.Xoshiro(2),
)
@test NA._rf_predict(rf_t, rf_xn) .- 1e6 ≈ rf_p atol = 1e-3
# constant response, constant feature: no split
rf_t = NA._rf_fit(rf_x, fill(0.1, 3000); ntrees = 2, rng = rf_rng)
@test all(length(t.feature) == 1 for t in rf_t)
rf_t = NA._rf_fit(ones(100, 1), randn(rf_rng, 100); ntrees = 2, rng = rf_rng)
@test all(length(t.feature) == 1 for t in rf_t)
@test_throws ArgumentError NA._rf_fit(rf_x, rf_y[1:10])
@test_throws ArgumentError NA._rf_fit(rf_x, rf_y; ntrees = 0)
@test_throws ArgumentError NA._rf_fit(rf_x, rf_y; mtry = 6)
@test_throws ArgumentError NA._rf_fit(rf_x, rf_y; min_leaf = 0)
@test_throws ArgumentError NA._rf_fit(fill(NaN, 10, 2), ones(10))

@info "Test: plinterpolate()"
ploc = eb.locs[NA._find_bylabel(eb.locs, labels(eb)[ch_eeg]), :]
pi_ = plinterpolate(eb.data[ch_eeg, 1, 1]; locs = ploc, ch = 1, ifactor = 50)
@test size(pi_.int_s) == (50, 50)
@test length(pi_.int_x) == 50 && all(isfinite, pi_.int_s)

@info "Test: read_cross_talk()"
ct = read_cross_talk(joinpath(testfiles_path, "meg", "SSS", "ct_sparse.fif"))
@test size(ct.decoupler, 1) == size(ct.decoupler, 2) == length(ct.ch_names)
@test all(NA.diag(ct.decoupler) .≈ 1)
@test_throws ArgumentError read_cross_talk(joinpath(testfiles_path, "no_such_file.fif"))
# gzip-compressed copy
let f = joinpath(mktempdir(), "ct_sparse.fif.gz")
    write(
        f,
        NA.CodecZlib.transcode(
            NA.CodecZlib.GzipCompressor,
            read(joinpath(testfiles_path, "meg", "SSS", "ct_sparse.fif")),
        ),
    )
    @test read_cross_talk(f).decoupler == ct.decoupler
end

@info "Test: edit_montage()"
@test_throws ArgumentError edit_montage(joinpath(testfiles_path, "no_such_file.mnt"))
if Sys.islinux()
    withenv("EDITOR" => "true") do
        @test edit_montage(joinpath(NA._PATH, "montages", "bip_long.mnt")) ===
              nothing
    end
end

@info "Test: small processing helpers"
# FIR frequency response at n frequencies (0 to Nyquist), also of filters longer than the FFT
for fir_n in (512, 9)
    fir_h = [
        0.1,
        0.4,
        -0.3,
        0.2,
        0.05,
        0.7,
        -0.2,
        0.3,
        0.1,
        0.6,
        0.2,
        -0.5,
        0.3,
        0.1,
        0.2,
        0.4,
        -0.1,
        0.3,
        0.2,
    ]
    fir_w = range(0, π; length = fir_n)
    @test NA._fir_freqresp(fir_h, fir_n) ≈
          [sum(fir_h[k] * cis(-w * (k - 1)) for k in eachindex(fir_h)) for w in fir_w]
end
ins_d = rand(4, 5, 2)
ins_o = NA._data_insert_ch(ins_d, 3, 2)
@test size(ins_o) == (6, 5, 2)
@test ins_o[[1, 2, 3, 6], :, :] == ins_d
@test NA._ssp_unit_scale("fT") == 1e15
@test NA._ssp_unit_scale("fT/cm") == 1e13
@test NA._ssp_unit_scale("T") == 1.0
s_i = reshape([1.0 2.0; 4.0 8.0], 2, 2, 1)
@test NA._intensity2od(s_i)[:, :, 1] ≈ -log.([1 / 1.5 2 / 1.5; 4 / 6 8 / 6])
z = NA._filter_g_analytic(2 .* cos.(2π * 10 .* (0:999) ./ 100); fs = 100, f = 10)
@test abs.(z[200:800]) ≈ fill(2.0, 601) atol = 1e-3
@test maximum(abs.(angle.(z[200:800] .* exp.(-im .* 2π * 10 .* (199:799) ./ 100)))) < 1e-3

@info "Test: Maxwell / cHPI helpers"
@test NA._sss_ncomp(8) == 80
@test NA._sss_ncomp(3) == 15
@test NA._sss_idx(1, -1) == 1
@test NA._sss_idx(2, 2) == 8
deg, ord = NA._sss_degrees_orders(2)
@test deg == [1, 1, 1, 2, 2, 2, 2, 2]
@test ord == [-1, 0, 1, -2, -1, 0, 1, 2]
@test NA._lfact(5) ≈ log(120)
@test NA._lfact(0) == 0.0
# dual numbers: value and gradient
d = NA._d3sqrt(NA._D3(4.0, 1.0, 0.0, 2.0))
@test (d.v, d.gx, d.gy, d.gz) == (2.0, 0.25, 0.0, 0.5)
@test NA._D3(3).v == 3.0 && NA._D3(3).gx == 0.0
# solid harmonics: gradients (dual numbers) = finite differences; regular harmonics of degree l scale as r^l
p0 = [0.03, -0.02, 0.07]
R, Ir = NA._sss_harmonics(p0, 3)
h = 1e-7
for k = 1:3
    e_k = zeros(3)
    e_k[k] = h
    Rp, Ip = NA._sss_harmonics(p0 .+ e_k, 3)
    Rm, Im = NA._sss_harmonics(p0 .- e_k, 3)
    local g = getfield.(R, (:gx, :gy, :gz)[k])
    @test g ≈ (getfield.(Rp, :v) .- getfield.(Rm, :v)) ./ (2h) rtol = 1e-5
    gi = getfield.(Ir, (:gx, :gy, :gz)[k])
    @test gi ≈ (getfield.(Ip, :v) .- getfield.(Im, :v)) ./ (2h) rtol = 1e-5
end
R2, _ = NA._sss_harmonics(2 .* p0, 3)
deg, _ = NA._sss_degrees_orders(3)
@test getfield.(R2, :v) ≈ getfield.(R, :v) .* 2.0 .^ deg
# rotations ↔ quaternions
q = [0.1, -0.2, 0.3]
Rq = NA._quat2rot(q)
@test Rq' * Rq ≈ NA.I(3) && NA.det(Rq) ≈ 1
@test NA._rot2quat(Rq) ≈ q
@test NA._hom(Rq, [1.0, 2.0, 3.0]) == [Rq [1.0, 2.0, 3.0]; 0 0 0 1]
# Kabsch: exact recovery of a rigid transform
A = randn(NA.Random.MersenneTwister(5), 6, 3)
B = (Rq * A')' .+ [0.1 -0.2 0.05]
Rk, tk = NA._kabsch(A, B)
@test Rk ≈ Rq && tk ≈ [0.1, -0.2, 0.05]
# Nelder-Mead: minimum of a quadratic
xm_, fm_ = NA._nelder_mead(x -> sum(abs2, x .- [1.0, -2.0]), [0.0, 0.0])
@test xm_ ≈ [1.0, -2.0] atol = 1e-4
@test fm_ < 1e-8
# orthonormal basis / pseudoinverse
Ao = [1.0 2.0; 2.0 4.0; 0.0 1.0]
Q = NA._orth(Ao)
@test Q' * Q ≈ NA.I(size(Q, 2))
@test Q * Q' * Ao ≈ Ao
Pi, nrm = NA._col_norm_pinv(Ao)
@test Pi ≈ NA.pinv(Ao)
# tSSS projector: a time course shared by both inputs is found
tk_ = sin.(2π .* (1:200) ./ 37)
U = NA._tsss_projector(
    0.01 .* randn(NA.Random.MersenneTwister(1), 5, 200) .+
    [1.0, 2, 3, 4, 5] * tk_',
    0.01 .* randn(NA.Random.MersenneTwister(2), 5, 200) .+
    [5.0, 4, 3, 2, 1] * tk_', 0.98)
@test size(U, 2) >= 1
@test abs(NA.norm(U' * tk_) / NA.norm(tk_)) > 0.9
# coil integration points: weights of a magnetometer sum to its area normal
meg_raw = import_fiff(joinpath(testfiles_path, "meg", "meg-test-fiff.fif"))
mr = meg_raw.header.recording
pts, wn, cidx = NA._sss_coil_points(
    mr[:coil_loc][mr[:magnetometers][1:2], :],
    mr[:coil_id][mr[:magnetometers][1:2]],
    NA.Matrix{Float64}(NA.I(4)),
)
@test size(pts, 2) == 3 && size(wn) == size(pts) && sort(unique(cidx)) == [1, 2]
@test size(NA._vv_mag_acc(0.0258), 2) == 4
@test size(NA._vv_mag_normal(0.0258), 2) == 4
cp_ = NA._chpi_coil_points(
    mr[:coil_loc][mr[:magnetometers][1:30], :],
    mr[:coil_id][mr[:magnetometers][1:30]],
)
@test size(cp_[1], 2) == 3
# dipole forward model and fit quality: the exact field of a dipole has goodness of fit 1
chpi_fwd(rq) = NA._chpi_mag_dipole_fwd(rq, cp_..., 30)
rq = [0.0, 0.0, 0.04]
b = chpi_fwd(rq) * [1e-8, 0.0, 2e-8]
@test NA._chpi_gof(rq, b, chpi_fwd) ≈ 1.0
@test NA._chpi_gof([0.0, 0.03, 0.0], b, chpi_fwd) < 1.0

@info "Test: SSS basis and helpers"
# a magnetic dipole at the expansion origin is a pure l = 1 internal multipole: its field on the
# coils lies in the span of the first 3 internal basis vectors
mag_i = mr[:magnetometers][1:20]
grad_i = mr[:gradiometers][1:20]
sel = vcat(mag_i, grad_i)
pts, wn, cidx = NA._sss_coil_points(
    mr[:coil_loc][sel, :],
    mr[:coil_id][sel],
    NA.Matrix{Float64}(NA.I(4)),
)
S_in, S_out = NA._sss_basis(pts, wn, cidx, length(sel), [0.0, 0.0, 0.0], 3, 2)
@test size(S_in) == (40, NA._sss_ncomp(3))
@test size(S_out) == (40, NA._sss_ncomp(2))
b =
    NA._chpi_mag_dipole_fwd([0.0, 0.0, 0.0], pts, wn, cidx, length(sel)) *
    [1e-8, -2e-8, 0.5e-8]
B1 = S_in[:, 1:3]
@test NA.norm(b .- B1 * (B1 \ b)) / NA.norm(b) < 1e-6
# an off-origin dipole needs higher orders
b2 =
    NA._chpi_mag_dipole_fwd([0.0, 0.02, 0.04], pts, wn, cidx, length(sel)) *
    [1e-8, 0.0, 0.0]
@test NA.norm(b2 .- B1 * (B1 \ b2)) / NA.norm(b2) > 1e-3
# information-based regularization returns a subset of the internal components
keep = NA._sss_regularize_in(
    hcat(S_in, S_out),
    size(S_in, 2),
    3,
    collect(1:size(S_out, 2)),
)
@test !isempty(keep) && all(in(1:size(S_in, 2)), keep)
# fine calibration orientation: unit columns; an orthogonal calibration frame is used as is
o0 = vec([1.0 0 0; 0 1 0; 0 0 1])
@test NA._fine_cal_orientation(o0, 2 .* o0) ≈ o0
oc = vec(NA._quat2rot([0.05, 0.0, 0.0]))
@test NA._fine_cal_orientation(o0, oc) ≈ oc
# calibration file that only rotates ez: the original frame is rotated onto the new ez
ez = [0.0, 0.1, 1.0] ./ NA.norm([0.0, 0.1, 1.0])
oz = vcat([1.0, 0, 0], [0.0, 1, 0], ez)
R_ = reshape(NA._fine_cal_orientation(o0, oz), 3, 3)
@test R_[:, 3] ≈ ez && R_' * R_ ≈ NA.I(3)
# average head transform of a buffer: one position → that position; two equal-length positions with
# opposite translations → zero translation
T1 = NA._hom(NA._quat2rot([0.1, 0.0, 0.0]), [0.01, 0.0, 0.0])
@test NA._sss_avg_trans([0], [T1], [[0.1, 0.0, 0.0, 0.01, 0.0, 0.0]], 10, 20) ==
      T1
Ta = NA._sss_avg_trans(
    [0, 15],
    [T1, T1],
    [[0.1, 0.0, 0.0, 0.01, 0.0, 0.0], [0.1, 0.0, 0.0, -0.01, 0.0, 0.0]],
    10,
    20,
)
@test Ta[1:3, 4] ≈ [0.0, 0.0, 0.0] atol = 1e-12
@test Ta[1:3, 1:3] ≈ NA._quat2rot([0.1, 0.0, 0.0])

@info "Test: in-place variants = non-mutating variants"
cmpdata(a, b) = a.data ≈ b.data && labels(a) == labels(b)
erp = average_epochs(eb)
for (f, f!, o, kw) in (
    (add_signal, add_signal!, eb, (ch = "Fp1", s = collect(1.0:2560))),
    (cbp, cbp!, eb, (ch = "Fp1", frq = 4)),
    (csd, csd!, eb, ()),
    (denoise, denoise!, eb, (ch = "Fp1", method = :fft)),
    (denoise, denoise!, eb, (ch = ["Fp1", "Fp2", "F3"], method = :wien)),
    (denoise, denoise!, eb, (ch = "Fp1", method = :dwd, wt = wavelet(WT.haar))),
    (NA.derivative, derivative!, eb, (ch = "Fp1",)),
    (detrend, detrend!, eb, (ch = "Fp1", type = :linear)),
    (filter_g, filter_g!, eb, (ch = "Fp1", f = 20)),
    (smooth, smooth!, eb, (ch = "Fp1", method = :mavg, k = 2)),
    (smooth, smooth!, eb, (ch = "Fp1", method = :mmed, k = 2)),
    (smooth, smooth!, eb, (ch = "Fp1", method = :poly)),
    (smooth, smooth!, eb, (ch = "Fp1", method = :sg)),
    (NA.normalize, NA.normalize!, eb, (ch = "Fp1", method = :zscore)),
    (normpower, normpower!, eb, (ch = "Fp1",)),
    (remove_dc, remove_dc!, eb, (ch = "Fp1",)),
    (taper, taper!, eb, (ch = "Fp1", t = NA.DSP.hanning(2560))),
    (wbp, wbp!, eb, (ch = "Fp1", frq = 4)),
    (reference, reference!, eb, (method = :avg,)),
    (reference, reference!, eb, (method = :a,)),
    (reference, reference!, eb, (method = :ce, ch = "Fp1")),
    (reference, reference!, eb, (method = :plap,)),
    (reference, reference!, eb, (method = :slap,)),
    (reference, reference!, eb, (method = :rest, ndip = 500)),
    (reference, reference!, eb, (method = :custom,)),
    (resample, resample!, eb, (new_sr = 128,)),
    (downsample, downsample!, eb, (new_sr = 128,)),
    (upsample, upsample!, eb, (new_sr = 512,)),
    (interpolate_channel, interpolate_channel!, eb, (method = :lr, ch = "Cz", ep = 1)),
    (interpolate_channel, interpolate_channel!, eb, (method = :pl, ch = "Cz", ep = 1)),
    (
        artrem_cwd,
        artrem_cwd!,
        eb,
        (ch = "Fp1", ep = 1, tseg = (0.2, 0.4), fseg = (10, 12.5)),
    ),
    (denoise, denoise!, eb, (ch = "Fp1", method = :cwd, nf = 50)),
    (sort_epochs, sort_epochs!, erp, (s = collect(nepochs(erp):-1:2),)),
    (intensity2od, intensity2od!, nirs, ()),
)
    local o2
    o2 = deepcopy(o)
    f!(o2; kw...)
    @test cmpdata(o2, f(o; kw...))
end
n_od = intensity2od(nirs)
n_tmp = deepcopy(n_od)
od2conc!(n_tmp)
@test n_tmp.data ≈ od2conc(n_od).data
pc, _, _, pc_model = pca_decompose(eb; ch = "all", n = 4)
e_tmp = deepcopy(eb)
pca_reconstruct!(e_tmp; ch = "all", pc = pc, pc_model = pc_model)
@test e_tmp.data ≈ pca_reconstruct(eb; ch = "all", pc = pc, pc_model = pc_model).data
ica_d = ica_decompose(eeg; ch = "all", n = 5, iter = 10)
e_tmp = deepcopy(eeg)
ica_remove!(e_tmp; ch = "all", ic_idx = 1:2, ic = ica_d.ic, ic_mw = ica_d.ic_mw)
@test e_tmp.data ≈
      ica_remove(eeg; ch = "all", ic_idx = 1:2, ic = ica_d.ic, ic_mw = ica_d.ic_mw).data
e_tmp = keep_epoch(eb; ep = 1)
m_tmp = deepcopy(m_ssp)
apply_ssp_projectors!(m_tmp)
@test m_tmp.data ≈ apply_ssp_projectors(m_ssp).data
r_tmp = deepcopy(raw)
maxwell_filter!(r_tmp; origin = o, regularize = :none)
@test r_tmp.data ≈ maxwell_filter(raw; origin = o, regularize = :none).data
e_tmp = keep_epoch(eb; ep = 1)
detect_powerline!(e_tmp)
@test e_tmp.header.recording[:line_frequency] == detect_powerline(keep_epoch(eb; ep = 1)) ||
      e_tmp.header.recording[:line_frequency] isa Real

@info "Test: process values (synthetic)"
# derivative of a linear ramp; detrend removes a linear trend; remove_dc removes the mean
@test NA._derivative(2.0 .* collect(1:10))[2:9] ≈ fill(2.0, 8)
x = 3.0 .* (1:100) .+ sin.(2π .* (1:100) ./ 20)
@test NA._detrend(x; type = :linear) ≈
      NA._detrend(sin.(2π .* (1:100) ./ 20); type = :linear) atol = 1e-10
@test sum(NA._remove_dc(x)) ≈ 0 atol = 1e-9
# taper: elementwise product
@test NA._taper([1.0, 2.0, 3.0]; t = [0.0, 0.5, 1.0]) == [0.0, 1.0, 3.0]
# moving average of a constant, Savitzky-Golay of a polynomial of its order
@test NA._filter_sg(collect(1.0:50) .^ 2; order = 2, window = 11)[10:40] ≈
      (collect(10.0:40)) .^ 2 rtol = 1e-8
# normalize: z-score of a NEURO channel
# bych = false: the selected data are normalized jointly (all epochs); bych = true: per channel and epoch
e_n = NA.normalize(eb; ch = "Fp1", method = :zscore)
@test sum(e_n.data[1, :, :]) ≈ 0 atol = 1e-6
@test NA.Statistics.std(vec(e_n.data[1, :, :])) ≈ 1
e_n = NA.normalize(eb; ch = "Fp1", method = :zscore, bych = true)
@test sum(e_n.data[1, :, 3]) ≈ 0 atol = 1e-8
@test NA.Statistics.std(e_n.data[1, :, 3]) ≈ 1
# add_signal adds the signal to every epoch
e_a = add_signal(eb; ch = "Fp1", s = collect(1.0:2560))
@test e_a.data[1, :, 4] == eb.data[1, :, 4] .+ (1.0:2560)
@test e_a.data[2, :, 4] == eb.data[2, :, 4]

@info "Test: remove_powerline() values"
# 10 Hz signal + 50 Hz line noise (+ a little noise): the 50 Hz component is removed, 10 Hz kept
e_pl = keep_epoch(epoch(eeg; ep_len = 20); ep = 1)
tp_ = (0:(epoch_len(e_pl) - 1)) ./ sr(e_pl)
e_pl.data[1, :, 1] =
    sin.(2π * 10 .* tp_) .+ sin.(2π * 50 .* tp_) .+
    0.05 .* randn(NA.Random.MersenneTwister(1), length(tp_))
e_out, df_pl = remove_powerline(e_pl; ch = "Fp1", pl_frq = 50)
amp_f(s, f) = (
    mid = 1001:(length(s) - 1000);
    A = [sin.(2π * f .* tp_[mid]) cos.(2π * f .* tp_[mid])];
    hypot((A \ s[mid])...)
)
@test amp_f(e_out.data[1, :, 1], 50) < 0.05
@test amp_f(e_out.data[1, :, 1], 10) > 0.95
@test df_pl[1, :channel] == "Fp1" && df_pl[1, :frequency] == 50 && df_pl[1, :bandwidth] > 0
# the removed frequencies are recorded in :notch
@test e_out.header.recording[:notch][1] ==
      Float64.(df_pl[df_pl.channel .== "Fp1", :frequency])
@test isempty(e_out.header.recording[:notch][2])
# only channels with a peak are filtered; no harmonic in this signal
@test nrow(df_pl) == 1
# other channels are not modified
@test e_out.data[2, :, 1] == e_pl.data[2, :, 1]
# harmonics: 50 Hz + 100 Hz removed; a channel without line noise is not modified
e_pl.data[1, :, 1] =
    sin.(2π * 10 .* tp_) .+ sin.(2π * 50 .* tp_) .+ 0.3 .* sin.(2π * 100 .* tp_) .+
    0.05 .* randn(NA.Random.MersenneTwister(1), length(tp_))
e_pl.data[2, :, 1] =
    sin.(2π * 10 .* tp_) .+
    0.05 .* randn(NA.Random.MersenneTwister(2), length(tp_))
e_out, df_pl = remove_powerline(e_pl; ch = ["Fp1", "Fp2"], pl_frq = 50)
@test df_pl[!, :channel] == ["Fp1", "Fp1"] && df_pl[!, :frequency] == [50, 100]
@test amp_f(e_out.data[1, :, 1], 50) < 0.05 && amp_f(e_out.data[1, :, 1], 100) < 0.03
@test amp_f(e_out.data[1, :, 1], 10) > 0.95
@test e_out.data[2, :, 1] == e_pl.data[2, :, 1]
# 60 Hz
e_pl.data[1, :, 1] =
    sin.(2π * 10 .* tp_) .+ sin.(2π * 60 .* tp_) .+
    0.05 .* randn(NA.Random.MersenneTwister(1), length(tp_))
e_out, df_pl = remove_powerline(e_pl; ch = "Fp1", pl_frq = 60)
@test df_pl[!, :frequency] == [60] && amp_f(e_out.data[1, :, 1], 60) < 0.05
@test_throws ArgumentError remove_powerline(e_pl; ch = "Fp1", pl_frq = 0)
@test_throws ArgumentError remove_powerline(e_pl; ch = "Fp1", pl_frq = 50, d = 0)
@test_throws ArgumentError remove_powerline(epoch(eeg; ep_len = 10); ch = "Fp1")

@info "Test: remove_powerline(method = :zapline)"
# 19 EEG channels, 120 s: low-pass "brain" activity mixed over the channels + line noise
# (50 Hz and 100 Hz) with one spatial pattern
e_zl = keep_epoch(epoch(eeg; ep_len = 120); ep = 1)
ch_zl = get_channel(e_zl; ch = "eeg")
rng_zl = NA.Random.MersenneTwister(5)
n_zl = epoch_len(e_zl)
tz = (0:(n_zl - 1)) ./ sr(e_zl)
brain =
    NA._zl_smooth(randn(rng_zl, n_zl, 8), 8) * randn(rng_zl, 8, length(ch_zl))
line =
    (sin.(2π * 50 .* tz) .+ 0.3 .* sin.(2π * 100 .* tz .+ 1)) *
    randn(rng_zl, 1, length(ch_zl))
e_zl.data[ch_zl, :, 1] = permutedims(brain .+ 3 .* line)
rel_err(e) =
    LinearAlgebra.norm(permutedims(e.data[ch_zl, :, 1]) .- brain) /
    LinearAlgebra.norm(brain)
@test rel_err(e_zl) > 1
e_out, df_zl =
    remove_powerline(e_zl; ch = "eeg", pl_frq = 50, method = :zapline, chunk = :none)
@test rel_err(e_out) < 0.05
@test nrow(df_zl) == 1 && df_zl[1, :nremove] == 1
@test df_zl[1, :reduction] > 20 && df_zl[1, :prominence] < 2
@test df_zl[1, :start] == 0 && df_zl[1, :stop] == 120
@test occursin("method=:zapline", e_out.history[end])
# other channels are not modified
ch_other = setdiff(1:nchannels(e_zl), ch_zl)
@test e_out.data[ch_other, :, 1] == e_zl.data[ch_other, :, 1]
# fixed chunks; a fixed number of components
_, df_zl =
    remove_powerline(e_zl; ch = "eeg", method = :zapline, chunk = :fixed, chunk_len = 40)
@test df_zl.start == [0, 40, 80] && all(df_zl.nremove .== 1)
_, df_zl = remove_powerline(e_zl; ch = "eeg", method = :zapline, chunk = :none, nremove = 2)
@test df_zl[1, :nremove] == 2
# adaptive chunks cover the signal
_, df_zl = remove_powerline(e_zl; ch = "eeg", method = :zapline, min_chunk = 20)
@test df_zl[1, :start] == 0 && df_zl[end, :stop] == 120
@test all(df_zl.stop[1:(end - 1)] .== df_zl.start[2:end])
# the in-place version
e_tmp = deepcopy(e_zl)
remove_powerline!(e_tmp; ch = "eeg", method = :zapline, chunk = :none)
@test rel_err(e_tmp) < 0.05
# heavily contaminated: line noise in 6 components (amplitude-modulated sources); the default
# max_prop = 0.2 allows 3 of 19 components, a larger max_prop removes more of the noise
line6 =
    reduce(
        hcat,
        [(1 .+ 0.5 .* sin.(2π * 0.05 * k .* tz)) .* sin.(2π * 50 .* tz .+ k) for k = 1:6],
    ) *
    randn(rng_zl, 6, length(ch_zl))
e_tmp.data[ch_zl, :, 1] = permutedims(brain .+ 3 .* line6)
e_out, df_zl = remove_powerline(e_tmp; ch = "eeg", method = :zapline, chunk = :none)
@test df_zl[1, :nremove] == 3 && df_zl[1, :prominence] > 10
e_out2, df_zl2 =
    remove_powerline(e_tmp; ch = "eeg", method = :zapline, chunk = :none, max_prop = 0.35)
@test df_zl2[1, :nremove] > 3 && df_zl2[1, :prominence] < df_zl[1, :prominence]
# flat chunk: unchanged, reported with 0 removed components
e_tmp = deepcopy(e_zl)
r_flat = (40 * sr(e_tmp) + 1):(80 * sr(e_tmp))
e_tmp.data[ch_zl, r_flat, 1] .= 0
for nremove in (:auto, 2)
    local e_out, df_zl
    e_out, df_zl = remove_powerline(
        e_tmp;
        ch = "eeg",
        method = :zapline,
        chunk = :fixed,
        chunk_len = 40,
        nremove = nremove,
    )
    @test all(iszero, e_out.data[ch_zl, r_flat, 1])
    @test all(isfinite, e_out.data)
    @test df_zl.start == [0, 40, 80]
    @test df_zl.nremove[2] == 0 && all(>(0), df_zl.nremove[[1, 3]])
    @test isnan(df_zl.reduction[2]) && isnan(df_zl.prominence[2])
end
@test_throws ArgumentError remove_powerline(e_zl; ch = "Fp1", method = :zapline)
@test_throws ArgumentError remove_powerline(e_zl; ch = "eeg", method = :zapline, chunk = :x)
@test_throws ArgumentError remove_powerline(
    e_zl;
    ch = "eeg",
    method = :zapline,
    nremove = 19,
)
@test_throws ArgumentError remove_powerline(
    e_zl;
    ch = "eeg",
    method = :zapline,
    nremove = :x,
)
@test_throws ArgumentError remove_powerline(e_zl; ch = "eeg", method = :x)

@info "Test: remove_powerline(method = :cleanline)"
# one channel: 10 Hz signal + line noise at 50 Hz and 100 Hz (+ a little noise)
e_cl = deepcopy(e_pl)
e_cl.data[1, :, 1] =
    sin.(2π * 10 .* tp_) .+ sin.(2π * 50 .* tp_ .+ 0.4) .+ 0.3 .* sin.(2π * 100 .* tp_) .+
    0.05 .* randn(NA.Random.MersenneTwister(1), length(tp_))
e_cl.data[2, :, 1] =
    sin.(2π * 10 .* tp_) .+
    0.05 .* randn(NA.Random.MersenneTwister(2), length(tp_))
e_out, df_cl = remove_powerline(e_cl; ch = "Fp1", pl_frq = 50, method = :cleanline)
@test amp_f(e_out.data[1, :, 1], 50) < 0.05 && amp_f(e_out.data[1, :, 1], 100) < 0.03
@test amp_f(e_out.data[1, :, 1], 10) > 0.95
@test df_cl.channel == ["Fp1", "Fp1"] && df_cl.frequency == [50, 100]
@test all(df_cl.windows .== 1) && all(df_cl.reduction .> 20)
@test occursin("method=:cleanline", e_out.history[end])
# other channels are not modified
@test e_out.data[2:end, :, 1] == e_cl.data[2:end, :, 1]
# a channel without line noise is (almost) not changed
e_out, df_cl = remove_powerline(e_cl; ch = "Fp2", pl_frq = 50, method = :cleanline)
@test maximum(abs, e_out.data[2, :, 1] .- e_cl.data[2, :, 1]) < 0.05
@test all(df_cl.windows .< 0.2)
# in-place
e_tmp = deepcopy(e_cl)
remove_powerline!(
    e_tmp;
    ch = "Fp1",
    pl_frq = 50,
    method = :cleanline,
    wlen = 2,
    wstep = 0.5,
)
@test amp_f(e_tmp.data[1, :, 1], 50) < 0.05
@test_throws ArgumentError remove_powerline(e_cl; ch = "Fp1", method = :cleanline, p = 0)
@test_throws ArgumentError remove_powerline(
    e_cl;
    ch = "Fp1",
    method = :cleanline,
    wstep = 5,
)
@test_throws ArgumentError remove_powerline(e_cl; ch = "Fp1", method = :cleanline, wlen = 1)
@test_throws ArgumentError remove_powerline(
    e_cl;
    ch = "Fp1",
    method = :cleanline,
    wlen = 100,
)
@test_throws ArgumentError remove_powerline(
    e_cl;
    ch = "Fp1",
    method = :cleanline,
    maxiter = 0,
)

@info "Test: in-place and out-of-place versions"
e_io = epoch(eeg; ep_len = 10)
keep_epoch!(e_io; ep = 1:5)
load_locs!(
    e_io;
    file_name = joinpath(testfiles_path, "locs", "standard-10-20-cap19-elmiko.ced"),
)
# the in-place version modifies the object, the out-of-place version returns the same result
# and does not modify its input
for (f!, f, kw) in (
    (reference!, reference, (; method = :avg)),
    (reference!, reference, (; method = :ce, ch = "Cz")),
    (reference!, reference, (; method = :a, type = :i)),
    (reference!, reference, (; method = :plap)),
    (remove_dc!, remove_dc, (; ch = "eeg")),
    (
        NA.filter!,
        NA.filter,
        (; ch = "eeg", fprototype = :fir, ftype = :lp, cutoff = 30, bw = 5),
    ),
    (keep_channel!, keep_channel, (; ch = ["Fp1", "Cz"])),
    (delete_epoch!, delete_epoch, (; ep = 2)),
    (resample!, resample, (; new_sr = 128)),
    (interpolate_channel!, interpolate_channel, (; method = :pl, ch = "Fp1", ep = 1)),
    (interpolate_channel!, interpolate_channel, (; method = :sph, ch = "Fp1", ep = 1)),
    ((o; kw...) -> edit!(o, :channels; kw...), (o; kw...) -> edit(o, :channels; kw...),
        (; ch = "Fp1", name = "FP1")),
)
    e_in = deepcopy(e_io)
    local d0
    d0, l0, h0 = copy(e_io.data), copy(labels(e_io)), copy(e_io.history)
    e_oop = f(e_io; kw...)
    @test e_io.data == d0 && labels(e_io) == l0 && e_io.history == h0
    @test f!(e_in; kw...) === nothing
    @test e_in.data == e_oop.data
    @test labels(e_in) == labels(e_oop)
    @test e_in.history == e_oop.history
    @test e_in.markers == e_oop.markers
end
# common reference: a reference channel that is also re-referenced (copied before subtraction)
e_ce = reference(e_io; method = :ce, ch = "Cz")
@test all(iszero, e_ce.data[get_channel(e_ce; ch = "Cz"), :, :])
@test e_ce.header.recording[:reference] == "common (Cz)"

@info "Test: threaded loops"
# reference of the epochs: every channel is denoised as when it is alone
thr_x = randn(NA.Random.Xoshiro(1), 16, 256, 8)
thr_ref = reduce(
    vcat,
    [NA._denoise_wien(thr_x[i:i, :, :]; fs = 256, ref = :epochs) for i = 1:16],
)
@test all(_ -> NA._denoise_wien(thr_x; fs = 256, ref = :epochs) == thr_ref, 1:20)
# functions can be called from threaded code (e.g. many recordings in parallel)
thr_obj = keep_epoch(e10; ep = 1:4)
for thr_fn in (
    o -> NA.filter(
        o;
        ch = "eeg",
        fprototype = :butterworth,
        ftype = :hp,
        cutoff = 1,
        order = 4,
    ),
    o -> reference(o; method = :avg),
    o -> remove_dc(o; ch = "eeg"),
    o -> resample(o; new_sr = 128),
    o -> denoise(o; ch = "eeg", method = :dwd, wt = wavelet(WT.haar)),
)
    local thr_ref, thr_res
    thr_ref = thr_fn(thr_obj).data
    thr_res = Vector{Any}(undef, 8)
    Threads.@threads for i = 1:8
        thr_res[i] = thr_fn(thr_obj).data
    end
    @test all(isequal(thr_ref), thr_res)
end

@info "Test: avg_combine(), avg_diff(), avg_lateral()"
let e = keep_epoch(e10; ep = 1:9), rng = NA.Random.Xoshiro(2)
    e.data = randn(rng, size(e.data))
    e.epochs.condition = [fill("a", 2); fill("b", 6); "c"]
    a, b, c = [average_epochs(e; condition = x) for x in ("a", "b", "c")]
    # (only the EEG channels are averaged)
    eeg_ch = Int64.(indexin(labels(a), labels(e)))
    m(ep) = dropdims(NA.mean(e.data[eeg_ch, :, ep]; dims = 3); dims = 3)
    # difference
    d = avg_diff(a, b)
    @test datatype(d) == "avg" && nepochs(d) == 1 && isempty(d.markers)
    @test d.data[:, :, 1] ≈ m(1:2) .- m(3:8)
    @test d.epochs.condition == ["a - b"]
    # 1 / (1 / 2 + 1 / 6)
    @test d.header.recording[:nave] == 2
    @test d.epoch_time == a.epoch_time && d.locs == a.locs && labels(d) == labels(a)
    @test avg_diff(a, b; condition = "x").epochs.condition == ["x"]
    @test startswith(d.history[end], "avg_diff(obj, ") &&
          a.history == d.history[1:(end - 1)]
    @test a.data[:, :, 2:end] == e.data[eeg_ch, :, 1:2]
    @test avg_measures(d; t = (1, 2)).mean ≈
          avg_measures(a; t = (1, 2)).mean .- avg_measures(b; t = (1, 2)).mean
    # combined conditions
    x = avg_combine(a, b, c)
    @test x.data[:, :, 1] ≈ (m(1:2) .+ m(3:8) .+ m(9:9)) ./ 3
    @test x.epochs.condition == ["mean(a, b, c)"]
    # weighted: the average of all epochs
    x = avg_combine(a, b, c; weighted = true)
    @test x.data[:, :, 1] ≈ average_epochs(e).data[:, :, 1]
    @test x.header.recording[:nave] == 9
    x = avg_combine(a, b, c; w = [0.5, 0.5, -1])
    @test x.data[:, :, 1] ≈ (m(1:2) .+ m(3:8)) ./ 2 .- m(9:9)
    @test x.epochs.condition == ["0.5*a + 0.5*b - c"]
    # number of epochs that is not known
    u = keep_epoch(a; ep = 1)
    delete!(u.header.recording, :nave)
    @test !haskey(avg_diff(u, b).header.recording, :nave)
    @test_throws ArgumentError avg_combine(u, b; weighted = true)
    # bad channels of any object
    u = deepcopy(b)
    u.header.recording[:bad_channel][3] = true
    @test findall(avg_diff(a, u).header.recording[:bad_channel]) == [3]
    @test !any(a.header.recording[:bad_channel])
    @test_throws ArgumentError avg_combine(a)
    @test_throws ArgumentError avg_combine(a, b; w = [1])
    @test_throws ArgumentError avg_combine(a, b; w = [1, 0])
    @test_throws ArgumentError avg_combine(a, b; w = [1, 1], weighted = true)
    @test_throws ArgumentError avg_diff(a, e)
    @test_throws ArgumentError avg_diff(a, keep_channel(b; ch = ["Fp1", "Fp2"]))
    @test_throws ArgumentError avg_diff(
        a, average_epochs(epoch(eeg; ep_len = 5)),
    )
    # contralateral and ipsilateral
    k = Dict(l => i for (i, l) in enumerate(labels(a)))
    al, ar = a.data[k["C3"], :, 1], a.data[k["C4"], :, 1]
    bl, br = b.data[k["C3"], :, 1], b.data[k["C4"], :, 1]
    n = avg_lateral(a, b; pairs = [("O1", "O2"), ("C3", "C4")])
    @test labels(n) == ["O1/O2", "C3/C4"] && size(n.data) == (2, epoch_len(a), 1)
    @test n.data[2, :, 1] ≈ (ar .+ bl) ./ 2 .- (al .+ br) ./ 2
    @test n.epochs.condition == ["contra - ipsi"] && NA.DataFrames.nrow(n.locs) == 0
    # 1 / (0.25 / 2 + 0.25 / 6)
    @test n.header.recording[:nave] == 6
    n1 = avg_lateral(a, b; pairs = [("C3", "C4")], type = :contra)
    n2 = avg_lateral(a, b; pairs = [("C3", "C4")], type = :ipsi)
    @test n1.data[1, :, 1] ≈ (ar .+ bl) ./ 2 && n2.data[1, :, 1] ≈ (al .+ br) ./ 2
    @test avg_diff(n1, n2).data[1, :, 1] ≈ n.data[2, :, 1]
    @test plot(n; ch = "C3/C4", gui = false) isa NA.GLMakie.Figure
    # a response of 2 μV contralateral to the event, and a hemisphere difference that cancels out
    u, v = deepcopy(a), deepcopy(b)
    u.data .= 0
    v.data .= 0
    u.data[k["O2"], :, 1] .= 2 + 5
    v.data[k["O2"], :, 1] .= 5
    v.data[k["O1"], :, 1] .= 2
    @test all(avg_lateral(u, v; pairs = [("O1", "O2")]).data .≈ 2)
    # pairs found by names; a channel bad in one object
    u.header.recording[:bad_channel][k["O2"]] = true
    n = avg_lateral(u, v)
    @test nchannels(n) == 8 && "Fp1/Fp2" in labels(n) && !any(contains("z"), labels(n))
    @test labels(n)[n.header.recording[:bad_channel]] == ["O1/O2"]
    # also with the reference in the labels
    for (l, r) in
        (("C3-avg", "C4-avg"), ("C3-A2", "C4-A1"), ("C3-A1", "C4-A1"), ("F3-C3", "F4-C4"),
        ("TTP7h", "TTP8h"))
        o = keep_channel(a; ch = ["Cz", "C4", "C3"])
        o.header.recording[:label] = ["Cz-avg", r, l]
        @test NA._lateral_pairs(o) == [(l, r)]
    end
    o = keep_channel(a; ch = ["C3", "C4"])
    o.header.recording[:label] = ["E1", "E2"]
    @test_throws ArgumentError avg_lateral(o, o)
    @test_throws ArgumentError avg_lateral(a, b; pairs = [("C3", "X")])
    @test_throws ArgumentError avg_lateral(a, b; pairs = [("C3", "C4"), ("O1", "C4")])
    @test_throws ArgumentError avg_lateral(a, b; type = :x)
    mg = average_epochs(meg)
    @test_throws ArgumentError avg_lateral(mg, mg; pairs = [Tuple(labels(mg)[[1, 4]])])
end

@info "Test: _wmedian!(), _filter_poly(), _fastica!(), bpsplit() of short epochs"
let rng = NA.Random.Xoshiro(1)
    # weighted median: short vectors (insertion sort) and long ones
    for k in (5, 64, 65, 200)
        v, w = randn(rng, k), rand(rng, k)
        i = sortperm(v)
        c = cumsum(w[i])
        @test NA._wmedian!(copy(v), copy(w)) ≈ v[i][findfirst(>=(c[end] / 2), c)]
    end
    # polynomials of the given order are not changed
    t = range(-1, 1, 100)
    x = collect(1 .+ 2 .* t .- 3 .* t .^ 2)
    @test NA._filter_poly(x; order = 3, window = 20) ≈ x atol = 1e-6
    # independent sources of a mixture are found
    s = [
        sign.(sin.(0.11 .* (1:5200)))';
        (mod.(1:5200, 37) ./ 37 .- 0.5)';
        rand(rng, 5200)' .- 0.5
    ]
    o = keep_channel(
        crop(eeg; seg = (0, 5000 / sr(eeg)));
        ch = ["Fp1", "Fp2", "F3"],
    )
    s = s[:, 1:signal_len(o)]
    o.data = reshape([1.0 0.5 0.3; 0.4 1.0 -0.6; -0.2 0.7 1.0] * s, 3, :, 1)
    d = ica_decompose(o; ch = "all", n = 3, method = :fastica)
    r = abs.(NA.cor(d.ic', s'))
    @test all(>(0.98), maximum(r; dims = 2)) &&
          sort(vec(getindex.(argmax(r; dims = 2), 2))) == 1:3
end
# epochs shorter than the filter
@test_throws ArgumentError bpsplit(epoch(eeg; ep_len = 1); ch = "Fp1")

@info "Test: _ica_decompose() on Float32 input"
@test size(NA._ica_decompose(rand(NA.Random.Xoshiro(1), Float32, 3, 200); n = 2, iter = 10).ic) == (2, 200)

true
