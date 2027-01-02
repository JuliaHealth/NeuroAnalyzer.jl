using Wavelets
using ContinuousWavelets
using DSP
using NeuroAnalyzer.Statistics: mean, median, cor, std, quantile
using NeuroAnalyzer.LinearAlgebra: dot, norm
using NeuroAnalyzer.Random: Xoshiro

@info "Initializing"
eeg = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
e10 = epoch(eeg; ep_len = 10)
keep_epoch!(e10; ep = 1:10)
NA.filter!(
    e10;
    ch = "all",
    fprototype = :butterworth,
    ftype = :hp,
    cutoff = 0.5,
    order = 4,
)
NA.filter!(
    e10;
    ch = "all",
    fprototype = :fir,
    ftype = :lp,
    cutoff = 40,
    bw = 2,
)
v = [1, 2, 3, 4, 5]
v1 = [1, 2, 3, 4, 5]
v2 = [6, 5, 4, 3, 2]
m = [1 2 3; 4 5 6]
m1 = [1 2 3; 4 5 6]
m2 = [7 6 5; 4 3 2]
a1 = ones(2, 3, 2)
a2 = zeros(2, 3, 2)

@info "Test: acov()"
@test NA._acov(v) ≈ [-0.8, -0.8, -0.2, 0.8, 2.0, 0.8, -0.2, -0.8, -0.8]
ac, l = acov(e10; ch = "all")
@test size(ac) == (24, 69, 10)
@test length(l) == 69
ac, l = acov(e10; ch = "all", biased = false)
@test size(ac) == (24, 69, 10)
@test length(l) == 69
ac, l = acov(e10; ch = "all", method = :cov)
@test size(ac) == (24, 69, 10)
@test length(l) == 69
ac, l = acov(e10; ch = "all", method = :cov, biased = false)
@test size(ac) == (24, 69, 10)
@test length(l) == 69
ac, l = acov(e10; ch = "all", method = :stat)
@test size(ac) == (24, 69, 10)
@test length(l) == 69

@info "Test: ampdiff()"
@test size(NA._ampdiff(a1)) == (2, 3, 2)
ad = ampdiff(e10; ch = "all")
@test size(ad) == (24, 2560, 10)

@info "Test: band_power()"
@test size(band_power(e10, ch = "Fp1", flim = (10, 20))) == (1, 10)
@test size(band_power(e10, ch = "Fp1", flim = (10, 20), method = :welch)) == (1, 10)
@test size(band_power(e10, ch = "Fp1", flim = (10, 20), method = :fft)) == (1, 10)
@test size(band_power(e10, ch = "Fp1", flim = (10, 20), method = :stft)) == (1, 10)
@test size(band_power(e10, ch = "Fp1", flim = (10, 20), method = :mt)) == (1, 10)
@test size(band_power(e10, ch = "Fp1", flim = (10, 20), method = :mw)) == (1, 10)
@test size(band_power(e10, ch = "Fp1", flim = (10, 20), method = :gh)) == (1, 10)
# band power of a sine of amplitude 10 = its variance (50)
x_bp = 10 .* sin.(2π * 10 .* (0:255) ./ 128 .+ 0.3)
@test NA._band_power(x_bp; fs = 128, flim = (8, 12), wlen = 128, woverlap = 64) ≈
      50 rtol = 1e-3

# white noise: power proportional to the bandwidth (one-sided PSD: 2 / fs), also for limits between
# the frequency bins and bands narrower than one bin
x_bp = randn(NA.Random.Xoshiro(1), 128 * 2000)
bp_bp(a, b) = NA._band_power(x_bp; fs = 128, flim = (a, b), wlen = 128, woverlap = 64)
for (a, b) in ((4, 8), (8, 13), (13, 30), (8.3, 12.6), (10.2, 10.6))
    @test bp_bp(a, b) ≈ 2 / 128 * (b - a) rtol = 0.05
end
# adjacent bands add up
@test bp_bp(4, 8) + bp_bp(8, 12.6) + bp_bp(12.6, 30) ≈ bp_bp(4, 30)
# definition: half of the weight for the bins at the limits
r_bp = NA._psd(x_bp; fs = 128, wlen = 128, woverlap = 64)
k_bp = findall(f -> 8 <= f <= 12, r_bp.f)
@test bp_bp(8, 12) ≈
      (sum(r_bp.p[k_bp]) - (r_bp.p[k_bp[1]] + r_bp.p[k_bp[end]]) / 2) *
      (r_bp.f[2] - r_bp.f[1])

@info "Test: band_mpower()"
mbp, maxf, maxbp, maxba = band_mpower(e10; ch = "Fp1", flim = (10, 20))
@test size(mbp) == (1, 10)
@test size(maxf) == (1, 10)
@test size(maxbp) == (1, 10)
@test size(maxba) == (1, 10)
mbp, maxf, maxbp, maxba = band_mpower(e10; ch = "Fp1", flim = (10, 20), method = :mt)
@test size(mbp) == (1, 10)
@test size(maxf) == (1, 10)
@test size(maxbp) == (1, 10)
@test size(maxba) == (1, 10)
mbp, maxf, maxbp, maxba = band_mpower(e10; ch = "Fp1", flim = (10, 20), method = :stft)
@test size(mbp) == (1, 10)
@test size(maxf) == (1, 10)
@test size(maxbp) == (1, 10)
@test size(maxba) == (1, 10)
mbp, maxf, maxbp, maxba = band_mpower(e10; ch = "Fp1", flim = (10, 20), method = :fft)
@test size(mbp) == (1, 10)
@test size(maxf) == (1, 10)
@test size(maxbp) == (1, 10)
@test size(maxba) == (1, 10)
mbp, maxf, maxbp, maxba = band_mpower(e10; ch = "Fp1", flim = (10, 20), method = :mw)
@test size(mbp) == (1, 10)
@test size(maxf) == (1, 10)
@test size(maxbp) == (1, 10)
@test size(maxba) == (1, 10)
mbp, maxf, maxbp, maxba = band_mpower(e10; ch = "Fp1", flim = (10, 20), method = :gh)
@test size(mbp) == (1, 10)
@test size(maxf) == (1, 10)
@test size(maxbp) == (1, 10)
@test size(maxba) == (1, 10)

@info "Test: corm()"
@test size(NA._corm(a1)) == (2, 2, 2)
@test size(corm(e10, ch = "all").cor) == (24, 24, 10)

@info "Test: covm()"
@test NA._covm(v) == [2.5;;]
@test size(NA._covm(a1)) == (2, 2, 2)
@test size(covm(e10, ch = "all").cov) == (24, 24, 10)

@info "Test: cph()"
ph, f = NA._cph(rand(10), rand(10); fs = 1)
@test length(ph) == 9
@test length(f) == 9
ph, f = NA._cph(rand(10, 10, 2); fs = 1)
@test size(ph) == (10, 10, 9, 2)
@test length(f) == 9
ph, f = cph(e10; ch = "all")
@test size(ph) == (24, 24, 2049, 10)
@test length(f) == 2049
ph, f = NA._cph(rand(10, 10, 2), rand(10, 10, 2); fs = 1)
@test size(ph) == (10, 9, 2)
@test length(f) == 9
ph, f = cph(e10, e10; ch1 = ["Fp1", "Fp2"], ch2 = ["Fp1", "Fp2"], ep1 = 1, ep2 = 1)
@test size(ph) == (2, 2049, 1)
@test length(f) == 2049

@info "Test: entropy()"
# seeded: sample entropy is NaN (undefined) for some short random signals
e, sh, l, s, ns = NA._entropy(rand(NA.Random.MersenneTwister(1), 100))
@test e < l
@test sh < l
@test s > ns

e, sh, l, s, ns = NA.entropy(e10; ch = "all")
@test size(e) == (24, 10)
@test size(sh) == (24, 10)
@test size(l) == (24, 10)
@test size(s) == (24, 10)
@test size(ns) == (24, 10)

@info "Test: permutation_entropy()"
# example of Bandt & Pompe (2002)
x_pe = [4, 7, 9, 10, 6, 11, 3]
@test NA._permutation_entropy(x_pe; m = 2, norm = false) ≈
      -(4 / 6 * log2(4 / 6) + 2 / 6 * log2(2 / 6))
@test NA._permutation_entropy(x_pe; m = 3, norm = false) ≈
      -(2 * 2 / 5 * log2(2 / 5) + 1 / 5 * log2(1 / 5))
# monotonic and flat signals: one pattern; white noise: all patterns equally frequent
@test NA._permutation_entropy(collect(1.0:100)) == 0
@test NA._permutation_entropy(ones(100)) == 0
rng_en = NA.Random.MersenneTwister(11)
w_en = randn(rng_en, 2560)
@test 0.99 < NA._permutation_entropy(w_en) <= 1
# amplitude does not matter; equal values: reproducible
@test NA._permutation_entropy(exp.(w_en)) == NA._permutation_entropy(w_en)
q_en = round.(w_en)
@test NA._permutation_entropy(q_en; m = 4) == NA._permutation_entropy(q_en; m = 4)
@test size(permutation_entropy(e10; ch = "all")) == (24, 10)
@test permutation_entropy(e10; ch = "Fp1", m = 4, tau = 3)[1, 2] ==
      NA._permutation_entropy(e10.data[1, :, 2]; m = 4, tau = 3)
@test_throws ArgumentError permutation_entropy(e10; ch = "Fp1", m = 1)
@test_throws ArgumentError permutation_entropy(e10; ch = "Fp1", m = 8)
@test_throws ArgumentError permutation_entropy(e10; ch = "Fp1", tau = 0)
@test_throws ArgumentError NA._permutation_entropy(rand(10); m = 5, tau = 3)

@info "Test: approximate_entropy()"
# the definition (Pincus 1991)
function apen_def(x, m, r)
    phi(k) = begin
        v = [x[i:(i + k - 1)] for i = 1:(length(x) - k + 1)]
        NA.Statistics.mean(
            log(count(b -> maximum(abs.(a .- b)) <= r, v) / length(v)) for a in v
        )
    end
    return phi(m) - phi(m + 1)
end
x_en = w_en[1:300]
s_en = NA.Statistics.std(x_en)
@test NA._approximate_entropy(x_en) ≈ apen_def(x_en, 2, 0.2 * s_en)
@test NA._approximate_entropy(x_en; m = 3, r = 0.5) ≈ apen_def(x_en, 3, 0.5 * s_en)
# regular < irregular; flat signal; scale of the signal
sin_en = sin.(2π * 6 .* (0:2559) ./ 256)
@test NA._approximate_entropy(sin_en) < 0.3 < 1 < NA._approximate_entropy(w_en)
@test NA._approximate_entropy(ones(100)) == 0
@test NA._approximate_entropy(8 .* x_en) ≈ NA._approximate_entropy(x_en)
@test size(approximate_entropy(e10; ch = ["Fp1", "Fp2"])) == (2, 10)
@test_throws ArgumentError approximate_entropy(e10; ch = "Fp1", m = 1)
@test_throws ArgumentError approximate_entropy(e10; ch = "Fp1", r = 0)

@info "Test: multiscale_entropy()"
@test NA._coarse_grain([1, 3, 5, 7, 9], 2) == [2, 6]
@test NA._coarse_grain([1, 3], 1) == [1, 3]
mse_en = NA._multiscale_entropy(w_en; scales = 1:10)
# scale 1: sample entropy of the signal
@test mse_en[1] ≈ NA._entropy(w_en).sent
# white noise: theoretical values (Costa et al. 2005) decrease with the scale; the tolerance
# is that of the original signal
@test mse_en[1] > mse_en[3] > mse_en[6] > mse_en[10]
g_en(t, r) = begin # -ln P(|difference of two coarse-grained samples| ≤ r) of Gaussian noise
    d = range(-r, r; length = 2001)
    -log(sum(exp.(-d .^ 2 .* t ./ 4)) * step(d) * sqrt(t / (4π)))
end
@test mse_en[1] ≈ g_en(1, 0.2) atol = 0.1
@test mse_en[4] ≈ g_en(4, 0.2) atol = 0.15
# Brownian noise is more irregular at longer scales
@test issorted(NA._multiscale_entropy(cumsum(w_en); scales = [1, 5, 20]))
@test NA._multiscale_entropy(ones(100); scales = 1:3) == zeros(3)
r_en = multiscale_entropy(e10; ch = ["Fp1", "Fp2"], scales = [1, 2, 5])
@test size(r_en.mse) == (2, 3, 10) && r_en.scales == [1, 2, 5]
@test r_en.t ≈ [1, 2, 5] ./ sr(e10) .* 1000
@test r_en.mse[2, 1, 3] ≈ NA.entropy(e10; ch = "Fp2").sent[1, 3]
@test_throws ArgumentError multiscale_entropy(e10; ch = "Fp1", scales = 0:3)
@test_throws ArgumentError multiscale_entropy(e10; ch = "Fp1", scales = Int64[])
@test_throws ArgumentError multiscale_entropy(e10; ch = "Fp1", scales = [1000])
@test_throws ArgumentError multiscale_entropy(e10; ch = "Fp1", r = -1)

@info "Test: spectral_entropy()"
# white noise: flat spectrum; sine: power in a few frequencies
@test NA._spectral_entropy(w_en; fs = 256) > 0.97
@test NA._spectral_entropy(sin_en; fs = 256) < 0.25
# the definition; range of frequencies; bits
p_en = NA._psd(w_en; fs = 256)
b_en = p_en.p[5 .<= p_en.f .<= 40]
b_en = b_en ./ sum(b_en)
h_en = -sum(b_en .* log2.(b_en))
@test NA._spectral_entropy(w_en; fs = 256, f = (5, 40), norm = false) ≈ h_en
@test NA._spectral_entropy(w_en; fs = 256, f = (5, 40)) ≈ h_en / log2(36)
@test isnan(NA._spectral_entropy(zeros(512); fs = 256))
for m_en in (:welch, :fft, :mt, :stft, :mw)
    local h
    h = spectral_entropy(e10; ch = ["Fp1", "Fp2"], f = (1, 45), method = m_en)
    @test size(h) == (2, 10) && all(0 .<= h .<= 1)
end
@test_throws ArgumentError spectral_entropy(e10; ch = "Fp1", f = (1, 500))
@test_throws ArgumentError spectral_entropy(e10; ch = "Fp1", f = (10, 10))
# bad segments of a continuous signal are not used
c_en = keep_channel(crop(eeg; seg = (100, 120)); ch = ["O1", "O2"])
c_en.data[:, (5 * sr(c_en)):(8 * sr(c_en)), 1] .+=
    1000 .* randn(rng_en, 2, 3 * sr(c_en) + 1)
b_obj = add_marker(c_en; type = "BAD", start = 4.9, len = 3.2, value = "bad")
for f_en in (permutation_entropy, approximate_entropy, spectral_entropy)
    @test f_en(b_obj; ch = "O1", exclude_bad_segments = false) == f_en(c_en; ch = "O1")
    @test f_en(b_obj; ch = "O1", exclude_bad_segments = true) != f_en(c_en; ch = "O1")
end
@test multiscale_entropy(b_obj; ch = "O1", exclude_bad_segments = true).mse !=
      multiscale_entropy(c_en; ch = "O1").mse

@info "Test: negentropy()"
n = NA._negentropy(rand(10000))
@test n > 0
n = NA.negentropy(eeg; ch = "all")
@test size(n) == (24, 1)

@info "Test: envelope(; type = :amp)"
e, t = envelope(e10; ch = "all")
@test size(e) == (24, 2560, 10)
@test length(t) == 2560
em, eu, el, t = envelope(e10; ch = "all", average = :mean, dims = 1)
@test size(em) == (2560, 10)
@test size(eu) == (2560, 10)
@test size(el) == (2560, 10)
@test length(t) == 2560
em, eu, el, t = envelope(e10; ch = "all", average = :mean, dims = 2)
@test size(em) == (2560, 24)
@test size(eu) == (2560, 24)
@test size(el) == (2560, 24)
@test length(t) == 2560
em, eu, el, t = envelope(e10; ch = "all", average = :mean, dims = 3)
@test size(em) == (2560, 1)
@test size(eu) == (2560, 1)
@test size(el) == (2560, 1)
@test length(t) == 2560
em, eu, el, t = envelope(e10; ch = "all", average = :median, dims = 1)
@test size(em) == (2560, 10)
@test size(eu) == (2560, 10)
@test size(el) == (2560, 10)
@test length(t) == 2560
em, eu, el, t = envelope(e10; ch = "all", average = :median, dims = 2)
@test size(em) == (2560, 24)
@test size(eu) == (2560, 24)
@test size(el) == (2560, 24)
@test length(t) == 2560
em, eu, el, t = envelope(e10; ch = "all", average = :median, dims = 3)
@test size(em) == (2560, 1)
@test size(eu) == (2560, 1)
@test size(el) == (2560, 1)
@test length(t) == 2560

@info "Test: envelope(; type = :spec)"
e, t = envelope(e10; ch = "Fp1", type = :spec)
@test size(e) == (1, 89, 10)
@test length(t) == 89
e, t = envelope(e10; ch = "Fp1", type = :spec, method = :mt)
@test size(e) == (1, 89, 10)
@test length(t) == 89
e, t = envelope(e10; ch = "Fp1", type = :spec, method = :mw)
@test size(e) == (1, 2560, 10)
@test length(t) == 2560
e, t = envelope(e10; ch = "Fp1", type = :spec, method = :gh)
@test size(e) == (1, 2560, 10)
@test length(t) == 2560
em, eu, el, t = envelope(e10; ch = "all", type = :spec, average = :mean, dims = 1)
@test size(em) == (89, 10)
@test size(eu) == (89, 10)
@test size(el) == (89, 10)
@test length(t) == 89
em, eu, el, t = envelope(e10; ch = "all", type = :spec, average = :mean, dims = 2)
@test size(em) == (89, 24)
@test size(eu) == (89, 24)
@test size(el) == (89, 24)
@test length(t) == 89
em, eu, el, t = envelope(e10; ch = "all", type = :spec, average = :mean, dims = 3)
@test size(em) == (89, 1)
@test size(eu) == (89, 1)
@test size(el) == (89, 1)
@test length(t) == 89
em, eu, el, t = envelope(e10; ch = "all", type = :spec, average = :median, dims = 1)
@test size(em) == (89, 10)
@test size(eu) == (89, 10)
@test size(el) == (89, 10)
@test length(t) == 89
em, eu, el, t = envelope(e10; ch = "all", type = :spec, average = :median, dims = 2)
@test size(em) == (89, 24)
@test size(eu) == (89, 24)
@test size(el) == (89, 24)
@test length(t) == 89
em, eu, el, t = envelope(e10; ch = "all", type = :spec, average = :median, dims = 3)
@test size(em) == (89, 1)
@test size(eu) == (89, 1)
@test size(el) == (89, 1)
@test length(t) == 89

@info "Test: envelope(; type = :pow)"
e, t = envelope(e10; ch = "Fp1", type = :pow, method = :welch)
@test size(e) == (1, 129, 10)
@test length(t) == 129
e, t = envelope(e10; ch = "Fp1", type = :pow, method = :fft)
@test size(e) == (1, 1281, 10)
@test length(t) == 1281
e, t = envelope(e10; ch = "Fp1", type = :pow, method = :stft)
@test size(e) == (1, 129, 10)
@test length(t) == 129
e, t = envelope(e10; ch = "Fp1", type = :pow, method = :mt)
@test size(e) == (1, 1281, 10)
@test length(t) == 1281
e, t = envelope(e10; ch = "Fp1", type = :pow, method = :mw)
@test size(e) == (1, 128, 10)
@test length(t) == 128
e, t = envelope(e10; ch = "Fp1", type = :pow, method = :gh)
@test size(e) == (1, 129, 10)
@test length(t) == 129
em, eu, el, t = envelope(e10; ch = "all", type = :pow, average = :mean, dims = 1)
@test size(em) == (129, 10)
@test size(eu) == (129, 10)
@test size(el) == (129, 10)
@test length(t) == 129
em, eu, el, t = envelope(e10; ch = "all", type = :pow, average = :mean, dims = 2)
@test size(em) == (129, 24)
@test size(eu) == (129, 24)
@test size(el) == (129, 24)
@test length(t) == 129
em, eu, el, t = envelope(e10; ch = "all", type = :pow, average = :mean, dims = 3)
@test size(em) == (129, 1)
@test size(eu) == (129, 1)
@test size(el) == (129, 1)
@test length(t) == 129
em, eu, el, t = envelope(e10; ch = "all", type = :pow, average = :median, dims = 1)
@test size(em) == (129, 10)
@test size(eu) == (129, 10)
@test size(el) == (129, 10)
@test length(t) == 129
em, eu, el, t = envelope(e10; ch = "all", type = :pow, average = :median, dims = 2)
@test size(em) == (129, 24)
@test size(eu) == (129, 24)
@test size(el) == (129, 24)
@test length(t) == 129
em, eu, el, t = envelope(e10; ch = "all", type = :pow, average = :median, dims = 3)
@test size(em) == (129, 1)
@test size(eu) == (129, 1)
@test size(el) == (129, 1)
@test length(t) == 129

@info "Test: envelope(; type = :hilbert)"
e, t = envelope(e10; ch = "all", type = :hilbert)
@test size(e) == (24, 2560, 10)
@test length(t) == 2560
em, eu, el, t = envelope(e10; ch = "all", type = :hilbert, average = :mean, dims = 1)
@test size(em) == (2560, 10)
@test size(eu) == (2560, 10)
@test size(el) == (2560, 10)
@test length(t) == 2560
em, eu, el, t = envelope(e10; ch = "all", type = :hilbert, average = :mean, dims = 2)
@test size(em) == (2560, 24)
@test size(eu) == (2560, 24)
@test size(el) == (2560, 24)
@test length(t) == 2560
em, eu, el, t = envelope(e10; ch = "all", type = :hilbert, average = :mean, dims = 3)
@test size(em) == (2560, 1)
@test size(eu) == (2560, 1)
@test size(el) == (2560, 1)
@test length(t) == 2560
em, eu, el, t = envelope(e10; ch = "all", type = :hilbert, average = :median, dims = 1)
@test size(em) == (2560, 10)
@test size(eu) == (2560, 10)
@test size(el) == (2560, 10)
@test length(t) == 2560
em, eu, el, t = envelope(e10; ch = "all", type = :hilbert, average = :median, dims = 2)
@test size(em) == (2560, 24)
@test size(eu) == (2560, 24)
@test size(el) == (2560, 24)
@test length(t) == 2560
em, eu, el, t = envelope(e10; ch = "all", type = :hilbert, average = :median, dims = 3)
@test size(em) == (2560, 1)
@test size(eu) == (2560, 1)
@test size(el) == (2560, 1)
@test length(t) == 2560

@info "Test: avg_peaks()"
e = average_epochs(e10)
p = avg_peaks(e)
@test size(p) == (19, 2)

@info "Test: coherence()"
coh_data = NA._coherence(rand(100), rand(100); fs = 10, wstep = 5, method = :mt)
@test length(coh_data.coh) == 51
@test length(coh_data.imcoh) == 51
@test length(coh_data.msc) == 51
@test length(coh_data.f) == 51
coh_data = NA._coherence(rand(100), rand(100); fs = 10, wstep = 5, method = :fft)
@test length(coh_data.coh) == 51
@test length(coh_data.imcoh) == 51
@test length(coh_data.msc) == 51
@test length(coh_data.f) == 51
coh_data =
    NA._coherence(rand(100), rand(100); fs = 10, wstep = 5, method = :stft)
@test length(coh_data.coh) == 9
@test length(coh_data.imcoh) == 9
@test length(coh_data.msc) == 9
@test length(coh_data.f) == 9
coh_data = NA.coherence(
    e10,
    e10;
    ch1 = "Fp1",
    ch2 = "Fp2",
    method = :mt,
)
@test size(coh_data.coh) == (1, 1281)
@test size(coh_data.imcoh) == (1, 1281)
@test size(coh_data.msc) == (1, 1281)
@test length(coh_data.f) == 1281
coh_data = NA.coherence(
    e10,
    e10;
    ch1 = "Fp1",
    ch2 = "Fp2",
    method = :fft,
)
@test size(coh_data.coh) == (1, 1281)
@test size(coh_data.imcoh) == (1, 1281)
@test size(coh_data.msc) == (1, 1281)
@test length(coh_data.f) == 1281
coh_data = NA.coherence(
    e10,
    e10;
    ch1 = "Fp1",
    ch2 = "Fp2",
    method = :stft,
)
@test size(coh_data.coh) == (1, 129)
@test size(coh_data.imcoh) == (1, 129)
@test size(coh_data.msc) == (1, 129)
@test length(coh_data.f) == 129

@info "Test: wcoherence()"
# 10 Hz coupled with a 90° lag in the second half only
t = collect(0:1999) ./ 200
s1 = randn(2000)
s2 = randn(2000)
s1[1001:end] .+= 2 .* sin.(2π * 10 .* t[1001:end])
s2[1001:end] .+= 2 .* sin.(2π * 10 .* t[1001:end] .+ π / 2)
wc = NA._wcoherence(s1, s2; fs = 200)
f_idx = argmin(abs.(wc.f .- 10))
@test size(wc.msc) == (length(wc.f), 2000)
@test length(wc.t) == 2000
@test all(0 .<= wc.msc .<= 1 + 1e-10)
@test mean(wc.msc[f_idx, 1200:1800]) > 0.9
@test mean(wc.msc[f_idx, 200:800]) < 0.6
@test mean(wc.imcoh[f_idx, 1200:1800]) < -0.9
wc = NA._wcoherence(s1, s2; fs = 200, flim = (5, 40))
@test all(5 .<= wc.f .<= 40)
@test_throws ArgumentError NA._wcoherence(s1, s2; fs = 200, ts = 0)
# across epochs without smoothing: phase-consistent coupling in channel 1 only
s1 = randn(2, 400, 20)
s2 = randn(2, 400, 20)
for ep_idx = 1:20
    local x
    x = sin.(2π * 10 .* t[1:400] .+ 2π * rand())
    s1[1, :, ep_idx] .+= 2 .* x
    s2[1, :, ep_idx] .+= 2 .* x
end
wc = NA._wcoherence(s1, s2; fs = 200, smooth = false)
f_idx = argmin(abs.(wc.f .- 10))
@test size(wc.msc) == (2, length(wc.f), 400)
@test mean(wc.msc[1, f_idx, 100:300]) > 0.8
@test mean(wc.msc[2, f_idx, 100:300]) < 0.3
@test_throws ArgumentError NA._wcoherence(
    s1[:, :, 1:1],
    s2[:, :, 1:1];
    fs = 200,
    smooth = false,
)
wc = wcoherence(e10, e10; ch1 = ["Fp1", "O1"], ch2 = ["Fp2", "O2"], ep1 = 1:2, ep2 = 1:2)
@test size(wc.coh) == (2, length(wc.f), 2560)
@test size(wc.imcoh) == size(wc.coh)
@test size(wc.msc) == size(wc.coh)
@test length(wc.t) == 2560
c = cwtcoi(e10)
@test wc.coi ≈ c[sortperm(cwtfrq(e10))][2:end]
wc = NA._wcoherence(s1, s1; fs = 200)
@test all(isapprox.(wc.msc, 1; atol = 1e-8))
@test_throws ArgumentError wcoherence(
    e10,
    e10;
    ch1 = "O1",
    ch2 = "O2",
    ep1 = 1:2,
    ep2 = 1:3,
)
@test_throws ArgumentError wcoherence(e10, e10; ch1 = ["O1", "O2"], ch2 = "O2")

@info "Test: frqinst()"
f = NA._frqinst(rand(100))
@test length(f) == 100
f = NA._frqinst(rand(10, 100, 10))
@test size(f) == (10, 100, 10)
f = NA.frqinst(e10; ch = "all")
@test size(f) == (24, 2560, 10)

@info "Test: ged()"
s, r, rn = NA._ged(rand(10, 10), rand(10, 10))
@test length(s) == 100
@test length(r) == 10
@test length(rn) == 10
s, r, rn = ged(e10, e10; ch1 = "Fp1", ch2 = "Fp2")
@test length(s) == 25600
@test length(r) == 10
@test length(rn) == 10

@info "Test: erop()"
p, f = erop(e10; ch = "Fp1", method = :welch)
@test size(p) == (129, 1)
@test length(f) == 129
p, f = erop(e10; ch = "Fp1", method = :fft)
@test size(p) == (1281, 1)
@test length(f) == 1281
p, f = erop(e10; ch = "Fp1", method = :stft)
@test size(p) == (129, 1)
@test length(f) == 129
p, f = erop(e10; ch = "Fp1", method = :mt)
@test size(p) == (1281, 1)
@test length(f) == 1281
p, f = erop(e10; ch = "Fp1", method = :mw)
@test size(p) == (128, 1)
@test length(f) == 128
p, f = erop(e10; ch = "Fp1", method = :gh)
@test size(p) == (129, 1)
@test length(f) == 129

@info "Test: acor()"
# normalized to 1 at lag 0
@test NA._acor(v) ≈ [-0.4, -0.4, -0.1, 0.4, 1.0, 0.4, -0.1, -0.4, -0.4]
ac, l = acor(e10; ch = "all")
@test size(ac) == (24, 69, 10)
@test length(l) == 69
ac, l = acor(e10; ch = "all", biased = false)
@test size(ac) == (24, 69, 10)
@test length(l) == 69
ac, l = acor(e10; ch = "all", method = :cor)
@test size(ac) == (24, 69, 10)
@test length(l) == 69
ac, l = acor(e10; ch = "all", method = :stat)
@test size(ac) == (24, 69, 10)
@test length(l) == 69

@info "Test: acw()"
# interpolated crossings and area up to the zero crossing
r_t = [1.0, 0.6, 0.2, -0.2]
l_t = [0.0, 1.0, 2.0, 3.0]
@test NA._acw(r_t, l_t, 0.5) ≈ 1.25
@test NA._acw(r_t, l_t, 0) ≈ 2.5
@test NA._acw_auc(r_t, l_t) ≈ 1.25
# level not reached
@test isnan(NA._acw([1.0, 0.9, 0.8], [0.0, 1.0, 2.0], 0))
@test isnan(NA._acw_auc([1.0, 0.9, 0.8], [0.0, 1.0, 2.0]))
# 5 Hz sine: the ACF first reaches 0 at 1 / (4 * 5) = 50 ms
t_s = (0:2559) ./ 256
r_s = NA._acor(sin.(2π * 5 .* t_s); l = 256)[257:end]
@test NA._acw(r_s, (0:256) ./ 256, 0) ≈ 0.05 atol = 0.002
a = acw(e10; ch = "all")
@test size(a.acw50) == (24, 10)
@test size(a.acw0) == (24, 10)
@test size(a.acwe) == (24, 10)
@test size(a.auc) == (24, 10)
# ACW-50 ≤ ACW-e ≤ ACW-0 (where reached within the maximum lag)
ok = .!isnan.(a.acw0)
@test any(ok)
@test all(a.acw50[ok] .<= a.acwe[ok] .<= a.acw0[ok])
@test size(acw(e10; ch = "Fp1", l = 0.5).acw0) == (1, 10)
@test_throws ArgumentError acw(e10; ch = "all", l = 0)

@info "Test: ispc()"
iv, ia, sd, pd, s1p, s2p = NA._ispc(v1, v2)
@test iv ≈ 0.61259928523
@test ia ≈ 0.00178019307703
@test sd == [-5.0, -3.0, -1.0, 1.0, 3.0]
@test pd ≈ [
    1.31570449822,
    -0.87137953279,
    -0.37437029164,
    -0.76154789991,
    1.03284360724,
]
@test s1p ≈ [
    1.0394066751,
    -0.60275638795,
    -0.213317506260,
    -0.331405014747,
    0.32797183654,
]
@test s2p ≈ [
    -0.276297823092,
    0.268623144,
    0.161052785388,
    0.43014288516,
    -0.70487177070,
]
iv, ia = ispc(e10; ch = "all")
@test size(iv) == (24, 24, 10)
@test size(ia) == (24, 24, 10)
iv, ia, sd, pd, s1p, s2p = ispc(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = 1, ep2 = 1)
@test iv ≈ [0.199648809268;;]
@test ia ≈ [1.56178064844;;]
@test size(sd) == (1, 2560, 1)
@test size(pd) == (1, 2560, 1)
@test size(s1p) == (1, 2560, 1)
@test size(s2p) == (1, 2560, 1)

@info "Test: itpc()"
iv, izv, ia, ip = NA._itpc(ones(1, 10, 10); t = 1)
@test iv == 1.0
@test izv == 10.0
@test ia == 0.0
@test ip == [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
iv, izv, ia, ip = itpc(e10; ch = "Fp1", t = 1)
@test iv ≈ [0.016813756844]
@test izv ≈ [0.002827024192]
@test ia ≈ [2.27334195841]
@test ip[1] ≈ 2.57452357929

@info "Test: itpc_spec()"
iv, izv, f = itpc_spec(e10; ch = "Fp1", flim = (0, 4), nfrq = 5)
@test size(iv) == (5, 2560)
@test size(izv) == (5, 2560)
@test f == [0.0, 1.0, 2.0, 3.0, 4.0]
# phase-locked 10 Hz oscillation: ITPC ≈ 1 at 10 Hz, low for random phases
pl = deepcopy(e10)
tt = pl.epoch_time
for ep_idx = 1:nepochs(pl), ch_idx = 1:2
    pl.data[ch_idx, :, ep_idx] .=
        ch_idx == 1 ? sin.(2pi * 10 .* tt) :
        sin.(2pi * 10 .* tt .+ 2pi * rand(NA.Random.Xoshiro(ep_idx)))
end
r = itpc_spec(
    pl;
    ch = labels(pl)[1],
    flim = (5, 15),
    nfrq = 3,
    exclude_bad_channels = false,
)
@test all(>(0.99), r.itpcs[2, 300:(end - 300)])
r2 = itpc_spec(
    pl;
    ch = labels(pl)[2],
    flim = (5, 15),
    nfrq = 3,
    exclude_bad_channels = false,
)
@test maximum(r2.itpcs[2, 300:(end - 300)]) < 0.7
# number of cycles: geometric from ncyc[1] to ncyc[2]; ITPC at one frequency as in the map
@test NA._itpc_ncyc(5, (3, 12); flim = (5, 15)) == 3
@test NA._itpc_ncyc(10, (3, 12); flim = (5, 15)) == 6
@test NA._itpc_ncyc(15, (3, 12); flim = (5, 15)) == 12
@test NA._itpc_ncyc(10, 7; flim = (5, 15)) == 7
r3 = itpc_spec(e10; ch = "Fp1", flim = (4, 20), nfrq = 5, ncyc = (3, 10))
fr = NA._itpc_frq(e10, 1, r3.f[3];
    ncyc = NA._itpc_ncyc(r3.f[3], (3, 10); flim = (4, 20)))
@test fr.itpcv ≈ r3.itpcs[3, :]
@test itpc_spec(e10; ch = "Fp1", flim = (4, 20), nfrq = 5, ncyc = 7).itpcs !=
      r3.itpcs
@test_throws ArgumentError itpc_spec(e10; ch = "Fp1", flim = (4, 20), ncyc = 0)
@test_throws ArgumentError itpc_spec(e10; ch = "Fp1", flim = (4, 20), ncyc = (0, 5))

@info "Test: mdiff()"
st, sts, p = NA._mdiff(m1, m2; method = :absdiff)
@test length(st) == 6
@test sts == 3.0
@test p >= 0.0 && p <= 1.0
st, sts, p = NA._mdiff(a1, a2; method = :absdiff)
@test size(st) == (2, 6)
@test sts == [1.0, 1.0]
@test p == [0.0, 0.0]
st, sts, p = NA._mdiff(m1, m2; method = :diff2int)
@test length(st) == 6
# squared differences of the means: 9, 1, 1
@test sts ≈ 6
@test p >= 0.0 && p <= 1.0
st, sts, p = NA._mdiff(a1, a2; method = :diff2int)
@test size(st) == (2, 6)
@test sts == [2.0, 2.0]
@test p == [0.0, 0.0]
st, sts, p = mdiff(e10, e10; ch1 = "Fp1", ch2 = "Fp1", method = :absdiff)
@test size(st) == (10, 3)
@test sts == [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
@test p == [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
st, sts, p = mdiff(e10, e10; ch1 = "Fp1", ch2 = "Fp1", method = :diff2int)
@test size(st) == (10, 3)
@test sts == [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
@test p == [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]

# reproducible with a seeded generator
for method_rng in (:absdiff, :diff2int)
    local f_rng =
        seed -> mdiff(
            e10, e10; ch1 = ["Fp1", "Fp2"], ch2 = ["C3", "C4"], n = 5,
            method = method_rng,
            rng = NA.Random.Xoshiro(seed))
    @test f_rng(1) == f_rng(1)
    @test f_rng(1).st != f_rng(2).st
end

@info "Test: mutual_information()"
@test NA._mutual_information(v1, v2) ≈ 0.41997309402
@test NA._mutual_information(a1) == [0.0 0.0; 0.0 0.0;;; 0.0 0.0; 0.0 0.0]
@test NA._mutual_information(a1, a2) == [0.0 0.0; 0.0 0.0]
m = NA.mutual_information(e10; ch = "all").mi
@test size(m) == (24, 24, 10)
m = NA.mutual_information(e10, e10; ch1 = "Fp1", ch2 = "Fp2").mi
@test size(m) == (1, 10)
# KSG estimator: bits; Gaussian signals: -log2(1 - r²) / 2
rng_mi = NA.Random.MersenneTwister(11)
x_mi = randn(rng_mi, 4000)
y_mi = 0.6 .* x_mi .+ 0.8 .* randn(rng_mi, 4000)
z_mi = randn(rng_mi, 4000)
mi_ksg = (a, b; k = 4) -> NA._mutual_information(a, b; method = :ksg, k)
@test mi_ksg(x_mi, y_mi) ≈ -log2(1 - 0.6^2) / 2 atol = 0.05
@test mi_ksg(x_mi, y_mi; k = 10) ≈ -log2(1 - 0.6^2) / 2 atol = 0.05
@test mi_ksg(x_mi, y_mi) ≈ mi_ksg(y_mi, x_mi) atol = 1e-6
@test mi_ksg(1e-6 .* x_mi .+ 3, y_mi) ≈ mi_ksg(x_mi, y_mi) atol = 1e-6
@test abs(mi_ksg(x_mi, z_mi)) < 0.05
# non-linear dependence without correlation
@test abs(NA.cor(x_mi, x_mi .^ 2)) < 0.15
@test mi_ksg(x_mi, x_mi .^ 2 .+ 0.1 .* z_mi) > 1
# quantized signals (ties) and flat signals
@test mi_ksg(round.(x_mi; digits = 1), round.(y_mi; digits = 1)) ≈
      -log2(1 - 0.6^2) / 2 atol = 0.05
@test mi_ksg(zeros(4000), y_mi) == 0
# brute-force definition of the estimator (KSG 1), standardized signals
let n = 200, k = 4
    a, b = x_mi[1:n], y_mi[1:n]
    a, b = a ./ NA.std(a), b ./ NA.std(b)
    dg = i -> -0.5772156649015329 + sum(1 / j for j = 1:(i - 1); init = 0.0)
    acc = 0.0
    for i = 1:n
        da, db = abs.(a .- a[i]), abs.(b .- b[i])
        d = max.(da, db)
        d[i] = Inf
        e = sort(d)[k]
        # the counts include the point itself: n_x + 1
        acc += dg(count(<(e), da)) + dg(count(<(e), db))
    end
    @test mi_ksg(a, b) ≈ (dg(k) + dg(n) - acc / n) / log(2) atol = 1e-6
end
m_mi = NA.mutual_information(e10; ch = ["Fp1", "Fp2", "Cz"], method = :ksg).mi
@test size(m_mi) == (3, 3, 10)
@test m_mi ≈ permutedims(m_mi, (2, 1, 3))
m_mi2 = NA.mutual_information(
    e10, e10; ch1 = "Fp1", ch2 = "Fp2", method = :ksg).mi
# (the noise added against ties differs)
@test vec(m_mi2) ≈ m_mi[1, 2, :] atol = 1e-3
@test_throws ArgumentError mutual_information(e10; ch = "all", method = :xyz)
@test_throws ArgumentError mutual_information(e10; ch = "all", method = :ksg, k = 0)
@test_throws ArgumentError mi_ksg([1.0, 2.0, 3.0], [1.0, 3.0, 2.0])

# equal values (quantized signal): the same result by default and with a seeded generator
q_mi = round.(randn(NA.Random.Xoshiro(3), 2, 300, 2); digits = 1)
@test NA._mutual_information(q_mi; method = :ksg) ==
      NA._mutual_information(q_mi; method = :ksg)
@test NA._mutual_information(q_mi; method = :ksg, rng = NA.Random.Xoshiro(1)) ==
      NA._mutual_information(q_mi; method = :ksg, rng = NA.Random.Xoshiro(1))
@test NA._mutual_information(q_mi; method = :ksg, rng = NA.Random.Xoshiro(1)) !=
      NA._mutual_information(q_mi; method = :ksg, rng = NA.Random.Xoshiro(2))

@info "Test: transfer_entropy()"
# 1 → 2 (lag 1), 3: independent; analytic TE of the linear Gaussian system: 0.1945 bits
function te_sim(n, ep; lag = 1)
    r = NA.Random.MersenneTwister(12)
    s = zeros(3, n, ep)
    for e = 1:ep, t = (lag + 1):n
        s[1, t, e] = 0.5 * s[1, t - 1, e] + randn(r)
        s[2, t, e] = 0.5 * s[2, t - 1, e] + 0.5 * s[1, t - lag, e] + randn(r)
        s[3, t, e] = randn(r)
    end
    return s
end
s_te = te_sim(512, 8)
te1 = NA._transfer_entropy(s_te)
@test te1.te[1, 2] ≈ 0.1945 atol = 0.04
@test all(abs(te1.te[i, j]) < 0.04 for i = 1:3, j = 1:3 if i != j && (i, j) != (1, 2))
@test all(te1.te[i, i] == 0 for i = 1:3)
@test all(isnan, te1.te_eff) && all(isnan, te1.p_perm) && all(isnan, te1.p_perm_adj)
# Gaussian signals: TE = GC / (2 ln 2)
@test te1.te[1, 2] ≈ NA._granger(s_te).gc[1, 2] / (2 * log(2)) atol = 0.04
# the same with other amplitudes and offsets of the channels; reproducible
@test NA._transfer_entropy(s_te .* [1e-6, 50, 1] .+ [1, -7, 0]).te ≈ te1.te atol =
    1e-6
@test NA._transfer_entropy(s_te).te == te1.te
# permutation test
te2 = NA._transfer_entropy(s_te[:, 1:256, 1:4]; nperm = 39)
@test te2.p_perm[1, 2] ≈ 1 / 40
@test te2.p_perm[2, 1] > 0.05
@test all(te2.p_perm[i, i] == 1 && te2.te_eff[i, i] == 0 for i = 1:3)
@test all(te2.p_perm_adj .>= te2.p_perm)
@test te2.te_eff[1, 2] ≈ te2.te[1, 2] atol = 0.05
# delayed interaction: detected only if the lag is covered
s_te3 = te_sim(512, 8; lag = 6)
@test NA._transfer_entropy(s_te3; lag = 6).te[1, 2] > 0.1
@test NA._transfer_entropy(s_te3; lag = 1).te[1, 2] < 0.05
@test NA._transfer_entropy(s_te3; lag = 4, dsrc = 3).te[1, 2] > 0.1
@test NA._transfer_entropy(s_te3; lag = 2, dsrc = 3, tau = 2).te[1, 2] > 0.1
# the epochs are not joined: a source shifted by one epoch gives no information
s_te4 = s_te[:, :, 1:4]
s_te4[1, :, :] = s_te[1, :, 5:8]
@test abs(NA._transfer_entropy(s_te4).te[1, 2]) < 0.05
# good spans of a continuous signal are pooled as epochs
s_te5 = reshape(s_te[:, :, 1:2], 3, :, 1)
@test NA._transfer_entropy(s_te5; spans = [1:512, 513:1024]).te[1, 2] ≈
      NA._transfer_entropy(s_te[:, :, 1:2]).te[1, 2] atol = 1e-6
# an artifact in a bad segment does not change the good spans
s_te6 = copy(s_te5)
s_te6[:, 401:450, 1] .+= 100
te6 = NA._transfer_entropy(s_te6; spans = [1:400, 451:1024]).te
@test te6 == NA._transfer_entropy(s_te5; spans = [1:400, 451:1024]).te
@test te6[1, 2] ≈ 0.1945 atol = 0.08
# flat channel
s_te7 = s_te[:, 1:256, 1:2]
s_te7[3, :, :] .= 5
te7 = NA._transfer_entropy(s_te7).te
@test all(==(0), te7[3, :]) && all(==(0), te7[:, 3]) && te7[1, 2] > 0.1
# object
te8 = transfer_entropy(e10; ch = ["Fp1", "Fp2", "Cz"])
@test size(te8.te) == (3, 3) && te8.labels == ["Fp1", "Fp2", "Cz"]
@test_throws ArgumentError transfer_entropy(e10; ch = "Fp1")
for kw in ((; lag = 0), (; dsrc = 0), (; dtrg = 0), (; tau = 0), (; k = 0), (; nperm = -1))
    @test_throws ArgumentError transfer_entropy(e10; ch = ["Fp1", "Fp2"], kw...)
end
@test_throws ArgumentError NA._transfer_entropy(s_te[:, 1:10, 1:1]; lag = 9)
# the same as the estimator calculated from the distances between all points
let lag = 2, dsrc = 2, dtrg = 2, tau = 3, k = 3, n = 200
    x = [NA._ksg_prepare(v, NA.Random.Xoshiro(1)) for v in eachrow(s_te[1:2, 1:n, 1])]
    t0 = (max(lag, 1) + tau + 1):n
    # maximum norm of the differences of a set of signals, each at its own delay
    d(v, lags) = [maximum(abs(v[a - l] - v[b - l]) for l in lags) for a in t0, b in t0]
    dx, dy, dz = d(x[1], (lag, lag + tau)), d(x[2], 0), d(x[2], (1, 1 + tau))
    e = [sort(r)[k + 1] for r in eachrow(max.(dx, dy, dz))]
    cnt(m) = vec(sum(m .< e; dims = 2))
    dg(m) = sum(1 / i for i = 1:(m - 1); init = 0.0) - MathConstants.eulergamma
    te_ref =
        dg(k) +
        sum(dg.(cnt(dz)) .- dg.(cnt(max.(dx, dz))) .- dg.(cnt(max.(dy, dz)))) /
        length(t0)
    @test NA._transfer_entropy(s_te[1:2, 1:n, 1:1]; lag, dsrc, dtrg, tau, k).te[1, 2] ≈
          te_ref / log(2) atol = 1e-6
end

f_te =
    seed -> NA._transfer_entropy(
        s_te[:, 1:128, 1:2]; nperm = 9, rng = NA.Random.Xoshiro(seed)).te_eff
@test f_te(1) == f_te(1)
@test f_te(1) != f_te(2)

@info "Test: msci95()"
@test NA._msci95(v1).sm == 3.0
@test NA._msci95(v1).se ≈ 0.70710678118
@test NA._msci95(v1).ll ≈ 1.61407070887
@test NA._msci95(v1).ul ≈ 4.3859292911
@test NA._msci95(v2).sm == 4.0
@test NA._msci95(v2).se ≈ 0.70710678118
@test NA._msci95(v2).ll ≈ 2.6140707088
@test NA._msci95(v2).ul ≈ 5.3859292911
@test NA._msci95(m1).sm == [2.5, 3.5, 4.5]
@test NA._msci95(m1).se ≈ [1.49999999999, 1.49999999999, 1.49999999999]
@test NA._msci95(m1).ll ≈ [-0.43999999999, 0.56000000000, 1.56000000000]
@test NA._msci95(m1).ul ≈ [5.43999999999, 6.43999999999, 7.43999999999]
@test NA._msci95(a1).sm == [1.0 1.0 1.0; 1.0 1.0 1.0]
@test NA._msci95(a1).se == [0.0 0.0 0.0; 0.0 0.0 0.0]
@test NA._msci95(a1).ll == [1.0 1.0 1.0; 1.0 1.0 1.0]
@test NA._msci95(a1).ul == [1.0 1.0 1.0; 1.0 1.0 1.0]

@test NA._msci95(v1, v2).sm == -1.0
@test NA._msci95(v1, v2).se == 1.0
@test NA._msci95(v1, v2).ll == -2.96
@test NA._msci95(v1, v2).ul == 0.96
@test NA._msci95(m1, m2).sm == [-4.0; 2.0;;]
@test NA._msci95(m1, m2).se ≈ [0.81649658092; 0.81649658092;;]
@test NA._msci95(m1, m2).ll ≈ [-5.6003332986; 0.399666701381;;]
@test NA._msci95(m1, m2).ul ≈ [-2.39966670138; 3.60033329861;;]

@test NA._msci95(a1, a2).sm == [1.0 1.0; 1.0 1.0]
@test NA._msci95(a1, a2).se == [0.0 0.0; 0.0 0.0]
@test NA._msci95(a1, a2).ll == [1.0 1.0; 1.0 1.0]
@test NA._msci95(a1, a2).ul == [1.0 1.0; 1.0 1.0]

sm, ss, su, sl = msci95(e10; ch = "all")
@test size(sm) == (10, 2560)
@test size(ss) == (10, 2560)
@test size(su) == (10, 2560)
@test size(sl) == (10, 2560)
sm, ss, su, sl = msci95(e10; ch = "all", method = :boot)
@test size(sm) == (10, 2560)
@test size(ss) == (10, 2560)
@test size(su) == (10, 2560)
@test size(sl) == (10, 2560)
f_ms =
    seed -> msci95(
        e10;
        ch = ["Fp1", "Fp2", "C3"],
        method = :boot,
        rng = NA.Random.Xoshiro(seed),
    )
@test f_ms(1) == f_ms(1)
@test f_ms(1) != f_ms(2)
f_ms = seed -> NA._msci95(collect(1.0:20); method = :boot, rng = NA.Random.Xoshiro(seed))
@test f_ms(1) == f_ms(1)
@test f_ms(1) != f_ms(2)
sm, ss, su, sl = msci95(e10, e10; ch1 = "Fp1", ch2 = "Fp2")
@test size(sm) == (1, 10)
@test size(ss) == (1, 10)
@test size(su) == (1, 10)
@test size(sl) == (1, 10)

@info "Test: eros()"
s, f, t = eros(e10; ch = "Fp1", method = :stft)
@test size(s) == (129, 89, 1)
@test length(f) == 129
@test length(t) == 89
s, f, t = eros(e10; ch = "Fp1", method = :mt)
@test size(s) == (129, 89, 1)
@test length(f) == 129
@test length(t) == 89
s, f, t = eros(e10; ch = "Fp1", method = :mw)
@test size(s) == (129, 2560, 1)
@test length(f) == 129
@test length(t) == 2560
s, f, t = eros(e10; ch = "Fp1", method = :gh)
@test size(s) == (129, 2560, 1)
@test length(f) == 129
@test length(t) == 2560
s, f, t = eros(e10; ch = "Fp1", method = :cwt)
@test size(s) == (30, 2560, 1)
@test length(f) == 30
@test length(t) == 2560

@info "Test: erds(), erds_tf()"
# synthetic trials: 10 Hz oscillation, its amplitude drops after the event (0–3 s) in Fp1
ed = epoch_ts(e10; ts = -5.0)
t_ed = ed.epoch_time
rng_ed = NA.Random.Xoshiro(1)
for ep = 1:nepochs(ed), c = 1:2
    amp_ed = c == 1 ? [0 <= x < 3 ? 2.0 : 10.0 for x in t_ed] : fill(10.0, length(t_ed))
    ed.data[c, :, ep] =
        amp_ed .* sin.(2π * 10 .* t_ed .+ 2π * rand(rng_ed)) .+ randn(rng_ed, length(t_ed))
end
ti_ed(x) = argmin(abs.(t_ed .- x))
bi_ed = findall(x -> -4 <= x <= -1, t_ed)
r = erds(ed; ch = ["Fp1", "Fp2"], flim = (8, 12), bl = (-4, -1))
@test size(r.erds) == (2, length(t_ed)) && size(r.p) == (2, length(t_ed))
@test r.t == t_ed && length(r.r) == 2
@test isnothing(r.pv) && isnothing(r.mask)
# expected ERD: 2² / 10² - 1 = -96%
@test -100 < r.erds[1, ti_ed(1.5)] < -85
@test abs(r.erds[2, ti_ed(1.5)]) < 15
@test abs(r.erds[1, ti_ed(4.0)]) < 15
# the mean ERD/ERS of the baseline is 0
@test all(x -> abs(x) < 1e-8, mean(r.erds[:, bi_ed]; dims = 2))
@test r.erds ≈ (r.p ./ r.r .- 1) .* 100
# epoch edges: the band-pass filter does not lower the power at the end of the epoch
@test abs(r.erds[2, end]) < 30
# bootstrap test
r = erds(ed; ch = ["Fp1", "Fp2"], flim = (8, 12), bl = (-4, -1), tlim = (-4, 4),
    nboot = 200, rng = NA.Random.Xoshiro(2))
@test r.t[1] >= -4 && r.t[end] <= 4 && size(r.erds, 2) == length(r.t)
@test size(r.pv) == size(r.erds) && r.mask == (r.pv .< 0.05)
@test all(x -> 0 < x <= 1, r.pv)
i15 = argmin(abs.(r.t .- 1.5))
@test r.mask[1, i15] && !r.mask[2, i15]
r2 = erds(ed; ch = ["Fp1", "Fp2"], flim = (8, 12), bl = (-4, -1), tlim = (-4, 4),
    nboot = 200, rng = NA.Random.Xoshiro(2))
@test r2.pv == r.pv
r1, r2 = [
    erds(ed; ch = "Fp1", flim = (8, 12), bl = (-4, -1), nboot = 50,
        rng = NA.Random.Xoshiro(2), correction = c) for c in (:none, :bky)
]
@test r2.pv ≈ p_adjust(r1.pv; method = :bky)
r = erds(ed; ch = "Fp1", flim = (8, 12), bl = (-4, -1), method = :hilbert, itv = true,
    smooth = 0, nboot = 50, correction = :none)
@test -100 < r.erds[1, ti_ed(1.5)] < -85
@test_throws ArgumentError erds(ed; ch = "Fp1", flim = (0, 12), bl = (-4, -1))
@test_throws ArgumentError erds(ed; ch = "Fp1", flim = (8, 200), bl = (-4, -1))
@test_throws ArgumentError erds(ed; ch = "Fp1", flim = (8, 12), bl = (-9, -8))
@test_throws ArgumentError erds(ed; ch = "Fp1", flim = (8, 12), bl = (-1, -4))
@test_throws ArgumentError erds(
    ed;
    ch = "Fp1",
    flim = (8, 12),
    bl = (-4, -1),
    tlim = (0, 9),
)
@test_throws ArgumentError erds(ed; ch = "Fp1", flim = (8, 12), bl = (-4, -1), method = :x)
@test_throws ArgumentError erds(ed; ch = "Fp1", flim = (8, 12), bl = (-4, -1), nboot = -1)
@test_throws ArgumentError erds(ed; ch = "Fp1", flim = (8, 12), bl = (-4, -1), alpha = 1)
@test_throws ArgumentError erds(ed; ch = "Fp1", flim = (8, 12), bl = (-4, -1),
    correction = :x)
@test_throws ArgumentError erds(eeg; ch = "Fp1", flim = (8, 12), bl = (0, 1))
# ERP object: the average (epoch 1) is not used
r = erds(average_epochs(ed); ch = "Fp1", flim = (8, 12), bl = (-4, -1))
@test r.erds ≈ erds(ed; ch = "Fp1", flim = (8, 12), bl = (-4, -1)).erds
# time-frequency maps
tf = erds_tf(ed; ch = ["Fp1", "Fp2"], bl = (-4, -1), flim = (2, 30))
@test size(tf.erds) == (length(tf.f), length(t_ed), 2)
@test tf.f[1] >= 2 && tf.f[end] <= 30 && tf.t ≈ t_ed
@test isnothing(tf.pv)
fi10 = argmin(abs.(tf.f .- 10))
@test tf.erds[fi10, ti_ed(1.5), 1] < -80
@test abs(tf.erds[fi10, ti_ed(1.5), 2]) < 20
@test all(x -> abs(x) < 1e-8, mean(tf.erds[:, bi_ed, :]; dims = 2))
tf = erds_tf(ed; ch = "Fp1", bl = (-4, -1), flim = (5, 15), tlim = (-4, 4), nboot = 50,
    rng = NA.Random.Xoshiro(1), itv = true, correction = :none)
@test size(tf.pv) == size(tf.erds) && size(tf.mask) == size(tf.erds)
@test tf.mask[argmin(abs.(tf.f .- 10)), argmin(abs.(tf.t .- 1.5)), 1]
tf = erds_tf(ed; ch = "Fp1", bl = (-4, -1), method = :stft, wlen = 256, woverlap = 192)
@test size(tf.erds, 1) == length(tf.f) && tf.f[1] > 0
@test_throws ArgumentError erds_tf(ed; ch = "Fp1", bl = (-4, -1), db = true)
@test_throws ArgumentError erds_tf(ed; ch = "Fp1", bl = (-4, -1), method = :hht)
@test_throws ArgumentError erds_tf(ed; ch = "Fp1", bl = (-9, -8))
@test_throws ArgumentError erds_tf(eeg; ch = "Fp1", bl = (0, 1))

@info "Test: phdiff()"
@test NA._phdiff(a1, avg = :phase, h = true) == zeros(2, 3, 2)
p = phdiff(e10; ch = "all", avg = :phase)
@test size(p) == (24, 1281, 10)
p = phdiff(e10; ch = "all", avg = :phase)
@test size(p) == (24, 1281, 10)
p = phdiff(e10; ch = "all", avg = :phase, h = true)
@test size(p) == (24, 2560, 10)
p = phdiff(e10; ch = "all", avg = :phase, h = true)
@test size(p) == (24, 2560, 10)

@info "Test: pli()"
pv, sd, phd, s1ph, s2ph = NA._pli(v1, v2)
@test 0 <= pv <= 1
@test sd == [-5.0, -3.0, -1.0, 1.0, 3.0]
@test all(-π .< phd .<= π)
@test length(s1ph) == 5
@test length(s2ph) == 5
# constant phase lag: PLI = 1 and wPLI = 1
x1 = sin.(2π * 8 .* (0:511) ./ 256)
x2 = sin.(2π * 8 .* (0:511) ./ 256 .- π / 2)
@test NA._pli(x1, x2).pv ≈ 1 atol = 0.05
@test NA._wpli(x1, x2).pv ≈ 1 atol = 0.05
# identical signals (zero lag): wPLI = 0; zero lag + independent noise: wPLI small
@test NA._wpli(x1, x1).pv == 0
rng_w = NA.Random.MersenneTwister(3)
w0 = [
    NA._wpli(
        x1 .+ 0.3 .* randn(rng_w, 512),
        0.8 .* x1 .+ 0.3 .* randn(rng_w, 512),
    ).pv for _ = 1:20
]
w4 = [
    NA._wpli(x1 .+ 0.3 .* randn(rng_w, 512), x2 .+ 0.3 .* randn(rng_w, 512)).pv
    for _ = 1:20
]
@test sum(w0) / length(w0) < 0.3 && sum(w4) / length(w4) > 0.9
# across epochs (matrix method): zero lag ≈ 0, constant lag = 1
m0a = hcat([x1 .+ 0.3 .* randn(rng_w, 512) for _ = 1:30]...)
m0b = 0.8 .* m0a .+ 0.3 .* randn(rng_w, 512, 30)
@test abs(NA._wpli(m0a, m0b; debiased = true)) < 0.2
@test NA._wpli(hcat(x1, x1, x1), hcat(x2, x2, x2)) ≈ 1
@test_throws ArgumentError NA._wpli(reshape(x1, :, 1), reshape(x2, :, 1))
# debiased wPLI of a constant lag ≈ 1
@test NA._wpli(x1, x2; debiased = true).pv ≈ 1 atol = 0.05
pv = pli(e10; ch = "all").pv;
@test size(pv) == (24, 24, 10)
pv, sd, phd, s1p, s2p = pli(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = 1, ep2 = 1)
@test pv ≈ [0.29453125;;]
@test size(sd) == (1, 2560, 1)
@test size(phd) == (1, 2560, 1)
@test size(s1p) == (1, 2560, 1)
@test size(s2p) == (1, 2560, 1)

@info "Test: plv()"
pv, phd, s1ph, s2ph = NA._plv(v1, v2)
@test pv ≈ 0.612599285
@test phd == [-5.0, -3.0, -1.0, 1.0, 3.0]
@test length(s1ph) == 5
@test length(s2ph) == 5
pv = plv(e10; ch = "all").pv;
@test size(pv) == (24, 24, 10)
pv, sd, phd, s1p, s2p = plv(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = 1, ep2 = 1)
@test pv ≈ [0.19964881;;]
@test size(sd) == (1, 2560, 1)
@test size(phd) == (1, 2560, 1)
@test size(s1p) == (1, 2560, 1)
@test size(s2p) == (1, 2560, 1)

@info "Test: channel pairs of two-object functions"
# rows follow the pairs in the order given (ch1[i] with ch2[i]), not the object order
for (f, get) in
    ((plv, x -> x.pv), (pli, x -> x.pv), (corr, x -> x.cor), (cosim, x -> x.cs),
    (aecor, x -> x.aec), (NA.coherence, x -> x.msc))
    local rp, rp1, rp2
    rp = get(f(e10, e10; ch1 = ["O1", "F3"], ch2 = ["O2", "F4"], ep1 = 1:2, ep2 = 1:2))
    rp1 = get(f(e10, e10; ch1 = "O1", ch2 = "O2", ep1 = 1:2, ep2 = 1:2))
    rp2 = get(f(e10, e10; ch1 = "F3", ch2 = "F4", ep1 = 1:2, ep2 = 1:2))
    @test selectdim(rp, 1, 1) ≈ selectdim(rp1, 1, 1)
    @test selectdim(rp, 1, 2) ≈ selectdim(rp2, 1, 1)
end

@info "Test: psd()"
p, f = NA._psd(rand(100); fs = 10, wlen = 10, woverlap = 5)
@test length(p) == 6
@test f == [0.0, 1.0, 2.0, 3.0, 4.0, 5.0]
p, f = NA._psd(rand(10, 100); fs = 10, wlen = 10, woverlap = 5)
@test size(p) == (10, 6)
p, f = NA._psd(rand(10, 100, 10); fs = 10, wlen = 10, woverlap = 5)
@test size(p) == (10, 6, 10)
p, f = NA._psd(rand(100); fs = 10, method = :mt, woverlap = 5)
@test length(p) == 51
@test round.(f, digits = 3) == 0.0:0.1:5.0
p, f = NA._psd(rand(10, 100); fs = 10, method = :mt, woverlap = 5)
@test size(p) == (10, 51)
p, f = NA._psd(rand(10, 100, 10); fs = 10, method = :mt, woverlap = 5)
@test size(p) == (10, 51, 10)
# equal-weight multitaper equals DSP.mt_pgram
x = randn(1001)
x .-= mean(x)
p, f = NA._psd(x; fs = 256, method = :mt, nt = 7, adaptive = false)
pg = NA.DSP.mt_pgram(x; fs = 256, nw = 4, ntapers = 7)
@test p ≈ NA.DSP.power(pg)[1:length(f)]
p, f = NA._psd(x; fs = 256, method = :mt, nt = 7)
@test length(p) == length(f) && all(isfinite, p)
p, f = NA.psd(e10; ch = "Fp1")
@test size(p) == (1, 129, 10)
@test f == 0.0:1.0:128.0
p, f = NA.psd(e10; ch = "Fp1", method = :fft)
@test size(p) == (1, 1281, 10)
@test round.(f, digits = 3) == 0.0:0.1:128.0
p, f = NA.psd(e10; ch = "Fp1", method = :stft)
@test size(p) == (1, 129, 10)
@test round.(f, digits = 3) == 0.0:1.0:128.0
p, f = NA.psd(e10; ch = "Fp1", method = :mt)
@test size(p) == (1, 1281, 10)
@test round.(f, digits = 3) == 0.0:0.1:128.0
p, f = NA.psd(e10; ch = "Fp1", method = :mw)
@test size(p) == (1, 128, 10)
@test round.(f, digits = 3) == 1.0:1.0:128.0
p, f = NA.psd(e10; ch = "Fp1", method = :gh)
@test size(p) == (1, 129, 10)
@test round.(f, digits = 3) == 0.0:1.0:128.0

@info "Test: env_cor()"
e1, t = envelope(e10; ch = "all")
e2, t = envelope(e10; ch = "all")
ec, p = env_cor(e1, e2)
@test ec[1] <= 1.0
@test p[1] <= 1.0

@info "Test: psd_rel()"
p, f = NA._psd_rel(rand(100); fs = 10, flim = (0, 1), wlen = 10, woverlap = 5)
@test length(p) == 6
@test f == [0.0, 1.0, 2.0, 3.0, 4.0, 5.0]
p, f =
    NA._psd_rel(rand(10, 100); fs = 10, flim = (0, 1), wlen = 10, woverlap = 5)
@test size(p) == (10, 6)
p, f = NA._psd_rel(
    rand(10, 100, 10);
    fs = 10,
    flim = (0, 1),
    wlen = 10,
    woverlap = 5,
)
@test size(p) == (10, 6, 10)
p, f = NA._psd_rel(
    rand(100);
    fs = 10,
    method = :mt,
    flim = (0, 1),
    wlen = 10,
    woverlap = 5,
)
@test length(p) == 51
@test round.(f, digits = 3) == 0.0:0.1:5.0
p, f = NA._psd_rel(
    rand(10, 100);
    fs = 10,
    method = :mt,
    flim = (0, 1),
    wlen = 10,
    woverlap = 5,
)
@test size(p) == (10, 51)
p, f = NA._psd_rel(
    rand(10, 100, 10);
    fs = 10,
    method = :mt,
    flim = (0, 1),
    wlen = 10,
    woverlap = 5,
)
@test size(p) == (10, 51, 10)
p, f = psd_rel(e10; ch = "Fp1", flim = (0, 1))
@test size(p) == (1, 129, 10)
@test f[1] == 0.0
@test f[end] == 128.0
p, f = psd_rel(e10; ch = "Fp1", method = :mt, flim = (0, 1))
@test size(p) == (1, 1281, 10)
@test f[1] == 0.0
@test f[end] == 128.0
p, f = psd_rel(e10; ch = "Fp1", method = :fft, flim = (0, 1))
@test size(p) == (1, 1281, 10)
@test f[1] == 0.0
@test f[end] == 128.0
p, f = psd_rel(e10; ch = "Fp1", method = :stft, flim = (0, 1))
@test size(p) == (1, 129, 10)
@test f[1] == 0.0
@test f[end] == 128.0
p, f = psd_rel(e10; ch = "Fp1", method = :mw, flim = (0, 1))
@test size(p) == (1, 128, 10)
@test f[1] == 1.0
@test f[end] == 128.0
p, f = psd_rel(e10; ch = "Fp1", method = :gh, flim = (0, 1))
@test size(p) == (1, 129, 10)
@test f[1] == 0.0
@test f[end] == 128.0

@info "Test: psd_slope()"
lf, ls, pf = NA._psd_slope(rand(100); fs = 10, wlen = 10, woverlap = 5)
@test length(lf) == 6
@test pf == [0.0, 1.0, 2.0, 3.0, 4.0, 5.0]
lf, ls, pf = NA._psd_slope(rand(10, 100, 10); fs = 10, wlen = 10, woverlap = 5)
@test size(lf) == (10, 6, 10)
@test size(ls) == (10, 10)
lf, ls, pf = psd_slope(e10; ch = "Fp1")
@test size(lf) == (1, 129, 10)
@test size(ls) == (1, 10)
@test pf[1] == 0.0
@test pf[end] == 128.0
lf, ls, pf = psd_slope(e10; ch = "Fp1", method = :stft)
@test size(lf) == (1, 129, 10)
@test size(ls) == (1, 10)
@test pf[1] == 0.0
@test pf[end] == 128.0
lf, ls, pf = psd_slope(e10; ch = "Fp1", method = :fft)
@test size(lf) == (1, 1281, 10)
@test size(ls) == (1, 10)
@test pf[1] == 0.0
@test pf[end] == 128.0
lf, ls, pf = psd_slope(e10; ch = "Fp1", method = :mt)
@test size(lf) == (1, 1281, 10)
@test size(ls) == (1, 10)
@test pf[1] == 0.0
@test pf[end] == 128.0
lf, ls, pf = psd_slope(e10; ch = "Fp1", method = :mw)
@test size(lf) == (1, 128, 10)
@test size(ls) == (1, 10)
@test pf[1] == 1.0
@test pf[end] == 128.0
lf, ls, pf = psd_slope(e10; ch = "Fp1", method = :gh)
@test size(lf) == (1, 129, 10)
@test size(ls) == (1, 10)
@test pf[1] == 0.0
@test pf[end] == 128.0

@info "Test: amp()"
amp_data = NA.amp(e10; ch = "all")
@test size(amp_data.peak_amp) == (24, 10)
@test size(amp_data.rms_amp) == (24, 10)
@test size(amp_data.p2p_amp) == (24, 10)
@test size(amp_data.semi_p2p_amp) == (24, 10)
@test size(amp_data.ms_amp) == (24, 10)
@test size(amp_data.te_signal) == (24, 10)

@info "Test: rms()"
@test NA._rms(v1) == 3.3166247903554
@test NA._rms(a1) == [1.0 1.0; 1.0 1.0]
@test NA.rms(e10, ch = "Fp1") ≈
      [
    61.392375488 56.08131375 24.663485263 50.475698329 25.628403821 50.588155212 53.699695346 63.480314377 40.975312719 51.974070055
]

@info "Test: rmse()"
@test NA._rmse(v1, v2) == 3.0
@test NA._rmse(a1, a2) == [1.0 1.0; 1.0 1.0]
@test length(NA.rmse(e10, e10, ch1 = "Fp1", ch2 = "Fp2")) == 10

@info "Test: snr()"
@test NA._snr(v1, v2) ≈ 3.01029995663
@test NA._snr(v1) ≈ 1.89736659610
@test NA.snr2(v1) ≈ 1.20604537831
sn, f = NA.snr(e10; ch = "all", type = :rms)
@test size(sn) == (24, 1281)
@test length(f) == 1281
sn, f = NA.snr(e10; ch = "all", type = :mean)
@test size(sn) == (24, 1281)
@test length(f) == 1281

@info "Test: _morlet_conv()"
let s = e10.data[1, 1:1000, 1], f = [0.0, 5.0, 10.0, 20.0], ncyc = [3, 4, 5, 6],
    t = [1.0, 2.0, 2.0, 1.0]

    NA._morlet_conv(s; fs = 256, f = f, ncyc = ncyc, t = t) do idx, y
        kernel = generate_morlet(256, f[idx], t[idx]; ncyc = ncyc[idx], complex = true)
        @test y ≈ NA._fconv(s; kernel = kernel)
    end
end

@info "Test: spectrogram()"
# the same results for objects and vectors (reused wavelets), exact dB floor for zero power
let s = @view(e10.data[2, :, 2])
    @test spectrogram(e10; ch = labels(e10)[2], method = :mw).p[:, :, 1, 2] ≈
          mwspectrogram(s; fs = sr(e10)).p
    @test spectrogram(e10; ch = labels(e10)[2], method = :cwt, db = false).p[:, :, 1, 2] ≈
          cwtspectrogram(s; fs = sr(e10)).m .^ 2
end
@test NA._pow2db_finite([0.0, 1.0, 100.0]) == [0.0, 0.0, 20.0]
@test NA._pow2db_finite([0.0, 0.0]) == [-Inf, -Inf]
sp, sf, st = NA.spectrogram(e10; ch = "Fp1", method = :stft)
@test size(sp) == (129, 89, 1, 10)
@test length(sf) == 129
@test length(st) == 89
sp, sf, st = NA.spectrogram(e10; ch = "Fp1", method = :mt)
@test size(sp) == (129, 89, 1, 10)
@test length(sf) == 129
@test length(st) == 89
# frequency-dependent multitaper smoothing
# constant W = nw × fs / wlen reproduces nt = 2nw - 1 tapers (DSP.mt_spectrogram)
sp_nt =
    NA.spectrogram(e10; ch = ["Fp1", "Fp2"], method = :mt, nt = 7, db = false)
sp_w =
    NA.spectrogram(e10; ch = ["Fp1", "Fp2"], method = :mt, fsmo = 4, db = false)
@test sp_w.f == sp_nt.f
@test sp_w.t == sp_nt.t
@test sp_w.p ≈ sp_nt.p
x = randn(NA.Random.MersenneTwister(1), 2560)
a = NA._spectrogram(
    x;
    fs = 256,
    method = :mt,
    nt = 3,
    wlen = 200,
    woverlap = 150,
    db = false,
)
b = NA._spectrogram(
    x;
    fs = 256,
    method = :mt,
    fsmo = 2 * 256 / 200,
    wlen = 200,
    woverlap = 150,
    db = false,
)
@test b.f == a.f
@test b.p ≈ a.p
# W = 0.4 × f: number of tapers per frequency (at least 1), K = 2 × W × wlen / fs - 1
mtk = NA._mt_kernels(; fs = 256, wlen = 256, fsmo = (0, 0.4 * 128))
@test mtk.f[[1, 6, 11, 41]] == [0, 5, 10, 40]
@test mtk.nt[[1, 2, 6, 11, 41]] == [1, 1, 3, 7, 31]
@test all(size(mtk.k[idx]) == (256, mtk.nt[idx]) for idx in eachindex(mtk.f))
# broader smoothing at high frequencies: lower variance of white noise power over time
a = NA._spectrogram(x; fs = 256, method = :mt, nt = 3, db = false)
b = NA._spectrogram(x; fs = 256, method = :mt, fsmo = (0, 0.4 * 128), db = false)
@test std(b.p[100, :]) / mean(b.p[100, :]) < std(a.p[100, :]) / mean(a.p[100, :])
# total power is preserved (unit-energy tapers)
@test isapprox(mean(b.p), mean(a.p); rtol = 0.05)
# the offset of the signal does not leak into the spectrogram
@test NA._spectrogram(x .+ 1000; fs = 256, method = :mt, nt = 3, db = false).p ≈ a.p
@test NA._spectrogram(
    x .+ 1000; fs = 256, method = :mt, fsmo = (0, 0.4 * 128), db = false,
).p ≈ b.p
@test size(
    NA._spectrogram(randn(2, 2560); fs = 256, method = :mt, fsmo = (1, 20)).p,
) == (129, 89, 2)
@test_throws ArgumentError NA._mt_kernels(; fs = 256, wlen = 256, fsmo = 128)
@test_throws ArgumentError NA._mt_kernels(; fs = 256, wlen = 256, fsmo = -1)
@test size(eros(e10; ch = "Fp1", method = :mt, fsmo = (1, 20)).s, 1) == 129
@test size(envelope(e10; ch = "Fp1", type = :spec, method = :mt, fsmo = (1, 20)).e) ==
      (1, 89, 10)
sp, sf, st = NA.spectrogram(e10; ch = "Fp1", method = :mw)
@test size(sp) == (129, 2560, 1, 10)
@test length(sf) == 129
@test length(st) == 2560
sp, sf, st = NA.spectrogram(e10; ch = "Fp1", method = :gh)
@test size(sp) == (129, 2560, 1, 10)
@test length(sf) == 129
@test length(st) == 2560
sp, sf, st = NA.spectrogram(e10; ch = "Fp1", method = :cwt)
@test size(sp) == (30, 2560, 1, 10)
@test length(sf) == 30
@test length(st) == 2560

@info "Test: spec_seg()"
spec_data = NA.spectrogram(e10; ch = "Fp1")
sp, sf, st = spec_data.p, spec_data.f, spec_data.t
# time points are the window centers (the first one at wlen / 2 = 0.5 s)
sp, sst, t, f = spec_seg(sp, sf, st; ch = 1, t = (1, 2), f = (0, 10))
@test size(sp) == (11, 11, 10)
@test t == (6, 16)
@test f == (1, 11)

@info "Test: stationarity()"
s = NA.stationarity(e10; ch = "all", method = :adf)
@test size(s) == (24, 2, 10)
# ADF: white noise is stationary (small p), a random walk is not (large p); values are not rounded
adf_obj = deepcopy(e10)
rng = NA.Random.Xoshiro(7)
adf_obj.data[1, :, 1] = randn(rng, size(adf_obj.data, 2))
adf_obj.data[2, :, 1] = cumsum(randn(rng, size(adf_obj.data, 2)))
s = NA.stationarity(adf_obj; ch = labels(adf_obj)[1:2], method = :adf)
@test s[1, 2, 1] < 0.01 && s[2, 2, 1] > 0.1
@test s[1, 1, 1] < s[2, 1, 1] && s[1, 1, 1] != round(s[1, 1, 1]; digits = 2)
s = NA.stationarity(e10; ch = "all", method = :cov)
# 2560 samples / 10 = 256 windows, 255 distances
@test size(s) == (255, 10)
s = NA.stationarity(e10; ch = "all", method = :hilbert)
@test size(s) == (24, 2559, 10)
s = NA.stationarity(e10; ch = "all", method = :mean)
@test size(s) == (24, 10, 10)
s = NA.stationarity(e10; ch = "all", method = :var)
@test size(s) == (24, 10, 10)

@info "Test: cpsd()"
pxy, f = cpsd(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = 1, ep2 = 1, method = :mt)
@test size(pxy) == (1, 1281, 1)
@test length(f) == 1281
pxy, f = cpsd(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = 1, ep2 = 1, method = :fft)
@test size(pxy) == (1, 1281, 1)
@test length(f) == 1281
pxy, f = cpsd(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = 1, ep2 = 1, method = :stft)
@test size(pxy) == (1, 129, 1)
@test length(f) == 129

@info "Test: tkeo()"
@test NA._tkeo(v1) == [1.0, 1.0, 1.0, 1.0, 1.0]
@test NA._tkeo(a1) == zeros(2, 3, 2)
# :der: ẋ² - x·ẍ of sin(ωn) is ω² (central differences)
x = sin.(0.1 .* (1:200))
@test NA._tkeo(x; method = :der)[10:190] ≈ fill(0.01, 181) rtol = 0.01
t = tkeo(e10; ch = "all", method = :pow)
@test size(t) == (24, 2560, 10)
t = tkeo(e10; ch = "all", method = :der)
@test size(t) == (24, 2560, 10)
t = tkeo(e10; ch = "all", method = :amp)
@test size(t) == (24, 2560, 10)

@info "Test: total_power()"
tp = total_power(e10; ch = "Fp1")
@test size(tp) == (1, 10)
tp = total_power(e10; ch = "Fp1", method = :welch)
@test size(tp) == (1, 10)
tp = total_power(e10; ch = "Fp1", method = :fft)
@test size(tp) == (1, 10)
tp = total_power(e10; ch = "Fp1", method = :stft)
@test size(tp) == (1, 10)
tp = total_power(e10; ch = "Fp1", method = :mt)
@test size(tp) == (1, 10)
tp = total_power(e10; ch = "Fp1", method = :mw)
@test size(tp) == (1, 10)
tp = total_power(e10; ch = "Fp1", method = :gh)
@test size(tp) == (1, 10)

@info "Test: pacor()"
pa, l = pacor(e10; ch = "all", l = 2)
@test size(pa) == (24, 1025, 10)
@test length(l) == 1025

@info "Test: xcov()"
xc, l = xcov(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = 1, ep2 = 2)
@test size(xc) == (1, 513, 1)
@test length(l) == 513
xc, l = xcov(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = 1, ep2 = 2, biased = false)
@test size(xc) == (1, 513, 1)
@test length(l) == 513
xc, l = xcov(
    e10,
    e10;
    ch1 = "Fp1",
    ch2 = "Fp2",
    ep1 = 1,
    ep2 = 2,
    method = :cov,
    biased = false,
)
@test size(xc) == (1, 513, 1)
@test length(l) == 513
xc, l =
    xcov(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = 1, ep2 = 2, method = :cov, biased = true)
@test size(xc) == (1, 513, 1)
@test length(l) == 513
xc, l = xcov(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = 1, ep2 = 2, method = :stat)
@test size(xc) == (1, 513, 1)
@test length(l) == 513

@info "Test: xcor()"
xc, l = xcor(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = 1, ep2 = 2)
@test size(xc) == (1, 513, 1)
@test length(l) == 513
xc, l = xcor(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = 1, ep2 = 2, biased = false)
@test size(xc) == (1, 513, 1)
@test length(l) == 513
xc, l = xcor(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = 1, ep2 = 2, method = :cov)
@test size(xc) == (1, 513, 1)
@test length(l) == 513
xc, l = xcor(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = 1, ep2 = 2, method = :stat)
@test size(xc) == (1, 513, 1)
@test length(l) == 513

@info "Test: response measures of averaged NIRS objects"
nirs_amp = import_nirs(joinpath(testfiles_path, "nirs", "fnirs-test-nirs.nirs"))
nirs_ep = epoch(od2conc(intensity2od(nirs_amp)); ep_len = 10)
nirs_ep.epoch_time = nirs_ep.epoch_time .- 2
nirs_avg = average_epochs(nirs_ep; bl = (-2, 0))
@test datatype(nirs_avg) == "avg" && NA._modality(nirs_avg) == "nirs"
# the average (epoch 1) is not one of the epochs
@test std(nirs_avg) ≈ std(nirs_avg.data[:, :, 2:end]; dims = 3)[:, :, 1]
# known response in the average: peak of 100 at 3 s, trough of -50 at -1 s, 0 elsewhere
i_pos = vsearch(3, nirs_avg.epoch_time)
i_neg = vsearch(-1, nirs_avg.epoch_time)
nirs_avg.data[1, :, 1] .= 0
nirs_avg.data[1, i_pos, 1] = 100
nirs_avg.data[1, i_neg, 1] = -50
@test avg_peaks(nirs_avg)[1, :] == [i_pos, i_neg]
ch_amp = labels(nirs_avg)[1]
@test avg_measures(nirs_avg; ch = ch_amp, t = 3).mean == [100]
nm = avg_measures(nirs_avg; ch = ch_amp, t = (0, 5))
@test (nm.min, nm.max) == ([0], [100])
@test avg_measures(nirs_avg; ch = ch_amp, t = (3.5, 7)).max == [0]
@test avg_measures(nirs_avg; ch = ch_amp, t = (-2, 0)).min == [-50]
nirs_avg.data[1, :, 1] .= 2
nm = avg_measures(nirs_avg; ch = ch_amp, t = (0, 5))
@test nm.auc ≈ [10] && nm.auc_pos ≈ [10] && nm.auc_neg == [0]
# not averaged: epoch 1 is not a response
@test_throws "averaged" avg_peaks(nirs_ep)
@test_throws "averaged" avg_peaks(nirs_amp)
@test_throws ArgumentError avg_peaks(e10)

@info "Test: avg_measures()"
# known responses: triangle with a peak of 10 at 1 s (0 at 0 s and 2 s), of -4 at 2 s (0 at
# 1 s and 3 s), scaled and shifted in each epoch
em_ep = keep_epoch(e10; ep = 1:4)
em_ep.epoch_time = em_ep.epoch_time .- 2
em_t = em_ep.epoch_time
em_g = [0.5, 1.5, 0.8, 1.2]
em_dc = [100, -50, 20, 7]
for ep = 1:4
    em_ep.data[1, :, ep] = 10 .* max.(0, 1 .- abs.(em_t .- 1)) .* em_g[ep] .+ em_dc[ep]
    em_ep.data[2, :, ep] = -4 .* max.(0, 1 .- abs.(em_t .- 2)) .* em_g[ep] .+ em_dc[ep]
end
em_ch = labels(em_ep)[1:2]
em = average_epochs(em_ep; bl = (-1, 0), blfirst = true)
em_m = avg_measures(em; ch = em_ch, t = (0, 3))
@test em_m.channel == em_ch
@test em_m.type == ["eeg", "eeg"]
@test em_m.n == [4, 4]
@test em_m.mean ≈ [10 / 3, -4 / 3] rtol = 0.01
@test em_m.se ≈ abs.(em_m.mean) .* std(em_g) ./ 2
@test em_m.peak ≈ [10, -4]
@test em_m.t_peak ≈ [1, 2]
@test em_m.t_max[1] ≈ 1 && em_m.t_min[2] ≈ 2
@test em_m.ptp ≈ [10, 4]
@test em_m.edge == [false, false]
@test em_m.auc ≈ [10, -4] rtol = 0.01
@test em_m.min ≈ [0, -4] atol = 1e-9
@test em_m.max ≈ [10, 0] atol = 1e-9
@test em_m.auc_pos ≈ [em_m.auc[1], 0] atol = 1e-9
@test em_m.auc_neg ≈ [0, em_m.auc[2]] atol = 1e-9
@test em_m.epoch == [1, 1]
# the peak outside the window; polarity
em_m = avg_measures(em; ch = em_ch, t = (0, 0.5), peak = :pos)
@test em_m.edge == [true, true]
@test em_m.t_peak[1] ≈ 0.5 atol = 1 / sr(em)
@test avg_measures(em; ch = em_ch[1], t = (0.5, 3), peak = :neg).peak ≈ [0] atol = 1e-9
# baseline subtracted from the average only: SE requires bl
em2 = average_epochs(em_ep; bl = (-1, 0))
em_m = avg_measures(em2; ch = em_ch, t = (0, 3))
@test all(isnan, em_m.se)
@test em_m.peak ≈ [10, -4]
em_m2 = avg_measures(em2; ch = em_ch, t = (0, 3), bl = (-1, 0))
@test em_m2.se ≈ abs.(em_m2.mean) .* std(em_g) ./ 2
@test em_m2.mean ≈ em_m.mean
# no baseline
@test avg_measures(average_epochs(em_ep); ch = em_ch, t = (0, 3)).se[1] ≈
      std([mean(em_ep.data[1, vsearch(0, em_t):vsearch(3, em_t), ep]) for ep = 1:4]) / 2
# an average without single epochs
em_m = avg_measures(keep_epoch(em; ep = 1); t = (0, 3))
@test size(em_m, 1) == nchannels(em)
@test all(isnan, em_m.se)
@test em_m.peak[1] ≈ 10
# a trial deleted after averaging: the average is still that of 4 epochs
em_m = avg_measures(delete_epoch(em; ep = 5); ch = em_ch, t = (0, 3))
@test em_m.n == [4, 4] && all(isnan, em_m.se)
# bad channels
em.header.recording[:bad_channel][1] = true
@test avg_measures(em; t = (0, 3), exclude_bad_channels = true).channel == labels(em)[2:end]
# averaged NIRS response
em_m = avg_measures(nirs_avg; t = (0, 5), bl = (-2, 0))
@test em_m.type == nirs_avg.header.recording[:channel_type]
@test all(isfinite, em_m.se[2:end])
@test_throws ArgumentError avg_measures(em; t = (0, 9))
@test_throws ArgumentError avg_measures(em; t = (0, 0.0001))
@test_throws ArgumentError avg_measures(em; t = (0, 3), peak = :max)
@test_throws ArgumentError avg_measures(em; t = 9)
@test_throws ArgumentError avg_measures(em; t = (0, 3), ep = 6)
@test_throws ArgumentError avg_measures(em; t = (0, 3), ep = Int64[])
# a signal with positive and negative values: the sum of the areas is the total area
em_m = avg_measures(em; t = (-1, 4))
@test em_m.auc ≈ em_m.auc_pos .+ em_m.auc_neg
@test all(em_m.auc_pos .>= 0) && all(em_m.auc_neg .<= 0)
# default window: the whole epoch
@test isequal(
    avg_measures(em), avg_measures(em; t = (em.epoch_time[1], em.epoch_time[end])),
)

@info "Test: avg_measures(): single epochs, time point, other objects"
# single epochs of an average: known scale of the response in each epoch
em_m = avg_measures(em; ch = em_ch, ep = 2:5, t = (0, 3))
@test em_m.epoch == repeat(2:5; inner = 2)
@test em_m.channel == repeat(em_ch, 4)
@test em_m.max[1:2:end] ≈ 10 .* em_g
@test em_m.min[2:2:end] ≈ -4 .* em_g
@test em_m.n == ones(8) && all(isnan, em_m.se)
em_a = avg_measures(em; ch = em_ch, t = (0, 3))
@test em_a.mean ≈ vec(mean(reshape(em_m.mean, 2, :); dims = 2))
@test em_a.se ≈ vec(std(reshape(em_m.mean, 2, :); dims = 2)) ./ 2
# the average and all epochs
em_m = avg_measures(em; ch = em_ch, ep = :all, t = (0, 3))
@test em_m.n == [4; 4; ones(8)]
@test isequal(em_m[1:2, :], em_a)
# time point
em_m = avg_measures(em; ch = em_ch, t = 1)
@test em_m.mean ≈ [10, 0] atol = 1e-9
@test em_m.min == em_m.max == em_m.peak == em_m.mean
@test em_m.se[1] ≈ 10 * std(em_g) / 2
@test em_m.t_peak ≈ [1, 1] && all(isnan, em_m.auc)
# epochs that are not averaged: one row per epoch, without the rejected ones
em_i = vsearch(0, em_t):vsearch(3, em_t)
em_m = avg_measures(em_ep; t = (0, 3))
@test em_m.mean ≈ vec(mean(em_ep.data[:, em_i, :]; dims = 2))
@test em_m.max == vec(maximum(em_ep.data[:, em_i, :]; dims = 2))
@test em_m.min == vec(minimum(em_ep.data[:, em_i, :]; dims = 2))
em_ep.epochs.reject[3] = true
em_ep.epochs.condition .= ["a", "b", "a", "b"]
em_m = avg_measures(em_ep; ch = em_ch[1], t = (0, 3))
@test em_m.epoch == [1, 2, 4] && em_m.condition == ["a", "b", "b"]
@test avg_measures(em_ep; ch = em_ch[1], ep = 3, t = (0, 3)).epoch == [3]
em_ep.epochs.reject .= true
@test_throws "rejected" avg_measures(em_ep; t = (0, 3))
# baseline of single epochs
@test avg_measures(em_ep; ch = em_ch[1], ep = 1, t = (0, 3), bl = (-1, 0)).max ≈ [5]
@test size(avg_measures(nirs_ep; t = (0, 5)), 1) == nchannels(nirs_ep) * nepochs(nirs_ep)
# continuous objects: time of the recording
em_m = avg_measures(eeg; t = 20)
@test em_m.mean == eeg.data[:, vsearch(20, eeg.time_pts), 1]
@test size(avg_measures(eeg; t = (20, 30)), 1) == nchannels(eeg)
# MEP: peak-to-peak amplitude and latencies of each pulse
mep = import_duomag(joinpath(testfiles_path, "mep", "mep-duomag.ascii"))
em_i = vsearch(0.015, mep.epoch_time):vsearch(0.05, mep.epoch_time)
em_m = avg_measures(mep; t = (0.015, 0.05))
@test em_m.epoch == 1:19 && all(==("65%"), em_m.condition)
@test em_m.max == vec(maximum(mep.data[1, em_i, :]; dims = 1))
@test em_m.min == vec(minimum(mep.data[1, em_i, :]; dims = 1))
@test em_m.ptp == em_m.max .- em_m.min
em_k = [vsearch.(em_m.t_max, Ref(mep.epoch_time)) vsearch.(em_m.t_min, Ref(mep.epoch_time))]
@test [mep.data[1, em_k[e, 1], e] for e = 1:19] == em_m.max
@test [mep.data[1, em_k[e, 2], e] for e = 1:19] == em_m.min
# their average
mep_avg = average_epochs(mep)
em_m = avg_measures(mep_avg; t = (0.015, 0.05))
@test em_m.n == [19] && isfinite(em_m.se[1])
@test em_m.ptp[1] ≈ -(-(extrema(mean(mep.data[1, em_i, :]; dims = 2))...))
@test size(avg_peaks(mep_avg)) == (1, 2)
@test_throws ArgumentError avg_peaks(mep)
# avg_peaks() in a time window
@test em.epoch_time[avg_peaks(em; t = (0, 3))[1, 1]] ≈ 1
@test em.epoch_time[avg_peaks(em; t = (1.5, 3))[1, 1]] ≈ 1.5 atol = 1 / sr(em)
@test avg_peaks(em; t = (em.epoch_time[1], em.epoch_time[end])) == avg_peaks(em)
@test_throws ArgumentError avg_peaks(em; t = (0, 9))

@info "Test: avg_measures(): local peaks, fractional latencies"
@test NA._local_peak([0, 1, 3, 1, 0, 2, 0, 0], 1:8, 1) == 3
@test NA._local_peak([0, 1, 3, 1, 0, 2, 0, 0], 4:8, 1) == 6
# larger than the adjacent samples, not than the mean of 3 samples before it
@test isnothing(NA._local_peak([0, 1, 3, 1, 0, 1.2, 0, 0], 4:8, 3))
# two equal samples at the top; a slope, a flat signal
@test NA._local_peak([0, 1, 2, 2, 1, 0], 1:6, 2) == 3
@test isnothing(NA._local_peak(1:8, 1:8, 1)) && isnothing(NA._local_peak(ones(8), 1:8, 1))
@test NA._frac_peak_time([0, 2, 4, 1], 0:3, 3, 0.25, -1) == 0.5
@test NA._frac_peak_time([0, 2, 4, 1], 0:3, 3, 0.5, 1) ≈ 2 + 2 / 3
@test isnan(NA._frac_peak_time([3, 2, 4, 1], 0:3, 3, 0.4, -1))
@test isnan(NA._frac_peak_time([-3, -1, -2], 0:2, 2, 0.5, -1))
@test NA._frac_area_time([1, 1, 1], 0:2, 0.25) == 0.5
@test NA._frac_area_time([0, 1], 0:1, 0.25) == 0.5
@test NA._frac_area_time([1, 0], 0:1, 0.75) == 0.5
@test isnan(NA._frac_area_time([0, 0], 0:1, 0.5))
em.header.recording[:bad_channel][1] = false
em_dt = 1 / sr(em)
# triangles: peaks at 1 s and 2 s, 0 at ±1 s
em_m = avg_measures(em; ch = em_ch, t = (0, 3))
@test em_m.t_onset ≈ [0.5, 1.5] && em_m.t_offset ≈ [1.5, 2.5]
@test em_m.t_area ≈ [1, 2]
@test em_m.auc_abs ≈ [em_m.auc[1], -em_m.auc[2]]
em_m = avg_measures(em; ch = em_ch, t = (0, 3), frac_peak = 0.2, frac_area = 0.125)
@test em_m.t_onset ≈ [0.2, 1.2] && em_m.t_offset ≈ [1.8, 2.8]
@test em_m.t_area ≈ [0.5, 1.5] atol = 1e-4
# polarity: no peak and no area of the other sign
em_m = avg_measures(em; ch = em_ch, t = (0, 3), peak = :pos)
@test em_m.t_onset[1] ≈ 0.5 && isnan(em_m.t_onset[2]) && isnan(em_m.t_offset[2])
@test em_m.t_area[1] ≈ 1 && isequal(em_m.t_area[2], NaN)
em_m = avg_measures(em; ch = em_ch, t = (0, 3), peak = :neg)
@test em_m.t_onset[2] ≈ 1.5 && em_m.t_area[2] ≈ 2
# onset before the window
em_m = avg_measures(em; ch = em_ch[1], t = (0.8, 3))
@test isnan(em_m.t_onset[1]) && em_m.t_offset[1] ≈ 1.5
# local peak: the edge of a larger deflection is not a peak
em3 = deepcopy(em)
em3.data[1, :, 1] .+= 3 .* max.(0, 1 .- abs.(em_t .- 2.5) ./ 0.2)
em_m = avg_measures(em3; ch = em_ch[1], t = (1.2, 3))
@test em_m.t_peak[1] ≈ 1.2 atol = em_dt
@test em_m.edge[1]
em_m = avg_measures(em3; ch = em_ch[1], t = (1.2, 3), neighbors = 5)
@test em_m.t_peak[1] ≈ 2.5 && em_m.peak[1] ≈ 3 && !em_m.edge[1]
@test em_m.t_onset[1] ≈ 2.4 && em_m.t_offset[1] ≈ 2.6
@test em_m.max[1] > 7
# a local peak at the first sample of the window
em_m = avg_measures(em3; ch = em_ch[1], t = (1, 3), neighbors = 5)
@test em_m.t_peak[1] ≈ 1 && !em_m.edge[1] && isnan(em_m.t_onset[1])
# no local peak; negative peak, single epochs
em_m = avg_measures(em; ch = em_ch, t = (1.2, 1.8), neighbors = 5)
@test all(isnan, em_m.peak) && all(isnan, em_m.t_peak) && all(isnan, em_m.t_onset)
@test !any(em_m.edge) && all(isfinite, em_m.max)
em_m = avg_measures(em; ch = em_ch[2], ep = 2:5, t = (0, 3), peak = :neg, neighbors = 5)
@test em_m.peak ≈ -4 .* em_g && em_m.t_onset ≈ fill(1.5, 4)
# baseline
em_m = avg_measures(em_ep; ch = em_ch[1], ep = 1, t = (0, 3), bl = (-1, 0), neighbors = 3)
@test em_m.peak ≈ [5] && em_m.t_onset ≈ [0.5]
# time point
em_m = avg_measures(em; ch = em_ch, t = 1)
@test all(isnan, em_m.t_onset) && all(isnan, em_m.t_area) && all(isnan, em_m.auc_abs)
@test_throws ArgumentError avg_measures(em; t = 1, neighbors = 3)
@test_throws ArgumentError avg_measures(em; t = (0, 3), neighbors = -1)
@test_throws ArgumentError avg_measures(em; t = (0, 3), frac_peak = 1)
@test_throws ArgumentError avg_measures(em; t = (0, 3), frac_area = 0)

@info "Test: avg_quality()"
let e = import_set(joinpath(testfiles_path, "eeg", "eeg-test-erplab.set")),
    erp = NA._matread(joinpath(testfiles_path, "eeg", "avg-test-erplab.erp"))["ERP"]

    # the values calculated by ERPLAB (epochs without artifacts)
    e.epochs.reject[e.epochs.flag .& 0xff .> 0] .= true
    dq = erp["dataquality"]
    v(k) = dq["data"][findfirst(==(k), vec(dq["type"]))]
    ch_i = Int64.(indexin(labels(e), String.(vec(erp["chanlocs"]["labels"]))))
    bins = strip.(String.(vec(erp["bindescr"])))
    for c in epoch_conditions(e)
        b = findfirst(==(c), bins)
        q = avg_quality(e; condition = c, t = (0.1, 0.2))
        @test q.channel == labels(e) && all(==(c), q.condition)
        # (windows of 100 ms from -100 ms)
        @test q.sme ≈ v("aSME")[ch_i, 3, b]
        @test q.noise ≈ v("Baseline Measure - SD")[ch_i, 1, b]
        @test q.n[1] == count(NA._in_condition(e.epochs, c) .& .!e.epochs.reject)
    end

    # averaged object: the same values as in avg_measures()
    kw = (t = (0.1, 0.25), peak = :neg)
    c = "Faces, Correct"
    a = average_epochs(e; condition = c)
    m = avg_measures(a; kw...)
    ms = [:mean, :auc, :peak, :t_peak]
    q = avg_quality(a; measures = ms, rng = Xoshiro(1), kw...)
    @test size(q, 1) == 12 && q.measure[1:4] == ms &&
          q.unit[1:4] == ["μV", "μV·s", "μV", "s"]
    @test all(==(c), q.condition) && all(==(52), q.n)
    @test q.sme[q.measure .== :mean] ≈ m.se
    for k in ms
        @test q.value[q.measure .== k] ≈ m[!, k]
    end
    @test q == avg_quality(e; condition = c, measures = ms, rng = Xoshiro(1), kw...)
    # baseline: subtracted from each epoch, the noise is measured in the same window
    a = average_epochs(e; condition = c, bl = (-0.1, 0))
    q = avg_quality(a; ch = "PO8", bl = (-0.1, 0), t = (0.1, 0.25))
    m = avg_measures(a; ch = "PO8", bl = (-0.1, 0), t = (0.1, 0.25))
    @test q.value ≈ m.mean && q.sme ≈ m.se
    w = vsearch(-0.1, a.epoch_time):vsearch(0, a.epoch_time)
    @test q.noise[1] ≈ std(a.data[get_channel(a; ch = "PO8")[1], w, 1])
    # bootstrap of a measure that is the mean amplitude (one sample: its maximum)
    q = avg_quality(e; condition = c, t = 0.15, measures = [:mean, :max], nboot = 5000,
        rng = Xoshiro(1))
    @test q.sme[2:2:end] ≈ q.sme[1:2:end] .* sqrt(51 / 52) rtol = 0.05
    # measure not found in some of the averages
    q = avg_quality(e; condition = c, ch = "Oz", t = (0.1, 0.25), measures = :t_onset,
        peak = :neg)
    @test 0 < q.found[1] < 1 && q.sme[1] > 0
    # one epoch: no error; no baseline: no noise
    x = keep_epoch(e; ep = [1, 2, 5])
    x.epochs.bins .= ""
    x.epochs.condition = ["a", "b", "b"]
    q = avg_quality(x; ch = "Oz", measures = [:mean, :peak])
    @test q.condition == ["a", "a", "b", "b"] && isnan.(q.sme) == [true, true, false, false]
    x.epoch_time .+= 1
    @test all(isnan, avg_quality(x; ch = "Oz").noise)

    @test_throws ArgumentError avg_quality(e; measures = :edge)
    @test_throws ArgumentError avg_quality(e; measures = Symbol[])
    @test_throws ArgumentError avg_quality(e; condition = "x")
    @test_throws ArgumentError avg_quality(e; bl = (-1, 0))
    @test_throws ArgumentError avg_quality(e; nboot = 1)
    @test_throws "At least 2 epochs" avg_quality(keep_epoch(e; ep = 1))
    @test_throws "no single epochs" avg_quality(keep_epoch(a; ep = 1))
end

# standard error of the measures known from simulated averages: a component in smooth noise
let o = keep_channel(epoch(eeg; ep_len = 2); ch = ["Fp1", "Fp2"]), rng = Xoshiro(3), n = 40
    keep_epoch!(o; ep = 1:n)
    t = o.epoch_time
    ker = exp.(-(-30:30) .^ 2 ./ 200)
    trial() =
        10 .* exp.(-(t .- 1) .^ 2 ./ 0.02) .+
        2 .* DSP.conv(randn(rng, length(t) + 60), ker)[61:(end - 60)]
    ms = [:peak, :t_peak, :t_area]
    kw = (t = (0.5, 1.5), peak = :pos)
    sim, est = [], []
    for i = 1:100
        for ep = 1:n, c = 1:2
            o.data[c, :, ep] = trial()
        end
        a = average_epochs(o)
        push!(sim, avg_measures(a; kw...))
        i <= 10 && push!(est, avg_quality(a; measures = ms, nboot = 500, rng = rng, kw...))
    end
    for k in ms
        x = reduce(vcat, [d[!, k] for d in sim])
        y = reduce(vcat, [d.sme[d.measure .== k] for d in est])
        @test mean(y) ≈ std(x) rtol = 0.25
    end
end

@info "Test: env_up()"
x = rand(-10:0.1:10, 1000)
t = linspace(0, 10, 1000)
@test length(env_up(x, t)) == 1000

@info "Test: env_lo()"
x = rand(-10:0.1:10, 1000)
t = linspace(0, 10, 1000)
@test length(env_lo(x, t)) == 1000

@info "Test: henv_up()"
x = rand(-10:0.1:10, 1000)
@test length(henv_up(x)) == 1000

@info "Test: henv_lo()"
x = rand(-10:0.1:10, 1000)
@test length(henv_lo(x)) == 1000

@info "Test: axc2frq()"
x = [1, -2, 3, -4, 5]
y = [-1, 2, -3, 4, -5]
xc = NA._xcor(x, y; l = 4, demean = false)
l = collect(-4:4)
f = axc2frq(xc[1, :, 1], l)
@test length(f) == 1

@info "Test: hjorth()"
h_act, h_mob, h_comp = NA._hjorth(v1)
@test h_act == 2.5
@test h_mob == 0.17320508075688773
@test h_comp == 5.270462766947299
h_act, h_mob, h_comp = NA._hjorth(a1)
@test h_act == zeros(2, 2)
h_act, h_mob, h_comp = hjorth(e10; ch = "all")
@test size(h_act) == (24, 10)
@test size(h_mob) == (24, 10)
@test size(h_comp) == (24, 10)

@info "Test: peak_frq()"
pf = peak_frq(e10; ch = "all", flim = (8, 13))
@test size(pf) == (24, 10)

@info "Test: peak_amp()"
pa = peak_amp(e10; ch = "all", flim = (8, 13))
@test size(pa) == (24, 10)

@info "Test: peak_pow()"
pp = peak_pow(e10; ch = "all", flim = (8, 13))
@test size(pp) == (24, 10)

@info "Test: phs()"
ph, f = phs(e10; ch = "all")
@test size(ph) == (24, 1281, 10)
@test length(f) == 1281

@info "Test: asy_idx()"
@test asy_idx(e10, ch1 = "Fp1", ch2 = "Fp1", flim = (0, 10), method = :welch) ==
      (asi = 0.0, nasi = 0.0)
@test asy_idx(e10, ch1 = "Fp1", ch2 = "Fp1", flim = (0, 10), method = :fft) ==
      (asi = 0.0, nasi = 0.0)
@test asy_idx(e10, ch1 = "Fp1", ch2 = "Fp1", flim = (0, 10), method = :mt) ==
      (asi = 0.0, nasi = 0.0)
@test asy_idx(e10, ch1 = "Fp1", ch2 = "Fp1", flim = (0, 10), method = :stft) ==
      (asi = 0.0, nasi = 0.0)
@test asy_idx(e10, ch1 = "Fp1", ch2 = "Fp1", flim = (0, 10), method = :mw) ==
      (asi = 0.0, nasi = 0.0)
@test asy_idx(e10, ch1 = "Fp1", ch2 = "Fp1", flim = (0, 10), method = :gh) ==
      (asi = 0.0, nasi = 0.0)

@info "Test: sym_idx()"
@test NA._sym_idx(v) == 5.0
@test sym_idx(e10, ch = "Fp1") ≈
      [
    1.0046985121 0.865889212828 1.05457463884 1.00784313725 1.03821656051 0.843052555796 0.876832844575 1.03659506762 1.0562248996 1.03013481364
]

@info "Test: lat_idx()"
@test lat_idx(e10, frq = (1, 3.5)) isa Float64
# right hemisphere with more power: positive index
e_tmp = deepcopy(e10)
e_tmp.data[get_channel(e_tmp; ch = channel_pick(e_tmp; pick = :r)), :, :] .*= 2
@test lat_idx(e_tmp, frq = (1, 3.5)) > 0

@info "Test: vartest()"
f, p = NA.vartest(e10; ch = "all")
@test size(f) == (24, 24, 10)
@test size(p) == (24, 24, 10)
f, p = NA.vartest(e10, e10; ch1 = "all", ch2 = "all")
@test size(f) == (24, 24, 10)
@test size(p) == (24, 24, 10)

@info "Test: seg_mean()"
@test seg_mean(ones(5, 5, 5)) == ones(5)
@test seg_mean(ones(5, 5, 5), ones(5, 5, 5)) == (seg1 = ones(5), seg2 = ones(5))

@info "Test: spec_flim()"
p = ones(10, 100, 5)
f = collect(1:100)
p2, f2 = spec_flim(p, f; flim = (5, 10))
@test size(p2) == (10, 6, 5)
@test length(f2) == 6
p = ones(100, 200, 10, 5)
f = collect(1:100)
p2, f2 = spec_flim(p, f; flim = (5, 10))
@test size(p2) == (6, 200, 10, 5)
@test length(f2) == 6

@info "Test: spec_tlim()"
p = ones(100, 200, 10, 5)
t = collect(1:200)
p2, t2 = spec_tlim(p, t; seg = (5, 10))
@test size(p2) == (100, 6, 10, 5)
@test length(t2) == 6

@info "Test: seg_extract()"
x = ones(100, 100)
@test seg_extract(x, (10, 10, 20, 20)) == ones(11, 11)
@test seg_extract(x, (10, 10, 20, 20), v = true) == ones(11 * 11)
@test seg_extract(x, (10, 10, 20, 20), c = true) == ones(496)
x = ones(10, 10)
x[4:6, 4:6] .+= 1
@test length(seg_extract(x, threshold = 1, threshold_type = :eq)[1]) == 91
@test length(seg_extract(x, threshold = 1, threshold_type = :neq)[1]) == 9
@test length(seg_extract(x, threshold = 1.1, threshold_type = :leq)[1]) == 91
@test length(seg_extract(x, threshold = 1.1, threshold_type = :geq)[1]) == 9
@test length(seg_extract(x, threshold = 1.1, threshold_type = :g)[1]) == 9
@test length(seg_extract(x, threshold = 1.1, threshold_type = :l)[1]) == 91
@test x[seg_extract(x, threshold = 1, threshold_type = :neq)[1]] == ones(9) .* 2

@info "Test: std()"
s = std(e10)
@test size(s) == (24, 2560)

@info "Test: topo_var()"
erp = average_epochs(e10)
s = topo_var(erp; ch = "eeg")
@test length(s) == 2560

@info "Test: avg_gfp()"
erp = average_epochs(e10)
s = avg_gfp(erp; ch = "all")
@test length(s) == 2560
s = avg_gfp(erp; ch = "all", norm = true)
@test size(s) == (19, 2560)

@info "Test: diss()"
erp = average_epochs(e10)
gd, sc = diss(erp, erp; ch1 = "all", ch2 = "all")
@test gd == zeros(2560)
@test sc == ones(2560)

@info "Test: sumsim()"
@test NA._sumsim(v1, v2, theta = 1) ≈ 0.00122085489442
@test NA._sumsim(a1, a2, theta = 1) ≈
      [0.176921206317 0.176921206317; 0.176921206317 0.176921206317]
@test sumsim(e10, e10, ch1 = "Fp1", ch2 = "Fp2", ep1 = 1, ep2 = 1, theta = 0.0001) ≈
      [0.59932154;;]

@info "Test: hfd()"
@test NA._hfd([1.0, 2.0, 3.5, 2.0, 5.0, 11.0, 2.0, 11.0]) ≈ 0.86044864760
@test size(hfd(e10, ch = "all")) == (24, 10)

@info "Test: dirinrg()"
@test NA._dirinrg([1.0, 2.0, 3.5, 2.0, 5.0, 11.0, 2.0, 11.0]) == 212.5
@test size(dirinrg(e10, ch = "all")) == (24, 10)

@info "Test: transform()"
c, a, p, ph = NA.ftransform(rand(100))
@test length(c) == 51
@test length(a) == 51
@test length(p) == 51
@test length(ph) == 51
c, a, p, ph = NA.ftransform(rand(100); nf = true)
@test length(c) == 100
@test length(a) == 100
@test length(p) == 100
@test length(ph) == 100
c, a, p, ph = NA.htransform(rand(100))
@test length(c) == 100
@test length(a) == 100
@test length(p) == 100
@test length(ph) == 100
c, a, p, ph = NA._transform(rand(10, 100, 10); h = false, nf = false)
@test size(c) == (10, 51, 10)
@test size(a) == (10, 51, 10)
@test size(p) == (10, 51, 10)
@test size(ph) == (10, 51, 10)
c, a, p, ph = NA._transform(rand(10, 100, 10); h = false, nf = true)
@test size(c) == (10, 100, 10)
@test size(a) == (10, 100, 10)
@test size(p) == (10, 100, 10)
@test size(ph) == (10, 100, 10)
c, a, p, ph = NA._transform(rand(10, 100, 10); h = true)
@test size(c) == (10, 100, 10)
@test size(a) == (10, 100, 10)
@test size(p) == (10, 100, 10)
@test size(ph) == (10, 100, 10)
c, a, p, ph = NA.transform(e10; ch = "all")
@test size(c) == (24, 1281, 10)
@test size(a) == (24, 1281, 10)
@test size(p) == (24, 1281, 10)
@test size(ph) == (24, 1281, 10)
c, a, p, ph = NA.transform(e10; ch = "all", nf = true)
@test size(c) == (24, 2560, 10)
@test size(a) == (24, 2560, 10)
@test size(p) == (24, 2560, 10)
@test size(ph) == (24, 2560, 10)
c, a, p, ph = NA.transform(e10; ch = "all", h = true)
@test size(c) == (24, 2560, 10)
@test size(a) == (24, 2560, 10)
@test size(p) == (24, 2560, 10)
@test size(ph) == (24, 2560, 10)

@info "Test: zipratio()"
e10_tmp = deepcopy(e10)
z1 = zipratio(e10_tmp)
e10_tmp.data = rand(size(e10.data, 1), size(e10.data, 2), size(e10.data, 3))
z2 = zipratio(e10_tmp)
e10_tmp.data = zeros(size(e10.data))
z3 = zipratio(e10_tmp)
@test z1 > z3
@test z2 > z3
@test 0 < z3 < z2 < 1
# no external program is needed
@test withenv(() -> zipratio(e10_tmp), "PATH" => "") == z3

@info "Test: hhtspectrogram()"
imf = emd(e10; ch = "Fp1", ep = 1)[1:(end - 1), :]
hht_data = hhtspectrogram(imf, e10.epoch_time; fs = sr(e10))
@test size(hht_data.p) == (257, 2560)
@test length(hht_data.f) == 257
@test length(hht_data.t) == 2560

@info "Test: hmspectrum()"
hms_data = hmspectrum(e10; ch = "Fp1")
@test size(hms_data.p) == (257, 10)
@test length(hms_data.f) == 257

@info "Test: ghexp()"
g = ghexp(e10; ch = "Fp1", tau_range = 1:10)
@test size(g) == (1, 1, 2, 10)
g = ghexp(e10; ch = "Fp1", tau_range = 1:10, q_range = 0.1:0.1:1.0)
@test size(g) == (1, 10, 2, 10)

@info "Test: wpli()"
pv, sd, phd, s1p, s2p = wpli(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = 1, ep2 = 1)
@test size(pv) == (1, 1)
@test size(sd) == (1, 2560, 1)
@test size(phd) == (1, 2560, 1)
@test size(s1p) == (1, 2560, 1)
@test size(s2p) == (1, 2560, 1)
pv2 = wpli(e10, e10; ch1 = ["Fp1", "F3"], ch2 = ["Fp2", "F4"], across_epochs = true).pv
@test size(pv2) == (2, 1) && all(0 .<= pv2 .<= 1)
# single object across epochs: the same values as for the pairs of two objects
pw = wpli(e10; ch = ["Fp1", "Fp2", "F3", "F4"], across_epochs = true, debiased = true).pv
@test size(pw) == (4, 4, 1) && pw ≈ permutedims(pw, (2, 1, 3))
@test pw[1, 2, 1] ≈ wpli(e10, e10; ch1 = "Fp1", ch2 = "Fp2", across_epochs = true,
    debiased = true).pv[
    1,
    1,
]
@test_throws ArgumentError wpli(keep_epoch(e10; ep = 1); ch = ["Fp1", "Fp2"],
    across_epochs = true)
@test_throws ArgumentError wpli(
    e10,
    e10;
    ch1 = "Fp1",
    ch2 = "Fp2",
    ep1 = 1,
    ep2 = 1,
    across_epochs = true,
)
pv, sd, phd, s1p, s2p =
    wpli(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = 1, ep2 = 1, debiased = true)
@test size(pv) == (1, 1)
@test size(sd) == (1, 2560, 1)
@test size(phd) == (1, 2560, 1)
@test size(s1p) == (1, 2560, 1)
@test size(s2p) == (1, 2560, 1)

@info "Test: dpli()"
pv, sd, phd, s1p, s2p = dpli(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = 1, ep2 = 1)
@test size(pv) == (1, 1)
@test size(sd) == (1, 2560, 1)
@test size(phd) == (1, 2560, 1)
@test size(s1p) == (1, 2560, 1)
@test size(s2p) == (1, 2560, 1)

@info "Test: iplv()"
pv, sd, phd, s1p, s2p = iplv(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = 1, ep2 = 1)
@test size(pv) == (1, 1)
@test size(sd) == (1, 2560, 1)
@test size(phd) == (1, 2560, 1)
@test size(s1p) == (1, 2560, 1)
@test size(s2p) == (1, 2560, 1)

@info "Test: aecor()"
aec = aecor(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = 1, ep2 = 1).aec
@test size(aec) == (1, 1)

@info "Test: escor()"
esc = escor(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = 1, ep2 = 1).esc
@test size(esc) == (1, 1)

@info "Test: aac(), ppc()"
# synthetic signals: Fp1: 6 Hz and 24 Hz phase-locked (1:4); Fp2: 6 Hz and 24.7 Hz (not
# locked); F3: 6 Hz and 30 Hz with the same amplitude modulation; F4: with independent
# amplitude modulations
o_cfc = deepcopy(e10)
t_cfc = o_cfc.epoch_time
rng_cfc = NA.Random.Xoshiro(1)
for ep = 1:nepochs(o_cfc)
    local m1 = 1 .+ 0.8 .* sin.(2π * 0.3 .* t_cfc .+ 2π * rand(rng_cfc))
    local m2 = 1 .+ 0.8 .* sin.(2π * 0.37 .* t_cfc .+ 2π * rand(rng_cfc))
    o_cfc.data[1, :, ep] = sin.(2π * 6 .* t_cfc) .+ 0.5 .* sin.(2π * 24 .* t_cfc .+ 0.5)
    o_cfc.data[2, :, ep] = sin.(2π * 6 .* t_cfc) .+ 0.5 .* sin.(2π * 24.7 .* t_cfc)
    o_cfc.data[3, :, ep] = m1 .* sin.(2π * 6 .* t_cfc) .+ m1 .* sin.(2π * 30 .* t_cfc)
    o_cfc.data[4, :, ep] = m1 .* sin.(2π * 6 .* t_cfc) .+ m2 .* sin.(2π * 30 .* t_cfc)
end
ch_cfc = labels(o_cfc)[1:4]
p = ppc(o_cfc; ch = ch_cfc, flo = (4, 8), fhi = (20, 28))
@test size(p.ppcv) == (4, 4, 10)
@test size(p.ppca) == (4, 4, 10)
@test p.nm == (1, 4)
@test all(p.ppcv[1, 1, :] .> 0.95)
@test all(p.ppcv[2, 2, :] .< 0.1)
# 4·φlo - φhi of sin(6 Hz) and sin(24 Hz + 0.5): π/2 - 0.5
@test all(abs.(p.ppca[1, 1, :] .- (π / 2 - 0.5)) .< 0.1)
@test all(0 .<= p.ppcv .<= 1)
p2 = ppc(
    o_cfc,
    o_cfc;
    ch1 = ch_cfc[1:2],
    ch2 = ch_cfc[1:2],
    ep1 = 1:2,
    ep2 = 1:2,
    flo = (4, 8),
    fhi = (20, 28),
)
@test size(p2.ppcv) == (2, 2)
@test p2.ppcv ≈ [p.ppcv[1, 1, 1:2]'; p.ppcv[2, 2, 1:2]']
@test ppc(o_cfc; ch = ch_cfc[1], flo = (4, 8), fhi = (20, 28), nm = (1, 3)).ppcv[1, 1, 1] <
      0.1
# pairwise phase consistency across epochs: mean of cos(θj - θk) over pairs of epochs
pp = ppc(
    o_cfc;
    ch = ch_cfc,
    flo = (4, 8),
    fhi = (20, 28),
    across_epochs = true,
    debiased = true,
)
@test size(pp.ppcv) == (4, 4, 1)
@test size(pp.ppca) == (4, 4, 1)
th_cfc = p.ppca[1, 2, :]
@test pp.ppcv[1, 2, 1] ≈
      mean(cos(th_cfc[j] - th_cfc[k]) for j = 1:10 for k = 1:10 if j != k)
@test pp.ppcv[1, 1, 1] > 0.99
@test abs(pp.ppca[1, 1, 1] - (π / 2 - 0.5)) < 0.1
@test all(-1 / 9 - 1e-10 .<= pp.ppcv .<= 1 + 1e-10)
pp2 = ppc(
    o_cfc,
    o_cfc;
    ch1 = ch_cfc[1:2],
    ch2 = ch_cfc[1:2],
    flo = (4, 8),
    fhi = (20, 28),
    across_epochs = true,
    debiased = true,
)
@test size(pp2.ppcv) == (2, 1)
@test pp2.ppcv[:, 1] ≈ [pp.ppcv[1, 1, 1], pp.ppcv[2, 2, 1]]
# the phase of the 24 Hz rhythm random in each epoch: no consistency across epochs
o_rph = deepcopy(o_cfc)
for ep = 1:nepochs(o_rph)
    o_rph.data[1, :, ep] =
        sin.(2π * 6 .* t_cfc) .+ 0.5 .* sin.(2π * 24 .* t_cfc .+ 2π * rand(rng_cfc))
end
@test all(ppc(o_rph; ch = ch_cfc[1], flo = (4, 8), fhi = (20, 28)).ppcv .> 0.95)
@test abs(
    ppc(
        o_rph;
        ch = ch_cfc[1],
        flo = (4, 8),
        fhi = (20, 28),
        across_epochs = true,
        debiased = true,
    ).ppcv[
        1,
        1,
        1,
    ],
) < 0.4
@test_throws ArgumentError ppc(
    o_cfc,
    o_cfc;
    ch1 = ch_cfc[1],
    ch2 = ch_cfc[1],
    ep1 = 1,
    ep2 = 1,
    flo = (4, 8),
    fhi = (20, 28),
    across_epochs = true,
    debiased = true,
)
@test_throws ArgumentError ppc(
    o_cfc;
    ch = ch_cfc,
    flo = (4, 8),
    fhi = (20, 28),
    debiased = true,
)
# across epochs, not debiased: length of the mean vector of the epoch phases
pb = ppc(o_cfc; ch = ch_cfc, flo = (4, 8), fhi = (20, 28), across_epochs = true)
@test size(pb.ppcv) == (4, 4, 1)
@test pb.ppcv[1, 2, 1] ≈ abs(mean(cis.(th_cfc)))
@test pb.ppca ≈ pp.ppca
a = aac(o_cfc; ch = ch_cfc, flo = (4, 8), fhi = (25, 35)).aacv
@test size(a) == (4, 4, 10)
@test all(a[3, 3, :] .> 0.95)
@test all(a[4, 4, :] .< 0.9)
@test all(-1 .<= a .<= 1)
a2 = aac(o_cfc, o_cfc; ch1 = ch_cfc[3], ch2 = ch_cfc[3], flo = (4, 8), fhi = (25, 35)).aacv
@test size(a2) == (1, 10)
@test a2[1, :] ≈ a[3, 3, :]
@test all(
    aac(
        o_cfc,
        o_cfc;
        ch1 = ch_cfc[3],
        ch2 = ch_cfc[3],
        flo = (4, 8),
        fhi = (25, 35),
        method = :spearman,
    ).aacv .> 0.95,
)
@test_throws ArgumentError aac(o_cfc; ch = ch_cfc, flo = (4, 8), fhi = (6, 35))
@test_throws ArgumentError aac(o_cfc; ch = ch_cfc, flo = (8, 4), fhi = (25, 35))
@test_throws ArgumentError aac(o_cfc; ch = ch_cfc, flo = (4, 8), fhi = (25, 200))
@test_throws ArgumentError aac(
    o_cfc;
    ch = ch_cfc,
    flo = (4, 8),
    fhi = (25, 35),
    method = :kendall,
)
@test_throws ArgumentError ppc(
    o_cfc;
    ch = ch_cfc,
    flo = (4, 8),
    fhi = (20, 28),
    nm = (0, 4),
)
@test NA._ppc(2π * 6 .* t_cfc, 2π * 24 .* t_cfc; nm = (1, 4))[1] ≈ 1

@info "Test: pac()"
# C3: the amplitude of 40 Hz modulated by the phase of 6 Hz (largest at the peaks of the
# cosine: Hilbert phase 0); C4: not modulated; the frequency of the 6 Hz rhythm drifts
# (5-7 Hz), its phase differs between epochs
for ep = 1:nepochs(o_cfc)
    local f_lo = 6 .+ sin.(2π * (0.1 + 0.2 * rand(rng_cfc)) .* t_cfc .+ 2π * rand(rng_cfc))
    local lo = cos.(2π .* cumsum(f_lo) ./ sr(o_cfc) .+ 2π * rand(rng_cfc))
    o_cfc.data[5, :, ep] =
        lo .+ (1 .+ 0.8 .* lo) .* 0.3 .* sin.(2π * 40 .* t_cfc) .+
        0.1 .* randn(rng_cfc, length(t_cfc))
    o_cfc.data[6, :, ep] =
        lo .+ 0.3 .* sin.(2π * 40 .* t_cfc) .+ 0.1 .* randn(rng_cfc, length(t_cfc))
end
ch_pac = labels(o_cfc)[5:6]
p = pac(o_cfc; ch = ch_pac, flo = (4, 8), fhi = (30, 50))
@test size(p.pacv) == (2, 2, 10)
@test size(p.paca) == (2, 2, 10)
@test size(p.pacd) == (2, 2, 18, 10)
@test length(p.bins) == 18
@test p.bins[1] ≈ -π + π / 18
@test all(p.pacv[1, 1, :] .> 0.03)
@test all(p.pacv[2, 2, :] .< 0.005)
@test all(abs.(p.paca[1, 1, :]) .< 0.1)
@test all(sum(p.pacd; dims = 3) .≈ 1)
# the amplitude distribution peaks at phase 0
@test all(abs.(p.bins[argmax(p.pacd[1, 1, :, ep])]) < 0.4 for ep = 1:10)
pm = pac(o_cfc; ch = ch_pac, flo = (4, 8), fhi = (30, 50), method = :mvl, nbins = 12)
@test all(pm.pacv[1, 1, :] .> 0.3)
@test all(pm.pacv[2, 2, :] .< 0.05)
@test all(0 .<= pm.pacv .<= 1)
@test size(pm.pacd) == (2, 2, 12, 10)
@test pm.paca ≈ p.paca
p2 = pac(o_cfc, o_cfc; ch1 = ch_pac[1], ch2 = ch_pac[1], flo = (4, 8), fhi = (30, 50))
@test size(p2.pacv) == (1, 10)
@test size(p2.pacd) == (1, 18, 10)
@test p2.pacv[1, :] ≈ p.pacv[1, 1, :]
# surrogates: the amplitude of the next epoch (another phase)
ps = pac(
    o_cfc,
    o_cfc;
    ch1 = ch_pac[1],
    ch2 = ch_pac[1],
    ep2 = circshift(1:10, 1),
    flo = (4, 8),
    fhi = (30, 50),
)
@test mean(ps.pacv) < mean(p2.pacv) / 3
@test_throws ArgumentError pac(
    o_cfc;
    ch = ch_pac,
    flo = (4, 8),
    fhi = (30, 50),
    method = :plv,
)
@test_throws ArgumentError pac(o_cfc; ch = ch_pac, flo = (4, 8), fhi = (30, 50), nbins = 1)
@test_throws ArgumentError pac(o_cfc; ch = ch_pac, flo = (4, 8), fhi = (6, 50))
# uniform amplitude → MI 0, MVL 0
ph_u = range(-π, π; length = 1801)[1:(end - 1)]
@test NA._pac(ph_u, ones(1800); method = :mi)[1] ≈ 0 atol = 1e-10
@test NA._pac(ph_u, ones(1800); method = :mvl)[1] ≈ 0 atol = 1e-10
# amplitude only in one phase bin → MI 1, MVL ≈ 1
a_1 = [0 <= x < π / 9 ? 1.0 : 0.0 for x in ph_u]
@test NA._pac(ph_u, a_1; method = :mi)[1] ≈ 1
@test NA._pac(ph_u, a_1; method = :mvl)[1] > 0.99

@info "Test: cosim()"
cs = cosim(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = 1, ep2 = 1).cs
@test size(cs) == (1, 1)

@info "Test: psa()"
ps = psa(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = 1, ep2 = 1).ps
@test size(ps) == (1, 1)

@info "Test: corr()"
cr = corr(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = 1, ep2 = 1).cor
@test size(cr) == (1, 1)
# ep: :all, ranges and vectors
@test corr(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = :all, ep2 = :all) ==
      corr(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = 1:10, ep2 = collect(1:10))
@test size(corr(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = 1:2:10, ep2 = 1:2:10).cor) ==
      (1, 5)
@test_throws ArgumentError corr(e10, e10; ch1 = "Fp1", ch2 = "Fp2", ep1 = :first)

@info "Test: psi()"
pv = psi(e10, e10; ch1 = ["Fp1", "Fp2"], ch2 = ["Fp2", "Fp1"], ep1 = 1, ep2 = 1).psi
@test size(pv) == (2, 1) && pv[1] != 0 && pv[1] ≈ -pv[2]

@info "Test: fooof()"
# reference values from fooof 1.1.0 (Python) on the same noise-free spectra:
#   fixed: ap = [1.00846, 1.50140], peaks = [10.0016 0.78872 2.91857; 22.0024 0.38969 3.80960], R² = 0.99986
#   knee:  ap = [1.0, 25.0, 2.0], no peaks
f = collect(1:0.5:40)
p =
    10 .^ (
        1 .- 1.5 .* log10.(f) .+ 0.8 .* exp.(-(f .- 10) .^ 2 ./ (2 * 1.5^2)) .+
        0.4 .* exp.(-(f .- 22) .^ 2 ./ (2 * 2.0^2))
    )
r = NA._fooof(f, p)
@test isapprox(r.ap, [1.00846, 0.0, 1.50140]; atol = 1e-3)
@test size(r.pe) == (2, 3)
@test isapprox(r.pe, [10.0016 0.78872 2.91857; 22.0024 0.38969 3.80960]; atol = 1e-3)
@test isapprox(r.r2, 0.99986; atol = 1e-4)
@test length(r.model) == length(r.f) == length(f)
pk = 10 .^ (1 .- log10.(25 .+ f .^ 2))
r = NA._fooof(f, pk; aperiodic_mode = :knee)
@test isapprox(r.ap, [1.0, 25.0, 2.0]; rtol = 1e-3)
@test size(r.pe) == (0, 3)
r = NA._fooof(f, p; flim = (2, 30), max_n_peaks = 1)
@test r.f[1] == 2.0
@test r.f[end] == 30.0
@test size(r.pe, 1) == 1
@test_throws ArgumentError NA._fooof(f, DSP.pow2db.(p))
@test_throws ArgumentError NA._fooof(vcat(0.0, f), vcat(1.0, p); flim = (0, 40))
@test_throws ArgumentError NA._fooof(f, p; aperiodic_mode = :foo)
r = NA._fooof(rand(10, 1000, 10); fs = 100)
@test size(r.ap) == (10, 3, 10)
@test size(r.pe) == (10, 10)
@test size(r.r2) == (10, 10)
@test r.f[1] == 1.0
@test r.f[end] == 50.0
r = NA._fooof(rand(10, 1000, 10); fs = 100, method = :stft)
@test size(r.ap) == (10, 3, 10)
@test r.f[1] == 1.0
# non-integer resolution: psd() rounds frequencies to 3 decimals
r = NA._fooof(rand(2, 2500, 2); fs = 250, wlen = 256)
@test size(r.ap) == (2, 3, 2)
# flat channel: NaN result instead of an error
s = rand(3, 1000, 2)
s[2, :, :] .= 0
r = NA._fooof(s; fs = 100)
@test all(isnan, r.ap[2, :, :])
@test !any(isnan, r.ap[1, :, :])
r = fooof(e10; ch = "Fp1")
@test size(r.ap) == (1, 3, 10)
@test size(r.model) == (1, length(r.f), 10)

@info "Test: regressions"
# GFP: population standard deviation; columns with GFP = 0 are left unchanged
m_tmp = [1.0 2.0 5.0; 3.0 2.0 1.0]
@test NA._avg_gfp(m_tmp) ≈ [1.0, 0.0, 2.0]
@test avg_gfp_norm(m_tmp)[:, 2] == m_tmp[:, 2]
# ftt_analyze: intervals within trials only
t_tmp =
    (taps = [3, 1], tap_t = [[0.0, 100.0, 300.0], [50.0]], tap_d = [[1.0, 1.0, 1.0], [1.0]],
        taps_int = [0, 0], tap_t_int = [Float64[], Float64[]],
        tap_d_int = [Float64[], Float64[]])
r_tmp = ftt_analyze(t_tmp)
@test r_tmp.t_mean == 150.0 && r_tmp.t_rmssd == 100.0 && isnan(r_tmp.t_sdsd)
# cosim within one object (used an undefined variable)
@test size(cosim(e10; ch = ["Fp1", "Fp2"]).cs) == (2, 2, 10)
# dPLI within one object: directed matrix
d_tmp = dpli(e10; ch = ["Fp1", "Fp2", "F3"]).pv
@test d_tmp[1, 2, 1] ≈ 1 - d_tmp[2, 1, 1] && d_tmp[1, 1, 1] == 0.5
# dPLI: s1 leads s2 by a quarter cycle
x1 = sin.(2π * 8 .* (0:511) ./ 256)
x2 = sin.(2π * 8 .* (0:511) ./ 256 .- π / 2)
@test NA._dpli(x1, x2).pv > 0.9
# pacor() with :reg (always threw)
@test size(pacor(e10; ch = "Fp1", l = 0.05, method = :reg).pac, 2) ==
      2 * round(Int, 0.05 * sr(e10)) + 1
# regression PACF solved by QR: same as StatsBase (Cholesky) when well-conditioned
x_pac = randn(NA.Random.MersenneTwister(1), 1000)
@test NA._pacf_reg(x_pac, 10) ≈
      NA.pacf(x_pac, collect(1:10); method = :regression)
# phase differences are wrapped to (-π, π]
x1 = sin.(2π * 5 .* (0:255) ./ 256)
x2 = sin.(2π * 5 .* (0:255) ./ 256 .+ 3.0)
@test all(abs.(NA._phdiff(x1, x2; h = true)) .<= π)
# DISS: identical maps (up to scaling and offset) → 0, inverted maps → 2
m_tmp = rand(10, 20)
d_tmp = NA._diss(m_tmp, 3 .* m_tmp .+ 1)
@test all(d_tmp.gd .< 1e-10) && all(d_tmp.sc .≈ 1)
d_tmp = NA._diss(m_tmp, -m_tmp)
@test all(d_tmp.gd .≈ 2) && all(d_tmp.sc .≈ -1)
# SEF of a sine is its frequency, independent of the frequency resolution
x = sin.(2π * 10 .* (0:2559) ./ 256)
@test abs(NA._sef(x; fs = 256, wlen = 512) - 10) <= 1
# xcor: a signal with itself is 1 at lag 0 (:sum and :cov)
x = rand(200)
@test NA._xcor(x, x; l = 5)[1, 6, 1] ≈ 1
@test NA._xcor(x, x; l = 5, method = :cov)[1, 6, 1] ≈ 1
# aecor()/escor() within one object (used an undefined variable); ESC is not symmetric
@test size(aecor(e10; ch = ["Fp1", "Fp2"]).aec) == (2, 2, 10)
aec_o = aecor(e10; ch = ["Fp1", "Fp2", "F3"], orthogonalize = true).aec
@test size(aec_o) == (3, 3, 10)
@test all(aec_o[i, i, ep] == 0 for i = 1:3, ep = 1:10)
@test aec_o ≈ permutedims(aec_o, (2, 1, 3))
@test aecor(e10, e10; ch1 = ["Fp1", "Fp2"], ch2 = ["Fp2", "F3"], orthogonalize = true).aec ≈
      [aec_o[1, 2, :]'; aec_o[2, 3, :]']
@test all(-1 .<= aec_o .<= 1)
@test size(escor(e10; ch = ["Fp1", "Fp2"]).esc) == (2, 2, 10)
# Granger causality: x drives y (lag 1)
rng_tmp = NA.Random.MersenneTwister(1)
x_gc = zeros(2, 2000, 1)
for t = 2:2000
    x_gc[1, t, 1] = 0.5 * x_gc[1, t - 1, 1] + randn(rng_tmp)
    x_gc[2, t, 1] = 0.3 * x_gc[2, t - 1, 1] + 0.6 * x_gc[1, t - 1, 1] + randn(rng_tmp)
end
g_tmp = NA._granger(x_gc; order = 1)
@test g_tmp.gc[1, 2] > 0.1 && g_tmp.gc[2, 1] < 0.01 && g_tmp.p[1, 2] < 0.001
# spectral GC: 2 channels, conditional = pairwise; frequency average = time-domain GC
gs_p = NA._granger_spectral(x_gc; fs = 100, order = 1, nfrq = 128)
gs_c = NA._granger_spectral(
    x_gc;
    fs = 100,
    order = 1,
    nfrq = 128,
    conditional = true,
)
@test maximum(abs.(gs_p.gc .- gs_c.gc)) < 1e-6
gm = sum((gs_p.gc[1, 2, 1:(end - 1)] .+ gs_p.gc[1, 2, 2:end]) ./ 2) / (length(gs_p.frq) - 1)
@test gm ≈ g_tmp.gc[1, 2] rtol = 0.05
# NEURO methods
@test size(granger(e10; ch = ["Fp1", "Fp2"], order = 2).gc) == (2, 2)
@test size(granger_spectral(e10; ch = ["Fp1", "Fp2"], order = 2, nfrq = 16).gc) ==
      (2, 2, 16)
# chain 1 → 2 → 3 (no direct 1 → 3)
x_ch = zeros(3, 4000, 1)
for t = 2:4000
    x_ch[1, t, 1] = 0.5 * x_ch[1, t - 1, 1] + randn(rng_tmp)
    x_ch[2, t, 1] = 0.3 * x_ch[2, t - 1, 1] + 0.6 * x_ch[1, t - 1, 1] + randn(rng_tmp)
    x_ch[3, t, 1] = 0.3 * x_ch[3, t - 1, 1] + 0.6 * x_ch[2, t - 1, 1] + randn(rng_tmp)
end
# conditional GC: reduced models from the full model, so the estimate does not depend on
# the model order (a refitted VAR(1) reduced model overestimates 2 → 3 by ~35%)
gc1 = NA._granger(x_ch; order = 1, conditional = true)
gc5 = NA._granger(x_ch; order = 5, conditional = true)
@test gc1.gc[2, 3] ≈ gc5.gc[2, 3] rtol = 0.02
@test gc1.gc[1, 3] < 0.005 && gc1.gc[1, 2] > 0.3 && gc1.gc[2, 3] > 0.3
@test gc1.order == [0 1 1; 1 0 1; 1 1 0]
# time-domain GC = frequency average of spectral GC (pairwise and conditional)
for c in (false, true)
    gt = NA._granger(x_ch; conditional = c)
    gs = NA._granger_spectral(x_ch; fs = 100, conditional = c)
    gm_ch = [
        sum((gs.gc[i, j, 1:(end - 1)] .+ gs.gc[i, j, 2:end]) ./ 2) / (length(gs.frq) - 1)
        for i = 1:3, j = 1:3
    ]
    @test gm_ch ≈ gt.gc atol = 1e-10
    @test gs.order == gt.order
end
# pairwise: one BIC order per channel pair (1 → 3 acts at lag 2)
gp_ch = NA._granger(x_ch)
@test gp_ch.order[1, 3] == gp_ch.order[3, 1] && gp_ch.order[1, 3] >= 2
@test gp_ch.gc[1, 3] > 0.1
# permutation test
@test all(isnan, gp_ch.p_perm)
gperm =
    NA._granger(x_ch[:, 1:2000, :]; order = 1, nperm = 99, conditional = true)
@test gperm.p_perm[1, 2] == 0.01 && gperm.p_perm[2, 3] == 0.01
@test gperm.p_perm[1, 3] > 0.05
@test all(0 .< gperm.p_perm .<= 1) && all(gperm.p_perm_adj .>= gperm.p_perm .- 1e-12)
# reproducible (seed), independent of the number of threads
@test NA._granger(
    x_ch[:, 1:2000, :];
    order = 1,
    nperm = 99,
    conditional = true,
).p_perm ==
      gperm.p_perm
gsp = NA._granger_spectral(
    x_ch[:, 1:2000, :];
    fs = 100,
    order = 1,
    nfrq = 32,
    nperm = 49,
)
@test size(gsp.p_perm) == size(gsp.p_perm_max) == (3, 3, 32)
@test all(gsp.p_perm_max .>= gsp.p_perm)
@test minimum(gsp.p_perm_max[1, 2, :]) == 0.02
f_gc =
    seed -> NA._granger_spectral(
        x_ch[:, 1:500, :]; fs = 100, order = 1, nfrq = 16, nperm = 19,
        rng = NA.Random.Xoshiro(seed)).p_perm
@test isequal(f_gc(1), f_gc(1))
@test !isequal(f_gc(1), f_gc(2))
@test_throws ArgumentError NA._granger(x_ch[:, 1:10, :]; order = 5, nperm = 9)
@test granger(e10; ch = ["Fp1", "Fp2"], order = 2).labels == ["Fp1", "Fp2"]
# psd_slope(): slope per Hz (0.5 Hz resolution)
x = randn(NA.Random.MersenneTwister(2), 5120)
r_tmp = NA._psd_slope(x; fs = 256, wlen = 512)
@test r_tmp.ls ≈ (r_tmp.lf[end] - r_tmp.lf[1]) / (r_tmp.f[end] - r_tmp.f[1])
# cph(): antisymmetric cross-phase matrix
c_tmp = cph(e10; ch = ["Fp1", "Fp2"])
@test c_tmp.ph[1, 2, :, 1] ≈ -c_tmp.ph[2, 1, :, 1]
# avg_measures(): selected channels (not the first ones); positive + negative area = total
e_erp = average_epochs(e10)
a_all = avg_measures(e_erp; ch = "Fp2")
@test a_all.auc ≈ a_all.auc_pos .+ a_all.auc_neg
@test a_all.auc != avg_measures(e_erp; ch = "Fp1").auc
# negentropy of a Gaussian signal ≈ 0 (bits vs bits); the object is not modified
x = randn(NA.Random.MersenneTwister(3), 20000)
@test abs(NA._negentropy(x; norm = false)) < 0.05
# negentropy does not depend on the signal scale (differential entropy over the whole KDE support)
xu = rand(NA.Random.MersenneTwister(4), 10000)
@test NA._negentropy(xu; norm = false) > 0
@test NA._negentropy(xu; norm = false) ≈
      NA._negentropy(1e-3 .* xu; norm = false) rtol = 1e-4
@test NA._negentropy(xu) ≈ NA._negentropy(xu; norm = false) rtol =
    1e-4
e_tmp = deepcopy(e10)
negentropy(e_tmp; ch = "Fp1", demean = false)
@test e_tmp.data == e10.data
# msci95() bootstrap: SE ≈ analytical SE; few resamples do not fail
x = randn(NA.Random.MersenneTwister(4), 400)
r_n = NA._msci95(x)
r_b = NA._msci95(x; method = :boot, n = 20)
@test r_b.se ≈ r_n.se rtol = 0.2
@test NA._msci95(rand(5); method = :boot, n = 1).ll isa Float64
# ftransform(): one-sided amplitude in the last bin of an odd-length FFT (not Nyquist)
x = 3 .* cos.(2π * 50 .* (0:100) ./ 101)
@test maximum(ftransform(x).a) ≈ 3
# amplitude A, power A² / 2; the powers sum to the mean square (Parseval), one- and two-sided
x = 2 .* cos.(2π * 10 .* (0:999) ./ 100) .+ 0.5
X = ftransform(x)
@test X.a[101] ≈ 2 && X.a[1] ≈ 0.5
@test X.p[101] ≈ 2^2 / 2 && X.p[1] ≈ 0.5^2
@test sum(X.p) ≈ sum(abs2, x) / length(x)
@test sum(ftransform(x; nf = true).p) ≈ sum(abs2, x) / length(x)
y = rand(NA.Random.MersenneTwister(5), 101)   # odd length: no Nyquist bin
@test sum(ftransform(y).p) ≈ sum(abs2, y) / length(y)
# spectrograms: Gaussian-Hilbert power of a stationary sine = squared amplitude, flat in time
x = 2 .* cos.(2π * 10 .* (0:1023) ./ 128)
g_tmp = ghtspectrogram(x; fs = 128, db = false)
fi = argmin(abs.(g_tmp.f .- 10))
@test g_tmp.p[fi, 300] ≈ 4 rtol = 0.05
@test g_tmp.p[fi, 100] ≈ g_tmp.p[fi, 500] rtol = 0.05
# STFT time axis: centers of the segments (not 0 … end)
s_tmp = NA._spectrogram(x; fs = 128, wlen = 128, woverlap = 64, db = false)
@test s_tmp.t[1] ≈ 0.5 rtol = 0.02
@test length(s_tmp.t) == size(s_tmp.p, 2)
# Hilbert spectrum of IMFs (the matrix method does not decompose again)
h_tmp = hhtspectrogram(reshape(x, 1, :), collect(0:1023) ./ 128; fs = 128, db = false)
@test argmax(vec(sum(h_tmp.p; dims = 2))) == argmin(abs.(h_tmp.f .- 10))
# envelope CI: 95% CI of the mean across channels at each point; median CI: lower ≤ upper
a_tmp = randn(NA.Random.MersenneTwister(5), 40, 3, 2)
em, el, eu = NA._env_ci(a_tmp, 1, false)
@test em[2, 1] ≈ NA.Statistics.mean(a_tmp[:, 2, 1])
@test eu[2, 1] - em[2, 1] ≈ 1.96 * NA.Statistics.std(a_tmp[:, 2, 1]) / sqrt(40)
em, el, eu = NA._env_ci(a_tmp, 3, true)
@test size(em) == (3, 1) && all(el .<= em .<= eu)
# lat_idx() / channel_pick() for an ERP object
@test lat_idx(average_epochs(e10); frq = (8, 12)) isa Float64
# band_power() 3-D method default demean
@test size(NA._band_power(rand(2, 512, 1); fs = 256, flim = (1, 10))) == (2, 1)
# PSI: x leads y → PSI(x, y) > 0; a signal shorter than 1 s uses its own frequency bins
x = randn(NA.Random.MersenneTwister(1), 256 * 20)
y = circshift(x, 5) .+ 0.5 .* randn(NA.Random.MersenneTwister(2), length(x))
p = NA._psi(x, y; fs = 256, flim = (1, 40))
@test p[1] > 0 && p[2] ≈ -p[1]
@test NA._psi(x[1:200], y[1:200]; fs = 256, flim = (2, 40))[1] > 0
@test_throws ArgumentError NA._psi(x[1:8], y[1:8]; fs = 256, flim = (1, 2))
# least-squares FIR filters: values from SciPy 1.17 (scipy.signal.firls)
h = NA._firls(101, [0, 9, 11, 128.0], [1, 1, 0, 0.0], ones(4); fs = 256)
@test length(h) == 101 && h ≈ reverse(h)
@test sum(h) ≈ 0.9627675365974948
@test h[51] ≈ 0.078125
@test h[1] ≈ -0.0014178653128872954
# weights changing within the bands, odd and even number of taps: the same as weighted
# least squares on a dense grid of frequencies
let f = [0, 20, 30, 128.0], d = [1, 1, 0, 0], w = [1, 2, 3, 5], N = 20_000
    x = ((1:N) .- 0.5) ./ N
    k = [clamp(searchsortedlast(f, 128 * v), 1, 3) for v in x]
    r = (128 .* x .- f[k]) ./ (f[k .+ 1] .- f[k])
    dx = d[k] .+ r .* (d[k .+ 1] .- d[k])
    wx = sqrt.(w[k] .+ r .* (w[k .+ 1] .- w[k]))
    for taps in (20, 21)
        # amplitude response of a symmetric filter
        c = [cospi((i - (taps + 1) / 2) * v) for v in x, i = 1:cld(taps, 2)]
        c[:, 1:(taps ÷ 2)] .*= 2
        h = NA._firls(taps, f, d, w; fs = 256)
        @test length(h) == taps && h == reverse(h)
        @test h[1:cld(taps, 2)] ≈ (wx .* c) \ (wx .* dx) rtol = 1e-5
    end
end
@test_throws ArgumentError NA._firls(0, [0, 9, 11, 128], [1, 1, 0, 0], ones(4); fs = 256)
@test_throws ArgumentError NA._firls(21, [0, 9, 11, 100], [1, 1, 0, 0], ones(4); fs = 256)
@test_throws ArgumentError NA._firls(21, [0, 9, 11, 128], [1, 1, 0], ones(4); fs = 256)

##
## values: SciPy 1.17 references, closed-form results on synthetic signals
##

fs = 256
tv = (0:1023) ./ fs
xa =
    sin.(2π * 10 .* tv) .+ 0.5 .* sin.(2π * 23 .* tv .+ 0.3) .+ 0.2 .* cos.(2π * 47 .* tv) .+
    0.1 .* sin.(2π * 3.7 .* tv) .^ 3
ya =
    0.8 .* sin.(2π * 10 .* tv .- 0.7) .+ 0.3 .* sin.(2π * 31 .* tv) .+
    0.1 .* cos.(2π * 47 .* tv .+ 1) .+ 0.05 .* cos.(2π * 71 .* tv) .* sin.(2π * 0.9 .* tv)
s2 = 2 .* sin.(2π * 10 .* tv)

@info "Test: psd() / spectrogram() / coherence() / htransform() vs SciPy"
# scipy.signal.welch(x - mean, window = hann(256, sym = True), nperseg = 256, noverlap = 230, detrend = False)
p = NA._psd(xa; fs = fs, method = :welch, wlen = 256, woverlap = 230)
@test length(p.p) == 129
@test p.p[[11, 24, 48]] ≈ [0.3323734482782393, 0.08300780760898713, 0.013281255151670541] rtol =
    1e-10
# scipy.signal.periodogram(x - mean, window = hann(1024, sym = True), detrend = False)
p = NA._psd(xa; fs = fs, method = :fft)
@test p.f[[41, 93]] == [10.0, 23.0]
@test p.p[[41, 93]] ≈ [1.3321094937218387, 0.33300812959494636] rtol = 1e-10
# scipy.signal.spectrogram(..., mode = "psd"): 30 segments, centers 0.5, 0.6015625, … s
sp = NA._spectrogram(
    xa;
    fs = fs,
    method = :stft,
    wlen = 256,
    woverlap = 230,
    db = false,
)
@test size(sp.p) == (129, 30)
@test sp.t[1:2] == [0.5, 0.6015625]
@test sp.p[11, 1] ≈ 0.3388363680892147 rtol = 1e-6
@test sp.p[24, 6] ≈ 0.08300121883523325 rtol = 1e-6
# scipy.signal.coherence(x, y, window = hann(256, sym = True), nperseg = 256, noverlap = 192, nfft = 256)
c = NA._coherence(
    xa,
    ya;
    fs = fs,
    method = :stft,
    wlen = 256,
    wstep = 64,
    demean = true,
)
@test c.f[[11, 32, 48, 61]] == [10.0, 31.0, 47.0, 60.0]
@test c.msc[[11, 32, 48, 61]] ≈
      [0.9998861347266094, 0.9611892034248443, 0.9999999991801273, 0.2826798537576459] rtol =
    1e-9
@test c.imcoh ≈ imag.(c.coh)
# a single segment (:fft): |coherence| = 1 at every frequency
@test all(NA._coherence(xa, ya; fs = fs, method = :fft).msc .≈ 1)
# |scipy.signal.hilbert(x)|
@test htransform(xa).a[[501, 101]] ≈ [0.3079868348251104, 1.249903120202579] rtol = 1e-10
@test NA._hanalytic(xa) ≈ NA.DSP.hilbert(xa)
@test NA._hanalytic(reshape(xa, 1, :, 1))[1, :, 1] ≈
      NA.DSP.hilbert(xa)
@test hanalytic(e10; ch = "Fp1")[1, :, 2] ≈ NA.DSP.hilbert(e10.data[1, :, 2])

@info "Test: spectral estimates of a sine (closed form)"
# Parseval: the PSD integrates to the variance (Welch, periodogram, multitaper with equal
# weights); Thomson's adaptive weights (multitaper default) do not preserve the total power
# exactly (the weights depend on the frequency), so the tolerance is wider
for m in (:welch, :fft, :mt)
    local rt = m === :mt ? 1e-2 : 1e-3
    local p = NA._psd(s2; fs = fs, method = m)
    @test sum(p.p) * (p.f[2] - p.f[1]) ≈ 2.0 rtol = rt
    @test p.f[argmax(p.p)] == 10.0
    @test NA._total_power(s2; fs = fs, method = m) ≈ 2.0 rtol = rt
end
# signals and arrays
@test psd(s2; fs = fs, method = :mt) == NA._psd(s2; fs = fs, method = :mt)
let a = psd(reshape([s2; 2 .* s2], 1, :, 2); fs = fs, wlen = 128, db = true)
    @test size(a.p) == (1, length(a.f), 2)
    @test a.p[1, :, 1] == psd(s2; fs = fs, wlen = 128, db = true).p
end
@test_throws ArgumentError psd(s2; fs = fs, method = :xyz)
p_eq = NA._psd(s2; fs = fs, method = :mt, adaptive = false)
@test sum(p_eq.p) * (p_eq.f[2] - p_eq.f[1]) ≈ 2.0 rtol = 1e-3
@test NA._total_power(xa; fs = fs) ≈
      sum(abs2, xa .- sum(xa) / length(xa)) / length(xa) rtol = 1e-3
# Morlet wavelets have unit gain at their center frequency: power of A sin = (A/2)²
mw = mwspectrogram(s2; fs = fs, db = false)
@test mw.f[argmax(vec(sum(mw.p; dims = 2)))] == 10.0
@test mw.p[findfirst(==(10.0), mw.f), 512] ≈ 1.0 rtol = 1e-2
r = psd(s2; fs = fs, method = :mw)
@test r.f[argmax(r.p)] == 10.0
@test r.f[1] == 1.0
# Gaussian filter + Hilbert: envelope² of A sin = A²
g = ghtspectrogram(s2; fs = fs, db = false)
@test g.p[findfirst(==(10.0), g.f), 512] ≈ 4.0 rtol = 1e-6
r = psd(s2; fs = fs, method = :gh)
@test r.f[argmax(r.p)] == 10.0
cw = cwtspectrogram(s2; fs = fs)
@test abs(cw.f[argmax(vec(sum(cw.m; dims = 2)))] - 10) < 1
@test size(cw.m) == (length(cw.f), 1024) && issorted(cw.f)
@test length(cw.coi) == length(cw.f)
@test issorted(cw.coi[2:end]; rev = true)
cw2 = cwtspectrogram(hcat(s2, s2)'; fs = fs)
@test cw2.coi == cw.coi && size(cw2.m) == (length(cw.f), 1024, 2)
@test NA._pow2db_finite([0.0, 1.0, 10.0]) == [0.0, 0.0, 10.0]
@test NA._pow2db_finite([0.0, 0.0]) == [-Inf, -Inf]

@info "Test: amp() / band_mpower() / peak_*() / phs() / h_mob / sef values"
a = NA._amp(s2)
@test a.peak_amp ≈ 2.0 && a.p2p_amp ≈ 4.0 && a.semi_p2p_amp ≈ 2.0
@test a.rms_amp ≈ sqrt(2) && a.ms_amp ≈ 2.0 && a.te_signal ≈ 2048.0
bm = NA._band_mpower(s2; fs = fs, flim = (8, 12))
pw = NA._psd(s2; fs = fs)
@test bm.maxfrq == 10.0
@test bm.maxbp == maximum(pw.p)
@test bm.maxba == sqrt(bm.maxbp)
@test bm.mbp ≈ sum(pw.p[9:13]) / 5
@test NA._peak_frq(s2; fs = fs, flim = (5, 15)) == 10.0
@test NA._peak_frq(xa; fs = fs, flim = (15, 30)) == 23.0
@test NA._peak_pow(s2; fs = fs, flim = (5, 15)) == maximum(pw.p)
@test NA._peak_amp(s2; fs = fs, flim = (5, 15)) == sqrt(maximum(pw.p))
# phase spectrum: cos → 0, sin → -π/2 at its frequency
@test NA._phs(cos.(2π * 10 .* tv); fs = fs).ph[41] ≈ 0 atol = 1e-10
@test NA._phs(sin.(2π * 10 .* tv); fs = fs).ph[41] ≈ -π / 2
@test NA._phs(cos.(2π * 10 .* tv); fs = fs).f[41] == 10.0
# Hjorth mobility of a sine (central differences): ≈ sin(2πf / fs)
@test NA._h_mob(s2) ≈ sin(2π * 10 / fs) rtol = 0.02
# spectral edge: 40% of the power of two equal sines (10, 40 Hz) lies at or below 10 Hz; 95% below ~40 Hz
x2 = sin.(2π * 10 .* tv) .+ sin.(2π * 40 .* tv)
@test NA._sef(x2; fs = fs, x = 0.4) in (10.0, 11.0)
@test NA._sef(x2; fs = fs, x = 0.95) in (40.0, 41.0)
@test size(sef(e10; ch = "Fp1")) == (1, 10)

@info "Test: connectivity values (known phase lag)"
x1 = sin.(2π * 10 .* tv)
x2 = sin.(2π * 10 .* tv .- π / 4)
@test NA._iplv(x1, x2).ipl ≈ sin(π / 4)
@test NA._psa(x1, x2) ≈ cos(π / 4)
@test NA._plv(x1, x2).pv ≈ 1.0
@test NA._pli(x1, x2).pv ≈ 1.0
@test NA._cosim(x1, x1) ≈ 1.0
@test NA._cosim(x1, -x1) ≈ -1.0
@test NA._cosim(x1, cos.(2π * 10 .* tv)) ≈ 0 atol = 1e-10
@test_throws ArgumentError NA._cosim(x1, x1[1:10])
# amplitude envelope correlation: the same 1 Hz modulation of different carriers
mod1 = 1 .+ 0.5 .* sin.(2π * 1 .* tv)
@test NA._aecor(mod1 .* sin.(2π * 20 .* tv), mod1 .* cos.(2π * 30 .* tv)) > 0.99
# envelope-signal correlation: raw signal vs the envelope of an AM signal
@test NA._escor(mod1, mod1 .* sin.(2π * 30 .* tv)) > 0.99
@test_throws ArgumentError NA._aecor(x1, x1[1:10])
# orthogonalized AEC (Hipp et al. 2012): lagged (90°) coupling kept, zero-lag (common
# source) removed; two independent sources mixed into both signals (volume conduction):
# AEC high, orthogonalized AEC low
mod_a = 1 .+ 0.5 .* sin.(2π * 1 .* tv)
mod_b = 1 .+ 0.5 .* sin.(2π * 0.7 .* tv .+ 1)
src_a = mod_a .* sin.(2π * 20 .* tv)
src_b = mod_b .* sin.(2π * 21.3 .* tv)
@test NA._aecor(src_a, mod_a .* cos.(2π * 20 .* tv); orthogonalize = true) > 0.99
@test NA._aecor(src_a, 0.5 .* src_a; orthogonalize = true) == 0
@test NA._aecor(src_a .+ 0.6 .* src_b, src_b .+ 0.6 .* src_a) > 0.7
@test abs(NA._aecor(src_a .+ 0.6 .* src_b, src_b .+ 0.6 .* src_a; orthogonalize = true)) <
      0.3
# ITPC: identical epochs → 1
ep3 = repeat(reshape(xa, 1, :, 1), 1, 1, 5)
r = NA._itpc_spec(ep3)
@test all(r.itpcv .≈ 1)
@test r.itpcz ≈ 5 .* r.itpcv .^ 2
@test_throws ArgumentError NA._itpc_spec(repeat(ep3, 2, 1, 1))

@info "Test: xcov() / pacor() values"
xc = NA._xcov(xa, xa; l = 5)
# biased auto-covariance: lag 0 = variance (1/n), symmetric
@test xc[1, 6, 1] ≈ sum(abs2, xa .- sum(xa) / 1024) / 1024
@test xc[1, 1:5, 1] ≈ reverse(xc[1, 7:11, 1])
# a delayed copy: the cross-covariance peaks at the delay
xd = vcat(zeros(3), xa[1:(end - 3)])
xc = NA._xcov(xd, xa; l = 6)
@test argmax(xc[1, :, 1]) - 7 == 3
@test NA._xcov(xa, ya; l = 4, method = :cov)[1, 5, 1] ≈
      NA.Statistics.cov(xa, ya; corrected = false)
@test_throws ArgumentError NA._xcov(xa, ya[1:10])
# AR(1) with φ = 0.7: partial autocorrelation 0.7 at lag 1, ≈ 0 beyond
rng_ = NA.Random.MersenneTwister(11)
ar = zeros(20000)
for i = 2:20000
    ar[i] = 0.7 * ar[i - 1] + randn(rng_)
end
pc = NA._pacor(ar; l = 3)
@test pc[1, 5, 1] ≈ 0.7 atol = 0.02
@test abs(pc[1, 6, 1]) < 0.03
@test NA._pacor(ar; l = 3, method = :reg)[1, 5, 1] ≈ 0.7 atol = 0.02

@info "Test: ghexp() values"
# Brownian motion: Hurst exponent ≈ 0.5
bm_ = cumsum(randn(NA.Random.MersenneTwister(2), 20000))
h = NA._ghexp(bm_; tau_range = 1:20)
@test h[1] ≈ 0.5 atol = 0.05

@info "Test: stationarity_*() values"
s = vcat(fill(1.0, 10), fill(3.0, 10), [5.0])
@test stationarity(s; method = :mean, window = 2) == [1.0, 3.0]
@test stationarity(vcat(collect(1.0:4), collect(1.0:4) .* 2); method = :var, window = 2) ≈
      [NA.Statistics.var(1:4), NA.Statistics.var(2:2:8)]
@test_throws ArgumentError stationarity(s; method = :mean, window = 0)
@test_throws ArgumentError stationarity(s; method = :var, window = 100)
# a sine: constant phase increments of 2πf / fs
@test_throws ArgumentError stationarity(s; method = :cov)
@test_throws ArgumentError stationarity(s; method = :xyz)
@test all(stationarity(s2; method = :hilbert)[100:900] .≈ 2π * 10 / fs)

@info "Test: hrv_detect() / hrv_analyze() values"
e_ecg = deepcopy(keep_epoch(e10; ep = 1))
ecg = findfirst(==("ecg"), e_ecg.header.recording[:channel_type])
e_ecg.data[ecg, :, 1] .= 0.0
e_ecg.data[ecg, 1:256:end, 1] .= 1000.0
h = hrv_detect(e_ecg)
@test h.r_idx == collect(257:256:2305)
@test all(h.nn_seg .== 1000.0)
ha = hrv_analyze([800.0, 850.0, 900.0, 1000.0])
@test ha.menn == 887.5 && ha.mdnn == 875.0
@test ha.vnn ≈ NA.Statistics.var([800.0, 850.0, 900.0, 1000.0]) &&
      ha.sdnn ≈ NA.Statistics.std([800.0, 850.0, 900.0, 1000.0])
@test ha.rmssd ≈ sqrt((50^2 + 50^2 + 100^2) / 3)
@test ha.sdsd ≈ NA.Statistics.std([50.0, 50.0, 100.0])
@test ha.nn50 == 1
@test ha.pnn50 ≈ 1 / 4
e_tmp = keep_channel(e10; ch = "Fp1")
@test_throws ArgumentError hrv_detect(e_tmp)

@info "Test: tpt_detect() / tpt_analyze()"
tp = create_object(; data_type = "tpt")
tp.header.recording[:sampling_rate] = 50
add_channel!(
    tp;
    data = zeros(6, 1000, 1),
    label = ["x", "y", "z", "p1", "p2", "p3"],
    type = repeat(["other"], 6),
    unit = repeat([""], 6),
)
tp.time_pts, tp.epoch_time = NA._get_t(tp)
for k = 60:100:960
    tp.data[4, k:(k + 2), 1] .= 100.0
end
pi_ = tpt_detect(tp)
@test pi_ == 61:100:961
ta = tpt_analyze(tp)
@test ta.n == 10 && ta.t_mean ≈ 2000
# simulated recording: gravity, slow change of the posture, noise, pinches at varying rate
rng_tp = NA.Random.MersenneTwister(3)
fs_tp = 50
t_tp = (0:(30 * fs_tp - 1)) ./ fs_tp
# pinches 0.35-0.65 s apart (fastest pinching in real recordings: ~0.4 s)
on_tp = cumsum(0.35 .+ 0.3 .* rand(rng_tp, 200))
on_tp = on_tp[0.5 .< on_tp .< 29.5]
pk_tp = [sum(exp(-((x - o) / 0.04)^2) for o in on_tp) for x in t_tp]
drift_tp = 0.5 .* sin.(2π .* 0.05 .* t_tp)
tp.data = zeros(6, length(t_tp), 1)
tp.data[4, :, 1] = 0.3 .+ drift_tp .+ 3 .* pk_tp .+ 0.1 .* randn(rng_tp, length(t_tp))
tp.data[5, :, 1] = -0.2 .- 2 .* pk_tp .+ 0.1 .* randn(rng_tp, length(t_tp))
tp.data[6, :, 1] = 9.8 .- drift_tp .- 4 .* pk_tp .+ 0.1 .* randn(rng_tp, length(t_tp))
tp.time_pts, tp.epoch_time = NA._get_t(tp)
pi_ = tpt_detect(tp)
# every pinch is detected once, within 2 samples
@test length(pi_) == length(on_tp)
@test all(abs.(t_tp[pi_] .- on_tp) .<= 2 / fs_tp)
ta = tpt_analyze(tp)
@test ta.t_mean ≈ 1000 * NA.Statistics.mean(diff(on_tp)) rtol = 0.02
# no pinches: noise only
tp.data[4:6, :, 1] = 0.1 .* randn(rng_tp, 3, length(t_tp))
@test length(tpt_detect(tp)) <= 2
@test_throws ArgumentError tpt_detect(e10)

@info "Test: envelope CI helper"
a3 = reshape(collect(1.0:24), 2, 3, 4)
em, el, eu = NA._env_ci(a3, 1, false)
@test em[:, 1] ≈ vec(sum(a3[:, :, 1]; dims = 1)) ./ 2
@test eu .- em ≈ em .- el
@test (eu .- em)[1, 1] ≈ 1.96 * NA.Statistics.std(a3[:, 1, 1]) / sqrt(2)
em, el, eu = NA._env_ci(a3, 1, true)
@test em[1, 1] == NA.Statistics.median(a3[:, 1, 1])
@test_throws ArgumentError NA._env_ci(a3, 4, false)

@info "Test: cpsd() values"
r = NA._cpsd(xa, xa; fs = fs, method = :stft, wlen = 256, wstep = 64)
@test all(abs.(imag.(r.pxy)) .< 1e-12)
r2 = NA._cpsd(ya, xa; fs = fs, method = :stft, wlen = 256, wstep = 64)
r1 = NA._cpsd(xa, ya; fs = fs, method = :stft, wlen = 256, wstep = 64)
@test r2.pxy ≈ conj.(r1.pxy)
@test_throws ArgumentError NA._cpsd(xa, ya; fs = fs, method = :x)
# default step: the windows overlap by 90%
@test NA._cpsd(xa, ya; fs = fs, method = :stft, wlen = 256).pxy ==
      NA._cpsd(xa, ya; fs = fs, method = :stft, wlen = 256, wstep = 26).pxy
@test NA._coherence(xa, ya; fs = fs, method = :stft, wlen = 256).msc ==
      NA._coherence(xa, ya; fs = fs, method = :stft, wlen = 256, wstep = 26).msc
@test size(NA._fchunks(100; wlen = 2), 1) == 99
@test NA._cpsd(xa, ya; fs = fs, method = :stft, wlen = 256, wstep = 256).pxy isa Vector
@test_throws ArgumentError NA._cpsd(
    xa,
    ya;
    fs = fs,
    method = :stft,
    wlen = 256,
    wstep = 257,
)
@test_throws ArgumentError NA._coherence(
    xa,
    ya;
    fs = fs,
    method = :stft,
    wlen = 256,
    wstep = 0,
)
# the sign of the phase is the same for all methods: positive if s2 lags s1
let t = (0:2559) ./ 256, N = NA
    s1, s2 = sin.(2π * 10 .* t), sin.(2π * 10 .* t .- π / 4)
    for method in (:mt, :stft, :fft)
        r = N._cpsd(s1, s2; fs = 256, method = method)
        @test isapprox(angle(r.pxy[argmin(abs.(r.f .- 10))]), π / 4; atol = 0.02)
        r = N._coherence(s1, s2; fs = 256, method = method)
        @test isapprox(r.imcoh[argmin(abs.(r.f .- 10))], sin(π / 4); atol = 0.02)
    end
    @test isapprox(N._ispc(s1, s2).ispca, π / 4; atol = 0.02)
end

@info "Test: FOOOF internals"
fq = collect(1.0:0.5:40.0)
@test NA._log10nan(100.0) == 2.0
@test isnan(NA._log10nan(0.0))
@test NA._fooof_fres(fq) == 0.5
@test NA._fooof_ap(fq, [1.0, 2.0]) ≈ 1 .- 2 .* log10.(fq)
@test NA._fooof_ap(fq, [1.0, 5.0, 2.0]) ≈ 1 .- log10.(5 .+ fq .^ 2)
@test NA._fooof_gauss(fq, [10.0, 1.0, 2.0])[findfirst(==(10.0), fq)] == 1.0
# analytic Jacobians = finite differences
for (fun, jac, p0) in ((NA._fooof_ap, NA._fooof_ap_jac, [1.0, 2.0]),
    (NA._fooof_ap, NA._fooof_ap_jac, [1.0, 5.0, 2.0]),
    (
        NA._fooof_gauss,
        NA._fooof_gauss_jac,
        [10.0, 1.0, 2.0, 25.0, 0.5, 3.0],
    ))
    J = jac(fq, p0)
    for k in eachindex(p0)
        local d = zeros(length(p0))
        d[k] = 1e-6
        @test J[:, k] ≈ (fun(fq, p0 .+ d) .- fun(fq, p0 .- d)) ./ 2e-6 rtol = 1e-5 atol =
            1e-8
    end
end
# noise-free aperiodic spectrum: exact recovery of offset and exponent
pap = 10 .^ NA._fooof_ap(fq, [2.0, 1.5])
@test NA._fooof_ap_fit(
    fq,
    log10.(pap),
    NA._fooof_ap_guess(fq, log10.(pap), log10.(pap), false),
) ≈ [2.0, 1.5] atol = 1e-6
@test NA._fooof_robust_ap_fit(fq, log10.(pap), false) ≈ [2.0, 1.5] atol = 1e-6
@test NA._fooof_lm(
    NA._fooof_ap,
    NA._fooof_ap_jac,
    fq,
    log10.(pap),
    [0.0, 0.0],
    fill(-Inf, 2),
    fill(Inf, 2),
) ≈ [2.0, 1.5] atol = 1e-6
# a Gaussian peak on a flat spectrum: center, height and width
pks = NA._fooof_fit_peaks(
    fq,
    NA._fooof_gauss(fq, [10.0, 0.8, 1.5]),
    (0.5, 12.0),
    5,
    0.0,
    2.0,
)
@test size(pks, 1) == 1
@test pks[1, :] ≈ [10.0, 0.8, 1.5] rtol = 1e-3
r = NA._fooof_fit(fq,
    pap .* 10 .^ NA._fooof_gauss(fq, [10.0, 0.8, 1.5]);
    peak_width_limits = (0.5, 12.0), max_n_peaks = 5, min_peak_height = 0.0,
    peak_threshold = 2.0, aperiodic_mode = :fixed)
# fixed model: ap = [offset, 0 (no knee), exponent]
@test r.ap[[1, 3]] ≈ [2.0, 1.5] atol = 0.01
@test r.ap[2] == 0.0
@test r.r2 ≈ 1 atol = 1e-4
rn = NA._fooof_nan(fq, pap)
@test all(isnan, rn.ap) && isnan(rn.r2) && size(rn.pe) == (0, 3)
@test NA._fooof_check_f(fq) === nothing
@test_throws ArgumentError NA._fooof_check_f([1.0, 2.0, 4.0, 5.0])
@test_throws ArgumentError NA._fooof_check_f([1.0, 2.0])
@test NA._fooof_check_p(pap) === nothing
@test_throws ArgumentError NA._fooof_check_p(-pap)
@test_throws ArgumentError NA._fooof_check_p([NaN])
@test NA._fooof_check_settings((0.5, 12.0), 5, 2.0, :fixed) === nothing
@test_throws ArgumentError NA._fooof_check_settings((0.5, 12.0), 5, 2.0, :x)
# 0.5 Hz < 2 × resolution (1 Hz): a warning is printed
wout = mktemp() do path, io
    redirect_stdout(io) do
        return NA._fooof_width_warn(fq, (0.5, 12.0))
    end
    flush(io)
    return read(path, String)
end
@test occursin("overfitting", wout) || !NA.verbose

@info "Test: Granger internals"
# VAR(2): channel 2 is driven by channel 1
rng_ = NA.Random.MersenneTwister(4)
xv = zeros(2, 4000, 1)
for i = 3:4000
    xv[1, i, 1] = 0.5 * xv[1, i - 1, 1] - 0.3 * xv[1, i - 2, 1] + randn(rng_)
    xv[2, i, 1] = 0.4 * xv[2, i - 1, 1] + 0.6 * xv[1, i - 1, 1] + randn(rng_)
end
Y, Z = NA._gc_design(xv, 2)
@test size(Y) == (3998, 2) && size(Z) == (3998, 4)
@test Y[1, :] == xv[:, 3, 1]
@test NA._gc_rss(Y[:, 1], Z) ≈ sum(abs2, Y[:, 1] .- Z * (Z \ Y[:, 1]))
@test NA._gc_order(xv, 6) == 2
A, Σ = NA._gc_var_fit(xv, 2)
@test A[1, 1, 1] ≈ 0.5 atol = 0.05
@test A[1, 1, 2] ≈ -0.3 atol = 0.05
@test A[2, 1, 1] ≈ 0.6 atol = 0.05
@test A[1, 2, 1] ≈ 0.0 atol = 0.05
@test Σ ≈ [1.0 0.0; 0.0 1.0] atol = 0.1
@test_throws ArgumentError NA._gc_design(xv[:, 1:2, :], 2)
# Benjamini-Hochberg adjusted p-values: monotone in the raw p-values, ≥ raw, ≤ 1, diagonal untouched
pv = [1.0 0.01 0.04; 0.03 1.0 0.5; 0.02 0.9 1.0]
adj = NA._gc_fdr(pv)
off = [CartesianIndex(i, j) for i = 1:3 for j = 1:3 if i != j]
@test all(adj[k] >= pv[k] for k in off)
@test all(adj[k] <= 1 for k in off)
@test sortperm([adj[k] for k in off]) == sortperm([pv[k] for k in off]) ||
      issorted([adj[k] for k in off][sortperm([pv[k] for k in off])])
@test adj[1, 2] ≈ 0.01 * 6 / 1
# Wilson factorization: S = H Σ Hᴴ at every frequency
N2 = 64
S = zeros(ComplexF64, 2, 2, N2)
for k = 1:N2
    ω = 2π * (k - 1) / N2
    Hk = inv([1.0 0.0; 0.0 1.0] .- [0.5 0.0; 0.6 0.4] .* exp(-im * ω))
    S[:, :, k] = Hk * Hk'
end
H, Σw = NA._gc_wilson(S)
@test all(H[:, :, k] * Σw * H[:, :, k]' ≈ S[:, :, k] for k = 1:N2)
@test Σw ≈ [1.0 0.0; 0.0 1.0] atol = 1e-6
gp = NA._gc_plus(S)
@test size(gp) == size(S)
# cepstral factorization of a univariate spectrum (AR(1)), even and odd number of points
for N2 in (64, 63)
    Sc = reshape(
        ComplexF64[1 / abs2(1 - 0.5 * cis(-2π * (k - 1) / N2)) for k = 1:N2],
        1,
        1,
        N2,
    )
    Hc, σc = NA._gc_cepstral(Sc)
    @test σc[1] ≈ 1.0
    @test all(Hc[1, 1, k] ≈ 1 / (1 - 0.5 * cis(-2π * (k - 1) / N2)) for k = 1:N2)
end
# Gram-based VAR fit equals the least-squares fit of the full design
Y, Z = NA._gc_design(xv, 2)
gr = NA._gc_gram(xv, 2; block = 1000)
@test gr.N == size(Y, 1)
@test gr.G ≈ Z' * Z && gr.C ≈ Z' * Y && gr.YY ≈ Y' * Y
@test NA._gc_rss_gram(gr, 1, 1:4) ≈ NA._gc_rss(Y[:, 1], Z)

@info "Test: exclude_bad_segments in analyses of continuous signals"
e_bs = deepcopy(eeg)
e_bs.markers = e_bs.markers[1:0, :]
add_marker!(e_bs; type = "BAD", start = 10.0, len = 5.0, value = "x")
fp1 = get_channel(e_bs; ch = "Fp1")
bad_s = NA._bad_samples(e_bs, fp1)
@test abs(count(bad_s) - 5 * sr(e_bs)) <= 2
# samples of the bad segments are removed
@test amp(e_bs; ch = "Fp1", exclude_bad_segments = true) ==
      NA._amp(e_bs.data[fp1, .!bad_s, :])
@test amp(e_bs; ch = "Fp1", exclude_bad_segments = false) ==
      NA._amp(e_bs.data[fp1, :, :])
# a bad segment of another channel is not used
add_marker!(e_bs; type = "BAD", start = 30.0, len = 5.0, value = "x", ch = "O1")
@test amp(e_bs; ch = "Fp1", exclude_bad_segments = true) ==
      NA._amp(e_bs.data[fp1, .!bad_s, :])
@test count(NA._bad_samples(e_bs, get_channel(e_bs; ch = "O1"))) > count(bad_s)
# spectra and their wrappers
p_in = psd(e_bs; ch = "Fp1")
p_ex = psd(e_bs; ch = "Fp1", exclude_bad_segments = true)
@test size(p_ex.p) == size(p_in.p) && p_ex.p != p_in.p
# epoched objects are not changed (see the reject column of the epoch metadata)
@test psd(e10; ch = "Fp1", exclude_bad_segments = true).p == psd(e10; ch = "Fp1").p

@info "Test: exclude_bad_segments (order-independent measures)"
# bad segments: 2-5 s of all channels (obj 1), 10-11 s of F3 (obj 2)
e_bs1 = keep_channel(crop(eeg; seg = (0, 20)); ch = ["Fp1", "Fp2", "F3"])
remove_dc!(e_bs1; ch = "all")
e_bs1.markers = e_bs1.markers[1:0, :]
e_bs2 = deepcopy(e_bs1)
rng_bs = NA.Random.MersenneTwister(3)
e_bs2.data .= 2 .* e_bs2.data .+ randn(rng_bs, size(e_bs2.data))
add_marker!(e_bs1; type = "BAD", start = 2, len = 3, value = "x")
add_marker!(e_bs2; type = "BAD", start = 10, len = 1, value = "x", ch = "F3")
g1 = .!NA._bad_samples(e_bs1, 1:3)
g12 = g1 .& .!NA._bad_samples(e_bs2, 1:3)
x = e_bs1.data[:, g1, 1]
x1 = e_bs1.data[:, g12, 1]
x2 = e_bs2.data[:, g12, 1]
kw = (; exclude_bad_segments = true)
kw2 = (; ch1 = "all", ch2 = "all", exclude_bad_segments = true)
@test vec(rms(e_bs1; ch = "all", kw...)) ≈ [sqrt(mean(abs2, x[i, :])) for i = 1:3]
@test rms(e_bs1; ch = "all", exclude_bad_segments = false) ≈
      NA._rms(e_bs1.data)
@test vec(rmse(e_bs1, e_bs2; kw2...)) ≈ [sqrt(mean(abs2, x2[i, :] .- x1[i, :])) for i = 1:3]
@test corr(e_bs1; ch = "all", kw...).cor[1, 2, 1] ≈ cor(x[1, :], x[2, :])
@test corr(e_bs1, e_bs2; kw2...).cor[3, 1] ≈ cor(x1[3, :], x2[3, :])
@test cosim(e_bs1; ch = "all", kw...).cs[1, 3, 1] ≈
      dot(x[1, :], x[3, :]) / (norm(x[1, :]) * norm(x[3, :]))
@test cosim(e_bs1, e_bs2; kw2...).cs[2, 1] ≈
      dot(x1[2, :], x2[2, :]) / (norm(x1[2, :]) * norm(x2[2, :]))
@test size(mutual_information(e_bs1; ch = "all", kw...).mi) == (3, 3, 1)
@test msci95(e_bs1, e_bs2; kw2...).sm[1] ≈ mean(x1[1, :]) - mean(x2[1, :])
@test sym_idx(e_bs1; ch = "all", kw...)[1] ≈ count(>=(0), x[1, :]) / count(<(0), x[1, :])
# differences are not computed across the joints of the good parts
keep = g1[1:(end - 1)] .& g1[2:end]
c_st = info(e_bs1, :stats; df = true, kw...)
@test c_st.mean[1] ≈ mean(x[1, :])
@test c_st.mean_diff[1] ≈ mean(abs.(diff(e_bs1.data[1, :, 1])[keep]))
e_st = info(e_bs1, :stats; by = :epoch, df = true, kw...)
@test e_st.sd[1] ≈ NA.Statistics.std(x)
@test e_st.mean_diff[1] ≈ mean(abs.(diff(e_bs1.data[:, :, 1]; dims = 2)[:, keep]))
# epoched objects are not changed
e_bs3 = epoch(e_bs1; ep_len = 5)
@test rms(e_bs3; ch = "all", kw...) ≈ rms(e_bs3; ch = "all", exclude_bad_segments = false)

@info "Test: exclude_bad_segments (good spans: spectral and lag-based analyses)"
e_gs = keep_channel(crop(eeg; seg = (0, 20)); ch = ["Fp1", "Fp2", "F3", "F4"])
remove_dc!(e_gs; ch = "all")
e_gs.markers = e_gs.markers[1:0, :]
fs_gs = sr(e_gs)
n_gs = epoch_len(e_gs)
# bad segment: samples 1025-1792
add_marker!(e_gs; type = "BAD", start = 4, len = 3, value = "x")
# a large artifact inside the bad segment
e_art = deepcopy(e_gs)
rng_gs = NA.Random.MersenneTwister(5)
e_art.data[:, (4fs_gs + 100):(6fs_gs), 1] .+= 5000 .* randn(rng_gs, 4, 2fs_gs - 99)
sp_gs = NA._good_spans(e_gs, 1:4, true)
@test sp_gs == [1:1024, 1793:n_gs]
@test isnothing(NA._good_spans(e_gs, 1:4, false))
@test isnothing(NA._good_spans(e10, 1:4, true))
# boundary markers (discontinuities) split the spans
e_bd = deepcopy(e_gs)
add_marker!(e_bd; type = "boundary", start = 10, value = "")
@test NA._good_spans(e_bd, 1:4, true) == [1:1024, 1793:2560, 2561:n_gs]
# Welch: average of the non-overlapping Hann windows within the spans
x_gs = e_gs.data[1, :, 1]
pw = Vector{Float64}[]
for r in sp_gs
    local y, pg
    y = x_gs[r] .- mean(x_gs[r])
    for i = 1:fs_gs:(length(r) - fs_gs + 1)
        pg = DSP.periodogram(y[i:(i + fs_gs - 1)]; fs = fs_gs, window = hanning)
        push!(pw, power(pg))
    end
end
p = psd(e_gs; ch = "Fp1", exclude_bad_segments = true, woverlap = 0)
@test vec(p.p) ≈ mean(pw)[1:length(p.f)]
# the artifact inside the bad segment does not change the results
kw = (; exclude_bad_segments = true)
for m in (:welch, :stft, :fft, :mt, :mw, :gh)
    local a, pa
    a = psd(e_gs; ch = "all", method = m, kw...).p
    @test a ≈ psd(e_art; ch = "all", method = m, kw...).p
    pa = psd(e_art; ch = "all", method = m).p
    @test size(pa) != size(a) || !(pa ≈ a)
end
@test total_power(e_gs; ch = "all", kw...) ≈ total_power(e_art; ch = "all", kw...)
@test sef(e_gs; ch = "all", kw...) ≈ sef(e_art; ch = "all", kw...)
for f in (peak_frq, peak_amp, peak_pow)
    @test f(e_gs; ch = "all", flim = (2, 30), kw...) ≈
          f(e_art; ch = "all", flim = (2, 30), kw...)
end
@test band_power(e_gs; ch = "all", flim = (8, 12), kw...) ≈
      band_power(e_art; ch = "all", flim = (8, 12), kw...)
@test band_mpower(e_gs; ch = "all", flim = (8, 12), kw...).mbp ≈
      band_mpower(e_art; ch = "all", flim = (8, 12), kw...).mbp
@test psd_rel(e_gs; ch = "all", kw...).p ≈ psd_rel(e_art; ch = "all", kw...).p
@test psd_slope(e_gs; ch = "all", kw...).ls ≈ psd_slope(e_art; ch = "all", kw...).ls
@test fooof(e_gs; ch = "Fp1", flim = (2, 40), kw...).ap ≈
      fooof(e_art; ch = "Fp1", flim = (2, 40), kw...).ap
@test asy_idx(e_gs; ch1 = "Fp1", ch2 = "Fp2", flim = (8, 12), kw...).asi ≈
      asy_idx(e_art; ch1 = "Fp1", ch2 = "Fp2", flim = (8, 12), kw...).asi
@test acov(e_gs; ch = "all", l = 20, kw...).autocov ≈
      acov(e_art; ch = "all", l = 20, kw...).autocov
@test acor(e_gs; ch = "all", l = 20, kw...).autocor ≈
      acor(e_art; ch = "all", l = 20, kw...).autocor
for m in (:yw, :reg)
    @test pacor(e_gs; ch = "all", l = 0.05, method = m, kw...).pac ≈
          pacor(e_art; ch = "all", l = 0.05, method = m, kw...).pac
end
@test acw(e_gs; ch = "all", kw...).acw50 ≈ acw(e_art; ch = "all", kw...).acw50
for f in (xcor, xcov)
    @test f(e_gs, e_gs; ch1 = "Fp1", ch2 = "F3", l = 0.1, kw...).xc ≈
          f(e_art, e_art; ch1 = "Fp1", ch2 = "F3", l = 0.1, kw...).xc
end
# one span covering the whole signal reproduces the standard estimators
full = [1:n_gs]
y_gs = e_gs.data[3, :, 1]
for b in (true, false)
    @test NA._acov(x_gs; l = 30, biased = b, spans = full) ≈
          NA._acov(x_gs; l = 30, biased = b)
    @test NA._acor(x_gs; l = 30, biased = b, spans = full) ≈
          NA._acor(x_gs; l = 30, biased = b)
    @test NA._xcov(x_gs, y_gs; l = 30, biased = b, spans = full) ≈
          NA._xcov(x_gs, y_gs; l = 30, biased = b)
    @test NA._xcor(x_gs, y_gs; l = 30, biased = b, spans = full) ≈
          NA._xcor(x_gs, y_gs; l = 30, biased = b)
end
for m in (:yw, :reg)
    @test NA._pacor(x_gs; l = 15, method = m, spans = full) ≈
          NA._pacor(x_gs; l = 15, method = m)
end
for m in (:welch, :stft, :fft, :mt, :mw, :gh)
    @test NA._psd(x_gs; fs = fs_gs, method = m, spans = full).p ≈
          NA._psd(x_gs; fs = fs_gs, method = m).p
end
# lagged products do not cross the spans (unbiased lag-1 auto-covariance)
c = NA._span_xcov(x_gs, x_gs, sp_gs; l = 1, demean = false, biased = false)
@test c[3] ≈
      (sum(x_gs[1:1023] .* x_gs[2:1024]) +
       sum(x_gs[1793:(n_gs - 1)] .* x_gs[1794:n_gs])) / (1023 + n_gs - 1793)
# no span is as long as the window
@test_throws ArgumentError psd(e_gs; ch = "Fp1", wlen = 15fs_gs, kw...)

@info "Test: exclude_bad_channels in analyses, wrappers, single channels and ICA"
e_bc = deepcopy(e10)
o1 = get_channel(e_bc; ch = "O1")[1]
e_bc.header.recording[:bad_channel][o1] = true
@test NA._get_single_ch(e_bc, "O1", false) == o1
@test_throws ArgumentError NA._get_single_ch(e_bc, "O1", true)
# single-channel wrapper: a clear error instead of "no channels" from psd()
@test size(erop(e_bc; ch = "O1", exclude_bad_channels = false).p, 1) > 0
err_bc = try
    erop(e_bc; ch = "O1", exclude_bad_channels = true)
    ""
catch err_
    sprint(showerror, err_)
end
@test occursin("marked as bad", err_bc)
# analysis selecting channels itself
@test_throws ArgumentError asy_idx(e_bc; ch1 = "O1", ch2 = "O2", flim = (8, 12),
    exclude_bad_channels = true)
@test asy_idx(e_bc; ch1 = "O1", ch2 = "O2", flim = (8, 12)).asi isa Float64
# wrappers pass the argument on
tm_all = envelope(e_bc; ch = ["O1", "O2"], average = :mean, dims = 3)
tm_ex = envelope(
    e_bc;
    ch = ["O1", "O2"],
    average = :mean,
    dims = 3,
    exclude_bad_channels = true,
)
@test tm_ex.em != tm_all.em
# ICA: bad channels are not used for fitting; removal uses the same channels
e_ica = keep_channel(eeg; ch = "eeg")
e_ica.header.recording[:bad_channel][get_channel(e_ica; ch = "O1")[1]] = true
ica_bc = ica_decompose(e_ica; ch = "eeg", n = 5, iter = 10, exclude_bad_channels = true)
@test size(ica_bc.ic_mw, 1) == nchannels(e_ica) - 1
e_ica2 = ica_remove(e_ica; ch = "eeg", ic = ica_bc.ic, ic_mw = ica_bc.ic_mw, ic_idx = 1,
    exclude_bad_channels = true)
@test e_ica2.data[get_channel(e_ica; ch = "O1"), :, :] ==
      e_ica.data[get_channel(e_ica; ch = "O1"), :, :]

@info "Test: threaded loops"
# every channel and epoch has its own result: the same as when it is analyzed alone
thr_obj = keep_epoch(e10; ep = 1:4)
thr_lab = labels(thr_obj)[1:8]
for thr_m in (:welch, :fft)
    local thr_ref
    thr_ref = reduce(
        vcat,
        [envelope(thr_obj; ch = l, type = :pow, method = thr_m).e for l in thr_lab],
    )
    @test all(
        _ -> envelope(thr_obj; ch = thr_lab, type = :pow, method = thr_m).e == thr_ref,
        1:5,
    )
end
thr_ref = reduce(
    vcat,
    [envelope(thr_obj; ch = l, type = :spec, method = :stft).e for l in thr_lab],
)
@test all(
    _ -> envelope(thr_obj; ch = thr_lab, type = :spec, method = :stft).e == thr_ref,
    1:5,
)
thr_s = thr_obj.data[1:8, 1:512, 1]
for thr_fn in (mwspectrogram, ghtspectrogram)
    local thr_ref
    thr_ref = stack([thr_fn(thr_s[i, :]; fs = 256).p for i = 1:8])
    @test all(_ -> thr_fn(thr_s; fs = 256).p == thr_ref, 1:5)
end
# functions can be called from threaded code (e.g. many recordings in parallel)
for thr_fn in (
    o -> psd(o; ch = "eeg").p,
    o -> spectrogram(o; ch = thr_lab, method = :stft).p,
    o -> envelope(o; ch = thr_lab, type = :pow).e,
    o -> envelope(o; ch = thr_lab, type = :spec, method = :stft).e,
    o -> band_power(o; ch = "eeg", flim = (4, 8)),
    o -> corm(o; ch = "eeg"),
    o -> aecor(o; ch = thr_lab),
)
    local thr_ref, thr_res
    thr_ref = thr_fn(thr_obj)
    thr_res = Vector{Any}(undef, 8)
    Threads.@threads for i = 1:8
        thr_res[i] = thr_fn(thr_obj)
    end
    @test all(isequal(thr_ref), thr_res)
end

@info "Test: ispc() angle sign, eros() and avg_measures() validation, ampdiff() and phdiff() of 1 channel"
let
    # ispc(): angles are antisymmetric, the same sign as for a pair of channels
    ia_all = ispc(e10; ch = ["Fp1", "Fp2"]).ispca
    ia_pair = ispc(e10, e10; ch1 = "Fp1", ch2 = "Fp2").ispca
    @test ia_all[1, 2, :] ≈ ia_pair[1, :]
    @test ia_all[2, 1, :] ≈ -ia_pair[1, :]
    @test all(iszero, ia_all[1, 1, :])

    # ERP without single trials
    erp_1ep = keep_epoch(average_epochs(e10); ep = 1)
    @test_throws "single trials" eros(erp_1ep; ch = "Fp1")
    @test_throws "at least 2 samples" avg_measures(erp_1ep; ch = "Fp1", t = (0.0, 0.0001))

    # no reference channels
    @test_throws "At least 2 channels" ampdiff(e10; ch = "Fp1")
    @test_throws "At least 2 channels" phdiff(e10; ch = "Fp1")
    @test_throws "At least 2 channels" phdiff(e10; ch = "Fp1", avg = :signal)
    # a single reference channel is valid
    @test size(NA._phdiff(rand(NA.Random.Xoshiro(1), 3, 10, 1); ch = 1)) == (3, 6, 1)
end

@info "Test: ged() of rank-deficient signals"
let
    cov = NA.Statistics.cov
    var = NA.Statistics.var
    eigvals = NA.LinearAlgebra.eigvals
    pow_ratio(w, x, y) = var(vec(w' * x)) / var(vec(w' * y))
    rng = NA.Random.Xoshiro(1)
    # a source with a known topography in the target signal
    topo = [1.0, -2.0, 0.5, 3.0, -1.0, 0.0, 1.5, -3.0]
    y = randn(rng, 8, 2000)
    x = 0.2 .* randn(rng, 8, 2000) .+ topo .* randn(rng, 1, 2000)

    # full rank: the largest generalized eigenvalue
    w_full = NA._ged(x, y).ress
    @test pow_ratio(w_full, x, y) ≈ maximum(eigvals(cov(x'), cov(y')))

    # average reference: rank 7 of 8; the same result as for 7 channels without the reference
    x_ref = x .- mean(x; dims = 1)
    y_ref = y .- mean(y; dims = 1)
    w_ref = NA._ged(x_ref, y_ref).ress
    @test pow_ratio(w_ref, x_ref, y_ref) ≈
          maximum(eigvals(cov(x_ref[1:7, :]'), cov(y_ref[1:7, :]')))
    @test abs(sum(w_ref)) < 1.0e-6 * norm(w_ref)

    # target and reference are the same signal, average reference
    e_ref = reference(e10; method = :avg)
    g = ged(e_ref, e_ref; ch1 = "eeg", ch2 = "eeg")
    @test all(isfinite, g.sged)
    @test all(isfinite, g.ress)

    @test_throws "constant" NA._ged(x, zeros(8, 2000))
end

@info "Test: spectral methods with shared windows and FFT plans"
let N = NA, fs = 100
    near(a, b) = size(a) == size(b) && isapprox(a, b; rtol = 1.0e-10)
    s = cumsum(randn(Xoshiro(1), 3, 1001, 2); dims = 2)
    s .-= mean(s; dims = 2)
    for n in (1000, 1001)
        x, y = s[1, 1:n, 1], s[2, 1:n, 1]

        # analytic signal; the plans are used again in the second call
        @test near(N._hilbert(x), DSP.hilbert(x))
        @test near(N._hilbert(@view(s[2, 1:n, 1])), DSP.hilbert(y))
        @test near(N._hilbert(round.(Int64, x)), DSP.hilbert(round.(x)))

        # PSD: the same as in DSP
        kw = (; fs = fs, demean = false)
        wh = (; fs = fs, window = DSP.hanning)
        p_w = DSP.power(DSP.welch_pgram(x, 101, 50; wh...))
        @test near(N._psd(x; kw..., method = :welch, wlen = 101, woverlap = 50).p, p_w)
        @test near(N._psd(x; kw..., method = :stft, wlen = 101, woverlap = 50).p, p_w)
        @test near(
            N._psd(x; kw..., method = :fft).p,
            DSP.power(DSP.periodogram(x; wh..., nfft = DSP.nextfastfft(n))),
        )
        # PSD from the filtered spectrum: the mean power of the filtered signal
        r = psd(x; fs = fs, method = :gh, w = false, demean = false)
        @test r.p ≈ [mean(abs2, N._filter_g(x; fs = fs, f = f, gw = 5)) for f in r.f]

        # spectrograms: the same as in DSP
        r = N._spectrogram(x; fs = fs, wlen = 101, woverlap = 50, db = false)
        d = DSP.spectrogram(x, 101, 50; wh...)
        @test near(r.p, DSP.power(d)) && r.t ≈ collect(DSP.time(d)) &&
              r.f ≈ collect(DSP.freq(d))
        # (:mt: the mean of the signal is subtracted)
        r = N._spectrogram(
            x;
            fs = fs,
            method = :mt,
            nt = 3,
            wlen = 101,
            woverlap = 50,
            db = false,
        )
        d = DSP.mt_spectrogram(x .- mean(x), 101, 50; fs = fs, nw = 2, ntapers = 3)
        @test near(r.p, DSP.power(d)) && r.t ≈ collect(DSP.time(d)) &&
              r.f ≈ collect(DSP.freq(d))
        # the same smoothing at all frequencies: W = 2 Hz, NW = 2.02, 3 tapers
        r = N._spectrogram(
            x;
            fs = fs,
            method = :mt,
            fsmo = 2,
            wlen = 101,
            woverlap = 50,
            db = false,
        )
        d = DSP.mt_spectrogram(x .- mean(x), 101, 50; fs = fs, nw = 2.02, ntapers = 3)
        @test near(r.p, DSP.power(d))
        r = N.ghtspectrogram(x; fs = fs, db = false)
        z = N._filter_g_analytic(x; fs = fs, f = r.f[11], gw = 10)
        @test r.p[11, :] ≈ abs2.(z) && cis.(r.ph[11, :]) ≈ cis.(angle.(z))

        # cross-spectrum, also the DC and Nyquist bins
        for dm in (false, true)
            c = DSP.mt_cross_power_spectra(
                [x y]'; fs = fs, demean = dm, nfft = DSP.nextfastfft(n), nw = 4,
                ntapers = 7,
            )
            @test near(N._cpsd(x, y; fs = fs, demean = dm).pxy, DSP.power(c)[1, 2, :])
            @test near(N._cpsd(x, x; fs = fs, demean = dm).pxy, DSP.power(c)[1, 1, :])
        end
    end

    # all channels and epochs at once: the same as one by one
    for method in (:welch, :stft, :fft, :mt, :gh)
        p = N._psd(s; fs = fs, method = method).p
        @test all(
            p[ch, :, ep] ≈ N._psd(s[ch, :, ep]; fs = fs, method = method).p for
            ch = 1:3, ep = 1:2
        )
    end
    @test_throws ArgumentError N._psd(s; fs = fs, wlen = 2000)
    @test_throws ArgumentError psd(s[1, :, 1]; fs = fs, method = :gh, gw = 0)
    @test_throws ArgumentError spectrogram(e10; ch = "eeg", wlen = 10^6)
    @test_throws ArgumentError spectrogram(e10; ch = "eeg", method = :gh, gw = 0)
end
e10_2 = keep_epoch(e10; ep = 1:2)
let N = NA, o = e10_2, ch = ["Fp1", "Cz", "O2"], i = get_channel(e10_2; ch = ch)
    x(c, ep) = o.data[i[c], :, ep]
    # object method: the same as the method of the signals
    for (kw, f) in (
        (; method = :stft) => x -> N._spectrogram(x; fs = 256),
        (; method = :mt) => x -> N._spectrogram(x; fs = 256, method = :mt),
        (; method = :mt, fsmo = (1, 10)) =>
            x -> N._spectrogram(x; fs = 256, method = :mt, fsmo = (1, 10)),
        (; method = :gh) => x -> N.ghtspectrogram(x; fs = 256),
        (; method = :hht) => x -> N.hhtspectrogram(x, o.epoch_time; fs = 256),
    )
        r = spectrogram(o; ch = ch, kw...)
        q = f(x(2, 2))
        @test r.p[:, :, 2, 2] ≈ q.p && r.f ≈ q.f &&
              r.t ≈ q.t .+ (kw.method === :hht ? 0 : o.epoch_time[1])
    end
    # connectivity: channel pairs of one object vs pairs of signals
    @test wpli(o; ch = ch).pv[3, 1, 2] ≈ N._wpli(x(3, 2), x(1, 2)).pv
    @test wpli(o; ch = ch, debiased = true).pv[2, 1, 1] ≈
          N._wpli(x(2, 1), x(1, 1); debiased = true).pv
    @test ispc(o; ch = ch).ispcv[3, 1, 2] ≈ N._ispc(x(3, 2), x(1, 2)).ispcv
    @test ispc(o; ch = ch).ispca[3, 1, 2] ≈ N._ispc(x(3, 2), x(1, 2)).ispca
    for orth in (false, true)
        @test aecor(o; ch = ch, orthogonalize = orth).aec[3, 1, 2] ≈
              N._aecor(x(3, 2), x(1, 2); orthogonalize = orth)
    end
    @test escor(o; ch = ch).esc[3, 1, 2] ≈ N._escor(x(3, 2), x(1, 2))
end

@info "Test: all pairs of channels vs two signals"
let ch3 = ["Fp1", "F3", "C4"], ep = 1:2
    ob = keep_epoch(keep_channel(e10; ch = ch3); ep = ep)
    d = ob.data
    fs = sr(ob)
    ref(f) = [f(d[i, :, k], d[j, :, k]) for i = 1:3, j = 1:3, k in ep]
    eq(a, b) = all(
        k -> all(
            i == j || isapprox(a[i, j, k], b[i, j, k]; atol = 1e-9) for i = 1:3, j = 1:3
        ),
        ep,
    )
    # phases of the analytic signal
    ph = [angle.(DSP.hilbert(d[i, :, k])) for i = 1:3, k in ep]
    dph(i, j, k) = ph[i, k] .- ph[j, k]
    r_plv = [abs(mean(cis.(dph(i, j, k)))) for i = 1:3, j = 1:3, k in ep]
    r_iplv = [abs(imag(mean(cis.(dph(i, j, k))))) for i = 1:3, j = 1:3, k in ep]
    r_pli = [abs(mean(sign.(sin.(dph(i, j, k))))) for i = 1:3, j = 1:3, k in ep]
    @test eq(plv(ob; ch = "all").pv, r_plv)
    @test eq(iplv(ob; ch = "all").ipl, r_iplv)
    @test eq(pli(ob; ch = "all").pv, r_pli)
    @test eq(ispc(ob; ch = "all").ispcv, r_plv)
    @test eq(
        dpli(ob; ch = "all").pv,
        [
            dpli(ob, ob; ch1 = ch3[i], ch2 = ch3[j], ep1 = k, ep2 = k).pv[1] for
            i = 1:3, j = 1:3, k in ep
        ],
    )
    @test eq(psi(ob; ch = "all").psi, first.(ref((x, y) -> NA._psi(x, y; fs = fs))))
    @test eq(psa(ob; ch = "all").ps, ref((x, y) -> NA._psa(x, y)))
    c = cph(ob; ch = "all")
    @test c.ph[1, 2, :, 2] ≈ NA._cph(d[1, :, 2], d[2, :, 2]; fs = fs).ph
    # correlation and covariance at lags
    x, y = d[1, :, 1] .- mean(d[1, :, 1]), d[2, :, 1] .- mean(d[2, :, 1])
    @test NA._dot(x, y) ≈ dot(x, y)
    @test_throws ArgumentError NA._dot(x, y[2:end])
end

@info "Test: _sample_entropy(), _apen_phi(), _mi_ml() vs direct calculation"
let x = sin.(0.3 .* (1:300)) .+ 0.5 .* randn(Xoshiro(1), 300), r = 0.3
    # matches of sequences of k samples
    near(i, j, k) = all(l -> abs(x[i + l] - x[j + l]) <= r, 0:(k - 1))
    n = length(x) - 2
    b = count(near(i, j, 2) for i = 1:n, j = 1:(n + 1) if i != j)
    a = count(near(i, j, 3) for i = 1:n, j = 1:n if i != j)
    @test NA._sample_entropy(x, 2, r) ≈ -log(a / b)
    phi(k) = mean(
        log(count(j -> near(i, j, k), 1:(300 - k + 1)) / (300 - k + 1)) for
        i = 1:(300 - k + 1)
    )
    @test abs(NA._apen_phi(x, r, Val(2))) ≈ abs(phi(2))
    i1, i2 = rand(Xoshiro(2), 1:4, 500), rand(Xoshiro(3), 1:3, 500)
    p = [count((i1 .== i) .& (i2 .== j)) / 500 for i = 1:4, j = 1:3]
    q = sum(p; dims = 2) .* sum(p; dims = 1)
    @test NA._mi_ml(i1, 4, i2, 3) ≈ sum(p .* log2.(p ./ q))
end

@info "Test: _pacor() vs regression"
let x = randn(Xoshiro(1), 400)
    for t = 3:400
        x[t] += 0.6 * x[t - 1] - 0.3 * x[t - 2]
    end
    # Yule-Walker equations of each order
    x .-= mean(x)
    ac = [sum(x[1:(end - l)] .* x[(1 + l):end]) for l = 0:10] ./ sum(abs2, x)
    pw = [([ac[abs(i - j) + 1] for i = 1:k, j = 1:k] \ ac[2:(k + 1)])[end] for k = 1:10]
    p = NA._pacor(x; l = 10, demean = false)
    @test p[1, (end - 9):end, 1] ≈ pw
end
# lags longer than half of the epoch
@test size(pacor(e10; ch = "Fp1", l = 6).pac, 2) == 2 * 6 * sr(e10) + 1

@info "Test: _gc_inv!(), _gc_mirror!()"
let A = randn(Xoshiro(1), ComplexF64, 5, 5), B = zeros(ComplexF64, 5, 5)
    # pivoting: zero on the diagonal
    A[1, 1] = 0
    NA._gc_inv!(B, copy(A))
    @test B ≈ inv(A)
    @test_throws NA.LinearAlgebra.SingularException NA._gc_inv!(B, zeros(ComplexF64, 5, 5))
    # spectra of real signals: even and odd number of frequencies
    for n in (8, 9)
        s = NA.fft(randn(Xoshiro(2), 2, 2, n), 3)
        g = copy(s)
        g[:, :, (n ÷ 2 + 2):end] .= 0
        NA._gc_mirror!(g)
        @test g ≈ s
    end
end

@info "Test: single-channel envelope mean/median validation and _xcov() default lag"
for type in (:amp, :pow, :spec, :hilbert), average in (:mean, :median)
    fn(dims) = envelope(e10; ch = "Fp1", type, average, dims)
    @test_throws ArgumentError fn(1)
    # 1 channel: the same as over the epochs
    r2, r3 = fn(2), fn(3)
    @test r3.em ≈ r2.em && r3.el ≈ r2.el && r3.eu ≈ r2.eu
    # mean and median of the envelopes of the epochs
    r = envelope(e10; ch = "Fp1", type)
    @test r2.em[:, 1] ≈ vec(getfield(NA, average)(r.e[1, :, :]; dims = 2))
    @test keys(r) == (:e, type === :pow ? :f : :t)
    @test keys(r2) == (:em, :el, :eu, type === :pow ? :f : :t) && r2[4] == r[2]
end
# types and their arguments
@test_throws ArgumentError envelope(e10; ch = "Fp1", type = :xyz)
@test_throws ArgumentError envelope(e10; ch = "Fp1", average = :mean)
@test_throws ArgumentError envelope(e10; ch = "Fp1", average = :max, dims = 2)
@test_throws ArgumentError envelope(e10; ch = "Fp1", average = :mean, dims = 4)
@test_throws ArgumentError envelope(e10; ch = "Fp1", dims = 2)
@test_throws "type = :amp); available: d" envelope(e10; ch = "Fp1", method = :mt)
@test size(NA._xcov(rand(5, 20), rand(5, 20))) == (1, 9, 20)

true
