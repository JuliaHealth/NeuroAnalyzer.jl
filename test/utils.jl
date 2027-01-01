using DataFrames
using NeuroAnalyzer.Statistics

@info "Initializing"
eeg = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
n = import_snirf(joinpath(testfiles_path, "nirs", "fnirs-test-snirf.snirf"))
e10 = epoch(eeg; ep_len = 10)
keep_epoch!(e10; ep = 1:10)
v = [1, 2, 3, 4, 5]
v1 = [1, 2, 3, 4, 5]
v2 = [6, 5, 4, 3, 2]
m = [1 2 3; 4 5 6]
m1 = [1 2 3; 4 5 6]
m2 = [7 6 5; 4 3 2]
a1 = ones(2, 3, 2)
a2 = zeros(2, 3, 2)

@info "Test: apply()"
@test size(apply(e10; ch = "all", f = "mean(obj, dims=1)")) == (24, 1, 10)
# scalar results (one value per channel and epoch)
r = apply(e10; ch = ["Fp1", "Fp2"], f = "maximum(obj) - minimum(obj)")
@test size(r) == (2, 1, 10)
@test r[2, 1, 4] ≈ maximum(e10.data[2, :, 4]) - minimum(e10.data[2, :, 4])
@test size(apply(e10; ch = "Fp1", f = "obj .^ 2")) == (1, 2560, 10)
# complex results are rejected
@test_throws ArgumentError apply(e10; ch = "Fp1", f = "fft(obj)")
@test_throws ArgumentError apply(e10; ch = "Fp1", f = "obj +* 2")

@info "Test: l1()"
@test l1(a1, a2) == 12

@info "Test: l2()"
@test l2(a1, a2) == 3.4641016151377544

@info "Test: perm_cmp()"
z, b = perm_cmp(a1, a2)
@test round.(z) == -2.0 .* ones(2, 3)
@test size(b) == (2, 3)

@info "Test: vsearch()"
@test vsearch(2.1, [1, 2, 3, 4]) == 2
@test vsearch([2.1, 2.9], [1, 2, 3, 4]) == [2.0, 3.0]
@test vsearch("a", ["a", "b", "c"]) == 1
@test vsearch("d", ["a", "b", "c"]) === nothing

@info "Test: trim()"
@test vsplit(1:10, 2) == [1:2, 3:4, 5:6, 7:8, 9:10]

@info "Test: fft0()"
x = fft0(v1)
@test length(x) == 5
x = fft0(v1, 10)
@test length(x) == 15
x = rfft0(v1)
@test length(x) == 3
x = rfft0(v1, 10)
@test length(x) == div(length(v1) + 10, 2) + 1

@info "Test: ifft0()"
x = fft0(v1, 2)
@test round.(real.(ifft0(x, 2))) == [1.0, 2.0, 3.0, 4.0, 5.0]

@info "Test: fft2()"
x = fft2(v1)
@test length(x) == 8
x = rfft2(v1)
@test length(x) == 5

@info "Test: nextpow()"
@test nextpow2(5) == 8

@info "Test: gradient()"
g, g_l = NA.gradient(rand(10))
@test size(g) == (10,)
@test size(g_l) == (10,)
g, g_l = NA.gradient(rand(10, 10))
@test size(g) == (10, 10)
@test size(g_l) == (10, 10)
g, g_l = NA.gradient(rand(10, 10, 10))
@test size(g) == (10, 10, 10)
@test size(g_l) == (10, 10, 10)

@info "Test: findpeaks()"
x = rand(100)
x[10] *= 1000
@test 10 in findpeaks(x)

@info "Test: hz2rads()"
@test hz2rads(1) == 2pi

@info "Test: rads2hz()"
@test rads2hz(2pi) == 1

@info "Test: t2f()"
@test t2f(1000) == 1.0

@info "Test: f2t()"
@test f2t(1.0) == 1000.0

@info "Test: e2t()"
@test e2t(e10; ep = 1) == (0.0, 2559 / 256)
@test e2t(e10; ep = 1:10) == (0.0, 25599 / 256)

@info "Test: freqs()"
f, nf = NA._freqs(0:(1 / 10):10)
@test length(f) == 51
@test nf == 5
f, nf = NA._freqs(0:(1 / 10):10; nf = true)
@test length(f) == 101
@test nf == 5
f, nf = NA._freqs(rand(100), 10)
@test length(f) == 51
@test nf == 5
f, nf = NA._freqs(rand(100), 10; nf = true)
@test length(f) == 100
@test nf == 5
f, nf = NA.freqs(100, 10)
@test length(f) == 51
@test nf == 5
f, nf = NA.freqs(100, 10; nf = true)
@test length(f) == 100
@test nf == 5
f, nf = NA.freqs(e10)
@test length(f) == 1281
@test nf == 128
f, nf = NA.freqs(e10; nf = true)
@test length(f) == 2560
@test nf == 128

@info "Test: generate_window()"
s = generate_window(:hann, 100)
@test length(s) == 100
s = generate_window(:bh, 100)
@test length(s) == 100
s = generate_window(:bohman, 100)
@test length(s) == 100
s = generate_window(:flat, 100)
@test length(s) == 100
s = generate_window(:bn, 100)
@test length(s) == 100
s = generate_window(:nutall, 100)
@test length(s) == 100
s = generate_window(:triangle, 100)
@test length(s) == 100
s = generate_window(:exp, 100)
@test length(s) == 100

@info "Test: generate_sine()"
s = generate_sine(10, 1:100)
@test length(s) == 100

@info "Test: generate_cosine()"
s = generate_cosine(10, 1:100)
@test length(s) == 100

@info "Test: generate_csine()"
s = generate_csine(10, 1:100)
@test length(s) == 100

@info "Test: generate_sinc()"
s = generate_sinc()
@test length(s) == 401

@info "Test: generate_morlet()"
s = generate_morlet(100, 10)
@test length(s) == 201

@info "Test: generate_gaussian()"
s = generate_gaussian(100, 10)
@test length(s) == 201

@info "Test: generate_noise()"
s = generate_noise(100)
@test length(s) == 100

@info "Test: generate_morlet_fwhm()"
s = generate_morlet_fwhm(100, 10)
@test length(s) == 201

@info "Test: sr()"
@test sr(e10) == 256

@info "Test: nchannels()"
@test nchannels(e10) == 24

@info "Test: nepochs()"
@test nepochs(e10) == 10

@info "Test: signal_len()"
@test signal_len(e10) == 25600

@info "Test: epoch_len()"
@test epoch_len(e10) == 2560

@info "Test: get_channel()"
@test length(get_channel(e10; type = ["eeg", "eeg", "ecg", "mrk"])) == 20
@test length(get_channel(e10; ch = r"Fp.*")) == 2
@test get_channel(e10; type = :all) == get_channel(e10; type = "all") == get_channel(e10) ==
      labels(e10)
@test_throws ArgumentError get_channel(e10; type = :eeg)
@test NA._ep(e10, :all) == collect(1:10) && NA._ep(e10, 2:3) == [2, 3] &&
      NA._ep(e10, 4) == 4
@test isnothing(NA._ep(e10, nothing))
@test_throws ArgumentError NA._ep(e10, :x)

@info "Test: cwtfrq()"
s = rand(100)
@test length(NA._cwtfrq(s, fs = 10)) == 12
@test length(cwtfrq(e10)) == 30

@info "Test: cwtcoi() / coi_mask()"
c = cwtcoi(e10)
f = cwtfrq(e10)
@test length(c) == length(f)
@test all(0 .< c .<= epoch_len(e10) / sr(e10))
# longer for lower frequencies (√2 × scale for the Morlet wavelet)
fi = sortperm(f)[2:end]
@test issorted(c[fi]; rev = true)
# a spike: the wavelet power decays to e⁻² at the COI
x = zeros(2560)
x[1280] = 1
cwl = NA.ContinuousWavelets
w = abs2.(cwl.cwt(x, cwl.wavelet(cwl.Morlet(2π); β = 2)))
for idx in (5, 10, 20)
    local r, k
    r = w[:, idx] ./ maximum(w[:, idx])
    k = findlast(>=(exp(-2)), r[1280:end]) - 1
    @test abs(k / 256 - c[idx]) <= 1 / 256
end
@test length(NA._cwtcoi(rand(100); fs = 10)) == 12
t = collect(0:0.1:1)
m = coi_mask(t, [0.0, 0.25, 2.0])
@test size(m) == (3, 11)
@test !any(m[1, :])
@test m[2, :] == [true, true, true, false, false, false, false, false, true, true, true]
@test all(m[3, :])
@test_throws ArgumentError coi_mask(t, [-1.0])

@info "Test: history()"
@test NA.history(e10) isa Vector{String}

@info "Test: labels()"
@test length(labels(e10)) == 24

@info "Test: channel_cluster()"
@test channel_cluster(e10; cluster = :f1) == ["Fp1", "F3", "F7"]

@info "Test: band_frq()"
@test band_frq(256; band = :alpha) == (8.0, 13.0)
@test band_frq(e10; band = :alpha) == (8.0, 13.0)

@info "Test: m_pad0()"
@test m_pad0(m1) == [1 2 3; 4 5 6; 0 0 0]
@test size(m_pad0(m1, 6, 5)) == (6, 5)

@info "Test: m_sortperm()"
@test m_sortperm(m1) == [1 1 1; 2 2 2]

@info "Test: m_sort()"
@test m_sort(m1, [2, 1]) == [4 5 6; 1 2 3]

@info "Test: m_norm()"
@test m_norm(m1) == [0.5 1.0 1.5; 2.0 2.5 3.0]

@info "Test: linspace()"
@test linspace(1, 10, 10) == 1:10

@info "Test: logspace()"
@test logspace(1, 10, 5) ==
      [1.0, 1.7782794100389228, 3.1622776601683795, 5.623413251903491, 10.0]

@info "Test: cmax()"
@test cmax([1 + 2im, 10 + 10im]) == 10 + 10im

@info "Test: cmin()"
@test cmin([1 + 2im, 10 + 10im]) == 1 + 2im

@info "Test: cums()"
@test cums(a1) == [1.0 2.0 3.0; 1.0 2.0 3.0;;; 1.0 2.0 3.0; 1.0 2.0 3.0]

@info "Test: f_nearest()"
m = [(1.0, 2.0) (3.0, 4.0); (5.0, 6.0) (7.0, 8.0)]
@test f_nearest(m, (3.2, 3.9)) == (1, 2)

@info "Test: edit(obj, :header)"
edit!(e10, :header; note = "test")
@test e10.header.notes == "test"

edit!(e10, :header; note = "")
@test e10.header.notes == ""

@info "Test: pad0()"
@test pad0(v1, 5) == [1, 2, 3, 4, 5, 0, 0, 0, 0, 0]
@test pad0(m1, 5) == [1 2 3 0 0 0 0 0; 4 5 6 0 0 0 0 0]

@info "Test: pad2()"
@test pad2(v1) == [1, 2, 3, 4, 5, 0, 0, 0]
@test pad2(m1) == [1 2 3 0; 4 5 6 0]

@info "Test: phases()"
@test length(phases(e10.data[1, :, 1])) == 2560

@info "Test: pick()"
# in the order of the channels in the object
@test channel_pick(e10; pick = [:l, :f]) == ["Fp1", "F3", "F7"]

@info "Test: t2s()"
@test t2s(0, 256) == 1
@test t2s(1.0, 256) == 257
@test t2s(e10; t = 1.0) == 257
@test t2s(0.3, 10) == 4
@test all(t2s(s2t(s, 256), 256) == s for s = 1:5000)

@info "Test: s2t()"
@test s2t(1, 256) == 0.0
@test s2t(2560, 256) == 2559 / 256
@test s2t(e10; s = 257) == 1.0
@test s2t(2, 20_000) != s2t(3, 20_000)

@info "Test: t2n()"
@test t2n(10, 256) == 2560
@test t2n(0, 256) == 0
@test t2n(e10; t = 1.0) == 256
@test length(t2s(0, 256):(t2s(0, 256) + t2n(10, 256) - 1)) == 2560

@info "Test: n2t()"
@test n2t(2560, 256) == 10.0
@test n2t(0, 256) == 0.0
@test n2t(e10; n = 256) == 1.0
@test all(t2n(n2t(n, 256), 256) == n for n = 0:5000)

@info "Test: get_channel(wl)"
@test length(get_channel(n; wl = 760)) == 36

@info "Test: size()"
@test size(e10) == (24, 2560, 10)

@info "Test: generate_signal()"
s = generate_signal(100)
@test length(s) == 100

@info "Test: chtypes()"
@test length(chtypes(e10)) == 24

@info "Test: optode_labels()"
n = import_nirs(joinpath(testfiles_path, "nirs", "fnirs-test-nirs.nirs"))
@test length(optode_labels(n)) == 3
@test length(source_labels(n)) == 1
@test length(detector_labels(n)) == 2

@info "Test: tavg()"
@test tavg(a1) == ones(2, 3, 1)

@info "Test: padm()"
@test padm(ones(2), 2) == ones(4)
@test padm(ones(2, 4), 2; mode = :all) == ones(2, 6)
@test padm(ones(2, 4), 2; mode = :row) == ones(2, 6)
@test padm(ones(2, 4, 3), 2; mode = :all) == ones(2, 6, 3)
@test padm(ones(2, 4, 3), 2; mode = :row) == ones(2, 6, 3)

@info "Test: vec2mat()"
@test size(vec2mat(ones(10); wlen = 2, woverlap = 1)) == (9, 2)

@info "Test: arr2mat()"
@test size(arr2mat(rand(1, 10, 10))) == (10, 10)

@info "Test: minat()"
v1 = [1, 2, 3, 4, 5]
v2 = [6, 5, 4, 3, 2]
@test minat(v1, v2) == (6, 1)

@info "Test: maxat()"
v1 = [1, 2, 3, 4, 5]
v2 = [6, 5, 4, 3, 2]
@test maxat(v1, v2) == (2, 5)

@info "Test: paired_labels()"
l = ["ch1", "ch2", "ch3"]
@test length(paired_labels(l; unq = true)) == 6
@test length(paired_labels(l; unq = false)) == 9
@test length(paired_labels(l, l)) == 3

@info "Test: vreduce()"
x = rand(100)
f = linspace(0, 10, 100)
x2, f2 = vreduce(x, f)
@test length(x2) == length(f2) == 21

@info "Test: areduce()"
x = rand(10, 100)
f = linspace(0, 10, 100)
x2, f2 = areduce(x, f)
@test size(x2, 2) == length(f2) == 21
x = rand(10, 100, 5)
f = linspace(0, 10, 100)
x2, f2 = areduce(x, f)
@test size(x2, 2) == length(f2) == 21

@info "Test: show(NEURO)"
@test repr(eeg) == "NEURO(EEG, 24 ch, 256 Hz, 1205.0 s)"
@test repr(e10) == "NEURO(EEG, 24 ch, 256 Hz, 10 epochs × 10.0 s)"
s = repr(MIME("text/plain"), eeg)
@test startswith(s, "NeuroAnalyzer NEURO (EEG)")
@test occursin("channels: 24 (EEG 19, REF 2, EOG 2, ECG 1)", s)
@test occursin("length: 1205.0 s (308480 samples)", s) && occursin("eeg-test-edf.edf", s)
s = repr(MIME("text/plain"), e10)
@test occursin("epochs: 10 × 10.0 s (2560 samples)", s)
@test repr([eeg, e10]) ==
      "NeuroAnalyzer.NEURO[NEURO(EEG, 24 ch, 256 Hz, 1205.0 s), NEURO(EEG, 24 ch, 256 Hz, 10 epochs × 10.0 s)]"

@info "Test: ntapers()"
@test ntapers(e10, df = 1) == 9

@info "Test: trtm()"
@test size(trtm(e10, ch = "Fp1")) == (10, 2560)

@info "Test: meshgrid()"
@test length(meshgrid(collect(range(-1, 1, 100)), collect(range(-1, 1, 100)))) == 2

@info "Test: aff_mni2tal()"
@test aff_mni2tal([10, 12, 14]) == [8.0, 8.32, 12.48]

@info "Test: mni2tal()"
@test mni2tal([10, 12, 14]) == [9.9, 12.2696, 12.2826]

@info "Test: aff_tal2mni()"
@test aff_tal2mni([9.9, 12.2692, 12.2826]) ==
      [12.15909090909091, 16.071340206185567, 13.544355670103092]

@info "Test: tal2mni()"
@test tal2mni([9.9, 12.2692, 12.2821]) == [10.0, 11.999613921643126, 13.999435493742183]

@info "Test: fir_order_bw()"
@test fir_order_bw(eeg; bw = 0.2, a = 50) == 2909
@test fir_order_bw(bw = 0.2, a = 50, fs = 256) == 2909

@info "Test: fir_order_f()"
@test fir_order_f(eeg; f = 35) == (32, 40)
@test fir_order_f(f = 35, fs = 256) == (32, 40)

@info "Test: iir_order()"
@test iir_order(eeg; fprototype = :butterworth, ftype = :lp, cutoff = 12, bw = 0.2) == 199
@test iir_order(eeg; fprototype = :butterworth, ftype = :hp, cutoff = 12, bw = 0.2) == 199
@test iir_order(eeg; fprototype = :butterworth, ftype = :bp, cutoff = (12, 15), bw = 0.2) ==
      28
@test iir_order(eeg; fprototype = :butterworth, ftype = :bs, cutoff = (12, 15), bw = 0.2) ==
      28
@test iir_order(;
    fprototype = :butterworth,
    ftype = :lp,
    cutoff = 12,
    bw = 0.2,
    fs = 256,
) == 199
@test iir_order(;
    fprototype = :butterworth,
    ftype = :hp,
    cutoff = 12,
    bw = 0.2,
    fs = 256,
) == 199
@test iir_order(;
    fprototype = :butterworth,
    ftype = :bp,
    cutoff = (12, 15),
    bw = 0.2,
    fs = 256,
) == 28
@test iir_order(;
    fprototype = :butterworth,
    ftype = :bs,
    cutoff = (12, 15),
    bw = 0.2,
    fs = 256,
) == 28

@info "Test: anonymize()"
eeg_tmp = anonymize(eeg)
@test eeg_tmp.header.subject[:first_name] == ""
@test eeg_tmp.header.subject[:middle_name] == ""
@test eeg_tmp.header.subject[:last_name] == ""

##
## values (formulas, synthetic signals, SciPy references)
##

@info "Test: fft0() / rfft0() / ifft0() / fft2() values"
x = [1.0, -2.0, 3.0, 0.5, 4.0]
@test fft0(x) ≈ NA.FFTW.fft(x)
@test fft0(x, 3) ≈ NA.FFTW.fft(vcat(x, zeros(3)))
@test rfft0(x, 3) ≈ NA.FFTW.rfft(vcat(x, zeros(3)))
@test real.(ifft0(fft0(x, 3), 3)) ≈ x
@test fft2(x) ≈ NA.FFTW.fft(vcat(x, zeros(3)))
@test rfft2(x) ≈ NA.FFTW.rfft(vcat(x, zeros(3)))
# DC bin = sum, Parseval
@test real(fft0(x)[1]) ≈ sum(x)
@test sum(abs2, fft0(x)) / length(x) ≈ sum(abs2, x)
@test nextpow2(8) == 8
@test nextpow2(1) == 1
@test_throws ArgumentError fft0(x, -1)

@info "Test: frequency conversions"
@test rads2hz(hz2rads(13.5)) ≈ 13.5
@test f2t(t2f(250)) ≈ 250
@test t2f(100) == 10.0
# DFT bins: k × fs / n
f, nf = NA.freqs(8, 8)
@test f == [0.0, 1.0, 2.0, 3.0, 4.0]
@test nf == 4.0
f, nf = NA.freqs(8, 8; nf = true)
# full spectrum, centered (fftshift order)
@test f == [-4.0, -3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0]

@info "Test: generate_window() values"
# SciPy scipy.signal.windows (sym = True), n = 7
@test generate_window(:hann, 7) ≈ [0.0, 0.25, 0.75, 1.0, 0.75, 0.25, 0.0] atol = 1e-12
@test generate_window(:bh, 7) ≈
      [6.0e-5, 0.055645, 0.520575, 1.0, 0.520575, 0.055645, 6.0e-5] atol = 1e-10
@test generate_window(:bohman, 7) ≈ [
    0.0,
    0.10899778104422927,
    0.6089977810442293,
    1.0,
    0.6089977810442293,
    0.10899778104422927,
    0.0,
] atol = 1e-12
# flat top: SciPy uses more digits of the coefficients
@test generate_window(:flat, 7) ≈
      [-0.000421051, -0.051263156, 0.19821053, 1.0, 0.19821053, -0.051263156, -0.000421051] atol =
    1e-4
# Blackman-Nuttall = scipy.signal.windows.nuttall
@test generate_window(:bn, 7) ≈
      [0.0003628, 0.0613345, 0.5292298, 1.0, 0.5292298, 0.0613345, 0.0003628] atol = 1e-10
# Nuttall (continuous first derivative): w(0) = a0 - a1 + a2 - a3, w(centre) = a0 + a1 + a2 + a3
w = generate_window(:nutall, 7)
@test w[1] ≈ 0.355768 - 0.487396 + 0.144232 - 0.012604
@test w[4] ≈ 1.0
@test generate_window(:triangle, 5) ≈ [1 / 3, 2 / 3, 1.0, 2 / 3, 1 / 3]
@test generate_window(:exp, 5) ≈ [1 / 3, 1 / 2, 1.0, 1 / 2, 1 / 3]
@test generate_window(:exp, 4) ≈ [1 / 2, 1.0, 1.0, 1 / 2]
@test length(generate_window(:hann, 5; even = true)) == 6
@test generate_window(:hann, 1) == [1.0]
@test_throws ArgumentError generate_window(:x, 5)
@test_throws ArgumentError generate_window(:hann, 0)

@info "Test: generate_*() values"
t = 0:0.001:1
s = generate_sine(5, t, 2, 90)
@test s ≈ 2 .* cos.(2π * 5 .* t)
@test generate_cosine(5, t, 2, -90) ≈ 2 .* sin.(2π * 5 .* t)
cs = generate_csine(5, t, 3)
@test real.(cs) ≈ generate_cosine(5, t, 3)
@test imag.(cs) ≈ generate_sine(5, t, 3)
@test all(abs.(cs) .≈ 3)
# sinc: value 2f at the peak, zeros at multiples of 1 / (2f)
s = generate_sinc(-2:0.25:2; f = 1.0)
@test s[9] == 2.0
@test abs(s[11]) < 1e-12
s = generate_sinc(-2:0.25:2; f = 1.0, peak = 0.5)
@test s[11] == 2.0
@test generate_sinc(-2:0.25:2; f = 1.0, norm = false)[9] == 2.0
# Gaussian: σ = ncyc / (2πf); value at ±σ = exp(-1/2)
g = generate_gaussian(1000, 10, 0.5; ncyc = 5)
σ = 5 / (2π * 10)
@test length(g) == 1001
@test g[501] == 1.0
@test g[501 + round(Int64, σ * 1000)] ≈ exp(-0.5) rtol = 1e-2
@test generate_gaussian(100, 10, 1; a = 3)[101] == 3.0
@test_throws ArgumentError generate_gaussian(0, 10)
@test_throws ArgumentError generate_gaussian(100, -1)
# Morlet: complex sine × Gaussian; the real part = cos × Gaussian
m = generate_morlet(1000, 10, 0.5; complex = true)
@test abs.(m) ≈ g
@test generate_morlet(1000, 10, 0.5) ≈ real.(m)
@test_throws ArgumentError generate_morlet(1000, 10, 0)
# FWHM Morlet: the envelope is 0.5 at ±h/2
mf = generate_morlet_fwhm(1000, 10, 1; h = 0.2)
@test abs(mf[1001]) == 1.0
@test abs(mf[1001 + 100]) ≈ 0.5
@test_throws ArgumentError generate_morlet_fwhm(1000, 10, 1; h = 0.0)
# noise: normalized to [-a, a]
for type in (:whiten, :whiteu, :pink)
    local s = generate_noise(1000, 2; type = type)
    @test extrema(s) == (-2.0, 2.0)
end
for type_rng in (:whiten, :whiteu, :pink)
    @test generate_noise(50; type = type_rng, rng = NA.Random.Xoshiro(1)) ==
          generate_noise(50; type = type_rng, rng = NA.Random.Xoshiro(1))
    @test generate_noise(50; type = type_rng, rng = NA.Random.Xoshiro(1)) !=
          generate_noise(50; type = type_rng, rng = NA.Random.Xoshiro(2))
end
@test_throws ArgumentError generate_noise(10; type = :x)
# pink noise: power ∝ 1/f → log-log PSD slope ≈ -1
s = generate_noise(2^16; type = :pink)
p = abs2.(NA.FFTW.rfft(s))[2:end]
fr = 1:length(p)
@test -1.3 < ([ones(length(p)) log.(fr)] \ log.(p))[2] < -0.7
s = generate_signal(500, 3)
@test extrema(s) == (-3.0, 3.0)
@test generate_signal(50; rng = NA.Random.Xoshiro(1)) ==
      generate_signal(50; rng = NA.Random.Xoshiro(1))
@test generate_signal(50; rng = NA.Random.Xoshiro(1)) !=
      generate_signal(50; rng = NA.Random.Xoshiro(2))
@test_throws ArgumentError generate_signal(0)
# square wave: period 2, duty cycle (2 - w) / 2, amplitude a, offset
s = generate_square(0:0.5:3.5, 2, 0)
@test s == [0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 2.0]
@test generate_square(0:0.5:3.5, 1, 0; w = 0.5, offset = -0.5) ==
      [-0.5, -0.5, 0.5, 0.5, -0.5, -0.5, 0.5, 0.5]
# triangle: a × |mod(t, 2) - 1|
@test generate_triangle(0:0.5:2, 4) == [4.0, 2.0, 0.0, 2.0, 4.0]

@info "Test: fwhm()"
x = exp.(-0.5 .* ((-50:50) ./ 10) .^ 2)
p1, pk, p2 = fwhm(x)
@test pk == 51
# FWHM of a Gaussian = 2 √(2 ln 2) σ
@test (p2 - p1) ≈ 2 * sqrt(2 * log(2)) * 10 atol = 2
@test_throws ArgumentError fwhm([1.0])

@info "Test: findpeaks() values"
x = sin.(2π .* (0:999) ./ 100)
@test findpeaks(x; d = 10) == 26:100:926
# minimum distance: only one of two close peaks is kept
x = zeros(100)
x[[30, 35, 70]] .= [1.0, 2.0, 1.5]
@test findpeaks(x; d = 10) == [35, 70]
@test_throws ArgumentError findpeaks(x; d = 0)

@info "Test: gradient() values"
g, gl = NA.gradient(3.0 .* (1:10))
@test all(x -> x[1] ≈ 3, g)
g, gl = NA.gradient(3.0 .* (1:10); rev = true)
@test all(x -> x[1] ≈ -3, g)

@info "Test: l1() / l2() / tavg() / cums() values"
a = reshape(collect(1.0:12), 2, 3, 2)
b = zeros(2, 3, 2)
@test l1(a, b) == sum(1:12)
@test l2(a, b) ≈ sqrt(sum(abs2, 1:12))
@test l1(a, a) == 0.0
@test_throws ArgumentError l1(a, zeros(2, 3, 3))
@test tavg(a)[:, :, 1] == (a[:, :, 1] .+ a[:, :, 2]) ./ 2
@test cums(a)[:, :, 1] == cumsum(a[:, :, 1]; dims = 2)

@info "Test: perm_cmp() values"
# no difference → no significant cells; a large shift → all cells significant
a1 = randn(NA.Random.MersenneTwister(1), 2, 3, 20)
a2 = randn(NA.Random.MersenneTwister(2), 2, 3, 20) .+ 5
zm, bm = perm_cmp(a1, a2; perm_n = 500)
@test all(bm)
@test all(zm .> 0)
# reproducible with a seeded generator
@test perm_cmp(a1, a2; perm_n = 20, rng = NA.Random.Xoshiro(1)).zmap ==
      perm_cmp(a1, a2; perm_n = 20, rng = NA.Random.Xoshiro(1)).zmap
@test_throws ArgumentError perm_cmp(a1, zeros(2, 3, 2))
@test_throws ArgumentError perm_cmp(a1, a1; p = 1.5)

@info "Test: vsearch() / vsplit() / minat() / maxat() / vreduce() / areduce() values"
@test vsearch(3.6, [1.0, 2.0, 3.0, 4.0]) == 4
@test vsearch([0.0, 10.0], [1.0, 2.0, 3.0]) == [1, 3]
@test_throws ArgumentError vsplit(1:10, 3)
@test vsplit(1:6, 3) == [1:3, 4:6]
x = [5.0, 1.0, 9.0]
y = [10.0, 20.0, 30.0]
# (value of y at the extremum of x, index)
@test minat(x, y) == (20.0, 2)
@test maxat(x, y) == (30.0, 3)
f = collect(0.0:0.1:3.0)
x = collect(1.0:31.0)
x2, f2 = vreduce(x, f)
@test f2 == [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0]
@test x2 == x[[1, 6, 11, 16, 21, 26, 31]]
a = repeat(x', 2)
a2, f2 = areduce(a, f; n = 1.0)
@test f2 == [0.0, 1.0, 2.0, 3.0]
@test a2[1, :] == x[[1, 11, 21, 31]]
@test_throws ArgumentError areduce(rand(2), f)
@test_throws ArgumentError vreduce(x, f[1:3])

@info "Test: cmax() / cmin() / cextrema()"
x = [1 + 1im, -3 + 0im, 0.5im]
@test cextrema(x) == (-3 + 0im, 0 + 0.5im)
@test cextrema(x) == (cmax(x), cmin(x))

@info "Test: linspace() / logspace() values"
@test linspace(0, 1, 5) == [0.0, 0.25, 0.5, 0.75, 1.0]
# logspace: n geometrically spaced points from start to stop
@test logspace(1, 100, 3) ≈ [1.0, 10.0, 100.0]
@test_throws ArgumentError logspace(0, 2, 3)

@info "Test: m_*() / pad*() / vec2mat() / arr2mat() / meshgrid() values"
@test m_sortperm([3 1; 1 2]) == [2 1; 1 2]
@test m_sortperm([3 1; 1 2]; dims = 2) == [2 1; 1 2]
@test m_sort([3 1; 1 2], [2, 1]) == [1 2; 3 1]
@test m_pad0([1 2 3]) == [1 2 3; 0 0 0; 0 0 0]
@test pad0(ones(1, 2, 2), 1) == cat([1.0 1 0], [1.0 1 0]; dims = 3)
@test pad2(ones(1, 3, 1)) == reshape([1.0, 1, 1, 0], 1, 4, 1)
@test padm([1.0, 3.0], 2) == [1.0, 3.0, 2.0, 2.0]
@test vec2mat(collect(1:6); wlen = 3, woverlap = 1) == [1 2 3; 3 4 5]
@test arr2mat(reshape(collect(1.0:6), 1, 3, 2)) == [1.0 2 3; 4 5 6]
mx, my = meshgrid([1.0, 2.0, 3.0], [10.0, 20.0])
@test mx == [[1.0, 2.0, 3.0], [1.0, 2.0, 3.0]]
@test my == [[10.0, 10.0, 10.0], [20.0, 20.0, 20.0]]
@test f_nearest([(1.0, 2.0) (3.0, 4.0); (5.0, 6.0) (7.0, 8.0)], (7.2, 7.9)) == (2, 2)

@info "Test: phases() values"
# Hilbert phase of a cosine with an integer number of cycles = 2π f t (wrapped)
t = (0:255) ./ 256
p = phases(cos.(2π * 8 .* t))
@test all(abs.(angle.(exp.(im .* (p .- 2π * 8 .* t)))) .< 1e-8)

@info "Test: sr() / signal_duration() / epoch_duration() / datatype() / channel_order()"
@test signal_duration(e10) == 100.0
@test epoch_duration(e10) == 10.0
@test signal_duration(eeg) == signal_len(eeg) / 256
@test datatype(e10) == "eeg"
@test channel_order(e10) == e10.header.recording[:channel_order]
@test size(e10, 3) == 10
@test nchannels(e10; type = "eeg") == length(get_channel(e10; type = "eeg"))

@info "Test: band_frq() values"
@test band_frq(256; band = :total) == (0.1, 128.0)
@test band_frq(256; band = :delta) == (0.5, 4.0)
@test band_frq(256; band = :gamma_higher) == (80.0, 127.9)
# band above the Nyquist frequency: truncated just below it
@test band_frq(100; band = :gamma_higher) == (49.8, 49.9)
@test band_frq(256; band = :list) == (0.0, 128.0)
@test_throws ArgumentError band_frq(256; band = :x)
@test NA._band_table(:theta, 128.0) == (4.0, 8.0)
@test isnothing(NA._band_table(:list, 128.0))
@test_throws ArgumentError NA._band_table(:x, 128.0)
@test NA._clamp_band((8.0, 13.0), 128.0, :alpha, "") == (8.0, 13.0)
@test NA._clamp_band((8.0, 130.0), 128.0, :alpha, "") == (8.0, 127.9)
@test NA._clamp_band((130.0, 150.0), 128.0, :alpha, "") == (127.8, 127.9)

@info "Test: info(obj)"
function capture(f)
    mktemp() do path, io
        redirect_stdout(io) do
            return f()
        end
        flush(io)
        return read(path, String)
    end
end
out = capture(() -> @test isnothing(info(e10)))
@test occursin("Data type: EEG", out)
@test occursin("Sampling rate (Hz): 256", out)
@test occursin("Number of epochs: 10", out)
@test occursin("Channel types: EEG: 19, REF: 2, EOG: 2, ECG: 1", out)
@test occursin("\nEEG:\n               Channels: 19\n", out)
@test occursin("Reference type: physical", out) && occursin("Line frequency: 50 Hz", out)
@test occursin("high-pass 0.18 Hz, low-pass 104 Hz", out)
@test occursin(r"\n +24  ECG +ECG +μV +false", out)
@test !occursin("Statistics:", out)
out = capture(() -> info(e10; full = true))
@test all(
    occursin("\n$x:\n", out) for
    x in ("Epochs", "Markers", "Channel locations", "Data", "Statistics", "History")
)
out = capture(() -> NA._band_list([:list, :a, :b]))
@test out == "Available band names: :a, :b\n"

@info "Test: info(obj, element)"
@test_throws ArgumentError info(e10, :x)
@test_throws ArgumentError info(e10, :nirs)
@test_throws ArgumentError info(e10, :epochs; ch = "Fp1")
@test_throws ArgumentError info(e10, :history; df = true)
@test_throws ArgumentError info(e10, :channels; ch = "XX")
e_i = deepcopy(e10)
e_i.header.subject[:id] = "S1"
e_i.header.subject[:head_circumference] = 57
e_i.header.notes = "note"
e_i.header.recording[:bad_channel][2] = true
e_i.data[3, :, :] .= 1
e_i.data[4, 1:5, 2] .= NaN
add_marker!(e_i; start = 1, value = "a")
add_marker!(e_i; start = 3, len = 2, value = "b", ch = "Fp1")
add_marker!(e_i; start = 5, value = "a")
# header
out = capture(() -> info(e_i, :header))
@test out == capture(() -> info(e_i.header))
@test occursin("ID: S1", out) && occursin("Head circumference: 57 cm", out)
@test occursin("sampling_rate: 256", out) && occursin("label: 24 values", out)
@test !occursin("Weight", out) && endswith(out, "Notes:\nnote\n")
# (no names in the short summary)
e_i.header.subject[:last_name] = "Smith"
out = repr(MIME("text/plain"), e_i.header)
@test occursin("subject: S1", out) && !occursin("Smith", out)
@test string(e_i.header) == "HEADER(EEG, 24 ch)"
# channels
out = capture(() -> info(e_i, :channels))
@test occursin("Bad channels: Fp2", out) && !occursin("low-pass", out)
out = capture(() -> info(e_i, :channels; ch = "Fp2", full = true))
@test occursin("Number of channels: 1\n", out) && occursin("low-pass [Hz]", out)
@test !occursin("Fp1", out)
df = info(e_i, :channels; ch = ["Fp1", "Fp2"], df = true)
@test df.label == ["Fp1", "Fp2"] && df.bad == [false, true] && df[1, "low-pass [Hz]"] == 104
# epochs: conditions, artifacts
e_r = deepcopy(e_i)
e_r.epochs[!, :condition] = [i < 5 ? "x" : "y" for i = 1:10]
e_r.epochs[!, :reject] = [i == 1 || i == 9 for i = 1:10]
e_r.epochs[!, :artifacts] = [i == 1 ? "blink:Fp1" : i == 9 ? "step:Fp2" : "" for i = 1:10]
out = capture(() -> info(e_r, :epochs))
@test occursin("Rejected epochs: 2", out) && occursin("Other columns: artifacts", out)
@test occursin(r"\n x +4 +1 +25.0 +0 +1", out)
@test occursin(r"\n y +6 +1 +16.7 +1 +0", out)
@test occursin("step:Fp2", capture(() -> info(e_r, :epochs; full = true)))
df = info(e_r, :epochs; df = true)
@test df.epoch == 1:10 && df[!, Not(:epoch)] == e_r.epochs
df.reject[2] = true
@test !e_r.epochs.reject[2]
# markers
out = capture(() -> info(e_i, :markers))
@test occursin("Number of markers: 3", out)
@test occursin(r"\n stim +a +2 +1.0 +5.0 +0 *\n", out)
@test occursin(r"\n stim +b +1 +3.0 +3.0 +2 *\n", out)
out = capture(() -> info(e_i, :markers; full = true))
@test occursin(r"\n 1 +stim +1.0 +0.0 +a +all *\n", out)
@test occursin(r"\n 2 +stim +3.0 +2.0 +b +Fp1 *\n", out)
@test info(e_i, :markers; df = true)[!, Not(:n)] == e_i.markers
@test capture(() -> info(e10, :markers)) == "      Number of markers: 0\n"
# more kinds of markers than rows of the summary
e_m = deepcopy(e10)
for k = 1:(NA._INFO_ROWS + 3)
    add_marker!(e_m; start = k, value = "v$k")
end
@test occursin("… and 3 more", capture(() -> info(e_m, :markers)))
# locations: not known (rows of zeros), known
@test occursin("Channel locations: no", capture(() -> info(e10, :locs)))
@test occursin("locations: none", repr(MIME("text/plain"), e10))
e_l = load_locs(
    e10;
    file_name = joinpath(testfiles_path, "locs", "standard-10-20-cap19-elmiko.ced"),
)
delete_row = findfirst(==("Cz"), e_l.locs.label)
deleteat!(e_l.locs, delete_row)
out = capture(() -> info(e_l, :locs))
@test occursin("Signal channels: 18 of 19", out) && occursin("Without a location: Cz", out)
@test info(e_l, :locs; df = true) == e_l.locs
df = info(e_l, :channels; df = true)
@test df.location[df.label .== "Cz"] == [false] && df.location[df.label .== "Fp1"] == [true]
# data, statistics
out = capture(() -> info(e_i, :data))
@test occursin("Size: 24 × 2560 × 10", out)
@test occursin("NaN or Inf values: 5 (channels: F4)", out)
@test occursin("Flat channels: F3", out)
s_i = info(e_i, :stats; df = true)
@test nrow(s_i) == 24 && s_i.nan == [i == 4 ? 5 : 0 for i = 1:24]
x = vec(e_i.data[1, :, :])
@test s_i.mean[1] ≈ mean(x) && s_i.sd[1] ≈ std(x) && s_i.median[1] ≈ median(x)
@test (s_i.min[1], s_i.max[1]) == extrema(x) && s_i.range[1] ≈ maximum(x) - minimum(x)
@test [s_i.Q1[1], s_i.Q3[1]] ≈ quantile(x, [0.25, 0.75])
@test s_i.mean[4] ≈ mean(filter(!isnan, e_i.data[4, :, :]))
@test nrow(info(e_i, :stats; ch = "eeg", df = true)) == 19
out = capture(() -> info(e_i, :stats))
@test occursin("Fp1", out) && occursin("rms", out) && !occursin("max_diff", out)
@test occursin("max_diff", capture(() -> info(e_i, :stats; full = true)))
# statistics of each channel in each epoch
s_b = info(e10, :stats; by = :both, df = true)
@test nrow(s_b) == 240 && s_b.epoch == repeat(1:10; inner = 24)
@test s_b.label == repeat(labels(e10), 10)
x = e10.data[3, :, 4]
r = s_b[(s_b.epoch .== 4) .& (s_b.ch .== 3), :][1, :]
@test r.mean ≈ mean(x) && r.sd ≈ std(x) && r.rms ≈ sqrt(mean(abs2, x))
@test [r.Q1, r.median, r.Q3] ≈ quantile(x, [0.25, 0.5, 0.75])
@test (r.min, r.max) == extrema(x) && r.range == maximum(x) - minimum(x)
@test r.skewness ≈ mean((x .- mean(x)) .^ 3) / mean((x .- mean(x)) .^ 2)^1.5
@test r.kurtosis ≈ mean((x .- mean(x)) .^ 4) / mean((x .- mean(x)) .^ 2)^2 - 3
@test r.mean_diff ≈ mean(abs.(diff(x))) && r.max_diff ≈ maximum(abs.(diff(x)))
i_eeg = findall(==("eeg"), e10.header.recording[:channel_type])
@test r.dev_mean ≈ mean(x) - mean(e10.data[i_eeg, :, 4])
@test reshape(s_b.sd, :, nepochs(e10)) ≈ dropdims(std(e10.data; dims = 2); dims = 2)
# of each epoch
s_e = info(e10, :stats; ch = "eeg", by = :epoch, df = true)
x = e10.data[i_eeg, :, :]
@test nrow(s_e) == 10 && names(s_e)[1:2] == ["epoch", "mean"]
@test s_e.mean[4] ≈ mean(x[:, :, 4]) && s_e.sd[4] ≈ std(x[:, :, 4])
@test s_e.max_diff[4] ≈ maximum(abs.(diff(x[:, :, 4]; dims = 2)))
@test s_e.dev_mean[4] ≈ mean(x[:, :, 4]) - mean(x)
# NaN: the other samples are used; differences are not calculated over the gaps
s_e = info(e_i, :stats; ch = "F4", by = :epoch, df = true)
x = e_i.data[4, :, findfirst(>(0), s_e.nan)]
@test sum(s_e.nan) == 5 && s_e.mean[findfirst(>(0), s_e.nan)] ≈ mean(filter(!isnan, x))
@test s_e.mean_diff[findfirst(>(0), s_e.nan)] ≈ mean(filter(!isnan, abs.(diff(x))))
@test_throws ArgumentError info(e10, :stats; by = :type)
@test_throws "only for :stats" info(e10, :data; by = :epoch)
df = info(e10, :data; df = true)
@test size(df) == (25600, 25)
@test names(df)[1:2] == ["time", "Fp1"]
@test df[!, :time] == e10.time_pts
@test df[2561, :Fp1] == e10.data[1, 1, 2]
@test info(e10, :data; ch = ["Fp1", "O2"], df = true) == df[!, ["time", "Fp1", "O2"]]
# history
out = capture(() -> info(e_i, :history))
@test occursin(". add_marker(obj;", out)

@info "Test: info(obj, data type)"
# averages
e_a = average_epochs(e_r)
out = capture(() -> info(e_a))
@test occursin("Data type: AVG (EEG)", out)
@test findfirst("\nAVG:\n", out)[1] < findfirst("\nEEG:\n", out)[1]
# (without the rejected epochs)
@test occursin("Conditions (epochs): x (3), y (5)", out)
# NIRS
nn = import_snirf(joinpath(testfiles_path, "nirs", "fnirs-test-snirf.snirf"))
out = capture(() -> info(nn, :nirs))
@test occursin("Signals: optical density: 72", out)
@test occursin("Wavelengths [nm]: 760, 850", out)
@test occursin("Sources: 24", out) && occursin("Detectors: 12", out)
@test occursin("Source-detector pairs: 36", out)
d_n = nirs_distance(nn).d[1:36]
@test occursin("Short pairs (< 15 mm): $(count(<(15), d_n))", out)
@test all(info(nn, :channels; df = true).location)
@test unique(info(nn, :channels; df = true)[!, "wavelength [nm]"]) == [760, 850]
nn.locs = nn.locs[1:0, :]
@test occursin("Distance: unknown", capture(() -> info(nn, :nirs)))
# MEG and EEG channels
n_m = import_fiff(joinpath(testfiles_path, "meg", "test_raw.fif"))
out = capture(() -> info(n_m, :meg))
@test occursin("Magnetometers: 102", out) && occursin("Gradiometers: 204, planar", out)
@test occursin("Head position: known", out)
@test occursin("SSP projections: PCA-v1, PCA-v2, PCA-v3", out)
@test occursin("Maxwell filtering: no", out)
@test occursin("Channels: 60", capture(() -> info(n_m, :eeg)))
# MEP
n_p = import_duomag(joinpath(testfiles_path, "mep", "mep-duomag.m"))
out = capture(() -> info(n_p, :mep))
@test occursin("Pulses: 19", out) && occursin("Intensity (pulses): 65% (19)", out)
@test occursin("Peaks in the markers: negative: 12, positive: 12", out)
# sensors, EDA, contacts of intracranial electrodes
for (d, t, s) in (
    ("sensors", "accel", "Accelerometer: ch-1, ch-2, ch-3 [m/s²]"),
    ("tpt", "accel", "Accelerometer: ch-1, ch-2, ch-3 [m/s²]"),
    ("eda", "eda", "Level: median 2, range 1 – 3"),
    ("seeg", "seeg", "Electrodes (contacts): LA: 2"),
)
    local o = create_object(; data_type = d)
    create_data!(o; data = repeat([1.0, 2, 3], 1, 100, 1), fs = 10, type = t)
    d == "seeg" && (o.header.recording[:label] = ["LA1", "LA2", "X"])
    @test occursin(s, capture(() -> info(o, Symbol(d))))
    @test capture(() -> @test isnothing(info(o))) != ""
end

@info "Test: anonymize!()"
eeg_tmp = deepcopy(eeg)
eeg_tmp.header.subject[:first_name] = "A"
anonymize!(eeg_tmp)
@test eeg_tmp.header.subject[:first_name] == ""
@test eeg_tmp.header.subject[:last_name] == ""
eeg_tmp.header.subject[:last_name] = "B"
e_tmp = anonymize(eeg_tmp)
@test e_tmp.header.subject[:last_name] == ""
@test eeg_tmp.header.subject[:last_name] == "B"

@info "Test: edit(obj, :header): copy"
e_tmp = edit(e10, :header; note = "x")
@test e_tmp.header.notes == "x"
@test e10.header.notes == ""
@test edit(e_tmp, :header; note = "").header.notes == ""
e_60 = edit(e10, :header; line_frequency = 60)
@test e_60.header.recording[:line_frequency] == 60 && e_60.header.notes == ""
@test_throws ArgumentError edit(e10, :header; line_frequency = 0)
@test_throws ArgumentError edit(e10, :header)
@test e_tmp.header.notes == "x"

@info "Test: time conversion values"
@test e2t(e10; ep = 2:3) == (10.0, 30 - 1 / 256)
@test_throws ArgumentError e2t(e10; ep = 11)
@test_throws ArgumentError t2s(-1, 256)
@test_throws ArgumentError s2t(1, 0)
m = DataFrame(
    :type => ["a"],
    :start => [257.0],
    :length => [256.0],
    :value => ["x"],
    :channel => [0],
)
@test markers_s2t(m; fs = 256)[1, :start] == 1.0
@test markers_s2t(m; fs = 256)[1, :length] == 1.0
@test m[1, :start] == 257.0

@info "Test: trtm() / apply() values"
@test trtm(e10; ch = "Fp1") == e10.data[1, :, :]'
r = apply(e10; ch = "Fp1", f = "mean(obj, dims=1)")
@test r[1, 1, 3] ≈ sum(e10.data[1, :, 3]) / 2560

@info "Test: ntapers() values"
# K = T × df - 1 (T: epoch duration)
@test ntapers(e10; df = 2) == 19
@test ntapers(e10; df = 0.1) == 1
@test_throws ArgumentError ntapers(e10; df = 200)

@info "Test: get_channel() values"
@test get_channel(e10; ch = "Fp2") == [2]
# indices in channel order
@test get_channel(e10; ch = ["Fp2", "Fp1"]) == [1, 2]
@test get_channel(e10; type = "ecg") ==
      labels(e10)[e10.header.recording[:channel_type] .== "ecg"]
@test_throws ArgumentError get_channel(e10; ch = "no_such_channel")

@info "Test: cwtfrq() values"
# frequencies within [0, fs / 2] (0: the averaging wavelet), ascending
f = cwtfrq(e10)
@test f[1] == 0
@test all(0 .< f[2:end] .<= 128)
@test issorted(f)

@info "Test: paired_labels() values"
@test paired_labels(["a", "b"]; unq = false) == ["a-a", "a-b", "b-a", "b-b"]
@test paired_labels(["a", "b"], ["c", "d"]) == ["a-c", "b-d"]

@info "Test: mni2tal() / tal2mni() round trips"
@test aff_tal2mni(aff_mni2tal([10.0, -20.0, 30.0])) ≈ [10.0, -20.0, 30.0]
@test tal2mni(mni2tal([10.0, -20.0, 30.0])) ≈ [10.0, -20.0, 30.0] atol = 1e-6
@test tal2mni(mni2tal([10.0, 20.0, -30.0])) ≈ [10.0, 20.0, -30.0] atol = 1e-6

@info "Test: MRI / SURFACE structures"
# 3D data: one volume; default affine: 1 mm voxels, unknown frame
mri = NA.MRI(rand(4, 5, 6))
@test size(mri.data) == (4, 5, 6, 1) && eltype(mri.data) == Float32
@test mri.frame === :unknown && voxel_size(mri) == [1.0, 1.0, 1.0] && isempty(mri.history)
aff_mri = [0 0 -2.0 90; 1.5 0 0 -126; 0 1.5 0 -72; 0 0 0 1]
mri = NA.MRI(
    rand(Int16, 4, 5, 6, 2);
    affine = aff_mri,
    frame = :ras,
    header = Dict{Symbol, Any}(:file_name => "t1.nii"),
)
@test size(mri.data) == (4, 5, 6, 2) && voxel_size(mri) ≈ [1.5, 1.5, 2.0]
@test occursin("4 × 5 × 6 voxels, 2 volumes", repr(MIME("text/plain"), mri))
@test occursin("t1.nii", repr(MIME("text/plain"), mri))
@test repr(mri) == "MRI(4 × 5 × 6 × 2, ras)"
# voxel indices ↔ mm (affine: k → -x, i → y, j → z)
@test vox2mm(mri, [0, 0, 0]) == [90.0, -126.0, -72.0]
@test vox2mm(mri, [1, 2, 3]) == [84.0, -124.5, -69.0]
@test mm2vox(mri, [84.0, -124.5, -69.0]) ≈ [1, 2, 3]
@test mm2vox(mri, [0, 0, 0]) ≈ [84, 48, 45]
ijk = [0 0 0; 1 2 3; 0.5 1.5 2.5]
@test vox2mm(mri, ijk) == reduce(vcat, (vox2mm(mri, r)' for r in eachrow(ijk)))
@test mm2vox(mri, vox2mm(mri, ijk)) ≈ ijk
@test_throws ArgumentError vox2mm(mri, [1, 2])
@test_throws ArgumentError mm2vox(mri, rand(2, 2))
@test_throws ArgumentError NA.MRI(rand(4, 5, 6); frame = :xyz)
@test_throws ArgumentError NA.MRI(rand(4, 5, 6); affine = zeros(4, 4))
@test_throws ArgumentError NA.MRI(rand(4, 5, 6); affine = [zeros(3, 4); 0 0 0 1])
@test_throws ArgumentError NA.MRI(rand(4, 5, 6); affine = rand(3, 3))
@test_throws ArgumentError NA.MRI(rand(0, 5, 6))
# tetrahedron
v_srf = [0.0 0 0; 1 0 0; 0 1 0; 0 0 1]
f_srf = [1 3 2; 1 2 4; 1 4 3; 2 3 4]
srf = NA.SURFACE(v_srf, f_srf; frame = :tkr)
@test size(srf.vertices) == (4, 3) && size(srf.faces) == (4, 3) && srf.frame === :tkr
@test repr(srf) == "SURFACE(4 vertices, 4 triangles, tkr)"
@test occursin("vertices: 4, triangles: 4", repr(MIME("text/plain"), srf))
@test isempty(srf.values) && occursin("values: none", repr(MIME("text/plain"), srf))
# per-vertex values: a vector is one component
srf = NA.SURFACE(
    v_srf,
    f_srf;
    values = Dict(:magnE => [1.0, 2, 3, 4], :E => rand(4, 3)),
)
@test size(srf.values[:magnE]) == (4, 1) && size(srf.values[:E]) == (4, 3)
@test occursin(
    "values: E (3 components), magnE (1 component)",
    repr(MIME("text/plain"), srf),
)
@test_throws ArgumentError NA.SURFACE(v_srf, f_srf; values = Dict(:x => rand(3)))
@test_throws ArgumentError NA.SURFACE(v_srf, f_srf; values = Dict(:x => rand(4, 0)))
@test_throws ArgumentError NA.SURFACE(v_srf, [1 2 5])
@test_throws ArgumentError NA.SURFACE(v_srf, [1 2])
@test_throws ArgumentError NA.SURFACE(v_srf[:, 1:2], f_srf)
@test_throws ArgumentError NA.SURFACE([v_srf; NaN 0 0], f_srf)
@test_throws ArgumentError NA.SURFACE(v_srf, f_srf; frame = :xyz)
# BEM: 3 nested tetrahedra (innermost first)
srf3 = [
    NA.SURFACE(
        (v_srf .- 0.25) .* s,
        f_srf;
        frame = :tkr,
        header = Dict{Symbol, Any}(:surface => n),
    ) for (s, n) in ((1, "inner_skull"), (2, "outer_skull"), (3, "scalp"))
]
bem = NA.BEM(srf3, [0.3, 0.006, 0.3])
@test length(bem.surfaces) == 3 && bem.frame === :tkr && bem.method === :linear
@test isempty(bem.solution) && repr(bem) == "BEM(3 layers, not solved, tkr)"
@test occursin(
    "outer_skull: 4 vertices, 4 triangles, σ = 0.006 S/m",
    repr(MIME("text/plain"), bem),
)
@test occursin("solution: not computed", repr(MIME("text/plain"), bem))
# solution: all vertices (linear) or all triangles (constant) of all surfaces
bem = NA.BEM(srf3, [0.3, 0.006, 0.3]; solution = rand(12, 12))
@test repr(bem) == "BEM(3 layers, solved, tkr)"
@test occursin("solution: 12 × 12 (linear collocation)", repr(MIME("text/plain"), bem))
@test NA.BEM(srf3[1:1], [0.3]; solution = rand(4, 4), method = :constant).method ===
      :constant
@test_throws ArgumentError NA.BEM(srf3, [0.3, 0.006, 0.3]; solution = rand(11, 11))
@test_throws ArgumentError NA.BEM(srf3, [0.3, 0.006, 0.3]; solution = fill(NaN, 12, 12))
@test_throws ArgumentError NA.BEM(srf3, [0.3, 0.006, 0.3]; method = :galerkin)
@test_throws ArgumentError NA.BEM(srf3, [0.3, 0.006])
@test_throws ArgumentError NA.BEM(srf3, [0.3, 0.0, 0.3])
@test_throws ArgumentError NA.BEM(NA.SURFACE[], Float64[])
# surfaces in different frames, open mesh, inconsistent orientation
@test_throws ArgumentError NA.BEM([srf3[1], NA.SURFACE(v_srf .* 2, f_srf)], [0.3, 0.3])
@test_throws ArgumentError NA.BEM([NA.SURFACE(v_srf, f_srf[1:3, :])], [0.3])
@test_throws ArgumentError NA.BEM([NA.SURFACE(v_srf, [f_srf[1:3, :]; 2 4 3])], [0.3])
# normals pointing inwards, surfaces not ordered innermost first
@test_throws ArgumentError NA.BEM([NA.SURFACE(v_srf, f_srf[:, [1, 3, 2]])], [0.3])
@test_throws ArgumentError NA.BEM(srf3[[2, 1, 3]], [0.3, 0.006, 0.3])

@info "Test: SOURCESPACE structure"
# two spaces: a surface (tetrahedron) and discrete points
p_src = [v_srf; 5.0 5 5; 6 6 6]
src = NA.SOURCESPACE(
    p_src, repeat([0.0 0 1], 6), [1, 1, 1, 1, 2, 2], [1, 2, 3, 4, 7, 9],
    [:lh, :discrete], [:surface, :discrete], [f_srf, zeros(Int64, 0, 3)],
    :tkr, Dict{Symbol, Any}(), String[],
)
@test repr(src) == "SOURCESPACE(6 sources, lh + discrete, tkr)"
@test occursin("discrete (discrete): 2 sources", repr(MIME("text/plain"), src))
mk_srcspace(;
    space = [1, 1, 1, 1, 2, 2],
    kind = [:surface, :discrete],
    tri = [f_srf, zeros(Int64, 0, 3)],
    frame = :tkr,
    nn = repeat([0.0 0 1], 6),
) =
    NA.SOURCESPACE(
        p_src,
        nn,
        space,
        [1, 2, 3, 4, 7, 9],
        [:lh, :discrete],
        kind,
        tri,
        frame,
        Dict{Symbol, Any}(),
        String[],
    )
@test_throws ArgumentError mk_srcspace(space = [1, 2, 1, 1, 2, 2])
@test_throws ArgumentError mk_srcspace(space = [1, 1, 1, 1, 1, 1])
@test_throws ArgumentError mk_srcspace(kind = [:surface, :grid])
@test_throws ArgumentError mk_srcspace(tri = [[1 2 5], zeros(Int64, 0, 3)])
@test_throws ArgumentError mk_srcspace(frame = :xyz)
@test_throws ArgumentError mk_srcspace(nn = zeros(5, 3))

@info "Test: FORWARD structure"
# fixed (1 column per source) and free (3 columns per source) orientation
fwd = NA.FORWARD(
    rand(3, 6),
    ["Fz", "Cz", "Pz"],
    fill("eeg", 3),
    src,
    :fixed,
    :tkr,
    Dict{Symbol, Any}(),
    String[],
)
@test repr(fwd) == "FORWARD(3 channels, 6 sources, fixed, tkr)"
@test NA.FORWARD(
    rand(3, 18),
    ["Fz", "Cz", "Pz"],
    fill("eeg", 3),
    src,
    :free,
    :tkr,
    Dict{Symbol, Any}(),
    String[],
).orientation === :free
@test_throws ArgumentError NA.FORWARD(
    rand(3, 6),
    ["Fz", "Cz", "Pz"],
    fill("eeg", 3),
    src,
    :free,
    :tkr,
    Dict{Symbol, Any}(),
    String[],
)
@test_throws ArgumentError NA.FORWARD(
    rand(3, 6),
    ["Fz", "Cz"],
    fill("eeg", 3),
    src,
    :fixed,
    :tkr,
    Dict{Symbol, Any}(),
    String[],
)
@test_throws ArgumentError NA.FORWARD(
    rand(3, 6),
    ["Fz", "Cz", "Pz"],
    fill("eeg", 3),
    src,
    :rotating,
    :tkr,
    Dict{Symbol, Any}(),
    String[],
)
@test_throws ArgumentError NA.FORWARD(
    rand(3, 6),
    ["Fz", "Cz", "Pz"],
    fill("eeg", 3),
    src,
    :fixed,
    :head,
    Dict{Symbol, Any}(),
    String[],
)
@test_throws ArgumentError NA.FORWARD(
    fill(NaN, 3, 6),
    ["Fz", "Cz", "Pz"],
    fill("eeg", 3),
    src,
    :fixed,
    :tkr,
    Dict{Symbol, Any}(),
    String[],
)

@info "Test: SOURCEESTIMATE structure"
# scalar (sources × time points) and vector (sources × 3 × time points)
t_stc = [-0.1, 0.0, 0.1, 0.2]
stc = NA.SOURCEESTIMATE(rand(6, 4), src, t_stc; measure = :current, units = "nAm")
@test size(stc.data) == (6, 1, 4) && stc.time == t_stc && stc.units == "nAm"
@test repr(stc) == "SOURCEESTIMATE(6 sources, 4 time points, scalar, current)"
@test occursin("time points: 4 (-0.1–0.2 s)", repr(MIME("text/plain"), stc))
@test occursin("measure: current (nAm)", repr(MIME("text/plain"), stc))
stc = NA.SOURCEESTIMATE(rand(6, 3, 1), src, [0.1])
@test repr(stc) == "SOURCEESTIMATE(6 sources, 1 time point, vector, unknown)"
@test occursin("vector (x, y, z)", repr(MIME("text/plain"), stc))
@test_throws ArgumentError NA.SOURCEESTIMATE(rand(5, 4), src, t_stc)
@test_throws ArgumentError NA.SOURCEESTIMATE(rand(6, 2, 4), src, t_stc)
@test_throws ArgumentError NA.SOURCEESTIMATE(rand(6, 3), src, t_stc)
@test_throws ArgumentError NA.SOURCEESTIMATE(rand(6, 4), src, [0.0, 0.1, 0.1, 0.2])
@test_throws ArgumentError NA.SOURCEESTIMATE(fill(NaN, 6, 4), src, t_stc)
@test_throws ArgumentError NA.SOURCEESTIMATE(rand(6, 4), src, t_stc; measure = :lcmv)
@test_throws ArgumentError NA.SOURCEESTIMATE(rand(6), src, [0.0])

@info "Test: coregister(), coreg_error()"
# synthetic digitization with a known head → MRI transform: points on the scalp of the sample
# subject (upper part) and the MRI landmarks, moved to a "head" frame
scalp = import_surf(joinpath(testfiles_path, "mesh", "sample-outer_skin.surf"); tkr = true)
lm = import_landmarks(joinpath(testfiles_path, "mesh", "sample-fiducials.fif"))
rz(a) = [cosd(a) -sind(a) 0; sind(a) cosd(a) 0; 0 0 1]
rx(a) = [1 0 0; 0 cosd(a) -sind(a); 0 sind(a) cosd(a)]
T_true = [rz(6) * rx(-4) [2.0, -3.0, 25.0]; 0 0 0 1]
up = findall(>(lm.z[2] - 30), scalp.vertices[:, 3])[1:12:end]
mri_pts = [Matrix(lm[:, [:x, :y, :z]]); scalp.vertices[up, :]]
head_pts = NA._apply_transform(inv(T_true), mri_pts)
dig_syn = DataFrame(
    :label => [lm.label; "extra_" .* string.(1:length(up))],
    :kind => [fill("cardinal", 3); fill("extra", length(up))],
    :x => head_pts[:, 1], :y => head_pts[:, 2], :z => head_pts[:, 3],
)
DataFrames.metadata!(dig_syn, "frame", :head; style = :note)
moved(T) =
    maximum(NA.LinearAlgebra.norm.(eachrow(NA._apply_transform(T, head_pts) .- mri_pts)))
T = coregister(scalp, lm, dig_syn)
@test moved(T) < 0.5
@test T == coregister(scalp, lm, dig_syn; fid_match = :matched)
@test moved(coregister(scalp, lm, dig_syn; fid_match = :nearest)) < 3
e = coreg_error(scalp, dig_syn, T; kinds = ["extra"])
@test DataFrames.nrow(e) == length(up) && maximum(e.distance) < 0.5
# scaling: head 5% smaller
dig_s = copy(dig_syn)
dig_s[!, :x] .*= 0.95;
dig_s[!, :y] .*= 0.95;
dig_s[!, :z] .*= 0.95
DataFrames.metadata!(dig_s, "frame", :head; style = :note)
Ts = coregister(scalp, lm, dig_s; fid_match = :matched, scale = true)
@test NA.LinearAlgebra.det(Ts[1:3, 1:3])^(1 / 3) ≈ 1 / 0.95 atol = 0.01
# outliers omitted
dig_o = copy(dig_syn)
dig_o[4, :z] += 30
DataFrames.metadata!(dig_o, "frame", :head; style = :note)
@test moved(coregister(scalp, lm, dig_o; fid_match = :matched, omit = 5)) < 0.5
@test_throws ArgumentError coregister(scalp, lm, dig_syn; fid_match = :closest)
@test_throws ArgumentError coregister(scalp, lm, dig_syn[1:4, :])
@test_throws ArgumentError coregister(scalp, lm, dig_syn[2:end, :])
@test_throws ArgumentError coreg_error(scalp, dig_syn, zeros(4, 4))

@info "Test: locs_project()"
# template montage (standard_1020.elc) in the head frame of its landmarks → MRI of the sample
# subject (landmarks of the MRI), projected onto the scalp
locs_elc = import_locs(joinpath(testfiles_path, "mesh", "standard_1020.elc"))
lm_elc = import_landmarks(joinpath(testfiles_path, "mesh", "standard_1020.elc"))
# EEGLAB fiducials (channels without data): by labels or, unlabelled, by positions;
# EEGLAB coordinates (x: nose, y: left) → x: right, y: nose; unit guessed (m, cm → mm)
set_fid(l, p) = (; label = l, type = "FID", pos = p)
sl, sp, sf = NA._set_landmarks([set_fid("FidT10", [0.0, -0.08, 0.0]),
    set_fid("FidNz", [0.1, 0.0, 0.0]), set_fid("FidT9", [0.0, 0.08, 0.0])])
@test sl == ["nasion", "lpa", "rpa"] && sf === :unknown
@test sp ≈ [0 100 0; -80 0 0; 80 0 0]
sl, sp, _ = NA._set_landmarks([set_fid("E130", [10.356, 0.0, -2.694]),
    set_fid("E131", [0.046, 6.712, -3.712]), set_fid("E132", [0.046, -6.712, -3.712])])
@test sl == ["nasion", "lpa", "rpa"] && sp[1, :] ≈ [0, 103.56, -26.94] && sp[2, 1] < 0
@test isempty(
    first(NA._set_landmarks([(; label = "A1", type = "EEG", pos = [0.0, 8.0, 0.0])])),
)
@test_throws ArgumentError import_landmarks(
    joinpath(testfiles_path, "bids", "ds004504",
        "sub-001", "eeg", "sub-001_task-eyesclosed_eeg.set"),
)
locs_h = locs_transform(locs_elc, head_frame(lm_elc))
T_tm = inv(head_frame(lm))
adj = NA._coreg_adjacency(scalp)
for m in (:closest, :radial)
    lp = locs_project(locs_h, scalp, T_tm; method = m)
    p_mri = NA._apply_transform(T_tm, Matrix(lp[:, [:loc_x, :loc_y, :loc_z]]))
    @test maximum(NA._coreg_dist(p_mri, scalp, adj)) < 1e-6
    @test DataFrames.nrow(lp) == DataFrames.nrow(locs_h) && lp.label == locs_h.label
end
# radial projection keeps the direction from the center of the scalp
c = vec(sum(scalp.vertices; dims = 1)) ./ size(scalp.vertices, 1)
p0 = NA._apply_transform(T_tm, Matrix(locs_h[:, [:loc_x, :loc_y, :loc_z]]))
p1 = NA._apply_transform(
    T_tm,
    Matrix(
        locs_project(locs_h, scalp, T_tm; method = :radial)[:, [:loc_x, :loc_y, :loc_z]],
    ),
)
@test all(
    i ->
        NA.LinearAlgebra.normalize(p0[i, :] .- c) ≈
        NA.LinearAlgebra.normalize(p1[i, :] .- c),
    axes(p0, 1),
)
# selected channels only
lp = locs_project(locs_h, scalp, T_tm; labels = ["Cz"])
@test lp[lp.label .!= "Cz", :loc_x] == locs_h[locs_h.label .!= "Cz", :loc_x]
@test_throws ArgumentError locs_project(locs_h, scalp, T_tm; method = :normal)
@test_throws ArgumentError locs_project(locs_h, scalp, T_tm; labels = ["X1"])

@info "Test: source_space(), source_space_volume()"
# fsaverage3 (642 vertices per hemisphere; reference: mne.setup_source_space, MNE 1.13)
fs3 = joinpath(testfiles_path, "mesh", "fsaverage3")
src = source_space(fs3; spacing = "oct4")
@test count(==(1), src.space) == 258 && count(==(2), src.space) == 258 &&
      src.spaces == [:lh, :rh]
@test src.vertices[1:6] == [1, 2, 10, 12, 14, 17] &&
      src.vertices[(end - 2):end] == [635, 641, 642]
@test src.pos[1, :] ≈ [-36.7855, -18.6004, 64.8213] atol = 1e-3
@test src.normals[1, :] ≈ [-0.631497, -0.27111, 0.726437] atol = 1e-5
@test size(src.triangles[1]) == (512, 3) && src.frame === :tkr
src = source_space(fs3; spacing = "oct3")
@test count(==(1), src.space) == 66 && src.vertices[1:6] == [1, 2, 10, 12, 24, 30]
@test source_space(fs3; spacing = "ico2").vertices[1:162] == 1:162
@test length(source_space(fs3; spacing = "all").vertices) == 1284
@test_throws ArgumentError source_space(fs3; spacing = "oct9")
@test_throws ArgumentError source_space(fs3; spacing = "5mm")
@test_throws ArgumentError source_space(mktempdir())
# grid inside the inner skull of the sample subject (320 triangles; reference:
# mne.setup_volume_source_space(pos = 10.0, bem = "sample-320-bem.fif"))
bem320 = import_bem(joinpath(testfiles_path, "mesh", "sample-320-bem.fif"))
vol = source_space_volume(bem320; pos = 10, mindist = 5)
@test length(vol.vertices) == 1494 && vol.vertices[1:5] == [606, 607, 608, 609, 610]
@test vol.pos[1, :] ≈ [-20.0, -50.0, -30.0] &&
      vol.header[:spaces][1][:shape] == [15, 18, 17]
@test vol.header[:spaces][1][:vox2mm][1:3, 4] == [-70.0, -90.0, -50.0] &&
      vol.kind == [:volume]
@test length(source_space_volume(bem320; pos = 10, mindist = 0, exclude = 30).vertices) ==
      1418
@test_throws ArgumentError source_space_volume(bem320; pos = 0)

@info "Test: NOISECOV structure"
nc = NA.NOISECOV([2.0 0.5; 0.5 1.0], ["Fz", "Cz"], ["eeg", "eeg"]; nfree = 99)
@test nc.units == ["μV", "μV"] && nc.method === :unknown && nc.shrinkage == 0
@test repr(nc) == "NOISECOV(2 channels, unknown, nfree = 99)"
@test occursin("channels: 2 (eeg 2)", repr(MIME("text/plain"), nc))
@test_throws ArgumentError NA.NOISECOV([2.0 0.5; 0.4 1.0], ["Fz", "Cz"], ["eeg", "eeg"])
@test_throws ArgumentError NA.NOISECOV([2.0 0.5; 0.5 1.0], ["Fz", "Fz"], ["eeg", "eeg"])
@test_throws ArgumentError NA.NOISECOV(ones(3, 3), ["Fz", "Cz"], ["eeg", "eeg"])
@test_throws ArgumentError NA.NOISECOV([2.0 0.5; 0.5 1.0], ["Fz", "Cz"], ["eeg"])

@info "Test: head_frame()"
# axes: x from LPA through RPA, y through the nasion, origin on the LPA–RPA line
T = head_frame([10.0, 90, 5], [-70.0, 0, 0], [80.0, 0, 0])
@test T[1:3, 1:3]' * T[1:3, 1:3] ≈ NA.LinearAlgebra.I(3) &&
      NA.LinearAlgebra.det(T[1:3, 1:3]) ≈ 1
@test T * [10.0, 90, 5, 1] ≈ [0, sqrt(90^2 + 5^2), 0, 1]
@test T * [-70.0, 0, 0, 1] ≈ [-80, 0, 0, 1] && T * [80.0, 0, 0, 1] ≈ [70, 0, 0, 1]
@test_throws ArgumentError head_frame([0.0, 90, 0], [10.0, 0, 0], [10.0, 0, 0])
@test_throws ArgumentError head_frame([30.0, 0, 0], [-70.0, 0, 0], [80.0, 0, 0])
@test_throws ArgumentError head_frame([0.0, 90], [-70.0, 0, 0], [80.0, 0, 0])
# fsaverage: inverse = head → MRI transform of MNE-Python (fsaverage-trans.fif, mm)
lm = import_landmarks(joinpath(testfiles_path, "mesh", "fsaverage-fiducials.fif"))
T = head_frame(lm)
@test inv(T) ≈ [
    0.9999938 -0.00355761 -0.00000057 1.87336
    0.00355187 0.99838907 -0.05662654 -28.79576
    0.00020204 0.05662593 0.99839538 -41.2941
    0 0 0 1
] atol = 1e-4
lm_h = landmarks_transform(lm, T)
@test landmarks_frame(lm_h) === :head && landmarks_frame(lm) === :tkr
@test abs(lm_h.x[1]) < 1e-9 && abs(lm_h.z[1]) < 1e-9 && lm_h.y[1] > 0
@test all(<(1e-9), abs.([lm_h.y[2], lm_h.z[2], lm_h.y[3], lm_h.z[3]]))
@test_throws ArgumentError head_frame(lm[2:3, :])
# surface: rigid transform (distances kept), frame set, history
sk = import_surf(joinpath(testfiles_path, "mesh", "outer_skin.surf"); tkr = true)
sk_h = surface_transform(sk, T)
@test sk_h.frame === :head && sk.frame === :tkr && length(sk_h.history) == 1
@test NA.LinearAlgebra.norm(sk_h.vertices[1, :] - sk_h.vertices[2, :]) ≈
      NA.LinearAlgebra.norm(sk.vertices[1, :] - sk.vertices[2, :])
@test NA._mesh_signed_volume(sk_h.vertices, sk_h.faces) ≈
      NA._mesh_signed_volume(sk.vertices, sk.faces)
@test_throws ArgumentError surface_transform(sk, T; frame = :xyz)
@test_throws ArgumentError surface_transform(sk, T[1:3, :])
@test_throws ArgumentError surface_transform(sk, [-1.0 0 0 0; 0 1 0 0; 0 0 1 0; 0 0 0 1])
# standard 10-20 montage on the Colin27 BEM (MNI): electrodes on the scalp in the head frame
locs = import_locs(joinpath(testfiles_path, "mesh", "standard_1020.elc"))
lm = import_landmarks(joinpath(testfiles_path, "mesh", "standard_1020.elc"); frame = :mni)
T = head_frame(lm)
locs_h = locs_transform(locs, T)
@test locs_h[locs_h.label .== "Nz", [:loc_x, :loc_z]] |> Matrix |> vec ≈ [0, 0] atol = 1e-9
@test locs_h[locs_h.label .== "LPA", :loc_x][1] < 0 <
      locs_h[locs_h.label .== "RPA", :loc_x][1]
# spherical and polar coordinates follow the Cartesian ones
@test Matrix(locs_h[:, 2:end]) ≈
      Matrix(edit(locs_h, :convert; from = :cart, to = [:sph, :pol])[:, 2:end])
sk = surface_transform(
    import_ft_surf(joinpath(testfiles_path, "mesh", "standard_bem.mat"); frame = :mni)[1],
    T,
)
d = [
    minimum(sum(abs2, sk.vertices .- [r.loc_x r.loc_y r.loc_z]; dims = 2)) for
    r in eachrow(locs_h)
]
@test NA.median(sqrt.(d)) < 10
# unit of the locations kept (cm → cm)
locs_cm = locs_transform(edit(locs, :scale; r = 0.1), T; unit = "cm")
@test Matrix(locs_cm[:, [:loc_x, :loc_y, :loc_z]]) ≈
      Matrix(locs_h[:, [:loc_x, :loc_y, :loc_z]]) ./ 10
locs_tmp = deepcopy(locs)
locs_transform!(locs_tmp, T)
@test locs_tmp == locs_h
@test_throws ArgumentError locs_transform(locs, T; unit = "km")
# channels without a position (0, 0, 0) are not moved
locs_0 = deepcopy(locs)
locs_0[1, [:loc_x, :loc_y, :loc_z]] .= 0.0
locs_0h = locs_transform(locs_0, T)
@test collect(locs_0h[1, [:loc_x, :loc_y, :loc_z]]) == zeros(3)
@test locs_0h[2:end, :loc_x] ≈ locs_h[2:end, :loc_x]
@test_throws ArgumentError locs_transform(locs, zeros(4, 4))
# NEURO: unit of the locations kept, coordinate system set
eeg_l = load_locs(eeg; file_name = joinpath(testfiles_path, "mesh", "standard_1020.elc"))
eeg_h = locs_transform(eeg_l, T)
@test locs_coord(eeg_h).system == "CapTrak" &&
      locs_coord(eeg_h).unit == locs_coord(eeg_l).unit
@test eeg_h.locs == locs_transform(eeg_l.locs, T; unit = locs_coord(eeg_l).unit)
@test eeg_h.history[end] != eeg_l.history[end]

@info "Test: locs_head_frame()"
f_fif = joinpath(testfiles_path, "meg", "test_raw.fif")
meg_f = import_fiff(f_fif)
# center subtracted by import_fiff(): the head sphere (MEG with the device → head transform)
@test meg_f.header.recording[:locs_origin] ≈ meg_f.header.recording[:head_origin]
meg_fh = locs_head_frame(meg_f)
@test locs_coord(meg_fh).system == "CapTrak" && locs_coord(meg_fh).unit == "m"
@test !haskey(meg_fh.header.recording, :locs_origin)
@test haskey(meg_f.header.recording, :locs_origin)
o_f = meg_f.header.recording[:locs_origin]
# channels with a position are shifted, channels without a position (0, 0, 0) stay
xyz_f = Matrix(meg_f.locs[:, [:loc_x, :loc_y, :loc_z]])
has_p = [!all(iszero, r) for r in eachrow(xyz_f)]
@test !all(has_p)
@test Matrix(meg_fh.locs[has_p, [:loc_x, :loc_y, :loc_z]]) ≈ xyz_f[has_p, :] .+ o_f' atol =
    1e-9
@test all(iszero, Matrix(meg_fh.locs[.!has_p, [:loc_x, :loc_y, :loc_z]]))
@test Matrix(meg_fh.locs[:, 2:end]) ≈
      Matrix(edit(meg_fh.locs, :convert; from = :cart, to = [:sph, :pol])[:, 2:end])
# EEG electrodes: positions of the file (head frame, m)
fif_f, _, _ = NA.load_fiff(f_fif; read_data = false)
mi_f = fif_f[:meas_info]
lab_f = NA._fiff_labels(mi_f)
i_f = findfirst(==("EEG 001"), lab_f)
@test collect(
    meg_fh.locs[meg_fh.locs.label .== "EEG 001", [:loc_x, :loc_y, :loc_z]][1, :],
) ≈
      mi_f[:ch_info][i_f].loc[1:3] atol = 1e-6
# in the head frame of the digitized landmarks: the nasion lies in front of the EEG electrodes
lm_f = import_landmarks(f_fif)
@test landmarks_frame(lm_f) === :head
eeg_fh = meg_fh.locs[startswith.(meg_fh.locs.label, "EEG"), :]
@test lm_f[lm_f.label .== "nasion", :y][1] > 1000 * NA.median(eeg_fh.loc_y)
# in-place, once only
meg_tmp = deepcopy(meg_f)
locs_head_frame!(meg_tmp)
@test meg_tmp.locs == meg_fh.locs
@test_throws ArgumentError locs_head_frame!(meg_tmp)
# locations changed since the import
meg_tmp = deepcopy(meg_f)
meg_tmp.locs.loc_x .+= 0.05
@test_throws ArgumentError locs_head_frame(meg_tmp)
# MEG sensors in the device frame (no device → head transform), other formats
@test !haskey(
    import_fiff(joinpath(testfiles_path, "meg", "empty_room_raw.fif")).header.recording,
    :locs_origin,
)
@test_throws ArgumentError locs_head_frame(eeg)

@info "Test: merge_surfaces()"
t_v = [0.0 0 0; 1 0 0; 0 1 0; 0 0 1]
t_f = [1 3 2; 1 2 4; 1 4 3; 2 3 4]
s1 = NA.SURFACE(t_v, t_f; values = Dict(:a => [1.0, 2, 3, 4], :b => ones(4)),
    frame = :tkr, header = Dict{Symbol, Any}(:file_name => "s1"))
s2 = NA.SURFACE(t_v .+ 5, t_f; values = Dict(:a => [5.0, 6, 7, 8], :b => ones(4, 3)),
    frame = :tkr)
s3 = NA.SURFACE(t_v .+ 10, t_f; frame = :tkr)
ms = merge_surfaces(s1, s2)
@test size(ms.vertices) == (8, 3) && ms.vertices[5:8, :] == t_v .+ 5
@test ms.faces == [t_f; t_f .+ 4] && ms.frame === :tkr
# values: in all surfaces with the same number of components
@test vec(ms.values[:a]) == 1:8 && !haskey(ms.values, :b)
@test ms.header[:vertices] == [1:4, 5:8] && ms.header[:surfaces][1][:file_name] == "s1"
@test vec(ms.values[:a])[ms.header[:vertices][2]] == [5, 6, 7, 8]
@test ms.history == ["merge_surfaces(2 surfaces)"]
ms = merge_surfaces([s1, s2, s3])
@test size(ms.faces, 1) == 12 && isempty(ms.values) && ms.header[:vertices][3] == 9:12
@test NA._mesh_signed_volume(ms.vertices, ms.faces) ≈ 3 / 6
# the inputs are not changed
@test s1.faces == t_f && s2.vertices == t_v .+ 5
@test_throws ArgumentError merge_surfaces(s1)
@test_throws ArgumentError merge_surfaces(s1, NA.SURFACE(t_v, t_f; frame = :ras))
# inflated hemispheres side by side (right: the left one mirrored)
lh_i = import_inflated(joinpath(testfiles_path, "mesh", "lh.inflated"))
rh_i = deepcopy(lh_i)
rh_i.vertices[:, 1] .*= -1
rh_i.faces = rh_i.faces[:, [1, 3, 2]]
hm = merge_surfaces(lh_i, rh_i)
@test size(hm.vertices, 1) == 2 * 163842 && size(hm.faces, 1) == 2 * 327680
@test sort(collect(keys(hm.values))) == [:curv, :sulc]
@test maximum(hm.vertices[hm.header[:vertices][1], 1]) <= 0 <=
      minimum(hm.vertices[hm.header[:vertices][2], 1])
@test !haskey(hm.header, :regions)
# atlas labels: the regions are kept (the same atlas: the same regions, labels not changed)
annot_f = joinpath(testfiles_path, "mesh", "fsaverage3", "label", "lh.aparc")
sa1 = import_surf(
    joinpath(testfiles_path, "mesh", "fsaverage3", "surf", "lh.white");
    tkr = true,
)
sa2 = deepcopy(sa1)
sa3 = deepcopy(sa1)
surface_annot!(sa1, "$annot_f.annot")
surface_annot!(sa2, "$annot_f.annot")
sm = merge_surfaces(sa1, sa2)
sm_reg = sm.header[:regions][:aparc]
@test sm_reg[:, [:name, :r, :g, :b]] == sa1.header[:regions][:aparc][:, [:name, :r, :g, :b]]
@test sm_reg.n == 2 .* sa1.header[:regions][:aparc].n
@test sm.values[:aparc] == [sa1.values[:aparc]; sa2.values[:aparc]]
# different tables of regions: labels renumbered, each vertex keeps its region (0: no region)
surface_annot!(sa3, "$annot_f.a2009s.annot")
sa3.values[:aparc][1] = 0
sm = merge_surfaces(sa1, sa3)
sm_reg = sm.header[:regions][:aparc]
sm_lab = Int64.(vec(sm.values[:aparc]))
@test sm_lab[643] == 0
@test sm_reg.name[sm_lab[1:642]] ==
      sa1.header[:regions][:aparc].name[Int64.(vec(sa1.values[:aparc]))]
@test sm_reg.name[sm_lab[644:end]] ==
      sa3.header[:regions][:aparc].name[Int64.(sa3.values[:aparc][2:end])]
# merged surfaces can be merged again; the inputs are not changed
@test DataFrames.nrow(merge_surfaces(sm, sa1).header[:regions][:aparc]) ==
      DataFrames.nrow(sm_reg)
@test sa2.header[:regions][:aparc].n == sa1.header[:regions][:aparc].n
# labels only in some surfaces
sa3.header[:regions] = Dict{Symbol, DataFrame}()
@test !haskey(merge_surfaces(sa1, sa3).header, :regions)

@info "Test: stc_surface()"
# MNE-Python test source estimate (NEURO-testing-data); full surfaces: all sources of the test
# source space with their triangles (left: 12 of 18 vertices with values, right: all 18)
src_t = import_src(joinpath(testfiles_path, "mesh", "mne-test-surf-src.fif"))
stc_t = import_stc(
    joinpath(testfiles_path, "mesh", "mne-test-lh.stc"),
    src_t;
    measure = :current,
    units = "A·m",
)
srf_t = [
    NA.SURFACE(src_t.pos[src_t.space .== h, :], src_t.triangles[h]; frame = src_t.frame) for h = 1:2
]
lh_s = findall(==(1), stc_t.src.space)
v_lh = stc_t.src.vertices[lh_s]
# 0 steps: values at the sources only
s0 = stc_surface(stc_t, srf_t[1]; space = :lh, smooth = 0)
@test s0.values[:stc][v_lh, 1] == stc_t.data[lh_s, 1, 1]
@test all(iszero, s0.values[:stc][setdiff(1:18, v_lh), 1])
@test s0.header[:stc][:space] === :lh && s0.header[:stc][:time] ≈ -0.1
@test s0.history[end] == "stc_surface(STC, SURFACE; space=:lh, t=1, smooth=0, name=:stc)"
@test !haskey(srf_t[1].values, :stc)
# 1 step: mean of the neighbors with values (the vertex included), as MNE-Python
s1 = stc_surface(stc_t, srf_t[1]; space = :lh, smooth = 1, t = 2)
x = zeros(18);
has = falses(18)
x[v_lh] = stc_t.data[lh_s, 1, 2];
has[v_lh] .= true
nb = [Set{Int}([i]) for i = 1:18]
for f in eachrow(srf_t[1].faces), a in f, b in f
    push!(nb[a], b)
end
for i = 1:18
    local n
    n = [j for j in nb[i] if has[j]]
    @test s1.values[:stc][i, 1] ≈ (isempty(n) ? 0.0 : sum(x[n]) / length(n))
end
# nearest source: sources keep their values, all vertices get the value of a source
sn = stc_surface(stc_t, srf_t[1]; space = :lh, smooth = :nearest)
@test sn.values[:stc][v_lh, 1] == stc_t.data[lh_s, 1, 1]
@test all(in(stc_t.data[lh_s, 1, 1]), sn.values[:stc][:, 1])
# right hemisphere: all vertices are sources, smoothing keeps them
@test stc_surface(stc_t, srf_t[2]; space = :rh, smooth = :nearest).values[:stc][:, 1] ≈
      stc_t.data[stc_t.src.space .== 2, 1, 1]
# both hemispheres; the space from the hemisphere of the surface
ss = stc_surface(stc_t, srf_t; t = 3, name = :x)
@test length(ss) == 2 && [s.header[:stc][:space] for s in ss] == [:lh, :rh] &&
      size(ss[2].values[:x]) == (18, 1)
srf_h = deepcopy(srf_t[2]);
srf_h.header[:hemisphere] = "rh"
@test stc_surface(stc_t, srf_h; smooth = 0).values[:stc][:, 1] ==
      stc_t.data[stc_t.src.space .== 2, 1, 1]
# vector source estimate: components smoothed separately
stc_v = NA.SOURCEESTIMATE(
    cat(stc_t.data, 2 .* stc_t.data, -stc_t.data; dims = 2),
    stc_t.src,
    stc_t.time,
)
sv = stc_surface(stc_v, srf_t[1]; space = :lh, smooth = 2)
@test size(sv.values[:stc]) == (18, 3) && sv.values[:stc][:, 2] ≈ 2 .* sv.values[:stc][:, 1]
@test_throws ArgumentError stc_surface(stc_t, srf_t[1])                          # space not known
@test_throws ArgumentError stc_surface(stc_t, srf_t[1]; space = :vol)
@test_throws ArgumentError stc_surface(stc_t, srf_t[1]; space = :lh, t = 6)
@test_throws ArgumentError stc_surface(stc_t, srf_t[1]; space = :lh, smooth = -1)
@test_throws ArgumentError stc_surface(stc_t, srf_t[1]; space = :lh, smooth = :linear)
@test_throws ArgumentError stc_surface(stc_t, srf_t[1:1])                        # one surface per space
@test_throws ArgumentError stc_surface(
    stc_t,
    NA.SURFACE(srf_t[1].vertices[1:4, :], [1 2 3; 1 3 4; 1 4 2; 2 4 3]);
    space = :lh,
)
vsrc_t = import_src(joinpath(testfiles_path, "mesh", "mne-test-vol-src.fif"))
vstc_t = import_stc(joinpath(testfiles_path, "mesh", "mne-test-vl.stc"), vsrc_t)
@test_throws ArgumentError stc_surface(vstc_t, srf_t[1])                         # no cortical space

@info "Test: scalp_surface()"
# synthetic head: ellipsoid (semi-axes 30, 25, 20 voxels) with a dark cavity inside and a
# separate small bright blob; 1.5 mm voxels, x axis flipped (affine determinant < 0)
g = [(i, j, k) for i = 0:79, j = 0:69, k = 0:59]
ell = [((i - 40) / 30)^2 + ((j - 35) / 25)^2 + ((k - 30) / 20)^2 <= 1 for (i, j, k) in g]
cav = [(i - 40)^2 + (j - 35)^2 + (k - 30)^2 <= 8^2 for (i, j, k) in g]
blob = [(i - 74)^2 + (j - 5)^2 + (k - 5)^2 <= 3^2 for (i, j, k) in g]
vol = 100.0 .* (ell .& .!cav) .+ 100.0 .* blob
aff_s = [-1.5 0 0 60; 0 1.5 0 -50; 0 0 1.5 -40; 0 0 0 1]
mri = NA.MRI(vol; affine = aff_s, frame = :ras)
srf = scalp_surface(mri; step = 1)
@test srf.frame === :ras && srf.header[:surface] == "scalp" && srf.header[:threshold] ≈ 10
# one closed surface (no cavity, no blob): every edge in two triangles in opposite
# directions, Euler characteristic 2
edg = [(t[i], t[mod1(i + 1, 3)]) for t in eachrow(srf.faces) for i = 1:3]
@test allunique(edg) && Set(reverse.(edg)) == Set(edg)
@test size(srf.vertices, 1) - length(edg) ÷ 2 + size(srf.faces, 1) == 2
# outward normals and the volume of the ellipsoid (mm³)
sv = sum(eachrow(srf.faces)) do t
    a, b, c = (srf.vertices[k, :] for k in t)
    return NA.LinearAlgebra.dot(a, NA.LinearAlgebra.cross(b, c)) / 6
end
@test sv ≈ 4 / 3 * pi * (30 * 25 * 20) * 1.5^3 rtol = 0.05
# extent along x (mm): 2 × 30 voxels × 1.5 mm
@test maximum(srf.vertices[:, 1]) - minimum(srf.vertices[:, 1]) ≈ 90 atol = 3
# coarser grid: fewer triangles, same volume
srf2 = scalp_surface(mri; step = 2, smooth = 0)
@test size(srf2.faces, 1) < size(srf.faces, 1) / 2 && srf2.header[:step] == 2
@test_throws ArgumentError scalp_surface(mri; volume = 2)
@test_throws ArgumentError scalp_surface(mri; step = 0)
@test_throws ArgumentError scalp_surface(mri; threshold = 1000)

@info "Test: vsearch() vs findmin()"
let rng = NA.Random.Xoshiro(1), y = [-1.0, 0.0, 0.5, 2.25, 3.0, 7.0, 99.0]
    # sorted, sorted with repeated values, unsorted; ties: the first index
    for x in (
        collect(0.0:0.5:20.0),
        sort(round.(5 .* rand(rng, 40); digits = 1)),
        5 .* rand(rng, 40),
    )
        ref = [findmin(abs.(x .- v)) for v in y]
        @test vsearch(y, x) == last.(ref)
        i, d = vsearch(y, x; acc = true)
        @test i == last.(ref) && d ≈ first.(ref)
    end
end

@info "Test: perm_cmp() vs direct calculation"
let rng = NA.Random.Xoshiro(1), a = randn(rng, 4, 5, 6), b = randn(rng, 4, 5, 6) .+ 0.5
    r = perm_cmp(a, b; perm_n = 50, rng = NA.Random.Xoshiro(2))
    ab, rg = cat(a, b; dims = 3), NA.Random.Xoshiro(2)
    m = map(1:50) do _
        i = NA.StatsBase.sample(rg, 1:12, 12; replace = false)
        return NA.mean(ab[:, :, i[7:12]]; dims = 3) .- NA.mean(ab[:, :, i[1:6]]; dims = 3)
    end
    M = cat(m...; dims = 3)
    df = NA.mean(b; dims = 3) .- NA.mean(a; dims = 3)
    @test r.zmap ≈ ((df .- NA.mean(M; dims = 3)) ./ NA.std(M; dims = 3))[:, :, 1]
end

@info "Test: _point_inside(), _vertex_dist()"
let v = [0.0 0 0; 1 0 0; 0 1 0; 0 0 1], f = [1 3 2; 1 2 4; 1 4 3; 2 3 4]
    @test NA._point_inside(0.1, 0.1, 0.1, v, f) && !NA._point_inside(0.5, 0.5, 0.5, v, f)
    @test NA._vertex_dist(2.0, 0.0, 0.0, v) == 1.0
end

true
