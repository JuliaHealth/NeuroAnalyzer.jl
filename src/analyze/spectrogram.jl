export spectrogram
export mwspectrogram
export ghtspectrogram
export cwtspectrogram
export hhtspectrogram

# power in dB; zero power (-Inf dB) is set to the lowest finite value
function _pow2db_finite!(p::AbstractArray{Float64})::Nothing
    p .= pow2db.(p)
    p_min = minimum(x -> isfinite(x) ? x : Inf, p; init = Inf)
    isfinite(p_min) && replace!(p, -Inf => p_min)
    return nothing
end
function _pow2db_finite(p::AbstractArray)::Array{Float64}
    pdb = Array{Float64}(p)
    _pow2db_finite!(pdb)
    return pdb
end

"""
    _morlet_conv(fun, s; <keyword arguments>)

Convolve a signal with complex Morlet wavelets of several frequencies: the same results as `_fconv(s; kernel = generate_morlet(fs, f, t; ncyc, complex = true))` for each frequency, but the spectrum of the signal and the buffers are reused.

# Arguments

- `fun::Function`: called as `fun(idx, y)` for each frequency `f[idx]`; `y` is the convolved signal, valid only during the call (overwritten by the next frequency)
- `s::AbstractVector`: signal vector
- `fs::Int64`: sampling rate in Hz
- `f::AbstractVector`: frequencies in Hz
- `ncyc::Vector{Int64}`: number of cycles for each frequency
- `t::AbstractVector`: half-length of the wavelet in seconds for each frequency
"""
function _morlet_conv(
    fun::F,
    s::AbstractVector;
    fs::Int64,
    f::AbstractVector,
    ncyc::Vector{Int64},
    t::AbstractVector,
)::Nothing where {F <: Function}
    n = length(s)
    nk = [length((-x):(1 / fs):x) for x in t]
    i1 = 1
    while i1 <= length(f)
        # consecutive frequencies with wavelets of the same length
        i2 = something(findnext(!=(nk[i1]), nk, i1), length(f) + 1) - 1
        nfft = n + nk[i1] - 1
        # delay of the convolution, see _remove_kernel()
        gd = (nk[i1] - 1) ÷ 2
        x = zeros(ComplexF64, nfft)
        plan = FFTW.plan_fft(x)
        iplan = FFTW.plan_ifft(x)
        copyto!(x, s)
        s_fft = plan * x
        k_fft = similar(x)
        y = similar(x)
        for idx = i1:i2
            tvec = (-t[idx]):(1 / fs):t[idx]
            # SD of the Gaussian (0 Hz: infinite, a flat envelope)
            sd = ncyc[idx] / (2 * pi * f[idx])
            fill!(x, 0)
            @views x[1:nk[idx]] .=
                exp.(im * 2 * pi * f[idx] .* tvec) .* exp.(-0.5 .* (tvec ./ sd) .^ 2)
            LinearAlgebra.mul!(k_fft, plan, x)
            # normalize by the largest magnitude of the spectrum
            k_max = cmax(k_fft)
            k_fft .= s_fft .* (k_fft ./ k_max)
            LinearAlgebra.mul!(y, iplan, k_fft)
            fun(idx, @view(y[(gd + 1):(gd + n)]))
        end
        i1 = i2 + 1
    end
    return nothing
end

# prepared signal, frequencies and numbers of cycles of a Morlet wavelet spectrogram
function _mwspec_prep(
    s::AbstractVector;
    pad::Int64,
    fs::Int64,
    ncyc::Union{Int64, Tuple{Int64, Int64}},
    w::Bool,
)::NamedTuple
    # validate
    fs >= 1 || throw(ArgumentError("fs must be > 1."))
    if ncyc isa Int64
        ncyc >= 1 || throw(ArgumentError("ncyc must be >= 1."))
    else
        ncyc[1] >= 1 || throw(ArgumentError("ncyc[1] must be >= 1."))
        ncyc[2] >= 1 || throw(ArgumentError("ncyc[2] must be >= 1."))
    end

    pad > 0 && (s = pad0(s, pad))
    w && (s = s .* hanning(length(s)))

    flim = (0, fs / 2)
    nfrq = _tlength(flim)
    f = linspace(flim[1], flim[2], nfrq)
    ncyc_v =
        ncyc isa Int64 ? fill(ncyc, nfrq) :
        round.(Int64, logspace(ncyc[1], ncyc[2], nfrq))

    return (; s, f, ncyc = ncyc_v)
end

# powers of a Morlet wavelet spectrogram (see mwspectrogram()), written to `p` (frequencies × time)
function _mw_power!(
    p::AbstractMatrix{Float64},
    s::AbstractVector;
    pad::Int64,
    db::Bool,
    fs::Int64,
    ncyc::Union{Int64, Tuple{Int64, Int64}},
)::Nothing
    r = _mwspec_prep(s; pad = pad, fs = fs, ncyc = ncyc, w = false)
    _morlet_conv(r.s; fs = fs, f = r.f, ncyc = r.ncyc, t = fill(1, length(r.f))) do idx, y
        @views p[idx, :] .= abs2.(y)
    end
    db && _pow2db_finite!(p)
    return nothing
end

# wavelet filter bank for signals of `n` samples, with its frequencies (ascending) and COI;
# `f_idx`: order of the wavelets
function _cwt_bank(n::Int64, wt::CWT; fs::Int64)::NamedTuple
    # validate
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))

    # silence ContinuousWavelets logging; always restore it, even on error
    _log_off()
    daughters = try
        first(computeWavelets(n, wt))
    finally
        _log_on()
    end

    # frequencies; the lowest scale returns a non-physical frequency: DC (0 Hz)
    f = round.(getMeanFreq(daughters, fs); digits = 2)
    f[1] = 0.0

    # cone of influence
    coi = _cwtcoi(daughters; fs = fs, n = n)

    # sort frequencies in ascending order
    f_idx = sortperm(f)
    return (; daughters, f = f[f_idx], coi = coi[f_idx], f_idx)
end

# magnitudes of the CWT with a filter bank from _cwt_bank(), written to `m` (frequencies × time)
function _cwt_magnitude!(
    m::AbstractMatrix{Float64},
    s::AbstractVector,
    wt::CWT,
    bank::NamedTuple,
)::Nothing
    c = ContinuousWavelets.cwt(s, wt, bank.daughters)
    for (idx, k) in enumerate(bank.f_idx)
        @views m[idx, :] .= abs.(c[:, k])
    end
    return nothing
end

# frequency-dependent multitaper smoothing: half-bandwidth W(f) in Hz for the frequencies `f`
function _fsmo_hz(
    fsmo::Union{Real, Tuple{Real, Real}},
    f::AbstractVector{<:Real},
    fs::Int64,
)::Vector{Float64}
    fsmo isa Real && return fill(Float64(fsmo), length(f))
    # linear from fsmo[1] at 0 Hz to fsmo[2] at the Nyquist frequency
    return @. fsmo[1] + (fsmo[2] - fsmo[1]) * f / (fs / 2)
end

"""
    _mt_kernels(; <keyword arguments>)

Calculate multitaper kernels with frequency-dependent spectral smoothing: for each frequency of the spectrogram, DPSS (Slepian) tapers of time-bandwidth product `NW = W(f) × wlen / fs` (`K = 2NW - 1` tapers).

# Arguments

- `fs::Int64`: sampling frequency
- `wlen::Int64`: window length in samples
- `fsmo::Union{Real, Tuple{Real, Real}}`: spectral smoothing (half-bandwidth W) in Hz: a value for all frequencies or a tuple linearly spaced from `fsmo[1]` at 0 Hz to `fsmo[2]` at the Nyquist frequency; values below `fs / wlen` (one taper) are raised to `fs / wlen`

# Returns

Named tuple:

- `k::Vector{Matrix{Float64}}`: tapers (wlen × K) for each frequency
- `f::Vector{Float64}`: frequencies
- `nt::Vector{Int64}`: number of tapers for each frequency
"""
function _mt_kernels(;
    fs::Int64,
    wlen::Int64,
    fsmo::Union{Real, Tuple{Real, Real}},
)::@NamedTuple{
    k::Vector{Matrix{Float64}},
    f::Vector{Float64},
    nt::Vector{Int64},
}
    # validate
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))
    wlen >= 2 || throw(ArgumentError("wlen must be ≥ 2."))
    all(>=(0), fsmo) || throw(ArgumentError("fsmo must be ≥ 0."))
    all(<(fs / 2), fsmo) || throw(ArgumentError("fsmo must be < $(fs / 2) Hz."))

    # the same frequency grid as DSP.mt_spectrogram() (zero-padded to the next power of 2)
    f = Vector{Float64}(DSP.rfftfreq(nextpow(2, wlen), fs))
    # time-bandwidth products, at least 1 (one taper)
    nw = max.(_fsmo_hz(fsmo, f, fs) .* wlen ./ fs, 1.0)
    nt = max.(floor.(Int64, 2 .* nw .- 1), 1)

    # unit-energy tapers
    k = Vector{Matrix{Float64}}(undef, length(f))
    @inbounds Threads.@threads :dynamic for idx in eachindex(f)
        k[idx] = DSP.dpss(wlen, nw[idx], nt[idx])
    end

    return (; k, f, nt)
end

# tapers multiplied by the cosine and sine of their frequency: wlen × 2K for each frequency
function _mt_modulate(mtk::NamedTuple, fs::Int64)::Vector{Matrix{Float64}}
    km = similar(mtk.k)
    @inbounds Threads.@threads for idx in eachindex(km)
        e = cispi.(2 .* mtk.f[idx] .* (0:(size(mtk.k[idx], 1) - 1)) ./ fs)
        km[idx] = hcat(real.(e) .* mtk.k[idx], imag.(e) .* mtk.k[idx])
    end
    return km
end

"""
    _mt_spectrogram!(p, s, km; <keyword arguments>)

Calculate multitaper spectrogram with frequency-dependent spectral smoothing (kernels from `_mt_kernels()`); powers are scaled as in `DSP.mt_spectrogram()` (one-sided PSD).

# Arguments

- `p::AbstractMatrix{Float64}`: output (frequencies, segments)
- `s::AbstractVector`: signal vector
- `km::Vector{Matrix{Float64}}`: modulated tapers of each frequency from `_mt_modulate()`
- `fs::Int64`: sampling frequency
- `hop::Int64`: distance between the segments in samples
- `dc::Real=0`: value subtracted from the signal
"""
function _mt_spectrogram!(
    p::AbstractMatrix{Float64},
    s::AbstractVector,
    km::Vector{Matrix{Float64}};
    fs::Int64,
    hop::Int64,
    dc::Real = 0,
)::Nothing
    wlen = size(km[1], 1)
    seg_n = size(p, 2)
    nf = length(km)
    nk_max = maximum(k -> size(k, 2), km)
    # blocks of segments (by columns): the buffers do not grow with the signal length and the
    # matrix products are too small to be multithreaded by OpenBLAS (this function is called
    # from many threads, which would wait for each other)
    bl = min(seg_n, clamp(2^18 ÷ (wlen * nk_max), 1, 128))
    x = zeros(wlen, bl)
    y = zeros(nk_max, bl)
    @inbounds for seg_1 = 1:bl:seg_n
        n = min(bl, seg_n - seg_1 + 1)
        for idx = 1:n
            s_idx = (seg_1 + idx - 2) * hop
            @views x[:, idx] .= s[(s_idx + 1):(s_idx + wlen)] .- dc
        end
        for f_idx = 1:nf
            # DFT bin of the tapered segments (real and imaginary parts)
            nk = size(km[f_idx], 2)
            y_f = @view(y[1:nk, 1:n])
            LinearAlgebra.mul!(y_f, transpose(km[f_idx]), @view(x[:, 1:n]))
            # DC and Nyquist (nfft is a power of 2) are not doubled in the one-sided PSD
            sc = (f_idx == 1 || f_idx == nf ? 1 : 2) / (fs * (nk ÷ 2))
            for idx = 1:n
                p[f_idx, seg_1 + idx - 1] = sc * sum(abs2, @view(y_f[:, idx]))
            end
        end
    end
    return nothing
end

"""
    _spec_config(n; <keyword arguments>)

Check the arguments of `_spectrogram()` and prepare the windows (tapers) and the FFT plan for signals of `n` samples; calculated once for all channels and epochs.

# Returns

Named tuple:

- `f::Vector{Float64}`: frequencies
- `t::Vector{Float64}`: time points (window centers)
- `hop::Int64`: distance between the segments in samples
- `seg::Union{Nothing, NamedTuple}`: see `_seg_config()`
- `km::Union{Nothing, Vector{Matrix{Float64}}}`: see `_mt_modulate()` (multitaper with `fsmo`)
- `demean::Bool`: if `true`, the mean of the signal is subtracted (multitaper)
"""
function _spec_config(
    n::Int64;
    fs::Int64,
    method::Symbol,
    nt::Int64,
    fsmo::Union{Nothing, Real, Tuple{Real, Real}},
    wlen::Int64,
    woverlap::Int64,
    w::Bool,
)::NamedTuple
    # validate
    _check_var(method, [:stft, :mt], "method")
    nt >= 1 || throw(ArgumentError("nt must be ≥ 1."))
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))
    wlen <= n || throw(ArgumentError("wlen must be ≤ $n."))
    wlen >= 1 || throw(ArgumentError("wlen must be ≥ 1."))
    woverlap < wlen || throw(ArgumentError("woverlap must be < $(wlen)."))
    woverlap >= 0 || throw(ArgumentError("woverlap must be ≥ 0."))

    # short signals
    if method === :stft && n < fs * 1.1
        wlen = max(div(wlen, 2), 1)
        woverlap = min(div(woverlap, 2), wlen - 1)
    end

    seg, km = nothing, nothing
    if method === :stft
        seg = _seg_config(wlen; fs = fs, w = w)
        f = seg.f
    elseif isnothing(fsmo)
        # Slepian tapers are applied to each segment (2nw - 1 = nt)
        seg = _seg_config(wlen; fs = fs, nt = nt, nfft = nextpow(2, wlen))
        f = seg.f
    else
        # tapers of each frequency
        mtk = _mt_kernels(; fs = fs, wlen = wlen, fsmo = fsmo)
        km = _mt_modulate(mtk, fs)
        f = mtk.f
    end

    # window centers (s) of the segments
    hop = wlen - woverlap
    t = collect(range(wlen / 2; step = hop, length = div(n - wlen, hop) + 1)) ./ fs

    return (; f, t, hop, seg, km, demean = method === :mt)
end

# spectrogram of a signal: `cfg` from `_spec_config()`, `p`: output (frequencies, time points)
function _spec_power!(
    p::AbstractMatrix{Float64},
    s::AbstractVector,
    cfg::NamedTuple;
    fs::Int64,
    db::Bool,
)::Nothing
    # (an offset of the signal would leak into the wide main lobe of the Slepian tapers)
    dc = cfg.demean ? mean(s) : 0.0
    if isnothing(cfg.km)
        _seg_power!(p, s, cfg.seg; hop = cfg.hop, dc = dc)
    else
        _mt_spectrogram!(p, s, cfg.km; fs = fs, hop = cfg.hop, dc = dc)
    end
    db && _pow2db_finite!(p)
    return nothing
end

"""
    _spectrogram(s; <keyword arguments>)

Calculate spectrogram using STFT or multi-tapered method for a 1-D signal vector.

# Arguments

- `s::AbstractVector`: signal vector
- `fs::Int64`: sampling frequency
- `db::Bool=true`: normalize powers to dB
- `method::Symbol=:stft`: PSD method:
- `:stft`: short-time Fourier transform
- `:mt`: multi-tapered periodogram
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `fsmo::Union{Nothing, Real, Tuple{Real, Real}}=nothing`: frequency-dependent spectral smoothing (used by `:mt`): taper half-bandwidth W in Hz, a value for all frequencies or a tuple linearly spaced from `fsmo[1]` at 0 Hz to `fsmo[2]` at the Nyquist frequency (e.g. `(0, 0.4 * fs / 2)` for W = 0.4 × f); each frequency uses `K = 2 × W × wlen / fs - 1` tapers (at least 1: W below `fs / wlen` is raised to `fs / wlen`); if `nothing`, `nt` tapers are used for all frequencies
- `wlen::Int64=fs`: window length in samples
- `woverlap::Int64=min(min(round(Int64, wlen * 0.90), wlen - 1), wlen - 1)`: window overlap in samples
- `w::Bool=true`: if `true`, apply a Hanning window to each STFT segment (`:stft`; `:mt` uses Slepian tapers)

# Returns

Named tuple:

- `p::Matrix{Float64}`: powers
- `f::Vector{Float64}`: frequencies
- `t::Vector{Float64}`: time points
"""
function _spectrogram(
    s::AbstractVector;
    fs::Int64,
    db::Bool = true,
    method::Symbol = :stft,
    nt::Int64 = 7,
    fsmo::Union{Nothing, Real, Tuple{Real, Real}} = nothing,
    wlen::Int64 = fs,
    woverlap::Int64 = min(round(Int64, wlen * 0.90), wlen - 1),
    w::Bool = true,
)::@NamedTuple{
    p::Matrix{Float64},
    f::Vector{Float64},
    t::Vector{Float64},
}
    cfg = _spec_config(
        length(s);
        fs = fs,
        method = method,
        nt = nt,
        fsmo = fsmo,
        wlen = wlen,
        woverlap = woverlap,
        w = w,
    )
    p = zeros(length(cfg.f), length(cfg.t))
    _spec_power!(p, s, cfg; fs = fs, db = db)
    return (; p, f = cfg.f, t = cfg.t)
end

"""
    _spectrogram(s; <keyword arguments>)

Calculate spectrogram for each channel of a matrix.

# Arguments

- `s::AbstractMatrix`: signal matrix (channels, samples)
- `fs::Int64`: sampling frequency
- `db::Bool=true`: normalize powers to dB
- `method::Symbol=:stft`: PSD method:
    - `:stft`: short-time Fourier transform
    - `:mt`: multi-tapered periodogram
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `fsmo::Union{Nothing, Real, Tuple{Real, Real}}=nothing`: frequency-dependent spectral smoothing (used by `:mt`): taper half-bandwidth W in Hz, a value for all frequencies or a tuple linearly spaced from `fsmo[1]` at 0 Hz to `fsmo[2]` at the Nyquist frequency (e.g. `(0, 0.4 * fs / 2)` for W = 0.4 × f); each frequency uses `K = 2 × W × wlen / fs - 1` tapers (at least 1: W below `fs / wlen` is raised to `fs / wlen`); if `nothing`, `nt` tapers are used for all frequencies
- `wlen::Int64=fs`: window length, default is 1 second
- `woverlap::Int64=min(min(round(Int64, wlen * 0.90), wlen - 1), wlen - 1)`: window overlap in samples
- `w::Bool=true`: if `true`, apply a Hanning window to each STFT segment (`:stft`; `:mt` uses Slepian tapers)

# Returns

Named tuple:

- `p::Array{Float64, 3}`: powers, shape (freq, time, channels)
- `f::Vector{Float64}`: frequencies
- `t::Vector{Float64}`: time points
"""
function _spectrogram(
    s::AbstractMatrix;
    fs::Int64,
    db::Bool = true,
    method::Symbol = :stft,
    nt::Int64 = 7,
    fsmo::Union{Nothing, Real, Tuple{Real, Real}} = nothing,
    wlen::Int64 = fs,
    woverlap::Int64 = min(round(Int64, wlen * 0.90), wlen - 1),
    w::Bool = true,
)::@NamedTuple{
    p::Array{Float64, 3},
    f::Vector{Float64},
    t::Vector{Float64},
}
    # windows (tapers) and the FFT plan are calculated once for all channels
    cfg = _spec_config(
        size(s, 2);
        fs = fs,
        method = method,
        nt = nt,
        fsmo = fsmo,
        wlen = wlen,
        woverlap = woverlap,
        w = w,
    )
    f, t = cfg.f, cfg.t

    # pre-allocate output
    p = zeros(length(f), length(t), size(s, 1))

    @inbounds Threads.@threads for ch_idx in axes(s, 1)
        _spec_power!(@view(p[:, :, ch_idx]), @view(s[ch_idx, :]), cfg; fs = fs, db = db)
    end

    return (; p, f, t)
end

"""
    spectrogram(obj; <keyword arguments>)

Calculate spectrogram for a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)
- `pad::Int64=0`: number of zeros to append
- `method::Symbol=:stft`: spectrogram estimation method:
    - `:stft`: short-time Fourier transform
    - `:mt`: multi-tapered periodogram
    - `:mw`: Morlet wavelet convolution
    - `:gh`: Gaussian and Hilbert transform
    - `:cwt`: continuous wavelet transformation
    - `:hht`: Hilbert-Huang transform
- `db::Bool=true`: normalize powers to dB
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `fsmo::Union{Nothing, Real, Tuple{Real, Real}}=nothing`: frequency-dependent spectral smoothing (used by `:mt`): taper half-bandwidth W in Hz, a value for all frequencies or a tuple linearly spaced from `fsmo[1]` at 0 Hz to `fsmo[2]` at the Nyquist frequency (e.g. `(0, 0.4 * sr(obj) / 2)` for W = 0.4 × f); each frequency uses `K = 2 × W × wlen / sr(obj) - 1` tapers (at least 1: W below `fs / wlen` is raised to `fs / wlen`); if `nothing`, `nt` tapers are used for all frequencies
- `gw::Real=10`: Gaussian width in Hz
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=32`: number of Morlet wavelet cycles; for a tuple the number of cycles is logarithmically (geometrically) spaced from `ncyc[1]` to `ncyc[2]` across frequencies
- `wt::T where {T <: CWT}=wavelet(Morlet(2π), β=2)`: continuous wavelet, see ContinuousWavelets.jl documentation for the list of available wavelets
- `wlen::Int64=sr(obj)`: window length in samples (default = 1 second); used by `:welch` and `:stft`
- `woverlap::Int64=min(round(Int64, wlen * 0.9), wlen - 1)`: window overlap in samples
- `w::Bool=true`: if `true`, apply a Hanning window to each STFT segment (`:stft` only; `:mt` uses Slepian tapers, the other methods are not tapered)

# Returns

`NeuroAnalyzer.SPECTROGRAM`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `p::Array{Float64, 4}`: powers (`:cwt`: squared magnitudes, not a density), shape `(freq, time, channels, epochs)`
- `f::Vector{Float64}`: frequencies
- `t::Vector{Float64}`: time points

# Notes

For `:mt`, the mean of each epoch is subtracted (as in `psd()`), otherwise the offset of the signal would leak into other frequencies.

With `fsmo`, the multitaper spectrogram smooths each frequency over ±W(f) Hz (as `tapsmofrq` of FieldTrip `mtmconvol`, with one window length `wlen` for all frequencies): broader smoothing at high frequencies lowers the variance of broadband (e.g. gamma) power; the time resolution is `wlen` at all frequencies. A narrow-band peak is spread over ±W, and with W increasing with frequency the spread is asymmetric (the power density is higher on the low-frequency side), so the peak frequency is biased downwards: use a constant `fsmo` (or `nt`) to locate peaks. The number of tapers grows with `W × wlen`; for broad smoothing use shorter windows.

# See also

`plot(spectrogram)`, `cwtspectrogram()`, `ghtspectrogram()`, `hhtspectrogram()`, `mwspectrogram()`, `plot_spectrogram()`, `plot_spectrogram_topo()`, `itpc_spec()`, `erds_tf()`, `psd()`

# Examples

```julia
e = epoch(eeg; ep_len = 10)
s = spectrogram(e; ch = "Fz", method = :mw, ncyc = (3, 10))
# channel 1, epoch 1
plot(s; ep = 1, flim = (1, 40))
```
"""
function spectrogram(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    pad::Int64 = 0,
    method::Symbol = :stft,
    db::Bool = true,
    nt::Int64 = 7,
    fsmo::Union{Nothing, Real, Tuple{Real, Real}} = nothing,
    gw::Real = 10,
    ncyc::Union{Int64, Tuple{Int64, Int64}} = 32,
    wt::T = wavelet(Morlet(2π); β = 2),
    wlen::Int64 = sr(obj),
    woverlap::Int64 = min(round(Int64, wlen * 0.90), wlen - 1),
    w::Bool = true,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::NA.SPECTROGRAM where {T <: CWT}
    # validate
    _check_var(method, [:stft, :mt, :mw, :gh, :cwt, :hht], "method")

    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    # number of channels
    ch_n = length(ch)
    # number of epochs
    ep_n = nepochs(obj)
    # sampling rate
    fs = sr(obj)

    # windows (tapers), the FFT plan and the wavelet filter bank are calculated once for all
    # channels and epochs
    cfg = nothing
    bank = nothing
    # frequencies and time points
    if method in (:stft, :mt)
        cfg = _spec_config(
            epoch_len(obj);
            fs = fs,
            method = method,
            nt = nt,
            fsmo = fsmo,
            wlen = wlen,
            woverlap = woverlap,
            w = w,
        )
        f, t = cfg.f, cfg.t

    elseif method === :mw
        f = _mwspec_prep(
            @view(obj.data[1, :, 1]);
            pad = pad,
            fs = fs,
            ncyc = ncyc,
            w = false,
        ).f
        t = collect(0:(epoch_len(obj) + max(pad, 0) - 1)) ./ fs

    elseif method === :gh
        _gauss_sd(gw)
        f = linspace(0, fs / 2, _tlength((0, fs / 2)))
        t = collect(0:(epoch_len(obj) - 1)) ./ fs

    elseif method === :cwt
        bank = _cwt_bank(epoch_len(obj), wt; fs = fs)
        f = bank.f
        t = collect(0:(epoch_len(obj) - 1)) ./ fs

    elseif method === :hht
        f = _hht_freqs(fs)
        t = Vector{Float64}(obj.epoch_time)
    end

    # pre-allocate outputs
    p = zeros(length(f), length(t), ch_n, ep_n)

    # initialize progress bar
    progbar = Progress(
        ep_n * ch_n; dt = 1, barlen = 20, color = :white, enabled = _progress_bar(),
    )

    # calculate over channels and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_local, ep_idx = idx[1], idx[2]
        ch_idx = ch[ch_local]   # resolve local index to actual channel number

        if method in (:stft, :mt)
            _spec_power!(
                @view(p[:, :, ch_local, ep_idx]),
                @view(obj.data[ch_idx, :, ep_idx]),
                cfg;
                fs = fs,
                db = db,
            )

        elseif method === :mw
            _mw_power!(
                @view(p[:, :, ch_local, ep_idx]),
                @view(obj.data[ch_idx, :, ep_idx]);
                pad = pad,
                fs = fs,
                db = db,
                ncyc = ncyc,
            )

        elseif method === :gh
            _ght_power!(
                @view(p[:, :, ch_local, ep_idx]),
                @view(obj.data[ch_idx, :, ep_idx]);
                fs = fs,
                db = db,
                gw = gw,
            )

        elseif method === :cwt

            # magnitudes → power, optionally in dB
            p_ep = @view(p[:, :, ch_local, ep_idx])
            _cwt_magnitude!(p_ep, @view(obj.data[ch_idx, :, ep_idx]), wt, bank)
            p_ep .= abs2.(p_ep)
            db && _pow2db_finite!(p_ep)

        elseif method === :hht

            # hhtspectrogram requires time points for EMD
            p[:, :, ch_local, ep_idx] =
                NA.hhtspectrogram(
                    @view(obj.data[ch_idx, :, ep_idx]),
                    obj.epoch_time,
                    fs = fs,
                    db = db,
                ).p
        end

        _progress_bar() && next!(progbar)
    end
    _progress_bar() && finish!(progbar)

    # exact axes (values are rounded only for presentation)
    t = t .+ obj.epoch_time[1]

    return _result(
        NA.SPECTROGRAM, :spectrogram, obj, ch, (; p, f, t);
        method, db, sr = fs,
        markers = _markers_table(obj),
        coi = isnothing(bank) ? nothing : bank.coi,
    )
end

"""
    mwspectrogram(s; <keyword arguments>)

Calculate spectrogram using Morlet wavelet convolution.

# Arguments

- `s::AbstractVector`: signal vector
- `pad::Int64=0`: number of zeros to append
- `db::Bool=true`: normalize powers to dB
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=32`: Morlet wavelet cycles, for tuple a variable number of cycles is used per frequency: `ncyc=linspace(ncyc[1], ncyc[2], nfrq)`, where `nfrq` is the length of `0:(fs / 2)`
- `w::Bool=false`: if `true`, taper the whole signal with a Hanning window (attenuates the edges of the time axis)

# Returns

Named tuple:

- `cs::Matrix{ComplexF64}`: convolved analytic signal
- `p::Matrix{Float64}`: powers
- `ph::Matrix{Float64}`: phases
- `f::Vector{Float64}`: frequencies
- `t::Vector{Float64}`: time points

# See also

`cwtspectrogram()`, `ghtspectrogram()`, `hhtspectrogram()`, `spectrogram()`

# Examples

```julia
s = extract_channel(eeg; ch = "Fz")[1, 1:2560, 1]
p = mwspectrogram(s; fs = sr(eeg), ncyc = 16)
```
"""
function mwspectrogram(
    s::AbstractVector;
    pad::Int64 = 0,
    db::Bool = true,
    fs::Int64,
    ncyc::Union{Int64, Tuple{Int64, Int64}} = 32,
    w::Bool = false,
)::@NamedTuple{
    cs::Matrix{ComplexF64},
    p::Matrix{Float64},
    ph::Matrix{Float64},
    f::Vector{Float64},
    t::Vector{Float64},
}
    r = _mwspec_prep(s; pad = pad, fs = fs, ncyc = ncyc, w = w)
    s, f = r.s, r.f

    cs = zeros(ComplexF64, length(f), length(s))
    p = zeros(length(f), length(s))
    ph = zeros(length(f), length(s))

    _morlet_conv(s; fs = fs, f = f, ncyc = r.ncyc, t = fill(1, length(f))) do idx, y
        @views cs[idx, :] .= y
        @views p[idx, :] .= abs2.(y)
        @views ph[idx, :] .= DSP.angle.(y)
    end

    db && _pow2db_finite!(p)
    t = collect(0:(size(p, 2) - 1)) ./ fs
    return (; cs, p, ph, f, t)
end

"""
    mwspectrogram(s; <keyword arguments>)

Calculate Morlet wavelet spectrogram for each channel of a matrix.

# Arguments

- `s::AbstractMatrix`: signal matrix (channels, samples)
- `pad::Int64=0`: number of zeros to append
- `db::Bool=true`: normalize powers to dB
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=32`: Morlet wavelet cycles, for tuple a variable number of cycles is used per frequency: `ncyc=linspace(ncyc[1], ncyc[2], nfrq)`, where `nfrq` is the length of `0:(fs / 2)`
- `w::Bool=false`: if `true`, taper the whole signal with a Hanning window (attenuates the edges of the time axis)

# Returns

Named tuple:

- `cs::Array{ComplexF64, 3}`: convolved analytic signals
- `p::Array{Float64, 3}`: powers
- `ph::Array{Float64, 3}`: phases
- `f::Vector{Float64}`: frequencies
- `t::Vector{Float64}`: time points

# See also

`cwtspectrogram()`, `ghtspectrogram()`, `hhtspectrogram()`, `spectrogram()`
"""
function mwspectrogram(
    s::AbstractMatrix;
    pad::Int64 = 0,
    db::Bool = true,
    fs::Int64,
    ncyc::Union{Int64, Tuple{Int64, Int64}} = 32,
    w::Bool = false,
)::@NamedTuple{
    cs::Array{ComplexF64, 3},
    p::Array{Float64, 3},
    ph::Array{Float64, 3},
    f::Vector{Float64},
    t::Vector{Float64},
}
    mwspec_data =
        mwspectrogram(@view(s[1, :]); pad = pad, db = db, fs = fs, ncyc = ncyc, w = w)
    f = mwspec_data.f
    t = mwspec_data.t

    cs = zeros(ComplexF64, length(f), length(t), size(s, 1))
    p = zeros(length(f), length(t), size(s, 1))
    ph = zeros(length(f), length(t), size(s, 1))

    Threads.@threads for ch_idx in axes(s, 1)
        @inbounds begin
            local mwspec_data = mwspectrogram(
                @view(s[ch_idx, :]),
                pad = pad,
                db = db,
                fs = fs,
                ncyc = ncyc,
                w = w,
            )
            cs[:, :, ch_idx] .= mwspec_data.cs
            p[:, :, ch_idx] .= mwspec_data.p
            ph[:, :, ch_idx] .= mwspec_data.ph
        end
    end

    return (; cs, p, ph, f, t)
end

"""
    _ght_power!(p, s; <keyword arguments>)

Calculate powers of the analytic band-limited signals (see `_filter_g_analytic()`) for the frequencies 0:`fs / 2` Hz; the spectrum of the signal and the buffers are reused.

# Arguments

- `p::AbstractMatrix{Float64}`: output (frequencies, samples)
- `s::AbstractVector`: signal vector
- `fs::Int64`: sampling rate in Hz
- `db::Bool`: normalize powers to dB
- `gw::Real`: Gaussian width in Hz
- `ph::Union{Nothing, AbstractMatrix{Float64}}=nothing`: output for the phases
"""
function _ght_power!(
    p::AbstractMatrix{Float64},
    s::AbstractVector;
    fs::Int64,
    db::Bool,
    gw::Real,
    ph::Union{Nothing, AbstractMatrix{Float64}} = nothing,
)::Nothing
    gs = _gauss_sd(gw)
    f = linspace(0, fs / 2, size(p, 1))
    n = length(s)
    x = Vector{ComplexF64}(s)
    s_fft = fft(x)
    iplan = FFTW.plan_ifft(x)
    z = similar(x)
    g = zeros(n)
    @inbounds for frq_idx in eachindex(f)
        g .= exp.(-0.5 .* (((0:(n - 1)) .* (fs / n) .- f[frq_idx]) ./ gs) .^ 2)
        g ./= maximum(g)
        # one-sided spectrum, doubled
        x .= 2 .* s_fft .* g
        LinearAlgebra.mul!(z, iplan, x)
        @views p[frq_idx, :] .= abs2.(z)
        isnothing(ph) || (@views ph[frq_idx, :] .= DSP.angle.(z))
    end
    db && _pow2db_finite!(p)
    return nothing
end

"""
    ghtspectrogram(s; <keyword arguments>)

Calculate spectrogram using Gaussian filter and Hilbert transform.

# Arguments

- `s::AbstractVector`: signal vector
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `db::Bool=true`: normalize powers to dB
- `gw::Real=10`: Gaussian width in Hz
- `w::Bool=false`: if `true`, taper the whole signal with a Hanning window (attenuates the edges of the time axis)

# Returns

Named tuple:

- `p::Matrix{Float64}`: powers
- `ph::Matrix{Float64}`: phases
- `f::Vector{Float64}`: frequencies
- `t::Vector{Float64}`: time points

# See also

`cwtspectrogram()`, `hhtspectrogram()`, `mwspectrogram()`, `spectrogram()`
"""
function ghtspectrogram(
    s::AbstractVector;
    fs::Int64,
    db::Bool = true,
    gw::Real = 10,
    w::Bool = false,
)::@NamedTuple{
    p::Matrix{Float64},
    ph::Matrix{Float64},
    f::Vector{Float64},
    t::Vector{Float64},
}
    # validate
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))

    f = linspace(0, fs / 2, _tlength((0, fs / 2)))
    t = collect(0:(length(s) - 1)) ./ fs

    # pre-allocate outputs
    p = zeros(length(f), length(s))
    ph = zeros(length(f), length(s))

    s_w = w ? s .* hanning(length(s)) : s
    _ght_power!(p, s_w; fs = fs, db = db, gw = gw, ph = ph)

    return (; p, ph, f, t)
end

"""
    ghtspectrogram(s; <keyword arguments>)

Calculate spectrogram using Gaussian and Hilbert transform for each channel of a matrix.

# Arguments

- `s::AbstractMatrix`: signal matrix (channels, samples)
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `db::Bool=true`: normalize powers to dB
- `gw::Real=10`: Gaussian width in Hz
- `w::Bool=false`: if `true`, taper the whole signal with a Hanning window (attenuates the edges of the time axis)

# Returns

Named tuple:

- `p::Array{Float64, 3}`: powers, shape (freq, time, channels)
- `ph::Array{Float64, 3}`: phases, shape (freq, time, channels)
- `f::Vector{Float64}`: frequencies
- `t::Vector{Float64}`: time points

# See also

`cwtspectrogram()`, `hhtspectrogram()`, `mwspectrogram()`, `spectrogram()`
"""
function ghtspectrogram(
    s::AbstractMatrix;
    fs::Int64,
    db::Bool = true,
    gw::Real = 10,
    w::Bool = false,
)::@NamedTuple{
    p::Array{Float64, 3},
    ph::Array{Float64, 3},
    f::Vector{Float64},
    t::Vector{Float64},
}
    # validate
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))
    _gauss_sd(gw)

    f = linspace(0, fs / 2, _tlength((0, fs / 2)))
    t = collect(0:(size(s, 2) - 1)) ./ fs

    # pre-allocate outputs
    p = zeros(length(f), length(t), size(s, 1))
    ph = zeros(length(f), length(t), size(s, 1))

    # calculate over channels
    win = w ? hanning(size(s, 2)) : nothing
    @inbounds Threads.@threads for ch_idx in axes(s, 1)
        s_ch = @view(s[ch_idx, :])
        _ght_power!(
            @view(p[:, :, ch_idx]),
            w ? s_ch .* win : s_ch;
            fs = fs,
            db = db,
            gw = gw,
            ph = @view(ph[:, :, ch_idx]),
        )
    end

    return (; p, ph, f, t)
end

"""
    cwtspectrogram(s; <keyword arguments>)

Calculate scaleogram using Continuous Wavelet Transformation (CWT).

# Arguments

- `s::AbstractVector`: signal vector
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `wt::T where {T <: CWT}=wavelet(Morlet(2π), β=2)`: continuous wavelet, see ContinuousWavelets.jl documentation for the list of available wavelets

# Returns

Named tuple:

- `m::Matrix{Float64}`: magnitudes, shape (frequencies, time points)
- `f::Vector{Float64}`: frequencies
- `t::Vector{Float64}`: time points
- `coi::Vector{Float64}`: cone of influence in seconds for each frequency: values closer than `coi` to the beginning or the end of the signal are affected by edge effects (see `cwtcoi()`, `coi_mask()`)

# See also

`ghtspectrogram()`, `hhtspectrogram()`, `mwspectrogram()`, `spectrogram()`, `cwtfrq()`, `cwtcoi()`, `coi_mask()`

# Examples

```julia
s = extract_channel(eeg; ch = "Fz")[1, 1:2560, 1]
c = cwtspectrogram(s; fs = sr(eeg))
# points affected by the edges
m = coi_mask(c.t, c.coi)
```
"""
function cwtspectrogram(
    s::AbstractVector;
    fs::Int64,
    wt::T = wavelet(Morlet(2π); β = 2),
)::@NamedTuple{
    m::Matrix{Float64},
    f::Vector{Float64},
    t::Vector{Float64},
    coi::Vector{Float64},
} where {T <: CWT}
    # wavelet filter bank, used for the transform, the frequencies and the COI
    bank = _cwt_bank(length(s), wt; fs = fs)
    f, coi = bank.f, bank.coi
    m = zeros(length(f), length(s))
    _cwt_magnitude!(m, s, wt, bank)

    t = collect(0:(size(m, 2) - 1)) ./ fs
    return (; m, f, t, coi)
end

"""
    cwtspectrogram(s; <keyword arguments>)

Calculate scaleogram using Continuous Wavelet Transformation (CWT) for each channel of a matrix.

# Arguments

- `s::AbstractMatrix`: signal matrix (channels, samples)
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `wt::T where {T <: CWT}=wavelet(Morlet(2π), β=2)`: continuous wavelet, see ContinuousWavelets.jl documentation for the list of available wavelets

# Returns

Named tuple:

- `m::Array{Float64, 3}`: magnitudes, shape (frequencies, time points, channels)
- `f::Vector{Float64}`: frequencies
- `t::Vector{Float64}`: time points
- `coi::Vector{Float64}`: cone of influence in seconds for each frequency: values closer than `coi` to the beginning or the end of the signal are affected by edge effects (see `cwtcoi()`, `coi_mask()`)

# See also

`ghtspectrogram()`, `hhtspectrogram()`, `mwspectrogram()`, `spectrogram()`, `cwtfrq()`, `cwtcoi()`, `coi_mask()`
"""
function cwtspectrogram(
    s::AbstractMatrix;
    fs::Int64,
    wt::T = wavelet(Morlet(2π); β = 2),
)::@NamedTuple{
    m::Array{Float64, 3},
    f::Vector{Float64},
    t::Vector{Float64},
    coi::Vector{Float64},
} where {T <: CWT}
    # the wavelet filter bank is calculated once for all channels
    bank = _cwt_bank(size(s, 2), wt; fs = fs)
    f, coi = bank.f, bank.coi
    t = collect(0:(size(s, 2) - 1)) ./ fs

    # pre-allocate output
    m = zeros(length(f), length(t), size(s, 1))
    @inbounds Threads.@threads for ch_idx in axes(s, 1)
        _cwt_magnitude!(@view(m[:, :, ch_idx]), @view(s[ch_idx, :]), wt, bank)
    end

    return (; m, f, t, coi)
end

# frequencies (Hz) of the Hilbert-Huang spectrogram
_hht_freqs(fs::Int64)::Vector{Float64} = collect(0:0.5:(fs / 2))

"""
    hhtspectrogram(s, tps; <keyword arguments>)

Calculate spectrogram using Hilbert-Huang transform.

1. Empirical Mode Decomposition (EMD) – Decomposes the signal into Intrinsic Mode Functions (IMFs).
2. Hilbert Spectral Analysis (HSA) – Applies the Hilbert transform to each IMF to extract instantaneous frequency and powers, producing a spectrogram-like representation.

# Arguments

- `s::AbstractVector`: signal vector
- `tps::AbstractVector`: time points
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `db::Bool=true`: normalize powers to dB

# Returns

Named tuple:

- `p::Matrix{Float64}`: powers, shape (frequencies, time points)
- `f::Vector{Float64}`: frequencies (0.5 Hz resolution)
- `t::Vector{Float64}`: time points

# See also

`cwtspectrogram()`, `ghtspectrogram()`, `mwspectrogram()`, `spectrogram()`, `emd()`
"""
function hhtspectrogram(
    s::AbstractVector,
    tps::AbstractVector;
    fs::Int64,
    db::Bool = true,
)::@NamedTuple{
    p::Matrix{Float64},
    f::Vector{Float64},
    t::Vector{Float64},
}
    # validate
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))
    # perform EMD; the last IMF is the residual
    imfs = _emd(s, tps)
    size(imfs, 1) >= 2 || throw(ArgumentError("EMD returned no IMFs."))
    return hhtspectrogram(@view(imfs[1:(end - 1), :]), tps; fs = fs, db = db)
end

"""
    hhtspectrogram(imf, tps; <keyword arguments>)

Calculate Hilbert spectrum (Hilbert spectral analysis of the Hilbert-Huang transform) of intrinsic mode functions: the instantaneous power of each IMF is assigned to the frequency bin of its instantaneous frequency.

# Arguments

- `imf::AbstractMatrix`: intrinsic mode functions by rows (e.g. `emd()` output without the residual, last row)
- `tps::AbstractVector`: time points
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `db::Bool=true`: normalize powers to dB

# Returns

Named tuple:

- `p::Matrix{Float64}`: powers, shape (frequencies, time points)
- `f::Vector{Float64}`: frequencies (0.5 Hz resolution)
- `t::Vector{Float64}`: time points

# See also

`cwtspectrogram()`, `ghtspectrogram()`, `mwspectrogram()`, `spectrogram()`, `emd()`

# Examples

```julia
e = epoch(eeg; ep_len = 10)
imf = emd(e; ch = "Fz", ep = 1)
# without the residual (the last row)
h = hhtspectrogram(imf[1:(end - 1), :], e.epoch_time; fs = sr(e))
```
"""
function hhtspectrogram(
    imf::AbstractMatrix,
    tps::AbstractVector;
    fs::Int64,
    db::Bool = true,
)::@NamedTuple{
    p::Matrix{Float64},
    f::Vector{Float64},
    t::Vector{Float64},
}
    # validate
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))
    size(imf, 2) == length(tps) ||
        throw(ArgumentError("Number of IMF samples must equal the number of time points."))
    t = Vector{Float64}(tps)
    # frequency grid (Hz)
    f = _hht_freqs(fs)
    p = zeros(length(f), length(t))
    @inbounds for idx in axes(imf, 1)
        # instantaneous frequency (Hz) of the IMF, see _frqinst(), and its power
        c = _hilbert(@view(imf[idx, :]))
        fi = _derivative(DSP.unwrap(DSP.angle.(c)))
        for idx_t in eachindex(t)
            fi_t = fi[idx_t] / (2 * π) * fs
            # instantaneous frequencies outside 0..fs/2 are not meaningful
            0 <= fi_t <= fs / 2 || continue
            # the nearest frequency (the lower one of two equally distant)
            f_idx = min(ceil(Int64, 2 * fi_t - 0.5) + 1, length(f))
            p[f_idx, idx_t] += abs2(c[idx_t])
        end
    end
    db && (p = _pow2db_finite(p))
    return (; p, f, t)
end
