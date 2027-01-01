export psd

# FFT plan for real signals of `nfft` samples; may be used by many threads at the same time
_rfft_plan(nfft::Int64) =
    FFTW.plan_rfft(zeros(nfft); flags = FFTW.ESTIMATE | FFTW.UNALIGNED)

# Slepian tapers of a signal of `n` samples, their concentration eigenvalues (adaptive weights)
# and the FFT plan
function _mt_tapers(
    n::Int64,
    nw::Real,
    nt::Int64;
    nfft::Int64 = DSP.nextfastfft(n),
)::NamedTuple
    tapers = DSP.dpss(n, nw, nt)
    return (; tapers, λ = DSP.dpsseig(tapers, nw), plan = _rfft_plan(nfft))
end

"""
    _seg_config(wlen; <keyword arguments>)

Prepare the calculation of the power spectra of signal segments (see `_seg_power!()`). The result is the same for all channels and epochs and may be shared by threads; FFTW creates only one plan at a time, so plans made for each channel and epoch would slow down multithreaded calculations.

# Arguments

- `wlen::Int64`: segment length in samples
- `fs::Int64`: sampling rate in Hz
- `w::Bool=true`: if `true`, use Hanning window
- `nt::Int64=0`: number of Slepian tapers; `0`: use a single window
- `nfft::Int64=DSP.nextfastfft(wlen)`: FFT length (zero padding)

# Returns

Named tuple:

- `win::Matrix{Float64}`: window or tapers (by columns)
- `r::Float64`: scaling factor of the powers
- `nfft::Int64`: FFT length
- `plan`: FFT plan
- `f::Vector{Float64}`: frequencies
"""
function _seg_config(
    wlen::Int64;
    fs::Int64,
    w::Bool = true,
    nt::Int64 = 0,
    nfft::Int64 = DSP.nextfastfft(wlen),
)::NamedTuple
    win = if nt > 0
        DSP.dpss(wlen, (nt + 1) / 2, nt)
    else
        reshape(w ? DSP.hanning(wlen) : ones(wlen), :, 1)
    end
    # tapers have unit energy
    r = nt > 0 ? Float64(fs * nt) : fs * sum(abs2, win)
    f = Vector{Float64}(DSP.rfftfreq(nfft, fs))
    return (; win, r, nfft, plan = _rfft_plan(nfft), f)
end

"""
    _seg_power!(p, s, cfg; <keyword arguments>)

Calculate one-sided power spectral densities (units²/Hz) of consecutive segments of a signal.

# Arguments

- `p::AbstractVecOrMat{Float64}`: output; matrix: the spectrum of each segment (frequencies, segments), vector: the mean spectrum of all segments
- `s::AbstractVector`: signal vector
- `cfg::NamedTuple`: see `_seg_config()`
- `hop::Int64`: distance between the segments in samples
- `dc::Real=0`: value subtracted from the signal
"""
function _seg_power!(
    p::AbstractVecOrMat{Float64},
    s::AbstractVector,
    cfg::NamedTuple;
    hop::Int64,
    dc::Real = 0,
)::Nothing
    win, plan = cfg.win, cfg.plan
    wlen = size(win, 1)
    seg_n = div(length(s) - wlen, hop) + 1
    r = p isa AbstractVector ? cfg.r * seg_n : cfg.r
    # all bins except DC (and Nyquist for even nfft) are doubled
    m1, m2 = 1 / r, 2 / r
    nf = length(cfg.f)
    n2 = iseven(cfg.nfft) ? nf - 1 : nf

    buf = zeros(cfg.nfft)
    y = zeros(ComplexF64, nf)
    fill!(p, 0)
    @inbounds for seg_idx = 1:seg_n
        p_idx = p isa AbstractVector ? 1 : seg_idx
        s_idx = (seg_idx - 1) * hop
        for w_idx in axes(win, 2)
            for idx = 1:wlen
                buf[idx] = (s[s_idx + idx] - dc) * win[idx, w_idx]
            end
            LinearAlgebra.mul!(y, plan, buf)
            for idx = 1:nf
                m = 1 < idx <= n2 ? m2 : m1
                p[idx, p_idx] = muladd(abs2(y[idx]), m, p[idx, p_idx])
            end
        end
    end
    return nothing
end

"""
    _psd_config(n; <keyword arguments>)

Check the arguments of `_psd()` and prepare the windows (tapers) and the FFT plan of its methods for signals of `n` samples; calculated once for all channels and epochs. `nothing` for `:mw` and `:gh`.
"""
function _psd_config(
    n::Int64;
    fs::Int64,
    method::Symbol,
    nt::Int64,
    wlen::Int64,
    woverlap::Int64,
    w::Bool,
    nfft::Int64 = 0,
)::Union{Nothing, NamedTuple}
    # validate
    _check_var(method, [:fft, :welch, :mt, :mw, :stft, :gh], "method")
    nt >= 1 || throw(ArgumentError("nt must be ≥ 1."))
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))
    # window parameters only matter for the segment-based methods
    if method in (:welch, :stft)
        wlen <= n || throw(ArgumentError("wlen must be ≤ $n."))
        wlen >= 2 || throw(ArgumentError("wlen must be ≥ 2."))
        woverlap < wlen || throw(ArgumentError("woverlap must be < $(wlen)."))
        woverlap >= 0 || throw(ArgumentError("woverlap must be ≥ 0."))
        return _seg_config(wlen; fs = fs, w = w)
    end
    nfft = max(DSP.nextfastfft(n), nfft)
    # nw so that 2nw - 1 = nt
    method === :mt && return _mt_tapers(n, (nt + 1) / 2, nt; nfft = nfft)
    # the whole signal is one segment
    method === :fft && return _seg_config(n; fs = fs, w = w, nfft = nfft)
    return nothing
end

"""
    _mt_psd(s; <keyword arguments>)

Multitaper PSD of a 1-D signal using Slepian (DPSS) tapers, optionally with Thomson's adaptive weighting of the eigenspectra.

# Arguments

- `s::AbstractVector`: signal vector
- `fs::Int64`: sampling rate in Hz
- `nw::Real`: time-bandwidth product
- `nt::Int64`: number of Slepian tapers
- `nfft::Int64=0`: FFT length (zero padding); `0`: the next fast FFT length ≥ the signal length
- `adaptive::Bool=true`: if `true`, combine eigenspectra using Thomson's adaptive weights; if `false`, use equal weights (identical to `DSP.mt_pgram()`)
- `maxiter::Int64=100`: maximum number of iterations of the adaptive weighting
- `tol::Float64=1e-10`: relative convergence tolerance of the adaptive weighting

# Returns

Named tuple:

- `p::Vector{Float64}`: one-sided PSD (units²/Hz)
- `f::Vector{Float64}`: frequencies

# Notes

The adaptive weights follow Percival & Walden (1993), eq. 368a/370a: for each frequency the weights `d²ₖ = λₖ S² / (λₖ S + (1 - λₖ) σ²)²` are iterated together with `S = Σ d²ₖ Sₖ / Σ d²ₖ` until convergence, where `λₖ` are the taper concentration eigenvalues and `σ²` is the signal variance. Tapers with poor spectral concentration (low `λₖ`) are down-weighted where the spectrum is low, which reduces broadband leakage in spectra with a large dynamic range (e.g. 1/f EEG spectra).

# References

1. Thomson DJ. Spectrum estimation and harmonic analysis. Proceedings of the IEEE. 1982;70(9):1055–1096.
2. Percival DB, Walden AT. Spectral Analysis for Physical Applications. Cambridge University Press; 1993.
"""
function _mt_psd(
    s::AbstractVector;
    fs::Int64,
    nw::Real,
    nt::Int64,
    adaptive::Bool = true,
    nfft::Int64 = 0,
    maxiter::Int64 = 100,
    tol::Float64 = 1e-10,
    mtt::Union{Nothing, NamedTuple} = nothing,
)::@NamedTuple{
    p::Vector{Float64},
    f::Vector{Float64},
}
    n = length(s)
    # nfft > n: zero padding (common frequency grid of spans of different lengths)
    nfft = max(DSP.nextfastfft(n), nfft)
    nf = nfft ÷ 2 + 1
    # (`mtt`: precomputed for repeated calls)
    isnothing(mtt) && (mtt = _mt_tapers(n, nw, nt; nfft = nfft))
    tapers = mtt.tapers

    # eigenspectra |FFT(s ⋅ hₖ)|² (tapers have unit energy)
    sk = zeros(nf, nt)
    buf = zeros(nfft)
    spec = zeros(ComplexF64, nf)
    for k = 1:nt
        @views buf[1:n] .= s .* tapers[:, k]
        LinearAlgebra.mul!(spec, mtt.plan, buf)
        @views sk[:, k] .= abs2.(spec)
    end

    σ² = var(s; corrected = false)
    if !adaptive || nt < 2 || σ² == 0
        S = vec(mean(sk; dims = 2))
    else
        λ = mtt.λ
        S = zeros(nf)
        @inbounds for i = 1:nf
            # initial estimate: mean of the two best-concentrated tapers
            si = (sk[i, 1] + sk[i, 2]) / 2
            for _ = 1:maxiter
                num = 0.0
                den = 0.0
                for k = 1:nt
                    d² = λ[k] * (si / (λ[k] * si + (1 - λ[k]) * σ²))^2
                    num += d² * sk[i, k]
                    den += d²
                end
                si_new = den > 0 ? num / den : 0.0
                converged = abs(si_new - si) <= tol * si_new
                si = si_new
                converged && break
            end
            S[i] = si
        end
    end

    # one-sided PSD in units²/Hz: double all bins except DC (and Nyquist for even nfft)
    p = S ./ fs
    last_bin = iseven(nfft) ? nf - 1 : nf
    p[2:last_bin] .*= 2
    f = Vector(DSP.rfftfreq(nfft, fs))

    return (; p, f)
end

"""
    _psd(s; <keyword arguments>)

Calculate Power Spectral Density for a 1-D signal vector.

Default method is Welch's periodogram.

# Arguments

- `s::Vector{Float64}`: signal vector
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `db::Bool=false`: normalize powers to dB
- `method::Symbol=:welch`: PSD estimation method:
    - `:welch`: Welch's periodogram (default)
    - `:fft`: plain FFT periodogram
    - `:mt`: multi-tapered periodogram
    - `:stft`: short-time Fourier transform; per-segment PSD averaged over segments
    - `:mw`: Morlet wavelet convolution
    - `:gh`: Gaussian filter + Hilbert transform
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `adaptive::Bool=true`: if `true`, combine Slepian eigenspectra using Thomson's adaptive weights, otherwise use equal weights (used by `:mt`)
- `wlen::Int64=fs`: window length in samples (default = 1 second); used by `:welch` and `:stft`; used by `:welch` and `:stft`
- `woverlap::Int64=min(min(round(Int64, wlen * 0.90), wlen - 1), wlen - 1)`: window overlap in samples; used by `:welch` and `:stft`
- `w::Bool=true`: if `true`, apply Hanning window (ignored by `:mt`, which uses Slepian tapers)
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=32`: number of Morlet wavelet cycles; for a tuple the number of cycles is logarithmically (geometrically) spaced from `ncyc[1]` to `ncyc[2]` across frequencies
- `gw::Real=5`: Gaussian width in Hz (used by `:gh`)
- `demean::Bool=true`: subtract DC component before estimating PSD
- `spans::Union{Nothing, Vector{UnitRange{Int64}}}=nothing`: good spans of a continuous signal (sample ranges, see `_good_spans()`): the PSD is computed within each span ≥ `wlen` samples and the PSDs are averaged (see `_psd_spans()`); `nothing`: the whole signal
- `nfft::Int64=0`: FFT length of `:fft` and `:mt` (zero padding); `0`: default

# Returns

Named tuple:

- `p::Vector{Float64}`: powers
- `f::Vector{Float64}`: frequencies

# Notes

- Setting `demean=true` reduces (but doesn't fully eliminate) DC contamination; the 0 Hz bin is still present in the output.
- `:welch`, `:fft`, `:mt` and `:stft` return a one-sided PSD (units²/Hz). `:mw` and `:gh` return band power (units²) at each frequency and are not directly comparable with the other methods.
"""
function _psd(
    s::AbstractVector;
    fs::Int64,
    db::Bool = false,
    method::Symbol = :welch,
    nt::Int64 = 7,
    adaptive::Bool = true,
    wlen::Int64 = fs,
    woverlap::Int64 = min(round(Int64, wlen * 0.9), wlen - 1),
    w::Bool = true,
    ncyc::Union{Int64, Tuple{Int64, Int64}} = 32,
    gw::Real = 5,
    demean::Bool = true,
    spans::Union{Nothing, Vector{UnitRange{Int64}}} = nothing,
    nfft::Int64 = 0,
    cfg::Union{Nothing, NamedTuple} = nothing,
)::@NamedTuple{
    p::Vector{Float64},
    f::Vector{Float64},
}
    # good spans of a continuous signal: PSD within each span, averaged
    isnothing(spans) || return _psd_spans(
        s,
        spans;
        fs = fs,
        db = db,
        method = method,
        nt = nt,
        adaptive = adaptive,
        wlen = wlen,
        woverlap = woverlap,
        w = w,
        ncyc = ncyc,
        gw = gw,
        demean = demean,
    )
    # validate; windows and the FFT plan (`cfg`: prepared for repeated calls)
    isnothing(cfg) && (
        cfg = _psd_config(
            length(s);
            fs = fs,
            method = method,
            nt = nt,
            wlen = wlen,
            woverlap = woverlap,
            w = w,
            nfft = nfft,
        )
    )

    if method === :mt
        demean && (s = _remove_dc(s))
        # Slepian tapers already window the data; nw so that 2nw - 1 = nt
        r = _mt_psd(
            s;
            fs = fs,
            nw = (nt + 1) / 2,
            nt = nt,
            adaptive = adaptive,
            nfft = nfft,
            mtt = cfg,
        )
        p, f = r.p, r.f

    elseif method in (:welch, :stft, :fft)
        # one-sided PSD averaged over the segments (`:fft`: one segment)
        f = cfg.f
        p = zeros(length(f))
        hop = method === :fft ? 1 : wlen - woverlap
        _seg_power!(p, s, cfg; hop = hop, dc = demean ? mean(s) : 0)

    elseif method === :mw
        r = _mwpsd(s; db = false, fs = fs, ncyc = ncyc, w = w, demean = demean)
        p, f = r.p, r.f

    elseif method === :gh
        r = _ghpsd(s; fs = fs, db = false, gw = gw, w = w, demean = demean)
        p, f = r.p, r.f
    end

    f = round.(f; digits = 3)

    db && (p = pow2db.(p))

    return (; p, f)
end

"""
    _psd_spans(s, spans; <keyword arguments>)

Power Spectral Density of a 1-D signal vector computed within good spans (continuous parts of the signal between bad segments and discontinuities, see `_good_spans()`) and averaged, so that no window crosses a bad segment or a discontinuity (as `spectopo()` of EEGLAB and FieldTrip with partial artifact rejection):

- `:welch`, `:stft`: the windows of all spans are averaged (each span is weighted by its number of windows);
- `:fft`, `:mt`: the spectrum of each span is zero-padded to the FFT length of the longest span (common frequencies, as `pad = 'maxperlen'` of FieldTrip) and the spectra are averaged weighted by the span lengths; the frequency resolution is that of the spans, not of the whole signal;
- `:mw`, `:gh`: the spectra of the spans are averaged weighted by the span lengths (the Morlet power of each span is its median over time); short spans give edge-dominated estimates.

Spans shorter than `wlen` samples are not used.

# Arguments

- `s::AbstractVector`: signal vector
- `spans::Vector{UnitRange{Int64}}`: good spans (sample ranges)
- other arguments as in `_psd()`

# Returns

Named tuple:

- `p::Vector{Float64}`: powers
- `f::Vector{Float64}`: frequencies
"""
function _psd_spans(
    s::AbstractVector,
    spans::Vector{UnitRange{Int64}};
    fs::Int64,
    db::Bool,
    method::Symbol,
    wlen::Int64,
    woverlap::Int64,
    w::Bool,
    kwargs...,
)::@NamedTuple{
    p::Vector{Float64},
    f::Vector{Float64},
}
    sp = filter(r -> length(r) >= wlen, spans)
    isempty(sp) && throw(
        ArgumentError(
            "No good span (between bad segments) is ≥ wlen ($wlen samples) long.",
        ),
    )
    # common frequency grid of the whole-span methods
    nfft = method in (:fft, :mt) ? DSP.nextfastfft(maximum(length, sp)) : 0
    # segments have the same length in all spans
    cfg =
        method in (:welch, :stft) ?
        _psd_config(
            maximum(length, sp);
            fs = fs,
            method = method,
            nt = 1,
            wlen = wlen,
            woverlap = woverlap,
            w = w,
        ) : nothing
    p = Float64[]
    f = Float64[]
    wsum = 0.0
    for r in sp
        # weight: number of windows (segment methods) or number of samples
        wt = if method in (:welch, :stft)
            (length(r) - wlen) ÷ (wlen - woverlap) + 1
        else
            length(r)
        end
        psd_data = _psd(
            @view(s[r]);
            fs = fs,
            db = false,
            method = method,
            wlen = wlen,
            woverlap = woverlap,
            w = w,
            nfft = nfft,
            cfg = cfg,
            kwargs...,
        )
        if isempty(p)
            p = wt .* psd_data.p
            f = psd_data.f
        else
            p .+= wt .* psd_data.p
        end
        wsum += wt
    end
    p ./= wsum
    db && (p = pow2db.(p))

    return (; p, f)
end

"""
    _psd(s; <keyword arguments>)

Calculate Power Spectral Density for each channel of a matrix.

Default method is Welch's periodogram.

# Arguments

- `s::AbstractMatrix`: signal matrix (channels, samples)
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `db::Bool=false`: normalize powers to dB
- `method::Symbol=:welch`: PSD estimation method:
    - `:welch`: Welch's periodogram (default)
    - `:fft`: plain FFT periodogram
    - `:mt`: multi-tapered periodogram
    - `:stft`: short-time Fourier transform averaged over segments
    - `:mw`: Morlet wavelet convolution
    - `:gh`: Gaussian filter + Hilbert transform
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `adaptive::Bool=true`: if `true`, combine Slepian eigenspectra using Thomson's adaptive weights, otherwise use equal weights (used by `:mt`)
- `wlen::Int64=fs`: window length in samples (default = 1 second); used by `:welch` and `:stft`
- `woverlap::Int64=min(min(round(Int64, wlen * 0.90), wlen - 1), wlen - 1)`: window overlap in samples
- `w::Bool=true`: if `true`, apply Hanning window
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=32`: number of Morlet wavelet cycles; for a tuple the number of cycles is logarithmically (geometrically) spaced from `ncyc[1]` to `ncyc[2]` across frequencies
- `gw::Real=5`: Gaussian width in Hz (used by `:gh`)
- `demean::Bool=true`: subtract DC component before estimating PSD
- `spans::Union{Nothing, Vector{UnitRange{Int64}}}=nothing`: good spans of a continuous signal (sample ranges, see `_good_spans()`): the PSD is computed within each span ≥ `wlen` samples and the PSDs are averaged (see `_psd_spans()`); `nothing`: the whole signal

# Returns

Named tuple:

- `p::Matrix{Float64}`: powers, shape (channels, frequencies)
- `f::Vector{Float64}`: frequencies

# Notes

- Setting `demean=true` reduces (but doesn't fully eliminate) DC contamination; the 0 Hz bin is still present in the output.
- `:welch`, `:fft`, `:mt` and `:stft` return a one-sided PSD (units²/Hz). `:mw` and `:gh` return band power (units²) at each frequency and are not directly comparable with the other methods.
"""
function _psd(
    s::AbstractMatrix;
    fs::Int64,
    db::Bool = false,
    method::Symbol = :welch,
    nt::Int64 = 7,
    adaptive::Bool = true,
    wlen::Int64 = fs,
    woverlap::Int64 = min(round(Int64, wlen * 0.90), wlen - 1),
    w::Bool = true,
    ncyc::Union{Int64, Tuple{Int64, Int64}} = 32,
    gw::Real = 5,
    demean::Bool = true,
    spans::Union{Nothing, Vector{UnitRange{Int64}}} = nothing,
)::@NamedTuple{
    p::Matrix{Float64},
    f::Vector{Float64},
}
    # validate
    size(s, 1) >= 1 || throw(ArgumentError("s must contain at least one channel."))

    # windows (tapers) and the FFT plan are calculated once for all channels and epochs
    cfg =
        isnothing(spans) ?
        _psd_config(
            size(s, 2);
            fs = fs,
            method = method,
            nt = nt,
            wlen = wlen,
            woverlap = woverlap,
            w = w,
        ) : nothing

    psd_1(x) = _psd(
        x;
        fs = fs,
        db = db,
        method = method,
        nt = nt,
        adaptive = adaptive,
        wlen = wlen,
        woverlap = woverlap,
        w = w,
        ncyc = ncyc,
        gw = gw,
        demean = demean,
        spans = spans,
        cfg = cfg,
    )

    # first channel also determines the output data
    psd_data = psd_1(@view(s[1, :]))
    f = psd_data.f
    # pre-allocate output
    p = zeros(size(s, 1), length(f))
    p[1, :] = psd_data.p

    Threads.@threads for ch_idx = 2:size(s, 1)
        p[ch_idx, :] = psd_1(@view(s[ch_idx, :])).p
    end

    return (; p, f)
end

"""
    _psd(s; <keyword arguments>)

Calculate Power Spectral Density for a 3-D signal array.

Default method is Welch's periodogram.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `db::Bool=false`: normalize powers to dB
- `method::Symbol=:welch`: PSD estimation method:
    - `:welch`: Welch's periodogram (default)
    - `:fft`: plain FFT periodogram
    - `:mt`: multi-tapered periodogram
    - `:stft`: short-time Fourier transform averaged over segments
    - `:mw`: Morlet wavelet convolution
    - `:gh`: Gaussian filter + Hilbert transform
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `adaptive::Bool=true`: if `true`, combine Slepian eigenspectra using Thomson's adaptive weights, otherwise use equal weights (used by `:mt`)
- `wlen::Int64=fs`: window length in samples (default = 1 second); used by `:welch` and `:stft`
- `woverlap::Int64=min(min(round(Int64, wlen * 0.90), wlen - 1), wlen - 1)`: window overlap in samples
- `w::Bool=true`: if `true`, apply Hanning window
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=32`: number of Morlet wavelet cycles; for a tuple the number of cycles is logarithmically (geometrically) spaced from `ncyc[1]` to `ncyc[2]` across frequencies
- `gw::Real=5`: Gaussian width in Hz (used by `:gh`)
- `demean::Bool=true`: subtract DC component before estimating PSD
- `spans::Union{Nothing, Vector{UnitRange{Int64}}}=nothing`: good spans of a continuous signal (sample ranges, see `_good_spans()`): the PSD is computed within each span ≥ `wlen` samples and the PSDs are averaged (see `_psd_spans()`); `nothing`: the whole signal

# Returns

Named tuple:

- `p::Array{Float64, 3}`: powers, shape (channels, frequencies, epochs)
- `f::Vector{Float64}`: frequencies

# Notes

- Setting `demean=true` reduces (but doesn't fully eliminate) DC contamination; the 0 Hz bin is still present in the output.
- `:welch`, `:fft`, `:mt` and `:stft` return a one-sided PSD (units²/Hz). `:mw` and `:gh` return band power (units²) at each frequency and are not directly comparable with the other methods.
"""
function _psd(
    s::AbstractArray;
    fs::Int64,
    db::Bool = false,
    method::Symbol = :welch,
    nt::Int64 = 7,
    adaptive::Bool = true,
    wlen::Int64 = fs,
    woverlap::Int64 = min(round(Int64, wlen * 0.90), wlen - 1),
    w::Bool = true,
    ncyc::Union{Int64, Tuple{Int64, Int64}} = 32,
    gw::Real = 5,
    demean::Bool = true,
    spans::Union{Nothing, Vector{UnitRange{Int64}}} = nothing,
)::@NamedTuple{
    p::Array{Float64, 3},
    f::Vector{Float64},
}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    # windows (tapers) and the FFT plan are calculated once for all channels and epochs
    cfg =
        isnothing(spans) ?
        _psd_config(
            size(s, 2);
            fs = fs,
            method = method,
            nt = nt,
            wlen = wlen,
            woverlap = woverlap,
            w = w,
        ) : nothing

    psd_1(x) = _psd(
        x;
        fs = fs,
        db = db,
        method = method,
        nt = nt,
        adaptive = adaptive,
        wlen = wlen,
        woverlap = woverlap,
        w = w,
        ncyc = ncyc,
        gw = gw,
        demean = demean,
        spans = spans,
        cfg = cfg,
    )

    # first channel/epoch also determines the output data
    psd_data = psd_1(@view(s[1, :, 1]))
    f = psd_data.f
    # pre-allocate output
    p = zeros(ch_n, length(f), ep_n)
    p[1, :, 1] = psd_data.p

    # calculate over channels and epochs (skipping the one already done)
    idxs = vec(CartesianIndices((ch_n, ep_n)))[2:end]
    Threads.@threads for idx in idxs
        ch_idx, ep_idx = idx[1], idx[2]
        p[ch_idx, :, ep_idx] = psd_1(@view(s[ch_idx, :, ep_idx])).p
    end

    return (; p, f)
end

"""
    psd(s; <keyword arguments>)

Calculate Power Spectral Density for a signal vector or array.

# Arguments

- `s::AbstractArray`: signal vector or array, shape (channels, samples, epochs)
- `fs::Int64`: sampling rate in Hz
- `db::Bool=false`: normalize powers to dB
- `method::Symbol=:welch`: PSD estimation method:
    - `:welch`: Welch's periodogram (default)
    - `:fft`: plain FFT periodogram
    - `:mt`: multi-tapered periodogram
    - `:stft`: short-time Fourier transform averaged over segments
    - `:mw`: Morlet wavelet convolution
    - `:gh`: Gaussian filter + Hilbert transform
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `adaptive::Bool=true`: if `true`, combine Slepian eigenspectra using Thomson's adaptive weights, otherwise use equal weights (used by `:mt`)
- `wlen::Int64=fs`: window length in samples (default = 1 second); used by `:welch` and `:stft`
- `woverlap::Int64=min(round(Int64, wlen * 0.9), wlen - 1)`: window overlap in samples
- `w::Bool=true`: if `true`, apply Hanning window
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=32`: number of Morlet wavelet cycles; for a tuple, cycles vary per frequency: `ncyc = linspace(ncyc[1], ncyc[2], nfrq)`
- `gw::Real=5`: Gaussian width in Hz (used by `:gh`)
- `demean::Bool=true`: subtract DC component before estimating PSD

# Returns

Named tuple:

- `p::Union{Vector{Float64}, Array{Float64, 3}}`: powers; for an array: shape (channels, frequencies, epochs)
- `f::Vector{Float64}`: frequencies

# Notes

- Setting `demean=true` reduces (but doesn't fully eliminate) DC contamination; the 0 Hz bin is still present in the output.
- `:welch`, `:fft`, `:mt` and `:stft` return a one-sided PSD (units²/Hz). `:mw` and `:gh` return band power (units²) at each frequency and are not directly comparable with the other methods.

# See also

`plot_psd()`, `spectrogram()`

# Examples

```julia
p = psd(randn(2560); fs = 256)
p = psd(randn(2560); fs = 256, method = :mw, ncyc = (4, 32))
plot_psd(p.f, p.p)
```
"""
function psd(
    s::AbstractArray;
    fs::Int64,
    db::Bool = false,
    method::Symbol = :welch,
    nt::Int64 = 7,
    adaptive::Bool = true,
    wlen::Int64 = fs,
    woverlap::Int64 = min(round(Int64, wlen * 0.90), wlen - 1),
    w::Bool = true,
    ncyc::Union{Int64, Tuple{Int64, Int64}} = 32,
    gw::Real = 5,
    demean::Bool = true,
)
    return _psd(s; fs, db, method, nt, adaptive, wlen, woverlap, w, ncyc, gw, demean)
end

"""
    psd(obj; <keyword arguments>)

Calculate Power Spectral Density for a NEURO object.

Default method is Welch's periodogram.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true`, bad segments (markers of type `"BAD"` of all channels or of the selected channels) of a continuous signal are not used: their samples are removed and the remaining parts are joined (default: the `exclude_bad_segments` preference, see `set_prefs()`)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)
- `db::Bool=false`: normalize powers to dB
- `method::Symbol=:welch`: PSD estimation method:
    - `:welch`: Welch's periodogram (default)
    - `:fft`: plain FFT periodogram
    - `:mt`: multi-tapered periodogram
    - `:stft`: short-time Fourier transform averaged over segments
    - `:mw`: Morlet wavelet convolution
    - `:gh`: Gaussian filter + Hilbert transform
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `adaptive::Bool=true`: if `true`, combine Slepian eigenspectra using Thomson's adaptive weights, otherwise use equal weights (used by `:mt`)
- `wlen::Int64=sr(obj)`: window length in samples (default = 1 second); used by `:welch` and `:stft`
- `woverlap::Int64=min(round(Int64, wlen * 0.9), wlen - 1)`: window overlap in samples
- `w::Bool=true`: if `true`, apply Hanning window
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=32`: number of Morlet wavelet cycles; for a tuple, cycles vary per frequency: `ncyc = linspace(ncyc[1], ncyc[2], nfrq)`
- `gw::Real=5`: Gaussian width in Hz (used by `:gh`)
- `flim::Tuple{Real, Real}=(0, sr(obj) / 2)`: frequency bounds for output trimming
- `demean::Bool=true`: subtract DC component before estimating PSD

# Returns

`NeuroAnalyzer.SPECTRUM`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `p::Array{Float64, 3}`: powers, shape (channels, frequencies, epochs)
- `f::Vector{Float64}`: frequencies (trimmed to `flim`)

# Notes

- Setting `demean=true` reduces (but doesn't fully eliminate) DC contamination; the 0 Hz bin is still present in the output.
- `:welch`, `:fft`, `:mt` and `:stft` return a one-sided PSD (units²/Hz). `:mw` and `:gh` return band power (units²) at each frequency and are not directly comparable with the other methods.

# See also

`plot(spectrum)`, `band_power()`, `band_mpower()`, `total_power()`, `psd_rel()`, `plot_psd()`, `plot_psd_3d()`, `plot_psd_topo()`, `spectrogram()`

# Examples

```julia
p = psd(eeg; ch = "eeg")
# multi-taper, dB
p = psd(eeg; ch = "eeg", method = :mt, nt = 7, db = true)
plot(p; flim = (1, 40))
```
"""
function psd(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    db::Bool = false,
    method::Symbol = :welch,
    nt::Int64 = 7,
    adaptive::Bool = true,
    wlen::Int64 = sr(obj),
    woverlap::Int64 = min(round(Int64, wlen * 0.90), wlen - 1),
    w::Bool = true,
    ncyc::Union{Int64, Tuple{Int64, Int64}} = 32,
    gw::Real = 5,
    flim::Tuple{Real, Real} = (0, sr(obj) / 2),
    demean::Bool = true,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    exclude_bad_segments::Bool = _exclude_bad_segments(),
)::NA.SPECTRUM

    # validate
    _check_tuple(flim, (0, sr(obj) / 2), "flim")

    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    psd_data = _psd(
        @view(obj.data[ch, :, :]);
        spans = _good_spans(obj, ch, exclude_bad_segments),
        fs = sr(obj),
        db = db,
        method = method,
        nt = nt,
        adaptive = adaptive,
        wlen = wlen,
        woverlap = woverlap,
        w = w,
        ncyc = ncyc,
        gw = gw,
        demean = demean,
    )

    # trim output to requested frequency band
    f1 = vsearch(flim[1], psd_data.f)
    f2 = vsearch(flim[2], psd_data.f)

    return _result(
        NA.SPECTRUM, :psd, obj, ch,
        (p = psd_data.p[:, f1:f2, :], f = psd_data.f[f1:f2]);
        method, db,
    )
end

"""
    _mwpsd(s; <keyword arguments>)

Calculate power spectrum using Morlet wavelet convolution for a 1-D signal vector.

# Arguments

- `s::AbstractVector`: signal vector
- `pad::Int64=0`: number of zeros to append
- `db::Bool=false`: normalize powers to dB
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=32`: number of Morlet wavelet cycles; for a tuple the number of cycles is logarithmically (geometrically) spaced from `ncyc[1]` to `ncyc[2]` across frequencies
- `w::Bool=true`: if `true`, apply Hanning window
- `demean::Bool=true`: subtract DC component before estimating PSD

# Returns

Named tuple:

- `p::Vector{Float64}`: powers
- `f::Vector{Float64}`: frequencies

# Notes

- The 0 Hz bin is omitted: a Morlet wavelet is undefined at 0 Hz.
- Each kernel is normalized to unit gain at its centre frequency and spans ±3 SD of its Gaussian (at least ±1 s), so low-frequency kernels are not truncated. Kernels longer than the signal give edge-dominated estimates.
- Power at each frequency is the median over time of the squared wavelet magnitude (robust to transients; ≈ 0.69 × the mean for Gaussian noise). Values are band power, not PSD (units²/Hz); the Hanning window reduces power by ≈ 0.375.

# See also

`_ghpsd()`, `psd()`
"""
function _mwpsd(
    s::AbstractVector;
    pad::Int64 = 0,
    db::Bool = false,
    fs::Int64,
    ncyc::Union{Int64, Tuple{Int64, Int64}} = 32,
    w::Bool = true,
    demean::Bool = true,
)::@NamedTuple{
    p::Vector{Float64},
    f::Vector{Float64},
}

    # validate
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))
    pad >= 0 || throw(ArgumentError("pad must be ≥ 0."))

    demean && (s = _remove_dc(s))
    # window the data first, then pad, so the taper covers only real samples
    s_w = w ? s .* hanning(length(s)) : collect(Float64, s)
    pad > 0 && (s_w = pad0(s_w, pad))

    flim = (0, fs / 2)
    nfrq = _tlength(flim)
    # drop 0 Hz
    f = linspace(flim[1], flim[2], nfrq)[2:end]
    nfrq = length(f)

    if ncyc isa Int64
        ncyc >= 1 || throw(ArgumentError("ncyc must be ≥ 1."))
        ncyc_v = fill(ncyc, nfrq)
    else
        ncyc[1] >= 1 || throw(ArgumentError("ncyc[1] must be ≥ 1."))
        ncyc[2] >= 1 || throw(ArgumentError("ncyc[2] must be ≥ 1."))
        ncyc_v =
            nfrq == 1 ? [ncyc[1]] : round.(Int64, logspace(ncyc[1], ncyc[2], nfrq))
    end

    p = zeros(nfrq)
    # Gaussian SD of the wavelets; half-length of the kernels covers ±3 SD
    t = [max(1.0, 3 * ncyc_v[idx] / (2 * pi * f[idx])) for idx = 1:nfrq]
    pw = zeros(length(s_w))
    _morlet_conv(s_w; fs = fs, f = f, ncyc = ncyc_v, t = t) do frq_idx, y
        pw .= abs2.(y)
        return p[frq_idx] = Statistics.median!(pw)
    end

    db && (p = pow2db.(p))

    return (; p, f)
end

"""
    _ghpsd(s; <keyword arguments>)

Calculate power spectrum using Gaussian filter and Hilbert transform for a 1-D signal vector.

# Arguments

- `s::AbstractVector`: signal vector
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `db::Bool=false`: normalize powers to dB
- `gw::Real=5`: Gaussian width in Hz (used by `:gh`)
- `w::Bool=true`: if `true`, apply Hanning window
- `demean::Bool=true`: subtract DC component before estimating PSD

# Returns

Named tuple:

- `p::Vector{Float64}`: powers
- `f::Vector{Float64}`: frequencies

# Notes

- `filter_g` returns the amplitude envelope of the band-limited (analytic) signal, so power is its square averaged over time.
- Values are band power, not PSD (units²/Hz); the Hanning window reduces power by ≈ 0.375.

# See also

`_mwpsd()`, `psd()`
"""
function _ghpsd(
    s::AbstractVector;
    fs::Int64,
    db::Bool = false,
    gw::Real = 5,
    w::Bool = true,
    demean::Bool = true,
)::@NamedTuple{
    p::Vector{Float64},
    f::Vector{Float64},
}

    # validate
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))

    demean && (s = _remove_dc(s))
    flim = (0, fs / 2)
    nfrq = _tlength(flim)
    f = linspace(flim[1], flim[2], nfrq)

    s_w = w ? s .* hanning(length(s)) : collect(Float64, s)

    # power spectrum of the signal
    n = length(s_w)
    s_pow = abs2.(rfft(s_w))
    # mean instantaneous power of the analytic band-limited signal (see `_filter_g_analytic()`);
    # by Parseval's theorem it is calculated from the filtered spectrum, without the inverse FFT
    gs = _gauss_sd(gw)
    p = zeros(length(f))
    @inbounds for frq_idx in eachindex(f)
        g_max = 0.0
        pw = 0.0
        for idx = 1:n
            g = exp(-0.5 * (((idx - 1) * (fs / n) - f[frq_idx]) / gs)^2)
            g_max = max(g_max, g)
            # the second half of the spectrum of a real signal mirrors the first one
            pw += s_pow[min(idx, n - idx + 2)] * g^2
        end
        p[frq_idx] = 4 * pw / (g_max * n)^2
    end

    db && (p = pow2db.(p))

    return (; p, f)
end
