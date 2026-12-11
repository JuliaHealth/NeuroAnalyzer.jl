export spectrogram
export mwspectrogram
export ghtspectrogram
export cwtspectrogram
export hhtspectrogram

# power in dB; zero power (-Inf dB) is set to the lowest finite value
function _pow2db_finite(p::AbstractArray)::Array{Float64}
    pdb = pow2db.(p)
    fin = filter(isfinite, pdb)
    isempty(fin) || (pdb[isinf.(pdb) .& (pdb .< 0)] .= minimum(fin))
    return pdb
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

"""
    _mt_spectrogram(s, mtk; <keyword arguments>)

Calculate multitaper spectrogram with frequency-dependent spectral smoothing (kernels from `_mt_kernels()`); powers are scaled as in `DSP.mt_spectrogram()` (one-sided PSD).

# Arguments

- `s::AbstractVector`: signal vector
- `mtk::NamedTuple`: tapers, frequencies and numbers of tapers from `_mt_kernels()`
- `fs::Int64`: sampling frequency
- `woverlap::Int64`: window overlap in samples

# Returns

Named tuple:

- `p::Matrix{Float64}`: powers
- `f::Vector{Float64}`: frequencies
- `t::Vector{Float64}`: time points (window centers)
"""
function _mt_spectrogram(
    s::AbstractVector,
    mtk::NamedTuple;
    fs::Int64,
    woverlap::Int64,
)::@NamedTuple{
    p::Matrix{Float64},
    f::Vector{Float64},
    t::Vector{Float64},
}
    wlen = size(mtk.k[1], 1)
    hop = wlen - woverlap
    seg_n = div(length(s) - wlen, hop) + 1
    # segments by columns
    x = zeros(wlen, seg_n)
    @inbounds for idx = 1:seg_n
        x[:, idx] = @view(s[((idx - 1) * hop + 1):((idx - 1) * hop + wlen)])
    end
    t = collect(range(wlen / 2; step = hop, length = seg_n)) ./ fs

    nfft = nextpow(2, wlen)
    f = mtk.f
    n = 0:(wlen - 1)
    p = zeros(length(f), seg_n)
    xr = similar(x)
    xi = similar(x)
    @inbounds for idx in eachindex(f)
        # DFT bin of the tapered segments: tapers' × (segments × complex exponential)
        e = cispi.(-2 .* f[idx] .* n ./ fs)
        xr .= real.(e) .* x
        xi .= imag.(e) .* x
        yr = transpose(mtk.k[idx]) * xr
        yi = transpose(mtk.k[idx]) * xi
        # DC and (even nfft) Nyquist are not doubled in the one-sided PSD
        sc = (idx == 1 || (idx == length(f) && iseven(nfft))) ? 1 : 2
        p[idx, :] =
            sc .* vec(sum(abs2, yr; dims = 1) .+ sum(abs2, yi; dims = 1)) ./
            (fs * mtk.nt[idx])
    end

    return (; p, f, t)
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
    mtk::Union{Nothing, NamedTuple} = nothing,
    wlen::Int64 = fs,
    woverlap::Int64 = min(round(Int64, wlen * 0.90), wlen - 1),
    w::Bool = true,
)::@NamedTuple{
    p::Matrix{Float64},
    f::Vector{Float64},
    t::Vector{Float64},
}
    # validate
    _check_var(method, [:stft, :mt], "method")
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))
    wlen <= length(s) || throw(ArgumentError("wlen must be ≤ $(length(s))."))
    wlen >= 1 || throw(ArgumentError("wlen must be ≥ 1."))
    woverlap < wlen || throw(ArgumentError("woverlap must be < $(wlen)."))
    woverlap >= 0 || throw(ArgumentError("woverlap must be ≥ 0."))

    if method === :stft
        win = w ? hanning : nothing
        if length(s) < fs * 1.1
            wlen = div(wlen, 2)
            woverlap = div(woverlap, 2)
        end
        spec_data = DSP.spectrogram(s, wlen, woverlap; fs = fs, window = win)
    elseif method === :mt && !isnothing(fsmo)
        # tapers of each frequency (`mtk`: precomputed for repeated calls)
        isnothing(mtk) && (mtk = _mt_kernels(; fs = fs, wlen = wlen, fsmo = fsmo))
        r = _mt_spectrogram(s, mtk; fs = fs, woverlap = woverlap)
        p = db ? _pow2db_finite(r.p) : r.p
        return (; p, f = r.f, t = r.t)
    elseif method === :mt
        # Slepian tapers are applied to each segment (2nw - 1 = nt)
        spec_data =
            DSP.mt_spectrogram(s, wlen, woverlap; fs = fs, nw = (nt + 1) / 2, ntapers = nt)
    end
    p = Matrix{Float64}(power(spec_data))
    db && (p = _pow2db_finite(p))
    # frequencies and window centers (s) of the segments
    f = Vector{Float64}(freq(spec_data))
    t = Vector{Float64}(DSP.time(spec_data))
    return (; p, f, t)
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
    # tapers of each frequency are calculated once for all channels
    mtk =
        method === :mt && !isnothing(fsmo) ?
        _mt_kernels(; fs = fs, wlen = wlen, fsmo = fsmo) : nothing

    # dry run to determine output frequency vector length
    spec_data = NeuroAnalyzer._spectrogram(
        @view(s[1, :]);
        fs = fs,
        db = db,
        method = method,
        nt = nt,
        fsmo = fsmo,
        mtk = mtk,
        wlen = wlen,
        woverlap = woverlap,
        w = w,
    )
    f = spec_data.f
    t = spec_data.t

    # number of channels
    ch_n = size(s, 1)

    # pre-allocate output
    p = zeros(length(f), length(t), ch_n)

    @inbounds Threads.@threads :static for ch_idx = 1:ch_n
        p[:, :, ch_idx] = NeuroAnalyzer._spectrogram(
            @view(s[ch_idx, :]),
            fs = fs,
            db = db,
            method = method,
            nt = nt,
            fsmo = fsmo,
            mtk = mtk,
            wlen = wlen,
            woverlap = woverlap,
            w = w,
        ).p
    end

    return (; p, f, t)
end

"""
    spectrogram(obj; <keyword arguments>)

Calculate spectrogram for a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)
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
- `woverlap::Int64=min(min(round(Int64, wlen * 0.90), wlen - 1), wlen - 1)`: window overlap in samples
- `w::Bool=true`: if `true`, apply a Hanning window to each STFT segment (`:stft` only; `:mt` uses Slepian tapers, the other methods are not tapered)

# Returns

Named tuple:

- `p::Array{Float64, 4}`: powers (magnitudes for `:cwt`), shape `(freq, time, channels, epochs)`
- `f::Vector{Float64}`: frequencies
- `t::Vector{Float64}`: time points
# Notes

With `fsmo`, the multitaper spectrogram smooths each frequency over ±W(f) Hz (as `tapsmofrq` of FieldTrip `mtmconvol`, with one window length `wlen` for all frequencies): broader smoothing at high frequencies lowers the variance of broadband (e.g. gamma) power; the time resolution is `wlen` at all frequencies. A narrow-band peak is spread over ±W, and with W increasing with frequency the spread is asymmetric (the power density is higher on the low-frequency side), so the peak frequency is biased downwards: use a constant `fsmo` (or `nt`) to locate peaks. The number of tapers grows with `W × wlen`; for broad smoothing use shorter windows.
"""
function spectrogram(
    obj::NeuroAnalyzer.NEURO;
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
    exclude_bad_channels::Bool = NeuroAnalyzer.exclude_bad_channels,
)::@NamedTuple{
    p::Array{Float64, 4},
    f::Vector{Float64},
    t::Vector{Float64},
} where {T <: CWT}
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

    # tapers of each frequency are calculated once for all channels and epochs
    mtk =
        method === :mt && !isnothing(fsmo) ?
        _mt_kernels(; fs = fs, wlen = wlen, fsmo = fsmo) : nothing

    # dry run to determine output dimensions
    if method === :stft
        spec_data = NeuroAnalyzer._spectrogram(
            @view(obj.data[1, :, 1]);
            fs = fs,
            db = db,
            method = :stft,
            wlen = wlen,
            woverlap = woverlap,
            w = w,
        )
        f = spec_data.f
        t = spec_data.t
        p_tmp = spec_data.p

    elseif method === :mt
        spec_data = NeuroAnalyzer._spectrogram(
            @view(obj.data[1, :, 1]);
            fs = fs,
            db = db,
            method = :mt,
            nt = nt,
            fsmo = fsmo,
            mtk = mtk,
            wlen = wlen,
            woverlap = woverlap,
            w = w,
        )
        f = spec_data.f
        t = spec_data.t
        p_tmp = spec_data.p

    elseif method === :mw
        spec_data = NeuroAnalyzer.mwspectrogram(
            @view(obj.data[1, :, 1]);
            pad = pad,
            fs = fs,
            db = db,
            ncyc = ncyc,
        )
        f = spec_data.f
        t = spec_data.t
        p_tmp = spec_data.p

    elseif method === :gh
        spec_data = NeuroAnalyzer.ghtspectrogram(
            @view(obj.data[1, :, 1]);
            fs = fs,
            db = db,
            gw = gw,
        )
        f = spec_data.f
        t = spec_data.t
        p_tmp = spec_data.p

    elseif method === :cwt
        spec_data = NeuroAnalyzer.cwtspectrogram(@view(obj.data[1, :, 1]); fs = fs, wt = wt)
        f = spec_data.f
        t = spec_data.t
        # cwtspectrogram returns magnitudes (.m): power, optionally in dB
        p_tmp = spec_data.m

    elseif method === :hht
        spec_data =
            NeuroAnalyzer.hhtspectrogram(
                @view(obj.data[1, :, 1]),
                obj.epoch_time;
                fs = fs,
                db = db,
            )
        f = spec_data.f
        t = spec_data.t
        p_tmp = spec_data.p
    end

    # pre-allocate outputs
    p = zeros(length(f), length(t), ch_n, ep_n)

    # initialize progress bar
    progbar =
        Progress(ep_n * ch_n; dt = 1, barlen = 20, color = :white, enabled = progress_bar)

    # calculate over channels and epochs
    @inbounds Threads.@threads :static for idx in CartesianIndices((ch_n, ep_n))
        ch_local, ep_idx = idx[1], idx[2]
        ch_idx = ch[ch_local]   # resolve local index to actual channel number

        if method === :stft
            p[:, :, ch_local, ep_idx] = NeuroAnalyzer._spectrogram(
                @view(obj.data[ch_idx, :, ep_idx]),
                fs = fs,
                db = db,
                method = :stft,
                wlen = wlen,
                woverlap = woverlap,
                w = w,
            ).p

        elseif method === :mt
            p[:, :, ch_local, ep_idx] = NeuroAnalyzer._spectrogram(
                @view(obj.data[ch_idx, :, ep_idx]),
                fs = fs,
                db = db,
                method = :mt,
                nt = nt,
                fsmo = fsmo,
                mtk = mtk,
                wlen = wlen,
                woverlap = woverlap,
                w = w,
            ).p

        elseif method === :mw
            p[:, :, ch_local, ep_idx] = NeuroAnalyzer.mwspectrogram(
                @view(obj.data[ch_idx, :, ep_idx]),
                pad = pad,
                fs = fs,
                db = db,
                ncyc = ncyc,
            ).p

        elseif method === :gh
            p[:, :, ch_local, ep_idx] = NeuroAnalyzer.ghtspectrogram(
                @view(obj.data[ch_idx, :, ep_idx]),
                fs = fs,
                db = db,
                gw = gw,
            ).p

        elseif method === :cwt

            # cwtspectrogram returns magnitudes (.m): power, optionally in dB
            m = NeuroAnalyzer.cwtspectrogram(
                @view(obj.data[ch_idx, :, ep_idx]),
                fs = fs,
                wt = wt,
            ).m
            p[:, :, ch_local, ep_idx] = db ? _pow2db_finite(abs2.(m)) : abs2.(m)

        elseif method === :hht

            # hhtspectrogram requires time points for EMD
            p[:, :, ch_local, ep_idx] =
                NeuroAnalyzer.hhtspectrogram(
                    @view(obj.data[ch_idx, :, ep_idx]),
                    obj.epoch_time,
                    fs = fs,
                    db = db,
                ).p
        end

        progress_bar && next!(progbar)
    end
    progress_bar && finish!(progbar)

    # exact axes (values are rounded only for presentation)
    t = t .+ obj.epoch_time[1]

    return (; p, f, t)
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
    # validate
    fs >= 1 || throw(ArgumentError("fs must be > 1."))

    pad > 0 && (s = pad0(s, pad))

    win = w ? hanning(length(s)) : ones(length(s))

    if ncyc isa Int64
        ncyc >= 1 || throw(ArgumentError("ncyc must be >= 1."))
    else
        ncyc[1] >= 1 || throw(ArgumentError("ncyc[1] must be >= 1."))
        ncyc[2] >= 1 || throw(ArgumentError("ncyc[2] must be >= 1."))
    end

    flim = (0, fs / 2)
    nfrq = _tlength(flim)
    f = linspace(flim[1], flim[2], nfrq)

    cs = zeros(ComplexF64, length(f), length(s))
    p = zeros(length(f), length(s))
    ph = zeros(length(f), length(s))

    if ncyc isa Int64
        ncyc = repeat([ncyc], nfrq)
    else
        ncyc = round.(Int64, logspace(ncyc[1], ncyc[2], nfrq))
    end

    @inbounds for frq_idx = 1:nfrq
        kernel = generate_morlet(fs, f[frq_idx], 1, ncyc = ncyc[frq_idx], complex = true)
        cs[frq_idx, :] = _fconv(s .* win, kernel = kernel, norm = true)
        p[frq_idx, :] = abs2.(@view(cs[frq_idx, :]))
        ph[frq_idx, :] = DSP.angle.(@view(cs[frq_idx, :]))
    end

    db && (p = _pow2db_finite(p))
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

    Threads.@threads :static for ch_idx in axes(s, 1)
        @inbounds begin
            mwspec_data = mwspectrogram(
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

    flim = (0, fs / 2)
    nfrq = _tlength(flim)
    f = linspace(flim[1], flim[2], nfrq)

    win = w ? hanning(length(s)) : ones(length(s))
    sw = s .* win

    # pre-allocate outputs
    p = zeros(length(f), length(s))
    ph = zeros(length(f), length(s))

    @inbounds for frq_idx in eachindex(f)
        # analytic band-limited signal: instantaneous power and phase
        z = _filter_g_analytic(sw; fs = fs, f = f[frq_idx], gw = gw)
        p[frq_idx, :] = abs2.(z)
        ph[frq_idx, :] = DSP.angle.(z)
    end
    db && (p = _pow2db_finite(p))
    t = collect(0:(size(p, 2) - 1)) ./ fs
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
    # dry run to determine output dimensions
    ght_data = ghtspectrogram(
        @view(s[1, :]);
        fs = fs,
        db = db,
        gw = gw,
        w = w,
    )
    f_tmp = ght_data.f
    t_tmp = ght_data.t

    # pre-allocate outputs
    p = zeros(length(f_tmp), length(t_tmp), size(s, 1))
    ph = zeros(length(f_tmp), length(t_tmp), size(s, 1))

    # calculate over channels
    @inbounds Threads.@threads :static for ch_idx in axes(s, 1)
        ght_data = ghtspectrogram(
            @view(s[ch_idx, :]),
            fs = fs,
            db = db,
            gw = gw,
            w = w,
        )
        p[:, :, ch_idx] = ght_data.p
        ph[:, :, ch_idx] = ght_data.ph
    end

    return (; p, ph, f = f_tmp, t = t_tmp)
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
    # validate
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))

    # wavelet filter bank, used for the transform, the frequencies and the COI
    _log_off()
    daughters = try
        first(computeWavelets(length(s), wt))
    finally
        _log_on()
    end
    m = abs.(ContinuousWavelets.cwt(s, wt, daughters)')

    # frequencies; the lowest scale returns a non-physical frequency: DC (0 Hz)
    f = round.(getMeanFreq(daughters, fs); digits = 2)
    f[1] = 0.0

    # cone of influence
    coi = _cwtcoi(daughters; fs = fs, n = length(s))

    # sort frequencies in ascending order
    f_idx = sortperm(f)
    f = f[f_idx]
    m = m[f_idx, :]
    coi = coi[f_idx]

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
    # dry run to determine output dimensions
    cwt_data = cwtspectrogram(@view(s[1, :]); fs = fs, wt = wt)
    f = cwt_data.f
    t = cwt_data.t
    coi = cwt_data.coi

    # pre-allocate output
    m = zeros(length(f), length(t), size(s, 1))
    @inbounds Threads.@threads :static for ch_idx in axes(s, 1)
        m[:, :, ch_idx] = cwtspectrogram(@view(s[ch_idx, :]), fs = fs, wt = wt).m
    end

    return (; m, f, t, coi)
end

"""
    hhtspectrogram(s, t; <keyword arguments>)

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
    return hhtspectrogram(imfs[1:(end - 1), :], tps; fs = fs, db = db)
end

"""
    hhtspectrogram(imf, t; <keyword arguments>)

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
    f = collect(0:0.5:(fs / 2))
    p = zeros(length(f), length(t))
    @inbounds for idx in axes(imf, 1)
        # instantaneous frequency (Hz) and power of the IMF
        fi = _frqinst(imf[idx, :]) .* fs
        pw = htransform(imf[idx, :]).p
        for idx_t in eachindex(t)
            # instantaneous frequencies outside 0..fs/2 are not meaningful
            0 <= fi[idx_t] <= fs / 2 || continue
            p[argmin(abs.(f .- fi[idx_t])), idx_t] += pw[idx_t]
        end
    end
    db && (p = _pow2db_finite(p))
    return (; p, f, t)
end
