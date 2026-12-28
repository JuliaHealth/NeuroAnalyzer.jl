export peak_frq
export peak_amp
export peak_pow

"""
    _peak_frq(s; <keyword arguments>)

Calculate peak frequency within a frequency band for a 1-D signal vector.

# Arguments

- `s::AbstractVector`: signal vector
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `flim::Tuple{Real, Real}`: lower and upper frequency bounds in Hz
- `method::Symbol=:welch`: PSD estimation method:
    - `:welch`: Welch's periodogram
    - `:fft`: fast Fourier transform
    - `:mt`: multi-tapered periodogram
    - `:stft`: short-time Fourier transform
    - `:mw`: Morlet wavelet convolution
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `wlen::Int64=fs`: window length in samples (default = 1 second); used by `:welch` and `:stft`
- `woverlap::Int64=min(min(round(Int64, wlen * 0.90), wlen - 1), wlen - 1)`: window overlap in samples
- `w::Bool=true`: if `true`, apply Hanning window
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=32`: Morlet wavelet cycles, for tuple a variable number of cycles is used per frequency: `ncyc=linspace(ncyc[1], ncyc[2], nfrq)`, where `nfrq` is the length of `0:(fs / 2)`
- `demean::Bool=true`: subtract DC component before estimating PSD
- `spans::Union{Nothing, Vector{UnitRange{Int64}}}=nothing`: good spans of a continuous signal (sample ranges, see `_good_spans()` and `_psd()`); `nothing`: the whole signal

# Returns

- `Float64`: peak frequency
"""
function _peak_frq(
    s::AbstractVector;
    fs::Int64,
    flim::Tuple{Real, Real},
    method::Symbol = :welch,
    nt::Int64 = 7,
    wlen::Int64 = fs,
    woverlap::Int64 = min(round(Int64, wlen * 0.90), wlen - 1),
    w::Bool = true,
    ncyc::Union{Int64, Tuple{Int64, Int64}} = 32,
    demean::Bool = true,
    spans::Union{Nothing, Vector{UnitRange{Int64}}} = nothing,
)::Float64
    # validate
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))
    _check_tuple(flim, (0, fs / 2), "flim")

    psd_data = _psd(
        s;
        fs = fs,
        db = false,
        method = method,
        nt = nt,
        wlen = wlen,
        woverlap = woverlap,
        w = w,
        ncyc = ncyc,
        demean = demean,
        spans = spans,
    )
    pw = psd_data.p
    pf = psd_data.f

    f1_idx = vsearch(flim[1], pf)
    f2_idx = vsearch(flim[2], pf)

    peak_offset = argmax(@view(pw[f1_idx:f2_idx]))
    pf = pf[f1_idx + peak_offset - 1]

    return pf
end

"""
    _peak_frq(s; <keyword arguments>)

Calculate peak frequency within a frequency band for a 3-D signal array.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `flim::Tuple{Real, Real}`: lower and upper frequency bounds
- `method::Symbol=:welch`: PSD estimation method:
    - `:welch`: Welch's periodogram
    - `:fft`: fast Fourier transform
    - `:mt`: multi-tapered periodogram
    - `:stft`: short-time Fourier transform
    - `:mw`: Morlet wavelet convolution
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `wlen::Int64=fs`: window length in samples (default = 1 second); used by `:welch` and `:stft`
- `woverlap::Int64=min(min(round(Int64, wlen * 0.90), wlen - 1), wlen - 1)`: window overlap in samples
- `w::Bool=true`: if `true`, apply Hanning window
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=32`: Morlet wavelet cycles, for tuple a variable number of cycles is used per frequency: `ncyc=linspace(ncyc[1], ncyc[2], nfrq)`, where `nfrq` is the length of `0:(fs / 2)`
- `demean::Bool=true`: subtract DC component before estimating PSD
- `spans::Union{Nothing, Vector{UnitRange{Int64}}}=nothing`: good spans of a continuous signal (sample ranges, see `_good_spans()` and `_psd()`); `nothing`: the whole signal

# Returns

- `Matrix{Float64}`: peak frequency, shape (channels, epochs)
"""
function _peak_frq(
    s::AbstractArray;
    fs::Int64,
    flim::Tuple{Real, Real},
    method::Symbol = :welch,
    nt::Int64 = 7,
    wlen::Int64 = fs,
    woverlap::Int64 = min(round(Int64, wlen * 0.90), wlen - 1),
    w::Bool = true,
    ncyc::Union{Int64, Tuple{Int64, Int64}} = 32,
    demean::Bool = true,
    spans::Union{Nothing, Vector{UnitRange{Int64}}} = nothing,
)::Matrix{Float64}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    # pre-allocate outputs
    pf = zeros(ch_n, ep_n)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        pf[ch_idx, ep_idx] = _peak_frq(
            @view(s[ch_idx, :, ep_idx]),
            fs = fs,
            flim = flim,
            method = method,
            nt = nt,
            wlen = wlen,
            woverlap = woverlap,
            w = w,
            ncyc = ncyc,
            demean = demean,
            spans = spans,
        )
    end

    return pf
end

"""
    peak_frq(obj; <keyword arguments>)

Calculate peak frequency within a frequency band for a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true`, bad segments (markers of type `"BAD"` of all channels or of the selected channels) of a continuous signal are not used: the PSD is computed within the good spans (between bad segments and discontinuities, markers of type `"boundary"`) and averaged, so that no window crosses a bad segment or a discontinuity; spans shorter than `wlen` are not used (default: the `exclude_bad_segments` preference, see `set_exclude_bad_segments()`)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)
- `flim::Tuple{Real, Real}`: lower and upper frequency bounds
- `method::Symbol=:welch`: PSD estimation method:
    - `:welch`: Welch's periodogram
    - `:fft`: fast Fourier transform
    - `:mt`: multi-tapered periodogram
    - `:stft`: short-time Fourier transform
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `wlen::Int64=sr(obj)`: window length in samples (default = 1 second); used by `:welch` and `:stft`
- `woverlap::Int64=min(round(Int64, wlen * 0.9), wlen - 1)`: window overlap in samples
- `w::Bool=true`: if `true`, apply Hanning window
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=32`: number of Morlet wavelet cycles; for a tuple the number of cycles is logarithmically (geometrically) spaced from `ncyc[1]` to `ncyc[2]` across frequencies
- `demean::Bool=true`: subtract DC component before estimating PSD

# Returns

- `Matrix{Float64}`: peak frequency, shape (channels, epochs)

# See also

`peak_amp()`, `peak_pow()`, `band_mpower()`, `psd()`

# Examples

```julia
# individual alpha frequency
pf = peak_frq(eeg; ch = "eeg", flim = (8, 13))
```
"""
function peak_frq(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    flim::Tuple{Real, Real},
    method::Symbol = :welch,
    nt::Int64 = 7,
    wlen::Int64 = sr(obj),
    woverlap::Int64 = min(round(Int64, wlen * 0.90), wlen - 1),
    w::Bool = true,
    ncyc::Union{Int64, Tuple{Int64, Int64}} = 32,
    demean::Bool = true,
    exclude_bad_channels::Bool = NA.exclude_bad_channels,
    exclude_bad_segments::Bool = NA.exclude_bad_segments,
)::Matrix{Float64}
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    return _peak_frq(
        @view(obj.data[ch, :, :]);
        fs = sr(obj),
        flim = flim,
        method = method,
        nt = nt,
        wlen = wlen,
        woverlap = woverlap,
        w = w,
        ncyc = ncyc,
        demean = demean,
        spans = _good_spans(obj, ch, exclude_bad_segments),
    )
end

"""
    _peak_amp(s; <keyword arguments>)

Calculate amplitude at the peak frequency within a frequency band.

# Arguments

- `s::AbstractVector`: signal vector
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `flim::Tuple{Real, Real}`: lower and upper frequency bounds
- `method::Symbol=:welch`: PSD estimation method:
    - `:welch`: Welch's periodogram
    - `:fft`: fast Fourier transform
    - `:mt`: multi-tapered periodogram
    - `:stft`: short-time Fourier transform
    - `:mw`: Morlet wavelet convolution
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `wlen::Int64=fs`: window length in samples (default = 1 second); used by `:welch` and `:stft`
- `woverlap::Int64=min(min(round(Int64, wlen * 0.90), wlen - 1), wlen - 1)`: window overlap in samples
- `w::Bool=true`: if `true`, apply Hanning window
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=32`: Morlet wavelet cycles, for tuple a variable number of cycles is used per frequency: `ncyc=linspace(ncyc[1], ncyc[2], nfrq)`, where `nfrq` is the length of `0:(fs / 2)`
- `demean::Bool=true`: subtract DC component before estimating PSD
- `spans::Union{Nothing, Vector{UnitRange{Int64}}}=nothing`: good spans of a continuous signal (sample ranges, see `_good_spans()` and `_psd()`); `nothing`: the whole signal

# Returns

- `Float64`: amplitude at peak frequency
"""
function _peak_amp(
    s::AbstractVector;
    fs::Int64,
    flim::Tuple{Real, Real},
    method::Symbol = :welch,
    nt::Int64 = 7,
    wlen::Int64 = fs,
    woverlap::Int64 = min(round(Int64, wlen * 0.90), wlen - 1),
    w::Bool = true,
    ncyc::Union{Int64, Tuple{Int64, Int64}} = 32,
    demean::Bool = true,
    spans::Union{Nothing, Vector{UnitRange{Int64}}} = nothing,
)::Float64
    # validate
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))
    _check_tuple(flim, (0, fs / 2), "flim")

    psd_data = _psd(
        s;
        fs = fs,
        db = false,
        method = method,
        nt = nt,
        wlen = wlen,
        woverlap = woverlap,
        w = w,
        ncyc = ncyc,
        demean = demean,
        spans = spans,
    )
    pw = psd_data.p
    pf = psd_data.f

    f1_idx = vsearch(flim[1], pf)
    f2_idx = vsearch(flim[2], pf)

    # amplitude = √(peak power) in the band
    return sqrt(maximum(@view(pw[f1_idx:f2_idx])))
end

"""
    _peak_amp(s; <keyword arguments>)

Calculate amplitude at peak frequency within a frequency band for a 3-D signal array.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `flim::Tuple{Real, Real}`: lower and upper frequency bounds
- `method::Symbol=:welch`: PSD estimation method:
    - `:welch`: Welch's periodogram
    - `:fft`: fast Fourier transform
    - `:mt`: multi-tapered periodogram
    - `:stft`: short-time Fourier transform
    - `:mw`: Morlet wavelet convolution
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `wlen::Int64=fs`: window length in samples (default = 1 second); used by `:welch` and `:stft`
- `woverlap::Int64=min(min(round(Int64, wlen * 0.90), wlen - 1), wlen - 1)`: window overlap in samples
- `w::Bool=true`: if `true`, apply Hanning window
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=32`: Morlet wavelet cycles, for tuple a variable number of cycles is used per frequency: `ncyc=linspace(ncyc[1], ncyc[2], nfrq)`, where `nfrq` is the length of `0:(fs / 2)`
- `demean::Bool=true`: subtract DC component before estimating PSD
- `spans::Union{Nothing, Vector{UnitRange{Int64}}}=nothing`: good spans of a continuous signal (sample ranges, see `_good_spans()` and `_psd()`); `nothing`: the whole signal

# Returns

- `Matrix{Float64}`: amplitude at peak frequency, shape (channels, epochs)
"""
function _peak_amp(
    s::AbstractArray;
    fs::Int64,
    flim::Tuple{Real, Real},
    method::Symbol = :welch,
    nt::Int64 = 7,
    wlen::Int64 = fs,
    woverlap::Int64 = min(round(Int64, wlen * 0.90), wlen - 1),
    w::Bool = true,
    ncyc::Union{Int64, Tuple{Int64, Int64}} = 32,
    demean::Bool = true,
    spans::Union{Nothing, Vector{UnitRange{Int64}}} = nothing,
)::Matrix{Float64}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    # pre-allocate outputs
    pa = zeros(ch_n, ep_n)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        pa[ch_idx, ep_idx] = _peak_amp(
            @view(s[ch_idx, :, ep_idx]),
            fs = fs,
            flim = flim,
            method = method,
            nt = nt,
            wlen = wlen,
            woverlap = woverlap,
            w = w,
            ncyc = ncyc,
            demean = demean,
            spans = spans,
        )
    end

    return pa
end

"""
    peak_amp(obj; <keyword arguments>)

Calculate amplitude at peak frequency within a frequency band for a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true`, bad segments (markers of type `"BAD"` of all channels or of the selected channels) of a continuous signal are not used: the PSD is computed within the good spans (between bad segments and discontinuities, markers of type `"boundary"`) and averaged, so that no window crosses a bad segment or a discontinuity; spans shorter than `wlen` are not used (default: the `exclude_bad_segments` preference, see `set_exclude_bad_segments()`)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)
- `flim::Tuple{Real, Real}`: lower and upper frequency bounds
- `method::Symbol=:welch`: PSD estimation method:
    - `:welch`: Welch's periodogram
    - `:fft`: fast Fourier transform
    - `:mt`: multi-tapered periodogram
    - `:stft`: short-time Fourier transform
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `wlen::Int64=sr(obj)`: window length in samples (default = 1 second); used by `:welch` and `:stft`
- `woverlap::Int64=min(round(Int64, wlen * 0.9), wlen - 1)`: window overlap in samples
- `w::Bool=true`: if `true`, apply Hanning window
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=32`: number of Morlet wavelet cycles; for a tuple the number of cycles is logarithmically (geometrically) spaced from `ncyc[1]` to `ncyc[2]` across frequencies
- `demean::Bool=true`: subtract DC component before estimating PSD

# Returns

- `Matrix{Float64}`: amplitude at peak frequency, shape (channels, epochs)

# See also

`peak_frq()`, `peak_pow()`, `band_mpower()`
"""
function peak_amp(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    flim::Tuple{Real, Real},
    method::Symbol = :welch,
    nt::Int64 = 7,
    wlen::Int64 = sr(obj),
    woverlap::Int64 = min(round(Int64, wlen * 0.90), wlen - 1),
    w::Bool = true,
    ncyc::Union{Int64, Tuple{Int64, Int64}} = 32,
    demean::Bool = true,
    exclude_bad_channels::Bool = NA.exclude_bad_channels,
    exclude_bad_segments::Bool = NA.exclude_bad_segments,
)::Matrix{Float64}
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    return _peak_amp(
        @view(obj.data[ch, :, :]);
        fs = sr(obj),
        flim = flim,
        method = method,
        nt = nt,
        wlen = wlen,
        woverlap = woverlap,
        w = w,
        ncyc = ncyc,
        demean = demean,
        spans = _good_spans(obj, ch, exclude_bad_segments),
    )
end

"""
    _peak_pow(s; <keyword arguments>)

Calculate power at the peak frequency within a frequency band.

# Arguments

- `s::AbstractVector`: signal vector
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `flim::Tuple{Real, Real}`: lower and upper frequency bounds
- `method::Symbol=:welch`: PSD estimation method:
    - `:welch`: Welch's periodogram
    - `:fft`: fast Fourier transform
    - `:mt`: multi-tapered periodogram
    - `:stft`: short-time Fourier transform
    - `:mw`: Morlet wavelet convolution
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `wlen::Int64=fs`: window length in samples (default = 1 second); used by `:welch` and `:stft`
- `woverlap::Int64=min(min(round(Int64, wlen * 0.90), wlen - 1), wlen - 1)`: window overlap in samples
- `w::Bool=true`: if `true`, apply Hanning window
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=32`: Morlet wavelet cycles, for tuple a variable number of cycles is used per frequency: `ncyc=linspace(ncyc[1], ncyc[2], nfrq)`, where `nfrq` is the length of `0:(fs / 2)`
- `demean::Bool=true`: subtract DC component before estimating PSD
- `spans::Union{Nothing, Vector{UnitRange{Int64}}}=nothing`: good spans of a continuous signal (sample ranges, see `_good_spans()` and `_psd()`); `nothing`: the whole signal

# Returns

- `Float64`: power at peak frequency
"""
function _peak_pow(
    s::AbstractVector;
    fs::Int64,
    flim::Tuple{Real, Real},
    method::Symbol = :welch,
    nt::Int64 = 7,
    wlen::Int64 = fs,
    woverlap::Int64 = min(round(Int64, wlen * 0.90), wlen - 1),
    w::Bool = true,
    ncyc::Union{Int64, Tuple{Int64, Int64}} = 32,
    demean::Bool = true,
    spans::Union{Nothing, Vector{UnitRange{Int64}}} = nothing,
)::Float64
    # validate
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))
    _check_tuple(flim, (0, fs / 2), "flim")

    psd_data = _psd(
        s;
        fs = fs,
        db = false,
        method = method,
        nt = nt,
        wlen = wlen,
        woverlap = woverlap,
        w = w,
        ncyc = ncyc,
        demean = demean,
        spans = spans,
    )
    pw = psd_data.p
    pf = psd_data.f

    f1_idx = vsearch(flim[1], pf)
    f2_idx = vsearch(flim[2], pf)

    return maximum(@view(pw[f1_idx:f2_idx]))
end

"""
    _peak_pow(s; <keyword arguments>)

Calculate power at peak frequency within a frequency band for a 3-D signal array.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `flim::Tuple{Real, Real}`: lower and upper frequency bounds
- `method::Symbol=:welch`: PSD estimation method:
    - `:welch`: Welch's periodogram
    - `:fft`: fast Fourier transform
    - `:mt`: multi-tapered periodogram
    - `:stft`: short-time Fourier transform
    - `:mw`: Morlet wavelet convolution
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `wlen::Int64=fs`: window length in samples (default = 1 second); used by `:welch` and `:stft`
- `woverlap::Int64=min(min(round(Int64, wlen * 0.90), wlen - 1), wlen - 1)`: window overlap in samples
- `w::Bool=true`: if `true`, apply Hanning window
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=32`: Morlet wavelet cycles, for tuple a variable number of cycles is used per frequency: `ncyc=linspace(ncyc[1], ncyc[2], nfrq)`, where `nfrq` is the length of `0:(fs / 2)`
- `demean::Bool=true`: subtract DC component before estimating PSD
- `spans::Union{Nothing, Vector{UnitRange{Int64}}}=nothing`: good spans of a continuous signal (sample ranges, see `_good_spans()` and `_psd()`); `nothing`: the whole signal

# Returns

- `pp::Matrix{Float64}`: peak power, shape (channels, epochs)
"""
function _peak_pow(
    s::AbstractArray;
    fs::Int64,
    flim::Tuple{Real, Real},
    method::Symbol = :welch,
    nt::Int64 = 7,
    wlen::Int64 = fs,
    woverlap::Int64 = min(round(Int64, wlen * 0.90), wlen - 1),
    w::Bool = true,
    ncyc::Union{Int64, Tuple{Int64, Int64}} = 32,
    demean::Bool = true,
    spans::Union{Nothing, Vector{UnitRange{Int64}}} = nothing,
)::Matrix{Float64}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    # pre-allocate output
    pp = zeros(ch_n, ep_n)

    # compute over channels and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        pp[ch_idx, ep_idx] = _peak_pow(
            @view(s[ch_idx, :, ep_idx]),
            fs = fs,
            flim = flim,
            method = method,
            nt = nt,
            wlen = wlen,
            woverlap = woverlap,
            w = w,
            ncyc = ncyc,
            demean = demean,
            spans = spans,
        )
    end

    return pp
end

"""
    peak_pow(obj; <keyword arguments>)

Calculate power at peak frequency within a frequency band for a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true`, bad segments (markers of type `"BAD"` of all channels or of the selected channels) of a continuous signal are not used: the PSD is computed within the good spans (between bad segments and discontinuities, markers of type `"boundary"`) and averaged, so that no window crosses a bad segment or a discontinuity; spans shorter than `wlen` are not used (default: the `exclude_bad_segments` preference, see `set_exclude_bad_segments()`)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)
- `flim::Tuple{Real, Real}`: lower and upper frequency bounds
- `method::Symbol=:welch`: PSD estimation method:
    - `:welch`: Welch's periodogram
    - `:fft`: fast Fourier transform
    - `:mt`: multi-tapered periodogram
    - `:stft`: short-time Fourier transform
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `wlen::Int64=sr(obj)`: window length in samples (default = 1 second); used by `:welch` and `:stft`
- `woverlap::Int64=min(round(Int64, wlen * 0.9), wlen - 1)`: window overlap in samples
- `w::Bool=true`: if `true`, apply Hanning window
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=32`: number of Morlet wavelet cycles; for a tuple the number of cycles is logarithmically (geometrically) spaced from `ncyc[1]` to `ncyc[2]` across frequencies
- `demean::Bool=true`: subtract DC component before estimating PSD

# Returns

- `Matrix{Float64}`: peak power, shape (channels, epochs)

# See also

`peak_frq()`, `peak_amp()`, `band_mpower()`
"""
function peak_pow(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    flim::Tuple{Real, Real},
    method::Symbol = :welch,
    nt::Int64 = 7,
    wlen::Int64 = sr(obj),
    woverlap::Int64 = min(round(Int64, wlen * 0.90), wlen - 1),
    w::Bool = true,
    ncyc::Union{Int64, Tuple{Int64, Int64}} = 32,
    demean::Bool = true,
    exclude_bad_channels::Bool = NA.exclude_bad_channels,
    exclude_bad_segments::Bool = NA.exclude_bad_segments,
)::Matrix{Float64}
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    return _peak_pow(
        @view(obj.data[ch, :, :]);
        fs = sr(obj),
        flim = flim,
        method = method,
        nt = nt,
        wlen = wlen,
        woverlap = woverlap,
        w = w,
        ncyc = ncyc,
        demean = demean,
        spans = _good_spans(obj, ch, exclude_bad_segments),
    )
end
