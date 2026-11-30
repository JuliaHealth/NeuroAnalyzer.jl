export sef

"""
    _sef(s; <keyword arguments>)

Calculate spectral edge frequency (SEF) for a 1-D signal vector.

SEF is the frequency below which x percent of the total power of a given signal are located; typically, x is in the range 75 to 95.

# Arguments

- `s::AbstractVector`: signal vector
- `x::Float64=0.95`: threshold
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `f::Tuple{Real, Real}=(0, fs / 2)`: lower and upper frequency bounds, default is total power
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

- `Float64`: spectral edge frequency
"""
function _sef(
    s::AbstractVector;
    x::Float64 = 0.95,
    fs::Int64,
    f::Tuple{Real, Real} = (0, fs / 2),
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
    _check_tuple(f, (0, fs / 2), "f")

    pw, pf = _psd(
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

    f1_idx = vsearch(f[1], pf)
    f2_idx = vsearch(f[2], pf)

    # dx: frequency resolution
    dx = pf[2] - pf[1]

    pw = pw[f1_idx:f2_idx]
    pf = pf[f1_idx:f2_idx]

    # cumulative power (rectangle rule: the bin width cancels out)
    0 < x <= 1 || throw(ArgumentError("x must be in (0, 1]."))
    cp = cumsum(pw)
    idx = findfirst(>=(x * cp[end]), cp)
    return pf[something(idx, length(pf))]
end

"""
    _sef(s; <keyword arguments>)

Calculate spectral edge frequency (SEF) for a 3-D signal array.

SEF is the frequency below which x percent of the total power of a given signal are located; typically, x is in the range 75 to 95.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `x::Float64=0.95`: threshold
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `f::Tuple{Real, Real}=(0, fs / 2)`: lower and upper frequency bounds, default is total power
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

- `Matrix{Float64}`: spectral edge frequency
"""
function _sef(
    s::AbstractArray;
    x::Float64 = 0.95,
    fs::Int64,
    f::Tuple{Real, Real} = (0, fs / 2),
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
    sef_frq = zeros(ch_n, ep_n)

    @inbounds Threads.@threads :static for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        sef_frq[ch_idx, ep_idx] = _sef(
            @view(s[ch_idx, :, ep_idx]),
            x = x,
            fs = fs,
            f = f,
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

    return sef_frq
end

"""
    sef(obj; <keyword arguments>)

Calculate spectral edge frequency (SEF) for a NEURO object.

SEF is the frequency below which x percent of the total power of a given signal are located; typically, x is in the range 75 to 95.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true`, bad segments (markers of type `"BAD"` of all channels or of the selected channels) of a continuous signal are not used: the PSD is computed within the good spans (between bad segments and discontinuities, markers of type `"boundary"`) and averaged, so that no window crosses a bad segment or a discontinuity; spans shorter than `wlen` are not used (default: the `exclude_bad_segments` preference, see `set_exclude_bad_segments()`)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)
- `x::Float64=0.95`: threshold
- `f::Tuple{Real, Real}=(0, sr(obj) / 2)`: lower and upper frequency bounds, default is total power
- `method::Symbol=:welch`: PSD estimation method:
    - `:welch`: Welch's periodogram
    - `:fft`: fast Fourier transform
    - `:mt`: multi-tapered periodogram
    - `:stft`: short-time Fourier transform
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `wlen::Int64=sr(obj)`: window length in samples (default = 1 second); used by `:welch` and `:stft`
- `woverlap::Int64=min(min(round(Int64, wlen * 0.90), wlen - 1), wlen - 1)`: window overlap in samples
- `w::Bool=true`: if `true`, apply Hanning window
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=32`: number of Morlet wavelet cycles; for a tuple the number of cycles is logarithmically (geometrically) spaced from `ncyc[1]` to `ncyc[2]` across frequencies
- `demean::Bool=true`: subtract DC component before estimating PSD

# Returns

- `Matrix{Float64}`: spectral edge frequency
"""
function sef(
    obj::NeuroAnalyzer.NEURO;
    ch::Union{String, Vector{String}, Regex},
    x::Float64 = 0.95,
    f::Tuple{Real, Real} = (0, sr(obj) / 2),
    method::Symbol = :welch,
    nt::Int64 = 7,
    wlen::Int64 = sr(obj),
    woverlap::Int64 = min(round(Int64, wlen * 0.90), wlen - 1),
    w::Bool = true,
    ncyc::Union{Int64, Tuple{Int64, Int64}} = 32,
    demean::Bool = true,
    exclude_bad_channels::Bool = NeuroAnalyzer.exclude_bad_channels,
    exclude_bad_segments::Bool = NeuroAnalyzer.exclude_bad_segments,
)::Matrix{Float64}
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    return _sef(
        @view(obj.data[ch, :, :]);
        x = x,
        fs = sr(obj),
        f = f,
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
