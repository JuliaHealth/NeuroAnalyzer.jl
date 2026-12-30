export spectral_entropy

"""
    _spectral_entropy(s; <keyword arguments>)

Calculate spectral entropy for a 1-D signal vector (see `spectral_entropy()`).

# Arguments

- `s::AbstractVector`: signal vector
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `f::Tuple{Real, Real}=(0, fs / 2)`: lower and upper frequency bounds, e.g. `(1, 45)`
- `norm::Bool=true`: if `true`, divide by the largest possible entropy, log₂(number of frequencies): values from 0 to 1; otherwise the entropy is in bits
- `method::Symbol=:welch`: PSD estimation method:
    - `:welch`: Welch's periodogram
    - `:fft`: fast Fourier transform
    - `:mt`: multi-tapered periodogram
    - `:stft`: short-time Fourier transform
    - `:mw`: Morlet wavelet convolution
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `wlen::Int64=fs`: window length in samples (default = 1 second); used by `:welch` and `:stft`
- `woverlap::Int64=min(round(Int64, wlen * 0.90), wlen - 1)`: window overlap in samples
- `w::Bool=true`: if `true`, apply Hanning window
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=32`: number of Morlet wavelet cycles; for a tuple the number of cycles is logarithmically (geometrically) spaced from `ncyc[1]` to `ncyc[2]` across frequencies
- `demean::Bool=true`: subtract DC component before estimating PSD
- `spans::Union{Nothing, Vector{UnitRange{Int64}}}=nothing`: good spans of a continuous signal (sample ranges, see `_good_spans()` and `_psd()`); `nothing`: the whole signal

# Returns

- `Float64`: spectral entropy (`NaN` if the signal has no power in the frequency range)
"""
function _spectral_entropy(
    s::AbstractVector;
    fs::Int64,
    f::Tuple{Real, Real} = (0, fs / 2),
    norm::Bool = true,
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

    pw, pf = _psd(s; fs, db = false, method, nt, wlen, woverlap, w, ncyc, demean, spans)

    # power in the frequency range as probabilities
    pw = pw[vsearch(f[1], pf):vsearch(f[2], pf)]
    length(pw) >= 2 ||
        throw(ArgumentError("f must contain at least 2 frequencies of the spectrum."))
    total = sum(pw)
    total > 0 || return NaN
    e = _shannon_bits(pw ./ total)

    return norm ? e / log2(length(pw)) : e
end

"""
    _spectral_entropy(s; <keyword arguments>)

Calculate spectral entropy for a 3-D signal array (see `spectral_entropy()`).

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `f::Tuple{Real, Real}=(0, fs / 2)`: lower and upper frequency bounds, e.g. `(1, 45)`
- `norm::Bool=true`: if `true`, divide by the largest possible entropy, log₂(number of frequencies): values from 0 to 1; otherwise the entropy is in bits
- `method::Symbol=:welch`: PSD estimation method:
    - `:welch`: Welch's periodogram
    - `:fft`: fast Fourier transform
    - `:mt`: multi-tapered periodogram
    - `:stft`: short-time Fourier transform
    - `:mw`: Morlet wavelet convolution
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `wlen::Int64=fs`: window length in samples (default = 1 second); used by `:welch` and `:stft`
- `woverlap::Int64=min(round(Int64, wlen * 0.90), wlen - 1)`: window overlap in samples
- `w::Bool=true`: if `true`, apply Hanning window
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=32`: number of Morlet wavelet cycles; for a tuple the number of cycles is logarithmically (geometrically) spaced from `ncyc[1]` to `ncyc[2]` across frequencies
- `demean::Bool=true`: subtract DC component before estimating PSD
- `spans::Union{Nothing, Vector{UnitRange{Int64}}}=nothing`: good spans of a continuous signal (sample ranges, see `_good_spans()` and `_psd()`); `nothing`: the whole signal

# Returns

- `Matrix{Float64}`: spectral entropy, shape (channels, epochs)
"""
function _spectral_entropy(
    s::AbstractArray;
    fs::Int64,
    f::Tuple{Real, Real} = (0, fs / 2),
    norm::Bool = true,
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
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))
    _check_tuple(f, (0, fs / 2), "f")

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    # pre-allocate output
    e = zeros(ch_n, ep_n)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        e[ch_idx, ep_idx] = _spectral_entropy(
            @view(s[ch_idx, :, ep_idx]);
            fs, f, norm, method, nt, wlen, woverlap, w, ncyc, demean, spans,
        )
    end

    return e
end

"""
    spectral_entropy(obj; <keyword arguments>)

Calculate spectral entropy.

Spectral entropy is the Shannon entropy of the power spectrum: the power spectral density in the frequency range `f` is divided by its sum and treated as a probability distribution over the frequencies. It is low if the power is concentrated at few frequencies (e.g. a strong rhythm, slow waves of deep sleep or anesthesia) and highest for a flat spectrum (white noise).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `f::Tuple{Real, Real}=(0, sr(obj) / 2)`: lower and upper frequency bounds, e.g. `(1, 45)`
- `norm::Bool=true`: if `true`, divide by the largest possible entropy, log₂(number of frequencies): values from 0 to 1; otherwise the entropy is in bits
- `method::Symbol=:welch`: PSD estimation method:
    - `:welch`: Welch's periodogram
    - `:fft`: fast Fourier transform
    - `:mt`: multi-tapered periodogram
    - `:stft`: short-time Fourier transform
    - `:mw`: Morlet wavelet convolution
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `wlen::Int64=sr(obj)`: window length in samples (default = 1 second); used by `:welch` and `:stft`
- `woverlap::Int64=min(round(Int64, wlen * 0.90), wlen - 1)`: window overlap in samples
- `w::Bool=true`: if `true`, apply Hanning window
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=32`: number of Morlet wavelet cycles; for a tuple the number of cycles is logarithmically (geometrically) spaced from `ncyc[1]` to `ncyc[2]` across frequencies
- `demean::Bool=true`: subtract DC component before estimating PSD
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true`, bad segments (markers of type `"BAD"` of all channels or of the selected channels) of a continuous signal are not used: the PSD is computed within the good spans (between bad segments and discontinuities, markers of type `"boundary"`) and averaged, so that no window crosses a bad segment or a discontinuity; spans shorter than `wlen` are not used (default: the `exclude_bad_segments` preference, see `set_exclude_bad_segments()`)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

- `Matrix{Float64}`: spectral entropy, shape (channels, epochs); `NaN` if the signal has no power in the frequency range

# Notes

Slow drifts leak into the low frequencies and lower the entropy: high-pass filter the signal first.

The result depends on the frequency range (leave out the frequencies removed by the filters) and on the frequency resolution of the spectrum (`method`, `wlen`): compare only values calculated with the same settings.

# See also

`approximate_entropy()`, `multiscale_entropy()`, `permutation_entropy()`, `entropy()`, `negentropy()`, `psd()`

# References

1. Inouye T, Shinosaki K, Sakamoto H, Toi S, Ukai S, Iyama A, et al. Quantification of EEG irregularity by use of the entropy of the power spectrum. Electroencephalogr Clin Neurophysiol. 1991;79(3):204-210.
"""
function spectral_entropy(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    f::Tuple{Real, Real} = (0, sr(obj) / 2),
    norm::Bool = true,
    method::Symbol = :welch,
    nt::Int64 = 7,
    wlen::Int64 = sr(obj),
    woverlap::Int64 = min(round(Int64, wlen * 0.90), wlen - 1),
    w::Bool = true,
    ncyc::Union{Int64, Tuple{Int64, Int64}} = 32,
    demean::Bool = true,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    exclude_bad_segments::Bool = _exclude_bad_segments(),
)::Matrix{Float64}
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    return _spectral_entropy(
        @view(obj.data[ch, :, :]);
        fs = sr(obj), f, norm, method, nt, wlen, woverlap, w, ncyc, demean,
        spans = _good_spans(obj, ch, exclude_bad_segments),
    )
end
