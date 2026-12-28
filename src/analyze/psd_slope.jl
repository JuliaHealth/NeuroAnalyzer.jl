export psd_slope

"""
    _psd_slope(s; <keyword arguments>)

Calculate PSD linear fit and slope for a 1-D signal vector.

Default method is Welch's periodogram.

# Arguments

- `s::AbstractVector`: signal vector
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `flim::Tuple{Real, Real}=(0, fs / 2)`: calculate slope of the total power (default) or frequency range `flim[1]` to `flim[2]`
- `db::Bool=false`: if `true`, convert power to dB
- `method::Symbol=:welch`: PSD estimation method:
    - `:welch`: Welch's periodogram (default)
    - `:fft`: plain FFT periodogram
    - `:mt`: multi-tapered periodogram
    - `:stft`: short-time Fourier transform averaged over segments
    - `:mw`: Morlet wavelet convolution
    - `:gh`: Gaussian filter + Hilbert transform
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `wlen::Int64=fs`: window length in samples (default = 1 second); used by `:welch` and `:stft`
- `woverlap::Int64=min(min(round(Int64, wlen * 0.90), wlen - 1), wlen - 1)`: window overlap in samples
- `w::Bool=true`: if `true`, apply Hanning window
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=32`: Morlet wavelet cycles, for tuple a variable number of cycles is used per frequency: `ncyc=linspace(ncyc[1], ncyc[2], nfrq)`, where `nfrq` is the length of `0:(fs / 2)`
- `gw::Real=5`: Gaussian width in Hz (used by `:gh`)
- `demean::Bool=true`: subtract DC component before estimating PSD
- `spans::Union{Nothing, Vector{UnitRange{Int64}}}=nothing`: good spans of a continuous signal (sample ranges, see `_good_spans()` and `_psd()`); `nothing`: the whole signal

# Returns

Named tuple:

- `lf::Vector{Float64}`: linear fit
- `ls::Float64`: slopes of linear fit
- `f::Vector{Float64}`: range of frequencies for the linear fit
"""
function _psd_slope(
    s::AbstractVector;
    fs::Int64,
    flim::Tuple{Real, Real} = (0, fs / 2),
    db::Bool = false,
    method::Symbol = :welch,
    nt::Int64 = 7,
    wlen::Int64 = fs,
    woverlap::Int64 = min(round(Int64, wlen * 0.90), wlen - 1),
    w::Bool = true,
    ncyc::Union{Int64, Tuple{Int64, Int64}} = 32,
    gw::Real = 5,
    demean::Bool = true,
    spans::Union{Nothing, Vector{UnitRange{Int64}}} = nothing,
)::@NamedTuple{
    lf::Vector{Float64},
    ls::Float64,
    f::Vector{Float64},
}
    # validate
    _check_tuple(flim, (0, fs / 2), "flim")

    # dry run
    psd_data = _psd(
        s;
        fs = fs,
        db = db,
        method = method,
        nt = nt,
        wlen = wlen,
        woverlap = woverlap,
        w = w,
        ncyc = ncyc,
        gw = gw,
        demean = demean,
        spans = spans,
    )
    pw = psd_data.p
    f = psd_data.f

    f1_idx = vsearch(flim[1], f)
    f2_idx = vsearch(flim[2], f)
    f = f[f1_idx:f2_idx]
    pw = pw[f1_idx:f2_idx]

    lr = NA.linreg(f, pw)
    lf = lr.lf
    # slope (power per Hz) of the fitted line
    ls = lr.c[2]

    return (; lf, ls, f)
end

"""
    _psd_slope(s; <keyword arguments>)

Calculate PSD linear fit and slope for a 3-D signal array.

Default method is Welch's periodogram.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `flim::Tuple{Real, Real}=(0, fs / 2)`: calculate slope of the total power (default) or frequency range `flim[1]` to `flim[2]`
- `db::Bool=false`: if `true`, convert power to dB
- `method::Symbol=:welch`: PSD estimation method:
    - `:welch`: Welch's periodogram (default)
    - `:fft`: plain FFT periodogram
    - `:mt`: multi-tapered periodogram
    - `:stft`: short-time Fourier transform averaged over segments
    - `:mw`: Morlet wavelet convolution
    - `:gh`: Gaussian filter + Hilbert transform
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `wlen::Int64=fs`: window length in samples (default = 1 second); used by `:welch` and `:stft`
- `woverlap::Int64=min(min(round(Int64, wlen * 0.90), wlen - 1), wlen - 1)`: window overlap in samples
- `w::Bool=true`: if `true`, apply Hanning window
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=32`: Morlet wavelet cycles, for tuple a variable number of cycles is used per frequency: `ncyc=linspace(ncyc[1], ncyc[2], nfrq)`, where `nfrq` is the length of `0:(fs / 2)`
- `gw::Real=5`: Gaussian width in Hz (used by `:gh`)
- `demean::Bool=true`: subtract DC component before estimating PSD
- `spans::Union{Nothing, Vector{UnitRange{Int64}}}=nothing`: good spans of a continuous signal (sample ranges, see `_good_spans()` and `_psd()`); `nothing`: the whole signal

# Returns

Named tuple:

- `lf::Array{Float64, 3}`: linear fit
- `ls::Matrix{Float64}`: slope of linear fit
- `f::Vector{Float64}`: range of frequencies for the linear fit
"""
function _psd_slope(
    s::AbstractArray;
    fs::Int64,
    flim::Tuple{Real, Real} = (0, fs / 2),
    db::Bool = false,
    method::Symbol = :welch,
    nt::Int64 = 7,
    wlen::Int64 = fs,
    woverlap::Int64 = min(round(Int64, wlen * 0.90), wlen - 1),
    w::Bool = true,
    ncyc::Union{Int64, Tuple{Int64, Int64}} = 32,
    gw::Real = 5,
    demean::Bool = true,
    spans::Union{Nothing, Vector{UnitRange{Int64}}} = nothing,
)::@NamedTuple{
    lf::Array{Float64, 3},
    ls::Matrix{Float64},
    f::Vector{Float64},
}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    psd_slope_1(x) = _psd_slope(
        x;
        fs = fs,
        flim = flim,
        db = db,
        method = method,
        nt = nt,
        wlen = wlen,
        woverlap = woverlap,
        w = w,
        ncyc = ncyc,
        gw = gw,
        demean = demean,
        spans = spans,
    )

    # first channel/epoch also determines the output data
    psd_data = psd_slope_1(@view(s[1, :, 1]))
    # pre-allocate outputs
    lf = zeros(ch_n, length(psd_data.lf), ep_n)
    ls = zeros(ch_n, ep_n)
    lf[1, :, 1] = psd_data.lf
    ls[1, 1] = psd_data.ls
    f = psd_data.f

    # calculate over channel and epochs (skipping the one already done)
    idxs = CartesianIndices((ch_n, ep_n))[2:end]
    @inbounds Threads.@threads for idx in idxs
        ch_idx, ep_idx = idx[1], idx[2]
        psd_slope_data = psd_slope_1(@view(s[ch_idx, :, ep_idx]))
        lf[ch_idx, :, ep_idx] = psd_slope_data.lf
        ls[ch_idx, ep_idx] = psd_slope_data.ls
    end

    return (; lf, ls, f)
end

"""
    psd_slope(obj; <keyword arguments>)

Calculate PSD linear fit and slope for a NEURO object.

Default method is Welch's periodogram.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true`, bad segments (markers of type `"BAD"` of all channels or of the selected channels) of a continuous signal are not used: the PSD is computed within the good spans (between bad segments and discontinuities, markers of type `"boundary"`) and averaged, so that no window crosses a bad segment or a discontinuity; spans shorter than `wlen` are not used (default: the `exclude_bad_segments` preference, see `set_exclude_bad_segments()`)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)
- `flim::Tuple{Real, Real}=(0, sr(obj) / 2)`: calculate slope of the total power (default) or frequency range flim[1] to flim[2]
- `db::Bool=false`: if `true`, convert power to dB
- `method::Symbol=:welch`: PSD estimation method:
    - `:welch`: Welch's periodogram (default)
    - `:fft`: plain FFT periodogram
    - `:mt`: multi-tapered periodogram
    - `:stft`: short-time Fourier transform averaged over segments
    - `:mw`: Morlet wavelet convolution
    - `:gh`: Gaussian filter + Hilbert transform
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `wlen::Int64=sr(obj)`: window length in samples (default = 1 second); used by `:welch` and `:stft`
- `woverlap::Int64=min(round(Int64, wlen * 0.9), wlen - 1)`: window overlap in samples
- `w::Bool=true`: if `true`, apply Hanning window
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=32`: number of Morlet wavelet cycles; for a tuple the number of cycles is logarithmically (geometrically) spaced from `ncyc[1]` to `ncyc[2]` across frequencies
- `gw::Real=5`: Gaussian width in Hz (used by `:gh`)
- `demean::Bool=true`: subtract DC component before estimating PSD

# Returns

Named tuple:

- `lf::Array{Float64, 3}`: linear fit
- `ls::Matrix{Float64}`: slope of linear fit
- `f::Vector{Float64}`: range of frequencies for the linear fit

# See also

`psd()`, `fooof()`

# Examples

```julia
s = psd_slope(eeg; ch = "eeg", flim = (2, 40))
s.ls   # slopes: channels × epochs
```
"""
function psd_slope(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    flim::Tuple{Real, Real} = (0, sr(obj) / 2),
    db::Bool = false,
    method::Symbol = :welch,
    nt::Int64 = 7,
    wlen::Int64 = sr(obj),
    woverlap::Int64 = min(round(Int64, wlen * 0.90), wlen - 1),
    w::Bool = true,
    ncyc::Union{Int64, Tuple{Int64, Int64}} = 32,
    gw::Real = 5,
    demean::Bool = true,
    exclude_bad_channels::Bool = NA.exclude_bad_channels,
    exclude_bad_segments::Bool = NA.exclude_bad_segments,
)::@NamedTuple{
    lf::Array{Float64, 3},
    ls::Matrix{Float64},
    f::Vector{Float64},
}
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    return _psd_slope(
        @view(obj.data[ch, :, :]);
        fs = sr(obj),
        flim = flim,
        db = db,
        method = method,
        nt = nt,
        wlen = wlen,
        woverlap = woverlap,
        w = w,
        ncyc = ncyc,
        gw = gw,
        demean = demean,
        spans = _good_spans(obj, ch, exclude_bad_segments),
    )
end
