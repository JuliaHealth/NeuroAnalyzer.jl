export asy_idx

"""
    asy_idx(obj; <keyword arguments>)

Computes the log-ratio and normalized difference of mean band power between two sets of channels (typically left vs right hemisphere):

- `asi = log(mean_power(ch1)) - log(mean_power(ch2))`: positive when ch1 has more power than ch2
- `nasi = (mean_power(ch1) - mean_power(ch2)) / (mean_power(ch1) + mean_power(ch2))`: bounded on (-1, 1), analogous to a contrast ratio

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch1::Union{String, Vector{String}, Regex}`: channel name(s) in `obj1`, e.g. left frontal channels
- `ch2::Union{String, Vector{String}, Regex}`: channel name(s) in `obj2`, e.g. right frontal channels
- `flim::Tuple{Real, Real}`: lower and upper frequency bounds
- `method::Symbol=:welch`: PSD estimation method:
    - `:welch`: Welch's periodogram
    - `:fft`: fast Fourier transform
    - `:mt`: multi-tapered periodogram
    - `:stft`: short-time Fourier transform
    - `:mw`: Morlet wavelet convolution
    - `:gh`: Gaussian and Hilbert transform
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `wlen::Int64=sr(obj)`: window length in samples (default = 1 second); used by `:welch` and `:stft`
- `woverlap::Int64=min(round(Int64, wlen * 0.9), wlen - 1)`: window overlap in samples
- `w::Bool=true`: if `true`, apply Hanning window
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=32`: number of Morlet wavelet cycles; for a tuple the number of cycles is logarithmically (geometrically) spaced from `ncyc[1]` to `ncyc[2]` across frequencies
- `gw::Real=5`: Gaussian width in Hz (used by `:gh`)
- `demean::Bool=true`: subtract DC component before estimating PSD
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true`, bad segments (markers of type `"BAD"` of all channels or of the compared channels) of a continuous signal are not used: the PSD is computed within the good spans common to both channel sets (between bad segments and discontinuities, markers of type `"boundary"`) and averaged; spans shorter than `wlen` are not used (default: the `exclude_bad_segments` preference, see `set_exclude_bad_segments()`)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

Named tuple:

- `asi::Float64`: log band asymmetry
- `nasi::Float64`: normalized band asymmetry

# See also

`lat_idx()`, `band_power()`

# Examples

```julia
# frontal alpha asymmetry
a = asy_idx(eeg; ch1 = ["F3", "F7"], ch2 = ["F4", "F8"], flim = (8, 13))
a.asi
```
"""
function asy_idx(
    obj::NA.NEURO;
    ch1::Union{String, Vector{String}, Regex},
    ch2::Union{String, Vector{String}, Regex},
    flim::Tuple{Real, Real},
    method::Symbol = :welch,
    nt::Int64 = 7,
    wlen::Int64 = sr(obj),
    woverlap::Int64 = min(round(Int64, wlen * 0.90), wlen - 1),
    w::Bool = true,
    ncyc::Union{Int64, Tuple{Int64, Int64}} = 32,
    gw::Real = 5,
    demean::Bool = true,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    exclude_bad_segments::Bool = _exclude_bad_segments(),
)::@NamedTuple{
    asi::Float64,
    nasi::Float64,
}
    # resolve channel names to integer indices
    ch1 = _get_ch(obj, ch1, exclude_bad_channels)
    ch2 = _get_ch(obj, ch2, exclude_bad_channels)
    isempty(ch1) && throw(ArgumentError("No channels selected."))
    isempty(ch2) && throw(ArgumentError("No channels selected."))

    # shared keyword arguments for both band_power calls - defined once to
    # avoid duplicating the argument list and to keep the two calls in sync
    bp_kwargs = (
        fs = sr(obj),
        flim = flim,
        method = method,
        nt = nt,
        wlen = wlen,
        woverlap = woverlap,
        w = w,
        ncyc = ncyc,
        gw = gw,
        demean = demean,
        spans = _good_spans(obj, vcat(ch1, ch2), exclude_bad_segments),
    )

    bp1 = _band_power(@view(obj.data[ch1, :, :]); bp_kwargs...)
    bp2 = _band_power(@view(obj.data[ch2, :, :]); bp_kwargs...)

    # compute mean band power
    m1 = mean(bp1)
    m2 = mean(bp2)

    # log asymmetry
    asi = log(m1) - log(m2)

    # normalized asymmetry
    nasi = (m1 - m2) / (m1 + m2)

    return (; asi, nasi)
end
