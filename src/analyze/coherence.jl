export coherence

"""
    _coherence(s1, s2; <keyword arguments>)

Calculate coherence, imaginary part of coherence and magnitude-squared coherence (MSC) for two 1-D signal vectors.

For two signals `s1`, `s2` and their cross-power spectra:

- coh = s1s2 / √(s1s1 · s2s2) (complex coherence)
- imcoh = Im(coh) (imaginary part - insensitive to zero-lag volume conduction)
- msc = |coh|² (magnitude-squared coherence ∈ [0,1])

# Arguments

- `s1::AbstractVector`: signal vector
- `s2::AbstractVector`: signal vector
- `method::Symbol=:mt`: method used to calculate CPSD:
    - `:mt`: multi-tapered cross-power spectra
    - `:fft`: fast Fourier transformation
    - `:stft`: short-time Fourier transformation
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `flim::Tuple{Real, Real}=(0, fs / 2)`: frequency limits
- `demean::Bool=false`: if true, the channel-wise mean will be subtracted from the input signals before the cross spectral powers are computed
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `wlen::Int64=fs`: window length in samples (default = 1 second); used by `:stft`
- `wstep::Int64=max(1, wlen - round(Int64, wlen * 0.9))`: step between window starts in samples, from 1 to `wlen` (used by `:stft`); default: the windows overlap by 90%
- `w::Bool=true`: if `true`, apply Hanning window

# Returns

Named tuple:

- `coh::Vector{ComplexF64}`: coherence
- `imcoh::Vector{Float64}`: imaginary part of coherence
- `msc::Vector{Float64}`: magnitude-squared coherence
- `f::Vector{Float64}`: frequencies
"""
function _coherence(
    s1::AbstractVector,
    s2::AbstractVector;
    method::Symbol = :mt,
    fs::Int64,
    flim::Tuple{Real, Real} = (0, fs / 2),
    demean::Bool = false,
    nt::Int64 = 7,
    wlen::Int64 = fs,
    wstep::Int64 = max(1, wlen - round(Int64, wlen * 0.9)),
    w::Bool = true,
)::@NamedTuple{
    coh::Vector{ComplexF64},
    imcoh::Vector{Float64},
    msc::Vector{Float64},
    f::Vector{Float64},
}
    # validate
    _check_var(method, [:mt, :fft, :stft], "method")
    s1, s2 = _veqlen(s1, s2)
    nt >= 1 || throw(ArgumentError("nt must be ≥ 1."))
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))
    wlen <= length(s1) || throw(ArgumentError("wlen must be ≤ $(length(s1))."))
    wlen >= 2 || throw(ArgumentError("wlen must be ≥ 2."))
    wstep <= wlen || throw(ArgumentError("wstep must be ≤ $(wlen)."))
    wstep >= 1 || throw(ArgumentError("wstep must be ≥ 1."))
    _check_tuple(flim, (0, fs / 2), "flim")

    # shared kwargs for all three cpsd calls - defined once to keep them in sync
    cpsd_kwargs = (
        fs = fs,
        wlen = wlen,
        wstep = wstep,
        w = w,
        demean = demean,
        method = method,
        flim = flim,
        nt = nt,
        # tapers are calculated once for the three spectra
        mtc = method === :mt ? _cpsd_mt_config(length(s1); fs = fs, nt = nt) : nothing,
    )

    # compute the three cross-power spectra needed for coherence
    # s1s1 = auto-spectrum of s1, s1s2 = cross-spectrum, s2s2 = auto-spectrum of s2
    s1s1, f = _cpsd(s1, s1; cpsd_kwargs...)
    # f is the same for all three calls
    s1s2, _ = _cpsd(s1, s2; cpsd_kwargs...)
    s2s2, _ = _cpsd(s2, s2; cpsd_kwargs...)

    # complex coherence: s1s2 / √(s1s1 · s2s2)
    coh = @. s1s2 / sqrt(s1s1 * s2s2)

    # imaginary coherence: insensitive to instantaneous zero-lag coupling
    # (e.g. volume conduction), captures only time-lagged interactions
    imcoh = imag.(coh)

    # magnitude-squared coherence: real-valued, bounded on [0, 1].
    msc = abs2.(coh)

    return (; coh, imcoh, msc, f)
end

"""
    _coherence(s1, s2; <keyword arguments>)

Calculate coherence, imaginary part of coherence and magnitude-squared coherence (MSC) for two 3-D signal arrays.

For two signals `s1`, `s2` and their cross-power spectra:

- coh = s1s2 / √(s1s1 · s2s2) (complex coherence)
- imcoh = Im(coh) (imaginary part - insensitive to zero-lag volume conduction)
- msc = |coh|² (magnitude-squared coherence ∈ [0,1])

# Arguments

- `s1::AbstractArray`: signal array, shape (channels, samples, epochs)
- `s2::AbstractArray`: signal array, shape (channels, samples, epochs)
- `method::Symbol=:mt`: method used to calculate CPSD:
    - `:mt`: multi-tapered cross-power spectra
    - `:fft`: fast Fourier transformation
    - `:stft`: short-time Fourier transformation
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `flim::Tuple{Real, Real}=(0, fs / 2)`: frequency limits
- `demean::Bool=false`: if true, the channel-wise mean will be subtracted from the input signals before the cross spectral powers are computed
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `wlen::Int64=fs`: window length in samples (default = 1 second); used by `:stft`
- `wstep::Int64=max(1, wlen - round(Int64, wlen * 0.9))`: step between window starts in samples, from 1 to `wlen` (used by `:stft`); default: the windows overlap by 90%
- `w::Bool=true`: if `true`, apply Hanning window

# Returns

Named tuple:

- `coh::Array{ComplexF64, 2}`: coherence, shape `(channels, frequencies)`
- `imcoh::Array{Float64, 2}`: imaginary part of coherence, shape `(channels, frequencies)`
- `msc::Array{Float64, 2}`: magnitude-squared coherence, shape `(channels, frequencies)`
- `f::Vector{Float64}`: frequencies in Hz
"""
function _coherence(
    s1::AbstractArray,
    s2::AbstractArray;
    method::Symbol = :mt,
    fs::Int64,
    flim::Tuple{Real, Real} = (0, fs / 2),
    demean::Bool = false,
    nt::Int64 = 7,
    wlen::Int64 = fs,
    wstep::Int64 = max(1, wlen - round(Int64, wlen * 0.9)),
    w::Bool = true,
)::@NamedTuple{
    coh::Array{ComplexF64, 2},
    imcoh::Array{Float64, 2},
    msc::Array{Float64, 2},
    f::Vector{Float64},
}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s1)
    _chk3d(s2)
    # validate
    size(s1) == size(s2) || throw(ArgumentError("s1 and s2 must have the same size."))

    # number of channels
    ch_n = size(s1, 1)
    # number of epochs
    ep_n = size(s1, 3)

    # shared kwargs for all three cpsd calls - defined once to keep them in sync
    cpsd_kwargs = (
        fs = fs,
        wlen = wlen,
        wstep = wstep,
        w = w,
        demean = demean,
        method = method,
        flim = flim,
        nt = nt,
        # tapers are calculated once for all channels, epochs and the three spectra
        mtc = method === :mt && nt >= 1 && fs >= 1 ?
              _cpsd_mt_config(size(s1, 2); fs = fs, nt = nt) : nothing,
    )

    # dry run to pre-compute the frequency vector
    _, f = _cpsd(
        @view(s1[1, :, 1]),
        @view(s2[1, :, 1]);
        cpsd_kwargs...,
    )

    # pre-allocate outputs
    coh = zeros(ComplexF64, ch_n, length(f))
    imcoh = zeros(ch_n, length(f))
    msc = zeros(ch_n, length(f))

    # compute the three cross-power spectra needed for coherence
    # s1s1 = auto-spectrum of s1, s1s2 = cross-spectrum, s2s2 = auto-spectrum of s2
    s1s1, _ = _cpsd(s1, s1; cpsd_kwargs...)
    s1s2, _ = _cpsd(s1, s2; cpsd_kwargs...)
    s2s2, _ = _cpsd(s2, s2; cpsd_kwargs...)

    # average across epochs
    s1s1_avg = mean(s1s1; dims = 3)[:, :]
    s1s2_avg = mean(s1s2; dims = 3)[:, :]
    s2s2_avg = mean(s2s2; dims = 3)[:, :]

    # complex coherence: s1s2 / √(s1s1 · s2s2)
    coh = @. s1s2_avg / sqrt(s1s1_avg * s2s2_avg)

    # imaginary coherence: insensitive to instantaneous zero-lag coupling
    # (e.g. volume conduction), captures only time-lagged interactions
    imcoh = imag.(coh)

    # magnitude-squared coherence: real-valued, bounded on [0, 1].
    msc = abs2.(coh)

    return (; coh, imcoh, msc, f)
end

"""
    coherence(obj1, obj2; <keyword arguments>)

Calculate coherence, imaginary part of coherence and magnitude-squared coherence (MSC) for two NEURO objects.

For two signals `s1`, `s2` and their cross-power spectra:

- coh = s1s2 / √(s1s1 · s2s2) (complex coherence)
- imcoh = Im(coh) (imaginary part - insensitive to zero-lag volume conduction)
- msc = |coh|² (magnitude-squared coherence ∈ [0,1])

# Arguments

- `obj1::NeuroAnalyzer.NEURO`: input NEURO object
- `obj2::NeuroAnalyzer.NEURO`: input NEURO object
- `ch1::Union{String, Vector{String}, Regex}`: channel name(s) in `obj1`
- `ch2::Union{String, Vector{String}, Regex}`: channel name(s) in `obj2`
- `ep1::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number; `:all`: all epochs
- `ep2::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number; `:all`: all epochs
- `method::Symbol=:mt`: method used to calculate CPSD:
    - `:mt`: multi-tapered cross-power spectra
    - `:fft`: fast Fourier transformation
    - `:stft`: short-time Fourier transformation
- `flim::Tuple{Real, Real}=(0, sr(obj1) / 2)`: frequency limits
- `demean::Bool=false`: if true, the channel-wise mean will be subtracted from the input signals before the cross spectral powers are computed
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `wlen::Int64=sr(obj1)`: window length in samples (default = 1 second); used by `:stft`
- `wstep::Int64=max(1, wlen - round(Int64, wlen * 0.9))`: step between window starts in samples, from 1 to `wlen` (used by `:stft`); default: the windows overlap by 90%
- `w::Bool=true`: if `true`, apply Hanning window
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)

# Returns

`NeuroAnalyzer.CONNECTIVITY`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `coh::Array{ComplexF64, 2}`: coherence, shape `(channels, frequencies)`
- `imcoh::Array{Float64, 2}`: imaginary part of coherence, shape `(channels, frequencies)`
- `msc::Array{Float64, 2}`: magnitude-squared coherence, shape `(channels, frequencies)`
- `f::Vector{Float64}`: frequencies

# Notes

The cross-power spectrum is `S1 · conj(S2)`: the imaginary part of coherence is positive if the signal of `obj2` lags the signal of `obj1` (by less than half a cycle).

# See also

`plot(connectivity)`, `plot_coherence()`, `cpsd()`, `wcoherence()`, `pli()`

# Examples

```julia
e = epoch(eeg; ep_len = 10)
c = coherence(e, e; ch1 = ["F3", "C3"], ch2 = ["F4", "C4"], flim = (1, 40))
plot(c)
```
"""
function coherence(
    obj1::NA.NEURO,
    obj2::NA.NEURO;
    ch1::Union{String, Vector{String}, Regex},
    ch2::Union{String, Vector{String}, Regex},
    ep1::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    ep2::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    method::Symbol = :mt,
    flim::Tuple{Real, Real} = (0, sr(obj1) / 2),
    demean::Bool = false,
    nt::Int64 = 7,
    wlen::Int64 = sr(obj1),
    wstep::Int64 = max(1, wlen - round(Int64, wlen * 0.9)),
    w::Bool = true,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::NA.CONNECTIVITY
    ep1 = vcat(_ep(obj1, ep1))
    ep2 = vcat(_ep(obj2, ep2))
    # validate
    sr(obj1) == sr(obj2) ||
        throw(ArgumentError("OBJ1 and OBJ2 must have the same sampling rate."))

    # resolve the channel pairs (user order kept, bad pairs removed)
    ch1, ch2 = _ch_pairs(obj1, ch1, obj2, ch2, exclude_bad_channels)
    isempty(ch1) && throw(ArgumentError("No channels selected."))
    isempty(ch2) && throw(ArgumentError("No channels selected."))
    _check_channels(ch1, ch2)

    # validate epoch indices and ensure both objects have matching epoch structure
    _check_epochs(obj1, ep1)
    _check_epochs(obj2, ep2)
    _check_epochs(ep1, ep2)
    length(ep1) > 1 ||
        throw(
            ArgumentError(
                "Lengths of ep1 and ep2 must be > 1.",
            ),
        )
    epoch_len(obj1) == epoch_len(obj2) ||
        throw(ArgumentError("OBJ1 and OBJ2 must have the same epoch lengths."))

    r = _coherence(
        @view(obj1.data[ch1, :, ep1]),
        @view(obj2.data[ch2, :, ep2]);
        method = method,
        fs = sr(obj1),
        flim = flim,
        demean = demean,
        nt = nt,
        wlen = wlen,
        wstep = wstep,
        w = w,
    )

    return _result(NA.CONNECTIVITY, :coherence, obj1, ch1, obj2, ch2, r; method)
end
