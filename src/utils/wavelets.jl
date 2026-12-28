export cwtfrq
export cwtcoi
export coi_mask

"""
    _cwtfrq(s; <keyword arguments>)

Return the mean frequencies of a collection of analytic or real wavelets for a signal of a given length.

The first frequency bin is set to `0.0` Hz because `getMeanFreq` returns a non-physical low-frequency artifact for the lowest scale.

# Arguments

- `s::AbstractVector`: signal vector; used only for its length
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `wt::T where {T <: CWT}=wavelet(Morlet(2π), β=2)`: wavelet to use; see the [ContinuousWavelets.jl documentation](https://github.com/dsweber2/ContinuousWavelets.jl) for the full list of available wavelets

# Returns

- `Vector{Float64}`: center frequencies in Hz (rounded to 2 decimal places), length determined by the number of wavelet scales
"""
function _cwtfrq(
    s::AbstractVector;
    fs::Int64,
    wt::T = wavelet(Morlet(2π); β = 2),
) where {T <: CWT}
    # validate
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))

    # silence ContinuousWavelets logging; always restore it, even on error
    _log_off()
    f = try
        Ŵ, _ = computeWavelets(length(s), wt)
        round.(getMeanFreq(Ŵ, fs); digits = 2)
    finally
        _log_on()
    end

    # lowest scale returns a non-physical frequency; replace with DC (0 Hz)
    f[1] = 0.0

    return f
end

"""
    _cwtfrq(s; <keyword arguments>)

Return the mean frequencies of a collection of analytic or real wavelets for a 3-D signal array.

Delegates to the vector method using the first channel and first epoch `s[1, :, 1]` to determine the wavelet frequency grid (all channels and epochs share the same grid for a fixed signal length).

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `wt::T where {T <: CWT}=wavelet(Morlet(2π), β=2)`: wavelet to use; see the [ContinuousWavelets.jl documentation](https://github.com/dsweber2/ContinuousWavelets.jl) for the full list of available wavelets

# Returns

- `Vector{Float64}`: center frequencies in Hz (rounded to 2 decimal places)
"""
function _cwtfrq(
    s::AbstractArray;
    fs::Int64,
    wt::T = wavelet(Morlet(2π); β = 2),
) where {T <: CWT}

    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # all epochs/channels share the same length → any single slice is representative
    return _cwtfrq(@view(s[1, :, 1]); fs = fs, wt = wt)
end

"""
    cwtfrq(obj; <keyword arguments>)

Return the mean frequencies of a collection of analytic or real wavelets for a NEURO object.

Uses the first channel and first epoch to determine the wavelet frequency grid.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `wt::T where {T <: CWT}=wavelet(Morlet(2π), β=2)`: wavelet to use; see the [ContinuousWavelets.jl documentation](https://github.com/dsweber2/ContinuousWavelets.jl) for the full list of available wavelets

# Returns

- `Vector{Float64}`: center frequencies in Hz (rounded to 2 decimal places)

# See also

`cwtcoi()`, `coi_mask()`, `cwtspectrogram()`
"""
function cwtfrq(
    obj::NA.NEURO;
    wt::T = wavelet(Morlet(2π); β = 2),
) where {T <: CWT}
    return _cwtfrq(@view(obj.data[1, :, 1]); fs = sr(obj), wt = wt)
end

"""
    _cwtcoi(daughters; <keyword arguments>)

Return the cone of influence (COI) of each wavelet of a filter bank: the e-folding time of the wavelet power, i.e. the time from the peak at which the squared envelope of the wavelet falls to e⁻² of its maximum (Torrence & Compo 1998).

A spike at the edge of a signal decays in the wavelet power to e⁻² after this time, so values within this distance from the beginning or the end of a signal are affected by edge effects. The time is measured on the wavelet itself (any wavelet family); for the Morlet wavelet it is √2 × scale.

# Arguments

- `daughters::AbstractMatrix`: wavelet filter bank in the frequency domain (one-sided spectra), as returned by `computeWavelets()`, shape (frequency bins, wavelets)
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `n::Int64`: signal length in samples; the COI is limited to the signal duration `n / fs`

# Returns

- `Vector{Float64}`: COI in seconds for each wavelet (in the order of the filter bank)
"""
function _cwtcoi(daughters::AbstractMatrix; fs::Int64, n::Int64)::Vector{Float64}
    # validate
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))
    n >= 1 || throw(ArgumentError("n must be ≥ 1."))

    nf = size(daughters, 1)
    npad = 2 * (nf - 1)
    lvl = exp(-2)
    coi = zeros(size(daughters, 2))
    sp = zeros(ComplexF64, npad)
    for idx in axes(daughters, 2)
        # analytic wavelet in the time domain (circular); its squared envelope
        fill!(sp, 0)
        sp[1:nf] .= @view(daughters[:, idx])
        p = abs2.(FFTW.ifft(sp))
        pmax = maximum(p)
        pmax > 0 || (coi[idx] = n / fs; continue)
        p ./= pmax
        c = argmax(p)
        # half-width at e⁻² on both sides of the peak (linear interpolation between samples)
        hw = 0.0
        for d in (1, -1)
            k = 0
            while k < npad ÷ 2 && p[mod1(c + d * (k + 1), npad)] >= lvl
                k += 1
            end
            p1 = p[mod1(c + d * k, npad)]
            p2 = p[mod1(c + d * (k + 1), npad)]
            hw = max(hw, k + (p1 > p2 ? (p1 - lvl) / (p1 - p2) : 0.0))
        end
        coi[idx] = min(hw / fs, n / fs)
    end

    return coi
end

"""
    _cwtcoi(s; <keyword arguments>)

Return the cone of influence (COI) of the wavelets for a signal of a given length.

# Arguments

- `s::AbstractVector`: signal vector; used only for its length
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `wt::T where {T <: CWT}=wavelet(Morlet(2π), β=2)`: wavelet to use; see the [ContinuousWavelets.jl documentation](https://github.com/dsweber2/ContinuousWavelets.jl) for the full list of available wavelets

# Returns

- `Vector{Float64}`: COI in seconds for each wavelet (in the order of `_cwtfrq()`)
"""
function _cwtcoi(
    s::AbstractVector;
    fs::Int64,
    wt::T = wavelet(Morlet(2π); β = 2),
)::Vector{Float64} where {T <: CWT}
    # validate
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))

    # silence ContinuousWavelets logging; always restore it, even on error
    _log_off()
    daughters = try
        first(computeWavelets(length(s), wt))
    finally
        _log_on()
    end

    return _cwtcoi(daughters; fs = fs, n = length(s))
end

"""
    cwtcoi(obj; <keyword arguments>)

Return the cone of influence (COI) of the wavelets for a NEURO object: for each wavelet, the time from the beginning and from the end of an epoch within which the continuous wavelet transform is affected by edge effects.

The COI is the e-folding time of the wavelet power (Torrence & Compo 1998): the time at which the squared envelope of the wavelet falls to e⁻² of its maximum. It is longer for lower frequencies (√2 × scale for the Morlet wavelet) and is limited to the epoch duration. The values are in the order of `cwtfrq()`; `cwtspectrogram()` and `wcoherence()` return them with their (sorted) frequencies.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `wt::T where {T <: CWT}=wavelet(Morlet(2π), β=2)`: wavelet to use; see the [ContinuousWavelets.jl documentation](https://github.com/dsweber2/ContinuousWavelets.jl) for the full list of available wavelets

# Returns

- `Vector{Float64}`: COI in seconds for each wavelet

# See also

`cwtfrq()`, `coi_mask()`, `cwtspectrogram()`

# References

Torrence C, Compo GP. A practical guide to wavelet analysis. Bulletin of the American Meteorological Society. 1998;79(1):61-78.
"""
function cwtcoi(
    obj::NA.NEURO;
    wt::T = wavelet(Morlet(2π); β = 2),
)::Vector{Float64} where {T <: CWT}
    return _cwtcoi(@view(obj.data[1, :, 1]); fs = sr(obj), wt = wt)
end

"""
    coi_mask(t, coi)

Return the time-frequency points affected by edge effects: points closer to the beginning or to the end of the time axis than the cone of influence (COI) at their frequency.

# Arguments

- `t::AbstractVector`: time points in seconds
- `coi::AbstractVector`: COI in seconds for each frequency (e.g. `coi` returned by `cwtspectrogram()` or `wcoherence()`)

# Returns

- `BitMatrix`: `true` for the points within the COI (affected by edge effects), shape (frequencies, time points)

# See also

`cwtfrq()`, `cwtcoi()`, `cwtspectrogram()`, `wcoherence()`

# Examples

```julia
s = extract_channel(eeg; ch = "Fz")[1, 1:2560, 1]
c = cwtspectrogram(s; fs = sr(eeg))
m = coi_mask(c.t, c.coi)
c.m[m] .= NaN
```
"""
function coi_mask(t::AbstractVector, coi::AbstractVector)::BitMatrix
    # validate
    isempty(t) && throw(ArgumentError("t must not be empty."))
    all(>=(0), coi) || throw(ArgumentError("coi must be ≥ 0."))

    # distance from the nearest edge of the time axis
    d = min.(t .- t[1], t[end] .- t)
    return coi .> d'
end
