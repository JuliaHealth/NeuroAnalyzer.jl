export psi

"""
    _psi(s1, s2; <keyword arguments>)

Calculate Phase Slope Index (PSI) for two 1-D signal vectors.

# Arguments

- `s1::AbstractVector`: signal vector
- `s2::AbstractVector`: signal vector
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `flim::Tuple{Real, Real}=(1, fs / 2 - 1))`: frequency limits

# Returns

- `Tuple{Float64, Float64}`: PSI value (signal1 -> signal2, signal2 -> signal1)

# References

1. Nolte, G., Ziehe, A., Nikulin, V. V., Schlögl, A., Krämer, N., Brismar, T., & Müller, K.-R. (2008). Robustly Estimating the Flow Direction of Information in Complex Physical Systems. Physical Review Letters. 2008; 100(23).
"""
function _psi(
    s1::AbstractVector,
    s2::AbstractVector;
    fs::Int64,
    flim::Tuple{Real, Real} = (1, fs / 2 - 1),
)::Tuple{Float64, Float64}
    # validate
    length(s1) == length(s2) ||
        throw(ArgumentError("Both signals must have the same length."))
    pv = _psi_channels([s1 s2]; fs = fs, flim = flim)

    return (pv[1, 2], pv[2, 1])
end

# PSI of all pairs of channels: `x`, shape (samples, channels); matrix, [i, j]: i → j
function _psi_channels(
    x::AbstractMatrix;
    fs::Int64,
    flim::Tuple{Real, Real} = (1, fs / 2 - 1),
)::Matrix{Float64}
    # validate
    _check_tuple(flim, (1, fs / 2 - 1), "flim")

    if flim[1] != round(Int64, flim[1])
        _warn("Lower frequency bound rounded to: $(round(Int64, flim[1])) Hz")
        flim = (round(Int64, flim[1]), flim[end])
    end
    if flim[end] != round(Int64, flim[end])
        _warn("Upper frequency bound rounded to: $(round(Int64, flim[end])) Hz")
        flim = (flim[1], round(Int64, flim[end]))
    end

    # segment length: 1 second or signal length
    seglen = min(fs, size(x, 1))

    # frequency bins (DC excluded): bin k is k * fs / seglen Hz, i.e. k Hz for 1-second segments
    b1 = max(1, round(Int64, flim[1] * seglen / fs))
    b2 = min(seglen ÷ 2 - 1, round(Int64, flim[end] * seglen / fs))
    b2 > b1 || throw(ArgumentError("Signal is too short for the frequency range $flim Hz."))

    # spectra of the demeaned segments (overlapping by half), shape (channels, segments, bins)
    n, ch_n = size(x)
    shift = max(1, seglen ÷ 2)
    seg_n = (n - seglen) ÷ shift + 1
    # Hanning window without the zeros at its ends
    w = [0.5 * (1 - cospi(2 * i / (seglen + 1))) for i = 1:seglen]
    s = zeros(seglen, seg_n, ch_n)
    @inbounds for c = 1:ch_n, k = 1:seg_n
        v = @view(x[((k - 1) * shift + 1):((k - 1) * shift + seglen), c])
        s[:, k, c] .= (v .- mean(v)) .* w
    end
    sp = permutedims(@view(FFTW.rfft(s, 1)[(b1 + 1):(b2 + 1), :, :]), (3, 2, 1))

    # PSI: imaginary part of the sum of conj(coherency) × coherency of the next frequency bin
    pv = zeros(ch_n, ch_n)
    coh = [zeros(ComplexF64, ch_n, ch_n) for _ = 1:2]
    @inbounds for f in axes(sp, 3)
        # coherency: cross-spectra of the segments with unit mean power
        a = sp[:, :, f]
        a ./= sqrt.(sum(abs2, a; dims = 2))
        c = coh[mod1(f, 2)]
        LinearAlgebra.mul!(c, a, a')
        f > 1 && (pv .+= imag.(conj.(coh[mod1(f - 1, 2)]) .* c))
    end

    return pv
end

"""
    psi(obj1, obj2; <keyword arguments>)

Calculate Phase Slope Index (PSI) for two NEURO objects.

# Arguments

- `obj1::NeuroAnalyzer.NEURO`: input NEURO object
- `obj2::NeuroAnalyzer.NEURO`: input NEURO object
- `ch1::Union{String, Vector{String}, Regex}`: channel name(s) in `obj1`
- `ch2::Union{String, Vector{String}, Regex}`: channel name(s) in `obj2`
- `ep1::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj1`; `:all`: all epochs
- `ep2::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj2`; `:all`: all epochs
- `flim::Tuple{Real, Real}=(1, sr(obj1) / 2 - 1)`: frequency limits
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)

# Returns

`NeuroAnalyzer.CONNECTIVITY`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `psi::Matrix{Float64}`: PSI value ch1 → ch2, shape `(pairs, epochs)`; positive: ch1 leads, negative: ch2 leads

# See also

`plot(connectivity)`, `dpli()`, `granger()`

# Examples

```julia
p = psi(eeg, eeg; ch1 = "F3", ch2 = "F4", flim = (8, 13))
```
"""
function psi(
    obj1::NA.NEURO,
    obj2::NA.NEURO;
    ch1::Union{String, Vector{String}, Regex},
    ch2::Union{String, Vector{String}, Regex},
    ep1::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    ep2::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    flim::Tuple{Real, Real} = (1, sr(obj1) / 2 - 1),
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::NA.CONNECTIVITY
    ep1 = _ep(obj1, ep1)
    ep2 = _ep(obj2, ep2)
    # resolve the channel pairs (user order kept, bad pairs removed)
    ch1, ch2 = _ch_pairs(obj1, ch1, obj2, ch2, exclude_bad_channels)
    isempty(ch1) && throw(ArgumentError("No channels selected."))
    isempty(ch2) && throw(ArgumentError("No channels selected."))
    _check_channels(ch1, ch2)

    _check_epochs(obj1, ep1)
    _check_epochs(obj2, ep2)
    _check_epochs(ep1, ep2)
    epoch_len(obj1) == epoch_len(obj2) ||
        throw(ArgumentError("OBJ1 and OBJ2 must have the same epoch lengths."))
    ep1 = _n2v(ep1)
    ep2 = _n2v(ep2)

    ch_n = length(ch1)
    ep_n = length(ep1)

    # pre-allocate output
    pv = zeros(ch_n, ep_n)

    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        pv[ch_idx, ep_idx] = _psi(
            @view(obj1.data[ch1[ch_idx], :, ep1[ep_idx]]),
            @view(obj2.data[ch2[ch_idx], :, ep2[ep_idx]]),
            fs = sr(obj1),
            flim = flim,
        )[1]
    end

    return _result(
        NA.CONNECTIVITY, :psi, obj1, ch1, obj2, ch2, (; psi = pv); ep = ep1, flim,
    )
end

"""
    psi(obj; <keyword arguments>)

Calculate Phase Slope Index (PSI) for a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)
- `flim::Tuple{Real, Real}=(1, sr(obj) / 2 - 1)`: frequency limits

# Returns

`NeuroAnalyzer.CONNECTIVITY`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `psi::Array{Float64, 3}`: PSI value, shape `(channels, channels, epochs)`; `[i, j]`: i → j, positive: channel i leads; `[j, i] = -[i, j]`

# See also

`plot(connectivity)`, `dpli()`, `granger()`

# Examples

```julia
p = psi(eeg; ch = "eeg", flim = (8, 13))
plot(p)
```
"""
function psi(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    flim::Tuple{Real, Real} = (1, sr(obj) / 2 - 1),
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::NA.CONNECTIVITY
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    # number of channels
    ch_n = length(ch)
    # number of epochs
    ep_n = nepochs(obj)

    # pre-allocate output
    pv = zeros(ch_n, ch_n, ep_n)

    @inbounds Threads.@threads for ep_idx = 1:ep_n
        # [i, j]: i → j
        pv[:, :, ep_idx] = _psi_channels(
            permutedims(@view(obj.data[ch, :, ep_idx]));
            fs = sr(obj),
            flim = flim,
        )
    end
    return _result(NA.CONNECTIVITY, :psi, obj, ch, (; psi = pv); flim)
end
