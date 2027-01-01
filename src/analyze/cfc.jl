export aac
export ppc
export pac

# cross-frequency coupling (CFC): coupling between a low-frequency band and a
# high-frequency band of the same channel or of two channels; each band is extracted by a
# zero-phase (two-pass) Butterworth band-pass filter and its analytic signal is obtained
# with the Hilbert transform

"""
    _cfc_check_bands(flo, fhi, fs)

Assert that the low- and high-frequency bands are valid: (f1, f2) with 0 < f1 < f2 < Nyquist and the low band below the high band (not overlapping).
"""
function _cfc_check_bands(
    flo::Tuple{Real, Real},
    fhi::Tuple{Real, Real},
    fs::Int64,
)::Nothing
    nqf = fs / 2
    for (b, n) in ((flo, "flo"), (fhi, "fhi"))
        0 < b[1] < b[2] ||
            throw(ArgumentError("$n must be (f1, f2) with 0 < f1 < f2 Hz."))
        b[2] < nqf || throw(ArgumentError("$n must be < $nqf Hz (Nyquist)."))
    end
    flo[2] <= fhi[1] ||
        throw(ArgumentError("flo must be below fhi (the bands must not overlap)."))
    return nothing
end

"""
    _cfc_analytic(obj, ch, ep, band; order)

Analytic signal of the band `band` of the channels `ch` and epochs `ep` (zero-phase Butterworth band-pass filter, Hilbert transform), shape (channels, samples, epochs).
"""
function _cfc_analytic(
    obj::NA.NEURO,
    ch::Vector{Int64},
    ep::Vector{Int64},
    band::Tuple{Real, Real};
    order::Int64,
)::Array{ComplexF64, 3}
    flt = filter_create(;
        fprototype = :butterworth,
        ftype = :bp,
        cutoff = band,
        fs = sr(obj),
        order = order,
    )
    c = zeros(ComplexF64, length(ch), epoch_len(obj), length(ep))
    @inbounds Threads.@threads for idx in CartesianIndices((length(ch), length(ep)))
        ch_idx, ep_idx = idx[1], idx[2]
        c[ch_idx, :, ep_idx] = _hilbert(
            _filter_apply(@view(obj.data[ch[ch_idx], :, ep[ep_idx]]); flt = flt),
        )
    end
    return c
end

"""
    _aac(a1, a2; method)

Amplitude-amplitude coupling: correlation of two amplitude envelopes (`:pearson` or `:spearman`).
"""
function _aac(a1::AbstractVector, a2::AbstractVector; method::Symbol = :pearson)::Float64
    length(a1) == length(a2) ||
        throw(ArgumentError("Both signals must have the same length."))
    return method === :pearson ? cor(a1, a2) : corspearman(a1, a2)
end

"""
    _ppc(ph1, ph2; nm)

n:m phase-phase coupling of the phases `ph1` (low frequency) and `ph2` (high frequency): length and angle of the mean vector of `exp(i(m·ph1 - n·ph2))`.
"""
function _ppc(
    ph1::AbstractVector,
    ph2::AbstractVector;
    nm::Tuple{Int64, Int64},
)::Tuple{Float64, Float64}
    length(ph1) == length(ph2) ||
        throw(ArgumentError("Both signals must have the same length."))
    n, m = nm
    z = mean(cis.(m .* ph1 .- n .* ph2))
    return abs(z), DSP.angle(z)
end

"""
    _ppc_epochs(a; dims, debiased)

Phase consistency of the phase angles `a` across the dimension `dims` (epochs): the length of the mean vector of the unit vectors `|Σ exp(iθ)| / N`, or (`debiased = true`) the pairwise phase consistency (Vinck et al. 2010) `(|Σ exp(iθ)|² - N) / (N(N - 1))`, the mean of `cos(θj - θk)` over all pairs of epochs j ≠ k; the angle of the sum of the unit vectors.
"""
function _ppc_epochs(
    a::AbstractArray;
    dims::Int64,
    debiased::Bool,
)::Tuple{Array{Float64}, Array{Float64}}
    ep_n = size(a, dims)
    ep_n >= 2 || throw(ArgumentError("across_epochs requires at least 2 epochs."))
    z = sum(cis.(a); dims = dims)
    v = debiased ? (abs2.(z) .- ep_n) ./ (ep_n * (ep_n - 1)) : abs.(z) ./ ep_n
    return v, DSP.angle.(z)
end

function _ppc_check_epochs(across_epochs::Bool, debiased::Bool)::Nothing
    debiased && !across_epochs &&
        throw(
            ArgumentError(
                "debiased requires across_epochs = true (the samples of an epoch are not independent).",
            ),
        )
    return nothing
end

# n:m ratio: given or from the band centers (n = 1, m = fhi/flo rounded)
function _ppc_nm(
    nm::Union{Nothing, Tuple{Int64, Int64}},
    flo::Tuple{Real, Real},
    fhi::Tuple{Real, Real},
)::Tuple{Int64, Int64}
    if isnothing(nm)
        r = mean(fhi) / mean(flo)
        nm = (1, round(Int64, r))
        abs(r - nm[2]) > 0.25 && _warn(
            "The ratio of the band centers ($(round(r; digits = 2))) is not close to an integer; n:m = $(nm[1]):$(nm[2]) used.",
        )
    end
    nm[1] >= 1 && nm[2] >= 1 || throw(ArgumentError("nm must contain positive integers."))
    return nm
end

_check_aac_method(method::Symbol)::Nothing =
    _check_var(method, [:pearson, :spearman], "method")

"""
    aac(obj; <keyword arguments>)

Calculate amplitude-amplitude coupling (AAC): the correlation of the amplitude envelope of a low-frequency band with the amplitude envelope of a high-frequency band. Each band is extracted with a zero-phase (two-pass) Butterworth band-pass filter, the envelope is the magnitude of its analytic signal (Hilbert transform).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `flo::Tuple{Real, Real}`: low-frequency band in Hz
- `fhi::Tuple{Real, Real}`: high-frequency band in Hz (above `flo`, not overlapping)
- `method::Symbol=:pearson`: correlation coefficient: `:pearson` or `:spearman`
- `order::Int64=4`: order of the Butterworth filters
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)

# Returns

`NeuroAnalyzer.CONNECTIVITY`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `aacv::Array{Float64, 3}`: AAC, shape `(channels, channels, epochs)`; `[i, j]`: envelope of `flo` of channel i vs envelope of `fhi` of channel j (not symmetric); the diagonal is the within-channel AAC

# Notes

The bands are filtered within each epoch: the filter edge transients affect the start and the end of short epochs. The high-frequency band must be wide enough to follow the fluctuations of its envelope.

# See also

`plot(connectivity)`, `pac()`, `ppc()`, `aecor()`

# Examples

```julia
r = aac(eeg; ch = "eeg", flo = (4, 8), fhi = (30, 45))
plot(r)
```

# References

1. Bruns, A., Eckhorn, R., Jokeit, H., & Ebner, A. (2000). Amplitude envelope correlation detects coupling among incoherent brain signals. Neuroreport, 11(7), 1509-1514.
2. Friston, K. J. (1997). Another neural code? NeuroImage, 5(3), 213-220.
"""
function aac(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    flo::Tuple{Real, Real},
    fhi::Tuple{Real, Real},
    method::Symbol = :pearson,
    order::Int64 = 4,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::NA.CONNECTIVITY
    _check_aac_method(method)
    _cfc_check_bands(flo, fhi, sr(obj))
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))
    ep = collect(1:nepochs(obj))

    alo = abs.(_cfc_analytic(obj, ch, ep, flo; order = order))
    ahi = abs.(_cfc_analytic(obj, ch, ep, fhi; order = order))

    ch_n = length(ch)
    ep_n = length(ep)
    r = zeros(ch_n, ch_n, ep_n)
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx1, ep_idx = idx[1], idx[2]
        for ch_idx2 = 1:ch_n
            r[ch_idx1, ch_idx2, ep_idx] = _aac(
                @view(alo[ch_idx1, :, ep_idx]),
                @view(ahi[ch_idx2, :, ep_idx]);
                method = method,
            )
        end
    end

    return _result(NA.CONNECTIVITY, :aac, obj, ch, (; aacv = r); flo, fhi, method)
end

"""
    aac(obj1, obj2; <keyword arguments>)

Calculate amplitude-amplitude coupling (AAC) between the low-frequency band of channels of `obj1` and the high-frequency band of channels of `obj2` (see `aac(obj)`).

# Arguments

- `obj1::NeuroAnalyzer.NEURO`: input NEURO object (low-frequency band)
- `obj2::NeuroAnalyzer.NEURO`: input NEURO object (high-frequency band)
- `ch1::Union{String, Vector{String}, Regex}`: channel name(s) in `obj1`
- `ch2::Union{String, Vector{String}, Regex}`: channel name(s) in `obj2`; paired with `ch1` in the order given
- `ep1::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj1`; `:all`: all epochs
- `ep2::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj2`; `:all`: all epochs
- `flo::Tuple{Real, Real}`: low-frequency band in Hz
- `fhi::Tuple{Real, Real}`: high-frequency band in Hz (above `flo`, not overlapping)
- `method::Symbol=:pearson`: correlation coefficient: `:pearson` or `:spearman`
- `order::Int64=4`: order of the Butterworth filters
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, pairs containing a channel marked as bad are not used

# Returns

`NeuroAnalyzer.CONNECTIVITY`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `aacv::Matrix{Float64}`: AAC, shape `(pairs, epochs)`

# See also

`plot(connectivity)`, `pac()`, `ppc()`, `aecor()`

# Examples

```julia
r = aac(eeg, eeg; ch1 = "Fz", ch2 = "Pz", flo = (4, 8), fhi = (30, 45))
```
"""
function aac(
    obj1::NA.NEURO,
    obj2::NA.NEURO;
    ch1::Union{String, Vector{String}, Regex},
    ch2::Union{String, Vector{String}, Regex},
    ep1::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    ep2::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    flo::Tuple{Real, Real},
    fhi::Tuple{Real, Real},
    method::Symbol = :pearson,
    order::Int64 = 4,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::NA.CONNECTIVITY
    _check_aac_method(method)
    ch1, ch2, ep1, ep2 = _cfc_pairs(obj1, obj2, ch1, ch2, ep1, ep2, exclude_bad_channels)
    _cfc_check_bands(flo, fhi, sr(obj1))

    alo = abs.(_cfc_analytic(obj1, ch1, ep1, flo; order = order))
    ahi = abs.(_cfc_analytic(obj2, ch2, ep2, fhi; order = order))

    r = zeros(length(ch1), length(ep1))
    @inbounds for idx in CartesianIndices(r)
        r[idx] = _aac(
            @view(alo[idx[1], :, idx[2]]),
            @view(ahi[idx[1], :, idx[2]]);
            method = method,
        )
    end

    return _result(
        NA.CONNECTIVITY, :aac, obj1, ch1, obj2, ch2, (; aacv = r);
        ep = ep1, flo, fhi, method,
    )
end

"""
    ppc(obj; <keyword arguments>)

Calculate n:m phase-phase coupling (PPC, n:m phase synchronization) between a low-frequency and a high-frequency band: the length of the mean vector of `exp(i(m·φlo - n·φhi))`, where the frequencies of the bands are in the ratio `n:m` (e.g. 1:4 for theta (6 Hz) and gamma (24 Hz)). Each band is extracted with a zero-phase (two-pass) Butterworth band-pass filter, the phase is the angle of its analytic signal (Hilbert transform).

With `across_epochs = true`, the consistency of the n:m phase differences across the epochs is calculated: the angle of the mean vector of each epoch (`ppca`) is a unit vector `exp(iθₑ)` and PPC is the length of their mean vector `|Σₑ exp(iθₑ)| / N`. It is biased upwards for a small number of epochs; with `debiased = true`, the pairwise phase consistency (Vinck et al. 2010) is calculated: `(|Σₑ exp(iθₑ)|² - N) / (N(N - 1))`, the mean of `cos(θj - θk)` over all pairs of epochs, an unbiased estimator of the squared length of the mean vector (it does not depend on the number of epochs) whose expected value is 0 without coupling; the epochs must be independent.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `flo::Tuple{Real, Real}`: low-frequency band in Hz
- `fhi::Tuple{Real, Real}`: high-frequency band in Hz (above `flo`, not overlapping)
- `nm::Union{Nothing, Tuple{Int64, Int64}}=nothing`: the ratio `n:m` of the frequencies of the low and the high band; if `nothing`, `n = 1` and `m` is the ratio of the band centers rounded to an integer
- `across_epochs::Bool=false`: if `true`, calculate PPC across the epochs (requires ≥ 2 epochs); otherwise for each epoch separately (across its time points)
- `debiased::Bool=false`: if `true`, calculate the pairwise phase consistency (Vinck et al. 2010), the debiased PPC across the epochs (requires `across_epochs = true`)
- `order::Int64=4`: order of the Butterworth filters
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)

# Returns

`NeuroAnalyzer.CONNECTIVITY`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `ppcv::Array{Float64, 3}`: PPC value (0: no coupling, 1: perfect coupling), shape `(channels, channels, epochs)` or `(channels, channels, 1)` if `across_epochs = true` (with `debiased = true`: from `-1 / (N - 1)` to 1); `[i, j]`: phase of `flo` of channel i vs phase of `fhi` of channel j (not symmetric); the diagonal is the within-channel PPC
- `ppca::Array{Float64, 3}`: angle of the mean vector (n:m phase difference) in radians
- `nm::Tuple{Int64, Int64}`: the ratio `n:m` used

# Notes

Non-sinusoidal oscillations (e.g. sharp waves, sawtooth-like rhythms) have harmonics at the integer multiples of their frequency, whose phases are locked to the fundamental: within-channel PPC at 1:m ratios is then high without coupling of two oscillations. The value of PPC also depends on the number of samples (it is biased upwards for short epochs); compare it with surrogate data (e.g. the high-frequency phase of another epoch or shifted in time). The pairwise phase consistency (`across_epochs = true, debiased = true`) is not biased by the number of epochs, but it measures the consistency of the n:m phase difference across the epochs: coupling with a phase difference that varies between the epochs is not detected.

# See also

`plot(connectivity)`, `aac()`, `pac()`, `plv()`

# Examples

```julia
# 1:2 phase synchronization of theta and alpha
r = ppc(eeg; ch = "eeg", flo = (4, 6), fhi = (8, 12), nm = (1, 2))
plot(r)
```

# References

1. Tass, P., Rosenblum, M. G., Weule, J., Kurths, J., Pikovsky, A., Volkmann, J., & Freund, H. J. (1998). Detection of n:m phase locking from noisy data: application to magnetoencephalography. Physical Review Letters, 81(15), 3291.
2. Palva, J. M., Palva, S., & Kaila, K. (2005). Phase synchrony among neuronal oscillations in the human cortex. Journal of Neuroscience, 25(15), 3962-3972.
3. Scheffer-Teixeira, R., & Tort, A. B. (2016). On cross-frequency phase-phase coupling between theta and gamma oscillations in the hippocampus. eLife, 5, e20515.
4. Vinck, M., van Wingerden, M., Womelsdorf, T., Fries, P., & Pennartz, C. M. (2010). The pairwise phase consistency: a bias-free measure of rhythmic neuronal synchronization. NeuroImage, 51(1), 112-122.
"""
function ppc(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    flo::Tuple{Real, Real},
    fhi::Tuple{Real, Real},
    nm::Union{Nothing, Tuple{Int64, Int64}} = nothing,
    across_epochs::Bool = false,
    debiased::Bool = false,
    order::Int64 = 4,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::NA.CONNECTIVITY
    _cfc_check_bands(flo, fhi, sr(obj))
    _ppc_check_epochs(across_epochs, debiased)
    nm = _ppc_nm(nm, flo, fhi)
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))
    ep = collect(1:nepochs(obj))

    phlo = DSP.angle.(_cfc_analytic(obj, ch, ep, flo; order = order))
    phhi = DSP.angle.(_cfc_analytic(obj, ch, ep, fhi; order = order))

    ch_n = length(ch)
    ep_n = length(ep)
    ppcv = zeros(ch_n, ch_n, ep_n)
    ppca = zeros(ch_n, ch_n, ep_n)
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx1, ep_idx = idx[1], idx[2]
        for ch_idx2 = 1:ch_n
            ppcv[ch_idx1, ch_idx2, ep_idx], ppca[ch_idx1, ch_idx2, ep_idx] = _ppc(
                @view(phlo[ch_idx1, :, ep_idx]),
                @view(phhi[ch_idx2, :, ep_idx]);
                nm = nm,
            )
        end
    end

    # consistency of the n:m phase differences across epochs
    across_epochs &&
        ((ppcv, ppca) = _ppc_epochs(ppca; dims = 3, debiased = debiased))

    return _result(
        NA.CONNECTIVITY, :ppc, obj, ch, (; ppcv, ppca, nm);
        flo, fhi, across_epochs, debiased,
    )
end

"""
    ppc(obj1, obj2; <keyword arguments>)

Calculate n:m phase-phase coupling (PPC) between the low-frequency band of channels of `obj1` and the high-frequency band of channels of `obj2` (see `ppc(obj)`). With `across_epochs = true`, PPC is calculated across the epoch pairs `ep1[e]`, `ep2[e]`.

# Arguments

- `obj1::NeuroAnalyzer.NEURO`: input NEURO object (low-frequency band)
- `obj2::NeuroAnalyzer.NEURO`: input NEURO object (high-frequency band)
- `ch1::Union{String, Vector{String}, Regex}`: channel name(s) in `obj1`
- `ch2::Union{String, Vector{String}, Regex}`: channel name(s) in `obj2`; paired with `ch1` in the order given
- `ep1::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj1`; `:all`: all epochs
- `ep2::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj2`; `:all`: all epochs
- `flo::Tuple{Real, Real}`: low-frequency band in Hz
- `fhi::Tuple{Real, Real}`: high-frequency band in Hz (above `flo`, not overlapping)
- `nm::Union{Nothing, Tuple{Int64, Int64}}=nothing`: the ratio `n:m` of the frequencies of the low and the high band; if `nothing`, `n = 1` and `m` is the ratio of the band centers rounded to an integer
- `across_epochs::Bool=false`: if `true`, calculate PPC across the epochs (requires ≥ 2 epochs); otherwise for each epoch separately (across its time points)
- `debiased::Bool=false`: if `true`, calculate the pairwise phase consistency (Vinck et al. 2010), the debiased PPC across the epochs (requires `across_epochs = true`)
- `order::Int64=4`: order of the Butterworth filters
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, pairs containing a channel marked as bad are not used

# Returns

`NeuroAnalyzer.CONNECTIVITY`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `ppcv::Matrix{Float64}`: PPC value, shape `(pairs, epochs)` or `(pairs, 1)` if `across_epochs = true`
- `ppca::Matrix{Float64}`: angle of the mean vector in radians
- `nm::Tuple{Int64, Int64}`: the ratio `n:m` used

# See also

`plot(connectivity)`, `aac()`, `pac()`, `plv()`

# Examples

```julia
r = ppc(eeg, eeg; ch1 = "Fz", ch2 = "Pz", flo = (4, 6), fhi = (8, 12), nm = (1, 2))
```
"""
function ppc(
    obj1::NA.NEURO,
    obj2::NA.NEURO;
    ch1::Union{String, Vector{String}, Regex},
    ch2::Union{String, Vector{String}, Regex},
    ep1::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    ep2::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    flo::Tuple{Real, Real},
    fhi::Tuple{Real, Real},
    nm::Union{Nothing, Tuple{Int64, Int64}} = nothing,
    across_epochs::Bool = false,
    debiased::Bool = false,
    order::Int64 = 4,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::NA.CONNECTIVITY
    ch1, ch2, ep1, ep2 = _cfc_pairs(obj1, obj2, ch1, ch2, ep1, ep2, exclude_bad_channels)
    _cfc_check_bands(flo, fhi, sr(obj1))
    _ppc_check_epochs(across_epochs, debiased)
    nm = _ppc_nm(nm, flo, fhi)

    phlo = DSP.angle.(_cfc_analytic(obj1, ch1, ep1, flo; order = order))
    phhi = DSP.angle.(_cfc_analytic(obj2, ch2, ep2, fhi; order = order))

    ppcv = zeros(length(ch1), length(ep1))
    ppca = zeros(length(ch1), length(ep1))
    @inbounds for idx in CartesianIndices(ppcv)
        ppcv[idx], ppca[idx] = _ppc(
            @view(phlo[idx[1], :, idx[2]]),
            @view(phhi[idx[1], :, idx[2]]);
            nm = nm,
        )
    end

    # consistency of the n:m phase differences across epochs
    across_epochs &&
        ((ppcv, ppca) = _ppc_epochs(ppca; dims = 2, debiased = debiased))

    return _result(
        NA.CONNECTIVITY, :ppc, obj1, ch1, obj2, ch2, (; ppcv, ppca, nm);
        ep = ep1, flo, fhi, across_epochs, debiased,
    )
end

# channel pairs and epochs of two objects (as aecor())
function _cfc_pairs(
    obj1::NA.NEURO,
    obj2::NA.NEURO,
    ch1::Union{String, Vector{String}, Regex},
    ch2::Union{String, Vector{String}, Regex},
    ep1::Union{Int64, AbstractVector{<:Integer}, Symbol},
    ep2::Union{Int64, AbstractVector{<:Integer}, Symbol},
    exclude_bad_channels::Bool,
)::Tuple{Vector{Int64}, Vector{Int64}, Vector{Int64}, Vector{Int64}}
    sr(obj1) == sr(obj2) ||
        throw(ArgumentError("OBJ1 and OBJ2 must have the same sampling rate."))
    ep1 = _ep(obj1, ep1)
    ep2 = _ep(obj2, ep2)
    ch1, ch2 = _ch_pairs(obj1, ch1, obj2, ch2, exclude_bad_channels)
    _check_epochs(obj1, ep1)
    _check_epochs(obj2, ep2)
    ep1 = _n2v(ep1)
    ep2 = _n2v(ep2)
    _check_epochs(ep1, ep2)
    epoch_len(obj1) == epoch_len(obj2) ||
        throw(ArgumentError("OBJ1 and OBJ2 must have the same epoch lengths."))
    return ch1, ch2, collect(Int64, ep1), collect(Int64, ep2)
end

"""
    _pac(ph, a; method, nbins)

Phase-amplitude coupling of the phase `ph` (low frequency) and the amplitude `a` (high frequency).

# Returns

- `Float64`: PAC value: modulation index (`:mi`, Tort et al. 2010) or mean vector length normalized by the mean amplitude (`:mvl`, Canolty et al. 2006)
- `Float64`: preferred phase (angle of the mean vector of `a·exp(i·ph)`) in radians
- `Vector{Float64}`: mean amplitude in each phase bin, normalized to sum 1
"""
function _pac(
    ph::AbstractVector,
    a::AbstractVector;
    method::Symbol = :mi,
    nbins::Int64 = 18,
)::Tuple{Float64, Float64, Vector{Float64}}
    length(ph) == length(a) ||
        throw(ArgumentError("Both signals must have the same length."))
    z = sum(a .* cis.(ph))
    # mean amplitude in each of the nbins phase bins over [-π, π)
    s = zeros(nbins)
    n = zeros(Int64, nbins)
    @inbounds for i in eachindex(ph)
        b = clamp(floor(Int64, (ph[i] + π) / (2π) * nbins) + 1, 1, nbins)
        s[b] += a[i]
        n[b] += 1
    end
    m = [n[b] > 0 ? s[b] / n[b] : 0.0 for b = 1:nbins]
    p = m ./ sum(m)
    v = if method === :mi
        # Kullback-Leibler distance of the amplitude distribution from the uniform
        # distribution, normalized by log(nbins)
        h = -sum(x > 0 ? x * log(x) : 0.0 for x in p)
        (log(nbins) - h) / log(nbins)
    else
        abs(z) / sum(a)
    end
    return v, DSP.angle(z), p
end

function _pac_check(
    method::Symbol,
    nbins::Int64,
    flo::Tuple{Real, Real},
    fhi::Tuple{Real, Real},
)::Nothing
    _check_var(method, [:mi, :mvl], "method")
    nbins >= 2 || throw(ArgumentError("nbins must be ≥ 2."))
    fhi[2] - fhi[1] < 2 * flo[2] && _warn(
        "The width of fhi ($(fhi[2] - fhi[1]) Hz) is smaller than 2 × the upper frequency of flo ($(2 * flo[2]) Hz): the high band may not contain the modulation (Aru et al. 2015).",
    )
    return nothing
end

"""
    pac(obj; <keyword arguments>)

Calculate phase-amplitude coupling (PAC): the modulation of the amplitude envelope of a high-frequency band by the phase of a low-frequency band. Each band is extracted with a zero-phase (two-pass) Butterworth band-pass filter, the phase and the envelope are the angle and the magnitude of its analytic signal (Hilbert transform).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `flo::Tuple{Real, Real}`: low-frequency band (phase) in Hz
- `fhi::Tuple{Real, Real}`: high-frequency band (amplitude) in Hz (above `flo`, not overlapping); its width should be at least 2 × the upper frequency of `flo`, so that it contains the side bands of the modulation
- `method::Symbol=:mi`: PAC measure:
    - `:mi`: modulation index (Tort et al. 2010): the Kullback-Leibler distance of the distribution of the mean amplitude over the phase bins from the uniform distribution, divided by `log(nbins)`; 0: no coupling, 1: the amplitude is in one phase bin only
    - `:mvl`: mean vector length (Canolty et al. 2006) normalized by the mean amplitude: `|Σ a·exp(iφ)| / Σ a`; 0: no coupling, 1: the amplitude is present at one phase only
- `nbins::Int64=18`: number of phase bins (amplitude distribution, `:mi`)
- `order::Int64=4`: order of the Butterworth filters
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)

# Returns

`NeuroAnalyzer.CONNECTIVITY`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `pacv::Array{Float64, 3}`: PAC value, shape `(channels, channels, epochs)`; `[i, j]`: phase of `flo` of channel i vs amplitude of `fhi` of channel j (not symmetric); the diagonal is the within-channel PAC
- `paca::Array{Float64, 3}`: preferred phase (the phase of `flo` at which the amplitude of `fhi` is largest: the angle of the mean vector) in radians
- `pacd::Array{Float64, 4}`: mean amplitude of `fhi` in each phase bin of `flo`, normalized to sum 1, shape `(channels, channels, bins, epochs)`
- `bins::Vector{Float64}`: centers of the phase bins in radians

# Notes

PAC is biased upwards for short signals and depends on the amplitude distribution; compare it with surrogate data (e.g. the amplitude of another epoch, see `pac(obj1, obj2)`). Non-sinusoidal oscillations and sharp transients (artifacts, spikes) produce spurious PAC.

# See also

`plot(connectivity)`, `aac()`, `ppc()`, `plot_pac()`

# Examples

```julia
r = pac(eeg; ch = "eeg", flo = (4, 8), fhi = (30, 45))
r.pacv   # modulation index: phase channel × amplitude channel × epoch
plot(r)
# amplitude over the phase bins, within the channel Fz
plot(r; ch = "Fz")
```

# References

1. Tort, A. B., Komorowski, R., Eichenbaum, H., & Kopell, N. (2010). Measuring phase-amplitude coupling between neuronal oscillations of different frequencies. Journal of Neurophysiology, 104(2), 1195-1210.
2. Canolty, R. T., Edwards, E., Dalal, S. S., Soltani, M., Nagarajan, S. S., Kirsch, H. E., ... & Knight, R. T. (2006). High gamma power is phase-locked to theta oscillations in human neocortex. Science, 313(5793), 1626-1628.
3. Aru, J., Aru, J., Priesemann, V., Wibral, M., Lana, L., Pipa, G., ... & Vicente, R. (2015). Untangling cross-frequency coupling in neuroscience. Current Opinion in Neurobiology, 31, 51-61.
"""
function pac(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    flo::Tuple{Real, Real},
    fhi::Tuple{Real, Real},
    method::Symbol = :mi,
    nbins::Int64 = 18,
    order::Int64 = 4,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::NA.CONNECTIVITY
    _cfc_check_bands(flo, fhi, sr(obj))
    _pac_check(method, nbins, flo, fhi)
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))
    ep = collect(1:nepochs(obj))

    phlo = DSP.angle.(_cfc_analytic(obj, ch, ep, flo; order = order))
    ahi = abs.(_cfc_analytic(obj, ch, ep, fhi; order = order))

    ch_n = length(ch)
    ep_n = length(ep)
    pacv = zeros(ch_n, ch_n, ep_n)
    paca = zeros(ch_n, ch_n, ep_n)
    pacd = zeros(ch_n, ch_n, nbins, ep_n)
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx1, ep_idx = idx[1], idx[2]
        for ch_idx2 = 1:ch_n
            v, a, d = _pac(
                @view(phlo[ch_idx1, :, ep_idx]),
                @view(ahi[ch_idx2, :, ep_idx]);
                method = method,
                nbins = nbins,
            )
            pacv[ch_idx1, ch_idx2, ep_idx] = v
            paca[ch_idx1, ch_idx2, ep_idx] = a
            pacd[ch_idx1, ch_idx2, :, ep_idx] = d
        end
    end

    return _result(
        NA.CONNECTIVITY, :pac, obj, ch,
        (; pacv, paca, pacd, bins = _pac_bins(nbins));
        flo, fhi, method,
    )
end

"""
    pac(obj1, obj2; <keyword arguments>)

Calculate phase-amplitude coupling (PAC) between the phase of the low-frequency band of channels of `obj1` and the amplitude of the high-frequency band of channels of `obj2` (see `pac(obj)`).

# Arguments

- `obj1::NeuroAnalyzer.NEURO`: input NEURO object (low-frequency band, phase)
- `obj2::NeuroAnalyzer.NEURO`: input NEURO object (high-frequency band, amplitude)
- `ch1::Union{String, Vector{String}, Regex}`: channel name(s) in `obj1`
- `ch2::Union{String, Vector{String}, Regex}`: channel name(s) in `obj2`; paired with `ch1` in the order given
- `ep1::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj1`; `:all`: all epochs
- `ep2::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj2`; `:all`: all epochs
- `flo::Tuple{Real, Real}`: low-frequency band (phase) in Hz
- `fhi::Tuple{Real, Real}`: high-frequency band (amplitude) in Hz (above `flo`, not overlapping)
- `method::Symbol=:mi`: PAC measure: `:mi` (modulation index) or `:mvl` (normalized mean vector length)
- `nbins::Int64=18`: number of phase bins
- `order::Int64=4`: order of the Butterworth filters
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, pairs containing a channel marked as bad are not used

# Returns

`NeuroAnalyzer.CONNECTIVITY`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `pacv::Matrix{Float64}`: PAC value, shape `(pairs, epochs)`
- `paca::Matrix{Float64}`: preferred phase in radians
- `pacd::Array{Float64, 3}`: mean amplitude in each phase bin, normalized to sum 1, shape `(pairs, bins, epochs)`
- `bins::Vector{Float64}`: centers of the phase bins in radians

# See also

`plot(connectivity)`, `aac()`, `ppc()`, `plot_pac()`

# Examples

```julia
# phase at Fz, amplitude at Pz
r = pac(eeg, eeg; ch1 = "Fz", ch2 = "Pz", flo = (4, 8), fhi = (30, 45))
```
"""
function pac(
    obj1::NA.NEURO,
    obj2::NA.NEURO;
    ch1::Union{String, Vector{String}, Regex},
    ch2::Union{String, Vector{String}, Regex},
    ep1::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    ep2::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    flo::Tuple{Real, Real},
    fhi::Tuple{Real, Real},
    method::Symbol = :mi,
    nbins::Int64 = 18,
    order::Int64 = 4,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::NA.CONNECTIVITY
    ch1, ch2, ep1, ep2 = _cfc_pairs(obj1, obj2, ch1, ch2, ep1, ep2, exclude_bad_channels)
    _cfc_check_bands(flo, fhi, sr(obj1))
    _pac_check(method, nbins, flo, fhi)

    phlo = DSP.angle.(_cfc_analytic(obj1, ch1, ep1, flo; order = order))
    ahi = abs.(_cfc_analytic(obj2, ch2, ep2, fhi; order = order))

    pacv = zeros(length(ch1), length(ep1))
    paca = zeros(length(ch1), length(ep1))
    pacd = zeros(length(ch1), nbins, length(ep1))
    @inbounds for idx in CartesianIndices(pacv)
        pacv[idx], paca[idx], pacd[idx[1], :, idx[2]] = _pac(
            @view(phlo[idx[1], :, idx[2]]),
            @view(ahi[idx[1], :, idx[2]]);
            method = method,
            nbins = nbins,
        )
    end

    return _result(
        NA.CONNECTIVITY, :pac, obj1, ch1, obj2, ch2,
        (; pacv, paca, pacd, bins = _pac_bins(nbins));
        ep = ep1, flo, fhi, method,
    )
end

# centers of nbins phase bins over [-π, π)
_pac_bins(nbins::Int64)::Vector{Float64} = collect(-π .+ (2π / nbins) .* ((1:nbins) .- 0.5))
