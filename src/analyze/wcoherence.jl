export wcoherence

"""
    _wcoh_setup(s; <keyword arguments>)

Pre-compute everything the wavelet coherence of signals of a given length needs: frequencies, wavelet filter bank, Gaussian time-smoothing filters (in the frequency domain) with their edge weights, and the frequency ranges of the scale smoothing.

Time smoothing (Torrence & Webster 1999, Grinsted et al. 2004): Gaussian with standard deviation `ts / f` seconds (`ts` cycles of each frequency); the signal is zero-padded to avoid circular wrap-around and the edges are normalized by the part of the kernel inside the signal. Scale smoothing: boxcar over the frequencies within ±`ss`/2 octaves.

# Arguments

- `s::AbstractVector`: signal vector; used only for its length
- `fs::Int64`: sampling rate in Hz
- `wt::T where {T <: CWT}`: continuous wavelet
- `flim::Tuple{Real, Real}`: frequency limits
- `ts::Real`: time smoothing in cycles
- `ss::Real`: scale smoothing in octaves

# Returns

Named tuple:

- `f::Vector{Float64}`: frequencies in Hz (ascending, without the low-pass 0 Hz bin)
- `f_idx::Vector{Int64}`: indices of these frequencies among the CWT scales
- `daughters::Matrix{Float64}`: wavelet filter bank
- `g::Matrix{Float64}`: Gaussian frequency responses, shape (frequencies, padded length)
- `den::Matrix{Float64}`: edge weights of the time smoothing, shape (frequencies, samples)
- `ss_rng::Vector{UnitRange{Int64}}`: frequency range of the scale smoothing of each frequency
- `coi::Vector{Float64}`: cone of influence in seconds for each frequency
"""
function _wcoh_setup(
    s::AbstractVector;
    fs::Int64,
    wt::T,
    flim::Tuple{Real, Real},
    ts::Real,
    ss::Real,
) where {T <: CWT}
    n = length(s)
    n >= 2 || throw(ArgumentError("Signal length must be ≥ 2."))

    # frequencies: ascending, without the low-pass (0 Hz) bin, within flim
    f_all = _cwtfrq(s; fs = fs, wt = wt)
    f_idx = sortperm(f_all)
    f_idx =
        f_idx[(f_all[f_idx] .> 0) .& (f_all[f_idx] .>= flim[1]) .& (f_all[f_idx] .<= flim[2])]
    isempty(f_idx) && throw(ArgumentError("No wavelet frequencies within flim."))
    f = f_all[f_idx]

    # wavelet filter bank, computed once for all channels and epochs
    _log_off()
    daughters = try
        first(computeWavelets(n, wt))
    finally
        _log_on()
    end

    # time smoothing: Gaussian (SD = ts / f s, in samples) applied in the frequency domain;
    # zero padding by 3 SD (at most n) prevents circular wrap-around
    σ = ts .* fs ./ f
    npad = FFTW.nextprod([2, 3, 5], n + min(ceil(Int64, 3 * maximum(σ)), n))
    ω = 2π .* FFTW.fftfreq(npad)
    g = @. exp(-0.5 * (σ * ω')^2)
    # edge weights: smoothed rectangle of ones (part of the kernel inside the signal)
    o = zeros(npad)
    o[1:n] .= 1
    den = real.(FFTW.ifft(transpose(FFTW.fft(o)) .* g, 2))[:, 1:n]

    # scale smoothing: f is sorted, so the neighbours within ±ss/2 octaves are contiguous
    lf = log2.(f)
    ss_rng = [
        findfirst(>=(l - ss / 2 - 1e-12), lf):findlast(<=(l + ss / 2 + 1e-12), lf) for
        l in lf
    ]

    # cone of influence of the wavelets
    coi = _cwtcoi(daughters; fs = fs, n = n)[f_idx]

    # kernels in columns and FFT plans, used by all threads
    g = permutedims(g)
    flags = FFTW.ESTIMATE | FFTW.UNALIGNED
    plan = FFTW.plan_fft!(zeros(ComplexF64, npad); flags = flags)
    iplan = FFTW.plan_ifft!(zeros(ComplexF64, npad); flags = flags)

    return (; f, f_idx, daughters, g, den, ss_rng, coi, plan, iplan)
end

"""
    _wcoh_smooth(x, p)

Smooth a wavelet (cross-)spectrum in time and scale using the filters pre-computed by `_wcoh_setup()`.

# Arguments

- `x::AbstractMatrix{<:Number}`: wavelet (cross-)spectrum, shape (frequencies, time points)
- `p::NamedTuple`: output of `_wcoh_setup()`

# Returns

- `Matrix{ComplexF64}`: smoothed spectrum, shape (frequencies, time points)
"""
function _wcoh_smooth(x::AbstractMatrix{<:Number}, p::NamedTuple)::Matrix{ComplexF64}
    nf, n = size(x)
    # time: Gaussian, wider for lower frequencies (constant number of cycles)
    y = Matrix{ComplexF64}(undef, n, nf)
    xp = zeros(ComplexF64, size(p.g, 1))
    @inbounds for frq_idx = 1:nf
        fill!(xp, 0)
        for i = 1:n
            xp[i] = x[frq_idx, i]
        end
        p.plan * xp
        for i in eachindex(xp)
            xp[i] *= p.g[i, frq_idx]
        end
        p.iplan * xp
        for i = 1:n
            y[i, frq_idx] = xp[i] / p.den[frq_idx, i]
        end
    end
    # scale: boxcar over the neighbouring frequencies
    z = zeros(ComplexF64, n, nf)
    @inbounds for frq_idx = 1:nf
        r = p.ss_rng[frq_idx]
        for k in r, i = 1:n
            z[i, frq_idx] += y[i, k]
        end
        for i = 1:n
            z[i, frq_idx] /= length(r)
        end
    end
    z = permutedims(z)
    return z
end

"""
    _wcoh_spectra(s1, s2, p; <keyword arguments>)

Wavelet auto- and cross-spectra of two signal vectors, normalized by the scale (Torrence & Webster 1999) and optionally smoothed in time and scale.

# Arguments

- `s1::AbstractVector`: signal vector
- `s2::AbstractVector`: signal vector
- `p::NamedTuple`: output of `_wcoh_setup()`
- `wt::T where {T <: CWT}`: continuous wavelet
- `smooth::Bool`: if `true`, smooth the spectra in time and scale

# Returns

Named tuple:

- `s12::Matrix{ComplexF64}`: cross-spectrum, shape (frequencies, time points)
- `s11::Matrix{Float64}`: auto-spectrum of `s1`
- `s22::Matrix{Float64}`: auto-spectrum of `s2`
"""
function _wcoh_spectra(
    s1::AbstractVector,
    s2::AbstractVector,
    p::NamedTuple;
    wt::T,
    smooth::Bool,
)::@NamedTuple{
    s12::Matrix{ComplexF64},
    s11::Matrix{Float64},
    s22::Matrix{Float64},
} where {T <: CWT}
    # CWT coefficients, shape (frequencies, time points)
    w1 = permutedims(ContinuousWavelets.cwt(Float64.(s1), wt, p.daughters)[:, p.f_idx])
    w2 = permutedims(ContinuousWavelets.cwt(Float64.(s2), wt, p.daughters)[:, p.f_idx])

    # scale normalization (1/s, s ∝ 1/f), required before smoothing over scales
    s12 = p.f .* w1 .* conj.(w2)
    s11 = p.f .* abs2.(w1)
    s22 = p.f .* abs2.(w2)

    if smooth
        s12 = _wcoh_smooth(s12, p)
        # both auto-spectra (real) at once, as the real and imaginary part; FFT round-off can
        # give tiny negative powers
        s = _wcoh_smooth(complex.(s11, s22), p)
        s11 = max.(real.(s), 0)
        s22 = max.(imag.(s), 0)
    end

    return (; s12, s11, s22)
end

"""
    _wcoherence(s1, s2; <keyword arguments>)

Calculate wavelet coherence, imaginary part of wavelet coherence and wavelet magnitude-squared coherence (MSC) for two 1-D signal vectors.

The continuous wavelet transforms `W1`, `W2` of both signals give the scale-normalized wavelet cross-spectrum `W1·W2*/s` and auto-spectra `|W1|²/s`, `|W2|²/s`, which are smoothed (`S`) in time and scale (Torrence & Webster 1999, Grinsted et al. 2004):

- coh = S(W1W2*/s) / √(S(|W1|²/s) · S(|W2|²/s)) (complex wavelet coherence)
- imcoh = Im(coh)
- msc = |coh|² (wavelet magnitude-squared coherence ∈ [0,1])

Without smoothing a single pair of signals gives coherence = 1 everywhere, so smoothing is always applied for 1-D signals.

# Arguments

- `s1::AbstractVector`: signal vector
- `s2::AbstractVector`: signal vector
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `wt::T where {T <: CWT}=wavelet(Morlet(2π), β=2)`: continuous wavelet, see ContinuousWavelets.jl documentation for the list of available wavelets; a complex (analytic) wavelet is required for the phase (`coh`, `imcoh`)
- `flim::Tuple{Real, Real}=(0, fs / 2)`: frequency limits
- `ts::Real=1`: time smoothing: standard deviation of the Gaussian kernel in cycles of each frequency (`ts / f` seconds)
- `ss::Real=0.6`: scale smoothing: width of the boxcar over frequencies in octaves (0.6: decorrelation length of the Morlet wavelet)

# Returns

Named tuple:

- `coh::Matrix{ComplexF64}`: wavelet coherence, shape (frequencies, time points)
- `imcoh::Matrix{Float64}`: imaginary part of wavelet coherence
- `msc::Matrix{Float64}`: wavelet magnitude-squared coherence
- `f::Vector{Float64}`: frequencies in Hz
- `t::Vector{Float64}`: time points in seconds
- `coi::Vector{Float64}`: cone of influence in seconds for each frequency: values closer than `coi` to the beginning or the end of the signal are affected by edge effects (see `coi_mask()`)
"""
function _wcoherence(
    s1::AbstractVector,
    s2::AbstractVector;
    fs::Int64,
    wt::T = wavelet(Morlet(2π); β = 2),
    flim::Tuple{Real, Real} = (0, fs / 2),
    ts::Real = 1,
    ss::Real = 0.6,
)::@NamedTuple{
    coh::Matrix{ComplexF64},
    imcoh::Matrix{Float64},
    msc::Matrix{Float64},
    f::Vector{Float64},
    t::Vector{Float64},
    coi::Vector{Float64},
} where {T <: CWT}
    # validate
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))
    s1, s2 = _veqlen(s1, s2)
    _check_tuple(flim, (0, fs / 2), "flim")
    ts > 0 || throw(ArgumentError("ts must be > 0."))
    ss >= 0 || throw(ArgumentError("ss must be ≥ 0."))

    p = _wcoh_setup(s1; fs = fs, wt = wt, flim = flim, ts = ts, ss = ss)
    s12, s11, s22 = _wcoh_spectra(s1, s2, p; wt = wt, smooth = true)
    f = p.f

    coh = @. s12 / sqrt(s11 * s22)
    imcoh = imag.(coh)
    msc = abs2.(coh)
    t = collect(0:(length(s1) - 1)) ./ fs
    coi = p.coi

    return (; coh, imcoh, msc, f, t, coi)
end

"""
    _wcoherence(s1, s2; <keyword arguments>)

Calculate wavelet coherence, imaginary part of wavelet coherence and wavelet magnitude-squared coherence (MSC) for two 3-D signal arrays.

The scale-normalized wavelet cross-spectrum and auto-spectra of each epoch are (optionally) smoothed in time and scale and summed over epochs; coherence is calculated from the sums at each frequency and time point:

- coh = Σ S(W1W2*/s) / √(Σ S(|W1|²/s) · Σ S(|W2|²/s)) (complex wavelet coherence)
- imcoh = Im(coh)
- msc = |coh|² (wavelet magnitude-squared coherence ∈ [0,1])

With `smooth = false` coherence is calculated across epochs only (time-locked, e.g. event-related coherence), which requires > 1 epoch.

# Arguments

- `s1::AbstractArray`: signal array, shape (channels, samples, epochs)
- `s2::AbstractArray`: signal array, shape (channels, samples, epochs)
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `wt::T where {T <: CWT}=wavelet(Morlet(2π), β=2)`: continuous wavelet, see ContinuousWavelets.jl documentation for the list of available wavelets; a complex (analytic) wavelet is required for the phase (`coh`, `imcoh`)
- `flim::Tuple{Real, Real}=(0, fs / 2)`: frequency limits
- `smooth::Bool=true`: if `true`, smooth the spectra in time and scale before averaging over epochs
- `ts::Real=1`: time smoothing: standard deviation of the Gaussian kernel in cycles of each frequency (`ts / f` seconds)
- `ss::Real=0.6`: scale smoothing: width of the boxcar over frequencies in octaves (0.6: decorrelation length of the Morlet wavelet)

# Returns

Named tuple:

- `coh::Array{ComplexF64, 3}`: wavelet coherence, shape (channels, frequencies, time points)
- `imcoh::Array{Float64, 3}`: imaginary part of wavelet coherence
- `msc::Array{Float64, 3}`: wavelet magnitude-squared coherence
- `f::Vector{Float64}`: frequencies in Hz
- `t::Vector{Float64}`: time points in seconds
- `coi::Vector{Float64}`: cone of influence in seconds for each frequency: values closer than `coi` to the beginning or the end of the signal are affected by edge effects (see `coi_mask()`)
"""
function _wcoherence(
    s1::AbstractArray,
    s2::AbstractArray;
    fs::Int64,
    wt::T = wavelet(Morlet(2π); β = 2),
    flim::Tuple{Real, Real} = (0, fs / 2),
    smooth::Bool = true,
    ts::Real = 1,
    ss::Real = 0.6,
)::@NamedTuple{
    coh::Array{ComplexF64, 3},
    imcoh::Array{Float64, 3},
    msc::Array{Float64, 3},
    f::Vector{Float64},
    t::Vector{Float64},
    coi::Vector{Float64},
} where {T <: CWT}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s1)
    _chk3d(s2)
    size(s1) == size(s2) || throw(ArgumentError("s1 and s2 must have the same size."))
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))
    _check_tuple(flim, (0, fs / 2), "flim")
    ts > 0 || throw(ArgumentError("ts must be > 0."))
    ss >= 0 || throw(ArgumentError("ss must be ≥ 0."))
    (smooth || size(s1, 3) > 1) || throw(
        ArgumentError("Number of epochs must be > 1 if smooth = false."),
    )

    ch_n = size(s1, 1)
    ep_n = size(s1, 3)
    p = _wcoh_setup(@view(s1[1, :, 1]); fs = fs, wt = wt, flim = flim, ts = ts, ss = ss)
    f = p.f
    t = collect(0:(size(s1, 2) - 1)) ./ fs

    # pre-allocate outputs
    coh = zeros(ComplexF64, ch_n, length(f), length(t))

    # silence ContinuousWavelets logging; always restore it, even on error
    _log_off()
    try
        @inbounds Threads.@threads for ch_idx = 1:ch_n
            s12 = zeros(ComplexF64, length(f), length(t))
            s11 = zeros(length(f), length(t))
            s22 = zeros(length(f), length(t))
            for ep_idx = 1:ep_n
                sp = _wcoh_spectra(
                    @view(s1[ch_idx, :, ep_idx]),
                    @view(s2[ch_idx, :, ep_idx]),
                    p;
                    wt = wt,
                    smooth = smooth,
                )
                s12 .+= sp.s12
                s11 .+= sp.s11
                s22 .+= sp.s22
            end
            coh[ch_idx, :, :] = @. s12 / sqrt(s11 * s22)
        end
    finally
        _log_on()
    end

    imcoh = imag.(coh)
    msc = abs2.(coh)
    coi = p.coi

    return (; coh, imcoh, msc, f, t, coi)
end

"""
    wcoherence(obj1, obj2; <keyword arguments>)

Calculate wavelet coherence, imaginary part of wavelet coherence and wavelet magnitude-squared coherence (MSC) for two NEURO objects: coherence as a function of frequency and time.

The scale-normalized wavelet cross-spectrum and auto-spectra of each epoch are (optionally) smoothed in time and scale (Torrence & Webster 1999, Grinsted et al. 2004) and summed over epochs; coherence is calculated from the sums at each frequency and time point:

- coh = Σ S(W1W2*/s) / √(Σ S(|W1|²/s) · Σ S(|W2|²/s)) (complex wavelet coherence)
- imcoh = Im(coh) (imaginary part - insensitive to zero-lag volume conduction)
- msc = |coh|² (wavelet magnitude-squared coherence ∈ [0,1])

With `smooth = false` coherence is calculated across epochs only (time-locked, e.g. event-related coherence), which requires > 1 epoch. For continuous (single-epoch) signals smoothing is required.

Values near the edges of each epoch, within the cone of influence (`coi`: the e-folding time of the wavelet power, longer for lower frequencies), are affected by edge effects; `coi_mask()` marks them.

# Arguments

- `obj1::NeuroAnalyzer.NEURO`: input NEURO object
- `obj2::NeuroAnalyzer.NEURO`: input NEURO object
- `ch1::Union{String, Vector{String}, Regex}`: channel name(s) in `obj1`
- `ch2::Union{String, Vector{String}, Regex}`: channel name(s) in `obj2`
- `ep1::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number; `:all`: all epochs
- `ep2::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number; `:all`: all epochs
- `wt::T where {T <: CWT}=wavelet(Morlet(2π), β=2)`: continuous wavelet, see ContinuousWavelets.jl documentation for the list of available wavelets; a complex (analytic) wavelet is required for the phase (`coh`, `imcoh`)
- `flim::Tuple{Real, Real}=(0, sr(obj1) / 2)`: frequency limits
- `smooth::Bool=true`: if `true`, smooth the spectra in time and scale before averaging over epochs
- `ts::Real=1`: time smoothing: standard deviation of the Gaussian kernel in cycles of each frequency (`ts / f` seconds)
- `ss::Real=0.6`: scale smoothing: width of the boxcar over frequencies in octaves (0.6: decorrelation length of the Morlet wavelet)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

Named tuple:

- `coh::Array{ComplexF64, 3}`: wavelet coherence, shape (channels, frequencies, time points)
- `imcoh::Array{Float64, 3}`: imaginary part of wavelet coherence
- `msc::Array{Float64, 3}`: wavelet magnitude-squared coherence
- `f::Vector{Float64}`: frequencies in Hz
- `t::Vector{Float64}`: time points in seconds (within the epoch)
- `coi::Vector{Float64}`: cone of influence in seconds for each frequency: values closer than `coi` to the beginning or the end of the epoch are affected by edge effects (see `coi_mask()`)

# See also

`coherence()`, `plot_heatmap()`, `coi_mask()`

# Examples

```julia
e = epoch(eeg; ep_len = 10)
w = wcoherence(e, e; ch1 = "F3", ch2 = "F4", ep1 = 1, ep2 = 1, flim = (1, 40))
plot_heatmap(w.msc[1, :, :]; x = w.t, y = w.f, title = "F3-F4")
```
"""
function wcoherence(
    obj1::NA.NEURO,
    obj2::NA.NEURO;
    ch1::Union{String, Vector{String}, Regex},
    ch2::Union{String, Vector{String}, Regex},
    ep1::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    ep2::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    wt::T = wavelet(Morlet(2π); β = 2),
    flim::Tuple{Real, Real} = (0, sr(obj1) / 2),
    smooth::Bool = true,
    ts::Real = 1,
    ss::Real = 0.6,
    exclude_bad_channels::Bool = NA.exclude_bad_channels,
)::@NamedTuple{
    coh::Array{ComplexF64, 3},
    imcoh::Array{Float64, 3},
    msc::Array{Float64, 3},
    f::Vector{Float64},
    t::Vector{Float64},
    coi::Vector{Float64},
} where {T <: CWT}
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

    _check_epochs(obj1, ep1)
    _check_epochs(obj2, ep2)
    _check_epochs(ep1, ep2)
    epoch_len(obj1) == epoch_len(obj2) ||
        throw(ArgumentError("OBJ1 and OBJ2 must have the same epoch lengths."))

    return _wcoherence(
        @view(obj1.data[ch1, :, ep1]),
        @view(obj2.data[ch2, :, ep2]);
        fs = sr(obj1),
        wt = wt,
        flim = flim,
        smooth = smooth,
        ts = ts,
        ss = ss,
    )
end
