export itpc
export itpc_spec

"""
    _itpc(s; <keyword arguments>)

Calculate ITPC (Inter-Trial Phase Clustering) at sample `t` over epochs for a 3-D signal array.

ITPC measures the consistency of the instantaneous phase across epochs at a given time point (or across all time points for the spectrogram variant):

ITPC value = |mean( w .* exp(i·φ) )| (0 = random, 1 = perfect lock)
ITPC z = N · ITPC² (Rayleigh statistic)
ITPC angle = angle( mean( w .* exp(i·φ) ) ) (preferred phase)

The weighted variant (wITPC) allows per-epoch importance weights.

# Arguments

- `s::AbstractArray`: single-channel array (1, samples, epochs)
- `t::Int64`: time point (sample number) at which ITPC is calculated
- `w::Union{AbstractVector, Nothing}`: optional vector of epochs/trials weights for wITPC calculation
- `threaded::Bool=false`: compute the phases of the epochs in parallel

# Returns

Named tuple:

- `itpcv::Float64`: ITPC (or wITPC) value
- `itpcz::Float64`: Rayleigh's ITPC z statistic
- `itpca::Float64`: ITPC angle (preferred phase)
- `itpcph::Vector{Float64}`: instantaneous phases at time `t` across epochs

# References

1. Cohen, M. X. (2014). Analyzing Neural Time Series Data: Theory and Practice.Cambridge: MIT Press
"""
function _itpc(
    s::AbstractArray;
    t::Int64,
    w::Union{AbstractVector, Nothing} = nothing,
    threaded::Bool = false,
)::@NamedTuple{
    itpcv::Float64,
    itpcz::Float64,
    itpca::Float64,
    itpcph::Vector{Float64},
}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # validate
    t >= 1 || throw(ArgumentError("t must be ≥ 1."))
    t <= size(s, 2) || throw(ArgumentError("t must be ≤ $(size(s, 2))."))
    size(s, 1) == 1 || throw(ArgumentError("s must have 1 channel."))

    # number of epochs
    ep_n = size(s, 3)

    # weights (a copy: the caller's vector is not modified); negative weights are shifted
    w = isnothing(w) ? ones(ep_n) : Vector{Float64}(w)
    any(i -> i < 0, w) && (w .+= abs(minimum(w)))
    length(w) == ep_n || throw(
        ArgumentError(
            "Length of w ($(length(w))) and number of epochs ($ep_n) must be equal.",
        ),
    )

    # compute instantaneous phase at `t` for every epoch (in parallel if `threaded`, e.g.
    # when the caller has fewer channels than threads)
    itpcph = Vector{Float64}(
        _tmap(
            ep_idx -> DSP.angle(_hilbert(@view(s[1, :, ep_idx]))[t]), ep_n;
            threaded = threaded,
        ),
    )

    # compute mean weighted complex phasor once; reuse for val, ang, and z_val
    mphasor = mean(Base.cis.(itpcph) .* w)

    itpcv = abs(mphasor)
    itpca = DSP.angle(mphasor)
    itpcz = ep_n * itpcv^2

    return (; itpcv, itpcz, itpca, itpcph)
end

"""
    itpc(obj; <keyword arguments>)

Calculate ITPC (Inter-Trial Phase Clustering) at time `t` over epochs for a NEURO object.

ITPC measures the consistency of the instantaneous phase across epochs at a given time point (or across all time points for the spectrogram variant):

ITPC value = |mean( w .* exp(i·φ) )| (0 = random, 1 = perfect lock)
ITPC z = N · ITPC² (Rayleigh statistic)
ITPC angle = angle( mean( w .* exp(i·φ) ) ) (preferred phase)

The weighted variant (wITPC) allows per-epoch importance weights.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)
- `t::Real`: time point in seconds at which ITPC is calculated
- `w::Union{Vector{<:Real}, Nothing}=nothing`: optional per-epoch weights

# Returns

`NeuroAnalyzer.PHASES`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `itpcv::Vector{Float64}`: ITPC or wITPC value per channel
- `itpcz::Vector{Float64}`: Rayleigh's ITPC z statistic per channel
- `itpca::Vector{Float64}`: ITPC angle per channel
- `itpcph::Matrix{Float64}`: instantaneous phases at `t`, shape (channels, epochs)

# See also

`plot(phases)`, `itpc_spec()`, `plot_itpc()`

# Examples

```julia
e = epoch(eeg; marker_value = "s70", offset = 0.2, ep_len = 1)
i = itpc(e; ch = "eeg", t = 0.1)
i.itpcv
```
"""
function itpc(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    t::Real,
    w::Union{Vector{<:Real}, Nothing} = nothing,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::NA.PHASES
    # number of epochs
    ep_n = nepochs(obj)
    ep_n >= 2 || throw(ArgumentError("OBJ must contain ≥ 2 epochs."))

    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    # number of channels
    ch_n = length(ch)

    # get time point index
    t_idx = vsearch(t, obj.epoch_time)

    # pre-allocate outputs
    itpcv = zeros(ch_n)
    itpcz = zeros(ch_n)
    itpca = zeros(ch_n)
    itpcph = zeros(ch_n, ep_n)

    Threads.@threads for ch_idx = 1:ch_n
        @inbounds begin
            itpc_data = _itpc(
                reshape(
                    @view(obj.data[ch[ch_idx], :, :]), 1, size(obj.data, 2), ep_n,
                ),
                t = t_idx,
                w = w,
                threaded = ch_n < Threads.nthreads(),
            )
            itpcv[ch_idx] = itpc_data.itpcv
            itpcz[ch_idx] = itpc_data.itpcz
            itpca[ch_idx] = itpc_data.itpca
            itpcph[ch_idx, :] = itpc_data.itpcph
        end
    end

    return _result(
        NA.PHASES, :itpc, obj, ch, (; itpcv, itpcz, itpca, itpcph); t,
    )
end

"""
    _itpc_spec(s; <keyword arguments>)

Calculate the ITPC spectrogram (ITPC at every time point) for a 3-D signal array.

ITPC measures the consistency of the instantaneous phase across epochs at a given time point (or across all time points for the spectrogram variant):

ITPC value = |mean( w .* exp(i·φ) )| (0 = random, 1 = perfect lock)
ITPC z = N · ITPC² (Rayleigh statistic)
ITPC angle = angle( mean( w .* exp(i·φ) ) ) (preferred phase)

The weighted variant (wITPC) allows per-epoch importance weights.

# Arguments

- `s::AbstractArray`: single-channel array (1, samples, epochs)
- `w::Union{AbstractVector, Nothing}`: optional per-epoch weights

# Returns

Named tuple:

- `itpcv::Vector{Float64}`: ITPC or wITPC value per channel
- `itpcz::Vector{Float64}`: Rayleigh's ITPC z statistic per channel
- `itpca::Vector{Float64}`: ITPC angle per channel
- `itpcph::Matrix{Float64}`: instantaneous phases at `t`, shape (channels, epochs)
"""
function _itpc_spec(
    s::AbstractArray;
    w::Union{AbstractVector, Nothing} = nothing,
)::@NamedTuple{
    itpcv::Vector{Float64},
    itpcz::Vector{Float64},
    itpca::Vector{Float64},
    itpcph::Matrix{Float64},
}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)
    size(s, 1) == 1 || throw(ArgumentError("s must have 1 channel."))

    # number of epochs
    ep_n = size(s, 3)

    # weights (a copy: the caller's vector is not modified); negative weights are shifted
    w = isnothing(w) ? ones(ep_n) : Vector{Float64}(w)
    any(i -> i < 0, w) && (w .+= abs(minimum(w)))
    length(w) == ep_n || throw(
        ArgumentError(
            "Length of w ($(length(w))) and number of epochs ($ep_n) must be equal.",
        ),
    )

    # pre-allocate outputs
    itpcph = zeros(size(s, 2), ep_n)
    itpcv = zeros(size(s, 2))
    itpca = zeros(size(s, 2))
    itpcz = zeros(size(s, 2))

    @inbounds for ep_idx = 1:ep_n
        itpcph[:, ep_idx] = phases(@view(s[1, :, ep_idx]))
    end
    _itpc_phases!(itpcv, itpcz, itpca, itpcph, w)

    return (; itpcv, itpcz, itpca, itpcph)
end

# ITPC, Rayleigh's z and the mean angle at every time point of the phases `ph` (time points ×
# epochs), with epoch weights `w`
function _itpc_phases!(
    itpcv::AbstractVector,
    itpcz::AbstractVector,
    itpca::AbstractVector,
    ph::AbstractMatrix,
    w::AbstractVector,
)::Nothing
    ep_n = size(ph, 2)
    # weighted sums of the unit phasors over epochs
    m = zeros(ComplexF64, size(ph, 1))
    @inbounds for ep_idx = 1:ep_n
        for idx in axes(ph, 1)
            m[idx] += Base.cis(ph[idx, ep_idx]) * w[ep_idx]
        end
    end
    @inbounds for idx in axes(ph, 1)
        mphasor = m[idx] / ep_n
        itpcv[idx] = abs(mphasor)
        itpca[idx] = DSP.angle(mphasor)
        itpcz[idx] = ep_n * itpcv[idx]^2
    end
    return nothing
end

# number of wavelet cycles at the frequency `f` of a time-frequency map with the frequency
# limits `flim` and scaling `frq`: `ncyc`, or for a tuple spaced geometrically from `ncyc[1]`
# (at `flim[1]`) to `ncyc[2]` (at `flim[2]`), as the frequencies of the map (`frq`)
function _itpc_ncyc(
    f::Real,
    ncyc::Union{Int64, Tuple{Int64, Int64}};
    flim::Tuple{Real, Real},
    frq::Symbol = :lin,
)::Int64
    ncyc isa Int64 && return ncyc
    flim[2] > flim[1] || return ncyc[1]
    # position of f between the frequency limits (0: flim[1], 1: flim[2])
    x =
        frq === :log && flim[1] > 0 && f > 0 ? log(f / flim[1]) / log(flim[2] / flim[1]) :
        (f - flim[1]) / (flim[2] - flim[1])
    x = clamp(x, 0, 1)
    return round(Int64, ncyc[1] * (ncyc[2] / ncyc[1])^x)
end

# validate the number of wavelet cycles
function _check_ncyc(ncyc::Union{Int64, Tuple{Int64, Int64}})::Nothing
    if ncyc isa Int64
        ncyc >= 1 || throw(ArgumentError("ncyc must be ≥ 1."))
    else
        (ncyc[1] >= 1 && ncyc[2] >= 1) ||
            throw(ArgumentError("ncyc[1] and ncyc[2] must be ≥ 1."))
    end
    return nothing
end

"""
    _itpc_frq(obj, ch, frq; <keyword arguments>)

ITPC over time at one frequency: the epochs of the channel `ch` (index) are convolved with a complex Morlet wavelet of `ncyc` cycles at the frequency `frq`, and ITPC is calculated from the phases at every time point. The wavelet is long enough for its Gaussian envelope (± 3 SD, at least ± 1 s).

# Returns

Named tuple:

- `itpcv::Vector{Float64}`: ITPC (or wITPC) at every time point
- `itpcz::Vector{Float64}`: Rayleigh's ITPC z statistic at every time point
"""
function _itpc_frq(
    obj::NA.NEURO,
    ch::Int64,
    frq::Real;
    w::Union{AbstractVector, Nothing} = nothing,
    ncyc::Int64 = 7,
)::@NamedTuple{itpcv::Vector{Float64}, itpcz::Vector{Float64}}
    ncyc >= 1 || throw(ArgumentError("ncyc must be ≥ 1."))
    ep_n = nepochs(obj)
    ep_len = epoch_len(obj)

    # weights (a copy: the caller's vector is not modified); negative weights are shifted
    w = isnothing(w) ? ones(ep_n) : Vector{Float64}(w)
    any(i -> i < 0, w) && (w .+= abs(minimum(w)))
    length(w) == ep_n || throw(
        ArgumentError(
            "Length of w ($(length(w))) and number of epochs ($ep_n) must be equal.",
        ),
    )

    # complex Morlet wavelet; half-length: 3 SD of the Gaussian (σ = ncyc / 2πf), ≥ 1 s
    t = frq > 0 ? max(1.0, 3 * ncyc / (2 * pi * frq)) : 1.0
    kernel = generate_morlet(sr(obj), frq, t; ncyc = ncyc, complex = true)

    # phases of the convolved epochs (time points × epochs)
    ph = zeros(ep_len, ep_n)
    cfg = _fconv_config(kernel, ep_len)
    @inbounds for ep_idx = 1:ep_n
        ph[:, ep_idx] .= DSP.angle.(_fconv(@view(obj.data[ch, :, ep_idx]), cfg))
    end

    itpcv = zeros(ep_len)
    itpcz = zeros(ep_len)
    itpca = zeros(ep_len)
    _itpc_phases!(itpcv, itpcz, itpca, ph, w)

    return (; itpcv, itpcz)
end

"""
    itpc_spec(obj; <keyword arguments>)

Calculate the ITPC spectrogram (ITPC at each frequency and time point) for a NEURO object.

ITPC measures the consistency of the instantaneous phase across epochs at a given time point (or across all time points for the spectrogram variant):

ITPC value = |mean( w .* exp(i·φ) )| (0 = random, 1 = perfect lock)
ITPC z = N · ITPC² (Rayleigh statistic)
ITPC angle = angle( mean( w .* exp(i·φ) ) ) (preferred phase)

The weighted variant (wITPC) allows per-epoch importance weights.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)
- `flim::Tuple{Real, Real}=(0, sr(obj) / 2)`: frequency bounds for the spectrogram
- `nfrq::Int64=_tlength(flim)`: number of frequencies
- `frq::Symbol=:lin`: frequency scaling - `:lin` or `:log`
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=(3, 10)`: number of cycles of the Morlet wavelets; for a tuple the number of cycles is geometrically spaced from `ncyc[1]` (at the lowest frequency) to `ncyc[2]` (at the highest), so that the wavelets of low frequencies are not longer than the epochs (better time resolution) and those of high frequencies are not too short (better frequency resolution)
- `w::Union{Vector{<:Real}, Nothing}=nothing`: optional vector of epochs/trials weights for wITPC calculation

# Returns

`NeuroAnalyzer.SPECTROGRAM`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `itpcs::Array{Float64}`: ITPC spectrogram, shape `(frequencies, samples)`; several channels: `(frequencies, samples, channels)`
- `itpczs::Array{Float64}`: ITPCZ spectrogram, the same shape
- `f::Vector{Float64}`: frequencies
- `t::Vector{Float64}`: time points in seconds

# See also

`plot(spectrogram)`, `itpc()`, `plot_itpc()`

# Examples

```julia
e = epoch(eeg; marker_value = "s70", offset = 0.5, ep_len = 1.5)
i = itpc_spec(e; ch = "Cz", flim = (2, 40))
plot(i)
# time course at 10 Hz
plot(i; f = 10)
```
"""
function itpc_spec(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    flim::Tuple{Real, Real} = (0, sr(obj) / 2),
    nfrq::Int64 = _tlength(flim),
    frq::Symbol = :lin,
    ncyc::Union{Int64, Tuple{Int64, Int64}} = (3, 10),
    w::Union{Vector{<:Real}, Nothing} = nothing,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::NA.SPECTROGRAM
    # validate
    _check_var(frq, [:log, :lin], "frq")
    _check_tuple(flim, (0, sr(obj) / 2), "flim")
    _check_ncyc(ncyc)
    nfrq >= 2 || throw(ArgumentError("nfrq must be ≥ 2."))

    # build frequency vector; log scale requires a strictly positive lower bound
    if frq === :log
        flim[1] > 0 ||
            throw(ArgumentError("For :log scale, lower flim bound must be > 0 Hz."))
        f = round.(logspace(flim[1], flim[2], nfrq); digits = 3)
    else
        f = linspace(flim[1], flim[2], nfrq)
    end

    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    # number of channels
    ch_n = length(ch)
    # number of epochs
    ep_n = nepochs(obj)
    # epoch length
    ep_len = epoch_len(obj)
    ep_n >= 2 || throw(ArgumentError("OBJ must contain ≥ 2 epochs."))

    # pre-allocate outputs
    itpcs = zeros(nfrq, ep_len, ch_n)
    itpczs = zeros(nfrq, ep_len, ch_n)

    # initialize progress bar
    progbar = Progress(
        nfrq * ch_n; dt = 1, barlen = 20, color = :white, enabled = _progress_bar(),
    )
    @inbounds Threads.@threads for idx in CartesianIndices((nfrq, ch_n))
        frq_idx, ch_idx = idx[1], idx[2]
        itpc_data = _itpc_frq(obj, ch[ch_idx], f[frq_idx]; w = w,
            ncyc = _itpc_ncyc(f[frq_idx], ncyc; flim = (f[1], f[end]), frq = frq))
        itpcs[frq_idx, :, ch_idx] = itpc_data.itpcv
        itpczs[frq_idx, :, ch_idx] = itpc_data.itpcz

        _progress_bar() && next!(progbar)
    end
    _progress_bar() && finish!(progbar)

    # one channel: matrices
    if ch_n == 1
        itpcs, itpczs = itpcs[:, :, 1], itpczs[:, :, 1]
    end

    return _result(
        NA.SPECTROGRAM, :itpc_spec, obj, ch,
        (; itpcs, itpczs, f, t = Vector{Float64}(obj.epoch_time));
        frq,
    )
end
