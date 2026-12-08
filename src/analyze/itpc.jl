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

    # compute instantaneous phase for every epoch (in parallel if `threaded`, e.g. when
    # the caller has fewer channels than threads)
    s_phase = reduce(
        hcat,
        _tmap(ep_idx -> htransform(@view(s[1, :, ep_idx])).ph, ep_n; threaded = threaded),
    )

    itpcph = s_phase[t, :]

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
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)
- `t::Real`: time point in seconds at which ITPC is calculated
- `w::Union{Vector{<:Real}, Nothing}=nothing`: optional per-epoch weights

# Returns

Named tuple:

- `itpcv::Vector{Float64}`: ITPC or wITPC value per channel
- `itpcz::Vector{Float64}`: Rayleigh's ITPC z statistic per channel
- `itpca::Vector{Float64}`: ITPC angle per channel
- `itpcph::Matrix{Float64}`: instantaneous phases at `t`, shape (channels, epochs)
"""
function itpc(
    obj::NeuroAnalyzer.NEURO;
    ch::Union{String, Vector{String}, Regex},
    t::Real,
    w::Union{Vector{<:Real}, Nothing} = nothing,
    exclude_bad_channels::Bool = NeuroAnalyzer.exclude_bad_channels,
)::@NamedTuple{
    itpcv::Vector{Float64},
    itpcz::Vector{Float64},
    itpca::Vector{Float64},
    itpcph::Matrix{Float64},
}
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

    Threads.@threads :static for ch_idx = 1:ch_n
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

    return (; itpcv, itpcz, itpca, itpcph)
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
        itpcph[:, ep_idx] = htransform(@view(s[1, :, ep_idx])).ph
    end

    for idx in axes(itpcph, 1)
        # hoist the mean phasor so it is computed once per time point, not twice
        mphasor = mean(Base.cis.(@view(itpcph[idx, :])) .* w)
        itpcv[idx] = abs(mphasor)
        itpca[idx] = DSP.angle(mphasor)
        itpcz[idx] = ep_n * itpcv[idx]^2
    end

    return (; itpcv, itpcz, itpca, itpcph)
end

"""
    _itpc_frq(obj, ch, frq; <keyword arguments>)

ITPC over time at one frequency: the epochs of the channel `ch` (index) are convolved with a Morlet wavelet (10 cycles) at the frequency `frq`, and ITPC is calculated at every time point (`_itpc_spec()`).

# Returns

Named tuple:

- `itpcv::Vector{Float64}`: ITPC (or wITPC) at every time point
- `itpcz::Vector{Float64}`: Rayleigh's ITPC z statistic at every time point
"""
function _itpc_frq(
    obj::NeuroAnalyzer.NEURO,
    ch::Int64,
    frq::Real;
    w::Union{AbstractVector, Nothing} = nothing,
)::@NamedTuple{itpcv::Vector{Float64}, itpcz::Vector{Float64}}
    ep_n = nepochs(obj)
    ep_len = epoch_len(obj)

    # Morlet wavelet and the half-kernel offset for trimming
    kernel = generate_morlet(sr(obj), frq, 1, ncyc = 10)
    half_kernel = floor(Int64, length(kernel) / 2) + 1

    # convolve each epoch with the Morlet kernel
    s_conv = zeros(Float64, 1, ep_len, ep_n)
    @inbounds for ep_idx = 1:ep_n
        s_conv[1, :, ep_idx] = DSP.conv(
            @view(obj.data[ch, :, ep_idx]),
            kernel,
        )[(half_kernel - 1):(end - half_kernel)]
    end

    # ITPC at every time point of the convolved signal
    r = _itpc_spec(s_conv; w = w)
    return (itpcv = r.itpcv, itpcz = r.itpcz)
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
- `ch::String`: channel to analyze
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)
- `flim::Tuple{Real, Real}=(0, sr(obj) / 2)`: frequency bounds for the spectrogram
- `nfrq::Int64=_tlength(flim)`: number of frequencies
- `frq::Symbol=:lin`: frequency scaling - `:lin` or `:log`
- `w::Union{Vector{<:Real}, Nothing}=nothing`: optional vector of epochs/trials weights for wITPC calculation

# Returns

Named tuple:

- `itpcs::Matrix{Float64}`: ITPC spectrogram, shape `(frequencies, samples)`
- `itpczs::Matrix{Float64}`: ITPCZ spectrogram, shape `(frequencies, samples)`
- `f::Vector{Float64}`: frequency vector
"""
function itpc_spec(
    obj::NeuroAnalyzer.NEURO;
    ch::String,
    flim::Tuple{Real, Real} = (0, sr(obj) / 2),
    nfrq::Int64 = _tlength(flim),
    frq::Symbol = :lin,
    w::Union{Vector{<:Real}, Nothing} = nothing,
    exclude_bad_channels::Bool = NeuroAnalyzer.exclude_bad_channels,
)::@NamedTuple{
    itpcs::Matrix{Float64},
    itpczs::Matrix{Float64},
    f::Vector{Float64},
}
    # validate
    _check_var(frq, [:log, :lin], "frq")
    _check_tuple(flim, (0, sr(obj) / 2), "flim")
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
    length(ch) == 1 || throw(ArgumentError("ch must resolve to exactly one channel."))

    # number of channels
    ch_n = length(ch)
    # number of epochs
    ep_n = nepochs(obj)
    # epoch length
    ep_len = epoch_len(obj)
    ep_n >= 2 || throw(ArgumentError("OBJ must contain ≥ 2 epochs."))

    # pre-allocate outputs
    itpcs = zeros(nfrq, ep_len)
    itpczs = zeros(nfrq, ep_len)

    # initialize progress bar
    progbar = Progress(nfrq; dt = 1, barlen = 20, color = :white, enabled = progress_bar)
    @inbounds Threads.@threads :static for frq_idx = 1:nfrq
        itpc_data = _itpc_frq(obj, ch[1], f[frq_idx]; w = w)
        itpcs[frq_idx, :] = itpc_data.itpcv
        itpczs[frq_idx, :] = itpc_data.itpcz

        progress_bar && next!(progbar)
    end
    progress_bar && finish!(progbar)

    return (; itpcs, itpczs, f)
end
