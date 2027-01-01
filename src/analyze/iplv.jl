export iplv

"""
    _iplv(s1, s2)

Calculate Imaginary Phase Locking Value (IPLV) for two 1-D signal vectors.

The IPLV is the absolute imaginary part of the mean complex phase difference:

IPLV = |Im( mean( exp(i·Δφ) ) )|

Unlike the standard PLV, the imaginary component is insensitive to spurious zero-lag synchrony introduced by volume conduction, making it more specific to true neural coupling.

# Arguments

- `s1::AbstractVector`: signal vector
- `s2::AbstractVector`: signal vector

# Returns

Named tuple:

- `ipl::Float64`: IPLV value
- `sd::Vector{Float64}`: signal difference (s1 - s2)
- `phd::Vector{Float64}`: phase difference (s1 - s2)
- `s1ph::Vector{Float64}`: instantaneous phase of s1
- `s2ph::Vector{Float64}`: instantaneous phase of s2

# References

1. Aydore S, Pantazis D, Leahy RM. A note on the phase locking value and its properties. NeuroImage. 2013 July;74:231–44.
"""
function _iplv(
    s1::AbstractVector,
    s2::AbstractVector,
)::@NamedTuple{
    ipl::Float64,
    sd::Vector{Float64},
    phd::Vector{Float64},
    s1ph::Vector{Float64},
    s2ph::Vector{Float64},
}
    # validate
    length(s1) == length(s2) ||
        throw(ArgumentError("Both signals must have the same length."))

    # instantaneous phases via Hilbert transform
    s1ph = phases(s1)
    s2ph = phases(s2)

    # signal and phase differences
    sd = s1 .- s2
    phd = s1ph .- s2ph

    # IPLV
    ipl = abs(imag(mean(Base.cis, phd))) # cis(phd) = exp(im * phd)

    return (ipl = ipl, sd = sd, phd = phd, s1ph = s1ph, s2ph = s2ph)
end

"""
    iplv(obj1, obj2; <keyword arguments>)

Calculate Imaginary Phase Locking Value (IPLV) between channel-matched pairs of two NEURO objects.

The IPLV is the absolute imaginary part of the mean complex phase difference:

IPLV = |Im( mean( exp(i·Δφ) ) )|

Unlike the standard PLV, the imaginary component is insensitive to spurious zero-lag synchrony introduced by volume conduction, making it more specific to true neural coupling.

# Arguments

- `obj1::NeuroAnalyzer.NEURO`: input NEURO object
- `obj2::NeuroAnalyzer.NEURO`: input NEURO object
- `ch1::Union{String, Vector{String}, Regex}`: channel name(s) in `obj1`
- `ch2::Union{String, Vector{String}, Regex}`: channel name(s) in `obj2`
- `ep1::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj1`; `:all`: all epochs
- `ep2::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj2`; `:all`: all epochs
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)

# Returns

`NeuroAnalyzer.CONNECTIVITY`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `ipl::Matrix{Float64}`: IPLV value, shape (channels, epochs)
- `sd::Array{Float64, 3}`: signal difference (s1 - s2), shape (channels, samples, epochs)
- `phd::Array{Float64, 3}`: phase difference (s1 - s2), shape (channels, samples, epochs)
- `s1ph::Array{Float64, 3}`: signal 1 phases, shape (channels, samples, epochs)
- `s2ph::Array{Float64, 3}`: signal 2 phases, shape (channels, samples, epochs)

# See also

`plot(connectivity)`, `plv()`, `wpli()`, `ispc()`

# References

1. Aydore S, Pantazis D, Leahy RM. A note on the phase locking value and its properties. NeuroImage. 2013 July;74:231–44.
"""
function iplv(
    obj1::NA.NEURO,
    obj2::NA.NEURO;
    ch1::Union{String, Vector{String}, Regex},
    ch2::Union{String, Vector{String}, Regex},
    ep1::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    ep2::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::NA.CONNECTIVITY
    ep1 = _ep(obj1, ep1)
    ep2 = _ep(obj2, ep2)
    # resolve the channel pairs (user order kept, bad pairs removed)
    ch1, ch2 = _ch_pairs(obj1, ch1, obj2, ch2, exclude_bad_channels)
    isempty(ch1) && throw(ArgumentError("No channels selected."))
    isempty(ch2) && throw(ArgumentError("No channels selected."))
    _check_channels(ch1, ch2)

    # validate epoch indices and ensure both objects have matching epoch structure
    _check_epochs(obj1, ep1)
    _check_epochs(obj2, ep2)
    # normalize scalar epoch arguments to vectors so indexing is uniform
    ep1 = _n2v(ep1)
    ep2 = _n2v(ep2)
    _check_epochs(ep1, ep2)
    epoch_len(obj1) == epoch_len(obj2) ||
        throw(ArgumentError("OBJ1 and OBJ2 must have the same epoch lengths."))

    # number of channels
    ch_n = length(ch1)
    # number of epochs
    ep_n = length(ep1)

    # pre-allocate output
    ipl = zeros(ch_n, ep_n)
    sd = zeros(ch_n, epoch_len(obj1), ep_n)
    phd = zeros(ch_n, epoch_len(obj1), ep_n)
    s1ph = zeros(ch_n, epoch_len(obj1), ep_n)
    s2ph = zeros(ch_n, epoch_len(obj1), ep_n)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        iplv_data = _iplv(
            @view(obj1.data[ch1[ch_idx], :, ep1[ep_idx]]),
            @view(obj2.data[ch2[ch_idx], :, ep2[ep_idx]]),
        )
        ipl[ch_idx, ep_idx] = iplv_data.ipl
        sd[ch_idx, :, ep_idx] = iplv_data.sd
        phd[ch_idx, :, ep_idx] = iplv_data.phd
        s1ph[ch_idx, :, ep_idx] = iplv_data.s1ph
        s2ph[ch_idx, :, ep_idx] = iplv_data.s2ph
    end

    return _result(
        NA.CONNECTIVITY, :iplv, obj1, ch1, obj2, ch2, (; ipl, sd, phd, s1ph, s2ph);
        ep = ep1,
    )
end

"""
    iplv(obj; <keyword arguments>)

Calculate Imaginary Phase Locking Value (IPLV) for all channel pairs of a NEURO object.

The IPLV is the absolute imaginary part of the mean complex phase difference:

IPLV = |Im( mean( exp(i·Δφ) ) )|

Unlike the standard PLV, the imaginary component is insensitive to spurious zero-lag synchrony introduced by volume conduction, making it more specific to true neural coupling.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)

# Returns

`NeuroAnalyzer.CONNECTIVITY`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `ipl::Array{Float64, 3}`: IPLV matrix, shape `(channels, channels, epochs)`; symmetric with zeros on the diagonal

# See also

`plot(connectivity)`, `plv()`, `wpli()`, `ispc()`

# References

1. Aydore S, Pantazis D, Leahy RM. A note on the phase locking value and its properties. NeuroImage. 2013 July;74:231–44.
"""
function iplv(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::NA.CONNECTIVITY
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    # number of channels
    ch_n = length(ch)
    # number of epochs
    ep_n = nepochs(obj)

    # pre-allocate symmetric output: channels × channels × epochs
    # only the lower triangle is computed
    ipl = zeros(ch_n, ch_n, ep_n)

    # compute lower triangle (ch_idx2 < ch_idx1); diagonal is zero by definition
    # phases of each channel are calculated once
    c, d = _hilbert_cossin(obj.data, ch)
    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx1, ep_idx = idx[1], idx[2]
        for ch_idx2 = 1:(ch_idx1 - 1)
            v = _mean_phasor(
                @view(c[:, ch_idx1, ep_idx]), @view(d[:, ch_idx1, ep_idx]),
                @view(c[:, ch_idx2, ep_idx]), @view(d[:, ch_idx2, ep_idx]),
            )
            ipl[ch_idx1, ch_idx2, ep_idx] = abs(imag(v))
        end
    end

    # mirror the lower triangle to the upper triangle to produce the full symmetric matrix
    return _result(NA.CONNECTIVITY, :iplv, obj, ch, (; ipl = _copy_lt2ut(ipl)))
end
