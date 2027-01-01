export dpli

"""
    _dpli(s1, s2)

Calculate Directed Phase Lag Index (dPLI) for two 1-D signal vectors.

dPLI quantifies the fraction of time that s1 leads s2 in phase: `dPLI = ( {t : 0 < phd[t] < π} + 0.5 · {t : phd[t] = 0} ) / N`

where phd = s1_phase − s2_phase ∈ (−π, π].

- dPLI > 0.5 → s1 consistently leads s2
- dPLI < 0.5 → s2 consistently leads s1
- dPLI ≈ 0.5 → no consistent phase relationship

# Arguments

- `s1::AbstractVector`: signal vector
- `s2::AbstractVector`: signal vector

# Returns

Named tuple:

- `pv::Float64`: dPLI value ∈ [0, 1]
- `sd::Vector{Float64}`: signal difference (s2 - s1)
- `phd::Vector{Float64}`: instantaneous phase difference (s1_phase - s2_phase) ∈ (−π, π]
- `s1ph::Vector{Float64}`: instantaneous phase of s1
- `s2ph::Vector{Float64}`: instantaneous phase of s2

# References

1. Stam, C. J., & van Straaten, E. C. W. (2012). Go with the flow: Use of a directed phase lag index (dPLI) to characterize patterns of phase relations in a large-scale model of brain dynamics. NeuroImage, 62(3), 1415–1428.
"""
function _dpli(
    s1::AbstractVector,
    s2::AbstractVector,
)::@NamedTuple{
    pv::Float64,
    sd::Vector{Float64},
    phd::Vector{Float64},
    s1ph::Vector{Float64},
    s2ph::Vector{Float64},
}
    # validate
    length(s1) == length(s2) ||
        throw(ArgumentError("Both signals must have the same length."))

    # extract instantaneous phase via Hilbert transform
    s1ph = phases(s1)
    s2ph = phases(s2)

    # signal difference and instantaneous phase difference.
    sd = s1 - s2

    # instantaneous phase difference, wrapped to (−π, π]
    phd = angle.(cis.(s1ph .- s2ph))

    # dPLI calculation
    # r1: 0 < phd < π → s1 leads s2
    # r2: −π < phd < 0 → s2 leads s1
    # r3: phd == 0 → instantaneously synchronous (no direction)
    r1 = count(x -> 0 < x < π, phd)
    r2 = count(x -> -π < x < 0, phd)   # kept for completeness; cancels in formula
    r3 = count(x -> x == 0, phd)

    # dPLI: fraction of time s1 leads s2, with ties counting as 0.5
    # r2 cancels out of the numerator - only r1 and the tie-break matter
    pv = (r1 + 0.5 * r3) / length(s1)

    return (; pv, sd, phd, s1ph, s2ph)
end

# dPLI of two signals given by their phases (in (-π, π]), see _dpli()
function _dpli_phases(ph1::AbstractVector{Float64}, ph2::AbstractVector{Float64})::Float64
    p = Float64(π)
    # phase differences wrapped to (0, π) and equal to 0
    n_pos, n_0 = 0, 0
    @inbounds @simd for i in eachindex(ph1, ph2)
        d = ph1[i] - ph2[i]
        n_pos += ((0 < d) & (d <= p)) | (d < -p)
        n_0 += d == 0
    end
    return (n_pos + 0.5 * n_0) / length(ph1)
end

"""
    dpli(obj1, obj2; <keyword arguments>)

Calculate Directed Phase Lag Index (dPLI) for two NEURO objects.

dPLI quantifies the fraction of time that s1 leads s2 in phase: `dPLI = ( {t : 0 < phd[t] < π} + 0.5 · {t : phd[t] = 0} ) / N`

where phd = s1_phase − s2_phase ∈ (−π, π].

- dPLI > 0.5 → s1 consistently leads s2
- dPLI < 0.5 → s2 consistently leads s1
- dPLI ≈ 0.5 → no consistent phase relationship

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

- `pv::Matrix{Float64}`: dPLI values, shape (channels, epochs)
- `sd::Array{Float64, 3}`: signal difference, shape (channels, samples, epochs)
- `phd::Array{Float64, 3}`: phase difference, shape (channels, samples, epochs)
- `s1ph::Array{Float64, 3}`: signal 1 instantaneous phase, shape (channels, samples, epochs)
- `s2ph::Array{Float64, 3}`: signal 2 instantaneous phase, shape (channels, samples, epochs)

# See also

`plot(connectivity)`, `pli()`, `wpli()`, `psi()`

# References

1. Stam, C. J., & van Straaten, E. C. W. (2012). Go with the flow: Use of a directed phase lag index (dPLI) to characterize patterns of phase relations in a large-scale model of brain dynamics. NeuroImage, 62(3), 1415–1428.
"""
function dpli(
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
    # epoch length
    ep_len = epoch_len(obj1)

    # pre-allocate outputs
    pv = zeros(ch_n, ep_n)
    sd = zeros(ch_n, ep_len, ep_n)
    phd = zeros(ch_n, ep_len, ep_n)
    s1ph = zeros(ch_n, ep_len, ep_n)
    s2ph = zeros(ch_n, ep_len, ep_n)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        dpli_data = _dpli(
            @view(obj1.data[ch1[ch_idx], :, ep1[ep_idx]]),
            @view(obj2.data[ch2[ch_idx], :, ep2[ep_idx]]),
        )
        pv[ch_idx, ep_idx] = dpli_data.pv
        sd[ch_idx, :, ep_idx] = dpli_data.sd
        phd[ch_idx, :, ep_idx] = dpli_data.phd
        s1ph[ch_idx, :, ep_idx] = dpli_data.s1ph
        s2ph[ch_idx, :, ep_idx] = dpli_data.s2ph
    end

    return _result(
        NA.CONNECTIVITY, :dpli, obj1, ch1, obj2, ch2, (; pv, sd, phd, s1ph, s2ph);
        ep = ep1,
    )
end

"""
    dpli(obj; <keyword arguments>)

Calculate Directed Phase Lag Index (dPLI) for a NEURO object.

dPLI quantifies the fraction of time that s1 leads s2 in phase: `dPLI = ( {t : 0 < phd[t] < π} + 0.5 · {t : phd[t] = 0} ) / N`

where phd = s1_phase − s2_phase ∈ (−π, π].

- dPLI > 0.5 → s1 consistently leads s2
- dPLI < 0.5 → s2 consistently leads s1
- dPLI ≈ 0.5 → no consistent phase relationship

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)

# Returns

`NeuroAnalyzer.CONNECTIVITY`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `pv::Array{Float64, 3}`: dPLI values, shape (channels, channels, epochs); `[i, j]` is the dPLI of channel i relative to channel j (`[j, i] = 1 - [i, j]`, diagonal 0.5)

# See also

`plot(connectivity)`, `pli()`, `wpli()`, `psi()`

# References

1. Stam, C. J., & van Straaten, E. C. W. (2012). Go with the flow: Use of a directed phase lag index (dPLI) to characterize patterns of phase relations in a large-scale model of brain dynamics. NeuroImage, 62(3), 1415–1428.
"""
function dpli(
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
    # pre-allocate output
    pv = zeros(ch_n, ch_n, ep_n)

    # phases of each channel are calculated once
    ph = DSP.angle.(_hilbert_channels(obj.data, ch))
    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx1, ep_idx = idx[1], idx[2]
        for ch_idx2 = 1:(ch_idx1 - 1)
            v = _dpli_phases(@view(ph[:, ch_idx1, ep_idx]), @view(ph[:, ch_idx2, ep_idx]))
            # dPLI is directed: dPLI(j, i) = 1 - dPLI(i, j)
            pv[ch_idx1, ch_idx2, ep_idx] = v
            pv[ch_idx2, ch_idx1, ep_idx] = 1 - v
        end
        # a channel with itself: no phase difference
        pv[ch_idx1, ch_idx1, ep_idx] = 0.5
    end
    return _result(NA.CONNECTIVITY, :dpli, obj, ch, (; pv))
end
