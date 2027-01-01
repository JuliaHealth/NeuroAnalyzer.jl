export pli

"""
    _pli(s1, s2)

Calculate Phase Lag Index (PLI) for two 1-D signal vectors.

# Arguments

- `s1::AbstractVector`: signal vector
- `s2::AbstractVector`: signal vector

# Returns

Named tuple:

- `pv::Float64`: PLI value
- `sd::Vector{Float64}`: signal difference (s1 - s2)
- `phd::Vector{Float64}`: phase difference (s1 - s2), wrapped to (-π, π]
- `s1ph::Vector{Float64}`: signal 1 phase
- `s2ph::Vector{Float64}`: signal 2 phase

# References

1. Stam CJ, Nolte G, Daffertshofer A. Phase lag index: assessment of functional connectivity from multi channel EEG and MEG with diminished bias from common sources. Hum Brain Mapp. 2007 Nov;28(11):1178-93.
2. Aydore S, Pantazis D, Leahy RM. A note on the phase locking value and its properties. NeuroImage. 2013 July;74:231–44.
"""
function _pli(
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

    # instantaneous phases
    s1ph = phases(s1)
    s2ph = phases(s2)

    # signal difference
    sd = s1 - s2

    # phase differences, wrapped to (-π, π]
    phd = angle.(cis.(s1ph .- s2ph))
    # PLI: asymmetry of the phase difference distribution around 0 (sign of sin(Δφ))
    pv = abs(mean(x -> sign(sin(x)), phd))

    return (; pv, sd, phd, s1ph, s2ph)
end

# PLI of two signals given by their phases (in (-π, π]): sign(sin(ph1 - ph2)) without
# trigonometric functions
function _pli_phases(ph1::AbstractVector{Float64}, ph2::AbstractVector{Float64})::Float64
    p = Float64(π)
    n_pos, n_neg, n_nan = 0, 0, 0
    @inbounds @simd for i in eachindex(ph1, ph2)
        d = ph1[i] - ph2[i]
        n_pos += ((0 < d) & (d <= p)) | (d < -p)
        n_neg += ((-p <= d) & (d < 0)) | (d > p)
        n_nan += d != d
    end
    return n_nan > 0 ? NaN : abs((n_pos - n_neg) / length(ph1))
end

"""
    pli(obj1, obj2; <keyword arguments>)

Calculate Phase Lag Index (PLI) for two NEURO objects.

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

- `pv::Matrix{Float64}`: PLI value
- `sd::Array{Float64, 3}`: signal difference (s1 - s2)
- `phd::Array{Float64, 3}`: phase difference (s1 - s2), wrapped to (-π, π]
- `s1ph::Array{Float64, 3}`: signal 1 phase
- `s2ph::Array{Float64, 3}`: signal 2 phase

# See also

`plot(connectivity)`, `wpli()`, `dpli()`, `iplv()`, `plot_pli()`

# Examples

```julia
e = epoch(eeg; ep_len = 10)
p = pli(e, e; ch1 = "F3", ch2 = "F4")
```
"""
function pli(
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

    # validate
    _check_epochs(obj1, ep1)
    _check_epochs(obj2, ep2)
    _check_epochs(ep1, ep2)
    epoch_len(obj1) == epoch_len(obj2) ||
        throw(ArgumentError("OBJ1 and OBJ2 must have the same epoch lengths."))
    ep1 = _n2v(ep1)
    ep2 = _n2v(ep2)

    # number of channels
    ch_n = length(ch1)
    # number of epochs
    ep_n = length(ep1)

    # pre-allocate output
    pv = zeros(ch_n, ep_n)
    sd = zeros(ch_n, epoch_len(obj1), ep_n)
    phd = zeros(ch_n, epoch_len(obj1), ep_n)
    s1ph = zeros(ch_n, epoch_len(obj1), ep_n)
    s2ph = zeros(ch_n, epoch_len(obj1), ep_n)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        pli_data = _pli(
            @view(obj1.data[ch1[ch_idx], :, ep1[ep_idx]]),
            @view(obj2.data[ch2[ch_idx], :, ep2[ep_idx]]),
        )
        pv[ch_idx, ep_idx] = pli_data.pv
        sd[ch_idx, :, ep_idx] = pli_data.sd
        phd[ch_idx, :, ep_idx] = pli_data.phd
        s1ph[ch_idx, :, ep_idx] = pli_data.s1ph
        s2ph[ch_idx, :, ep_idx] = pli_data.s2ph
    end

    return _result(
        NA.CONNECTIVITY, :pli, obj1, ch1, obj2, ch2, (; pv, sd, phd, s1ph, s2ph);
        ep = ep1,
    )
end

"""
    pli(obj; <keyword arguments>)

Calculate Phase Lag Index (PLI) for a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)

# Returns

`NeuroAnalyzer.CONNECTIVITY`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `pv::Array{Float64, 3}`: PLI value, shape `(channels, channels, epochs)`; symmetric with zeros on the diagonal

# See also

`plot(connectivity)`, `wpli()`, `dpli()`, `iplv()`, `plot_pli()`

# Examples

```julia
e = epoch(eeg; ep_len = 10)
p = pli(e; ch = "eeg")
# epoch 1
plot(p; ep = 1)
plot_connectivity_circle(p.pv[:, :, 1]; clabels = get_channel(e; type = "eeg"))
```
"""
function pli(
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
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx1, ep_idx = idx[1], idx[2]
        for ch_idx2 = 1:ch_idx1
            pv[ch_idx1, ch_idx2, ep_idx] =
                _pli_phases(@view(ph[:, ch_idx1, ep_idx]), @view(ph[:, ch_idx2, ep_idx]))
        end
    end

    # mirror the lower triangle to the upper triangle to produce the full symmetric matrix
    return _result(NA.CONNECTIVITY, :pli, obj, ch, (; pv = _copy_lt2ut(pv)))
end
