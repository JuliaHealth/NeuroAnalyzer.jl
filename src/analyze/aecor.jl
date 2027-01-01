export aecor
export escor

"""
    _aecor(s1, s2; <keyword arguments>)

Calculate Amplitude Envelope Correlation (AEC) for 1-D signal vectors.

# Arguments

- `s1::AbstractVector`: signal vector
- `s2::AbstractVector`: signal vector
- `orthogonalize::Bool=false`: if `true`, calculate the orthogonalized AEC (Hipp et al. 2012): the mean of the correlation of the envelope of `s1` with the envelope of `s2` orthogonalized to `s1` and vice versa

# Returns

- `Float64`: AEC value

# References

1. Bruns, A., Eckhorn, R., Jokeit, H., & Ebner, A. (2000). Amplitude envelope correlation detects coupling among incoherent brain signals. Neuroreport, 11(7), 1509-1514.
2. Hipp, J. F., Hawellek, D. J., Corbetta, M., Siegel, M., & Engel, A. K. (2012). Large-scale cortical correlation structure of spontaneous oscillatory activity. Nature Neuroscience, 15(6), 884-890.
"""
function _aecor(
    s1::AbstractVector,
    s2::AbstractVector;
    orthogonalize::Bool = false,
)::Float64
    # validate
    length(s1) == length(s2) ||
        throw(ArgumentError("Both signals must have the same length."))

    # instantaneous amplitude envelopes via Hilbert transform
    c1 = _hilbert(s1)
    c2 = _hilbert(s2)
    return _aecor_env(c1, c2, abs.(c1), abs.(c2); orthogonalize = orthogonalize)
end

# AEC of two signals from their analytic signals `c1`, `c2` and envelopes `e1`, `e2`
function _aecor_env(
    c1::AbstractVector{<:Complex},
    c2::AbstractVector{<:Complex},
    e1::AbstractVector,
    e2::AbstractVector;
    orthogonalize::Bool,
)::Float64
    # AEC is the Pearson correlation of the two amplitude envelopes
    orthogonalize || return cor(e1, e2)

    # orthogonalized AEC: correlation of the envelope of each signal with the envelope of
    # the other signal orthogonalized to it, averaged over both directions
    return (
        _cor0(e1, _orth_env(c2, c1)) + _cor0(e2, _orth_env(c1, c2))
    ) / 2
end

# envelope of the analytic signal y orthogonalized to the analytic signal x (Hipp et al.
# 2012): |Im(y · conj(x) / |x|)|, the component of y perpendicular to x at each time point
# (the zero-lag component, e.g. a common source, is removed)
_orth_env(y::AbstractVector{<:Complex}, x::AbstractVector{<:Complex})::Vector{Float64} = [
    abs(x[i]) > 0 ? abs(imag(y[i] * conj(x[i]))) / abs(x[i]) : 0.0 for i in eachindex(x)
]

# Pearson correlation; 0 if a vector is constant (e.g. a signal orthogonalized to itself)
_cor0(x::AbstractVector, y::AbstractVector)::Float64 =
    (std(x) > 0 && std(y) > 0) ? cor(x, y) : 0.0

"""
    aecor(obj1, obj2; <keyword arguments>)

Calculate Amplitude Envelope Correlation (AEC) for two NEURO objects.

# Arguments

- `obj1::NeuroAnalyzer.NEURO`: input NEURO object
- `obj2::NeuroAnalyzer.NEURO`: input NEURO object
- `ch1::Union{String, Vector{String}, Regex}`: channel name(s) in `obj1`
- `ch2::Union{String, Vector{String}, Regex}`: channel name(s) in `obj2`
- `ep1::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj1`; `:all`: all epochs
- `ep2::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj2`; `:all`: all epochs
- `orthogonalize::Bool=false`: if `true`, calculate the orthogonalized AEC (correction for volume conduction and source leakage, Hipp et al. 2012); see Notes
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)

# Returns

`NeuroAnalyzer.CONNECTIVITY`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `aec::Matrix{Float64}`: AEC value, shape `(pairs, epochs)`

# Notes

The signals must be narrow-band (filtered in the band of interest).

With `orthogonalize = true`, the analytic signal of one channel `Y` is orthogonalized to the analytic signal of the other channel `X` at each time point: `Y⊥X = Im(Y · conj(X) / |X|)`, the component of `Y` perpendicular to `X`. The zero-lag component, which is shared by both channels when they record the same source (volume conduction, source leakage), is removed, so the correlation of the envelopes `|X|` and `|Y⊥X|` reflects coupling with a non-zero phase lag only. The value is the mean of the correlations of both directions (`|X|` with `|Y⊥X|` and `|Y|` with `|X⊥Y|`), so it is symmetric. Genuine coupling at zero lag is also removed; the orthogonalized AEC is usually lower than the AEC.

# See also

`plot(connectivity)`, `escor()`, `env_cor()`, `pli()`, `plv()`

# Examples

```julia
alpha = NeuroAnalyzer.filter(eeg; ch = "eeg", fprototype = :fir, ftype = :bp,
    cutoff = (8, 13), bw = 2)
r = aecor(alpha, alpha; ch1 = ["F3", "C3"], ch2 = ["F4", "C4"])
```

# References

1. Bruns, A., Eckhorn, R., Jokeit, H., & Ebner, A. (2000). Amplitude envelope correlation detects coupling among incoherent brain signals. Neuroreport, 11(7), 1509-1514.
2. Hipp, J. F., Hawellek, D. J., Corbetta, M., Siegel, M., & Engel, A. K. (2012). Large-scale cortical correlation structure of spontaneous oscillatory activity. Nature Neuroscience, 15(6), 884-890.
"""
function aecor(
    obj1::NA.NEURO,
    obj2::NA.NEURO;
    ch1::Union{String, Vector{String}, Regex},
    ch2::Union{String, Vector{String}, Regex},
    ep1::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    ep2::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    orthogonalize::Bool = false,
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
    aec = zeros(ch_n, ep_n)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        aec[ch_idx, ep_idx] = _aecor(
            @view(obj1.data[ch1[ch_idx], :, ep1[ep_idx]]),
            @view(obj2.data[ch2[ch_idx], :, ep2[ep_idx]]);
            orthogonalize = orthogonalize,
        )
    end

    return _result(
        NA.CONNECTIVITY, :aecor, obj1, ch1, obj2, ch2, (; aec); ep = ep1, orthogonalize,
    )
end

"""
    aecor(obj; <keyword arguments>)

Calculate Amplitude Envelope Correlation (AEC) for a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `orthogonalize::Bool=false`: if `true`, calculate the orthogonalized AEC (correction for volume conduction and source leakage, Hipp et al. 2012); see Notes
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)

# Returns

`NeuroAnalyzer.CONNECTIVITY`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `aec::Array{Float64, 3}`: AEC value, shape `(channels, channels, epochs)`; with `orthogonalize = true` the diagonal is 0 (a channel orthogonalized to itself is 0)

# Notes

See `aecor(obj1, obj2)`.

# See also

`plot(connectivity)`, `escor()`, `env_cor()`, `pli()`, `plv()`

# Examples

```julia
alpha = NeuroAnalyzer.filter(eeg; ch = "eeg", fprototype = :fir, ftype = :bp,
    cutoff = (8, 13), bw = 2)
r = aecor(alpha; ch = "eeg")
plot(r)
```
"""
function aecor(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    orthogonalize::Bool = false,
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
    aec = zeros(ch_n, ch_n, ep_n)

    # analytic signals and envelopes are calculated once for all pairs of channels
    c = _hilbert_channels(obj.data, ch)
    e = abs.(c)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx1, ep_idx = idx[1], idx[2]
        for ch_idx2 = 1:ch_idx1
            aec[ch_idx1, ch_idx2, ep_idx] = _aecor_env(
                @view(c[:, ch_idx1, ep_idx]),
                @view(c[:, ch_idx2, ep_idx]),
                @view(e[:, ch_idx1, ep_idx]),
                @view(e[:, ch_idx2, ep_idx]);
                orthogonalize = orthogonalize,
            )
        end
    end

    # mirror the lower triangle to the upper triangle to produce the full symmetric matrix
    return _result(
        NA.CONNECTIVITY, :aecor, obj, ch, (; aec = _copy_lt2ut(aec)); orthogonalize,
    )
end

"""
    _escor(s1, s2)

Calculate Envelope-to-Signal Correlation (ESC).

# Arguments

- `s1::AbstractVector`: signal vector
- `s2::AbstractVector`: signal vector

# Returns

- `Float64`: ESC value

# References

1. Bruns, A., & Eckhorn, R. (2004). Task-related coupling from high-to low-frequency signals among visual cortical areas in human subdural recordings. International Journal of Psychophysiology, 51(2), 97-116.
"""
function _escor(s1::AbstractVector, s2::AbstractVector)::Float64
    # validate
    length(s1) == length(s2) ||
        throw(ArgumentError("Both signals must have the same length."))

    # instantaneous amplitude envelope via Hilbert transform
    # only s2's envelope is needed; s1 enters the correlation as the raw signal
    e2 = abs.(_hilbert(s2))

    # ESC: correlation of the raw s1 signal against s2's amplitude envelope
    return cor(s1, e2)
end

"""
    escor(obj1, obj2; <keyword arguments>)

Calculate Envelope-to-Signal Correlation (ESC) for two NEURO objects.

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

- `esc::Matrix{Float64}`: ESC value, shape `(pairs, epochs)`

# See also

`plot(connectivity)`, `aecor()`, `env_cor()`
"""
function escor(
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
    esc = zeros(ch_n, ep_n)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        esc[ch_idx, ep_idx] = _escor(
            @view(obj1.data[ch1[ch_idx], :, ep1[ep_idx]]),
            @view(obj2.data[ch2[ch_idx], :, ep2[ep_idx]]),
        )
    end

    return _result(NA.CONNECTIVITY, :escor, obj1, ch1, obj2, ch2, (; esc); ep = ep1)
end

"""
    escor(obj; <keyword arguments>)

Calculate Envelope-to-Signal Correlation (ESC) for a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)

# Returns

`NeuroAnalyzer.CONNECTIVITY`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `esc::Array{Float64, 3}`: ESC value, shape `(channels, channels, epochs)`; `[i, j]`: signal of channel i vs envelope of channel j (not symmetric)

# See also

`plot(connectivity)`, `aecor()`, `env_cor()`
"""
function escor(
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
    esc = zeros(ch_n, ch_n, ep_n)
    # envelopes are calculated once for all pairs of channels
    e = abs.(_hilbert_channels(obj.data, ch))
    # calculate over channels and epochs; ESC is not symmetric (signal of channel 1 vs
    # envelope of channel 2), the full matrix is calculated
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx1, ep_idx = idx[1], idx[2]
        for ch_idx2 = 1:ch_n
            esc[ch_idx1, ch_idx2, ep_idx] =
                cor(@view(obj.data[ch[ch_idx1], :, ep_idx]), @view(e[:, ch_idx2, ep_idx]))
        end
    end
    return _result(NA.CONNECTIVITY, :escor, obj, ch, (; esc))
end
