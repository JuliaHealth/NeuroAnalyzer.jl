export snr
export snr2

"""
    _snr(s1, s2)

Calculate SNR between two 1-D signal vectors.

# Arguments

- `s1::AbstractVector`: signal vector
- `s2::AbstractVector`: signal vector

# Returns

- `Float64`: SNR
"""
function _snr(s1::AbstractVector, s2::AbstractVector)::Float64
    return -20 * log10(norm(abs.(s2 - s1)) / norm(s2))
end

"""
    _snr(s)

Calculate mean-based SNR for a 1-D signal vector.

# Arguments

- `s::AbstractVector`: signal vector

# Returns

- `Float64`: SNR

# References

1. D. J. Schroeder (1999). Astronomical optics (2nd ed.). Academic Press. ISBN 978-0-12-629810-9, p.278
"""
function _snr(s::AbstractVector)::Float64
    return mean(s) / std(s)
end

"""
    snr2(s)

Calculate RMS-based SNR for a 1-D signal vector.

# Arguments

- `s::AbstractVector`: signal vector

# Returns

- `Float64`: SNR value

# See also

`snr()`
"""
function snr2(s::AbstractVector)::Float64
    a = _amp(s)
    return (maximum(s) - minimum(s)) / a.rms_amp
end

"""
    _snr(s; <keyword arguments>)

Calculate SNR for a 3-D signal array.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `t::Vector{Float64}`: epoch time
- `type::Symbol=:rms`: SNR type:
    - `:mean`: mean-based
    - `:rms`: RMS-based

# Returns

Named tuple:

- `sn::Matrix{Float64}`: SNR for each channel over frequencies 1:Nyquist
- `f::Vector{Float64}`: frequencies
"""
function _snr(
    s::AbstractArray;
    t::Vector{Float64},
    type::Symbol = :rms,
)::@NamedTuple{
    sn::Matrix{Float64},
    f::Vector{Float64},
}
    # validate
    _check_var(type, [:mean, :rms], "type")

    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    # validate
    ep_n >= 2 || throw(ArgumentError("OBJ must contain ≥ 2 epochs."))

    f, _ = _freqs(t)
    sp = @views NA.ftransform(s[1, :, 1])
    amp = zeros(ch_n, length(sp.a), ep_n)
    sn = zeros(ch_n, length(f))

    # create spectrum for each channel
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        amp[ch_idx, :, ep_idx] = NA.ftransform(@view(s[ch_idx, :, ep_idx])).a
    end

    # calculate SNR for each channel spectrum
    @inbounds Threads.@threads for idx in CartesianIndices((length(f), ch_n))
        f_idx, ch_idx = idx[1], idx[2]
        if type === :mean
            sn[ch_idx, f_idx] = _snr(@view(amp[ch_idx, f_idx, :]))
        else
            sn[ch_idx, f_idx] = snr2(@view(amp[ch_idx, f_idx, :]))
        end
    end

    return (; sn, f)
end

"""
    snr(obj; <keyword arguments>)

Calculate SNR for a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)
- `type::Symbol=:rms`: SNR type:
    - `:mean`: mean-based
    - `:rms`: RMS-based

# Returns

`NeuroAnalyzer.SPECTRUM`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `sn::Matrix{Float64}`: SNR for each channel over frequencies 1:Nyquist
- `f::Vector{Float64}`: frequencies

# See also

`plot(spectrum)`, `snr2()`
"""
function snr(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    type::Symbol = :rms,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::NA.SPECTRUM
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    r = _snr(@view(obj.data[ch, :, :]); t = obj.epoch_time, type = type)
    return _result(NA.SPECTRUM, :snr, obj, ch, r; type)
end
