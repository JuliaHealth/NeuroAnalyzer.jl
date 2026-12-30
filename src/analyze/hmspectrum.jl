export hmspectrum

"""
    hmspectrum(obj; <keyword arguments>)

Calculate Hilbert marginal spectrum for a NEURO object.

The Hilbert marginal spectrum is computed from the Hilbert-Huang Transform (HHT) spectrogram by integrating (summing) the instantaneous power over time for each frequency, independently per epoch. The result is a frequency × epochs power matrix analogous to a classical power spectrum.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::String`: channel name; must resolve to exactly one channel
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

Named tuple:

- `p::Matrix{Float64}`: Hilbert marginal spectra, shape (frequency, epochs)
- `f::Vector{Float64}`: frequencies

# See also

`emd()`, `hhtspectrogram()`, `frqinst()`

# References

1. Huang et al. (1998), "The empirical mode decomposition and the Hilbert spectrum for nonlinear and non-stationary time series analysis."
"""
function hmspectrum(
    obj::NA.NEURO;
    ch::String,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::@NamedTuple{
    p::Matrix{Float64},
    f::Vector{Float64},
}
    # validate
    isempty(ch) && throw(ArgumentError("No channels selected."))
    # exactly one channel, not a bad channel if excluded
    _get_single_ch(obj, ch, exclude_bad_channels)

    # compute HHT time-frequency spectrogram (power, no dB scaling)
    spec = NA.spectrogram(
        obj;
        ch = ch,
        exclude_bad_channels = exclude_bad_channels,
        method = :hht,
        db = false,
    )

    p = dropdims(spec.p; dims = 3)
    p = dropdims(sum(p; dims = 2); dims = 2)
    f = spec.f

    return (; p, f)
end
