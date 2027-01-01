export eros

"""
    eros(obj; <keyword arguments>)

Calculate ERO (Event-Related Oscillations) spectrogram.

Wraps NeuroAnalyzer.spectrogram() to compute an ERO time-frequency summary for a single channel:

Averaged objects (two-slice output, along dim 3):

- s[:, :, 1] – spectrogram of the trial average, e.g. ERP/ERF (epoch 1)
- s[:, :, 2] – mean spectrogram of the single trials (epochs 2:end)

All other objects (one-slice output):

- s[:, :, 1] – mean spectrogram across all epochs

The two-slice layout mirrors erop() and allows comparison between phase-locked (evoked) and total (evoked + induced) time-frequency power.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::String`: channel name; must resolve to exactly one channel
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)
- `method::Symbol=:stft`: spectrogram estimation method:
    - `:stft`: short-time Fourier transform
    - `:mt`: multi-tapered periodogram
    - `:mw`: Morlet wavelet convolution
    - `:gh`: Gaussian and Hilbert transform
    - `:cwt`: continuous wavelet transformation
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `fsmo::Union{Nothing, Real, Tuple{Real, Real}}=nothing`: frequency-dependent spectral smoothing (used by `:mt`): taper half-bandwidth W in Hz, a value for all frequencies or a tuple linearly spaced from `fsmo[1]` at 0 Hz to `fsmo[2]` at the Nyquist frequency (e.g. `(0, 0.4 * sr(obj) / 2)` for W = 0.4 × f); each frequency uses `K = 2 × W × wlen / sr(obj) - 1` tapers (at least 1); if `nothing`, `nt` tapers are used for all frequencies, see `spectrogram()`
- `wlen::Int64=sr(obj)`: window length, default is 1 second
- `woverlap::Int64=min(round(Int64, wlen * 0.9), wlen - 1)`: window overlap in samples
- `w::Bool=true`: if `true`, apply Hanning window
- `pad::Int64=0`: number of zeros to append
- `db::Bool=true`: normalize powers to dB
- `gw::Real=5`: Gaussian width in Hz (used by `:gh`)
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=32`: number of Morlet wavelet cycles; for a tuple the number of cycles is logarithmically (geometrically) spaced from `ncyc[1]` to `ncyc[2]` across frequencies
- `wt<:CWT=wavelet(Morlet(2π), β=2)`: continuous wavelet, see ContinuousWavelets.jl documentation for the list of available wavelets

# Returns

`NeuroAnalyzer.SPECTROGRAM`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `s::Array{Float64, 3}`: spectrogram(s)
- `f::Vector{Float64}`: frequencies
- `t::Vector{Float64}`: time

# See also

`plot(spectrogram)`, `erop()`, `plot_eros()`, `spectrogram()`
"""
function eros(
    obj::NA.NEURO;
    ch::String,
    pad::Int64 = 0,
    method::Symbol = :stft,
    nt::Int64 = 7,
    fsmo::Union{Nothing, Real, Tuple{Real, Real}} = nothing,
    wlen::Int64 = sr(obj),
    woverlap::Int64 = min(round(Int64, wlen * 0.90), wlen - 1),
    w::Bool = true,
    db::Bool = true,
    gw::Real = 5,
    ncyc::Union{Int64, Tuple{Int64, Int64}} = 32,
    wt::T = wavelet(Morlet(2π); β = 2),
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::NA.SPECTROGRAM where {T <: CWT}

    # validate
    isempty(ch) && throw(ArgumentError("No channels selected."))
    # exactly one channel, not a bad channel if excluded
    _get_single_ch(obj, ch, exclude_bad_channels)
    _is_avg(obj) &&
        nepochs(obj) < 2 &&
        throw(ArgumentError("Averaged OBJ must contain single trials (epochs 2:end)."))

    # compute per-epoch power spectra for the selected channel
    spec_data = NA.spectrogram(
        obj;
        ch = ch, exclude_bad_channels = exclude_bad_channels,
        method = method,
        nt = nt,
        fsmo = fsmo,
        pad = pad,
        db = db,
        wlen = wlen,
        woverlap = woverlap,
        w = w,
        ncyc = ncyc,
        gw = gw,
        wt = wt,
    )
    f = spec_data.f
    t = spec_data.t
    # (frequencies, time, channel, epochs)
    s = spec_data.p

    if _is_avg(obj)
        s = cat(s[:, :, :, 1], mean(s[:, :, 1, 2:end]; dims = 3); dims = 3)
    else
        s = dropdims(mean(s; dims = 4); dims = 4)
    end

    chi = _get_ch(obj, ch, exclude_bad_channels)
    return _result(NA.SPECTROGRAM, :eros, obj, chi, (; s, f, t); method, db)
end
