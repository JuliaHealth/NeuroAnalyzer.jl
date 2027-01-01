# ------------------------------------------------------------------------------
# plots of the results of the analysis functions (`NeuroAnalyzer.RESULT`): plot(psd(eeg; ch = "eeg")),
# etc.: select the channels and epochs, set the default labels and pass the values to the plot of
# the measure

# unit of the powers (squared magnitudes of the wavelet transform are not densities: no unit)
_power_unit(r::NA.RESULT, i::Int64; db::Bool)::String =
    get(r.header, :method, :x) === :cwt ? (db ? "dB" : "") :
    (db ? "dB " : "") * "$(r.units[i])²/Hz"

# title of a spectrum: measure and method
const _PSD_METHODS = Dict(
    :welch => "Welch's periodogram",
    :fft => "fast Fourier transform",
    :stft => "short-time Fourier transform",
    :mt => "multi-taper",
    :mw => "Morlet wavelet convolution",
    :gh => "Gaussian and Hilbert transform",
)
const _SPEC_METHODS = Dict(
    :stft => "short-time Fourier",
    :mt => "multi-tapered",
    :mw => "Morlet wavelet",
    :gh => "Gaussian-Hilbert",
    :cwt => "continuous wavelet transform",
    :hht => "Hilbert-Huang",
)

# names of the channels in the readout: bad channels are marked
_bad_names(r::NA.RESULT, idx::Vector{Int64})::Vector{String} =
    [r.bad[i] ? r.labels[i] * " (bad)" : r.labels[i] for i in idx]

# a single channel of a plot of one channel
function _result_ch1(r::NA.RESULT, ch, s::String)::Int64
    idx = _result_ch(r, ch)
    length(idx) == 1 || throw(
        ArgumentError("$s shows one channel: select it with ch ($(join(r.labels, ", ")))."),
    )
    return idx[1]
end

"""
    plot(spectrum; <keyword arguments>)

Plot the result of a function that returns values of the channels at each frequency: `psd()`, `psd_rel()`, `phs()`, `snr()`, `erop()` and `hmspectrum()`.

# Arguments

- `r::NeuroAnalyzer.SPECTRUM`: result, e.g. of `psd(eeg; ch = "eeg")`
- `ch::Union{Nothing, String, Vector{String}, Regex}=nothing`: channels to plot (labels or a channel type); `nothing`: all channels of the result
- `ep::Union{Nothing, Int64, AbstractVector{<:Integer}}=nothing`: epoch, or epochs to average (powers are averaged before the conversion to dB); `nothing`: all epochs, for averaged objects (e.g. ERP) the average
- `type::Symbol=:normal`: plot type:
    - `:normal`: one channel or butterfly plot of several channels; `erop()` of averaged objects: the evoked and the total power
    - `:map`: channels × frequencies, the values in colors
    - `:w3d`: 3D waterfall plot
    - `:s3d`: 3D surface plot
    - `:topo`: small plots of the channels at their locations
- `db::Bool`: if `true`, powers in dB, otherwise not transformed (not for `psd_rel()`: as calculated); default: `true`, except for `hmspectrum()`, whose powers are often 0
- `flim::Union{Nothing, Tuple{Real, Real}}=nothing`: frequency limits; `nothing`: all frequencies
- `frq::Symbol=:lin`: frequency scaling: `:lin` or `:log`
- `avg::Bool=false`: if `true`, draw also the average of the channels
- `ci95::Bool=false`: if `true`, draw the mean of the channels and its 95% confidence interval
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, bad channels are not used for the average and the 95% CI (default: the `exclude_bad_channels` preference, see `set_prefs()`); bad channels of the result are always shown and marked
- `leg::Bool=true`: if `true`, draw a legend with channel labels (outside the plot, on the right; not drawn if it does not fit: too many channels)
- `ch_locs::Bool=false`: if `true`, draw the locations of the plotted channels in the colors of their traces next to the plot (`type = :normal`)
- `ch_locs_pos::Symbol=:outside`: position of the locations: `:outside` (to the right of the plot) or `:rt`, `:lt`, `:rb`, `:lb` (corner inside the plot)
- `xlabel::String="default"`, `ylabel::String="default"`, `zlabel::String="default"`, `title::String="default"`: labels and title
- `cb::Bool=true`: if `true`, draw a color bar (`type = :map`)
- `cmap::Symbol=:darktest`: color map (`type = :s3d` and `:map`)
- `mono::Bool=false`: if `true`, use a monochrome palette
- `cart::Bool=false`: if `true`, use Cartesian coordinates of the channels, otherwise polar coordinates (`type = :topo`)
- `head::Bool=true`: if `true`, draw head outline (`type = :topo`)
- `gui::Bool=true`: if `true`, the plot is interactive: channel, frequency and value under the mouse cursor (not in the 3D plots); with `type = :topo` a left click on a small plot opens it enlarged

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` for `type = :topo` with `gui = true` (the figure is shown in the interactive window)

# See also

`psd()`, `psd_rel()`, `phs()`, `snr()`, `erop()`, `plot(spectrogram)`, `plot_psd()`

# Examples

```julia
p = psd(eeg; ch = "eeg")
plot(p; flim = (1, 40), avg = true, gui = false)
# at the locations of the channels
plot(p; type = :topo, flim = (1, 40), gui = false)
# 20 s of the signal
plot(psd(crop(eeg; seg = (10, 30)); ch = "Cz", method = :mt))
```
"""
function plot(r::NA.SPECTRUM; kwargs...)::Union{Nothing, GLMakie.Figure}
    return _plot_spectrum(r; kwargs...)
end

function _plot_spectrum(
    r::NA.SPECTRUM;
    ch::Union{Nothing, String, Vector{String}, Regex} = nothing,
    ep::Union{Nothing, Int64, AbstractVector{<:Integer}} = nothing,
    type::Symbol = :normal,
    db::Bool = r.measure !== :hmspectrum,
    flim::Union{Nothing, Tuple{Real, Real}} = nothing,
    frq::Symbol = :lin,
    avg::Bool = false,
    ci95::Bool = false,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    leg::Bool = true,
    ch_locs::Bool = false,
    ch_locs_pos::Symbol = :outside,
    xlabel::String = "default",
    ylabel::String = "default",
    zlabel::String = "default",
    title::String = "default",
    cb::Bool = true,
    cmap::Symbol = :darktest,
    mono::Bool = false,
    cart::Bool = false,
    head::Bool = true,
    gui::Bool = true,
)::Union{Nothing, GLMakie.Figure}
    # validate
    _check_var(type, [:normal, :map, :w3d, :s3d, :topo], "type")
    _check_var(frq, [:lin, :log], "frq")
    _check_var(ch_locs_pos, [:outside, :rt, :lt, :rb, :lb], "ch_locs_pos")
    avg && ci95 && throw(ArgumentError("avg and ci95 cannot both be true."))

    f = r.f
    flim = something(flim, (f[1], f[end]))
    _check_tuple(flim, (f[1], f[end]), "flim")
    idx = _result_ch(r, ch)
    if r.measure === :erop
        type === :normal ||
            throw(ArgumentError("type = :$type is not available for erop()."))
        return _plot_erop(r; db, flim, frq, xlabel, ylabel, title, mono, gui)
    end

    # values (channels × frequencies), their name, units and title
    u = r.units[idx[1]]
    if r.measure === :phs
        v, suffix = _result_ep(r, r.ph, ep; f = _mean_phase)
        name, un, tt = "Phase", "rad", "Phase spectrum"
    elseif r.measure === :snr
        # (calculated over all epochs)
        isnothing(ep) || throw(ArgumentError("snr() has no epochs."))
        v, suffix = r.sn, ""
        name, un, tt = "SNR", "", "Signal-to-noise ratio"
    elseif r.measure === :psd_rel
        v, suffix = _result_power(r, r.p, ep; db = r.header[:db])
        ref = get(r.header, :flim, nothing)
        name, un = "Power ratio", r.header[:db] ? "dB" : ""
        tt =
            "Relative PSD ($(_PSD_METHODS[r.header[:method]])), relative to " *
            (isnothing(ref) ? "total power" : "$(ref[1])–$(ref[2]) Hz")
    elseif r.measure === :hmspectrum
        v, suffix = _result_power(r, reshape(r.p, 1, size(r.p)...), ep; db = db)
        name, un, tt = "Power", db ? "dB" : "", "Hilbert marginal spectrum"
    else
        v, suffix = _result_power(r, r.p, ep; db = db)
        name, un = "Power", _power_unit(r, idx[1]; db = db)
        tt = "Absolute PSD ($(_PSD_METHODS[r.header[:method]]))"
    end
    v = Matrix{Float64}(v[idx, :])
    clabels = r.labels[idx]
    dflt = _plot_obj_dflt
    title = dflt(title, tt * suffix)
    xlabel = dflt(xlabel, "Frequency [Hz]")
    vlabel = isempty(un) ? name : "$name [$un]"
    phase = r.measure === :phs
    lims = (; flim, frq)

    if type in (:w3d, :s3d)
        length(idx) > 1 ||
            throw(ArgumentError("type = :$type requires at least 2 channels."))
        return (phase ? plot_phs_3d : plot_psd_3d)(
            f, v;
            clabels, xlabel, title, cmap, mono, lims...,
            ylabel = dflt(ylabel, ""), zlabel = dflt(zlabel, vlabel),
            variant = type === :w3d ? :w : :s,
        )
    elseif type === :topo
        return (phase ? plot_phs_topo : plot_psd_topo)(
            _result_locs(r, idx), f, v;
            xlabel, ylabel = dflt(ylabel, vlabel), title, cart, head, gui, lims...,
        )
    elseif type === :map
        fig = plot_spectrogram(
            f, v;
            clabels, db, xlabel, ylabel = dflt(ylabel, ""), title, cmap, mono, cb,
            cb_title = vlabel, lims...,
        )
        # (rows of the map: from the last channel)
        gui && _hover_readout!(fig, reverse(_bad_names(r, idx)), un; xunits = "Hz")
        return fig
    end

    ylabel = dflt(ylabel, vlabel)
    hover = _bad_names(r, idx)
    if length(idx) == 1
        fig = (phase ? plot_phs : plot_psd)(f, v[1, :]; xlabel, ylabel, title, lims...)
    else
        # (phases have no marks of bad channels)
        bad = phase ? (;) : (; bad = r.bad[idx], exclude_bad = exclude_bad_channels)
        fig = (phase ? plot_phs : plot_psd)(
            f, v; clabels, xlabel, ylabel, title, avg, ci95, leg, mono, lims..., bad...,
        )
        hover = _hover_names(hover; avg = avg, ci95 = ci95)
    end
    ch_locs && _ch_locs_inset!(
        fig, r.locs, clabels,
        _trace_colors(length(idx); mono = mono, black = length(idx) == 1 || ci95);
        pos = ch_locs_pos,
    )
    gui && _hover_readout!(fig, hover, un; xunits = "Hz")
    return fig
end

# evoked and total power of erop()
function _plot_erop(
    r::NA.SPECTRUM;
    db::Bool, flim, frq::Symbol, xlabel::String, ylabel::String, title::String, mono::Bool,
    gui::Bool,
)::GLMakie.Figure
    p = r.header[:db] == db ? r.p : db ? pow2db.(r.p) : db2pow.(r.p)
    fig = plot_erop(p, r.f; db, xlabel, ylabel, title, flim, frq, units = r.units[1], mono)
    gui && for ax in _axes(fig)
        _hover_readout!(ax, r.labels; xunits = "Hz")
    end
    return fig
end

"""
    plot(spectrogram; <keyword arguments>)

Plot the result of a function that returns a time-frequency map: `spectrogram()`, `eros()`, `erds_tf()`, `itpc_spec()` and `wcoherence()`.

# Arguments

- `r::NeuroAnalyzer.SPECTROGRAM`: result, e.g. of `spectrogram(eeg; ch = "Cz")`
- `ch::Union{Nothing, String, Vector{String}, Regex}=nothing`: channels to plot (labels or a channel type); pairs of channels (`wcoherence()`) are named e.g. `"F3–F4"`; `nothing`: all channels of the result
- `ep::Union{Nothing, Int64, AbstractVector{<:Integer}}=nothing`: epoch, or epochs to average (`spectrogram()`; powers are averaged before the conversion to dB); `nothing`: all epochs, for averaged objects (e.g. ERP) the average
- `type::Symbol=:normal`: plot type:
    - `:normal`: one channel: time-frequency map; several channels (`spectrogram()`): channels × frequencies, the powers averaged over time; `eros()` of averaged objects: the evoked and the total power
    - `:topo`: small maps of the channels at their locations (`spectrogram()`, `itpc_spec()`)
- `value::Symbol`: plotted value: `itpc_spec()`: `:itpc` (default) or `:itpcz` (Rayleigh's z); `wcoherence()`: `:msc` (default, magnitude-squared coherence), `:coh` (magnitude of the coherence) or `:imcoh` (imaginary part)
- `f::Union{Nothing, Real}=nothing`: plot the time course at this frequency instead of the map (`itpc_spec()`; the nearest frequency of the result)
- `db::Bool=true`: if `true`, powers in dB (`spectrogram()`, `eros()`)
- `flim::Union{Nothing, Tuple{Real, Real}}=nothing`: frequency limits; `nothing`: all frequencies
- `frq::Symbol=:lin`: frequency scaling: `:lin` or `:log`
- `tm::Union{Nothing, Int64, Vector{Int64}}=nothing`: time markers in milliseconds (`eros()`)
- `markers::Bool=true`: if `true`, draw the markers of the signal (`spectrogram()` of one channel)
- `coi::Bool=true`: if `true`, shade the cone of influence: values affected by edge effects (`spectrogram(; method = :cwt)` and `wcoherence()`)
- `crange::Union{Nothing, Tuple{Real, Real}}=nothing`: color range in % (`erds_tf()`); `nothing`: symmetric, the largest absolute value
- `threshold::Union{Nothing, Real, Tuple{Real, Real}}=nothing`, `threshold_type::Symbol=:neq`: outline the values selected by the threshold (`spectrogram()`, `wcoherence()`), see `plot_spectrogram()`
- `smooth::Bool=false`, `ks::Int64=3`: Gaussian smoothing of the map and its kernel size (not for `itpc_spec()`)
- `xlabel::String="default"`, `ylabel::String="default"`, `title::String="default"`: labels and title
- `cb::Bool=true`: if `true`, draw a color bar
- `cmap::Symbol`: color map; default: `:darktest`, `erds_tf()`: `:bluesreds`
- `mono::Bool=false`: if `true`, use a monochrome palette
- `cart::Bool=false`, `head::Bool=true`: Cartesian coordinates of the channels, head outline (`type = :topo`)
- `gui::Bool=true`: if `true`, the plot is interactive: frequency, time and value under the mouse cursor; with `type = :topo` a left click on a small map opens it enlarged

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` for `type = :topo` with `gui = true` (the figure is shown in the interactive window)

# See also

`spectrogram()`, `eros()`, `erds_tf()`, `itpc_spec()`, `wcoherence()`, `plot(spectrum)`, `plot_spectrogram()`

# Examples

```julia
s = spectrogram(crop(eeg; seg = (0, 20)); ch = "Fz")
plot(s; flim = (1, 40), gui = false)
e = epoch(eeg; marker_value = "s70", offset = 1, ep_len = 3)
plot(erds_tf(e; ch = "C3", bl = (-1, 0), flim = (2, 40)))
plot(itpc_spec(e; ch = "eeg", flim = (2, 30)); type = :topo, gui = false)
```
"""
function plot(r::NA.SPECTROGRAM; kwargs...)::Union{Nothing, GLMakie.Figure}
    return _plot_tf(Val(r.measure), r; kwargs...)
end

function _plot_tf(
    ::Val{:spectrogram},
    r::NA.SPECTROGRAM;
    ch::Union{Nothing, String, Vector{String}, Regex} = nothing,
    ep::Union{Nothing, Int64, AbstractVector{<:Integer}} = nothing,
    type::Symbol = :normal,
    db::Bool = true,
    flim::Union{Nothing, Tuple{Real, Real}} = nothing,
    frq::Symbol = :lin,
    markers::Bool = true,
    coi::Bool = true,
    threshold::Union{Nothing, Real, Tuple{Real, Real}} = nothing,
    threshold_type::Symbol = :neq,
    smooth::Bool = false,
    ks::Int64 = 3,
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    cb::Bool = true,
    cmap::Symbol = :darktest,
    mono::Bool = false,
    cart::Bool = false,
    head::Bool = true,
    gui::Bool = true,
)::Union{Nothing, GLMakie.Figure}
    # validate
    _check_var(type, [:normal, :topo], "type")
    ks > 0 || throw(ArgumentError("ks must be ≥ 1."))
    idx = _result_ch(r, ch)
    f, t = r.f, r.t
    flim = something(flim, (f[1], f[end]))
    _check_tuple(flim, (min(0, f[1]), r.header[:sr] / 2), "flim")
    f1, f2 = vsearch(flim[1], f), vsearch(flim[2], f)
    f = f[f1:f2]
    # (the nearest frequencies may lie inside flim, e.g. of the non-uniform ones of :cwt)
    flim = (max(flim[1], f[1]), min(flim[2], f[end]))

    dflt = _plot_obj_dflt
    un = _power_unit(r, idx[1]; db = db)
    method = r.header[:method]
    args = (; db, frq, flim, cmap, mono, units = r.units[idx[1]], smooth, ks, cb,
        cb_title = isempty(un) ? "Power" : "Power [$un]")

    # several channels: powers averaged over time
    if length(idx) > 1 && type === :normal
        p, suffix = _result_power(r, r.p[f1:f2, :, idx, :], ep; db = false)
        v = permutedims(dropdims(mean(p; dims = 2); dims = 2))
        db && (v = _pow2db_finite(v))
        fig = plot_spectrogram(
            f, v;
            clabels = r.labels[idx],
            xlabel = dflt(xlabel, "Frequency [Hz]"),
            ylabel = dflt(ylabel, ""),
            title = dflt(title, "Spectrogram ($(_SPEC_METHODS[method]))$suffix"),
            threshold, threshold_type, args...,
        )
        # (rows of the map: from the last channel)
        gui && _hover_readout!(fig, reverse(_bad_names(r, idx)), un; xunits = "Hz")
        return fig
    end

    p, suffix = _result_power(r, r.p[f1:f2, :, idx, :], ep; db = db)
    labs = (;
        xlabel = dflt(xlabel, "Time [s]"),
        ylabel = dflt(ylabel, "Frequency [Hz]"),
        title = dflt(title, "Spectrogram ($(_SPEC_METHODS[method]))$suffix"),
    )
    type === :topo && return plot_spectrogram_topo(
        _result_locs(r, idx), t, f, p; cart, head, gui, labs..., args...,
    )

    sc = coi ? get(r.header, :coi, nothing) : nothing
    fig = plot_spectrogram(
        t, f, p[:, :, 1];
        threshold, threshold_type, coi = isnothing(sc) ? nothing : sc[f1:f2],
        labs..., args...,
    )
    markers && _result_markers!(fig, r, ep, flim, f, t; frq = frq)
    gui && _hover_readout!(fig, nothing, un; xunits = "s", yunits = "Hz")
    return fig
end

# markers of the signal (`r.header[:markers]`: time, epoch, label): of the plotted epoch; the
# markers of several averaged epochs are not drawn
function _result_markers!(
    fig::GLMakie.Figure,
    r::NA.SPECTROGRAM,
    ep,
    flim::Tuple{Real, Real},
    f::Vector{Float64},
    t::Vector{Float64};
    frq::Symbol,
)::Nothing
    m = r.header[:markers]
    DataFrames.nrow(m) > 0 || return nothing
    n = size(r.p, 4)
    e = something(ep, n == 1 ? 1 : 0)
    e isa AbstractVector && (e = length(e) == 1 ? e[1] : 0)
    e > 0 || return nothing
    m = m[(m.epoch .== e) .& (t[1] .<= m.time .<= t[end]), :]
    DataFrames.nrow(m) > 0 || return nothing
    # labels start just above the lowest frequency shown (0 Hz is not shown on a log axis)
    ypos = if frq === :log
        lo = flim[1] > 0 ? flim[1] : f[findfirst(>(0), f)]
        lo * (flim[2] / lo)^0.02
    else
        flim[1] + 0.02 * (flim[2] - flim[1])
    end
    ax = _main_axis(fig)
    GLMakie.vlines!(ax, m.time; linestyle = :dash, linewidth = 1, color = :black)
    # one plot of all labels: a plot for each label is very slow for many markers
    GLMakie.textlabel!(
        ax,
        [Point2(x, ypos) for x in m.time];
        text = m.label,
        text_align = (:left, :center),
        fontsize = 8,
        text_rotation = pi / 2,
    )
    return nothing
end

# markers of an object for the plots of its results: time (epoched objects: in the epoch), epoch
# and label
function _markers_table(obj::NA.NEURO)::DataFrame
    d = DataFrame(; time = Float64[], epoch = Int64[], label = String[])
    _has_markers(obj) || return d
    m = obj.markers
    ep_n = nepochs(obj)
    ep = ep_n > 1 ? _markers_epochs(obj) : ones(Int64, DataFrames.nrow(m))
    t0 = ep_n > 1 ? _epochs_tps(obj)[1, :] .- obj.epoch_time[1] : [0.0]
    for i = 1:DataFrames.nrow(m)
        1 <= ep[i] <= ep_n || continue
        push!(d, (m[i, :start] - t0[ep[i]], ep[i], "$(m[i, :type]) / $(m[i, :value])"))
    end
    return d
end

function _plot_tf(
    ::Val{:eros},
    r::NA.SPECTROGRAM;
    db::Bool = true,
    flim::Union{Nothing, Tuple{Real, Real}} = nothing,
    gui::Bool = true,
    kwargs...,
)::GLMakie.Figure
    s = r.header[:db] == db ? r.s : db ? pow2db.(r.s) : db2pow.(r.s)
    fig = plot_eros(
        s, r.f, r.t;
        db, flim = something(flim, (r.f[1], r.f[end])), units = r.units[1], kwargs...,
    )
    gui && for ax in _axes(fig)
        _hover_readout!(ax, nothing, _power_unit(r, 1; db = db); xunits = "ms", yunits = "Hz")
    end
    return fig
end

function _plot_tf(
    ::Val{:erds_tf},
    r::NA.SPECTROGRAM;
    ch::Union{Nothing, String, Vector{String}, Regex} = nothing,
    flim::Union{Nothing, Tuple{Real, Real}} = nothing,
    title::String = "default",
    gui::Bool = true,
    kwargs...,
)::GLMakie.Figure
    i = _result_ch1(r, ch, "The plot of erds_tf()")
    title = _plot_obj_dflt(
        title,
        "ERD/ERS, $(r.labels[i])" *
        (isnothing(r.mask) ? "" : ", significant regions outlined"),
    )
    fig = plot_erds(
        r.f, r.t, r.erds[:, :, i];
        mask = isnothing(r.mask) ? nothing : r.mask[:, :, i],
        bl = r.header[:bl], flim = something(flim, (r.f[1], r.f[end])), title, kwargs...,
    )
    gui && _hover_readout!(fig, nothing, "%"; xunits = "ms", yunits = "Hz")
    return fig
end

function _plot_tf(
    ::Val{:itpc_spec},
    r::NA.SPECTROGRAM;
    ch::Union{Nothing, String, Vector{String}, Regex} = nothing,
    type::Symbol = :normal,
    value::Symbol = :itpc,
    f::Union{Nothing, Real} = nothing,
    flim::Union{Nothing, Tuple{Real, Real}} = nothing,
    frq::Symbol = r.header[:frq],
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    mono::Bool = false,
    cart::Bool = false,
    head::Bool = true,
    gui::Bool = true,
)::Union{Nothing, GLMakie.Figure}
    _check_var(type, [:normal, :topo], "type")
    _check_var(value, [:itpc, :itpcz], "value")
    idx = type === :topo ? _result_ch(r, ch) : [_result_ch1(r, ch, "type = :normal")]
    lbl = value === :itpc ? "ITPC" : "ITPCz"
    s = value === :itpc ? r.itpcs : r.itpczs
    s = reshape(s, size(s, 1), size(s, 2), :)[:, :, idx]
    dflt = _plot_obj_dflt
    xlabel = dflt(xlabel, "Time [s]")
    of_ch = type === :topo ? "" : ", channel $(r.labels[idx[1]])"

    # time course at one frequency
    if !isnothing(f)
        _in(f, (r.f[1], r.f[end]), "f")
        k = vsearch(f, r.f)
        ylabel = dflt(ylabel, lbl)
        title = dflt(title, "$lbl at $(round(r.f[k]; digits = 2)) Hz$of_ch")
        type === :topo && return plot_itpc_topo(
            _result_locs(r, idx), r.t, permutedims(s[k, :, :]);
            xlabel, ylabel, title, cart, head, gui,
        )
        fig = plot_itpc_frq(r.t, s[k, :, 1]; xlabel, ylabel, title)
        gui && _hover_readout!(fig, r.labels[idx]; xunits = "s")
        return fig
    end

    args = (;
        flim = something(flim, (r.f[1], r.f[end])), frq, xlabel,
        ylabel = dflt(ylabel, "Frequency [Hz]"), cb_title = lbl, mono,
    )
    type === :topo && return plot_itpc_topo(
        _result_locs(r, idx), r.t, r.f, s;
        title = dflt(title, "$lbl spectrograms"), cart, head, gui, args...,
    )
    fig = plot_itpc_spec(
        r.t, r.f, s[:, :, 1]; title = dflt(title, "$lbl spectrogram$of_ch"), args...,
    )
    gui && _hover_readout!(fig; xunits = "s", yunits = "Hz")
    return fig
end

const _COHERENCE_NAMES = Dict(
    :msc => "Magnitude-squared coherence",
    :coh => "Coherence",
    :imcoh => "Imaginary coherence",
)

# real values of the coherence
function _coherence_value(r::NA.RESULT, value::Symbol)::Array{Float64}
    _check_var(value, [:msc, :coh, :imcoh], "value")
    return value === :msc ? r.msc : value === :coh ? abs.(r.coh) : r.imcoh
end

function _plot_tf(
    ::Val{:wcoherence},
    r::NA.SPECTROGRAM;
    ch::Union{Nothing, String, Vector{String}, Regex} = nothing,
    value::Symbol = :msc,
    flim::Union{Nothing, Tuple{Real, Real}} = nothing,
    coi::Bool = true,
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    gui::Bool = true,
    kwargs...,
)::GLMakie.Figure
    i = _result_ch1(r, ch, "The plot of wcoherence()")
    v = _coherence_value(r, value)
    dflt = _plot_obj_dflt
    name = _COHERENCE_NAMES[value]
    fig = plot_spectrogram(
        r.t, r.f, v[i, :, :];
        db = false, flim = something(flim, (r.f[1], r.f[end])),
        xlabel = dflt(xlabel, "Time [s]"), ylabel = dflt(ylabel, "Frequency [Hz]"),
        title = dflt(title, "$name (wavelet), $(r.labels[i])"),
        cb_title = name, coi = coi ? r.coi : nothing, kwargs...,
    )
    gui && _hover_readout!(fig, nothing, ""; xunits = "s", yunits = "Hz")
    return fig
end

"""
    plot(timecourse; <keyword arguments>)

Plot event-related desynchronization and synchronization (ERD/ERS) of a frequency band over time, the result of `erds()`. Significant time points (`erds(; nboot)`) are drawn as thick segments.

# Arguments

- `r::NeuroAnalyzer.TIMECOURSE`: result of `erds()`
- `ch::Union{Nothing, String, Vector{String}, Regex}=nothing`: channels to plot (labels or a channel type); `nothing`: all channels of the result
- `type::Symbol=:normal`: `:normal` (time courses of the channels) or `:topo` (topographical maps in consecutive time windows, significant channels marked; at least 3 channels)
- `avg::Bool=false`: if `true`, draw the average of the channels (`:normal`)
- `leg::Bool=true`: if `true`, draw a legend with channel labels (`:normal`)
- `windows::Union{Nothing, Vector{<:Tuple{Real, Real}}}=nothing`, `width::Union{Nothing, Real}=nothing`, `lim::Union{Nothing, Tuple{Real, Real}}=nothing`: time windows of the maps in seconds (`:topo`), see `plot_erds_topo()`
- `crange::Union{Nothing, Tuple{Real, Real}}=nothing`: color range in % (`:topo`); `nothing`: symmetric, the largest absolute value
- `xlabel::String="default"`, `ylabel::String="default"`, `title::String="default"`: labels and title
- `cmap::Symbol=:bluesreds`: color map (`:topo`)
- `mono::Bool=false`: if `true`, use a monochrome palette
- `gui::Bool=true`: if `true`, the plot is interactive: channel, time and ERD/ERS under the mouse cursor (`:normal`)

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`erds()`, `plot(spectrogram)`, `plot_erds_topo()`

# Examples

```julia
e = epoch(eeg; marker_value = "s70", offset = 1, ep_len = 3)
r = erds(e; ch = "eeg", bl = (-1, 0), flim = (8, 13))
plot(r; ch = "C3")
plot(r; type = :topo, width = 0.5, lim = (0, 2))
```
"""
function plot(r::NA.TIMECOURSE; kwargs...)::GLMakie.Figure
    return _plot_timecourse(r; kwargs...)
end

function _plot_timecourse(
    r::NA.TIMECOURSE;
    ch::Union{Nothing, String, Vector{String}, Regex} = nothing,
    type::Symbol = :normal,
    avg::Bool = false,
    leg::Bool = true,
    windows::Union{Nothing, Vector{<:Tuple{Real, Real}}} = nothing,
    width::Union{Nothing, Real} = nothing,
    lim::Union{Nothing, Tuple{Real, Real}} = nothing,
    crange::Union{Nothing, Tuple{Real, Real}} = nothing,
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    cmap::Symbol = :bluesreds,
    mono::Bool = false,
    gui::Bool = true,
)::GLMakie.Figure
    _check_var(type, [:normal, :topo], "type")
    idx = _result_ch(r, ch)
    e, clabels = r.erds[idx, :], r.labels[idx]
    mask = isnothing(r.mask) ? nothing : r.mask[idx, :]
    bl, flim = r.header[:bl], r.header[:flim]
    sig(s) = isnothing(mask) ? "" : ", significant $s"
    dflt = _plot_obj_dflt
    tt = "ERD/ERS, $(flim[1])–$(flim[2]) Hz"

    if type === :topo
        length(idx) >= 3 || throw(ArgumentError("At least 3 channels must be selected."))
        return plot_erds_topo(
            _result_locs(r, idx), r.t, e;
            mask, windows, width, lim, crange, cmap, mono,
            title = dflt(title, tt * sig("channels marked")),
        )
    end
    if length(idx) == 1
        title = dflt(title, "$tt, $(clabels[1])" * sig("points thick"))
        fig = plot_erds(
            r.t, e[1, :];
            mask = isnothing(mask) ? nothing : mask[1, :], bl, xlabel, ylabel, title,
            mono,
        )
        gui && _hover_readout!(fig, clabels, "%"; xunits = "ms")
        return fig
    end
    fig = plot_erds(
        r.t, e;
        mask, bl, clabels, avg, leg, xlabel, ylabel, mono,
        title = dflt(title, tt * sig("points thick")),
    )
    gui && _hover_readout!(fig, _hover_names(clabels; avg = avg), "%"; xunits = "ms")
    return fig
end

"""
    plot(correlation; <keyword arguments>)

Plot the auto-correlation or auto-covariance of channels (`acor()`, `acov()`, `pacor()`) or the cross-correlation or cross-covariance of pairs of channels (`xcor()`, `xcov()`) at each lag.

With `markers` the auto-correlation windows of `acor()` are marked, as calculated by `acw()`.

# Arguments

- `r::NeuroAnalyzer.CORRELATION`: result, e.g. of `acor(eeg; ch = "Fz")`
- `ch::Union{Nothing, String, Vector{String}, Regex}=nothing`: channels to plot (labels or a channel type); pairs of channels are named e.g. `"F3–F4"`; `nothing`: all channels of the result
- `ep::Union{Nothing, Int64, AbstractVector{<:Integer}}=nothing`: epoch, or epochs to average; `nothing`: all epochs, for averaged objects (e.g. ERP) the average
- `xlim::Union{Nothing, Real}=nothing`: the largest lag shown, in seconds; `nothing`: all lags
- `negative::Bool`: if `true`, show also the negative lags; default: only for pairs of channels (the values of one channel are the same at negative lags)
- `markers::Vector{Symbol}=Symbol[]`: auto-correlation windows to mark (`acor()`): `:acw50` (the lag at which the auto-correlation falls to 0.5), `:acwe` (to 1/e), `:acw0` (to 0); the mean over the epochs
- `xlabel::String="default"`, `ylabel::String="default"`, `title::String="default"`: labels and title
- `leg::Bool=true`: if `true`, draw a legend with channel labels (several channels)
- `mono::Bool=false`: if `true`, use a monochrome palette
- `gui::Bool=true`: if `true`, the plot is interactive: channel, lag and value under the mouse cursor

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`acor()`, `acov()`, `pacor()`, `xcor()`, `xcov()`, `acw()`, `plot_xac()`

# Examples

```julia
plot(acor(eeg; ch = ["Fz", "Cz"], l = 256); markers = [:acw50, :acw0])
plot(xcor(eeg, eeg; ch1 = "F3", ch2 = "F4"))
```
"""
function plot(r::NA.CORRELATION; kwargs...)::GLMakie.Figure
    return _plot_correlation(r; kwargs...)
end

const _CORRELATION_NAMES = Dict(
    :acor => "Auto-correlation",
    :acov => "Auto-covariance",
    :pacor => "Partial auto-correlation",
    :xcor => "Cross-correlation",
    :xcov => "Cross-covariance",
)

function _plot_correlation(
    r::NA.CORRELATION;
    ch::Union{Nothing, String, Vector{String}, Regex} = nothing,
    ep::Union{Nothing, Int64, AbstractVector{<:Integer}} = nothing,
    xlim::Union{Nothing, Real} = nothing,
    negative::Bool = r.measure in (:xcor, :xcov),
    markers::Vector{Symbol} = Symbol[],
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    leg::Bool = true,
    mono::Bool = false,
    gui::Bool = true,
)::GLMakie.Figure
    # validate
    isnothing(xlim) || xlim > 0 || throw(ArgumentError("xlim must be > 0."))
    for m in markers
        _check_var(m, [:acw50, :acwe, :acw0], "markers")
    end
    isempty(markers) || r.measure === :acor ||
        throw(ArgumentError("markers are available only for acor()."))
    idx = _result_ch(r, ch)
    clabels = r.labels[idx]
    k0 = negative ? 1 : findfirst(>=(0), r.lags)
    lags = r.lags[k0:end]
    v = first(r.data)[idx, k0:end, :]
    m, suffix = _result_ep(r, v, ep)
    name = _CORRELATION_NAMES[r.measure]
    dflt = _plot_obj_dflt

    # prepare plot
    GLMakie.activate!(; title = "plot(): $(lowercase(name))")
    fig = GLMakie.Figure(; size = (800, 400))
    ax = GLMakie.Axis(
        fig[1, 1];
        xlabel = dflt(xlabel, "Lag [ms]"),
        ylabel = dflt(ylabel, name),
        title = dflt(title, name * (length(idx) == 1 ? ", $(clabels[1])" : "") * suffix),
        _TIME_AXIS_KWARGS...,
        _VALUE_AXIS_KWARGS...,
        _AXIS_LOCK_KWARGS...,
    )
    _style_axis!(ax)

    # reference lines at the marked levels
    levels = Dict(:acw50 => 0.5, :acwe => exp(-1), :acw0 => 0.0)
    shapes = Dict(:acw50 => :circle, :acwe => :diamond, :acw0 => :rect)
    isempty(markers) ||
        GLMakie.hlines!(ax, [levels[k] for k in markers]; color = :gray, linestyle = :dash)
    negative && GLMakie.vlines!(ax, 0; color = :gray, linestyle = :dash, linewidth = 1)

    cols = _trace_colors(length(idx); mono = mono, black = length(idx) == 1)
    l0 = findfirst(>=(0), lags)
    ep_idx = isnothing(ep) ? (r.header[:averaged] ? (1:1) : axes(v, 3)) : vcat(ep)
    for i in eachindex(idx)
        GLMakie.lines!(
            ax, 1000 .* lags, m[i, :];
            color = cols[i], linewidth = 1.5, label = clabels[i],
        )
        for k in markers
            # window of each epoch, averaged over the epochs in which the level is reached
            a = [_acw(@view(v[i, l0:end, e]), lags[l0:end], levels[k]) for e in ep_idx]
            a = Base.filter(!isnan, a)
            isempty(a) && continue
            GLMakie.scatter!(
                ax, [1000 * mean(a)], [levels[k]];
                color = cols[i], marker = shapes[k], markersize = 12,
            )
        end
    end
    l = 1000 * min(something(xlim, lags[end]), lags[end])
    l > 0 && GLMakie.xlims!(ax, negative ? -l : 0, l)

    # legend outside the plot (not drawn if it does not fit)
    leg && length(idx) > 1 && _side_legend!(fig, ax)
    gui && _hover_readout!(ax, clabels, ""; xunits = "ms")
    return fig
end

"""
    plot(connectivity; <keyword arguments>)

Plot the connectivity between channels: `granger()`, `granger_spectral()`, `transfer_entropy()`, `coherence()`, the phase synchronization (`ispc()`, `plv()`, `iplv()`, `pli()`, `wpli()`, `dpli()`, `psa()`, `psi()`), the envelope correlation (`aecor()`, `escor()`), the cross-frequency coupling (`aac()`, `ppc()`, `pac()`), `mutual_information()`, `corr()`, `corm()`, `covm()` and `cosim()`.

- `granger()`, `transfer_entropy()`: matrix (rows: source, columns: target), significant connections marked with `*`
- `granger_spectral()`: grid of spectra (row i, column j: i → j), significant frequencies thick
- `coherence()`: spectra of the pairs of channels
- other measures of the channels of one object, e.g. `pli(obj)`: matrix of the channels (`dpli()`: rows: leading, columns: lagging, if the value is above 0.5; `psi()`: positive: the row leads the column; `escor()`: rows: signal, columns: envelope; `aac()`, `ppc()`, `pac()`: rows: low band, columns: high band); the diagonal is shown for `corr()`, `corm()`, `cosim()`, `covm()` (variance) and the cross-frequency coupling (within the channel)
- other measures of pairs of channels, e.g. `pli(obj1, obj2)`: value of each pair, its mean over the epochs (bar) and the epochs (points)
- `pac()` of one pair of channels (`type = :phase`): amplitude of the high band over the phase bins of the low band, averaged over the epochs, and the preferred phase

# Arguments

- `r::NeuroAnalyzer.CONNECTIVITY`: result, e.g. of `granger(e; ch = ["Fz", "Cz", "Pz"])`
- `ch::Union{Nothing, String, Vector{String}, Regex}=nothing`: pairs to plot, e.g. `"F3–F4"` (`coherence()` and pairs of channels of two objects); `nothing`: all pairs
- `type::Union{Nothing, Symbol}=nothing`: `pac()`: `:normal` (values of the pairs of channels) or `:phase` (one pair: phase bins); `nothing`: `:phase` if one pair is plotted
- `ch::String`, `ch2::Union{Nothing, String}=nothing`: `pac()` of one object, `type = :phase`: channel of the phase and of the amplitude; `ch2 = nothing`: the same channel
- `ep::Union{Nothing, Int64, AbstractVector{<:Integer}}=nothing`: epoch, or epochs to average (not `granger()`, `granger_spectral()`, `transfer_entropy()`, `coherence()`); `nothing`: all epochs
- `value::Symbol`: plotted value: `coherence()`: `:msc` (default, magnitude-squared coherence), `:coh` (magnitude of the coherence) or `:imcoh` (imaginary part); `transfer_entropy()`: `:te` (default) or `:te_eff` (effective transfer entropy)
- `alpha::Float64=0.05`: significance level
- `sig::Bool=true`: if `true`, mark the significant connections, see `plot_granger()`
- `values::Bool=true`: if `true`, show the values in the cells of the matrix (up to 10 channels)
- `flim::Union{Nothing, Tuple{Real, Real}}=nothing`, `frq::Symbol=:lin`: frequency limits (`granger_spectral()`, `coherence()`) and scaling (`coherence()`)
- `avg::Bool=false`, `ci95::Bool=false`, `leg::Bool=true`: average of the pairs, mean with the 95% confidence interval, legend (`coherence()`)
- `xlabel::String="default"`, `ylabel::String="default"`: labels (`coherence()` and pairs of channels of two objects)
- `title::String="default"`: title
- `cmap::Symbol`: color map of the matrix; default: `:viridis`; measures with positive and negative values, e.g. `aecor()`, `corm()`, `psi()`: `:bluesreds`, 0 in the middle
- `mono::Bool=false`: if `true`, use a monochrome palette
- `gui::Bool=true`: if `true`, the plot is interactive: channels, frequency and value under the mouse cursor

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`granger()`, `granger_spectral()`, `transfer_entropy()`, `coherence()`, `ispc()`, `pli()`, `aecor()`, `escor()`, `mutual_information()`, `corr()`, `corm()`, `covm()`, `cosim()`, `psa()`, `psi()`, `aac()`, `ppc()`, `pac()`, `plot_connectivity_circle()`, `plot_ispc()`, `plot_pli()`, `plot_pac()`

# Examples

```julia
e = epoch(eeg; ep_len = 10)
plot(granger(e; ch = ["Fz", "Cz", "Pz"], order = 5))
plot(pli(e; ch = "eeg"))
plot(covm(e; ch = "eeg"); ep = 1)
plot(pac(e; ch = "Fz", flo = (4, 8), fhi = (30, 45)))
plot(coherence(e, e; ch1 = ["F3", "C3"], ch2 = ["F4", "C4"]); flim = (1, 40))
```
"""
function plot(r::NA.CONNECTIVITY; kwargs...)::GLMakie.Figure
    m = r.measure
    m in (:granger, :granger_spectral, :transfer_entropy) &&
        return _plot_result_granger(r; kwargs...)
    m === :coherence && return _plot_result_coherence(r; kwargs...)
    m === :pac && return _plot_result_pac(r; kwargs...)
    return haskey(r.header, :ch1) ? _plot_result_pairs(r; kwargs...) :
           _plot_result_matrix(r; kwargs...)
end

function _plot_result_granger(
    r::NA.CONNECTIVITY;
    value::Symbol = :te,
    title::String = "default",
    gui::Bool = true,
    kwargs...,
)::GLMakie.Figure
    te = r.measure === :transfer_entropy
    g = if te
        _check_var(value, [:te, :te_eff], "value")
        value === :te_eff && all(isnan, r.te_eff) &&
            throw(ArgumentError("te_eff requires the permutation test (nperm > 0)."))
        (gc = r[value], p_perm_adj = r.p_perm_adj)
    else
        value === :te || throw(ArgumentError("value is not used for $(r.measure)()."))
        r.data
    end
    tt =
        !te ? "Granger causality" :
        value === :te ? "Transfer entropy" : "Effective transfer entropy"
    fig = plot_granger(
        g;
        labels = r.labels, title = _plot_obj_dflt(title, tt),
        cb_title = te ? "bits" : "GC",
        kwargs...,
    )
    gui && _hover_granger!(fig, r.labels, r.measure === :granger_spectral)
    return fig
end

function _plot_result_coherence(
    r::NA.CONNECTIVITY;
    ch::Union{Nothing, String, Vector{String}, Regex} = nothing,
    value::Symbol = :msc,
    flim::Union{Nothing, Tuple{Real, Real}} = nothing,
    frq::Symbol = :lin,
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    avg::Bool = false,
    ci95::Bool = false,
    leg::Bool = true,
    mono::Bool = false,
    gui::Bool = true,
)::GLMakie.Figure
    idx = _result_ch(r, ch)
    c = _coherence_value(r, value)[idx, :]
    clabels = r.labels[idx]
    name = _COHERENCE_NAMES[value]
    dflt = _plot_obj_dflt
    args = (;
        flim = something(flim, (r.f[1], r.f[end])), frq, mono,
        xlabel = dflt(xlabel, "Frequency [Hz]"), ylabel = dflt(ylabel, name),
    )
    if length(idx) == 1
        fig = plot_coherence(
            c[1, :], r.f; title = dflt(title, "$name, $(clabels[1])"), args...,
        )
    else
        fig = plot_coherence(
            c, r.f; clabels, title = dflt(title, name), avg, ci95, leg, args...,
        )
        clabels = _hover_names(clabels; avg = avg, ci95 = ci95)
    end
    gui && _hover_readout!(fig, clabels, ""; xunits = "Hz")
    return fig
end

# PAC of one pair of channels (phase, amplitude): the amplitude over the phase bins and the
# preferred phase; of several pairs: the PAC values
function _plot_result_pac(
    r::NA.CONNECTIVITY;
    type::Union{Nothing, Symbol} = nothing,
    ch::Union{Nothing, String, Vector{String}, Regex} = nothing,
    ch2::Union{Nothing, String} = nothing,
    ep::Union{Nothing, Int64, AbstractVector{<:Integer}} = nothing,
    title::String = "default",
    mono::Bool = false,
    gui::Bool = true,
    kwargs...,
)::GLMakie.Figure
    isnothing(type) || _check_var(type, [:normal, :phase], "type")
    pairs = haskey(r.header, :ch1)
    pairs && !isnothing(ch2) &&
        throw(
            ArgumentError("ch2 is not used for pairs of channels: select a pair with ch."),
        )
    idx = _result_ch(r, ch)
    if something(type, length(idx) == 1 ? :phase : :normal) === :normal
        pairs && return _plot_result_pairs(r; ch, ep, title, mono, gui, kwargs...)
        isnothing(ch) && isnothing(ch2) ||
            throw(ArgumentError("ch and ch2 select the channels of type = :phase."))
        return _plot_result_matrix(r; ep, title, mono, gui, kwargs...)
    end
    isempty(kwargs) ||
        throw(ArgumentError("type = :phase does not use: $(join(keys(kwargs), ", "))."))

    i = _result_ch1(r, ch, "type = :phase")
    j = isnothing(ch2) ? i : _result_ch1(r, ch2, "type = :phase")
    l1, l2 = pairs ? (r.header[:ch1][i], r.header[:ch2][i]) : (r.labels[i], r.labels[j])
    # values of the pair, the epochs are the last dimension
    x(v) = pairs ? selectdim(v, 1, i) : selectdim(selectdim(v, 1, i), 1, j)
    pacd, suffix = _result_ep(r, x(r.pacd), ep)
    flo, fhi = r.header[:flo], r.header[:fhi]
    chs = l1 == l2 ? "channel $l1" : "phase: $l1, amplitude: $l2"
    fig = plot_pac(
        r.bins,
        pacd;
        pacv = _result_ep(r, x(r.pacv), ep).v[],
        paca = _result_ep(r, x(r.paca), ep; f = _mean_phase).v[],
        label = uppercase(string(r.header[:method])),
        title = _plot_obj_dflt(
            title,
            "PAC, $(flo[1])–$(flo[2]) Hz × $(fhi[1])–$(fhi[2]) Hz, $chs$suffix",
        ),
        mono,
    )
    gui && _hover_pac!(fig, r.bins, pacd, l1 == l2 ? l1 : "$(l1)–$(l2)")
    return fig
end

# name of a measure in titles, its unit (e.g. "μV²", "": none)
function _connectivity_name(r::NA.CONNECTIVITY)::Tuple{String, String}
    m = r.measure
    h = r.header
    u = unique(r.units)
    m === :aecor &&
        return (get(h, :orthogonalize, false) ? "Orthogonalized AEC" : "AEC", "")
    m === :escor && return ("ESC", "")
    m === :mutual_information && return ("Mutual information", "bits")
    m === :corr && return ("Correlation", "")
    m === :cosim && return ("Cosine similarity", "")
    m === :corm && return (h[:norm] ? "Normalized correlation" : "Correlation", "")
    # (the ratio of the frequencies; method: MI or MVL)
    m === :ppc &&
        return ("PPC $(r.nm[1]):$(r.nm[2])$(h[:debiased] ? ", debiased" : "")", "")
    m === :pac && return ("PAC ($(uppercase(string(h[:method]))))", "")
    m === :covm && h[:norm] && return ("Normalized covariance", "")
    m === :covm &&
        return ("Covariance", length(u) == 1 && !isempty(u[1]) ? "$(u[1])²" : "")
    s = uppercase(string(m))
    return (m in (:wpli, :dpli, :iplv) ? lowercase(s[1:1]) * s[2:end] : s, "")
end

# axis labels (columns, rows) of the matrix of a directed measure
function _connectivity_axes(r::NA.CONNECTIVITY)::Tuple{String, String}
    m = r.measure
    # dPLI > 0.5: the phase of the channel in the row leads
    m === :dpli && return ("Lagging", "Leading")
    m === :psi && return ("To", "From")
    m === :escor && return ("Envelope", "Signal")
    # cross-frequency coupling: high band, low band
    if m in (:aac, :ppc, :pac)
        flo, fhi = r.header[:flo], r.header[:fhi]
        return (
            "$(m === :ppc ? "Phase" : "Amplitude"), $(fhi[1])–$(fhi[2]) Hz",
            "$(m === :aac ? "Amplitude" : "Phase"), $(flo[1])–$(flo[2]) Hz",
        )
    end
    return ("", "")
end

function _plot_result_matrix(
    r::NA.CONNECTIVITY;
    ep::Union{Nothing, Int64, AbstractVector{<:Integer}} = nothing,
    values::Bool = true,
    title::String = "default",
    cmap::Union{Nothing, Symbol} = nothing,
    mono::Bool = false,
    gui::Bool = true,
)::GLMakie.Figure
    m = r.measure
    # the diagonal of covariances, correlations and cross-frequency coupling: variance, 1,
    # coupling within the channel; the others: not shown
    diagonal = m in (:corr, :corm, :covm, :cosim, :aac, :ppc, :pac)
    diagonal || length(r.labels) > 1 ||
        throw(ArgumentError("At least 2 channels are required."))
    v, suffix = _result_ep(r, first(r.data), ep)
    name, unit = _connectivity_name(r)
    xlabel, ylabel = _connectivity_axes(r)
    # positive and negative values: diverging colors, the same limits of both signs
    div = m in (:aecor, :escor, :psa, :psi, :corr, :corm, :covm, :cosim, :aac)
    fig = _plot_granger_matrix(
        (; gc = v), r.labels, 0.05, false, values,
        _plot_obj_dflt(title, "$name$suffix"), isempty(unit) ? name : "$name [$unit]",
        something(cmap, div ? :bluesreds : :viridis), mono;
        diagonal,
        symmetric = m in (:corr, :cosim) || (m === :corm && !r.header[:norm]) ? 1.0 : div,
        xlabel, ylabel,
    )
    gui && _hover_readout!(fig, r.labels, unit; xlabels = r.labels)
    return fig
end

function _plot_result_pairs(
    r::NA.CONNECTIVITY;
    ch::Union{Nothing, String, Vector{String}, Regex} = nothing,
    ep::Union{Nothing, Int64, AbstractVector{<:Integer}} = nothing,
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    mono::Bool = false,
    gui::Bool = true,
)::GLMakie.Figure
    idx = _result_ch(r, ch)
    v = first(r.data)[idx, :]
    n = size(v, 2)
    ep_idx = isnothing(ep) ? collect(1:n) : collect(Int64, vcat(ep))
    all(in(1:n), ep_idx) || throw(ArgumentError("ep must be in [1, $n]."))
    v = v[:, ep_idx]
    m = vec(mean(v; dims = 2))
    clabels = r.labels[idx]
    name, unit = _connectivity_name(r)
    dflt = _plot_obj_dflt

    GLMakie.activate!(; title = "plot(): $name")
    fig = GLMakie.Figure(; size = (max(600, 40 * length(idx) + 200), 500))
    ax = GLMakie.Axis(
        fig[1, 1];
        xlabel = dflt(xlabel, ""),
        ylabel = dflt(ylabel, isempty(unit) ? name : "$name [$unit]"),
        title = dflt(
            title,
            "$name" * (
                length(ep_idx) == 1 ? "" : ", mean and values of $(length(ep_idx)) epochs"
            ),
        ),
        xticks = (eachindex(idx), clabels),
        xticklabelrotation = length(idx) > 8 ? pi / 2 : 0.0,
        _VALUE_AXIS_KWARGS...,
        _AXIS_LOCK_KWARGS...,
    )
    _style_axis!(ax)
    GLMakie.barplot!(
        ax, eachindex(idx), m; color = mono ? :lightgray : (:steelblue, 0.5), width = 0.7,
    )
    length(ep_idx) > 1 && GLMakie.scatter!(
        ax,
        repeat(Float64.(eachindex(idx)); outer = length(ep_idx)), vec(v);
        color = (:black, 0.4), markersize = 6,
    )
    gui && _hover_points!(
        ax, collect(1.0:length(idx)), m,
        ["$(clabels[i])\n$(round(m[i]; digits = 3))" for i in eachindex(idx)],
    )
    return fig
end

"""
    plot(phases; <keyword arguments>)

Plot ITPC (Inter-Trial-Phase Clustering) of a channel at a time point, the result of `itpc()`: the distribution of the phases across the epochs and their resultant vector.

# Arguments

- `r::NeuroAnalyzer.PHASES`: result of `itpc()`
- `ch::Union{Nothing, String}=nothing`: channel; `nothing`: the channel of the result
- `value::Symbol=:itpc`: `:itpc` or `:itpcz` (Rayleigh's z)
- `title::String="default"`: plot title

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`itpc()`, `itpc_spec()`, `plot(spectrogram)`, `plot_itpc()`

# Examples

```julia
e = epoch(eeg; marker_value = "s70", offset = 0.5, ep_len = 1.5)
plot(itpc(e; ch = "Cz", t = 0.1))
```
"""
function plot(r::NA.PHASES; kwargs...)::GLMakie.Figure
    return _plot_phases(r; kwargs...)
end

function _plot_phases(
    r::NA.PHASES;
    ch::Union{Nothing, String} = nothing,
    value::Symbol = :itpc,
    title::String = "default",
    gui::Bool = true,
)::GLMakie.Figure
    _check_var(value, [:itpc, :itpcz], "value")
    i = _result_ch1(r, ch, "The plot of itpc()")
    lbl = value === :itpc ? "ITPC" : "ITPCz"
    return plot_itpc(
        r.itpcph[i, :];
        itpcv = value === :itpc ? r.itpcv[i] : r.itpcz[i],
        itpca = r.itpca[i],
        label = lbl,
        title = _plot_obj_dflt(
            title,
            "$lbl, channel $(r.labels[i]), t = $(r.header[:t]) s",
        ),
    )
end
