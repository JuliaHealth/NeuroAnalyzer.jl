export plot_spectrogram
export plot_spectrogram_topo

"""
    plot_spectrogram(st, sf, sp; <keyword arguments>)

Plot a single-channel spectrogram (time vs. frequency).

# Arguments

- `st::Vector{Float64}`: vector of time values in seconds
- `sf::Vector{Float64}`: vector of frequency values in Hz
- `sp::Matrix{Float64}`: spectrogram power values
- `db::Bool=true`: whether to display power values in decibels
- `frq::Symbol=:lin`: frequency scaling (`:lin` for linear, `:log` for logarithmic)
- `flim::Tuple{Real, Real}=(sf[1], sf[end])`: frequency limits for the plot
- `xlabel::String=""`: x-axis label
- `ylabel::String=""`: y-axis label
- `title::String=""`: plot title
- `cmap::Symbol=:darktest`: color map
- `mono::Bool=false`: if `true`, use a monochrome palette
- `units::String=""`: power units
- `smooth::Bool=false`: if `true`, apply Gaussian blur smoothing
- `ks::Int64=3`: smoothing kernel size; larger kernel means more smoothing
- `cb::Bool=true`: if `true`, show color bar
- `cb_title::String=""`: colorbar title
- `threshold::Union{Nothing, Real, Tuple{Real, Real}}=nothing`: threshold for marking regions
    - if `Real`, use a single threshold value
    - if `Tuple{Real, Real}`, use a range for `:in` or `:bin` thresholding
- `threshold_type::Symbol=:neq`: rule for thresholding:
    - `:eq`: values equal to threshold
    - `:neq`: values not equal to threshold
    - `:geq`: values ≥ threshold
    - `:leq`: values ≤ threshold
    - `:g`: values > threshold
    - `:l`: values < threshold
    - `:in`: values in the threshold range (inclusive)
    - `:bin`: values in the threshold range (exclusive)
- `coi::Union{Nothing, Vector{Float64}}=nothing`: cone of influence in seconds for each frequency (e.g. `coi` returned by `cwtspectrogram()` or `wcoherence()`); if given, the values affected by edge effects are shaded

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`plot_spectrogram_topo()`, `spectrogram()`
"""
function plot_spectrogram(
    st::Vector{Float64},
    sf::Vector{Float64},
    sp::Matrix{Float64};
    db::Bool = true,
    frq::Symbol = :lin,
    flim::Tuple{Real, Real} = (sf[1], sf[end]),
    xlabel::String = "",
    ylabel::String = "",
    title::String = "",
    cmap::Symbol = :darktest,
    mono::Bool = false,
    units::String = "",
    smooth::Bool = false,
    ks::Int64 = 3,
    cb::Bool = true,
    cb_title::String = "",
    threshold::Union{Nothing, Real, Tuple{Real, Real}} = nothing,
    threshold_type::Symbol = :neq,
    coi::Union{Nothing, Vector{Float64}} = nothing,
)::GLMakie.Figure
    # validate
    size(sp, 2) == length(st) || throw(
        ArgumentError(
            "Size of powers ($(size(sp, 2))) and time vector ($(length(st))) do not match.",
        ),
    )
    size(sp, 1) == length(sf) || throw(
        ArgumentError(
            "Size of powers ($(size(sp, 1))) and frequencies vector ($(length(sf))) do not match.",
        ),
    )
    ks > 0 || throw(ArgumentError("ks must be ≥ 1."))
    _check_var(frq, [:lin, :log], "frq")
    _check_tuple(flim, extrema(sf), "flim")

    return _plot_tfmap(
        st, sf, sp;
        ylim = flim,
        yscale = frq,
        xlabel = xlabel,
        ylabel = ylabel,
        title = title,
        cmap = cmap,
        mono = mono,
        smooth = smooth,
        ks = ks,
        cb = cb,
        cb_title = cb_title,
        threshold = threshold,
        threshold_type = threshold_type,
        coi = coi,
        wtitle = "plot_spectrogram()",
    )
end

"""
    plot_spectrogram(sf, sp; <keyword arguments>)

Plot multiple-channel spectrogram.

# Arguments

- `sf::Vector{Float64}`: vector of frequency values in Hz
- `sp::Matrix{Float64}`: spectrogram power values
- `clabels::Vector{String}=string.(1:size(sp, 1))`: channel labels
- `db::Bool=true`: whether powers are normalized to dB
- `frq::Symbol=:lin`: frequency scaling (`:lin` for linear, `:log` for logarithmic)
- `flim::Tuple{Real, Real}=(sf[1], sf[end])`: frequency limits for the plot
- `xlabel::String=""`: x-axis label
- `ylabel::String=""`: y-axis label
- `title::String=""`: plot title
- `cmap::Symbol=:darktest`: color map
- `mono::Bool=false`: if `true`, use a monochrome palette
- `units::String=""`: power units
- `smooth::Bool=false`: if `true`, apply Gaussian blur smoothing
- `ks::Int64=3`: smoothing kernel size; larger kernel means more smoothing
- `cb::Bool=true`: if `true`, show color bar
- `cb_title::String=""`: colorbar title
- `threshold::Union{Nothing, Real, Tuple{Real, Real}}=nothing`: threshold for marking regions
    - if `Real`, use a single threshold value
    - if `Tuple{Real, Real}`, use a range for `:in` or `:bin` thresholding
- `threshold_type::Symbol=:neq`: rule for thresholding:
    - `:eq`: values equal to threshold
    - `:neq`: values not equal to threshold
    - `:geq`: values ≥ threshold
    - `:leq`: values ≤ threshold
    - `:g`: values > threshold
    - `:l`: values < threshold
    - `:in`: values in the threshold range (inclusive)
    - `:bin`: values in the threshold range (exclusive)

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`plot_spectrogram_topo()`, `spectrogram()`
"""
function plot_spectrogram(
    sf::Vector{Float64},
    sp::Matrix{Float64};
    clabels::Vector{String} = string.(1:size(sp, 1)),
    db::Bool = true,
    frq::Symbol = :lin,
    flim::Tuple{Real, Real} = (sf[1], sf[end]),
    xlabel::String = "",
    ylabel::String = "",
    title::String = "",
    cmap::Symbol = :darktest,
    mono::Bool = false,
    units::String = "",
    smooth::Bool = false,
    ks::Int64 = 3,
    cb::Bool = true,
    cb_title::String = "",
    threshold::Union{Nothing, Real, Tuple{Real, Real}} = nothing,
    threshold_type::Symbol = :neq,
)::GLMakie.Figure
    # validate
    size(sp, 1) == length(clabels) || throw(
        ArgumentError(
            "Size of powers ($(size(sp, 1))) and channels vector ($(length(clabels))) do not match.",
        ),
    )
    size(sp, 2) == length(sf) || throw(
        ArgumentError(
            "Size of powers ($(size(sp, 2))) and frequencies vector ($(length(sf))) do not match.",
        ),
    )
    ks > 0 || throw(ArgumentError("ks must be ≥ 1."))
    _check_var(frq, [:lin, :log], "frq")
    _check_tuple(flim, extrema(sf), "flim")

    # set color palette
    pal = _palette(cmap; mono = mono)

    # apply Gaussian filter if requested
    smooth && (sp = imfilter(sp, Kernel.gaussian(ks)))

    # prepare log-scaled frequencies axis
    flim = _log_flim(sf, flim, frq)
    # frequencies within the limits (0 Hz cannot be drawn on a log axis)
    fi = findall(x -> flim[1] <= x <= flim[2], sf)

    # channel labels
    ch = collect(eachindex(clabels)) .- 0.5
    ch_n = length(ch)
    sp = reverse(sp; dims = 1)

    # prepare plot
    GLMakie.activate!(; title = "plot_spectrogram()")
    plot_size = (1200, 800)
    fig = GLMakie.Figure(; size = plot_size)

    # create axis with customizable properties
    ax = GLMakie.Axis(
        fig[1, 1];
        xlabel = xlabel,
        ylabel = ylabel,
        title = title,
        _frq_axis_kwargs(frq)...,
        yticks = (0.5:1:ch_n, reverse(clabels)),
        yticksvisible = false,
        xautolimitmargin = (0, 0),
        yautolimitmargin = (0, 0),
        _AXIS_LOCK_KWARGS...,
    )
    GLMakie.xlims!(ax, flim)
    _style_axis!(ax)

    hm = GLMakie.heatmap!(ax, sf[fi], ch, sp[:, fi]'; colormap = pal)

    # draw thresholded region
    if !isnothing(threshold)
        _, bm = seg_extract(sp; threshold = threshold, threshold_type = threshold_type)
        reg = ones(size(sp)) .* minimum(sp)
        reg[bm] .= maximum(sp)
        GLMakie.contour!(
            ax,
            sf[fi],
            ch,
            reg[:, fi]';
            levels = 1,
            color = :black,
            linewidth = 2,
        )
    end

    # draw colorbar
    cb && _colorbar!(
        fig[1, 2],
        hm;
        ax = ax,
        label = cb_title,
        labelsize = 16,
    )

    return fig
end

"""
    plot_spectrogram_topo(locs, st, sf, sp; <keyword arguments>)

Plot a topographical map of spectrogram data across channel locations with customizable visualization.

With `gui = true`, left-clicking a spectrogram opens a full plot of that channel in a new window, with the frequency, time and power under the mouse cursor shown.

# Arguments

- `locs::DataFrame`: channel location data
- `st::Vector{Float64}`: time points in seconds corresponding to spectrogram columns
- `sf::Vector{Float64}`: frequency values in Hz corresponding to spectrogram rows
- `sp::Array{Float64, 3}`: spectrogram power values
- `db::Bool=true`: whether powers are normalized to dB
- `flim::Tuple{Real, Real}=(sf[1], sf[end])`: frequency limits for the plot
- `xlabel::String=""`: x-axis label
- `ylabel::String=""`: y-axis label
- `title::String=""`: plot title
- `units::String=""`: power units
- `cb::Bool=true`: if `true`, show color bar
- `cb_title::String=""`: colorbar title
- `smooth::Bool=false`: if `true`, apply Gaussian blur smoothing
- `ks::Int64=3`: smoothing kernel size; larger kernel means more smoothing
- `cmap::Symbol=:darktest`: color map
- `mono::Bool=false`: if `true`, use a monochrome palette
- `frq::Symbol=:lin`: frequency scaling (`:lin` for linear, `:log` for logarithmic)
- `cart::Bool=false`: if `true`, use Cartesian coordinates, otherwise use polar coordinates
- `head::Bool=true`: if `true`, draw head outline
- `gui::Bool=true`: if `true`, keep window open and interactive

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true` (the figure is shown in the interactive window)

# See also

`plot_spectrogram()`, `spectrogram()`
"""
function plot_spectrogram_topo(
    locs::DataFrame,
    st::Vector{Float64},
    sf::Vector{Float64},
    sp::Array{Float64, 3};
    db::Bool = true,
    flim::Tuple{Real, Real} = (sf[1], sf[end]),
    xlabel::String = "",
    ylabel::String = "",
    title::String = "",
    units::String = "",
    cb::Bool = true,
    cb_title::String = "",
    smooth::Bool = false,
    ks::Int64 = 3,
    cmap::Symbol = :darktest,
    mono::Bool = false,
    frq::Symbol = :lin,
    cart::Bool = false,
    head::Bool = true,
    gui::Bool = true,
)::Union{Nothing, GLMakie.Figure}
    # validate
    size(sp, 2) == length(st) || throw(
        ArgumentError(
            "Size of powers ($(size(sp, 2))) and time vector ($(length(st))) do not match.",
        ),
    )
    size(sp, 1) == length(sf) || throw(
        ArgumentError(
            "Size of powers ($(size(sp, 1))) and frequencies vector ($(length(sf))) do not match.",
        ),
    )
    ks > 0 || throw(ArgumentError("ks must be ≥ 1."))
    _check_var(frq, [:lin, :log], "frq")
    _check_tuple(flim, extrema(sf), "flim")
    locs = _topo_grid_locs(locs, size(sp, 3))

    # set color palette
    pal = _palette(cmap; mono = mono)

    # log-scaled frequency axis: 0 Hz cannot be shown
    flim = _log_flim(sf, flim, frq)
    f1 = vsearch(flim[1], sf)
    f2 = vsearch(flim[2], sf)

    # apply Gaussian filter if requested (once: the full plots get the smoothed maps)
    smooth && (sp = imfilter(sp, Kernel.gaussian(ks)))

    # common color range of all channels
    cr = _topo_grid_range(@view(sp[f1:f2, :, :]), :common)

    return _topo_grid(
        locs,
        (ax, idx) -> _topo_grid_map!(
            ax, st, sf[f1:f2], sp[f1:f2, :, idx];
            crange = cr,
            colormap = pal,
        );
        full = idx -> begin
            fig = plot_spectrogram(
                st, sf, sp[:, :, idx];
                db = db,
                frq = frq,
                flim = flim,
                xlabel = xlabel,
                ylabel = ylabel,
                title = _topo_grid_title(locs[idx, :label], title),
                cmap = cmap,
                mono = mono,
                units = units,
                cb = cb,
                cb_title = cb_title,
            )
            _hover_readout!(
                fig, nothing, _label_units(cb_title); xunits = "s", yunits = "Hz",
            )
            return fig
        end,
        axis_kwargs = (;
            yscale = frq === :log ? log10 : identity,
            yautolimitmargin = (0, 0),
        ),
        title = title,
        cart = cart,
        head = head,
        gui = gui,
        wtitle = "plot_spectrogram_topo()",
    )
end

"""
    plot_spectrogram(obj; <keyword arguments>)

Plot a spectrogram or scalogram using various time-frequency analysis methods.

In the window of the plot (`gui = true`), the frequency, time and power (several channels: channel, frequency and power) under the mouse cursor are shown. With `type = :topo`, a left click on a small plot opens it enlarged.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `seg::Tuple{Real, Real}=(0, 10)`: time segment to analyze (from, to) in seconds; default is 10 seconds or less if single epoch is shorter
- `ep::Int64=0`: epoch to display
- `ch::Union{String, Vector{String}, Regex}=datatype(obj)`: channel name(s)
- `db::Bool=true`: if `true`, normalize powers to dB; for CWT scaleogram: normalize to the signal scale so the amplitudes of wavelet coefficients agree with the amplitudes of oscillatory components in a signal
- `method::Symbol=:stft`: spectrogram estimation method:
    - `:stft`: short-time Fourier
    - `:mt`: multi-tapered periodogram
    - `:mw`: Morlet wavelet convolution
    - `:gh`: Gaussian and Hilbert transform
    - `:cwt`: continuous wavelet transformation
    - `:hht`: Hilbert-Huang transform
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `fsmo::Union{Nothing, Real, Tuple{Real, Real}}=nothing`: frequency-dependent spectral smoothing (used by `:mt`): taper half-bandwidth W in Hz, a value for all frequencies or a tuple linearly spaced from `fsmo[1]` at 0 Hz to `fsmo[2]` at the Nyquist frequency (e.g. `(0, 0.4 * sr(obj) / 2)` for W = 0.4 × f); each frequency uses `K = 2 × W × wlen / sr(obj) - 1` tapers (at least 1); if `nothing`, `nt` tapers are used for all frequencies, see `spectrogram()`; one channel or `type = :topo` (several channels with `type = :normal` show a PSD, with `nt` tapers)
- `wlen::Int64=sr(obj)`: window length in samples (default = 1 second); used by `:stft` and `:mt`
- `woverlap::Int64=min(round(Int64, wlen * 0.9), wlen - 1)`: window overlap in samples
- `w::Bool=true`: if `true`, apply Hanning window (to each segment for `:stft` and `:mt`; for several channels with `:mw` and `:gh`, to the whole signal before the PSD is calculated)
- `gw::Real=10`: Gaussian width in Hz
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=32`: number of Morlet wavelet cycles; for a tuple the number of cycles is logarithmically (geometrically) spaced from `ncyc[1]` to `ncyc[2]` across frequencies
- `wt<:CWT=wavelet(Morlet(2π), β=2)`: continuous wavelet, see ContinuousWavelets.jl documentation for the list of available wavelets
- `coi::Bool=true`: if `true`, shade the cone of influence of the CWT scaleogram (values affected by edge effects; used by `:cwt` with one channel)
- `frq::Symbol=:lin`: frequency scaling (`:lin` for linear, `:log` for logarithmic)
- `flim::Tuple{Real, Real}=(0, sr(obj) / 2)`: y-axis frequency limits (min, max) in Hz
- `xlabel::String="default"`: x-axis label
- `ylabel::String="default"`: y-axis label
- `title::String="default"`: plot title
- `cmap::Symbol=:darktest`: color map
- `mono::Bool=false`: if `true`, use a monochrome palette
- `markers::Bool=true`: if `true`, draw markers if available
- `smooth::Bool=false`: if `true`, apply Gaussian blur smoothing
- `ks::Int64=3`: smoothing kernel size; larger kernel means more smoothing
- `cb::Bool=true`: if `true`, show color bar
- `threshold::Union{Nothing, Real, Tuple{Real, Real}}=nothing`: threshold for marking regions
    - if `Real`, use a single threshold value
    - if `Tuple{Real, Real}`, use a range for `:in` or `:bin` thresholding
- `threshold_type::Symbol=:neq`: rule for thresholding:
    - `:eq`: values equal to threshold
    - `:neq`: values not equal to threshold
    - `:geq`: values ≥ threshold
    - `:leq`: values ≤ threshold
    - `:g`: values > threshold
    - `:l`: values < threshold
    - `:in`: values in the threshold range (inclusive)
    - `:bin`: values in the threshold range (exclusive)
- `type::Symbol=:normal`: plot type:
    - `:normal`: standard spectrogram
    - `:topo`: topographical map of spectrograms
- `cart::Bool=false`: if `true`, use Cartesian coordinates, otherwise use polar coordinates
- `head::Bool=true`: if `true`, draw head outline, used by `:topo`
- `gui::Bool=true`: if `true`, the plot is interactive: frequency, time and power under the mouse cursor; the figure is returned, except for `type = :topo` (the window is kept open)

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` for `type = :topo` with `gui = true` (the figure is shown in the interactive window)

# See also

`plot_spectrogram_topo()`, `spectrogram()`

# Examples

```julia
plot_spectrogram(eeg; ch = "Fz", flim = (1, 40), seg = (0, 20), gui = false)
```
"""
function plot_spectrogram(
    obj::NA.NEURO;
    seg::Tuple{Real, Real} = (0, 10),
    ep::Int64 = 0,
    ch::Union{String, Vector{String}, Regex} = _modality(obj),
    db::Bool = true,
    method::Symbol = :stft,
    nt::Int64 = 7,
    fsmo::Union{Nothing, Real, Tuple{Real, Real}} = nothing,
    wlen::Int64 = sr(obj),
    woverlap::Int64 = min(round(Int64, wlen * 0.90), wlen - 1),
    w::Bool = true,
    gw::Real = 10,
    wt::T = wavelet(Morlet(2π); β = 2),
    coi::Bool = true,
    frq::Symbol = :lin,
    flim::Tuple{Real, Real} = (0, sr(obj) / 2),
    ncyc::Union{Int64, Tuple{Int64, Int64}} = 32,
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    cmap::Symbol = :darktest,
    mono::Bool = false,
    markers::Bool = true,
    smooth::Bool = false,
    ks::Int64 = 3,
    cb::Bool = true,
    threshold::Union{Nothing, Real, Tuple{Real, Real}} = nothing,
    threshold_type::Symbol = :neq,
    type::Symbol = :normal,
    cart::Bool = false,
    head::Bool = true,
    gui::Bool = true,
)::Union{Nothing, GLMakie.Figure} where {T <: CWT}
    # validate
    _check_var(type, [:normal, :topo], "type")
    _check_var(method, [:stft, :mt, :mw, :gh, :cwt, :hht], "method")
    ks > 0 || throw(ArgumentError("ks must be ≥ 1."))

    # resolve channel names to integer indices
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))
    if method === :cwt
        if type === :normal
            length(ch) == 1 ||
                throw(ArgumentError("For :cwt method only one channel must be selected."))
        end
    end
    if type === :topo
        method !== :hht ||
            throw(ArgumentError("For :hht method topographical map is not available."))
    end
    length(ch) == 1 && (ch = ch[1])

    # number of channels
    ch_n = length(ch)

    # signal of the segment (continuous object) or the epoch
    signal, t, _ = _plot_obj_signal(obj, ch; seg = seg, ep = ep)

    # channel labels
    clabels = labels(obj)[ch]

    # set units
    units = _ch_units(obj, labels(obj)[ch[1]])

    # frequency limits
    fs = sr(obj)
    _check_tuple(flim, (0, sr(obj) / 2), "flim")

    # factor out the repeated ep suffix pattern
    ep_suffix = ep != 0 ? "\n[epoch: $ep]" : ""

    # cone of influence (CWT scaleogram)
    sc = nothing

    # calculate spectrogram
    if length(ch) == 1 || type === :topo
        if method === :stft
            spec_data = NA._spectrogram(
                signal; fs = fs, db = false, method = :stft,
                wlen = wlen, woverlap = woverlap, w = w,
            )
            sp, sf, st = spec_data.p, spec_data.f, spec_data.t
            title == "default" && (title = "Spectrogram (short-time Fourier)$ep_suffix")

        elseif method === :mt
            spec_data = NA._spectrogram(
                signal; fs = fs, db = false, method = :mt,
                nt = nt, fsmo = fsmo, wlen = wlen, woverlap = woverlap, w = w,
            )
            sp, sf, st = spec_data.p, spec_data.f, spec_data.t
            title == "default" && (title = "Spectrogram (multi-tapered)$ep_suffix")

        elseif method === :mw
            # no whole-signal taper (`w`): it would fade the edges of the time axis
            spec_data =
                NA.mwspectrogram(signal; fs = fs, ncyc = ncyc, db = false)
            sp, sf, st = spec_data.p, spec_data.f, spec_data.t
            title == "default" && (title = "Spectrogram (Morlet wavelet)$ep_suffix")

        elseif method === :gh
            spec_data =
                NA.ghtspectrogram(signal; fs = fs, db = false, gw = gw)
            sp, sf, st = spec_data.p, spec_data.f, spec_data.t
            title == "default" && (title = "Spectrogram (Gaussian-Hilbert)$ep_suffix")

        elseif method === :cwt
            spec_data = NA.cwtspectrogram(signal; fs = fs, wt = wt)
            sp, sf, st = spec_data.m, spec_data.f, spec_data.t
            coi && (sc = spec_data.coi)
            sf[1] > flim[1] && (flim = (sf[1], flim[2]))
            sf[end] < flim[2] && (flim = (flim[1], sf[end]))
            title == "default" && (title = "CWT Scaleogram$ep_suffix")

        elseif method === :hht
            imf = _emd(signal, t)
            spec_data =
                NA.hhtspectrogram(imf[1:(end - 1), :], t; fs = fs, db = false)
            sp, sf, st = spec_data.p, spec_data.f, spec_data.t
            title == "default" && (title = "Spectrogram (Hilbert-Huang)$ep_suffix")
        end
    elseif length(ch) > 1 && type === :normal
        if method === :stft
            psd_data = _psd(
                signal; fs = fs, db = db, method = :stft,
                nt = nt, wlen = wlen, woverlap = woverlap, w = w,
            )
            sp, sf = psd_data.p, psd_data.f
            title == "default" && (title = "Spectrogram (short-time Fourier)$ep_suffix")

        elseif method === :mt
            psd_data = _psd(
                signal; fs = fs, db = db, method = :mt,
                nt = nt, wlen = wlen, woverlap = woverlap, w = w,
            )
            sp, sf = psd_data.p, psd_data.f
            title == "default" && (title = "Spectrogram (multi-tapered)$ep_suffix")

        elseif method === :mw
            psd_data = _psd(signal; fs = fs, db = db, method = :mw, w = w, ncyc = ncyc)
            sp, sf = psd_data.p, psd_data.f
            title == "default" && (title = "Spectrogram (Morlet wavelet)$ep_suffix")

        elseif method === :gh
            psd_data = _psd(signal; fs = fs, db = db, method = :gh, w = w, gw = gw)
            sp, sf = psd_data.p, psd_data.f
            title == "default" && (title = "Spectrogram (Gaussian-Hilbert)$ep_suffix")

        elseif method === :hht
            imf = _emd(signal[1, :], t)
            spec_data =
                NA.hhtspectrogram(imf[1:(end - 1), :], t; fs = fs, db = db)
            sp_tmp, sf = spec_data.p, spec_data.f
            sp = zeros(size(signal, 1), length(sp_tmp))
            sp[1, :] = sp_tmp
            for idx in axes(signal, 1)[(begin + 1):end]
                imf = _emd(signal[idx, :], t)
                sp[idx, :] =
                    NA.hhtspectrogram(imf[1:(end - 1), :], t; fs = fs, db = db).p
            end
            title == "default" && (title = "Spectrogram (Hilbert-Huang)$ep_suffix")
        end
    end

    # frequency limit
    f1 = vsearch(flim[1], sf)
    f2 = vsearch(flim[2], sf)
    sf = sf[f1:f2]
    isnothing(sc) || (sc = sc[f1:f2])
    # nearest frequencies may lie inside flim (e.g. the non-uniform :cwt frequency grid)
    flim = (max(flim[1], sf[1]), min(flim[2], sf[end]))

    if length(ch) == 1 && type === :normal
        sp = sp[f1:f2, :]
        st .+= t[1]
        method !== :cwt && db && (sp = pow2db.(sp))
    elseif length(ch) >= 1 && type === :topo
        sp = sp[f1:f2, :, :]
        st .+= t[1]
        method !== :cwt && db && (sp = pow2db.(sp))
    else
        sp = sp[:, f1:f2]
    end

    # set plot labels
    cb_title = method === :cwt ? "Magnitude" : "Power"
    method !== :cwt && (cb_title *= db ? " [dB $units^2/Hz]" : " [$units^2/Hz]")

    if length(ch) == 1 && type === :normal
        xlabel == "default" && (xlabel = "Time [s]")
        ylabel == "default" && (ylabel = "Frequency [Hz]")
        fig = plot_spectrogram(
            st, sf, sp;
            db = db,
            frq = frq,
            flim = flim,
            xlabel = xlabel,
            ylabel = ylabel,
            title = title,
            cmap = cmap,
            mono = mono,
            units = units,
            smooth = smooth,
            ks = ks,
            cb = cb,
            cb_title = cb_title,
            threshold = threshold,
            threshold_type = threshold_type,
            coi = sc,
        )

    elseif length(ch) > 1 && type === :normal
        ylabel == "default" && (ylabel = "")
        xlabel == "default" && (xlabel = "Frequency [Hz]")
        fig = plot_spectrogram(
            sf, sp;
            clabels = clabels,
            db = db,
            frq = frq,
            flim = flim,
            xlabel = xlabel,
            ylabel = ylabel,
            title = title,
            cmap = cmap,
            mono = mono,
            units = units,
            smooth = smooth,
            ks = ks,
            cb = cb,
            cb_title = cb_title,
            threshold = threshold,
            threshold_type = threshold_type,
        )

    elseif type === :topo
        xlabel == "default" && (xlabel = "Time [s]")
        ylabel == "default" && (ylabel = "Frequency [Hz]")
        # locations in the order of the channels (rows of the data)
        locs = _plot_obj_locs(obj, ch)
        ndims(sp) == 1 && (sp = reshape(sp, 1, 1, length(sp)))
        fig = plot_spectrogram_topo(
            locs, st, sf, sp;
            frq = frq,
            flim = flim,
            xlabel = xlabel,
            ylabel = ylabel,
            title = title,
            cmap = cmap,
            mono = mono,
            units = units,
            cart = cart,
            smooth = smooth,
            ks = ks,
            cb = cb,
            cb_title = cb_title,
            head = head,
            gui = gui,
        )
    end

    # draw markers if available — only supported for single-channel plots
    if ch_n == 1 && markers && _has_markers(obj)
        # epoched object: markers of the epoch, in the epoch time
        mrk_ep = nepochs(obj) > 1 ? _markers_epochs(obj) : Int64[]
        t0 = nepochs(obj) > 1 ? _epochs_tps(obj)[1, ep] - t[1] : 0.0
        # labels start just above the lowest frequency shown (0 Hz is not shown on a log axis)
        ypos = if frq === :log
            f_lo = flim[1] > 0 ? flim[1] : sf[findfirst(>(0), sf)]
            f_lo * (flim[2] / f_lo)^0.02
        else
            flim[1] + 0.02 * (flim[2] - flim[1])
        end
        mpos = obj.markers[!, :start] .- t0
        idx = findall(
            i -> (isempty(mrk_ep) || mrk_ep[i] == ep) && _in(mpos[i], (t[1], t[end])),
            eachindex(mpos),
        )
        # one plot of all labels: a plot for each label is very slow for many markers
        if !isempty(idx)
            GLMakie.vlines!(
                fig[1, 1], mpos[idx];
                linestyle = :dash,
                linewidth = 1,
                color     = :black,
            )
            GLMakie.textlabel!(
                fig[1, 1],
                [Point2(x, ypos) for x in mpos[idx]];
                text = string.(obj.markers[idx, :type], " / ", obj.markers[idx, :value]),
                text_align = (:left, :center),
                fontsize = 8,
                text_rotation = pi / 2,
            )
        end
    end

    # frequency, time and power under the mouse cursor
    if gui && type === :normal
        punits = _label_units(cb_title)
        if ch_n == 1
            _hover_readout!(fig, nothing, punits; xunits = "s", yunits = "Hz")
        else
            # (rows of the map: from the last channel)
            _hover_readout!(fig, reverse(clabels), punits; xunits = "Hz")
        end
    end

    return fig
end
