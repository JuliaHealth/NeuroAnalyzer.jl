export plot_psd
export plot_psd_3d
export plot_psd_topo

"""
    plot_psd(f, p; <keyword arguments>)

Plot the Power Spectral Density (PSD) with customizable visualization options.

# Arguments

- `f::Vector{Float64}`: vector of frequency values in Hz
- `p::Vector{Float64}`: vector of power spectral density values
- `flim::Tuple{Real, Real}=(f[1], f[end])`: frequency limits for the plots
- `xlabel::String=""`: x-axis label
- `ylabel::String=""`: y-axis label
- `title::String=""`: plot title
- `frq::Symbol=:lin`: frequency scaling (`:lin` for linear, `:log` for logarithmic)

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`plot_psd_3d()`, `plot_psd_topo()`, `psd()`
"""
function plot_psd(
    f::Vector{Float64},
    p::Vector{Float64};
    flim::Tuple{Real, Real} = (f[1], f[end]),
    xlabel::String = "",
    ylabel::String = "",
    title::String = "",
    frq::Symbol = :lin,
)::GLMakie.Figure
    # validate
    length(p) == length(f) || throw(
        ArgumentError("Length of powers vector must equal length of frequencies vector."),
    )
    _check_var(frq, [:lin, :log], "frq")
    _check_tuple(flim, extrema(f), "flim")

    return _plot_lines(
        f, p;
        xlim = flim,
        xaxis = :frq,
        xscale = frq,
        xlabel = xlabel,
        ylabel = ylabel,
        title = title,
        wtitle = "plot_psd()",
    )
end

"""
    plot_psd(f, p; <keyword arguments>)

Plot multi-channel Power Spectral Density (PSD) with customizable visualization options.

# Arguments

- `f::Vector{Float64}`: vector of frequency values in Hz
- `p::Matrix{Float64}`: matrix of power spectral density values, shape (channels, frequencies)
- `clabels::Vector{String}=string.(1:size(p, 1))`: channel labels
- `flim::Tuple{Real, Real}=(f[1], f[end])`: frequency limits for the plots
- `xlabel::String=""`: x-axis label
- `ylabel::String=""`: y-axis label
- `title::String=""`: plot title
- `mono::Bool=false`: if `true`, use a monochrome palette
- `frq::Symbol=:lin`: frequency scaling (`:lin` for linear, `:log` for logarithmic)
- `avg::Bool=false`: if `true`, plot averaged PSD across channels
- `ci95::Bool=false`: if `true`, plot mean and ±95% confidence interval of averaged PSDs
- `leg::Bool=true`: if `true`, draw a legend with channel labels (outside the plot, on the right; not drawn if it does not fit: too many channels)
- `bad::AbstractVector{Bool}=falses(size(p, 1))`: bad channels, drawn in light gray with a dashed line and labeled "(bad)"
- `exclude_bad::Bool=false`: if `true`, the bad channels are not used for the average and the 95% CI

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`plot_psd_3d()`, `plot_psd_topo()`, `psd()`
"""
function plot_psd(
    f::Vector{Float64},
    p::Matrix{Float64};
    clabels::Vector{String} = string.(1:size(p, 1)),
    flim::Tuple{Real, Real} = (f[1], f[end]),
    xlabel::String = "",
    ylabel::String = "",
    title::String = "",
    mono::Bool = false,
    frq::Symbol = :lin,
    avg::Bool = false,
    ci95::Bool = false,
    leg::Bool = true,
    bad::AbstractVector{Bool} = falses(size(p, 1)),
    exclude_bad::Bool = false,
)::GLMakie.Figure
    # validate
    size(p, 2) == length(f) || throw(
        ArgumentError("Length of powers vector must equal length of frequencies vector."),
    )
    _check_var(frq, [:lin, :log], "frq")
    _check_tuple(flim, extrema(f), "flim")

    return _plot_lines(
        f, p;
        clabels = clabels,
        xlim = flim,
        xaxis = :frq,
        xscale = frq,
        xlabel = xlabel,
        ylabel = ylabel,
        title = title,
        mono = mono,
        avg = avg,
        ci95 = ci95,
        leg = leg,
        bad = bad,
        exclude_bad = exclude_bad,
        wtitle = "plot_psd()",
    )
end

"""
    plot_psd_3d(f, p; <keyword arguments>)

Plot a 3D representation of multi-channel Power Spectral Density (PSD).

The figure shown in an interactive window responds to the keyboard shortcuts of the 3D plots: `HOME` (initial view), `r` (right), `l` (left), `f` (front), `b` (back), `t` (top), `s` (save as PNG).

# Arguments

- `f::Vector{Float64}`: vector of frequency values in Hz
- `p::Matrix{Float64}`: matrix of power values, shape (channels, frequencies)
- `clabels::Vector{String}=string.(1:size(p, 1))`: channel labels
- `db::Bool=true`: whether powers are normalized to dB
- `flim::Tuple{Real, Real}=(f[1], f[end])`: frequency limits
- `xlabel::String=""`: x-axis label
- `ylabel::String=""`: y-axis label
- `zlabel::String=""`: y-axis label
- `title::String=""`: plot title
- `cmap::Symbol=:darktest`: color map of the surface (`variant = :s`)
- `mono::Bool=false`: if `true`, use a monochrome palette
- `frq::Symbol=:lin`: frequency scaling (`:lin` for linear, `:log` for logarithmic; Makie 3D axes have no log scale, so log10-transformed frequencies are plotted with ticks labeled in Hz; a 0 Hz lower bound is truncated to the next frequency)
- `variant::Symbol=:w`: 3D visualization type:
    - `:w`: waterfall plot
    - `:s`: surface plot

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`plot_psd()`, `plot_psd_topo()`, `psd()`
"""
function plot_psd_3d(
    f::Vector{Float64},
    p::Matrix{Float64};
    clabels::Vector{String} = string.(1:size(p, 1)),
    db::Bool = true,
    flim::Tuple{Real, Real} = (f[1], f[end]),
    xlabel::String = "",
    ylabel::String = "",
    zlabel::String = "",
    title::String = "",
    cmap::Symbol = :darktest,
    mono::Bool = false,
    frq::Symbol = :lin,
    variant::Symbol = :w,
)::GLMakie.Figure
    # validate
    size(p, 2) == length(f) || throw(
        ArgumentError("Length of powers vector must equal length of frequencies vector."),
    )
    _check_var(frq, [:lin, :log], "frq")
    _check_tuple(flim, extrema(f), "flim")

    return _plot_3d(
        f, p;
        clabels = clabels,
        xlim = flim,
        xscale = frq,
        xlabel = xlabel,
        ylabel = ylabel,
        zlabel = zlabel,
        title = title,
        cmap = cmap,
        mono = mono,
        variant = variant,
        wtitle = "plot_psd_3d()",
    )
end

"""
    plot_psd_topo(locs, f, p; <keyword arguments>)

Plot a topographical map of Power Spectral Density (PSD) across channel locations.

On GLMakie, left-clicking a PSD opens a full plot of that channel in a new window, with the frequency and power under the mouse cursor shown.

# Arguments

- `locs::DataFrame`: channel location data
- `f::Vector{Float64}`: vector of frequency values in Hz
- `p::Matrix{Float64}`: matrix of power spectral density values, shape (channels, frequencies)
- `flim::Tuple{Real, Real}=(f[1], f[end])`: frequency limits for the plot
- `xlabel::String=""`: x-axis label (full plot opened on click)
- `ylabel::String=""`: y-axis label (full plot opened on click)
- `title::String=""`: plot title
- `frq::Symbol=:lin`: frequency scaling (`:lin` for linear, `:log` for logarithmic)
- `cart::Bool=false`: if `true`, use Cartesian coordinates, otherwise use polar coordinates
- `head::Bool=true`: if `true`, draw head outline
- `gui::Bool=true`: if `true`, keep window open and interactive

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true` (the figure is shown in the interactive window)

# See also

`plot_psd()`, `plot_psd_3d()`, `psd()`
"""
function plot_psd_topo(
    locs::DataFrame,
    f::Vector{Float64},
    p::Matrix{Float64};
    flim::Tuple{Real, Real} = (f[1], f[end]),
    title::String = "",
    xlabel::String = "",
    ylabel::String = "",
    frq::Symbol = :lin,
    cart::Bool = false,
    head::Bool = true,
    gui::Bool = true,
)::Union{Nothing, GLMakie.Figure}
    # validate
    size(p, 2) == length(f) || throw(
        ArgumentError("Length of powers vector must equal length of frequencies vector."),
    )
    _check_var(frq, [:lin, :log], "frq")
    _check_tuple(flim, extrema(f), "flim")
    locs = _topo_grid_locs(locs, size(p, 1))

    # log-scaled frequency axis: 0 Hz cannot be shown
    flim = _log_flim(f, flim, frq)
    f1 = vsearch(flim[1], f)
    f2 = vsearch(flim[2], f)

    return _topo_grid(
        locs,
        (ax, idx) -> _topo_grid_lines!(ax, f[f1:f2], p[idx, f1:f2]);
        full = idx -> begin
            fig = plot_psd(
                f[f1:f2], p[idx, f1:f2];
                xlabel = xlabel,
                ylabel = ylabel,
                title = _topo_grid_title(locs[idx, :label], title),
                flim = flim,
                frq = frq,
            )
            _hover_readout!(fig, [locs[idx, :label]]; xunits = "Hz")
            return fig
        end,
        axis_kwargs = (;
            xscale = frq === :lin ? identity : log10,
            yautolimitmargin = (0.1, 0.1),
        ),
        title = title,
        cart = cart,
        head = head,
        gui = gui,
        wtitle = "plot_psd_topo()",
    )
end

"""
    plot_psd(obj; <keyword arguments>)

Plot Power Spectral Density (PSD) using various estimation methods with customizable visualization.

In the window of the plot (`gui = true`, `type = :normal`), the channel, frequency and power of the line nearest to the mouse cursor are shown. With `type = :topo`, a left click on a small plot opens it enlarged.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `seg::Tuple{Real, Real}=(0, 10)`: time segment to analyze (from, to) in seconds; default is 10 seconds or less if single epoch is shorter
- `ep::Int64=0`: epoch to display
- `ch::Union{String, Vector{String}, Regex}=datatype(obj)`: channel name(s)
- `db::Bool=true`: if `true`, normalize powers to dB
- `method::Symbol=:welch`: PSD estimation method:
    - `:welch`: Welch's periodogram
    - `:fft`: fast Fourier transform
    - `:mt`: multi-taper periodogram
    - `:stft`: short-time Fourier transform
    - `:mw`: Morlet wavelet convolution
    - `:gh`: Gaussian and Hilbert transform
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `wlen::Int64=sr(obj)`: window length in samples (default = 1 second); used by `:welch` and `:stft`
- `woverlap::Int64=min(round(Int64, wlen * 0.9), wlen - 1)`: window overlap in samples
- `w::Bool=true`: if `true`, apply Hanning window
- `flim::Tuple{Real, Real}=(method === :mw ? 1 : 0, sr(obj) / 2)`: frequency limits for the plots
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=32`: number of Morlet wavelet cycles; for a tuple the number of cycles is logarithmically (geometrically) spaced from `ncyc[1]` to `ncyc[2]` across frequencies
- `gw::Real=5`: Gaussian width in Hz (used by `:gh`)
- `ref::Symbol=:abs`: PSD reference type:
    - `:abs`: absolute power (no reference)
    - `:total`: relative to total power
    - `:delta`: relative to delta band power
    - `:theta`: relative to theta band power
    - `:alpha`: relative to alpha band power
    - `:beta`: relative to beta band power
    - `:beta_high`: relative to high beta band power
    - `:gamma`: relative to gamma band power
    - `:gamma_1`: relative to gamma-1 band power
    - `:gamma_2`: relative to gamma-2 band power
    - `:gamma_lower`: relative to lower gamma band power
    - `:gamma_higher`: relative to higher gamma band power
- `demean::Bool=true`: subtract DC component before estimating PSD
- `frq::Symbol=:lin`: frequency scaling (`:lin` for linear, `:log` for logarithmic)
- `xlabel::String="default"`: x-axis label
- `ylabel::String="default"`: y-axis label
- `zlabel::String="default"`: z-axis label for 3-d plots
- `title::String="default"`: plot title
- `cmap::Symbol=:darktest`: color map of the surface (`type = :s3d`)
- `mono::Bool=false`: if `true`, use a monochrome palette
- `type::Symbol=:normal`: plot type:
    - `:normal` single channel or butterfly plot for multichannel
    - `:w3d`: 3D waterfall plot
    - `:s3d`: 3D surface plot
    - `:topo`: topographical plot
- `cart::Bool=false`: if `true`, use Cartesian coordinates, otherwise use polar coordinates
- `head::Bool=true`: if `true`, draw head outline
- `leg::Bool=true`: if `true`, draw a legend with channel labels (outside the plot, on the right; not drawn if it does not fit: too many channels)
- `avg::Bool=false`: if `true`, plot averaged PSD across channels
- `ci95::Bool=false`: if `true`, plot mean and ±95% confidence interval of averaged PSDs
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, bad channels are not used for the average and the 95% CI; all selected channels are shown, bad channels are marked (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)
- `gui::Bool=true`: if `true`, the plot is interactive: frequency and power under the mouse cursor (not for the 3D plots); the figure is returned, except for `type = :topo` (the window is kept open)
- `ch_locs::Bool=false`: if `true`, draw a head outline with the locations of the plotted channels in the colors of their traces (black for a single channel) next to the plot (only for `type = :normal`)
- `ch_locs_pos::Symbol=:outside`: position of the channel locations inset:
    - `:outside`: to the right of the plot
    - `:rt`, `:lt`, `:rb`, `:lb`: inside the plot, in the right-top, left-top, right-bottom or left-bottom corner

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` for `type = :topo` with `gui = true` (the figure is shown in the interactive window)

# See also

`plot_psd_3d()`, `plot_psd_topo()`, `psd()`

# Examples

```julia
plot_psd(eeg; ch = "eeg", flim = (1, 40), avg = true, gui = false)
```
"""
function plot_psd(
    obj::NA.NEURO;
    seg::Tuple{Real, Real} = (0, 10),
    ep::Int64 = 0,
    ch::Union{String, Vector{String}, Regex} = _modality(obj),
    db::Bool = true,
    method::Symbol = :welch,
    nt::Int64 = 7,
    wlen::Int64 = sr(obj),
    woverlap::Int64 = min(round(Int64, wlen * 0.90), wlen - 1),
    w::Bool = true,
    flim::Tuple{Real, Real} = (method === :mw ? 1 : 0, sr(obj) / 2),
    ncyc::Union{Int64, Tuple{Int64, Int64}} = 32,
    gw::Real = 5,
    ref::Symbol = :abs,
    demean::Bool = true,
    frq::Symbol = :lin,
    xlabel::String = "default",
    ylabel::String = "default",
    zlabel::String = "default",
    title::String = "default",
    cmap::Symbol = :darktest,
    mono::Bool = false,
    type::Symbol = :normal,
    cart::Bool = false,
    head::Bool = true,
    leg::Bool = true,
    avg::Bool = false,
    ci95::Bool = false,
    ch_locs::Bool = false,
    ch_locs_pos::Symbol = :outside,
    gui::Bool = true,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::Union{Nothing, GLMakie.Figure}
    _check_var(ch_locs_pos, [:outside, :rt, :lt, :rb, :lb], "ch_locs_pos")

    # validate
    _check_var(type, [:normal, :w3d, :s3d, :topo], "type")
    _check_var(method, [:welch, :fft, :stft, :mt, :mw, :gh], "method")
    _check_var(
        ref,
        [
            :abs,
            :total,
            :delta,
            :theta,
            :alpha,
            :alpha_lower,
            :alpha_higher,
            :beta,
            :beta_lower,
            :beta_higher,
            :gamma,
            :gamma_1,
            :gamma_2,
            :gamma_lower,
            :gamma_higher,
        ],
        "ref",
    )
    _check_var(frq, [:lin, :log], "frq")

    # resolve channel names to integer indices
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))
    length(ch) == 1 && (ch = ch[1])

    # signal of the segment (continuous object) or the epoch
    signal, t, ep_suffix = _plot_obj_signal(obj, ch; seg = seg, ep = ep)

    # channel labels
    clabels = labels(obj)[ch]

    # set units
    units = _ch_units(obj, labels(obj)[ch[1]])

    # frequency limits
    fs = sr(obj)
    # reference band for relative powers (the plotted range is flim)
    ref_band = ref ∉ (:abs, :total) ? band_frq(obj; band = ref) : nothing

    # factor out repeated title fragments
    _method_label = Dict(
        :welch => "Welch's periodogram",
        :fft => "fast Fourier transform",
        :stft => "short-time Fourier transform",
        :mt => "multi-taper",
        :mw => "Morlet wavelet convolution",
        :gh => "Gaussian and Hilbert transform",
    )
    method_label = _method_label[method]
    ref_prefix = if ref === :abs
        "Absolute"
    elseif ref === :total
        "relative to total power"
    else
        "relative to $(replace(string(ref), "_" => " ")) power"
    end
    default_title =
        ref === :abs ?
        "Absolute PSD ($method_label)$ep_suffix" :
        "PSD ($method_label) $ref_prefix$ep_suffix"

    # common psd / psd_rel call arguments, varying only by method
    _common_kwargs = (
        fs = fs, db = db, method = method, w = w, demean = demean,
        wlen = wlen, woverlap = woverlap, nt = nt, ncyc = ncyc, gw = gw,
    )

    if ref === :abs
        p, f = _psd(signal; _common_kwargs...)
    elseif ref === :total
        p, f = _psd_rel(signal; _common_kwargs...)
    else
        p, f = _psd_rel(signal; flim = ref_band, _common_kwargs...)
    end

    _check_tuple(flim, (f[1], f[end]), "flim")

    title == "default" && (title = default_title)

    if type === :normal
        xlabel == "default" && (xlabel = "Frequency [Hz]")
        ylabel == "default" && (
            ylabel =
                ref !== :abs ?
                "Power ratio" :
                (db ? "Power [dB $units^2/Hz]" : "Power [$units^2/Hz]")
        )

        if length(ch) == 1
            fig = plot_psd(
                f,
                p;
                xlabel = xlabel,
                ylabel = ylabel,
                title = title,
                flim = flim,
                frq = frq,
            )
        else
            fig = plot_psd(
                f,
                p;
                xlabel = xlabel,
                ylabel = ylabel,
                clabels = clabels,
                title = title,
                flim = flim,
                frq = frq,
                avg = avg,
                ci95 = ci95,
                leg = leg,
                mono = mono,
                bad = obj.header.recording[:bad_channel][ch],
                exclude_bad = exclude_bad_channels,
            )
        end

        ch_locs && _ch_locs_inset!(
            fig, obj, ch,
            _trace_colors(length(ch); mono = mono, black = length(ch) == 1 || ci95);
            pos = ch_locs_pos,
        )

        # frequency and power under the mouse cursor
        if gui
            hover = if length(ch) == 1
                [clabels]
            else
                bad = obj.header.recording[:bad_channel][ch]
                _hover_names(
                    [b ? l * " (bad)" : l for (l, b) in zip(clabels, bad)];
                    avg = avg, ci95 = ci95,
                )
            end
            punits = ref !== :abs ? "" : db ? "dB $units^2/Hz" : "$units^2/Hz"
            _hover_readout!(fig, hover, punits; xunits = "Hz")
        end

    elseif type in [:w3d, :s3d]
        xlabel == "default" && (xlabel = "Frequency [Hz]")
        ylabel == "default" && (ylabel = "")
        zlabel == "default" &&
            (zlabel = db ? "Power [dB $units^2/Hz]" : "Power [$units^2/Hz]")
        return plot_psd_3d(
            f,
            p;
            clabels = clabels,
            xlabel  = xlabel,
            ylabel  = ylabel,
            zlabel  = zlabel,
            title   = title,
            flim    = flim,
            frq     = frq,
            cmap    = cmap,
            mono    = mono,
            variant = type === :w3d ? :w : :s,
        )

    elseif type === :topo
        xlabel == "default" && (xlabel = "Frequency [Hz]")
        ylabel == "default" &&
            (ylabel = db ? "Power [dB $units^2/Hz]" : "Power [$units^2/Hz]")
        # locations in the order of the channels (rows of the data)
        locs = _plot_obj_locs(obj, ch)
        ndims(p) == 1 && (p = reshape(p, 1, length(p)))
        fig = plot_psd_topo(
            locs,
            f,
            p;
            xlabel = xlabel,
            ylabel = ylabel,
            title  = title,
            flim   = flim,
            frq    = frq,
            cart   = cart,
            head   = head,
            gui    = gui,
        )
    end

    return fig
end
