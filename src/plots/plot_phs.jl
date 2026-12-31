export plot_phs
export plot_phs_3d
export plot_phs_topo

"""
    plot_phs(f, ph; <keyword arguments>)

Plot phase spectrum.

# Arguments

- `f::Vector{Float64}`: vector of frequency values in Hz
- `ph::Vector{Float64}`: vector of phase values in radians
- `flim::Tuple{Real, Real}=(f[1], f[end])`: frequency limits for the plots
- `xlabel::String=""`: x-axis label
- `ylabel::String=""`: y-axis label
- `title::String=""`: plot title
- `frq::Symbol=:lin`: frequency scaling (`:lin` for linear, `:log` for logarithmic)

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`plot_phs_3d()`, `plot_phs_topo()`, `phs()`
"""
function plot_phs(
    f::Vector{Float64},
    ph::Vector{Float64};
    flim::Tuple{Real, Real} = (f[1], f[end]),
    xlabel::String = "",
    ylabel::String = "",
    title::String = "",
    frq::Symbol = :lin,
)::GLMakie.Figure
    # validate
    length(ph) == length(f) || throw(
        ArgumentError("Length of powers vector must equal length of frequencies vector."),
    )
    _check_var(frq, [:lin, :log], "frq")
    _check_tuple(flim, extrema(f), "flim")

    return _plot_lines(
        f, ph;
        xlim = flim,
        xaxis = :frq,
        xscale = frq,
        xlabel = xlabel,
        ylabel = ylabel,
        title = title,
        wtitle = "plot_phs()",
    )
end

"""
    plot_phs(f, ph; <keyword arguments>)

Plot multi-channel phase spectrum with customizable visualization options.

# Arguments

- `f::Vector{Float64}`: vector of frequency values in Hz
- `ph::Matrix{Float64}`: matrix of phase values, shape (channels, frequencies)
- `clabels::Vector{String}=string.(1:size(ph, 1))`: channel labels
- `flim::Tuple{Real, Real}=(f[1], f[end])`: frequency limits for the plots
- `xlabel::String=""`: x-axis label
- `ylabel::String=""`: y-axis label
- `title::String=""`: plot title
- `mono::Bool=false`: if `true`, use a monochrome palette
- `frq::Symbol=:lin`: frequency scaling (`:lin` for linear, `:log` for logarithmic)
- `avg::Bool=false`: if `true`, plot averaged phs
- `ci95::Bool=false`: if `true`, plot mean and ±95% CI of averaged phss
- `leg::Bool=true`: if `true`, draw a legend with channel labels (outside the plot, on the right; not drawn if it does not fit: too many channels)

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`plot_phs_3d()`, `plot_phs_topo()`, `phs()`
"""
function plot_phs(
    f::Vector{Float64},
    ph::Matrix{Float64};
    clabels::Vector{String} = string.(1:size(ph, 1)),
    flim::Tuple{Real, Real} = (f[1], f[end]),
    xlabel::String = "",
    ylabel::String = "",
    title::String = "",
    mono::Bool = false,
    frq::Symbol = :lin,
    avg::Bool = false,
    ci95::Bool = false,
    leg::Bool = true,
)::GLMakie.Figure
    # validate
    size(ph, 2) == length(f) || throw(
        ArgumentError("Length of powers vector must equal length of frequencies vector."),
    )
    _check_var(frq, [:lin, :log], "frq")
    _check_tuple(flim, extrema(f), "flim")

    return _plot_lines(
        f, ph;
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
        wtitle = "plot_phs()",
    )
end

"""
    plot_phs_3d(f, ph; <keyword arguments>)

Plot a 3D representation of multi-channel phase spectrum.

The figure shown in an interactive window responds to the keyboard shortcuts of the 3D plots: `HOME` (initial view), `r` (right), `l` (left), `f` (front), `b` (back), `t` (top), `s` (save as PNG).

# Arguments

- `f::Vector{Float64}`: vector of frequency values in Hz
- `ph::Matrix{Float64}`: matrix of phase values, shape (channels, frequencies)
- `clabels::Vector{String}=string.(1:size(ph, 1))`: channel labels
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

`plot_phs()`, `plot_phs_topo()`, `phs()`
"""
function plot_phs_3d(
    f::Vector{Float64},
    ph::Matrix{Float64};
    clabels::Vector{String} = string.(1:size(ph, 1)),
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
    size(ph, 2) == length(f) || throw(
        ArgumentError("Length of powers vector must equal length of frequencies vector."),
    )
    _check_var(frq, [:lin, :log], "frq")
    _check_tuple(flim, extrema(f), "flim")

    return _plot_3d(
        f, ph;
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
        wtitle = "plot_phs_3d()",
    )
end

"""
    plot_phs_topo(locs, f, ph; <keyword arguments>)

Plot a topographical map of phase spectrum across channel locations.

# Arguments

- `locs::DataFrame`: channel location data
- `f::Vector{Float64}`: vector of frequency values in Hz
- `ph::Matrix{Float64}`: matrix of phase values, shape (channels, frequencies)
- `flim::Tuple{Real, Real}=(f[1], f[end])`: frequency limits for the plots
- `xlabel::String=""`: x-axis label
- `ylabel::String=""`: y-axis label
- `title::String=""`: plot title
- `frq::Symbol=:lin`: frequency scaling (`:lin` for linear, `:log` for logarithmic)
- `cart::Bool=false`: if `true`, use Cartesian coordinates, otherwise use polar coordinates
- `head::Bool=true`: if `true`, draw head outline
- `gui::Bool=true`: if `true`, keep window open and interactive

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true` (the figure is shown in the interactive window)

# See also

`plot_phs()`, `plot_phs_3d()`, `phs()`
"""
function plot_phs_topo(
    locs::DataFrame,
    f::Vector{Float64},
    ph::Matrix{Float64};
    flim::Tuple{Real, Real} = (f[1], f[end]),
    xlabel::String = "",
    ylabel::String = "",
    title::String = "",
    frq::Symbol = :lin,
    cart::Bool = false,
    head::Bool = true,
    gui::Bool = true,
)::Union{Nothing, GLMakie.Figure}
    # validate
    size(ph, 2) == length(f) || throw(
        ArgumentError("Length of powers vector must equal length of frequencies vector."),
    )
    _check_var(frq, [:lin, :log], "frq")
    _check_tuple(flim, extrema(f), "flim")
    locs = _topo_grid_locs(locs, size(ph, 1))

    # log-scaled frequency axis: 0 Hz cannot be shown
    flim = _log_flim(f, flim, frq)
    f1 = vsearch(flim[1], f)
    f2 = vsearch(flim[2], f)

    return _topo_grid(
        locs,
        (ax, idx) -> _topo_grid_lines!(ax, f[f1:f2], ph[idx, f1:f2]);
        full = idx -> begin
            fig = plot_phs(
                f[f1:f2], ph[idx, f1:f2];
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
        wtitle = "plot_phs_topo()",
    )
end

"""
    plot_phs(obj; <keyword arguments>)

Plot phase spectrum using various estimation methods with customizable visualization.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `seg::Tuple{Real, Real}=(0, 10)`: time segment to analyze (from, to) in seconds; default is 10 seconds or less if single epoch is shorter
- `ep::Int64=0`: epoch to display
- `ch::Union{String, Vector{String}, Regex}="all"`: channel name(s)
- `flim::Tuple{Real, Real}=(0, sr(obj) / 2)`: frequency limits for the plots
- `frq::Symbol=:lin`: frequency scaling (`:lin` for linear, `:log` for logarithmic)
- `xlabel::String="default"`: x-axis label, default is Frequency [Hz]
- `ylabel::String="default"`: y-axis label, default is Phase [rad]
- `zlabel::String="default"`: z-axis label for 3-d plots, default is Phase [rad]
- `title::String="default"`: plot title, default is phs [frequency limit: 0-128 Hz] [epoch: 1, time window: 0 ms:10 s]
- `cmap::Symbol=:darktest`: color map of the surface (`type = :s3d`)
- `mono::Bool=false`: if `true`, use a monochrome palette
- `type::Symbol=:normal`: plot type:
    - `:normal` single channel or butterfly for multichannel
    - `:w3d`: 3-d waterfall
    - `:s3d`: 3-d surface
    - `:topo`: topographical
- `cart::Bool=false`: if `true`, use Cartesian coordinates, otherwise use polar coordinates
- `head::Bool=true`: if `true`, draw head outline
- `leg::Bool=true`: if `true`, draw a legend with channel labels (outside the plot, on the right; not drawn if it does not fit: too many channels)
- `avg::Bool=false`: if `true`, plot averaged PSD
- `ci95::Bool=false`: if `true`, plot mean and ±95% CI of averaged PSDs
- `gui::Bool=true`: if `true`, the plot is interactive: frequency and phase under the mouse cursor (not for the 3D plots); the figure is returned, except for `type = :topo` (the window is kept open)
- `ch_locs::Bool=false`: if `true`, draw a head outline with the locations of the plotted channels in the colors of their traces (black for a single channel) next to the plot (only for `type = :normal`)
- `ch_locs_pos::Symbol=:outside`: position of the channel locations inset:
    - `:outside`: to the right of the plot
    - `:rt`, `:lt`, `:rb`, `:lb`: inside the plot, in the right-top, left-top, right-bottom or left-bottom corner

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` for `type = :topo` with `gui = true` (the figure is shown in the interactive window)

# See also

`plot_phs_3d()`, `plot_phs_topo()`, `phs()`
"""
function plot_phs(
    obj::NA.NEURO;
    seg::Tuple{Real, Real} = (0, 10),
    ep::Int64 = 0,
    ch::Union{String, Vector{String}, Regex} = "all",
    flim::Tuple{Real, Real} = (0, sr(obj) / 2),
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
)::Union{Nothing, GLMakie.Figure}
    _check_var(ch_locs_pos, [:outside, :rt, :lt, :rb, :lb], "ch_locs_pos")

    # validate
    _check_var(type, [:normal, :w3d, :s3d, :topo], "type")
    _check_var(frq, [:lin, :log], "frq")
    avg && ci95 && throw(ArgumentError("avg and ci95 cannot both be true."))

    # resolve channel names to integer indices
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))
    length(ch) == 1 && (ch = ch[1])

    # signal of the segment (continuous object) or the epoch
    signal, t, ep_suffix = _plot_obj_signal(obj, ch; seg = seg, ep = ep)

    # channel labels
    clabels = labels(obj)[ch]

    # calculate phs
    fs = sr(obj)
    phs_data = _phs(signal; fs = fs)
    ph, f = phs_data.ph, phs_data.f

    # frequency limits
    flim[2] > f[end] && (flim = (flim[1], f[end]))
    _check_tuple(flim, (f[1], f[end]), "flim")

    # factor out repeated title suffix pattern
    title == "default" && (title = "Phase spectrum$ep_suffix")

    if type === :normal
        xlabel == "default" && (xlabel = "Frequency [Hz]")
        ylabel == "default" && (ylabel = "Phase [rad]")
        if length(ch) == 1
            fig = plot_phs(
                f, ph;
                xlabel = xlabel,
                ylabel = ylabel,
                title = title,
                flim = flim,
                frq = frq,
            )
        else
            fig = plot_phs(
                f, ph;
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
            )
        end

        ch_locs && _ch_locs_inset!(
            fig, obj, ch,
            _trace_colors(length(ch); mono = mono, black = length(ch) == 1 || ci95);
            pos = ch_locs_pos,
        )

        # frequency and phase under the mouse cursor
        gui && _hover_readout!(
            fig,
            length(ch) == 1 ? [clabels] : _hover_names(clabels; avg = avg, ci95 = ci95),
            "rad"; xunits = "Hz",
        )

    elseif type in [:w3d, :s3d]
        ndims(ph) >= 2 ||
            throw(
                ArgumentError("For type=:$type plot the signal must contain ≥ 2 channels."),
            )
        xlabel == "default" && (xlabel = "Frequency [Hz]")
        ylabel == "default" && (ylabel = "")
        zlabel == "default" && (zlabel = "Phase [rad]")
        fig = plot_phs_3d(
            f, ph;
            clabels = clabels,
            xlabel = xlabel,
            ylabel = ylabel,
            zlabel = zlabel,
            title = title,
            flim = flim,
            frq = frq,
            cmap = cmap,
            mono = mono,
            variant = type === :w3d ? :w : :s,
        )

    elseif type === :topo
        xlabel == "default" && (xlabel = "Frequency [Hz]")
        ylabel == "default" && (ylabel = "Phase [rad]")
        # locations in the order of the channels (rows of the data)
        locs = _plot_obj_locs(obj, ch)
        ndims(ph) == 1 && (ph = reshape(ph, 1, length(ph)))
        fig = plot_phs_topo(
            locs, f, ph;
            xlabel = xlabel,
            ylabel = ylabel,
            title = title,
            flim = flim,
            frq = frq,
            cart = cart,
            head = head,
            gui = gui,
        )
    end

    return fig
end
