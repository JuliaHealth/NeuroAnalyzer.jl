# ------------------------------------------------------------------------------
# general plot types: the drawing shared by the plots of specific measures, which set the
# defaults (labels, ranges, color maps) and validate the data
#
# - `_plot_lines()`: values over x (e.g. frequency or time), one channel or several channels
#   (butterfly, average, 95% CI)
# - `_plot_3d()`: values over x of several channels as a 3D waterfall or surface
# - `_plot_tfmap()`: map of values over x and y (e.g. time-frequency), with a color bar
# - `_polar_axis()`, `_polar_rays!()`: phases as unit vectors (or vectors of given lengths)
# - `_topo_grid()` (plot_topo_grid.jl): small plots at the channel locations

# x-axis properties: `xaxis` is `:frq` (frequency ticks), `:time` (time ticks) or `:plain`;
# `xscale` is `:lin` or `:log`
function _x_axis_kwargs(xaxis::Symbol, xscale::Symbol)::NamedTuple
    _check_var(xaxis, [:frq, :time, :plain], "xaxis")
    _check_var(xscale, [:lin, :log], "xscale")
    xaxis === :frq && return _frq_axis_kwargs(xscale)
    s = xscale === :log ? log10 : identity
    xaxis === :time && return (; _TIME_AXIS_KWARGS..., xscale = s)
    return (; xscale = s)
end

# indices of the x-axis limits; a log axis cannot show x ≤ 0 (the lower limit is truncated)
function _xlim_idx(
    x::AbstractVector,
    xlim::Tuple{Real, Real},
    xscale::Symbol,
)::Tuple{Tuple{Real, Real}, Int64, Int64}
    _check_tuple(xlim, extrema(x), "xlim")
    xlim = _log_flim(x, xlim, xscale)
    return (xlim, vsearch(xlim[1], x), vsearch(xlim[2], x))
end

# axis of a line plot
function _lines_axis(
    fig::GLMakie.Figure;
    xlabel::String,
    ylabel::String,
    title::String,
    xaxis::Symbol,
    xscale::Symbol,
)::GLMakie.Axis
    ax = GLMakie.Axis(
        fig[1, 1];
        xlabel = xlabel,
        ylabel = ylabel,
        title = title,
        _x_axis_kwargs(xaxis, xscale)...,
        xautolimitmargin = (0, 0),
        yautolimitmargin = (0.1, 0.1),
        _AXIS_LOCK_KWARGS...,
    )
    GLMakie.autolimits!(ax)
    _style_axis!(ax)
    return ax
end

"""
    _plot_lines(x, y; <keyword arguments>)

Line plot of values over `x`.

# Arguments

- `x::AbstractVector`: x-axis values
- `y::AbstractVector`: values
- `xlim::Tuple{Real, Real}=(x[1], x[end])`: x-axis limits
- `xaxis::Symbol=:plain`: x-axis ticks: `:frq` (frequency), `:time` or `:plain`
- `xscale::Symbol=:lin`: x-axis scaling (`:lin` or `:log`)
- `ylim::Union{Nothing, Tuple{Real, Real}}=nothing`: y-axis limits (`nothing`: the range of the values)
- `xlabel::String=""`: x-axis label
- `ylabel::String=""`: y-axis label
- `title::String=""`: plot title
- `wtitle::String="plot()"`: window title

# Returns

- `GLMakie.Figure`: the plotted figure
"""
function _plot_lines(
    x::AbstractVector,
    y::AbstractVector;
    xlim::Tuple{Real, Real} = (x[1], x[end]),
    xaxis::Symbol = :plain,
    xscale::Symbol = :lin,
    ylim::Union{Nothing, Tuple{Real, Real}} = nothing,
    xlabel::String = "",
    ylabel::String = "",
    title::String = "",
    wtitle::String = "plot()",
)::GLMakie.Figure
    length(y) == length(x) || throw(
        ArgumentError("Length of values ($(length(y))) and length of x ($(length(x))) must be equal."),
    )
    xlim, i1, i2 = _xlim_idx(x, xlim, xscale)

    GLMakie.activate!(; title = wtitle)
    fig = GLMakie.Figure(; size = (900, 450))
    ax = _lines_axis(fig; xlabel, ylabel, title, xaxis, xscale)
    # the data range (a log axis would otherwise extend to the next tick decade)
    GLMakie.xlims!(ax, x[i1], x[i2])
    isnothing(ylim) || GLMakie.ylims!(ax, ylim)
    GLMakie.lines!(ax, x[i1:i2], y[i1:i2]; linewidth = 2, color = :black)

    return fig
end

"""
    _plot_lines(x, y; <keyword arguments>)

Line plot of values over `x` of several channels (butterfly plot), optionally with their average or their mean and 95% CI.

# Arguments

- `x::AbstractVector`: x-axis values
- `y::AbstractMatrix`: values, shape (channels, length of `x`)
- `clabels::Vector{String}=string.(1:size(y, 1))`: channel labels
- `xlim::Tuple{Real, Real}=(x[1], x[end])`: x-axis limits
- `xaxis::Symbol=:plain`: x-axis ticks: `:frq` (frequency), `:time` or `:plain`
- `xscale::Symbol=:lin`: x-axis scaling (`:lin` or `:log`)
- `xlabel::String=""`: x-axis label
- `ylabel::String=""`: y-axis label
- `title::String=""`: plot title
- `mono::Bool=false`: if `true`, use a monochrome palette
- `avg::Bool=false`: if `true`, draw the average of the channels
- `ci95::Bool=false`: if `true`, draw only the mean and ±95% CI of the channels
- `leg::Bool=true`: if `true`, draw a legend with channel labels (outside the plot, on the right; not drawn if it does not fit)
- `bad::AbstractVector{Bool}=falses(size(y, 1))`: bad channels, drawn in light gray with a dashed line and labeled "(bad)"
- `exclude_bad::Bool=false`: if `true`, the bad channels are not used for the average and the 95% CI
- `wtitle::String="plot()"`: window title

# Returns

- `GLMakie.Figure`: the plotted figure
"""
function _plot_lines(
    x::AbstractVector,
    y::AbstractMatrix;
    clabels::Vector{String} = string.(1:size(y, 1)),
    xlim::Tuple{Real, Real} = (x[1], x[end]),
    xaxis::Symbol = :plain,
    xscale::Symbol = :lin,
    xlabel::String = "",
    ylabel::String = "",
    title::String = "",
    mono::Bool = false,
    avg::Bool = false,
    ci95::Bool = false,
    leg::Bool = true,
    bad::AbstractVector{Bool} = falses(size(y, 1)),
    exclude_bad::Bool = false,
    wtitle::String = "plot()",
)::GLMakie.Figure
    # validate
    size(y, 2) == length(x) || throw(
        ArgumentError("Number of columns of values ($(size(y, 2))) and length of x ($(length(x))) must be equal."),
    )
    ch_n = size(y, 1)
    length(bad) == ch_n || throw(ArgumentError("Length of bad must match number of channels."))
    length(clabels) == ch_n ||
        throw(ArgumentError("Length of clabels must match number of channels."))
    avg && ci95 && throw(ArgumentError("avg and ci95 cannot both be true."))
    # channels used for the average and the 95% CI
    y_avg = exclude_bad && any(bad) ? y[.!bad, :] : y
    size(y_avg, 1) > 0 || throw(ArgumentError("All channels are bad."))
    xlim, i1, i2 = _xlim_idx(x, xlim, xscale)
    xr = x[i1:i2]

    GLMakie.activate!(; title = wtitle)
    fig = GLMakie.Figure(; size = (900, 450))
    ax = _lines_axis(fig; xlabel, ylabel, title, xaxis, xscale)
    # the data range (a log axis would otherwise extend to the next tick decade)
    GLMakie.xlims!(ax, x[i1], x[i2])

    if ci95
        # mean and 95% CI
        m = NeuroAnalyzer._msci95(y_avg[:, i1:i2])
        GLMakie.band!(ax, xr, m.ul, m.ll; alpha = 0.25, color = :grey, strokewidth = 0.5)
        GLMakie.lines!(ax, xr, m.sm; color = :black, linewidth = 2)
    else
        tcolors = _trace_colors(ch_n; mono = mono)
        for idx = 1:ch_n
            GLMakie.lines!(
                ax,
                xr,
                y[idx, i1:i2];
                color = bad[idx] ? :lightgray : tcolors[idx],
                linewidth = 2,
                linestyle = bad[idx] ? :dash : :solid,
                label = bad[idx] ? clabels[idx] * " (bad)" : clabels[idx],
            )
        end
        # average of the channels
        avg && GLMakie.lines!(
            ax, xr, vec(mean(y_avg[:, i1:i2]; dims = 1));
            linewidth = 4,
            color = :black,
        )
        # legend (outside the plot; not drawn if it does not fit)
        leg && _side_legend!(fig, ax)
    end

    return fig
end

"""
    _plot_3d(x, y; <keyword arguments>)

3D plot of values over `x` of several channels: waterfall (a line per channel) or surface.

The figure shown in an interactive window responds to the keyboard shortcuts of the 3D plots: `HOME` (initial view), `r` (right), `l` (left), `f` (front), `b` (back), `t` (top), `s` (save as PNG).

# Arguments

- `x::AbstractVector`: x-axis values
- `y::AbstractMatrix`: values, shape (channels, length of `x`)
- `clabels::Vector{String}=string.(1:size(y, 1))`: channel labels
- `xlim::Tuple{Real, Real}=(x[1], x[end])`: x-axis limits
- `xscale::Symbol=:lin`: x-axis scaling (`:lin` or `:log`; Makie 3D axes have no log scale, so log10-transformed values are plotted with ticks labeled in the original units; a lower limit ≤ 0 is truncated)
- `xlabel::String=""`: x-axis label
- `ylabel::String=""`: y-axis label
- `zlabel::String=""`: z-axis label
- `title::String=""`: plot title
- `cmap::Symbol=:darktest`: color map of the surface
- `mono::Bool=false`: if `true`, use a monochrome palette
- `variant::Symbol=:w`: `:w` (waterfall) or `:s` (surface)
- `wtitle::String="plot()"`: window title

# Returns

- `GLMakie.Figure`: the plotted figure
"""
function _plot_3d(
    x::AbstractVector,
    y::AbstractMatrix;
    clabels::Vector{String} = string.(1:size(y, 1)),
    xlim::Tuple{Real, Real} = (x[1], x[end]),
    xscale::Symbol = :lin,
    xlabel::String = "",
    ylabel::String = "",
    zlabel::String = "",
    title::String = "",
    cmap::Symbol = :darktest,
    mono::Bool = false,
    variant::Symbol = :w,
    wtitle::String = "plot()",
)::GLMakie.Figure
    # validate
    _check_var(variant, [:w, :s], "variant")
    size(y, 2) == length(x) || throw(
        ArgumentError("Number of columns of values ($(size(y, 2))) and length of x ($(length(x))) must be equal."),
    )
    ch_n = size(y, 1)
    xlim, i1, i2 = _xlim_idx(x, xlim, xscale)

    # Axis3 has no log scale: log10-transformed values with ticks labeled in the original units
    xscale === :log && x[i1] <= 0 && (i1 += 1)
    xv = xscale === :log ? log10.(x[i1:i2]) : x[i1:i2]
    xt = xscale === :log ? _log_freq_ticks(x[i1], x[i2]) : LinearTicks(15)
    yts = ch_n > 64 ? 5 : ch_n > 32 ? 2 : 1

    GLMakie.activate!(; title = wtitle)
    fig = GLMakie.Figure(; size = (900, 450))
    ax = GLMakie.Axis3(
        fig[1, 1];
        xlabel = xlabel,
        ylabel = ylabel,
        zlabel = zlabel,
        title = title,
        xticks = xt,
        yticks = (1:yts:ch_n, clabels[1:yts:end]),
        zoommode = :disable,
        xtranslationlock = true,
        ytranslationlock = true,
        ztranslationlock = true,
        aspect = (1, 1, 0.5),
        xautolimitmargin = (0, 0),
        yautolimitmargin = (0.1, 0.1),
        zautolimitmargin = (0, 0),
    )
    GLMakie.autolimits!(ax)
    _style_axis!(ax)

    if variant === :w
        tcolors = _trace_colors(ch_n; mono = mono)
        for idx = 1:ch_n
            GLMakie.lines!(
                ax,
                xv,
                fill(idx, length(xv)),
                y[idx, i1:i2];
                linewidth = 2,
                color = mono ? :black : tcolors[idx],
            )
        end
    else
        GLMakie.surface!(ax, xv, 1:ch_n, y[:, i1:i2]'; colormap = _palette(cmap; mono = mono))
    end

    # keyboard shortcuts: views and saving
    _view_keys!(fig, ax)

    return fig
end

"""
    _plot_tfmap(x, y, z; <keyword arguments>)

Map of values over `x` (e.g. time) and `y` (e.g. frequency), with a color bar.

# Arguments

- `x::AbstractVector`: x-axis values
- `y::AbstractVector`: y-axis values
- `z::AbstractMatrix`: values, shape (length of `y`, length of `x`)
- `ylim::Tuple{Real, Real}=(y[1], y[end])`: y-axis limits
- `yscale::Symbol=:lin`: y-axis scaling (`:lin` or `:log`, frequency ticks)
- `xlabel::String=""`: x-axis label
- `ylabel::String=""`: y-axis label
- `title::String=""`: plot title
- `cmap::Symbol=:darktest`: color map
- `mono::Bool=false`: if `true`, use a monochrome palette
- `crange::Union{Nothing, Tuple{Real, Real}}=nothing`: color range (`nothing`: the range of the values)
- `smooth::Bool=false`: if `true`, apply Gaussian blur smoothing
- `ks::Int64=3`: smoothing kernel size
- `cb::Bool=true`: if `true`, show color bar
- `cb_title::String=""`: color bar title
- `threshold::Union{Nothing, Real, Tuple{Real, Real}}=nothing`: draw only the values meeting the threshold (see `plot_spectrogram()`)
- `threshold_type::Symbol=:neq`: rule for thresholding
- `wtitle::String="plot()"`: window title

# Returns

- `GLMakie.Figure`: the plotted figure
"""
function _plot_tfmap(
    x::AbstractVector,
    y::AbstractVector,
    z::AbstractMatrix;
    ylim::Tuple{Real, Real} = (y[1], y[end]),
    yscale::Symbol = :lin,
    xlabel::String = "",
    ylabel::String = "",
    title::String = "",
    cmap::Symbol = :darktest,
    mono::Bool = false,
    crange::Union{Nothing, Tuple{Real, Real}} = nothing,
    smooth::Bool = false,
    ks::Int64 = 3,
    cb::Bool = true,
    cb_title::String = "",
    threshold::Union{Nothing, Real, Tuple{Real, Real}} = nothing,
    threshold_type::Symbol = :neq,
    wtitle::String = "plot()",
)::GLMakie.Figure
    # validate
    size(z, 2) == length(x) || throw(
        ArgumentError("Size of values ($(size(z, 2))) and length of x ($(length(x))) do not match."),
    )
    size(z, 1) == length(y) || throw(
        ArgumentError("Size of values ($(size(z, 1))) and length of y ($(length(y))) do not match."),
    )
    ks > 0 || throw(ArgumentError("ks must be ≥ 1."))
    _check_var(yscale, [:lin, :log], "yscale")
    _check_tuple(ylim, extrema(y), "ylim")

    pal = _palette(cmap; mono = mono)

    # apply Gaussian filter if requested
    smooth && (z = imfilter(z, Kernel.gaussian(ks)))

    # transpose for GLMakie heatmap (expects x columns, y rows)
    zt = Matrix(z')

    # log-scaled y axis: y ≤ 0 cannot be shown
    ylim = _log_flim(y, ylim, yscale)

    GLMakie.activate!(; title = wtitle)
    fig = GLMakie.Figure(; size = (1200, 800))
    ax = GLMakie.Axis(
        fig[1, 1];
        xlabel = xlabel,
        ylabel = ylabel,
        title = title,
        _TIME_AXIS_KWARGS...,
        _frq_axis_kwargs(yscale; axis = :y)...,
        xgridvisible = false,
        ygridvisible = false,
        xautolimitmargin = (0, 0),
        yautolimitmargin = (0, 0),
        _AXIS_LOCK_KWARGS...,
    )
    GLMakie.xlims!(ax, (x[1], x[end]))
    GLMakie.ylims!(ax, ylim)
    _style_axis!(ax)

    # thresholding: only the values meeting the threshold are drawn, in the color range of all values
    if !isnothing(threshold)
        _, bm = seg_extract(zt; threshold = threshold, threshold_type = threshold_type)
        isnothing(crange) && (crange = extrema(zt[.!isnan.(zt)]))
        zt[.!bm] .= NaN
    end
    hm = isnothing(crange) ? GLMakie.heatmap!(ax, x, y, zt; colormap = pal) :
         GLMakie.heatmap!(ax, x, y, zt; colormap = pal, colorrange = crange)

    # draw colorbar if requested
    cb && _colorbar!(fig[1, 2], hm; ax = ax, label = cb_title, labelsize = 16)

    return fig
end

# polar axis for phases (no radial ticks; zoom locked)
function _polar_axis(pos; title::String = "", rticks::Bool = false)::GLMakie.PolarAxis
    ax = GLMakie.PolarAxis(pos; title = title, thetazoomlock = true, rzoomlock = true)
    rticks || GLMakie.hiderdecorations!(ax)
    return ax
end

# phases `ph` (radians) as vectors from the origin of lengths `r` (unit vectors by default),
# drawn as one plot
function _polar_rays!(
    ax::GLMakie.PolarAxis,
    ph::AbstractVector;
    r::Union{Real, AbstractVector} = 1,
    color = :black,
    linewidth::Real = 0.5,
)
    n = length(ph)
    rv = r isa Real ? fill(Float64(r), n) : r
    length(rv) == n ||
        throw(ArgumentError("Length of r ($(length(rv))) and length of phases ($n) must be equal."))
    return GLMakie.lines!(
        ax,
        vec(vcat(zeros(n)', ph', fill(NaN, n)')),
        vec(vcat(zeros(n)', rv', fill(NaN, n)'));
        color = color,
        linewidth = linewidth,
    )
end
