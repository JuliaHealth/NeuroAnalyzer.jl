# ------------------------------------------------------------------------------
# general plot types: the drawing shared by the plots of specific measures, which set the
# defaults (labels, ranges, color maps) and validate the data
#
# - `_plot_lines()`: values over x (e.g. frequency or time), one channel or several channels
#   (butterfly, average, 95% CI)
# - `_plot_3d()`: values over x of several channels as a 3D waterfall or surface
# - `_plot_tfmap()`: map of values over x and y (e.g. time-frequency), with a color bar
# - `_group_lines!()`: grand averages of groups over x (mean and band), into an axis
# - `_sig_bars!()`: bars over significant points, into an axis
# - `_tfmap_axis()`, `_tfmap!()`, `_mask_contour!()`: a map and its significant regions, into
#   an axis (several maps in one figure)
# - `_coi_shade!()`: cone of influence of a wavelet map (regions affected by edge effects)
# - `_polar_axis()`, `_polar_rays!()`: phases as unit vectors (or vectors of given lengths)
# - `_polar_profile!()`: closed profile of values over phases (e.g. amplitude over phase bins)
# - `_phase_axis()`, `_phase_bars!()`: values over phase bins as bars (phase in degrees)
# - `_topo_grid()` (plot_topo_grid.jl): small plots at the channel locations
# - `_plot_group_topo()` (plot_topo_grid.jl): grand averages of groups at the channel locations
# - `_mask_segments!()`: marked (e.g. significant) segments of lines, into an axis
# - `_plot_events()`: events over x (e.g. time) in rows, with their durations
# - `_plot_wave_measures()`: waveforms in small plots with their measurement window and measured
#   points
# - `_topo_windows()`, `_plot_topo_series()`: rows of small topographical maps (e.g. time windows or frequency
#   bands), with significant channels marked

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

# axis of a line plot (at `fig[1, 1]` or at a grid position); `kwargs` are passed to the axis
_lines_axis(fig::GLMakie.Figure; kwargs...)::GLMakie.Axis =
    _lines_axis(fig[1, 1]; kwargs...)
function _lines_axis(
    pos::GLMakie.GridPosition;
    xlabel::String,
    ylabel::String,
    title::String,
    xaxis::Symbol,
    xscale::Symbol,
    kwargs...,
)::GLMakie.Axis
    ax = GLMakie.Axis(
        pos;
        xlabel = xlabel,
        ylabel = ylabel,
        title = title,
        _x_axis_kwargs(xaxis, xscale)...,
        _VALUE_AXIS_KWARGS...,
        xautolimitmargin = (0, 0),
        yautolimitmargin = (0.1, 0.1),
        _AXIS_LOCK_KWARGS...,
        kwargs...,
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
        ArgumentError(
            "Length of values ($(length(y))) and length of x ($(length(x))) must be equal.",
        ),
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
        ArgumentError(
            "Number of columns of values ($(size(y, 2))) and length of x ($(length(x))) must be equal.",
        ),
    )
    ch_n = size(y, 1)
    length(bad) == ch_n ||
        throw(ArgumentError("Length of bad must match number of channels."))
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
        m = NA._msci95(y_avg[:, i1:i2])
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
        ArgumentError(
            "Number of columns of values ($(size(y, 2))) and length of x ($(length(x))) must be equal.",
        ),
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
        GLMakie.surface!(
            ax,
            xv,
            1:ch_n,
            y[:, i1:i2]';
            colormap = _palette(cmap; mono = mono),
        )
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
- `coi::Union{Nothing, AbstractVector}=nothing`: cone of influence for each `y` value (in the units of `x`); if given, the regions closer than `coi` to the beginning or the end of the x axis are shaded
- `mask::Union{Nothing, AbstractMatrix{Bool}}=nothing`: points to outline (e.g. significant points), shape as `z`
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
    coi::Union{Nothing, AbstractVector} = nothing,
    mask::Union{Nothing, AbstractMatrix{Bool}} = nothing,
    wtitle::String = "plot()",
)::GLMakie.Figure
    # validate
    isnothing(mask) || size(mask) == size(z) ||
        throw(
            ArgumentError(
                "Size of mask $(size(mask)) and size of values $(size(z)) do not match.",
            ),
        )
    isnothing(coi) || length(coi) == length(y) ||
        throw(
            ArgumentError(
                "Length of coi ($(length(coi))) and length of y ($(length(y))) do not match.",
            ),
        )
    size(z, 2) == length(x) || throw(
        ArgumentError(
            "Size of values ($(size(z, 2))) and length of x ($(length(x))) do not match.",
        ),
    )
    size(z, 1) == length(y) || throw(
        ArgumentError(
            "Size of values ($(size(z, 1))) and length of y ($(length(y))) do not match.",
        ),
    )
    ks > 0 || throw(ArgumentError("ks must be ≥ 1."))
    _check_var(yscale, [:lin, :log], "yscale")
    _check_tuple(ylim, extrema(y), "ylim")

    pal = _palette(cmap; mono = mono)

    # log-scaled y axis: rows with y ≤ 0 (e.g. the 0 Hz bin) cannot be drawn (the heatmap
    # cells would extend below 0)
    if yscale === :log
        yi = findall(>(0), y)
        isempty(yi) && throw(ArgumentError("No positive y values for the log scale."))
        y = y[yi]
        z = z[yi, :]
        isnothing(coi) || (coi = coi[yi])
        isnothing(mask) || (mask = mask[yi, :])
    end

    # apply Gaussian filter if requested
    smooth && (z = imfilter(z, Kernel.gaussian(ks)))

    # transpose for GLMakie heatmap (expects x columns, y rows)
    zt = Matrix(z')

    # log-scaled y axis: y ≤ 0 cannot be shown
    ylim = _log_flim(y, ylim, yscale)

    GLMakie.activate!(; title = wtitle)
    fig = GLMakie.Figure(; size = (1200, 800))
    ax = _tfmap_axis(fig[1, 1]; xlabel, ylabel, title, yscale)
    GLMakie.xlims!(ax, (x[1], x[end]))
    GLMakie.ylims!(ax, ylim)

    # thresholding: only the values meeting the threshold are drawn, in the color range of all values
    if !isnothing(threshold)
        _, bm = seg_extract(zt; threshold = threshold, threshold_type = threshold_type)
        isnothing(crange) && (crange = extrema(zt[.!isnan.(zt)]))
        zt[.!bm] .= NaN
    end
    hm = _tfmap!(ax, x, y, zt; cmap, mono, crange)

    # outline the masked points
    isnothing(mask) || _mask_contour!(ax, x, y, Matrix(mask'))

    # shade the values affected by edge effects
    isnothing(coi) || _coi_shade!(ax, x, y, coi; ylim = ylim)

    # draw colorbar if requested
    cb && _colorbar!(fig[1, 2], hm; ax = ax, label = cb_title, labelsize = 16)

    return fig
end

# shade the cone of influence in the time (x) × frequency (y) axis `ax`: the points closer
# than `coi` (one value per frequency, in the units of `x`) to the beginning or the end of
# the time axis; the shaded region follows the cells of the heatmap (edges halfway between
# the `y` values) within `ylim`
function _coi_shade!(
    ax::GLMakie.Axis,
    x::AbstractVector,
    y::AbstractVector,
    coi::AbstractVector;
    ylim::Tuple{Real, Real} = extrema(y),
    color = (:white, 0.5),
    linecolor = :black,
)
    length(y) < 2 && return nothing
    o = sortperm(y)
    ys = Float64.(y[o])
    cs = Float64.(coi[o])
    # cell edges of the heatmap rows
    mid = (ys[1:(end - 1)] .+ ys[2:end]) ./ 2
    lo = vcat(ys[1] - (ys[2] - ys[1]) / 2, mid)
    hi = vcat(mid, ys[end] + (ys[end] - ys[end - 1]) / 2)
    # rows within the y-axis limits, clipped to them
    idx = findall(i -> hi[i] > ylim[1] && lo[i] < ylim[2], eachindex(ys))
    isempty(idx) && return nothing
    lo = clamp.(lo[idx], ylim[1], ylim[2])
    hi = clamp.(hi[idx], ylim[1], ylim[2])
    # the shaded regions cannot be wider than the time axis
    w = min.(cs[idx], x[end] - x[1])
    for (edge, xb) in ((x[1], x[1] .+ w), (x[end], x[end] .- w))
        # staircase boundary: the COI of each row over its cell
        bx = vec(permutedims(hcat(xb, xb)))
        by = vec(permutedims(hcat(lo, hi)))
        pts = vcat(
            GLMakie.Point2f.(bx, by),
            GLMakie.Point2f[(edge, by[end]), (edge, by[1])],
        )
        GLMakie.poly!(ax, pts; color = color, strokewidth = 0)
        GLMakie.lines!(ax, bx, by; color = linecolor, linestyle = :dash, linewidth = 1)
    end
    return nothing
end

# axis of a map over time (x) and frequency (y) at the grid position `pos`; `kwargs` are
# passed to the axis
function _tfmap_axis(
    pos::GLMakie.GridPosition;
    xlabel::String = "",
    ylabel::String = "",
    title::String = "",
    yscale::Symbol = :lin,
    kwargs...,
)::GLMakie.Axis
    ax = GLMakie.Axis(
        pos;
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
        kwargs...,
    )
    _style_axis!(ax)
    return ax
end

# map of the values `z` (shape: length of `x` × length of `y`) in the axis `ax`; points with
# `NaN` are drawn in `nan_color`; returns the heatmap (for the color bar)
function _tfmap!(
    ax::GLMakie.Axis,
    x::AbstractVector,
    y::AbstractVector,
    z::AbstractMatrix;
    cmap::Symbol = :darktest,
    mono::Bool = false,
    crange::Union{Nothing, Tuple{Real, Real}} = nothing,
    nan_color = :transparent,
)
    pal = _palette(cmap; mono = mono)
    isnothing(crange) &&
        return GLMakie.heatmap!(ax, x, y, z; colormap = pal, nan_color = nan_color)
    return GLMakie.heatmap!(ax, x, y, z; colormap = pal, colorrange = crange,
        nan_color = nan_color)
end

# outline of the regions of the map in the axis `ax` where the mask `M` (length of `x` ×
# length of `y`) is `true`: along the edges of the cells of the heatmap
function _mask_contour!(
    ax::GLMakie.Axis,
    x::AbstractVector,
    y::AbstractVector,
    M::AbstractMatrix{Bool};
    color = :black,
    linewidth::Real = 1.5,
)
    any(M) || return nothing
    return GLMakie.linesegments!(ax, _mask_edges(x, y, M); color = color,
        linewidth = linewidth, linecap = :square)
end

# edges between the cells of the mask `M` (x × y) that are `true` and `false` (or outside the
# map): pairs of points; the cells end halfway between the points, as those of a heatmap
function _mask_edges(
    x::AbstractVector, y::AbstractVector, M::AbstractMatrix{Bool},
)::Vector{GLMakie.Point2f}
    function edges(v)
        length(v) > 1 || return [v[1] - 0.5, v[1] + 0.5]
        mid = (v[1:(end - 1)] .+ v[2:end]) ./ 2
        return [2 * v[1] - mid[1]; mid; 2 * v[end] - mid[end]]
    end
    ex, ey = edges(x), edges(y)
    nx, ny = size(M)
    on(i, j) = 1 <= i <= nx && 1 <= j <= ny && M[i, j]
    pts = GLMakie.Point2f[]
    # vertical edges, then horizontal ones: each straight run is one segment
    for i = 1:(nx + 1)
        j = 1
        while j <= ny
            k = j
            while k <= ny && on(i - 1, k) != on(i, k)
                k += 1
            end
            k > j && push!(pts, (ex[i], ey[j]), (ex[i], ey[k]))
            j = k + (k == j)
        end
    end
    for j = 1:(ny + 1)
        i = 1
        while i <= nx
            k = i
            while k <= nx && on(k, j - 1) != on(k, j)
                k += 1
            end
            k > i && push!(pts, (ex[i], ey[j]), (ex[k], ey[j]))
            i = k + (k == i)
        end
    end
    return pts
end

# edges of the cells of the points `x` (half a step around the first and last point)
function _cell_lims(x::AbstractVector)::Tuple{Float64, Float64}
    d = length(x) > 1 ? (x[2] - x[1]) / 2 : 0.5
    return (x[1] - d, x[end] + d)
end

# as above, points that are windows with the limits `w` (empty: points)
_cell_lims(x::AbstractVector, w::AbstractVector)::Tuple{Float64, Float64} =
    isempty(w) ? _cell_lims(x) : (minimum(first, w), maximum(last, w))

# half of the distance of the points `x` (windows `w`: 0, their limits are known)
_cell_half(x::AbstractVector, w::AbstractVector)::Float64 =
    !isempty(w) ? 0.0 : length(x) > 1 ? (x[2] - x[1]) / 2 : 0.5

# categorical palette: the 7 colors of Wong (2011) and 5 more, as different from them and from each
# other (also in color blindness) as these 7; not similar to black (difference of groups), light
# gray (bad channels) and red (significant points)
const _GROUP_PALETTE = [
    GLMakie.Makie.wong_colors()
    GLMakie.to_color.([
        "#224433", "#332288", "#665566", "#8844FF", "#778822",
    ])
]

# the most groups drawn over each other: each one has its own color
const _MAX_GROUPS = length(_GROUP_PALETTE)

function _check_groups(n::Int64, name::String)::Nothing
    n <= _MAX_GROUPS || throw(
        ArgumentError(
            "At most $_MAX_GROUPS $name can be plotted ($n selected), select fewer.",
        ),
    )
    return nothing
end

# colors of groups: the categorical palette (repeated for > 12 groups), or gray levels (`mono`)
_group_colors(n::Int64; mono::Bool = false)::Vector =
    mono ? _trace_colors(n; mono = true) :
    _GROUP_PALETTE[mod1.(1:n, length(_GROUP_PALETTE))]

"""
    _group_lines!(ax, x, ga; <keyword arguments>)

Grand averages of several groups over `x` in the axis `ax`: the means with their bands (e.g. 95% CI), optionally the values of the subjects behind them and the difference of two groups (dashed, black).

# Arguments

- `ax::GLMakie.Axis`
- `x::AbstractVector`: x-axis values
- `ga::AbstractVector`: grand average of each group: named tuple with the fields `m` (mean), `ll`, `ul` (band limits) and `n` (number of subjects or epochs; 0: not known)
- `labels::Vector{String}`: group names (legend: name and `n`, if known)
- `colors::AbstractVector=_group_colors(length(ga))`: group colors
- `band::Bool=true`: if `true`, draw the bands
- `subjects::Union{Nothing, AbstractVector}=nothing`: values of the subjects of each group, shape (subject, length of `x`), drawn thin and light
- `gd::Union{Nothing, NamedTuple}=nothing`: difference of two groups (`m`, `ll`, `ul`)
- `gd_label::String=""`: legend label of the difference
- `lw::Real=2`: line width of the means

# Returns

- `Vector{Float64}`: the finite y values drawn (e.g. for the axis limits)
"""
function _group_lines!(
    ax::GLMakie.Axis,
    x::AbstractVector,
    ga::AbstractVector;
    labels::Vector{String},
    colors::AbstractVector = _group_colors(length(ga)),
    band::Bool = true,
    subjects::Union{Nothing, AbstractVector} = nothing,
    gd::Union{Nothing, NamedTuple} = nothing,
    gd_label::String = "",
    lw::Real = 2,
)::Vector{Float64}
    length(labels) == length(ga) == length(colors) ||
        throw(ArgumentError("labels, colors and ga must have the same length."))
    ys = Float64[]
    # subjects behind the grand averages
    if !isnothing(subjects)
        for (l, s) in enumerate(subjects), k in axes(s, 1)
            all(isnan, @view(s[k, :])) && continue
            GLMakie.lines!(ax, x, s[k, :]; color = (colors[l], 0.25), linewidth = 0.75)
            append!(ys, @view(s[k, :]))
        end
    end
    # bands, then the means
    if band
        for (l, g) in enumerate(ga)
            GLMakie.band!(ax, x, g.ll, g.ul; color = (colors[l], 0.2))
            append!(ys, g.ll, g.ul)
        end
        if !isnothing(gd)
            GLMakie.band!(ax, x, gd.ll, gd.ul; color = (:black, 0.12))
            append!(ys, gd.ll, gd.ul)
        end
    end
    for (l, g) in enumerate(ga)
        GLMakie.lines!(ax, x, g.m; color = colors[l], linewidth = lw,
            label = _group_label(labels[l], g.n))
        append!(ys, g.m)
    end
    if !isnothing(gd)
        GLMakie.lines!(ax, x, gd.m; color = :black, linewidth = lw, linestyle = :dash,
            label = gd_label)
        append!(ys, gd.m)
    end
    return Base.filter(isfinite, ys)
end

# legend label of a group: its name and the number of subjects or epochs (0: not known)
_group_label(label::String, n::Int64)::String = n > 0 ? "$label (n = $n)" : label

# bars at the height `y` over the significant points (`true` in `sig`) of the axis `x`; returns the
# number of the bars
function _sig_bars!(
    ax::GLMakie.Axis,
    x::AbstractVector,
    sig::AbstractVector{Bool},
    y::Real;
    mono::Bool = false,
    lw::Real = 6,
)::Int64
    dx = length(x) > 1 ? (x[2] - x[1]) / 2 : 0.0
    runs = _true_runs(sig)
    for (r, (a, b)) in enumerate(runs)
        GLMakie.lines!(
            ax, [x[a] - dx, x[b] + dx], [y, y];
            color = mono ? :black : :red, linewidth = lw, linecap = :butt,
            label = r == 1 ? "significant" : nothing,
        )
    end
    return length(runs)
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
        throw(
            ArgumentError(
                "Length of r ($(length(rv))) and length of phases ($n) must be equal.",
            ),
        )
    return GLMakie.lines!(
        ax,
        vec(vcat(zeros(n)', ph', fill(NaN, n)')),
        vec(vcat(zeros(n)', rv', fill(NaN, n)'));
        color = color,
        linewidth = linewidth,
    )
end

# closed profile of the values `r` over the phases `θ` (radians), e.g. the amplitude in
# phase bins
function _polar_profile!(
    ax::GLMakie.PolarAxis,
    θ::AbstractVector,
    r::AbstractVector;
    color = :black,
    linewidth::Real = 1.5,
)
    length(θ) == length(r) ||
        throw(
            ArgumentError(
                "Length of r ($(length(r))) and length of phases ($(length(θ))) must be equal.",
            ),
        )
    return GLMakie.lines!(ax, [θ; θ[1]], [r; r[1]]; color = color, linewidth = linewidth)
end

# axis of values over phase: x axis -180° to 180°
function _phase_axis(
    pos;
    xlabel::String = "Phase [°]",
    ylabel::String = "",
    title::String = "",
)::GLMakie.Axis
    ax = GLMakie.Axis(
        pos;
        xlabel = xlabel,
        ylabel = ylabel,
        title = title,
        xticks = -180:90:180,
        _AXIS_LOCK_KWARGS...,
    )
    _style_axis!(ax)
    GLMakie.xlims!(ax, -180, 180)
    return ax
end

# values `v` over the phase bins with centers `bins` (radians) as bars; `ref`: a reference
# level drawn as a dashed line (e.g. the uniform distribution)
function _phase_bars!(
    ax::GLMakie.Axis,
    bins::AbstractVector,
    v::AbstractVector;
    color = :lightblue,
    ref::Union{Nothing, Real} = nothing,
)
    length(bins) == length(v) ||
        throw(
            ArgumentError(
                "Length of v ($(length(v))) and number of bins ($(length(bins))) must be equal.",
            ),
        )
    GLMakie.barplot!(
        ax, rad2deg.(bins), v;
        width = 360 / length(bins), gap = 0.05, color = color,
        strokecolor = :black, strokewidth = 0.5,
    )
    isnothing(ref) || GLMakie.hlines!(ax, [ref]; color = :black, linestyle = :dash)
    GLMakie.ylims!(ax, 0, nothing)
    return nothing
end

"""
    _topo_windows(x; <keyword arguments>)

Windows of a topographic series over the points `x` (e.g. time points or frequencies): the given `windows` or consecutive windows of `width` in `lim`.

# Arguments

- `x::AbstractVector`: points
- `windows::Union{Nothing, Vector{<:Tuple{Real, Real}}}=nothing`: windows; `nothing`: consecutive windows of `width` in `lim`
- `width::Union{Nothing, Real}=nothing`: width of the consecutive windows; `nothing`: 1/6 of `lim`
- `lim::Union{Nothing, Tuple{Real, Real}}=nothing`: range of the consecutive windows; `nothing`: `dlim`
- `dlim::Tuple{Real, Real}=(x[1], x[end])`: default range

# Returns

- `windows::Vector{Tuple{Float64, Float64}}`: windows
- `pts::Vector{Vector{Int64}}`: indices of the points of each window: a ≤ x < b (the last point of `x` belongs to the window ending at it)
"""
function _topo_windows(
    x::AbstractVector;
    windows::Union{Nothing, Vector{<:Tuple{Real, Real}}} = nothing,
    width::Union{Nothing, Real} = nothing,
    lim::Union{Nothing, Tuple{Real, Real}} = nothing,
    dlim::Tuple{Real, Real} = (x[1], x[end]),
)::Tuple{Vector{Tuple{Float64, Float64}}, Vector{Vector{Int64}}}
    if isnothing(windows)
        isnothing(lim) && (lim = dlim)
        lim[1] < lim[2] || throw(ArgumentError("lim[1] must be < lim[2]."))
        w = isnothing(width) ? (lim[2] - lim[1]) / 6 : width
        w > 0 || throw(ArgumentError("width must be > 0."))
        nw = ceil(Int64, (lim[2] - lim[1]) / w - 1e-9)
        windows = [(lim[1] + (i - 1) * w, min(lim[1] + i * w, lim[2])) for i = 1:nw]
    else
        isnothing(width) && isnothing(lim) ||
            throw(ArgumentError("width and lim are used only without windows."))
        isempty(windows) && throw(ArgumentError("windows must not be empty."))
    end
    pts = map(windows) do (a, b)
        a < b || throw(ArgumentError("Window ($a, $b): start must be < end."))
        p = findall(v -> a <= v < b || (v == b && v == x[end]), x)
        p = isempty(p) && b == x[end] ? [lastindex(x)] : p
        isempty(p) && throw(ArgumentError("Window ($a, $b) contains no points."))
        return p
    end
    return [(Float64(a), Float64(b)) for (a, b) in windows], pts
end

# thick segments of the lines `y` (channels × length of `x`) where `mask` is `true` (e.g.
# significant points), in the axis `ax`
function _mask_segments!(
    ax::GLMakie.Axis,
    x::AbstractVector,
    y::AbstractMatrix,
    mask::AbstractMatrix{Bool};
    colors::AbstractVector,
    linewidth::Real = 5,
)::Nothing
    size(mask) == size(y) ||
        throw(
            ArgumentError(
                "Size of mask $(size(mask)) and size of values $(size(y)) do not match.",
            ),
        )
    for k in axes(y, 1)
        any(@view mask[k, :]) || continue
        GLMakie.lines!(ax, x, [mask[k, i] ? y[k, i] : NaN for i in axes(y, 2)];
            color = colors[k], linewidth = linewidth)
    end
    return nothing
end

"""
    _plot_topo_series(rows, wlabels, locs; <keyword arguments>)

Topographic series: rows of small topographical maps (one map per window, e.g. a time window or a frequency band), each row with its name on the left and its color bar on the right. Channels without a finite value are not drawn; a map needs at least 3 channels. The electrodes are drawn as small dots, the significant channels (`sig`) as large white circles.

# Arguments

- `rows::AbstractVector`: rows of maps: tuples `(name, values, crange, label)`: row name, values (shape: channel × window), color range and color bar label
- `wlabels::Vector{String}`: labels of the windows (titles of the maps of the first row)
- `locs::DataFrame`: locations of the channels (the rows of the values), see `_locs_unit()`
- `sig::Vector{Vector{Int64}}=[Int64[] for _ in wlabels]`: significant channels (rows of the values) of each window
- `title::String=""`: plot title
- `cmap::Symbol=:bluesreds`: color map
- `mono::Bool=false`: if `true`, use a monochrome palette
- `wtitle::String="plot()"`: window title

# Returns

- `GLMakie.Figure`: the plotted figure
"""
function _plot_topo_series(
    rows::AbstractVector,
    wlabels::Vector{String},
    locs::DataFrame;
    sig::Vector{Vector{Int64}} = [Int64[] for _ in wlabels],
    title::String = "",
    cmap::Symbol = :bluesreds,
    mono::Bool = false,
    wtitle::String = "plot()",
)::GLMakie.Figure
    nw = length(wlabels)
    nw >= 1 || throw(ArgumentError("At least 1 window is needed."))
    length(sig) == nw ||
        throw(ArgumentError("Length of sig must match the number of windows."))
    for (_, v, _, _) in rows
        size(v) == (DataFrames.nrow(locs), nw) || throw(
            ArgumentError(
                "Values must have the shape (channels, windows) = ($(DataFrames.nrow(locs)), $nw).",
            ),
        )
    end

    GLMakie.activate!(; title = wtitle)
    # map size [px]
    ms = 130
    nr = length(rows)
    fig = GLMakie.Figure(; size = (140 + nw * (ms + 10) + 90, 60 + nr * (ms + 30)))
    isempty(title) || GLMakie.Label(
        fig[0, 1:(nw + 2)],
        title;
        fontsize = 16,
        font = :bold,
        tellwidth = false,
    )
    for (r, (name, v, crange, u)) in enumerate(rows)
        GLMakie.Label(fig[r, 1], name; fontsize = 12, rotation = 0, tellheight = false,
            halign = :right, justification = :right)
        row_axs = GLMakie.Axis[]
        for w = 1:nw
            ok = findall(isfinite, @view v[:, w])
            ax = GLMakie.Axis(
                fig[r, w + 1];
                width = ms,
                height = ms,
                aspect = DataAspect(),
                title = r == 1 ? wlabels[w] : "",
                titlesize = 11,
                titlegap = 2,
                titlefont = :regular,
                backgroundcolor = :transparent,
                _AXIS_LOCK_KWARGS...,
            )
            push!(row_axs, ax)
            hidedecorations!(ax)
            hidespines!(ax)
            length(ok) >= 3 || continue
            pl = plot_topo(
                v[ok, w];
                locs = locs[ok, :],
                cb = false,
                ps = :m,
                nmethod = :none,
                crange = crange,
                cmap = cmap,
                mono = mono,
                slabels = false,
                smarkers = false,
            )
            img = _figure_image(pl)
            GLMakie.image!(ax, rotr90(img))
            # electrodes drawn here (markers of plot_topo would be too small in the series):
            # significant channels as large white circles
            ex, ey = _topo_image_xy(pl, img, locs)
            sw = intersect(sig[w], ok)
            ns = setdiff(ok, sw)
            GLMakie.scatter!(ax, ex[ns], ey[ns]; markersize = 3, color = :black)
            isempty(sw) || GLMakie.scatter!(
                ax, ex[sw], ey[sw];
                markersize = 8, color = :white, strokecolor = :black, strokewidth = 1.25,
            )
        end
        # (height: the head circle in the images of the maps)
        _colorbar!(
            fig[r, nw + 2];
            ax = row_axs,
            n = 3,
            colormap = _palette(cmap; mono = mono),
            limits = crange,
            label = u,
            labelsize = 10,
            ticklabelsize = 9,
            height = round(Int64, 0.8 * ms),
            width = 8,
        )
    end
    GLMakie.colgap!(fig.layout, 8)
    GLMakie.rowgap!(fig.layout, 8)
    resize_to_layout!(fig)

    return fig
end

# positions of the channels `locs` (unit sphere, polar projection as in plot_topo()) in the
# image `img` of the topographical map `pl` (pixels from the bottom-left corner)
function _topo_image_xy(pl::GLMakie.Figure, img::AbstractMatrix, locs::DataFrame)
    ax = only(Base.filter(c -> c isa GLMakie.Axis, pl.content))
    vp = ax.scene.viewport[]
    lim = ax.finallimits[]
    sc = size(img, 2) / pl.scene.viewport[].widths[1]
    xy = [pol2cart(r, t) for (r, t) in zip(locs.loc_radius, locs.loc_theta)]
    px = [
        sc * (vp.origin[1] + (p[1] - lim.origin[1]) / lim.widths[1] * vp.widths[1]) for
        p in xy
    ]
    py = [
        sc * (vp.origin[2] + (p[2] - lim.origin[2]) / lim.widths[2] * vp.widths[2]) for
        p in xy
    ]
    return px, py
end

# largest number of rows of `_plot_events()`
const _EVENT_ROWS_MAX = 40

"""
    _plot_events(x, len, rows; <keyword arguments>)

Events over `x` in rows: the start of each event is drawn as a vertical line, its length as a bar. The label of each row has the number of its events. If there are more than $(_EVENT_ROWS_MAX) rows, only the rows with the largest numbers of events are drawn (with a warning).

# Arguments

- `x::AbstractVector`: starts of the events
- `len::AbstractVector`: lengths of the events (`0`: no bar)
- `rows::Vector{String}`: row of each event
- `rlabels::Vector{String}=unique(rows)`: rows, from the top
- `groups::Vector{String}=fill("", length(x))`: group of each event (colors)
- `glabels::Vector{String}=unique(groups)`: groups, in the order of the colors
- `colors::AbstractVector=_group_colors(length(glabels))`: colors of the groups
- `xlim::Tuple{Real, Real}=(minimum(x), maximum(x .+ len))`: x-axis limits
- `xaxis::Symbol=:plain`: x-axis ticks: `:frq` (frequency), `:time` or `:plain`
- `xlabel::String=""`: x-axis label
- `ylabel::String=""`: y-axis label
- `title::String=""`: plot title
- `leg::Bool=true`: if `true`, draw a legend of the groups (if there are several)
- `wtitle::String="plot()"`: window title

# Returns

- `GLMakie.Figure`: the plotted figure
"""
function _plot_events(
    x::AbstractVector,
    len::AbstractVector,
    rows::Vector{String};
    rlabels::Vector{String} = unique(rows),
    groups::Vector{String} = fill("", length(x)),
    glabels::Vector{String} = unique(groups),
    colors::AbstractVector = _group_colors(length(glabels)),
    xlim::Tuple{Real, Real} = (minimum(x), maximum(x .+ len)),
    xaxis::Symbol = :plain,
    xlabel::String = "",
    ylabel::String = "",
    title::String = "",
    leg::Bool = true,
    wtitle::String = "plot()",
)::GLMakie.Figure
    length(x) == length(len) == length(rows) == length(groups) ||
        throw(ArgumentError("x, len, rows and groups must have the same length."))
    length(glabels) == length(colors) ||
        throw(ArgumentError("glabels and colors must have the same length."))

    n = Dict(r => count(==(r), rows) for r in rlabels)
    if length(rlabels) > _EVENT_ROWS_MAX
        _warn(
            "$(length(rlabels)) rows: only the $(_EVENT_ROWS_MAX) with the largest numbers of events are drawn.",
        )
        top = sort(rlabels; by = r -> -n[r])[1:_EVENT_ROWS_MAX]
        rlabels = Base.filter(in(top), rlabels)
    end
    n_r = length(rlabels)
    pos = Dict(r => i for (i, r) in enumerate(rlabels))
    short(s) = length(s) > 30 ? first(s, 29) * "…" : s

    GLMakie.activate!(; title = wtitle)
    fig = GLMakie.Figure(; size = (900, max(250, 130 + 26 * n_r)))
    ax = _lines_axis(
        fig;
        xlabel, ylabel, title, xaxis,
        xscale = :lin,
        yticks = (1:n_r, ["$(short(r)) (n = $(n[r]))" for r in rlabels]),
        yminorticksvisible = false,
        yreversed = true,
        ygridvisible = false,
    )
    # margins: events at the limits are not hidden by the frame of the plot
    d = 0.01 * (xlim[2] - xlim[1])
    GLMakie.xlims!(ax, xlim[1] - d, xlim[2] + d)
    # (reversed axis: the first row at the top)
    GLMakie.ylims!(ax, n_r + 0.6, 0.4)
    n_r > 1 &&
        GLMakie.hlines!(ax, 1.5:1:(n_r - 0.5); color = :lightgray, linewidth = 0.5)

    h = 0.35
    for (g, c) in zip(glabels, colors)
        idx = [i for i in eachindex(x) if groups[i] == g && haskey(pos, rows[i])]
        isempty(idx) && continue
        bars = [
            GLMakie.Rect2f(x[i], pos[rows[i]] - h, len[i], 2h) for i in idx if len[i] > 0
        ]
        isempty(bars) || GLMakie.poly!(ax, bars; color = (c, 0.3))
        GLMakie.linesegments!(
            ax,
            [GLMakie.Point2f(x[i], pos[rows[i]] + d) for i in idx for d in (-h, h)];
            color = c,
            linewidth = 1.5,
            label = g,
        )
    end
    leg && length(unique(groups)) > 1 && _side_legend!(fig, ax)

    return fig
end

# shapes of the measured points: marker and name in the legend
const _MEASURE_MARKERS = (
    min = (:dtriangle, "minimum"),
    max = (:utriangle, "maximum"),
    peak = (:circle, "peak"),
    t_onset = (:rtriangle, "onset"),
    t_offset = (:ltriangle, "offset"),
    t_area = (:diamond, "area latency"),
)

# drawn items of the measures of avg_measures(), e.g. `:t_peak` -> `:peak`
function _measure_items(measures::Vector{Symbol})::Vector{Symbol}
    isempty(measures) && throw(ArgumentError("No measures selected."))
    items = Dict(
        :t_min => [:min], :t_max => [:max], :ptp => [:min, :max], :t_peak => [:peak],
    )
    valid = collect(setdiff(_AVG_MEASURES, (:edge,)))
    for k in measures
        _check_var(k, valid, "measures")
    end
    return unique(reduce(vcat, [get(items, k, [k]) for k in measures]))
end

"""
    _plot_wave_measures(t, X, w; <keyword arguments>)

Waveforms in small plots (one or more waveforms in each) with their measurement window and the measured points: the values of `_wave_measures()`, so the plot shows what is measured.

# Arguments

- `t::AbstractVector`: time points in seconds
- `X::Vector{<:AbstractMatrix}`: waveforms of each plot, shape (waveform, time); waveforms with missing values (`NaN`) are not drawn
- `w::NamedTuple`: window and arguments of the measures (`_avg_window()`)
- `titles::Vector{String}`: titles of the plots
- `labels::Vector{String}`: names of the waveforms, the same in all plots
- `measures::Vector{Symbol}`: drawn measures, see `plot_avg_measures()`
- `units::String`: units of the waveforms
- `ms::Bool=false`: if `true`, the time axis is in milliseconds
- `xlabel::String=""`, `ylabel::String=""`, `title::String=""`: labels of the axes and title of the figure
- `ylink::Bool=true`: if `true`, all plots have the same y-axis
- `yrev::Bool=false`: if `true`, reverse the y-axis
- `leg::Bool=true`: if `true`, draw the legend below the plots
- `mono::Bool=false`: if `true`, use a monochrome palette
- `gui::Bool=true`: if `true`, show the values of the measured point under the mouse cursor

# Returns

- `GLMakie.Figure`
"""
function _plot_wave_measures(
    t::AbstractVector,
    X::Vector{<:AbstractMatrix},
    w::NamedTuple;
    titles::Vector{String},
    labels::Vector{String},
    measures::Vector{Symbol},
    units::String,
    ms::Bool = false,
    xlabel::String = "",
    ylabel::String = "",
    title::String = "",
    ylink::Bool = true,
    yrev::Bool = false,
    leg::Bool = true,
    mono::Bool = false,
    gui::Bool = true,
)::GLMakie.Figure
    length(X) == length(titles) ||
        throw(ArgumentError("X and titles must have the same length."))
    n = length(X)
    n > 100 && throw(
        ArgumentError("At most 100 plots can be drawn ($n selected), select fewer."),
    )
    items = _measure_items(measures)
    # time point: its amplitude only
    point = length(w.idx) == 1
    point && (items = [:peak])
    name_of(m) = point ? "amplitude" : _MEASURE_MARKERS[m][2]
    f = ms ? 1000 : 1
    tu = ms ? "ms" : "s"
    x = t .* f
    xw = w.t .* f
    n_w = length(labels)
    colors = n_w == 1 ? [GLMakie.RGBf(0, 0, 0)] : _group_colors(n_w; mono = mono)

    nc = ceil(Int64, sqrt(n))
    nr = cld(n, nc)
    small = n > 1
    fig = GLMakie.Figure(;
        size = small ? (clamp(300 * nc, 900, 1800), clamp(200 * nr + 120, 450, 1200)) :
               (900, 500),
    )
    grid = fig[1, 1] = GLMakie.GridLayout()

    # y-axis limits: symmetric around 0, as in plot()
    lims(v) = begin
        y = 1.08 * maximum(abs, Base.filter(isfinite, v); init = 0.0)
        y == 0 && (y = 1.0)
        yrev ? (y, -y) : (-y, y)
    end
    y_all = lims(reduce(vcat, vec.(X)))

    for i = 1:n
        r, c = fldmod1(i, nc)
        ax = GLMakie.Axis(
            grid[r, c];
            _TIME_AXIS_KWARGS...,
            _VALUE_AXIS_KWARGS...,
            _AXIS_LOCK_KWARGS...,
        )
        _style_axis!(ax)
        # small plots: fewer minor ticks; many plots: also fewer ticks (their labels would overlap)
        small && (ax.xminorticks = ax.yminorticks = IntervalsBetween(2))
        nc > 6 && (ax.xticks = LinearTicks(5))
        nr > 6 && (ax.yticks = LinearTicks(5))
        ax.subtitlesize = small ? 10 : 12
        small && (ax.titlesize = 13; ax.xticklabelsize = 9; ax.yticklabelsize = 10)
        GLMakie.xlims!(ax, x[1], x[end])
        GLMakie.ylims!(ax, (ylink ? y_all : lims(vec(X[i])))...)
        # (the same axes: tick labels of the outer plots only)
        ylink && c > 1 && (ax.yticklabelsvisible = false)
        i + nc <= n && (ax.xticklabelsvisible = false)

        # window, zero lines
        if point
            GLMakie.vlines!(ax, xw[1]; color = :gray)
        else
            GLMakie.vspan!(ax, xw[1], xw[end]; color = (:gray, 0.15))
        end
        GLMakie.hlines!(ax, 0; color = :gray, linewidth = 0.5)
        x[1] < 0 < x[end] &&
            GLMakie.vlines!(ax, 0; color = :gray, linestyle = :dash, linewidth = 1)

        # measured points: position, name and note
        px, py, txt, notes = Float64[], Float64[], String[], String[]
        for k in axes(X[i], 1)
            s = X[i][k, :]
            any(isnan, s) && continue
            note = String[]
            v = _wave_measures(s, w)
            name = n_w == 1 ? "" : labels[k] * ", "
            sw = s[w.idx]
            # areas between the waveform and 0
            for (a, g) in (
                (:auc_pos, y -> max(y, 0)), (:auc_neg, y -> min(y, 0)),
            )
                (a in items || :auc in items || :auc_abs in items) &&
                    GLMakie.band!(
                        ax, xw, zeros(length(xw)), g.(sw); color = (colors[k], 0.25),
                    )
            end
            GLMakie.lines!(ax, x, s; color = colors[k], linewidth = small ? 1 : 1.5)
            if :mean in items
                GLMakie.lines!(
                    ax, [xw[1], xw[end]], [v.mean, v.mean];
                    color = colors[k], linewidth = 2, linestyle = :dot,
                )
                push!(px, (xw[1] + xw[end]) / 2)
                push!(py, v.mean)
                push!(txt, name * "mean\n" * _hover_value(v.mean, units))
            end
            for (m, (marker, _)) in Base.pairs(_MEASURE_MARKERS)
                m in items || continue
                tp, y = _measured_point(m, v, sw, w)
                if isnan(tp)
                    push!(note, "no " * name_of(m))
                    continue
                end
                # (a peak at the edge of the window: may not be a peak)
                edge = m === :peak && v.edge && !point
                edge && push!(note, "peak at the edge")
                GLMakie.scatter!(
                    ax, tp * f, y;
                    marker = marker, markersize = small ? 10 : 14,
                    color = edge ? :white : colors[k],
                    strokecolor = colors[k], strokewidth = 1.5,
                )
                push!(px, tp * f)
                push!(py, y)
                push!(txt, _hover_text(name * name_of(m), tp * f, y, units; xunits = tu))
            end
            isempty(note) ||
                push!(notes, (n_w == 1 ? "" : labels[k] * ": ") * join(note, ", "))
        end
        ax.title = titles[i]
        isempty(notes) || (ax.subtitle = join(notes, "; "))
        gui && _hover_points!(ax, px, py, txt)
    end

    GLMakie.Label(
        grid[nr + 1, 1:nc], xlabel; fontsize = 18, tellwidth = false,
    )
    GLMakie.Label(
        grid[1:nr, 0], ylabel; fontsize = 18, rotation = pi / 2, tellheight = false,
    )
    title == "" || GLMakie.Label(
        fig[0, 1], title; fontsize = 18, font = :bold, tellwidth = false,
    )
    small && (GLMakie.rowgap!(grid, 8); GLMakie.colgap!(grid, 10))

    if leg
        el, nm = Any[], String[]
        if n_w > 1
            append!(el, [GLMakie.LineElement(; color = c, linewidth = 2) for c in colors])
            append!(nm, labels)
        end
        if !point
            push!(el, GLMakie.PolyElement(; color = (:gray, 0.3)))
            push!(nm, "window")
        end
        if :mean in items
            push!(
                el,
                GLMakie.LineElement(; color = :black, linestyle = :dot, linewidth = 2),
            )
            push!(nm, "mean")
        end
        for (m, (marker, _)) in Base.pairs(_MEASURE_MARKERS)
            m in items || continue
            push!(el, GLMakie.MarkerElement(; marker, color = :black, markersize = 10))
            push!(nm, name_of(m))
        end
        GLMakie.Legend(
            fig[2, 1], el, nm;
            orientation = :horizontal, framevisible = false, labelsize = 12,
            tellwidth = false, tellheight = true, nbanks = cld(length(el), 10),
        )
    end

    return fig
end

# time (s) and amplitude of the measured point `m` of a waveform: its measures `v`, its values `sw`
# in the window `w`; NaN if it was not found
function _measured_point(
    m::Symbol, v::NamedTuple, sw::AbstractVector, w::NamedTuple,
)::Tuple{Float64, Float64}
    m === :min && return v.t_min, v.min
    m === :max && return v.t_max, v.max
    m === :peak && return v.t_peak, v.peak
    tp = v[m]
    isnan(tp) && return NaN, NaN
    m in (:t_onset, :t_offset) && return tp, w.frac_peak * v.peak
    # on the waveform, between the samples
    k = clamp(searchsortedlast(w.t, tp), 1, length(sw) - 1)
    return tp, sw[k] + (sw[k + 1] - sw[k]) * (tp - w.t[k]) / (w.t[k + 1] - w.t[k])
end
