export plot_topo_grid

# ------------------------------------------------------------------------------
# grid of small plots at the channel locations: the layout shared by `plot_topo_grid()` and the
# topographical plots of specific measures (`plot_avg_topo()`, `plot_psd_topo()`,
# `plot_phs_topo()`, `plot_spectrogram_topo()`, `plot_itpc_topo()`)

# sizes of the figure and of the small plots (pixels), by the number of channels
function _topo_grid_sizes(ch_n::Int64, gui::Bool)::NTuple{2, Tuple{Int64, Int64}}
    gui && return ch_n <= 64 ? ((1000, 1000), (150, 75)) :
           ch_n <= 100 ? ((1200, 1200), (110, 55)) : ((1400, 1400), (90, 45))
    return ch_n <= 64 ? ((500, 500), (70, 35)) :
           ch_n <= 100 ? ((700, 700), (60, 30)) : ((1200, 1200), (70, 35))
end

# positions of the channels in the plane of the grid
function _topo_grid_xy(locs::DataFrame, cart::Bool)::NTuple{2, Vector{Float64}}
    cart && return (Vector{Float64}(locs.loc_x), Vector{Float64}(locs.loc_y))
    xy = [pol2cart(locs.loc_radius[idx], locs.loc_theta[idx]) for idx in axes(locs, 1)]
    return (Float64.(first.(xy)), Float64.(last.(xy)))
end

# title of the full plot of a channel
_topo_grid_title(label::String, title::String)::String =
    isempty(title) ? label : label * ": " * title

"""
    _topo_grid(locs, draw!; <keyword arguments>)

Plot a small plot for every channel at its location (a row of `locs`), on a head outline.

# Arguments

- `locs::DataFrame`: channel locations, one row per small plot
- `draw!::Function`: `draw!(ax, idx)` draws the small plot of the channel `idx` (row of `locs`) into the axis `ax`
- `full::Union{Nothing, Function}=nothing`: `full(idx)` returns the full plot (`GLMakie.Figure`) of the channel `idx`, opened in a new window by a left click (with `gui = true`); created only when clicked
- `labels::Vector{String}=locs.label`: titles of the small plots
- `axis_kwargs::NamedTuple=(;)`: properties of the axes of the small plots (e.g. `xscale`, `yreversed`)
- `title::String=""`: plot title
- `cart::Bool=false`: if `true`, use Cartesian coordinates, otherwise use polar coordinates
- `head::Bool=true`: if `true`, draw head outline
- `gui::Bool=true`: if `true`, keep window open and interactive
- `wtitle::String="plot_topo_grid()"`: window title

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true` (the figure is shown in the interactive window)
"""
function _topo_grid(
    locs::DataFrame,
    draw!::Function;
    full::Union{Nothing, Function} = nothing,
    labels::Vector{String} = Vector{String}(locs.label),
    axis_kwargs::NamedTuple = (;),
    title::String = "",
    cart::Bool = false,
    head::Bool = true,
    gui::Bool = true,
    wtitle::String = "plot_topo_grid()",
)::Union{Nothing, GLMakie.Figure}
    ch_n = DataFrames.nrow(locs)
    ch_n >= 1 || throw(ArgumentError("locs must contain ≥ 1 channel."))
    length(labels) == ch_n || throw(
        ArgumentError(
            "Length of labels ($(length(labels))) and number of locs ($ch_n) must be equal.",
        ),
    )
    plot_size, marker_size = _topo_grid_sizes(ch_n, gui)
    loc_x, loc_y = _topo_grid_xy(locs, cart)

    # small plots, rendered as images
    markers = map(1:ch_n) do idx
        pp = GLMakie.Figure(; size = marker_size, figure_padding = 0)
        gl = GridLayout(pp[1, 1]; alignmode = Outside(5))
        ax = GLMakie.Axis(
            gl[1, 1];
            title = labels[idx],
            titlesize = 8,
            xautolimitmargin = (0, 0),
            axis_kwargs...,
        )
        hidedecorations!(ax)
        draw!(ax, idx)
        GLMakie.Box(pp[:, :]; color = :transparent, strokecolor = :black, strokewidth = 1.5)
        io = IOBuffer()
        show(io, MIME"image/png"(), pp)
        return FileIO.load(io)
    end

    # limits: all small plots (e.g. MEG sensors outside the head outline)
    box_w, box_h = _topo_grid_box(loc_x, loc_y)
    l0 = ch_n <= 64 ? 1.2 : 1.3
    lim = max(
        _topo_grid_lim(l0, loc_x, box_w / 2 + 0.05),
        _topo_grid_lim(l0, loc_y, box_h / 2 + 0.05),
    )

    GLMakie.activate!(; title = wtitle)
    fig = GLMakie.Figure(; size = plot_size, figure_padding = 0)
    ax = GLMakie.Axis(
        fig[1, 1];
        title = title,
        titlesize = gui ? 18 : 12,
        aspect = 1,
        xautolimitmargin = (0, 0),
        yautolimitmargin = (0, 0),
        _AXIS_LOCK_KWARGS...,
    )
    GLMakie.xlims!(ax, (-lim, lim))
    GLMakie.ylims!(ax, (-lim, lim))
    hidespines!(ax)
    hidedecorations!(ax)

    # draw head outline
    head && _draw_head_outline!(ax; lw = 2)

    for idx = 1:ch_n
        GLMakie.scatter!(
            ax,
            loc_x[idx],
            loc_y[idx];
            marker = markers[idx],
            markersize = (box_w, box_h), # data units; as the clickable areas
            markerspace = :data,
        )
    end

    if gui
        # left click on a small plot: full plot of the channel in a new window
        if !isnothing(full)
            on(events(fig).mousebutton) do event
                if event.button == Mouse.left && event.action == Mouse.press
                    mx, my = mouseposition(ax)
                    idx = findfirst(
                        i ->
                            abs(mx - loc_x[i]) <= box_w / 2 &&
                            abs(my - loc_y[i]) <= box_h / 2,
                        1:ch_n,
                    )
                    isnothing(idx) || display(GLMakie.Screen(), full(idx))
                end
            end
        end
        _show_maximized(fig)
    end

    return gui ? nothing : fig
end

# common or per-channel range of the values: `:common` (the range of all channels), `:channel`
# (each channel scaled separately: `nothing`) or the given limits
function _topo_grid_range(
    s::AbstractArray,
    r::Union{Symbol, Tuple{Real, Real}},
)::Union{Nothing, Tuple{Float64, Float64}}
    r isa Tuple && return (Float64(r[1]), Float64(r[2]))
    _check_var(r, [:common, :channel], "range")
    r === :channel && return nothing
    v = Base.filter(isfinite, s)
    isempty(v) && return nothing
    lo, hi = extrema(v)
    return lo == hi ? (lo - 0.5, hi + 0.5) : (Float64(lo), Float64(hi))
end

# small plot: line over `x`
function _topo_grid_lines!(
    ax::GLMakie.Axis,
    x::AbstractVector,
    y::AbstractVector;
    ylim::Union{Nothing, Tuple{Float64, Float64}} = nothing,
    color = :black,
)::Nothing
    GLMakie.lines!(ax, x, y; linewidth = 1, color = color)
    GLMakie.xlims!(ax, x[1], x[end])
    isnothing(ylim) || GLMakie.ylims!(ax, ylim)
    return nothing
end

# small plot: map of `z` (rows: `y`, columns: `x`)
function _topo_grid_map!(
    ax::GLMakie.Axis,
    x::AbstractVector,
    y::AbstractVector,
    z::AbstractMatrix;
    crange::Union{Nothing, Tuple{Float64, Float64}} = nothing,
    colormap = :darktest,
)::Nothing
    kw = isnothing(crange) ? (; colormap) : (; colormap, colorrange = crange)
    ex = ax.xscale[] === identity ? _cell_edges(x) : nothing
    ey = ax.yscale[] === identity ? _cell_edges(y) : nothing
    if isnothing(ex) || isnothing(ey)
        GLMakie.heatmap!(ax, x, y, z'; kw...)
    else
        # cells of equal size: an image is rendered much faster than a heat map
        GLMakie.image!(ax, ex, ey, z'; interpolate = false, kw...)
    end
    return nothing
end

# outer edges of the cells of a heat map centered at equally spaced, increasing points; nothing:
# points not equally spaced
function _cell_edges(x::AbstractVector)::Union{Nothing, Tuple{Float64, Float64}}
    length(x) >= 2 || return nothing
    d = (x[end] - x[1]) / (length(x) - 1)
    d > 0 && all(i -> abs(x[i] - x[1] - (i - 1) * d) <= 1e-3 * d, eachindex(x)) ||
        return nothing
    return (x[1] - d / 2, x[end] + d / 2)
end

# argument of the x- or y-axis scale
function _topo_grid_scale(scale::Symbol, name::String)
    _check_var(scale, [:lin, :log], name)
    return scale === :log ? log10 : identity
end

"""
    plot_topo_grid(locs, x, s; <keyword arguments>)

Plot any per-channel values over `x` (e.g. a measure over time or frequency) as small line plots at the channel locations.

With `gui = true`, left-clicking a channel opens its full plot in a new window.

# Arguments

- `locs::DataFrame`: channel location data, one row per channel of `s`
- `x::AbstractVector`: x-axis values (e.g. time points or frequencies)
- `s::AbstractMatrix`: values, shape (channels, length of `x`)
- `xlabel::String=""`: x-axis label (full plot)
- `ylabel::String=""`: y-axis label (full plot)
- `title::String=""`: plot title
- `ylim::Union{Symbol, Tuple{Real, Real}}=:common`: y-axis range of the small plots: `:common` (the range of all channels, so that the channels can be compared), `:channel` (each channel scaled separately) or the given limits
- `xscale::Symbol=:lin`: x-axis scaling (`:lin` or `:log`)
- `bad::AbstractVector{Bool}=falses(size(s, 1))`: bad channels, drawn in light gray and labeled "(bad)"
- `cart::Bool=false`: if `true`, use Cartesian coordinates, otherwise use polar coordinates
- `head::Bool=true`: if `true`, draw head outline
- `gui::Bool=true`: if `true`, keep window open and interactive

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true` (the figure is shown in the interactive window)

# See also

`plot_topo()`, `plot_avg_topo()`, `plot_psd_topo()`

# Examples

```julia
p = psd(eeg; ch = "eeg", db = true)
ch = get_channel(eeg; ch = get_channel(eeg; type = "eeg"))
plot_topo_grid(eeg.locs[ch, :], p.f, p.p[:, :, 1]; title = "PSD", gui = false)
```
"""
function plot_topo_grid(
    locs::DataFrame,
    x::AbstractVector,
    s::AbstractMatrix;
    xlabel::String = "",
    ylabel::String = "",
    title::String = "",
    ylim::Union{Symbol, Tuple{Real, Real}} = :common,
    xscale::Symbol = :lin,
    bad::AbstractVector{Bool} = falses(size(s, 1)),
    cart::Bool = false,
    head::Bool = true,
    gui::Bool = true,
)::Union{Nothing, GLMakie.Figure}
    # validate
    size(s, 2) == length(x) || throw(
        ArgumentError(
            "Number of columns of s ($(size(s, 2))) and length of x ($(length(x))) must be equal.",
        ),
    )
    locs = _topo_grid_locs(locs, size(s, 1))
    length(bad) == size(s, 1) || throw(
        ArgumentError(
            "Length of bad ($(length(bad))) and number of channels ($(size(s, 1))) must be equal.",
        ),
    )
    xs = _topo_grid_scale(xscale, "xscale")
    xscale === :log && any(<=(0), x) &&
        throw(ArgumentError("For xscale = :log all x values must be > 0."))
    yl = _topo_grid_range(s, ylim)

    clabels = Vector{String}(locs.label)
    return _topo_grid(
        locs,
        (ax, idx) -> _topo_grid_lines!(
            ax, x, s[idx, :];
            ylim = yl,
            color = bad[idx] ? :lightgray : :black,
        );
        full = idx -> begin
            fig = _plot_lines(
                x, s[idx, :];
                xscale = xscale,
                xlabel = xlabel,
                ylabel = ylabel,
                title = _topo_grid_title(clabels[idx], title),
                wtitle = "plot_topo_grid()",
            )
            _hover_readout!(fig, [clabels[idx]])
            return fig
        end,
        labels = [
            bad[idx] ? clabels[idx] * " (bad)" : clabels[idx] for idx in eachindex(clabels)
        ],
        axis_kwargs = (; xscale = xs, yautolimitmargin = (0.1, 0.1)),
        title = title,
        cart = cart,
        head = head,
        gui = gui,
    )
end

"""
    plot_topo_grid(locs, x, y, s; <keyword arguments>)

Plot any per-channel maps (e.g. time-frequency maps) as small maps at the channel locations.

With `gui = true`, left-clicking a channel opens its full map in a new window.

# Arguments

- `locs::DataFrame`: channel location data, one row per channel of `s`
- `x::AbstractVector`: x-axis values (e.g. time points)
- `y::AbstractVector`: y-axis values (e.g. frequencies)
- `s::AbstractArray{<:Real, 3}`: values, shape (length of `y`, length of `x`, channels)
- `xlabel::String=""`: x-axis label (full map)
- `ylabel::String=""`: y-axis label (full map)
- `title::String=""`: plot title
- `cb_title::String=""`: color bar title (full map)
- `crange::Union{Symbol, Tuple{Real, Real}}=:common`: color range: `:common` (the range of all channels, so that the channels can be compared), `:channel` (each channel scaled separately) or the given limits
- `yscale::Symbol=:lin`: y-axis scaling (`:lin` or `:log`)
- `cmap::Symbol=:darktest`: color map
- `mono::Bool=false`: if `true`, use a monochrome palette
- `cart::Bool=false`: if `true`, use Cartesian coordinates, otherwise use polar coordinates
- `head::Bool=true`: if `true`, draw head outline
- `gui::Bool=true`: if `true`, keep window open and interactive

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true` (the figure is shown in the interactive window)

# See also

`plot_topo()`, `plot_avg_topo()`, `plot_psd_topo()`
"""
function plot_topo_grid(
    locs::DataFrame,
    x::AbstractVector,
    y::AbstractVector,
    s::AbstractArray{<:Real, 3};
    xlabel::String = "",
    ylabel::String = "",
    title::String = "",
    cb_title::String = "",
    crange::Union{Symbol, Tuple{Real, Real}} = :common,
    yscale::Symbol = :lin,
    cmap::Symbol = :darktest,
    mono::Bool = false,
    cart::Bool = false,
    head::Bool = true,
    gui::Bool = true,
)::Union{Nothing, GLMakie.Figure}
    # validate
    size(s, 1) == length(y) || throw(
        ArgumentError(
            "Size of s along dimension 1 ($(size(s, 1))) and length of y ($(length(y))) must be equal.",
        ),
    )
    size(s, 2) == length(x) || throw(
        ArgumentError(
            "Size of s along dimension 2 ($(size(s, 2))) and length of x ($(length(x))) must be equal.",
        ),
    )
    locs = _topo_grid_locs(locs, size(s, 3))
    ys = _topo_grid_scale(yscale, "yscale")
    yscale === :log && any(<=(0), y) &&
        throw(ArgumentError("For yscale = :log all y values must be > 0."))
    cr = _topo_grid_range(s, crange)
    pal = _palette(cmap; mono = mono)

    clabels = Vector{String}(locs.label)
    return _topo_grid(
        locs,
        (ax, idx) -> _topo_grid_map!(ax, x, y, s[:, :, idx]; crange = cr, colormap = pal);
        full = idx -> begin
            fig = _plot_tfmap(
                x, y, s[:, :, idx];
                yscale = yscale,
                xlabel = xlabel,
                ylabel = ylabel,
                title = _topo_grid_title(clabels[idx], title),
                cb_title = cb_title,
                crange = cr,
                cmap = cmap,
                mono = mono,
                wtitle = "plot_topo_grid()",
            )
            _hover_readout!(fig, nothing, _label_units(cb_title))
            return fig
        end,
        axis_kwargs = (; yscale = ys, yautolimitmargin = (0, 0)),
        title = title,
        cart = cart,
        head = head,
        gui = gui,
    )
end

# locations of the channels of a grid: one row per channel
function _topo_grid_locs(locs::DataFrame, ch_n::Int64)::DataFrame
    DataFrames.nrow(locs) == ch_n || throw(
        ArgumentError(
            "Number of channels ($ch_n) and number of locs ($(DataFrames.nrow(locs))) must be equal.",
        ),
    )
    # locations are stored in their original units: scale the montage to the unit sphere
    return _locs_unit(locs)
end
