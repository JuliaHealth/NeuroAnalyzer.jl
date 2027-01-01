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
- `corners!::Union{Nothing, Function}=nothing`: `corners!(pos)` draws legends into the upper corners of the plot (the grid position `pos`) and returns their layouts (`gls::Vector{GLMakie.GridLayout}`), the legend of the names (`leg::Union{Nothing, GLMakie.Legend}`) and short names used if the names do not fit (`short::Vector{String}`) as a `NamedTuple`; the small plots and the figure are larger then, the figure is higher if the legends would cover small plots or the head outline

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
    corners!::Union{Nothing, Function} = nothing,
)::Union{Nothing, GLMakie.Figure}
    ch_n = DataFrames.nrow(locs)
    ch_n >= 1 || throw(ArgumentError("locs must contain ≥ 1 channel."))
    length(labels) == ch_n || throw(
        ArgumentError(
            "Length of labels ($(length(labels))) and number of locs ($ch_n) must be equal.",
        ),
    )
    plot_size, marker_size = _topo_grid_sizes(ch_n, gui || !isnothing(corners!))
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
        titlesize = gui || !isnothing(corners!) ? 18 : 12,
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

    if !isnothing(corners!)
        # (the legends stay next to the head outline in a wide window)
        GLMakie.colsize!(fig.layout, 1, GLMakie.Aspect(1, 1.0))
        cr = corners!(fig[1, 1])
        # room above the plot, if the legends cover small plots or the head outline
        tops =
            [(x - box_w / 2, x + box_w / 2, y + box_h / 2) for (x, y) in zip(loc_x, loc_y)]
        if head
            append!(tops, ((cosd(a), cosd(a), sind(a)) for a = 0:180))
            # (nose, see `_draw_head_outline!()`)
            append!(tops, ((x, x, 1.12 - 0.6 * abs(x)) for x = -0.2:0.02:0.2))
        end
        room = _corner_columns!(ax.scene.viewport[], lim, cr.gls, tops, cr.leg, cr.short)
        if room > 0
            r = 2 * lim / (2 * lim + room)
            GLMakie.ylims!(ax, (-lim, lim + room))
            ax.aspect = r
            GLMakie.colsize!(fig.layout, 1, GLMakie.Aspect(1, r))
            px = GLMakie.widths(ax.scene.viewport[])[2] * (1 / r - 1)
            GLMakie.resize!(fig, plot_size[1], plot_size[2] + round(Int64, px))
        end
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

# additional height of the plot (data units) needed by the legends `gls` in its upper corners;
# `vp`: area of the axis (pixels; limits: -`lim` to `lim`), `tops`: left and right side and the
# top of everything that must not be covered (data units)
function _corner_room(
    vp::GLMakie.Rect2,
    lim::Real,
    gls::Vector{GLMakie.GridLayout},
    tops::Vector{<:NTuple{3, Real}},
)::Float64
    u = 2 * lim / GLMakie.widths(vp)[1]
    room = 0.0
    for gl in gls
        bb = gl.layoutobservables.computedbbox[]
        x1, y1 = (GLMakie.minimum(bb) .- GLMakie.minimum(vp)) .* u .- lim
        x2 = x1 + GLMakie.widths(bb)[1] * u
        for (l, r, t) in tops
            l < x2 && r > x1 && (room = max(room, t - y1))
        end
    end
    return room
end

# the most rows and columns of the legend of a scalp layout
const _CORNER_ROWS = 4
const _CORNER_COLS = 3

# number of columns of the legend `leg` in the corners `gls` (at most 4 rows and 3 columns): the
# lowest one of those needing the least additional height, without covering the other corner;
# returns this height, see `_corner_room()`; the names are ordered down the columns. If the legend
# would cover the other corner with any number of columns, its names are replaced by `short`
function _corner_columns!(
    vp::GLMakie.Rect2,
    lim::Real,
    gls::Vector{GLMakie.GridLayout},
    tops::Vector{<:NTuple{3, Real}},
    leg::Union{Nothing, GLMakie.Legend},
    short::Vector{String},
)::Float64
    isnothing(leg) && return _corner_room(vp, lim, gls, tops)
    ttl, entries = only(leg.entrygroups[])
    n = length(entries)
    function columns!(k)
        leg.entrygroups = [(ttl, entries[_column_order(n, k)])]
        leg.nbanks = k
        return nothing
    end
    ks = cld(n, _CORNER_ROWS):min(_CORNER_COLS, n)
    room_of(k) = begin
        columns!(k)
        bbs = [gl.layoutobservables.computedbbox[] for gl in gls]
        GLMakie.maximum(bbs[1])[1] > GLMakie.minimum(bbs[end])[1] && return Inf
        return _corner_room(vp, lim, gls, tops)
    end
    rooms = room_of.(ks)
    if all(isinf, rooms)
        # (without the numbers of subjects or epochs)
        name(l) = replace(l, r" \(n = \d+\)$" => "")
        long = [e.label[] for e in entries]
        _info(
            "Names too long for the legend: " * join(
                ("$(name(s)) = $(name(l))" for (s, l) in zip(short, long) if s != l), "; ",
            ),
        )
        for (e, s) in zip(entries, short)
            e.label[] = s
        end
        rooms = room_of.(ks)
    end
    i = findfirst(<=(minimum(rooms) + 0.01), rooms)
    columns!(ks[i])
    return isinf(rooms[i]) ? _corner_room(vp, lim, gls, tops) : rooms[i]
end

# order of `n` entries of a legend filled row by row, for `k` columns read from top to bottom
function _column_order(n::Int64, k::Int64)::Vector{Int64}
    # first entry of each column: the first columns are longer, if the last row is not full
    first_of = cumsum([1; [div(n - c, k) + 1 for c = 1:(k - 1)]])
    return [first_of[mod1(i, k)] + div(i - 1, k) for i = 1:n]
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

"""
    _plot_group_topo(locs, x, G; <keyword arguments>)

Grand averages of several groups over `x` (means with their bands, see `_group_lines!()`) as small plots at the channel locations, with the axes of the small plots in the upper left corner and a legend in the upper right corner.

# Arguments

- `locs::DataFrame`: channel locations, one row per channel
- `x::AbstractVector`: x-axis values
- `G::Vector{<:AbstractVector}`: for each channel, the grand averages of the groups (`ga` of `_group_lines!()`)
- `labels::Vector{String}`: names of the groups (at most 12)
- `short::String="cond."`: names of the groups that are too long for the legend are replaced by `short` and a number
- `n::Vector{Int64}=[maximum(g[l].n for g in G) for l in eachindex(labels)]`: numbers of subjects or epochs of the groups in the legend (0: not known)
- `band::Bool=true`: if `true`, draw the bands
- `subjects::Union{Nothing, Vector{<:AbstractVector}}=nothing`: for each channel, the values of the subjects of each group
- `gd::Union{Nothing, Vector{<:NamedTuple}}=nothing`: for each channel, the difference of two groups
- `gd_label::String=""`: name of the difference
- `sig::Union{Nothing, AbstractMatrix{Bool}}=nothing`: significant points, shape (channel, length of `x`), drawn as bars below the lines
- `bad::AbstractMatrix{Bool}=falses(length(G), length(labels))`: bad channels, shape (channel, group): drawn in light gray, the small plot is labeled "(bad)"
- `full::Union{Nothing, Function}=nothing`: `full(idx)` returns the enlarged plot of the channel `idx`
- `ylim::Union{Symbol, Tuple{Real, Real}}=:common`: range of the y-axis: `:common` (the same for all channels, symmetric around 0), `:channel` (each channel scaled separately) or the given limits
- `xlabel::String=""`, `ylabel::String=""`, `title::String=""`: labels of the axes and title of the plot
- `yrev::Bool=false`: if `true`, reverse the y-axis
- `zl::Bool=true`: if `true`, draw a vertical line at `x` = 0
- `leg::Bool=true`: if `true`, draw the legend
- `mono::Bool=false`: if `true`, use a monochrome palette
- `gui::Bool=true`: if `true`, keep window open and interactive
- `wtitle::String="plot()"`: window title

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true`
"""
function _plot_group_topo(
    locs::DataFrame,
    x::AbstractVector,
    G::Vector{<:AbstractVector};
    labels::Vector{String},
    short::String = "cond.",
    n::Vector{Int64} = [maximum(g[l].n for g in G) for l in eachindex(labels)],
    band::Bool = true,
    subjects::Union{Nothing, Vector{<:AbstractVector}} = nothing,
    gd::Union{Nothing, Vector{<:NamedTuple}} = nothing,
    gd_label::String = "",
    sig::Union{Nothing, AbstractMatrix{Bool}} = nothing,
    bad::AbstractMatrix{Bool} = falses(length(G), length(labels)),
    full::Union{Nothing, Function} = nothing,
    ylim::Union{Symbol, Tuple{Real, Real}} = :common,
    xlabel::String = "",
    ylabel::String = "",
    title::String = "",
    yrev::Bool = false,
    zl::Bool = true,
    leg::Bool = true,
    mono::Bool = false,
    gui::Bool = true,
    wtitle::String = "plot()",
)::Union{Nothing, GLMakie.Figure}
    ylim isa Symbol && _check_var(ylim, [:common, :channel], "ylim")
    ylim isa Tuple &&
        (ylim[1] < ylim[2] || throw(ArgumentError("ylim[1] must be < ylim[2].")))
    colors = _group_colors(length(labels); mono = mono)

    # range of everything drawn in a small plot, symmetric around 0, with room for the bars
    function range_of(idx)
        v = Float64[]
        for g in G[idx]
            append!(v, g.m)
            band && append!(v, g.ll, g.ul)
        end
        isnothing(subjects) || append!(v, (vec(q) for q in subjects[idx])...)
        if !isnothing(gd)
            append!(v, gd[idx].m)
            band && append!(v, gd[idx].ll, gd[idx].ul)
        end
        y = maximum(abs, Base.filter(isfinite, v); init = 0.0)
        return y * (isnothing(sig) ? 1.05 : 1.2)
    end
    limits(y) = y == 0 ? (-1.0, 1.0) : (-y, y)
    ys = [range_of(idx) for idx in eachindex(G)]
    lims =
        ylim isa Tuple ? fill(Float64.(ylim), length(G)) :
        ylim === :common ? fill(limits(maximum(ys)), length(G)) : limits.(ys)

    # axes and lines at 0 of the small plots and of the scale
    function zero_lines!(ax, yl)
        GLMakie.hlines!(ax, 0; color = :gray, linewidth = 0.5)
        zl && x[1] < 0 < x[end] &&
            GLMakie.vlines!(ax, 0; color = :gray, linestyle = :dash, linewidth = 1)
        GLMakie.xlims!(ax, x[1], x[end])
        GLMakie.ylims!(ax, (yrev ? reverse(yl) : yl)...)
        return nothing
    end
    function draw!(ax, idx)
        _group_lines!(
            ax, x, G[idx];
            labels = labels,
            colors = [
                b ? GLMakie.to_color(:lightgray) : GLMakie.to_color(c) for
                (b, c) in zip(@view(bad[idx, :]), colors)
            ],
            band = band,
            subjects = isnothing(subjects) ? nothing : subjects[idx],
            gd = isnothing(gd) ? nothing : gd[idx],
            gd_label = gd_label,
            lw = 1,
        )
        yl = lims[idx]
        isnothing(sig) || _sig_bars!(
            ax, x, @view(sig[idx, :]), yl[1] + 0.05 * (yl[2] - yl[1]); mono = mono,
            lw = 3,
        )
        return zero_lines!(ax, yl)
    end

    # upper left corner: axes of the small plots, upper right corner: names of the groups
    function corners!(pos)
        corner(halign) =
            pos[1, 1] = GLMakie.GridLayout(;
                halign = halign, valign = :top, tellwidth = false, tellheight = false,
                alignmode = GLMakie.Outside(10, 10, 5, 5),
            )
        gls = [corner(:left)]
        lg, sh = nothing, String[]
        if leg
            el = Any[GLMakie.LineElement(; color = c, linewidth = 2) for c in colors]
            tx = [_group_label(l, k) for (l, k) in zip(labels, n)]
            sh = [_group_label("$short $i", k) for (i, k) in enumerate(n)]
            if !isnothing(gd)
                push!(
                    el,
                    GLMakie.LineElement(; color = :black, linewidth = 2, linestyle = :dash),
                )
                push!(tx, gd_label)
                push!(sh, "$short 1 − $short 2")
            end
            push!(gls, corner(:right))
            kw = (; labelsize = 12, rowgap = 0, tellheight = true)
            if !isnothing(sig) && any(sig)
                e = GLMakie.LineElement(; color = mono ? :black : :red, linewidth = 6)
                if length(el) < _CORNER_ROWS * _CORNER_COLS
                    push!(el, e)
                    push!(tx, "significant")
                    push!(sh, "significant")
                else
                    # the legend is full: below the scale
                    GLMakie.Legend(gls[1][2, 1], [e], ["significant"]; kw...)
                end
            end
            lg = GLMakie.Legend(gls[2][1, 1], el, tx; kw...)
        end
        ax = GLMakie.Axis(
            gls[1][1, 1];
            height = 85,
            width = 170,
            title = ylim === :channel ? "channels scaled separately" : "scale",
            titlesize = 12,
            xlabel = xlabel,
            ylabel = ylabel,
            xlabelsize = 12,
            ylabelsize = 12,
            xticks = LinearTicks(4),
            yticks = LinearTicks(3),
            xticklabelsize = 10,
            yticklabelsize = 10,
            xgridvisible = false,
            ygridvisible = false,
            _AXIS_LOCK_KWARGS...,
        )
        zero_lines!(ax, lims[1])
        ylim === :channel && (ax.yticklabelsvisible = ax.yticksvisible = false)
        return (gls = gls, leg = lg, short = sh)
    end

    clabels = Vector{String}(locs.label)
    return _topo_grid(
        locs,
        draw!;
        full = full,
        labels = [
            any(@view(bad[idx, :])) ? clabels[idx] * " (bad)" : clabels[idx] for
            idx in eachindex(clabels)
        ],
        title = title,
        gui = gui,
        wtitle = wtitle,
        corners! = corners!,
    )
end
