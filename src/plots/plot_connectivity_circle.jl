export plot_connectivity_circle

"""
    plot_connectivity_circle(m; <keyword arguments>)

Plot a circular connectivity diagram for a matrix of connectivities.

The width of a line is proportional to the absolute value of the connection; the strongest connection (the diagonal is not used) has the largest width. The color shows the sign (red: positive, blue: negative values) or, with `cmap`, the value.

By default, only the upper triangle of the matrix is drawn (symmetric measures). With `directed = true`, all connections are drawn as arrows from the row to the column of the matrix, as in the results of `granger()`, `transfer_entropy()` and `psi()`; the connections of a pair in both directions are drawn as two separate arrows. For antisymmetric measures (e.g. PSI, the value of j → i is the negative value of i → j) use `threshold = 0, threshold_type = :g` to draw each connection once, in its direction.

# Arguments

- `m::AbstractMatrix`: connectivity matrix (must be square, channel vs. channel); `NaN`: no connection
- `clabels::Vector{String}`: channels labels (must match matrix dimensions)
- `title::String=""`: plot title
- `directed::Bool=false`: if `true`, draw all connections as arrows, `m[i, j]` is the connection from channel `i` to channel `j`
- `groups::Union{Nothing, Symbol, Vector{String}}=nothing`: groups of channels, marked with named arcs:
    - `nothing`: no groups, channels in the order of the matrix
    - `:region`: regions (frontal, central, temporal, parietal, occipital) of standard 10-20/10-10 channel names; channels of the left hemisphere are on the left, of the right hemisphere on the right (from the front at the top to the back at the bottom), midline channels at the bottom, followed by channels with other names
    - `Vector{String}`: name of the group of each channel, e.g. brain regions of sources; the groups are drawn clockwise, in the order of their first channels
- `cmap::Union{Nothing, Symbol}=nothing`: color map of the values; `nothing`: red and blue lines
- `crange::Union{Nothing, Tuple{Real, Real}}=nothing`: color range (`cmap`); `nothing`: symmetric around 0 for values of both signs, otherwise the range of the values (all connections, also those not passing the threshold)
- `cb::Bool=true`: if `true`, show colorbar (`cmap`)
- `cb_title::String=""`: colorbar title
- `mono::Bool=false`: if `true`, use a monochrome palette (`cmap`)
- `threshold::Union{Nothing, Real, Tuple{Real, Real}}=nothing`: only connections passing the threshold are drawn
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

`pli()`, `granger()`, `transfer_entropy()`, `fc_matrix()`, `plot_matrix()`

# Examples

```julia
p = pli(e10; ch = "eeg")[:, :, 1]
# regions and hemispheres, colors of the values
plot_connectivity_circle(p; clabels = get_channel(e10; type = "eeg"), groups = :region,
    cmap = :viridis, cb_title = "PLI", threshold = 0.2, threshold_type = :geq)
# directed connections
g = granger(e10; ch = ["Fz", "Cz", "Pz", "Oz"])
plot_connectivity_circle(g.gc; clabels = g.labels, directed = true)
```
"""
function plot_connectivity_circle(
    m::AbstractMatrix;
    clabels::Vector{String},
    title::String = "",
    directed::Bool = false,
    groups::Union{Nothing, Symbol, Vector{String}} = nothing,
    cmap::Union{Nothing, Symbol} = nothing,
    crange::Union{Nothing, Tuple{Real, Real}} = nothing,
    cb::Bool = true,
    cb_title::String = "",
    mono::Bool = false,
    threshold::Union{Nothing, Real, Tuple{Real, Real}} = nothing,
    threshold_type::Symbol = :neq,
)::GLMakie.Figure
    # validate
    size(m, 1) == length(clabels) ||
        throw(
            ArgumentError(
                "Number of channels in m ($(size(m, 1))) and clabels length ($(length(clabels))) must match.",
            ),
        )
    size(m, 1) >= 2 ||
        throw(ArgumentError("Connectivity matrix must contain data for ≥ 2 channels."))
    size(m, 1) == size(m, 2) || throw(ArgumentError("Connectivity matrix must be square."))
    _check_var(threshold_type, [:eq, :neq, :geq, :leq, :g, :l, :in, :bin], "threshold_type")
    if !isnothing(threshold)
        if threshold_type in (:in, :bin)
            threshold isa Tuple ||
                throw(
                    ArgumentError(
                        "threshold must contain two values for :$threshold_type.",
                    ),
                )
            any(isfinite, m) &&
                _check_tuple(threshold, extrema(filter(isfinite, m)), "threshold")
        else
            threshold isa Real ||
                throw(
                    ArgumentError(
                        "threshold must contain a single value for :$threshold_type.",
                    ),
                )
        end
    end

    groups isa Symbol && _check_var(groups, [:region], "groups")
    groups isa Vector{String} && length(groups) != length(clabels) &&
        throw(
            ArgumentError(
                "Lengths of groups ($(length(groups))) and clabels ($(length(clabels))) must match.",
            ),
        )
    isnothing(crange) || crange[1] < crange[2] ||
        throw(ArgumentError("crange[1] must be < crange[2]."))

    # true if a connection value passes the threshold
    function _keep(v)
        isnothing(threshold) && return true
        threshold_type === :eq && return v == threshold
        threshold_type === :neq && return v != threshold
        threshold_type === :geq && return v >= threshold
        threshold_type === :leq && return v <= threshold
        threshold_type === :g && return v > threshold
        threshold_type === :l && return v < threshold
        threshold_type === :in && return threshold[1] <= v <= threshold[2]
        return threshold[1] < v < threshold[2]
    end

    # calculate polar coordinates for each channel
    n = size(m, 1)
    ang, arcs = _circle_layout(clabels, groups)
    pos_x = cos.(ang)
    pos_y = sin.(ang)

    # connections: (from, to), without the diagonal (e.g. 1 for ISPC) and missing values
    con =
        [(i, j) for i = 1:n for j = (directed ? 1 : i + 1):n if i != j && isfinite(m[i, j])]
    vals = Float64[m[i, j] for (i, j) in con]
    # largest absolute value of the connections: scale of the line widths
    m_max = maximum(abs, vals; init = 0.0)
    m_max > 0 || (m_max = 1.0)
    # color range
    if !isnothing(cmap)
        pal = _palette(cmap; mono = mono)
        if isnothing(crange)
            crange = isempty(vals) ? (0.0, 1.0) : extrema(vals)
            crange[1] < 0 < crange[2] && (crange = _tuple_max(crange))
            crange[1] < crange[2] || (crange = (crange[1] - 1, crange[2] + 1))
        end
    end

    # prepare plot
    GLMakie.activate!(; title = "plot_connectivity_circle()")
    plot_size = (isnothing(cmap) || !cb ? 800 : 880, 800)
    # (with a colorbar: space for the labels of its ends)
    pad = isnothing(cmap) || !cb ? 0 : (0, 10, 10, 10)
    fig = GLMakie.Figure(; size = plot_size, figure_padding = pad)

    # create axis with customizable properties
    ax = GLMakie.Axis(
        fig[1, 1];
        xlabel = "",
        ylabel = "",
        title = title,
        aspect = 1,
        xticksvisible = false,
        yticksvisible = false,
        xautolimitmargin = (0, 0),
        yautolimitmargin = (0, 0),
        _AXIS_LOCK_KWARGS...,
    )
    hidedecorations!(ax)
    hidespines!(ax)
    _style_axis!(ax)

    # set axis limits: the arcs of the groups are outside the labels (12 px font, 7 px per letter)
    px = 3 / 800
    r_arc = 1.17 + 7px * maximum(length, clabels)
    lim = isempty(arcs) ? 1.5 : max(1.5, r_arc + 0.15)
    GLMakie.xlims!(ax, (-lim, lim))
    GLMakie.ylims!(ax, (-lim, lim))

    # draw connections that pass the threshold; with a color scale the lines are not transparent:
    # the strongest ones are drawn over the others
    keep = findall(_keep, vals)
    isnothing(cmap) || sort!(keep; by = k -> abs(vals[k]))
    for k in keep
        v = vals[k]
        directed && v == 0 && continue
        p1, p2 = ((pos_x[c], pos_y[c]) for c in con[k])
        col = if !isnothing(cmap)
            GLMakie.Makie.interpolated_getindex(
                GLMakie.to_colormap(pal), clamp(v, crange...), Float64.(crange),
            )
        else
            v < 0 ? :blue : v > 0 ? :red : :black
        end
        alpha = isnothing(cmap) ? 0.5 : 1.0
        lw = 10 * abs(v) / m_max
        x_vals, y_vals, head = _circle_connection(p1, p2, lw * px, directed)
        GLMakie.lines!(ax, x_vals, y_vals; color = col, linewidth = lw, alpha = alpha)
        directed && GLMakie.poly!(ax, head; color = col, alpha = alpha)
    end

    # draw channel markers
    for idx = 1:n
        GLMakie.scatter!(
            ax,
            pos_x[idx],
            pos_y[idx];
            color = :black,
            markersize = 15,
        )
    end

    # draw channel labels
    for idx in axes(clabels, 1)
        if cos(ang[idx]) > 1e-9
            GLMakie.text!(
                ax,
                pos_x[idx] * 1.1,
                pos_y[idx] * 1.1;
                text = " " * clabels[idx],
                fontsize = 12,
                align = (:left, :center),
                rotation = ang[idx],
            )
        else
            GLMakie.text!(
                ax,
                pos_x[idx] * 1.1,
                pos_y[idx] * 1.1;
                text = " " * clabels[idx],
                fontsize = 12,
                align = (:right, :center),
                rotation = (ang[idx] + pi),
            )
        end
    end

    # draw groups: arcs with their names
    for a in arcs
        t = range(a.from, a.to; length = 100)
        GLMakie.lines!(ax, r_arc .* cos.(t), r_arc .* sin.(t); color = :gray, linewidth = 4)
        mid = (a.from + a.to) / 2
        GLMakie.text!(
            ax,
            (r_arc + 0.07) * cos(mid),
            (r_arc + 0.07) * sin(mid);
            text = a.name,
            fontsize = 14,
            align = (:center, :center),
            # along the arc, not upside down
            rotation = mid + (sin(mid) < -1e-9 ? π / 2 : -π / 2),
        )
    end
    if groups === :region
        for (side, x, al) in (("left", -lim, :left), ("right", lim, :right))
            any(a -> a.side === Symbol(side), arcs) && GLMakie.text!(
                ax, 0.97x, 0.97lim; text = side, fontsize = 16, font = :bold,
                align = (al, :top),
            )
        end
    end

    if !isnothing(cmap) && cb
        _colorbar!(fig[1, 2]; ax = ax, colormap = pal, limits = crange, label = cb_title)
    end

    return fig
end

# positions of the channels on the connectivity circle: angles of the channels and arcs of the
# groups (name, hemisphere, angles of both ends); clockwise, one free position between the groups
function _circle_layout(
    clabels::Vector{String},
    groups::Union{Nothing, Symbol, Vector{String}},
)
    n = length(clabels)
    arcs = @NamedTuple{name::String, side::Symbol, from::Float64, to::Float64}[]
    # without groups: from the left side over the top
    isnothing(groups) &&
        return (ang = collect(range(π, -π; length = n + 1))[1:n], arcs = arcs)

    # group of each channel: (name, hemisphere) and the order of the channels
    if groups === :region
        reg = _channel_region.(clabels)
        side = [
            r[1] == "other" ? :other : r[4] < 0 ? :left : r[4] > 0 ? :right : :midline
            for r in reg
        ]
        g = [(s === :midline ? "midline" : r[1], s) for (r, s) in zip(reg, side)]
        # front to back, in a region from the midline to the side: left hemisphere reversed
        # (upwards), right hemisphere and midline downwards
        front(c) = (reg[c][2:3]..., abs(reg[c][4]), c)
        ord = vcat(
            reverse(sort(findall(==(:left), side); by = front)),
            (sort(findall(==(s), side); by = front) for s in (:right, :midline, :other))...,
        )
    else
        g = [(name, :none) for name in groups]
        ord = reduce(vcat, [findall(==(k), g) for k in unique(g)])
    end

    # positions: 1 for each channel and each space between groups
    pos = zeros(n)
    k = 0
    for (i, c) in enumerate(ord)
        i > 1 && g[c] != g[ord[i - 1]] && (k += 1)
        pos[c] = k
        k += 1
    end
    length(unique(g)) > 1 && (k += 1)
    step = 2π / k
    # the space between the left and right hemispheres is at the top, otherwise the first channel
    # is on the left
    l, r = findall(x -> x[2] === :left, g), findall(x -> x[2] === :right, g)
    ang =
        isempty(l) || isempty(r) ? π .- step .* pos :
        π / 2 .- step .* (pos .- (maximum(pos[l]) + minimum(pos[r])) / 2)
    for x in unique(g[ord])
        a = ang[findall(==(x), g)]
        # half of a position (without a small space) around the first and last channel
        push!(
            arcs,
            (; name = x[1], side = x[2],
                from = maximum(a) + 0.4step, to = minimum(a) - 0.4step),
        )
    end
    return (ang = ang, arcs = arcs)
end

# curve of a connection between two points of the circle, `lw`: line width in the units of the
# axis; directed: the curve is bent to one side (the opposite connection to the other side) and
# ends at the base of the arrow head (a triangle), which touches the marker of the channel
function _circle_connection(
    p1::Tuple{Real, Real},
    p2::Tuple{Real, Real},
    lw::Real,
    directed::Bool,
)
    # calculate midpoint and curvature
    mid = (p1 .+ p2) ./ 2
    d = hypot((p2 .- p1)...)
    c = mid .* (1 - d * 0.5)
    head = GLMakie.Point2f[]
    if directed
        # sideways, to the right of the direction of the connection
        u = (p2 .- p1) ./ d
        c = c .+ 0.12 * d .* (u[2], -u[1])
        # head: from the edge of the marker along the end of the curve
        t = (p2 .- c) ./ hypot((p2 .- c)...)
        len = min(0.05 + lw, d / 3)
        tip = p2 .- 0.03 .* t
        base = tip .- len .* t
        w = (0.015 + lw) .* (-t[2], t[1])
        head = GLMakie.Point2f[tip, base .+ w, base .- w]
        p2 = base
    end
    x, y = _bernstein_poly([p1[1], c[1], p2[1]], [p1[2], c[2], p2[2]]; steps = 50)
    return (x = x, y = y, head = head)
end

"""
    plot_connectivity_circle(obj; <keyword arguments>)

Calculate and plot the phase synchronization between the channels of a NEURO object in one epoch as a connectivity circle.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel names (≥ 2 channels)
- `measure::Symbol=:pli`: `:pli` (Phase Lag Index, `pli()`) or `:ispc` (Inter-Site Phase Clustering, `ispc()`)
- `ep::Int64=1`: epoch number
- `title::String="default"`: plot title
- `groups::Union{Nothing, Symbol, Vector{String}}=nothing`: groups of channels: `:region` (regions and hemispheres, from the channel names) or the name of the group of each channel, see `plot_connectivity_circle(m)`
- `cmap::Union{Nothing, Symbol}=nothing`, `crange::Union{Nothing, Tuple{Real, Real}}=nothing`, `cb::Bool=true`, `mono::Bool=false`: colors of the values, see `plot_connectivity_circle(m)`
- `cb_title::String="default"`: colorbar title; default: the measure
- `threshold::Union{Nothing, Real, Tuple{Real, Real}}=nothing`, `threshold_type::Symbol=:neq`: only connections passing the threshold are drawn, see `plot_connectivity_circle(m)`
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`pli()`, `fc_matrix()`, `plot_matrix()`

# Examples

```julia
e = epoch(eeg; ep_len = 10)
plot_connectivity_circle(e; ch = "eeg", measure = :pli, ep = 1, threshold = 0.2,
    threshold_type = :geq)
plot_connectivity_circle(e; ch = "eeg", groups = :region, cmap = :viridis)
```
"""
function plot_connectivity_circle(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    measure::Symbol = :pli,
    ep::Int64 = 1,
    title::String = "default",
    groups::Union{Nothing, Symbol, Vector{String}} = nothing,
    cmap::Union{Nothing, Symbol} = nothing,
    crange::Union{Nothing, Tuple{Real, Real}} = nothing,
    cb::Bool = true,
    cb_title::String = "default",
    mono::Bool = false,
    threshold::Union{Nothing, Real, Tuple{Real, Real}} = nothing,
    threshold_type::Symbol = :neq,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::GLMakie.Figure
    _check_var(measure, [:pli, :ispc], "measure")
    ch = _plot_obj_ch(obj, ch; exclude_bad_channels = exclude_bad_channels, min_n = 2)
    ep = _plot_obj_ep(obj, ep)
    clabels = labels(obj)[ch]
    m =
        measure === :pli ? pli(obj; ch = clabels, exclude_bad_channels = false).pv :
        ispc(obj; ch = clabels, exclude_bad_channels = false).ispcv
    return plot_connectivity_circle(
        m[:, :, ep];
        clabels = clabels,
        title = _plot_obj_dflt(title, "$(uppercase(string(measure))) [epoch: $ep]"),
        groups = groups,
        cmap = cmap,
        crange = crange,
        cb = cb,
        cb_title = _plot_obj_dflt(cb_title, uppercase(string(measure))),
        mono = mono,
        threshold = threshold,
        threshold_type = threshold_type,
    )
end
