export plot_matrix
export plot_heatmap
export plot_xac

# ------------------------------------------------------------------------------

"""
    plot_matrix(m; <keyword arguments>)

Plot matrix.

# Arguments

- `m::AbstractMatrix`: matrix to plot
- `xlabels::Vector{String}`: labels for x-axis ticks
- `ylabels::Vector{String}`: labels for y-axis ticks
- `xlabel::String=""`: x-axis labels
- `ylabel::String=""`: y-axis labels
- `title::String=""`: plot title
- `cb::Bool=true`: if `true`, show colorbar
- `cb_title::String=""`: colorbar title
- `xrot::Int64=90`: x-axis label rotation in degrees
- `cmap::Symbol=:bluesreds`: color map
- `mono::Bool=false`: if `true`, use a monochrome palette
- `gui::Bool=true`: if `true`, the plot is interactive: names of the row and the column, and value under the mouse cursor

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`plot_heatmap()`
"""
function plot_matrix(
    m::AbstractMatrix;
    xlabels::Vector{String},
    ylabels::Vector{String},
    xlabel::String = "",
    ylabel::String = "",
    title::String = "",
    cb::Bool = true,
    cb_title::String = "",
    xrot::Int64 = 90,
    cmap::Symbol = :bluesreds,
    mono::Bool = false,
    gui::Bool = true,
)::GLMakie.Figure
    # validate
    size(m, 1) == size(m, 2) || throw(ArgumentError("Matrix must be square."))
    length(xlabels) == length(ylabels) || throw(
        ArgumentError(
            "Lengths of xlabels ($(length(xlabels))) and ylabels ($(length(ylabels))) must be equal.",
        ),
    )
    length(xlabels) == size(m, 1) || throw(
        ArgumentError(
            "Length of xlabels ($(length(xlabels))) and matrix size $(size(m)) must be equal.",
        ),
    )
    length(ylabels) == size(m, 2) || throw(
        ArgumentError(
            "Length of ylabels ($(length(ylabels))) and matrix size $(size(m)) must be equal.",
        ),
    )

    n = size(m, 1)

    # set color palette
    pal = _palette(cmap; mono = mono)

    # prepare plot
    GLMakie.activate!(; title = "plot_matrix()")
    fig = GLMakie.Figure(; size = (800, 800))

    # create axis with customizable properties
    ax = GLMakie.Axis(
        fig[1, 1];
        xlabel             = xlabel,
        ylabel             = ylabel,
        title              = title,
        xticks             = (1:n, xlabels),
        xticklabelrotation = deg2rad(xrot),
        xticksvisible      = false,
        yticks             = (1:n, ylabels),
        yticksvisible      = false,
        xautolimitmargin   = (0, 0),
        yautolimitmargin   = (0, 0),
        _AXIS_LOCK_KWARGS...,
    )
    _style_axis!(ax)

    hm = GLMakie.heatmap!(ax, 1:n, 1:n, m'; colormap = pal)
    cb && _colorbar!(
        fig[1, 2],
        hm;
        ax = ax,
        label = cb_title,
        labelsize = 16,
    )

    gui && _hover_readout!(ax, ylabels, _label_units(cb_title); xlabels = xlabels)

    return fig
end

"""
    plot_xac(m, lags; <keyword arguments>)

Plot cross-correlation, auto-correlation, or covariance between signal(s) and lags.

# Arguments

- `m::AbstractVector`: cross/auto-covariance/correlation matrix of
- `lags::AbstractVector`: vector of lag values in seconds
- `xlabel::String="Lag [s]"`: x-axis labels
- `ylabel::String=""`: y-axis labels
- `title::String=""`: plot title

# Returns

- `GLMakie.Figure`: the plotted figure

# Notes

- Positive lags represent future correlation, negative lags represent past correlation

# See also

`xcor()`, `xcov()`
"""
function plot_xac(
    m::AbstractVector,
    lags::AbstractVector;
    xlabel::String = "Lag [s]",
    ylabel::String = "",
    title::String = "",
)::GLMakie.Figure
    # prepare plot
    GLMakie.activate!(; title = "plot_xac()")
    fig = GLMakie.Figure(; size = (800, 300))

    # create axis with customizable properties
    ax = GLMakie.Axis(
        fig[1, 1];
        xlabel             = xlabel,
        ylabel             = ylabel,
        title              = title,
        xminorticksvisible = true,
        xminorticks        = IntervalsBetween(10),
        xautolimitmargin   = (0, 0),
        yautolimitmargin   = (0, 0),
        _AXIS_LOCK_KWARGS...,
    )
    _style_axis!(ax)

    GLMakie.lines!(lags, m; linewidth = 1, color = :black)

    return fig
end

"""
    plot_heatmap(m; <keyword arguments>)

Plot a heatmap with customizable labels, styling, and optional threshold highlighting.

# Arguments

- `m::AbstractMatrix`: matrix containing values to plot as heatmap
- `x::AbstractVector`: x-axis coordinates for each column of the matrix
- `y::AbstractVector`: y-axis coordinates for each row of the matrix
- `xlabel::String=""`: x-axis label
- `ylabel::String=""`: y-axis label
- `title::String=""`: plot title
- `aspect::Symbol=:auto`: aspect ratio of the axes:
    - `:auto`: the heatmap fills the figure (axes in different units, e.g. time and frequency)
    - `:equal`: equal units on both axes (axes in the same units, e.g. a slice in mm: a circle is drawn as a circle)
- `cmap::Symbol=:bluesreds`: color map (e.g. `:viridis` or `:inferno` for magnitudes)
- `mono::Bool=false`: if `true`, use a monochrome palette (instead of `cmap`)
- `cb::Bool=true`: if `true`, show colorbar
- `cb_title::String=""`: colorbar title
- `threshold::Union{Nothing, Real, Tuple{Real, Real}}=nothing`: threshold for marking regions
    - if `Real`, use a single threshold value
    - if `Tuple{Real, Real}`, use a range for `:in` or `:bin` thresholding
- `threshold_type::Symbol=:neq`: rule for threshold-based highlighting:
    - `:eq`: draw region where values are not equal to threshold
    - `:neq`: draw region where values are equal to threshold
    - `:geq`: draw region where values are ≥ threshold
    - `:leq`: draw region where values are ≤ threshold
    - `:g`: draw region where values are > threshold
    - `:l`: draw region where values are < threshold
- `gui::Bool=true`: if `true`, the plot is interactive: position and value under the mouse cursor

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`plot_matrix()`

# Examples

```julia
e = epoch(eeg; ep_len = 1)
# epochs of one channel
plot_heatmap(trtm(e; ch = "Fz"); x = e.epoch_time, y = 1:nepochs(e), xlabel = "Time [s]",
    ylabel = "Epoch")
```
"""
function plot_heatmap(
    m::AbstractMatrix;
    x::AbstractVector,
    y::AbstractVector,
    xlabel::String = "",
    ylabel::String = "",
    title::String = "",
    aspect::Symbol = :auto,
    cmap::Symbol = :bluesreds,
    mono::Bool = false,
    cb::Bool = true,
    cb_title::String = "",
    threshold::Union{Nothing, Real, Tuple{Real, Real}} = nothing,
    threshold_type::Symbol = :neq,
    gui::Bool = true,
)::GLMakie.Figure
    # validate
    _check_var(aspect, [:auto, :equal], "aspect")
    size(m, 1) == length(y) || throw(
        ArgumentError(
            "Number of m rows ($(size(m, 1))) and y length ($(length(y))) must be equal.",
        ),
    )
    size(m, 2) == length(x) || throw(
        ArgumentError(
            "Number of m columns ($(size(m, 2))) and x length ($(length(x))) must be equal.",
        ),
    )

    # set color palette
    pal = _palette(cmap; mono = mono)

    # prepare plot
    GLMakie.activate!(; title = "plot_heatmap()")
    fig = GLMakie.Figure(; size = (800, 500))

    # create axis with customizable properties
    ax = GLMakie.Axis(
        fig[1, 1];
        xlabel = xlabel,
        ylabel = ylabel,
        title  = title,
        xticks = LinearTicks(10),
        yticks = LinearTicks(10),
        aspect = aspect === :equal ? DataAspect() : nothing,
        _AXIS_LOCK_KWARGS...,
    )
    _style_axis!(ax)

    hm = GLMakie.heatmap!(x, y, m'; colormap = pal)

    # plot colorbar
    cb && _colorbar!(
        fig[1, 2],
        hm;
        ax = ax,
        label = cb_title,
        labelsize = 16,
    )

    # apply thresholding
    if !isnothing(threshold)
        _, bm = seg_extract(m; threshold = threshold, threshold_type = threshold_type)
        reg = ones(size(m)) .* minimum(m)
        reg[bm] .= maximum(m)
        GLMakie.contour!(ax, x, y, reg'; levels = 1, color = :black, linewidth = 2)
    end

    # equal units: the width of the axis column follows the data aspect ratio and the figure is
    # resized to the layout (no empty space between the axis and the colorbar)
    if aspect === :equal
        dx = maximum(x) - minimum(x)
        dy = maximum(y) - minimum(y)
        dx > 0 && dy > 0 && GLMakie.colsize!(fig.layout, 1, GLMakie.Aspect(1, dx / dy))
        GLMakie.resize_to_layout!(fig)
    end

    gui && _hover_readout!(ax, nothing, _label_units(cb_title))

    return fig
end

"""
    plot_xac(obj; <keyword arguments>)

Calculate and plot the auto-correlation or auto-covariance of a channel (`acor()`, `acov()`) or the cross-correlation or cross-covariance of two channels (`xcor()`, `xcov()`) of a NEURO object, in one epoch.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch1::String`: channel name
- `ch2::Union{Nothing, String}=nothing`: second channel name; `nothing`: auto-correlation (auto-covariance) of `ch1`
- `type::Symbol=:cor`: `:cor` (correlation) or `:cov` (covariance)
- `ep::Int64=1`: epoch number
- `xlabel::String="Lag [s]"`, `ylabel::String="default"`, `title::String="default"`: labels and title
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used
- `gui::Bool=true`: if `true`, the plot is interactive: lag and value under the mouse cursor
- other keyword arguments (e.g. `l`, `demean`, `biased`) are passed to the calculating function

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`xcor()`, `xcov()`

# Examples

```julia
plot_xac(eeg; ch1 = "F3", ch2 = "F4")
```
"""
function plot_xac(
    obj::NA.NEURO;
    ch1::String,
    ch2::Union{Nothing, String} = nothing,
    type::Symbol = :cor,
    ep::Int64 = 1,
    xlabel::String = "Lag [s]",
    ylabel::String = "default",
    title::String = "default",
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    gui::Bool = true,
    kwargs...,
)::GLMakie.Figure
    _check_var(type, [:cor, :cov], "type")
    _, l1 =
        _plot_obj_ch1(obj, ch1; exclude_bad_channels = exclude_bad_channels, name = "ch1")
    ep = _plot_obj_ep(obj, ep)
    # epoch of the result: the cross-functions are calculated for the epoch ep only
    ep_r = ep
    name = type === :cor ? "correlation" : "covariance"
    if isnothing(ch2)
        r = (type === :cor ? acor : acov)(
            obj;
            ch = l1,
            exclude_bad_channels = false,
            kwargs...,
        )
        m = type === :cor ? r.autocor : r.autocov
        chs = l1
        tt = "Auto-$name, channel $l1"
    else
        _, l2 = _plot_obj_ch1(
            obj,
            ch2;
            exclude_bad_channels = exclude_bad_channels,
            name = "ch2",
        )
        r = (type === :cor ? xcor : xcov)(
            obj, obj;
            ch1 = l1, ch2 = l2, ep1 = ep, ep2 = ep,
            exclude_bad_channels = false,
            kwargs...,
        )
        m = r.xc
        ep_r = 1
        chs = "$(l1)–$(l2)"
        tt = "Cross-$name, $chs"
    end
    fig = plot_xac(
        m[1, :, ep_r], r.lags;
        xlabel = xlabel,
        ylabel = _plot_obj_dflt(ylabel, type === :cor ? "Correlation" : "Covariance"),
        title = _plot_obj_dflt(title, tt * "\n[epoch: $ep]"),
    )

    gui && _hover_readout!(fig, [chs]; xunits = "s")

    return fig
end
