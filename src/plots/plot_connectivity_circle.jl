export plot_connectivity_circle

"""
    plot_connectivity_circle(m; <keyword arguments>)

Plot a circular connectivity diagram for a matrix of connectivities.

The upper triangle of the matrix is drawn (red: positive, blue: negative values). The width of a line is proportional to the absolute value of the connection; the strongest connection (the diagonal is not used) has the largest width.

# Arguments

- `m::AbstractMatrix`: connectivity matrix (must be square, channel vs. channel)
- `clabels::Vector{String}`: channels labels (must match matrix dimensions)
- `title::String=""`: plot title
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

`pli()`, `fc_matrix()`, `plot_matrix()`
"""
function plot_connectivity_circle(
    m::AbstractMatrix;
    clabels::Vector{String},
    title::String = "",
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
            _check_tuple(threshold, extrema(m), "threshold")
        else
            threshold isa Real ||
                throw(
                    ArgumentError(
                        "threshold must contain a single value for :$threshold_type.",
                    ),
                )
        end
    end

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
    t = range(π, -π; length = size(m, 1) + 1)
    pos_x = [cos(t[idx]) for idx = 1:size(m, 1)]
    pos_y = [sin(t[idx]) for idx = 1:size(m, 1)]

    # largest absolute value of the connections (upper triangle, without the diagonal, e.g. 1
    # for ISPC): scale of the line widths
    m_max = maximum(
        (abs(m[i, j]) for j in axes(m, 2) for i = 1:(j - 1) if isfinite(m[i, j]));
        init = 0.0,
    )
    m_max > 0 || (m_max = 1.0)

    # prepare plot
    GLMakie.activate!(; title = "plot_connectivity_circle()")
    plot_size = (800, 800)
    fig = GLMakie.Figure(; size = plot_size, figure_padding = 0)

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

    # set axis limits
    GLMakie.xlims!(ax, (-1.5, 1.5))
    GLMakie.ylims!(ax, (-1.5, 1.5))

    # draw connections (upper triangle) that pass the threshold
    s = size(m, 1)
    for idx1 = 1:s
        for idx2 = (idx1 + 1):s
            _keep(m[idx1, idx2]) || continue

            # calculate midpoint and curvature
            mid_x = (pos_x[idx1] + pos_x[idx2]) / 2
            mid_y = (pos_y[idx1] + pos_y[idx2]) / 2
            d = sqrt((pos_x[idx2] - pos_x[idx1])^2 + (pos_y[idx2] - pos_y[idx1])^2)
            c = (mid_x * (1 - d * 0.5), mid_y * (1 - d * 0.5))

            # draw curved connection
            px = [pos_x[idx1], c[1], pos_x[idx2]]
            py = [pos_y[idx1], c[2], pos_y[idx2]]
            x_vals, y_vals = _bernstein_poly(px, py; steps = 50)

            col = :black
            m[idx1, idx2] < 0 && (col = :blue)
            m[idx1, idx2] > 0 && (col = :red)
            GLMakie.lines!(
                ax,
                x_vals,
                y_vals;
                color = col,
                linewidth = 10 * abs(m[idx1, idx2]) / m_max,
                alpha = 0.5,
            )
        end
    end

    # draw channel markers
    for idx = 1:s
        GLMakie.scatter!(
            ax,
            pos_x[idx],
            pos_y[idx];
            color = :black,
            markersize = 15,
        )
    end

    # draw channel labels
    ang = t[1:(end - 1)]
    for idx in axes(clabels, 1)
        if _bin(ang[idx], (-π / 2, π / 2))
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

    return fig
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
```
"""
function plot_connectivity_circle(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    measure::Symbol = :pli,
    ep::Int64 = 1,
    title::String = "default",
    threshold::Union{Nothing, Real, Tuple{Real, Real}} = nothing,
    threshold_type::Symbol = :neq,
    exclude_bad_channels::Bool = NA.exclude_bad_channels,
)::GLMakie.Figure
    _check_var(measure, [:pli, :ispc], "measure")
    ch = _plot_obj_ch(obj, ch; exclude_bad_channels = exclude_bad_channels, min_n = 2)
    ep = _plot_obj_ep(obj, ep)
    clabels = labels(obj)[ch]
    m =
        measure === :pli ? pli(obj; ch = clabels, exclude_bad_channels = false) :
        ispc(obj; ch = clabels, exclude_bad_channels = false).ispcv
    return plot_connectivity_circle(
        m[:, :, ep];
        clabels = clabels,
        title = _plot_obj_dflt(title, "$(uppercase(string(measure))) [epoch: $ep]"),
        threshold = threshold,
        threshold_type = threshold_type,
    )
end
