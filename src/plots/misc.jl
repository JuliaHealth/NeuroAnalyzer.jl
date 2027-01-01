export plot_compose
export plot_empty
export add_inset
export add_plot!

"""
    plot_compose(vfig; <keyword arguments>)

Compose a grid of `GLMakie.Figure` plots into a single figure using the specified row × column layout.

The grid is filled row by row; if there are fewer plots than cells, the remaining cells are left empty. For other layouts (e.g. a plot over several columns) use `add_plot!()`.

# Arguments

- `vfig::Vector{GLMakie.Figure}`: plots to compose
- `layout::Tuple{Int64, Int64}`: grid dimensions as `(rows, columns)`

# Returns

- `GLMakie.Figure`: composite figure

# See also

`add_inset()`, `add_plot!()`, `plot_empty()`

# Examples

```julia
p1 = plot(psd(eeg; ch = "Fz"); gui = false)
p2 = plot(psd(eeg; ch = "Pz"); gui = false)
fig = plot_compose([p1, p2]; layout = (1, 2))
```
"""
function plot_compose(
    vfig::Vector{GLMakie.Figure};
    layout::Tuple{Int64, Int64},
)::GLMakie.Figure
    # validate that the layout can accommodate all provided plots.
    layout[1] * layout[2] >= length(vfig) ||
        throw(
            ArgumentError(
                "Layout ($(layout[1]) × $(layout[2])) must be ≥ number of plots ($(length(vfig))).",
            ),
        )

    plot_size = (0, 0)
    for idx in eachindex(vfig)
        s = size(vfig[idx].scene)
        prod(s) > prod(plot_size) && (plot_size = s)
    end

    # warn when plots have mismatched sizes — compositing works but may look uneven.
    for idx in eachindex(vfig)
        size(vfig[idx].scene) != plot_size &&
            _warn("For best results all plots should be $(plot_size[1])×$(plot_size[2]).")
    end

    # total canvas size: columns determine width, rows determine height
    canvas_size = (plot_size[1] * layout[2], plot_size[2] * layout[1])

    # build the composite figure using a GridLayout so axes are properly nested
    GLMakie.activate!(; title = "plot_compose()")
    pc = GLMakie.Figure(; size = canvas_size)
    gl = pc[1, 1] = GridLayout(layout[1], layout[2])
    for (idx, fig) in enumerate(vfig)
        # filled row by row; the remaining cells are left empty
        row, col = fldmod1(idx, layout[2])
        add_plot!(gl[row, col], fig)
    end

    return pc
end

"""
    plot_empty()

Return an empty `GLMakie.Figure`, useful for padding a grid of plots.

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`add_inset()`, `add_plot!()`, `plot_compose()`
"""
function plot_empty()::GLMakie.Figure
    return GLMakie.Figure()
end

"""
    add_inset(fig, pl; <keyword arguments>)

Add plot `pl` (typically a locations plot, e.g. `plot(obj, :locs; ps = :s)`) as an inset of `fig`. `pl` is rendered to an image whose white background is made transparent, so only its content (head outline, electrodes) is drawn.

# Arguments

- `fig::GLMakie.Figure`: primary plot (axis at `fig[1, 1]`)
- `pl::GLMakie.Figure`: plot to add
- `pos::Symbol=:rt`: inset position:
    - `:outside`: to the right of the plot (top-aligned)
    - `:rt`, `:lt`, `:rb`, `:lb`: inside the plot, in the right-top, left-top, right-bottom or left-bottom corner
- `width::Union{Nothing, Int64}=nothing`: inset width in pixels (aspect ratio is kept); `nothing`: the size of `pl`

# Returns

- `GLMakie.Figure`: `fig` with the inset (modified in place)

# See also

`add_plot!()`, `plot_compose()`, `plot_empty()`

# Examples

```julia
fig = plot(psd(eeg; ch = "Fz"); gui = false)
locs = plot(eeg, :locs; ch = "eeg", sch = "Fz", ps = :s, gui = false)
fig = add_inset(fig, locs; pos = :rt)
```
"""
function add_inset(
    fig::GLMakie.Figure,
    pl::GLMakie.Figure;
    pos::Symbol = :rt,
    width::Union{Nothing, Int64} = nothing,
)::GLMakie.Figure
    _figure_inset!(fig, pl; pos = pos, width = width)

    return fig
end

"""
    add_plot!(pos, pl)

Draw plot `pl` in a grid position of another figure, e.g. `add_plot!(fig[1, 1:2], pl)`. `pl` is rendered to an image, which is scaled to the size of the cell (aspect ratio is kept).

# Arguments

- `pos::Union{GLMakie.GridPosition, GLMakie.GridSubposition}`: grid position; may span several rows or columns
- `pl::GLMakie.Figure`: plot to draw

# Returns

- `Nothing`

# See also

`add_inset()`, `plot_compose()`, `plot_empty()`
"""
function add_plot!(
    pos::Union{GLMakie.GridPosition, GLMakie.GridSubposition},
    pl::GLMakie.Figure,
)::Nothing
    ax = GLMakie.Axis(pos; aspect = DataAspect(), _AXIS_LOCK_KWARGS...)
    hidedecorations!(ax)
    hidespines!(ax)
    # rotr90 aligns the image orientation with the y-up convention of the axis
    GLMakie.image!(ax, rotr90(GLMakie.colorbuffer(pl)))

    return nothing
end
