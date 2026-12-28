export plot_gridlocs

# ------------------------------------------------------------------------------
# Internal helpers
# ------------------------------------------------------------------------------

const _GRIDLOCS_X = Float64[
    -0.5, 0.0, 0.5,
    -1.0, -0.5, 0.0, 0.5, 1.0,
    -1.0, -0.5, 0.0, 0.5, 1.0,
    -1.0, -0.5, 0.0, 0.5, 1.0,
    -0.5, 0.0, 0.5,
]
const _GRIDLOCS_Y = Float64[
    1.0, 1.0, 1.0,
    0.5, 0.5, 0.5, 0.5, 0.5,
    0.0, 0.0, 0.0, 0.0, 0.0,
    -0.5, -0.5, -0.5, -0.5, -0.5,
    -1.0, -1.0, -1.0,
]
const _GRIDLOCS_LABELS = [
    "Fp1", "Fpz", "Fp2",
    "F7", "F3", "Fz", "F4", "F8",
    "T3", "C3", "Cz", "C4", "T4",
    "T5", "P3", "Pz", "P4", "T6",
    "O1", "Oz", "O2",
]

# 10-10 system (ACNS 2006; American Clinical Neurophysiology Society, 73 positions with the
# nasion and inion)
const _GRIDLOCS_1010 = [
    "Nz",
    "Fp1", "Fpz", "Fp2",
    "AF7", "AF3", "AFz", "AF4", "AF8",
    "F9", "F7", "F5", "F3", "F1", "Fz", "F2", "F4", "F6", "F8", "F10",
    "FT9", "FT7", "FC5", "FC3", "FC1", "FCz", "FC2", "FC4", "FC6", "FT8", "FT10",
    "T9", "T7", "C5", "C3", "C1", "Cz", "C2", "C4", "C6", "T8", "T10",
    "TP9", "TP7", "CP5", "CP3", "CP1", "CPz", "CP2", "CP4", "CP6", "TP8", "TP10",
    "P9", "P7", "P5", "P3", "P1", "Pz", "P2", "P4", "P6", "P8", "P10",
    "PO7", "PO3", "POz", "PO4", "PO8",
    "O1", "Oz", "O2",
    "Iz",
]

# rows of the 10-5 system (front to back, 10-10 rows at integers, intermediate rows at x.5);
# temporal prefixes belong to the rows of the same level (FT: FC, T: C, TP: CP, ...)
const _GRIDLOCS_ROWS = Dict(
    "N" => -1.0, "Fp" => 0.0, "AFp" => 0.5, "AF" => 1.0, "AFF" => 1.5, "F" => 2.0,
    "FFC" => 2.5, "FFT" => 2.5, "FC" => 3.0, "FT" => 3.0, "FCC" => 3.5, "FTT" => 3.5,
    "C" => 4.0, "T" => 4.0, "CCP" => 4.5, "TTP" => 4.5, "CP" => 5.0, "TP" => 5.0,
    "CPP" => 5.5, "TPP" => 5.5, "P" => 6.0, "PPO" => 6.5, "PO" => 7.0, "POO" => 7.5,
    "O" => 8.0, "OI" => 8.5, "I" => 9.0,
)

# grid position (column: left negative, z = 0; row) of a 10-10 / 10-5 label: odd numbers
# left, even right (1/2: ±1, ..., 9/10: ±5); "h": half a column towards the midline (C1h
# between Cz and C1)
function _gridlocs_pos(label::String)::Tuple{Float64, Float64}
    m = match(r"^([A-Za-z]+?)(z|\d+)(h?)$", label)
    isnothing(m) && throw(ArgumentError("Label $label is not a 10-10/10-5 label."))
    row = get(_GRIDLOCS_ROWS, m[1], nothing)
    isnothing(row) && throw(ArgumentError("Unknown row $(m[1]) of label $label."))
    m[2] == "z" && return (0.0, row)
    n = parse(Int64, m[2])
    col = (n + 1) ÷ 2 - (m[3] == "h" ? 0.5 : 0.0)
    return (isodd(n) ? -col : col, row)
end

# labels of the 10-5 system (standard_1005.elc without the aliases T3–T6, the mastoids,
# earlobes and preauricular points)
function _gridlocs_1005()::Vector{String}
    f = joinpath(NA._PATH, "locs", "standard_1005.elc")
    l = _silent(() -> import_locs(f)).label
    return [
        x for
        x in l if !(x in ("LPA", "RPA", "T3", "T4", "T5", "T6", "M1", "M2", "A1", "A2"))
    ]
end

# ------------------------------------------------------------------------------

"""
    plot_gridlocs(; <keyword arguments>)

Plot a simplified grid layout of the standard EEG electrode positions for reference.

- `"10-20"`: the 21 electrodes of the 10-20 system (old names T3/T4/T5/T6), with the outline of the head
- `"10-10"`: the 73 positions of the 10-10 system (ACNS 2006, with the nasion `Nz` and inion `Iz`)
- `"10-5"`: the 336 positions of the 10-5 system (Oostenveld & Praamstra 2001; intermediate rows `AFp`, `AFF`, `FFC`, …, and half positions `h`, e.g. `C1h` between `Cz` and `C1`)

In the 10-10 and 10-5 layouts, the electrodes are placed on a grid of rows (front to back: `Nz`, `Fp`, `AF`, `F`, `FC`, `C`, `CP`, `P`, `PO`, `O`, `Iz`) and columns (odd numbers left, even numbers right, `z` on the midline); the temporal positions (`FT`, `T`, `TP`) are in the rows of the same level.

# Arguments

- `system::String="10-20"`: `"10-20"`, `"10-10"` or `"10-5"`
- `mono::Bool=false`: if `true`, use a monochrome palette

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`plot_locs()`, `plot_locs3d()`, `plot_locs_nirs()`
"""
function plot_gridlocs(; system::String = "10-20", mono::Bool = false)::GLMakie.Figure
    _check_var(system, ["10-20", "10-10", "10-5"], "system")
    system == "10-20" || return _plot_gridlocs_grid(
        system == "10-10" ? _GRIDLOCS_1010 : _gridlocs_1005();
        mono = mono,
    )
    # set color palette
    pal = _palette(:darktest; mono = mono)

    ch_n = length(_GRIDLOCS_LABELS)
    cmap = _trace_colors(ch_n; mono = mono)

    # prepare plot
    GLMakie.activate!(; title = "plot_gridlocs()")
    fig = GLMakie.Figure(; size = (800, 800), figure_padding = 0)

    # create axis with customizable properties
    ax = GLMakie.Axis(
        fig[1, 1];
        aspect = 1,
        xlabel = "",
        ylabel = "",
        title  = "",
        _AXIS_LOCK_KWARGS...,
    )
    hidedecorations!(ax; grid = true)
    hidespines!(ax)
    GLMakie.xlims!(ax, (-1.2, 1.2))
    GLMakie.ylims!(ax, (-1.2, 1.2))
    _style_axis!(ax)

    # outer border — thin lines
    for (xs, ys) in [
        ([-1.0, 1.0], [-1.0, -1.0]),
        ([-1.0, 1.0], [1.0, 1.0]),
        ([-1.0, -1.0], [-1.0, 1.0]),
        ([1.0, 1.0], [-1.0, 1.0]),
    ]
        GLMakie.lines!(ax, xs, ys; color = :black, linewidth = 0.2)
    end

    # diagonal corner cuts
    for (xs, ys) in [
        ([-1.0, -0.5], [0.5, 1.0]),
        ([0.5, 1.0], [1.0, 0.5]),
        ([-1.0, -0.5], [-0.5, -1.0]),
        ([0.5, 1.0], [-1.0, -0.5]),
    ]
        GLMakie.lines!(ax, xs, ys; color = :black, linewidth = 0.5)
    end

    # horizontal grid lines
    for y in [-0.5, 0.0, 0.5]
        GLMakie.lines!(ax, [-1.0, 1.0], [y, y]; color = :black, linewidth = 0.5)
    end
    # partial horizontal lines at top and bottom (clipped by corners)
    GLMakie.lines!(ax, [-0.5, 0.5], [1.0, 1.0]; color = :black, linewidth = 0.5)
    GLMakie.lines!(ax, [-0.5, 0.5], [-1.0, -1.0]; color = :black, linewidth = 0.5)

    # vertical grid lines
    for x in [-0.5, 0.0, 0.5]
        GLMakie.lines!(ax, [x, x], [-1.0, 1.0]; color = :black, linewidth = 0.5)
    end
    # partial vertical lines at sides (clipped by corners)
    GLMakie.lines!(ax, [-1.0, -1.0], [-0.5, 0.5]; color = :black, linewidth = 0.5)
    GLMakie.lines!(ax, [1.0, 1.0], [-0.5, 0.5]; color = :black, linewidth = 0.5)

    # draw all channel markers in one call
    GLMakie.scatter!(
        ax, _GRIDLOCS_X, _GRIDLOCS_Y;
        color       = cmap,
        markersize  = 16.0,
        strokewidth = 2,
        strokecolor = :black,
    )

    # draw all labels in one call
    GLMakie.text!(
        ax,
        _GRIDLOCS_X .+ 0.015,
        _GRIDLOCS_Y .+ 0.015;
        text     = _GRIDLOCS_LABELS,
        fontsize = 16,
    )

    return fig
end

# grid layout of the 10-10 / 10-5 system
function _plot_gridlocs_grid(clabels::Vector{String}; mono::Bool = false)::GLMakie.Figure
    pos = _gridlocs_pos.(clabels)
    # columns -5 … 5 and rows -1 (Nz) … 9 (Iz) → [-1, 1] (C row on the horizontal midline)
    x = [p[1] / 5 for p in pos]
    y = [(4 - p[2]) / 5 for p in pos]
    ch_n = length(clabels)
    cmap = _trace_colors(ch_n; mono = mono)
    dense = ch_n > 100

    GLMakie.activate!(; title = "plot_gridlocs()")
    fig = GLMakie.Figure(; size = dense ? (1200, 1200) : (800, 800), figure_padding = 0)
    ax = GLMakie.Axis(
        fig[1, 1];
        aspect = 1,
        xlabel = "",
        ylabel = "",
        title  = "",
        _AXIS_LOCK_KWARGS...,
    )
    hidedecorations!(ax; grid = true)
    hidespines!(ax)
    GLMakie.xlims!(ax, (-1.15, 1.15))
    GLMakie.ylims!(ax, (-1.15, 1.15))
    _style_axis!(ax)

    # thin lines joining the electrodes of each row and column
    for yy in unique(y)
        xs = x[y .== yy]
        length(xs) > 1 && GLMakie.lines!(
            ax,
            [minimum(xs), maximum(xs)],
            [yy, yy];
            color = :black,
            linewidth = 0.3,
        )
    end
    for xx in unique(x)
        ys = y[x .== xx]
        length(ys) > 1 && GLMakie.lines!(
            ax,
            [xx, xx],
            [minimum(ys), maximum(ys)];
            color = :black,
            linewidth = 0.3,
        )
    end

    GLMakie.scatter!(
        ax, x, y;
        color       = cmap,
        markersize  = dense ? 9.0 : 14.0,
        strokewidth = 1,
        strokecolor = :black,
    )
    GLMakie.text!(
        ax,
        x .+ 0.012,
        y .+ 0.012;
        text     = clabels,
        fontsize = dense ? 8 : 13,
    )

    return fig
end
