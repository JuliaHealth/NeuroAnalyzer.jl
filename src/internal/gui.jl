# commands that open the save file dialog of the system (separate programs, no GUI toolkit is
# loaded), in the order in which they are tried; `path`: proposed file. Each prints the chosen
# path, or nothing if the dialog is cancelled
function _save_dialog_cmds(
    path::String;
    os::Symbol = Sys.iswindows() ? :windows : Sys.isapple() ? :macos : :linux,
    desktop::String = get(ENV, "XDG_CURRENT_DESKTOP", ""),
)::Vector{Cmd}
    title = "Save image as"
    if os === :windows
        # the path is passed as an environment variable: no quoting in the script
        script = """
        Add-Type -AssemblyName System.Windows.Forms
        [Console]::OutputEncoding = [System.Text.Encoding]::UTF8
        \$d = New-Object System.Windows.Forms.SaveFileDialog
        \$d.Title = '$title'
        \$d.Filter = 'PNG image (*.png)|*.png'
        \$d.InitialDirectory = [System.IO.Path]::GetDirectoryName(\$env:NA_SAVE_PATH)
        \$d.FileName = [System.IO.Path]::GetFileName(\$env:NA_SAVE_PATH)
        if (\$d.ShowDialog() -eq 'OK') { [Console]::Out.Write(\$d.FileName) }
        """
        return [
            addenv(`powershell -NoProfile -STA -Command $script`, "NA_SAVE_PATH" => path),
        ]
    elseif os === :macos
        # the path is passed as arguments: no quoting in the script
        script = """
        on run argv
            try
                set f to choose file name with prompt "$title" default name (item 2 of argv) default location (POSIX file (item 1 of argv))
                return POSIX path of f
            on error number -128
                return ""
            end try
        end run
        """
        return [`osascript -e $script $(dirname(path)) $(basename(path))`]
    end
    kde = `kdialog --title $title --getsavefilename $path "PNG image (*.png)"`
    gnome = `zenity --file-selection --save --confirm-overwrite --title=$title --filename=$path --file-filter="PNG image | *.png"`
    return contains(uppercase(desktop), "KDE") ? [kde, gnome] : [gnome, kde]
end

# path chosen in the save file dialog, always with the extension .png; empty: the dialog was
# cancelled; nothing: no dialog is available
function _save_dialog(
    path::String;
    cmds::Vector{Cmd} = _save_dialog_cmds(path),
)::Union{Nothing, String}
    for cmd in cmds
        isnothing(Sys.which(first(cmd.exec))) && continue
        out = IOBuffer()
        p = run(
            pipeline(ignorestatus(cmd); stdin = devnull, stdout = out, stderr = devnull),
        )
        if success(p)
            f = String(chomp(String(take!(out))))
            (f == "" || lowercase(splitext(f)[2]) == ".png") && return f
            # the dialog asked about overwriting `f`, not this file
            f *= ".png"
            isfile(f) && throw(ArgumentError("File $f already exists."))
            return f
        end
        # kdialog and zenity: 1 if cancelled; any other failure: try the next program
        first(cmd.exec) in ("kdialog", "zenity") && p.exitcode == 1 && p.termsignal == 0 &&
            return ""
    end
    return nothing
end

# save a figure as PNG in a file chosen in the save file dialog; without a dialog: in `path`
# (by default a new file in the working directory)
function _save_figure(
    fig::GLMakie.Figure;
    path::String = joinpath(pwd(), Dates.format(now(), "yyyymmdd_HHMMSS") * ".png"),
    cmds::Vector{Cmd} = _save_dialog_cmds(path),
)::Nothing
    file_name = _save_dialog(path; cmds = cmds)
    if isnothing(file_name)
        _info("No save file dialog is available (kdialog or zenity on Linux)")
        file_name = path
    end
    file_name == "" && return nothing
    # explicit format: FileIO detects it from the (case-sensitive) extension
    GLMakie.save(FileIO.File{FileIO.format"PNG"}(file_name), fig.scene)
    _info("Image saved as $file_name")
    return nothing
end

_nill() = nothing

# show a figure (plots with gui = true) in a maximized GLMakie window and wait until it is
# closed; `screen`: a screen created by the caller (e.g. with its own title)
function _show_maximized(
    fig::GLMakie.Figure;
    screen::Union{Nothing, GLMakie.Screen} = nothing,
)::Nothing
    if isnothing(screen)
        screen = display(fig)
    else
        display(screen, fig)
    end
    try
        GLMakie.GLFW.MaximizeWindow(screen.glscreen)
    catch err
        _warn("Window could not be maximized: $(sprint(showerror, err))")
    end
    wait(screen)
    return nothing
end

# ------------------------------------------------------------------------------
# values under the mouse cursor in the plots with gui = true
# ------------------------------------------------------------------------------

# point of the lines `s` (lines × samples, at the times `t`) nearest to the cursor at (x, y):
# the sample nearest in time and, at that sample, the line nearest in amplitude;
# (line, sample) or `nothing` if there is no value
function _hover_line(
    t::AbstractVector,
    s::AbstractMatrix,
    x::Real,
    y::Real,
)::Union{Nothing, Tuple{Int64, Int64}}
    k = argmin(abs.(t .- x))
    d = [isfinite(v) ? abs(v - y) : Inf for v in @view(s[:, k])]
    i = argmin(d)
    return isfinite(d[i]) ? (i, k) : nothing
end

# value and its units; whole numbers (e.g. of epochs) without decimals
function _hover_value(v::Real, units::String)::String
    r = round(v; sigdigits = 4)
    return rstrip("$(isinteger(r) && abs(r) < 1e6 ? Int64(r) : r) $units")
end

# position on an axis (time or frequency)
_hover_pos(x::Real, units::String)::String =
    rstrip("$(round(x; digits = get(Dict("ms" => 1, "Hz" => 2), units, 3))) $units")

# text of the readout: name of the line or row, position on the x-axis and value
_hover_text(label::String, pos::String, v::Real, units::String)::String =
    label * "\n" * pos * "\n" * _hover_value(v, units)
_hover_text(
    label::String,
    x::Real,
    v::Real,
    units::String;
    xunits::String = "ms",
)::String = _hover_text(label, _hover_pos(x, xunits), v, units)

# names of the lines of a plot of several channels, in the order in which they are drawn
_hover_names(
    labels::Vector{String};
    avg::Bool = false,
    ci95::Bool = false,
)::Vector{String} = ci95 ? ["mean"] : avg ? [labels; "average"] : labels

# units in the label of an axis or a color bar, e.g. "μV" of "Amplitude [μV]"
function _label_units(label)::String
    u = match(r"\[(.+)\]", string(label))
    return isnothing(u) ? "" : String(u[1])
end

# axes of a figure in the order in which they were created (without polar and 3D axes)
_axes(fig::GLMakie.Figure)::Vector{GLMakie.Axis} =
    [c for c in fig.content if c isa GLMakie.Axis]

# marker of a point and its text in the axis `ax`, hidden at the beginning; returns the function
# that moves them, `show!(point, text)`, or hides them, `show!(nothing)`; `p0`: any point of the
# data; `line`: draw also a vertical line
function _hover_marker!(ax::GLMakie.Axis, p0::Tuple{Real, Real}; line::Bool = true)::Function
    pt = GLMakie.Observable(GLMakie.Point2f(p0))
    txt = GLMakie.Observable(" ")
    vis = GLMakie.Observable(false)
    # the text is on the side of the point with more space
    align = GLMakie.Observable((:left, :bottom))
    offset = GLMakie.Observable(GLMakie.Vec2f(0, 0))
    lim = (; xautolimits = false, yautolimits = false)
    plots = GLMakie.Makie.AbstractPlot[]
    line && push!(
        plots,
        GLMakie.vlines!(
            ax, GLMakie.lift(first, pt);
            color = (:black, 0.5), linewidth = 1, visible = vis, lim...,
        ),
    )
    push!(
        plots,
        GLMakie.scatter!(
            ax, pt;
            color = :white, strokecolor = :black, strokewidth = 2, markersize = 10,
            visible = vis, lim...,
        ),
        GLMakie.textlabel!(
            ax, pt;
            text = txt, text_align = align, offset = offset, fontsize = 14,
            background_color = (:white, 0.9), cornerradius = 4, padding = 5, visible = vis,
            lim...,
        ),
    )
    # above the other plots of the axis
    for (i, p) in enumerate(plots)
        GLMakie.translate!(p, 0, 0, 100 + i)
    end

    function show!(p::Union{Nothing, Tuple{Real, Real}}, text::String = "")::Nothing
        if isnothing(p)
            vis[] && (vis[] = false)
            return nothing
        end
        pt[] = GLMakie.Point2f(p)
        txt[] = text
        # position of the point in the axis (0-1); the projection is in the coordinates of
        # the scaled axes (e.g. log10)
        q = GLMakie.Point2f(map((f, v) -> f(v), (ax.xscale[], ax.yscale[]), p))
        q = GLMakie.Makie.project(ax.scene, q) ./ ax.scene.viewport[].widths
        align[] = (q[1] < 0.5 ? :left : :right, q[2] < 0.5 ? :bottom : :top)
        offset[] = GLMakie.Vec2f(q[1] < 0.5 ? 14 : -14, q[2] < 0.5 ? 14 : -14)
        vis[] || (vis[] = true)
        return nothing
    end
    return show!
end

# call `f(x, y)` (data coordinates, also of logarithmic axes) when the cursor moves in the axis
# `ax` and `f(nothing, nothing)` when it is outside of the axis
function _on_hover(f::Function, ax::GLMakie.Axis)::Nothing
    inv_scales = GLMakie.Makie.inverse_transform.((ax.xscale[], ax.yscale[]))
    GLMakie.on(GLMakie.events(ax.scene).mouseposition) do _
        if GLMakie.is_mouseinside(ax.scene)
            f(map((g, v) -> g(v), inv_scales, Tuple(GLMakie.mouseposition(ax.scene)))...)
        else
            f(nothing, nothing)
        end
        return GLMakie.Consume(false)
    end
    return nothing
end

"""
    _hover_readout!(ax, labels, units; <keyword arguments>)
    _hover_readout!(fig, labels, units; <keyword arguments>)

Show the name, position on the x-axis and value of the data under the mouse cursor in the axis of a plot: of the nearest line or of the cell of a heatmap (the first one drawn). The axes may be logarithmic. The function does not wait: the readout works in the window in which the figure is displayed. For points see `_hover_points!()`.

# Arguments

- `ax::GLMakie.Axis` or `fig::GLMakie.Figure` (its main axis); the lines must have the same x values
- `labels::Union{Nothing, Vector{String}}=nothing`: names of the lines (in the order in which they were drawn, further lines are not used) or of the rows of the heatmap (e.g. channels); `nothing`: the lines with a legend label, the rows are named by their y values (e.g. frequencies)
- `units::Union{Nothing, String}=nothing`: units of the values; `nothing`: from the y-axis label (lines), no units (heatmap)
- `xunits::Union{Nothing, String}=nothing`: units of the x-axis; `nothing`: from its label
- `yunits::Union{Nothing, String}=nothing`: units of the y-axis of a heatmap; `nothing`: from its label
- `xlabels::Union{Nothing, Vector{String}}=nothing`: names of the columns of the heatmap, instead of their x values

# Returns

- `Nothing`
"""
function _hover_readout!(
    ax::GLMakie.Axis,
    labels::Union{Nothing, Vector{String}} = nothing,
    units::Union{Nothing, String} = nothing;
    xunits::Union{Nothing, String} = nothing,
    yunits::Union{Nothing, String} = nothing,
    xlabels::Union{Nothing, Vector{String}} = nothing,
)::Nothing
    xu = something(xunits, _label_units(ax.xlabel[]))
    plots = ax.scene.plots
    hm = findfirst(p -> p isa GLMakie.Heatmap, plots)
    if isnothing(hm)
        # (vertical lines, bands and peaks are other types of plots)
        lns = [p for p in plots if p isa GLMakie.Lines]
        if isnothing(labels)
            # (shorter lines, e.g. of significant segments, are not data)
            lns = [p for p in lns if haskey(p.attributes, :label) && !isnothing(p.label[])]
            n = maximum(p -> length(p[1][]), lns)
            lns = [p for p in lns if length(p[1][]) == n]
            labels = [string(p.label[]) for p in lns]
        end
        xy = [p[1][] for p in lns[1:length(labels)]]
        t = first.(xy[1])
        s = permutedims(reduce(hcat, [last.(q) for q in xy]))
        vu = something(units, _label_units(ax.ylabel[]))
        y0 = something(findfirst(isfinite, s), 1)
        show! = _hover_marker!(ax, (t[1], s[y0]))
    else
        # centers of the cells and the shown values (e.g. smoothed), rows × samples
        t, rows = plots[hm].arg1[], plots[hm].arg2[]
        s = permutedims(plots[hm].arg3[])
        vu = something(units, "")
        yu = something(yunits, _label_units(ax.ylabel[]))
        isnothing(labels) && (labels = [_hover_pos(r, yu) for r in rows])
        show! = _hover_marker!(ax, (t[1], rows[1]); line = isnothing(xlabels))
    end

    _on_hover(ax) do x, y
        isnothing(x) && return show!(nothing)
        if isnothing(hm)
            r = _hover_line(t, s, x, y)
        else
            # (values that are not drawn, e.g. below a threshold: NaN)
            r = (argmin(abs.(rows .- y)), argmin(abs.(t .- x)))
            isfinite(s[r...]) || (r = nothing)
        end
        isnothing(r) && return show!(nothing)
        i, k = r
        pos = isnothing(xlabels) ? _hover_pos(t[k], xu) : xlabels[k]
        return show!(
            (t[k], isnothing(hm) ? s[i, k] : rows[i]),
            _hover_text(labels[i], pos, s[i, k], vu),
        )
    end

    return nothing
end
_hover_readout!(fig::GLMakie.Figure, args...; kwargs...)::Nothing =
    _hover_readout!(_main_axis(fig), args...; kwargs...)

# show the text (`txt`) of the point (`x`, `y`) nearest to the mouse cursor (at most `r` pixels from
# it) in the linear axis `ax`, e.g. of an electrode or a subject
function _hover_points!(
    ax::GLMakie.Axis,
    x::AbstractVector,
    y::AbstractVector,
    txt::Vector{String};
    r::Real = 20,
)::Nothing
    isempty(x) && return nothing
    show! = _hover_marker!(ax, (x[1], y[1]); line = false)
    _on_hover(ax) do cx, cy
        isnothing(cx) && return show!(nothing)
        # pixels per unit of the axes
        px = ax.scene.viewport[].widths ./ ax.finallimits[].widths
        d, i = findmin(hypot.((x .- cx) .* px[1], (y .- cy) .* px[2]))
        return d <= r ? show!((x[i], y[i]), txt[i]) : show!(nothing)
    end
    return nothing
end
