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

# text of the readout: name of the line or row, time and amplitude
_hover_text(label::String, t::Real, v::Real, units::String)::String =
    label * "\n$(round(t; digits = 1)) ms\n$(round(v; sigdigits = 4)) $units"

"""
    _hover_readout!(fig, t, labels, units)

Show the name, time (ms) and amplitude of the signal under the mouse cursor in the main axis of a plot of averaged signals: of the nearest line (the lines drawn in the order of `labels`, at the times `t` in ms) or of the row of a heatmap (stacked epochs or channels). The function does not wait: the readout works in the window in which the figure is displayed.
"""
function _hover_readout!(
    fig::GLMakie.Figure,
    t::AbstractVector,
    labels::Vector{String},
    units::String,
)::Nothing
    ax = _main_axis(fig)
    plots = ax.scene.plots
    hm = findfirst(p -> p isa GLMakie.Heatmap, plots)
    if isnothing(hm)
        # (vertical lines, bands and peaks are other types of plots)
        xy = [p[1][] for p in plots if p isa GLMakie.Lines][1:length(labels)]
        s = permutedims(reduce(hcat, [last.(q) for q in xy]))
    else
        # shown values (e.g. smoothed), rows × samples
        s = permutedims(plots[hm][3][])
    end

    pt = GLMakie.Observable(GLMakie.Point2f(t[1], 0))
    txt = GLMakie.Observable(" ")
    vis = GLMakie.Observable(false)
    # the text is on the side of the point with more space
    align = GLMakie.Observable((:left, :bottom))
    offset = GLMakie.Observable(GLMakie.Vec2f(0, 0))
    lim = (; xautolimits = false, yautolimits = false)
    GLMakie.vlines!(
        ax, GLMakie.lift(first, pt);
        color = (:black, 0.5), linewidth = 1, visible = vis, lim...,
    )
    GLMakie.scatter!(
        ax, pt;
        color = :white, strokecolor = :black, strokewidth = 2, markersize = 10,
        visible = vis, lim...,
    )
    GLMakie.textlabel!(
        ax, pt;
        text = txt, text_align = align, offset = offset, fontsize = 14,
        background_color = (:white, 0.9), cornerradius = 4, padding = 5, visible = vis,
        lim...,
    )

    GLMakie.on(GLMakie.events(fig).mouseposition) do _
        r = nothing
        if GLMakie.is_mouseinside(ax.scene)
            x, y = GLMakie.mouseposition(ax.scene)
            if isnothing(hm)
                r = _hover_line(t, s, x, y)
            else
                i = round(Int64, y)
                r = 1 <= i <= size(s, 1) ? (i, argmin(abs.(t .- x))) : nothing
            end
        end
        if isnothing(r)
            vis[] && (vis[] = false)
        else
            i, k = r
            pt[] = GLMakie.Point2f(t[k], isnothing(hm) ? s[i, k] : i)
            txt[] = _hover_text(labels[i], t[k], s[i, k], units)
            # position of the point in the axis (0-1)
            p = GLMakie.Makie.project(ax.scene, pt[]) ./ ax.scene.viewport[].widths
            align[] = (p[1] < 0.5 ? :left : :right, p[2] < 0.5 ? :bottom : :top)
            offset[] = GLMakie.Vec2f(p[1] < 0.5 ? 14 : -14, p[2] < 0.5 ? 14 : -14)
            vis[] || (vis[] = true)
        end
        return GLMakie.Consume(false)
    end

    return nothing
end
