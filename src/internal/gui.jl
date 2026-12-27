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
