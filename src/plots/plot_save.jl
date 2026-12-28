export plot_save

"""
    plot_save(fig; <keyword arguments>)

Saves plot as file (PNG/PDF).

# Arguments

- `fig::GLMakie.Figure`: figure to save
- `file_name::String`: output file path and name; file format is determined by the extension:
    - `.png`: Portable Network Graphics (lossless)
    - `.pdf`: Portable Document Format (the figure is rendered to a raster image embedded in the PDF)

# Returns

- `Nothing`

# See also

`plot_compose()`

# Examples

```julia
fig = plot_psd(eeg; ch = "Fz", gui = false)
plot_save(fig; file_name = "psd.png")
```
"""
function plot_save(fig::GLMakie.Figure; file_name::String)::Nothing
    # validate
    ext = lowercase(splitext(file_name)[2])
    ext in (".png", ".pdf") ||
        throw(ArgumentError("Unsupported file format \"$ext\"; must be .png or .pdf."))
    isfile(file_name) && _warn("File $file_name will be overwritten.")

    if ext == ".png"
        # explicit format: FileIO detects it from the (case-sensitive) extension
        GLMakie.save(FileIO.File{FileIO.format"PNG"}(file_name), fig)
    else
        # GLMakie cannot write PDF: render to PNG and embed the image in a PDF page
        img = plot2canvas(fig)
        pdf = Cairo.CairoPDFSurface(file_name, img.width, img.height)
        cr = Cairo.CairoContext(pdf)
        Cairo.set_source_surface(cr, img, 0, 0)
        Cairo.paint(cr)
        Cairo.finish(pdf)
    end

    return nothing
end
