export plot_save

"""
    plot_save(fig; <keyword arguments>)

Saves plot as file (PNG/PDF/SVG).

PDF and SVG files are vector graphics: lines and text stay sharp at any size and may be edited, e.g. in Inkscape. The following are saved as raster images (embedded in the PDF or SVG file):

- 3D plots (e.g. `plot_topo3d()`, `plot_locs3d()`, `plot(mri; type = :volume)`): the whole figure
- plots inserted in another figure with `plot_compose()`, `add_plot!()` or `add_inset()`: the inserted plots
- any plot, if `raster = true`: the whole figure

For figures of publications set `width` (e.g. 90 mm for one column) and `font_size`: the plot is laid out again for this size, so that the text is readable. If the texts overlap (e.g. names of many channels), increase `height` or decrease `font_size`. `fig` itself is not changed.

# Arguments

- `fig::GLMakie.Figure`: figure to save
- `file_name::String`: output file path and name; file format is determined by the extension:
    - `.png`: Portable Network Graphics (lossless)
    - `.pdf`: Portable Document Format
    - `.svg`: Scalable Vector Graphics
- `width::Union{Nothing, Real}=nothing`: figure width in mm; `nothing`: from `height` (aspect ratio is kept), or from the size of `fig` (1 pixel is 1 point, i.e. 0.35 mm)
- `height::Union{Nothing, Real}=nothing`: figure height in mm; `nothing`: from `width` (aspect ratio is kept), or from the size of `fig`
- `font_size::Union{Nothing, Real}=nothing`: size of the standard text in points; larger and smaller texts (e.g. titles, tick labels), lines and markers are scaled by the same factor; `nothing`: the text is scaled together with the figure
- `dpi::Union{Nothing, Int64}=nothing`: resolution of PNG files and of raster images in PDF and SVG files, in dots per inch; `nothing`: 300, for PNG files without `width`, `height` and `font_size`: the size of `fig` in pixels
- `raster::Bool=false`: save the figure as a raster image also in PDF and SVG files, e.g. for long signals, whose vector files are very large

# Returns

- `Nothing`

# See also

`plot_compose()`

# Examples

```julia
fig = plot(psd(eeg; ch = "Fz"); gui = false)
plot_save(fig; file_name = "psd.png")
# one column of a journal, vector graphics
plot_save(fig; file_name = "psd.pdf", width = 90, font_size = 8)
# the same size, 600 dpi image
plot_save(fig; file_name = "psd.png", width = 90, font_size = 8, dpi = 600)
```
"""
function plot_save(
    fig::GLMakie.Figure;
    file_name::String,
    width::Union{Nothing, Real} = nothing,
    height::Union{Nothing, Real} = nothing,
    font_size::Union{Nothing, Real} = nothing,
    dpi::Union{Nothing, Int64} = nothing,
    raster::Bool = false,
)::Nothing
    # validate
    ext = lowercase(splitext(file_name)[2])
    ext in (".png", ".pdf", ".svg") || throw(
        ArgumentError("Unsupported file format \"$ext\"; must be .png, .pdf or .svg."),
    )
    for (name, v) in
        (("width", width), ("height", height), ("font_size", font_size), ("dpi", dpi))
        isnothing(v) || (isfinite(v) && v > 0) || throw(ArgumentError("$name must be > 0."))
    end
    isfile(file_name) && _warn("File $file_name will be overwritten.")

    fig_size = size(fig.scene)
    new_size, pt = _figure_layout(
        fig_size,
        GLMakie.Makie.to_value(fig.scene.theme.fontsize);
        width = width,
        height = height,
        font_size = font_size,
    )
    # PNG file without any size: one pixel of the figure is one pixel of the file
    as_is = all(isnothing, (width, height, font_size, dpi))
    # pixels of a raster image per pixel of the figure
    px = pt * something(dpi, 300) / 72

    try
        new_size == fig_size || GLMakie.resize!(fig, new_size...)
        new_size == fig_size || _check_figure_layout(fig)
        if ext == ".png"
            _save_png(fig, file_name; px = as_is ? nothing : px)
        elseif raster || _is_3d(fig)
            # CairoMakie cannot draw 3D plots correctly (no depth buffer, no volumes)
            _save_raster(fig, file_name; pt = pt, px = px)
        else
            GLMakie.save(
                # explicit format: FileIO detects it from the (case-sensitive) extension
                ext == ".pdf" ? FileIO.File{FileIO.format"PDF"}(file_name) :
                FileIO.File{FileIO.format"SVG"}(file_name),
                fig;
                backend = CairoMakie,
                pt_per_unit = pt,
            )
        end
    finally
        size(fig.scene) == fig_size || GLMakie.resize!(fig, fig_size...)
    end

    return nothing
end
