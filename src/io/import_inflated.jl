export import_curv
export import_inflated

# FreeSurfer per-vertex (curv) files: magic number of the new format (3 bytes, big-endian)
const _FS_CURV_MAGIC = 0xffffff

"""
    import_curv(file_name)

Load a FreeSurfer per-vertex data file in the curv format (e.g. `lh.curv`, `lh.sulc`, `lh.thickness`, `lh.area`, `lh.inflated.H`), one value per vertex of the surfaces of the same hemisphere (e.g. `lh.white`, `lh.pial`, `lh.inflated`).

Both the new format (32-bit floats) and the old format (16-bit integers / 100) are read.

# Arguments

- `file_name::String`: name of the file to load

# Returns

- `Vector{Float64}`: values (one per vertex)

# See also

`import_inflated()`, `import_annot()`, `import_surf()`, `plot_surface()`
"""
function import_curv(file_name::String)::Vector{Float64}
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    bytes = read(file_name)
    length(bytes) >= 6 ||
        throw(ArgumentError("$file_name is too short to be a FreeSurfer curv file."))

    io = IOBuffer(bytes)
    rd(T) = ntoh(read(io, T))
    rd3() =
        (Int64(read(io, UInt8)) << 16) | (Int64(read(io, UInt8)) << 8) |
        Int64(read(io, UInt8))
    magic = rd3()
    if magic == _FS_CURV_MAGIC
        # new format: vertices, faces, values per vertex (Int32), values (Float32)
        bytesavailable(io) >= 12 ||
            throw(ArgumentError("$file_name is truncated (no vertex and face counts)."))
        nv = Int64(rd(Int32))
        _ = rd(Int32)
        vpv = Int64(rd(Int32))
        vpv == 1 ||
            throw(
                ArgumentError(
                    "$file_name has $vpv values per vertex: only 1 is supported.",
                ),
            )
        nv > 0 || throw(ArgumentError("$file_name has $nv vertices."))
        bytesavailable(io) >= 4 * nv ||
            throw(
                ArgumentError(
                    "$file_name is truncated: $(bytesavailable(io)) of $(4 * nv) data bytes.",
                ),
            )
        x = Float64[rd(Float32) for _ = 1:nv]
    else
        # old format: vertices, faces (3 bytes), values (Int16 / 100)
        nv = magic
        _ = rd3()
        nv > 0 && bytesavailable(io) == 2 * nv ||
            throw(ArgumentError("$file_name is not a FreeSurfer curv file."))
        x = Float64[rd(Int16) / 100 for _ = 1:nv]
    end
    all(isfinite, x) || throw(ArgumentError("$file_name contains non-finite values."))

    return x
end

"""
    import_inflated(file_name; <keyword arguments>)

Load a FreeSurfer inflated surface (`lh.inflated`, `rh.inflated`) and return a `NeuroAnalyzer.SURFACE` object, with the per-vertex data used to shade it.

Inflated surfaces show the whole cortex, the sulci included, as a smooth surface; they are used to display per-vertex data (e.g. source estimates, thickness, statistical maps). The vertices are those of the other surfaces of the hemisphere (`?h.white`, `?h.pial`), in the same order, so their values apply to the inflated surface unchanged.

- values: the sulcal depth (`:sulc`, `?h.sulc`) and the curvature (`:curv`, `?h.curv`) of the same folder, if present (see `import_curv()`); positive: sulci, negative: gyri
- coordinates: the surface RAS (tkr) coordinates of the file, in mm; FreeSurfer centers both inflated hemispheres at x = 0, so they overlap; with `offset = true`, the left hemisphere is shifted to x ≤ 0 and the right hemisphere to x ≥ 0, so that `lh` and `rh` can be drawn together
- the inflated coordinates do not correspond to the anatomy: the frame is `:unknown`

# Arguments

- `file_name::String`: name of the file to load
- `values::Bool=true`: if `true`, add the sulcal depth and the curvature (`?h.sulc`, `?h.curv`) found in the folder of the surface
- `offset::Bool=true`: if `true`, shift the hemisphere along the x axis (left: x ≤ 0, right: x ≥ 0); the hemisphere is taken from the file name (`lh.*`, `rh.*`)

# Returns

- `NeuroAnalyzer.SURFACE`

# See also

`import_curv()`, `import_annot()`, `import_surf()`, `stc_surface()`, `plot_stc()`
"""
function import_inflated(
    file_name::String;
    values::Bool = true,
    offset::Bool = true,
)::NA.SURFACE
    srf = _silent(() -> import_surf(file_name; tkr = true))
    nv = size(srf.vertices, 1)

    # hemisphere: lh.* / rh.*
    b = lowercase(basename(file_name))
    hemi = startswith(b, "lh.") ? "lh" : startswith(b, "rh.") ? "rh" : ""

    # per-vertex data of the hemisphere: ?h.sulc, ?h.curv
    if values
        if isempty(hemi)
            _info(
                "Hemisphere unknown (file name not lh.* or rh.*): no sulcal depth and curvature added",
            )
        else
            for (k, f) in ((:sulc, "sulc"), (:curv, "curv"))
                fv = joinpath(dirname(file_name), "$hemi.$f")
                isfile(fv) || continue
                x = import_curv(fv)
                if length(x) == nv
                    srf.values[k] = reshape(x, :, 1)
                else
                    _warn("$fv has $(length(x)) values for $nv vertices: not added")
                end
            end
        end
    end

    # hemispheres side by side
    dx = 0.0
    if offset
        if isempty(hemi)
            _info("Hemisphere unknown (file name not lh.* or rh.*): no offset applied")
        else
            dx = hemi == "lh" ? -maximum(srf.vertices[:, 1]) : -minimum(srf.vertices[:, 1])
            srf.vertices[:, 1] .+= dx
        end
    end

    srf.frame = :unknown
    srf.header[:file_type] = "FreeSurfer inflated surface"
    srf.header[:surface_type] = "inflated"
    srf.header[:hemisphere] = hemi
    srf.header[:offset] = dx

    _info(
        "Imported: $(size(srf.faces, 1)) triangles, $nv vertices" *
        (
            isempty(srf.values) ? "" :
            " ($(join(string.(sort(collect(keys(srf.values)))), ", ")))"
        ),
    )

    return srf
end
