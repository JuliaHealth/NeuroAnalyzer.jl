export import_surf

# FreeSurfer surface files: magic numbers (3 bytes, big-endian)
const _FS_TRIANGLE_MAGIC = 0xfffffe
const _FS_QUAD_MAGICS = (0xffffff, 0xfffffd)
# tags after the triangles
const _FS_TAG_OLD_USEREALRAS = 2
const _FS_TAG_CMDLINE = 3
const _FS_TAG_OLD_SURF_GEOM = 20

"""
    import_surf(file_name; <keyword arguments>)

Load a FreeSurfer triangle surface (e.g. `lh.white`, `rh.pial`, `lh.inflated`, BEM surfaces `outer_skin.surf`, `inner_skull.surf`) and return a `NeuroAnalyzer.SURFACE` object.

FreeSurfer stores surfaces in surface RAS (tkr) coordinates (mm): the coordinates of the conformed volume of the subject (e.g. `T1.mgz`) with the origin at its center. The volume geometry saved after the triangles gives `c_ras`, the scanner RAS coordinates of that center, so that:

- scanner RAS (`frame = :ras`, default): `c_ras` is added to the coordinates; the surface overlays `import_mgh(file_name)` of the same subject
- surface RAS (`frame = :tkr`, `tkr = true`): the coordinates of the file; the surface overlays `import_mgh(file_name; tkr = true)`

Files without volume geometry are kept in surface RAS (`frame = :tkr`). Files saved with scanner coordinates (`useRealRAS` = 1) are in scanner RAS (`frame = :ras`) regardless of `tkr`. Quadrangle surfaces (old FreeSurfer formats) are not supported.

# Arguments

- `file_name::String`: name of the file to load
- `tkr::Bool=false`: if `true`, keep surface RAS (tkr) coordinates instead of converting to scanner RAS

# Returns

- `NeuroAnalyzer.SURFACE`

# See also

`import_curv()`, `import_inflated()`, `import_annot()`, `export_surf()`, `plot_surface()`
"""
function import_surf(file_name::String; tkr::Bool = false)::NA.SURFACE
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    bytes = read(file_name)
    length(bytes) >= 3 ||
        throw(ArgumentError("$file_name is too short to be a FreeSurfer surface file."))
    magic = (UInt32(bytes[1]) << 16) | (UInt32(bytes[2]) << 8) | UInt32(bytes[3])
    magic in _FS_QUAD_MAGICS &&
        throw(
            ArgumentError("$file_name is a FreeSurfer quadrangle surface: not supported."),
        )
    magic == _FS_TRIANGLE_MAGIC ||
        throw(ArgumentError("$file_name is not a FreeSurfer triangle surface file."))

    io = IOBuffer(bytes)
    seek(io, 3)
    rd(T) = ntoh(read(io, T))
    # comment: "created by ..." terminated by two newlines
    comment = strip(readline(io))
    readline(io)
    bytesavailable(io) >= 8 ||
        throw(ArgumentError("$file_name is truncated (no vertex and triangle counts)."))
    nv = Int64(rd(Int32))
    nf = Int64(rd(Int32))
    (nv > 0 && nf > 0) ||
        throw(ArgumentError("$file_name has $nv vertices and $nf triangles."))
    bytesavailable(io) >= 12 * (nv + nf) ||
        throw(
            ArgumentError(
                "$file_name is truncated: $(bytesavailable(io)) of $(12 * (nv + nf)) data bytes.",
            ),
        )

    # vertices (Float32) and triangles (0-based Int32), row by row
    v = Matrix{Float64}(undef, nv, 3)
    for i = 1:nv, k = 1:3
        v[i, k] = Float64(rd(Float32))
    end
    faces = Matrix{Int64}(undef, nf, 3)
    for i = 1:nf, k = 1:3
        faces[i, k] = Int64(rd(Int32)) + 1
    end
    all(f -> 1 <= f <= nv, faces) ||
        throw(ArgumentError("$file_name has triangles with vertex indices out of range."))

    # optional tags: useRealRAS, volume geometry (text), command lines
    real_ras = false
    geom = Dict{String, String}()
    while bytesavailable(io) >= 4
        tag = rd(Int32)
        if tag == _FS_TAG_OLD_USEREALRAS && bytesavailable(io) >= 4
            real_ras = rd(Int32) == 1
        elseif tag == _FS_TAG_OLD_SURF_GEOM
            # 8 lines: valid, filename, volume, voxelsize, xras, yras, zras, cras
            for _ = 1:8
                eof(io) && break
                l = split(readline(io), '#')[1]
                kv = split(l, '='; limit = 2)
                length(kv) == 2 && (geom[strip(kv[1])] = strip(kv[2]))
            end
        elseif tag == _FS_TAG_CMDLINE && bytesavailable(io) >= 8
            n = rd(Int64)
            (0 <= n <= bytesavailable(io)) || break
            skip(io, n)
        else
            break
        end
    end
    _num(s) = parse.(Float64, split(s))
    valid = get(geom, "valid", "0") == "1"
    c_ras = valid && haskey(geom, "cras") ? _num(geom["cras"]) : nothing
    (isnothing(c_ras) || length(c_ras) == 3) || (c_ras = nothing)

    # coordinate frame
    if real_ras
        frame = :ras
    elseif tkr || isnothing(c_ras)
        frame = :tkr
    else
        v .+= c_ras'
        frame = :ras
    end

    _info(
        "Imported: $nf triangles, $nv vertices ($(frame === :ras ? "scanner RAS" : "surface RAS"))",
    )
    !tkr && !real_ras && isnothing(c_ras) &&
        _info("No volume geometry in the file: surface RAS coordinates are kept")

    header = Dict{Symbol, Any}(
        :file_name => file_name,
        :file_type => "FreeSurfer surface",
        :comment => String(comment),
        :use_real_ras => real_ras,
        :c_ras => c_ras,
        :volume_file => valid ? get(geom, "filename", nothing) : nothing,
        :volume_dim =>
            valid && haskey(geom, "volume") ? Int64.(_num(geom["volume"])) : nothing,
        :voxel_size =>
            valid && haskey(geom, "voxelsize") ? _num(geom["voxelsize"]) : nothing,
    )
    return NA.SURFACE(v, faces; frame = frame, header = header)
end
