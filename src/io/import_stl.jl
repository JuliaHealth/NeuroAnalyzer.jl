export import_stl

"""
    import_stl(file_name; <keyword arguments>)

Load an STL (stereolithography) file (binary or ASCII) and return a `NeuroAnalyzer.SURFACE` object.

STL files store each triangle with its own three vertices: vertices shared by several triangles (identical coordinates) are merged, so that the surface is a connected mesh. Triangles whose winding (vertex order) disagrees with the facet normal stored in the file are reversed (normals pointing outwards, if the stored normals do); triangles with repeated vertices (degenerate) are removed. STL files have no units: `unit` gives the unit of the coordinates, which are converted to mm.

# Arguments

- `file_name::String`: name of the file to load (`.stl`)
- `unit::Symbol=:mm`: unit of the coordinates in the file: `:mm`, `:cm` or `:m`
- `frame::Symbol=:unknown`: coordinate frame of the surface: `:ras`, `:tkr`, `:mni`, `:head` or `:unknown`

# Returns

- `NeuroAnalyzer.SURFACE`

# See also

`import_surf()`, `plot_surface()`
"""
function import_stl(
    file_name::String;
    unit::Symbol = :mm,
    frame::Symbol = :unknown,
)::NA.SURFACE
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    lowercase(splitext(file_name)[2]) == ".stl" ||
        throw(ArgumentError("$file_name is not an STL file."))
    _check_var(unit, [:mm, :cm, :m], "unit")
    frame in _MRI_FRAMES || throw(ArgumentError("frame must be one of $(_MRI_FRAMES)."))

    # binary STL: 80-byte header, number of triangles (UInt32), 50 bytes per triangle; an
    # ASCII file may also start with "solid", so the size of the file is checked
    fs = filesize(file_name)
    binary = fs >= 84 && open(file_name, "r") do fid
        seek(fid, 80)
        return fs == 84 + 50 * Int(ltoh(read(fid, UInt32)))
    end
    fmt = binary ? :STL_BINARY : :STL_ASCII
    msh = try
        FileIO.load(FileIO.File{FileIO.DataFormat{fmt}}(file_name))
    catch err
        throw(
            ArgumentError(
                "$file_name cannot be read as an STL file: $(sprint(showerror, err)).",
            ),
        )
    end
    pts = GeometryBasics.coordinates(msh)
    fcs = GeometryBasics.faces(msh)
    nrm = hasproperty(msh, :normal) ? msh.normal : nothing
    isempty(fcs) && throw(ArgumentError("$file_name contains no triangles."))

    vertices, faces, keep, n_flip = _stl_mesh(pts, fcs, nrm)
    n_degen = count(!, keep)
    faces = faces[keep, :]
    isempty(faces) &&
        throw(ArgumentError("$file_name contains no non-degenerate triangles."))

    # vertices not used by any triangle are removed (e.g. corners of degenerate triangles)
    used = sort(unique(vec(faces)))
    if length(used) < length(vertices)
        remap = zeros(Int64, length(vertices))
        remap[used] = 1:length(used)
        vertices = vertices[used]
        faces = remap[faces]
    end

    scale = unit === :mm ? 1.0 : unit === :cm ? 10.0 : 1000.0
    v = scale .* [vertices[i][k] for i in eachindex(vertices), k = 1:3]

    _info(
        "Imported: $(length(fcs)) triangles, $(length(pts)) vertices " *
        "→ $(size(faces, 1)) triangles, $(size(v, 1)) vertices",
    )
    n_flip > 0 && _info("$n_flip triangle(s) reversed to match the stored normals")
    n_degen > 0 && _info("$n_degen degenerate triangle(s) removed")

    header = Dict{Symbol, Any}(
        :file_name => file_name,
        :file_type => binary ? "STL (binary)" : "STL (ASCII)",
        :unit => unit,
    )
    return NA.SURFACE(v, faces; frame = frame, header = header)
end

# merged vertices and triangles (1-based vertex indices) of an STL mesh, with the
# triangles reversed where their winding disagrees with the stored facet normals `nrm`
# (one per corner; `nothing`: not checked) and a mask of the non-degenerate triangles
function _stl_mesh(
    pts::AbstractVector,
    fcs::AbstractVector,
    nrm::Union{Nothing, AbstractVector},
)::Tuple{Vector{NTuple{3, Float64}}, Matrix{Int64}, BitVector, Int64}
    # merge identical vertices
    vidx = Dict{eltype(pts), Int64}()
    sizehint!(vidx, length(pts) ÷ 4)
    vertices = NTuple{3, Float64}[]
    pidx = Vector{Int64}(undef, length(pts))
    for (i, p) in enumerate(pts)
        k = get(vidx, p, 0)
        if k == 0
            push!(vertices, (Float64(p[1]), Float64(p[2]), Float64(p[3])))
            k = length(vertices)
            vidx[p] = k
        end
        pidx[i] = k
    end

    faces = Matrix{Int64}(undef, length(fcs), 3)
    keep = trues(length(fcs))
    n_flip = 0
    @inbounds for (j, f) in enumerate(fcs)
        c1 = Int64(GeometryBasics.value(f[1]))
        v1 = pidx[c1]
        v2 = pidx[Int64(GeometryBasics.value(f[2]))]
        v3 = pidx[Int64(GeometryBasics.value(f[3]))]
        # degenerate triangle: two corners at the same position
        if v1 == v2 || v2 == v3 || v1 == v3
            keep[j] = false
            continue
        end
        # winding vs the facet normal of the file (the same at the three corners)
        if !isnothing(nrm)
            n = nrm[c1]
            a, b, d = vertices[v1], vertices[v2], vertices[v3]
            e1 = (b[1] - a[1], b[2] - a[2], b[3] - a[3])
            e2 = (d[1] - a[1], d[2] - a[2], d[3] - a[3])
            cx = e1[2] * e2[3] - e1[3] * e2[2]
            cy = e1[3] * e2[1] - e1[1] * e2[3]
            cz = e1[1] * e2[2] - e1[2] * e2[1]
            if cx * n[1] + cy * n[2] + cz * n[3] < 0
                v2, v3 = v3, v2
                n_flip += 1
            end
        end
        faces[j, 1] = v1
        faces[j, 2] = v2
        faces[j, 3] = v3
    end

    return vertices, faces, keep, n_flip
end
