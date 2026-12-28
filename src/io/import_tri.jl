export import_tri

"""
    import_tri(file_name; <keyword arguments>)

Load an MNE ASCII triangle surface (`.tri`, e.g. the BEM surfaces `inner_skull.tri`, `outer_skull.tri`, `outer_skin.tri` of MNE-C and `mne flash_bem`) and return a `NeuroAnalyzer.SURFACE` object.

The file holds the number of vertices, one line per vertex (x, y, z in mm, optionally preceded by the vertex number and followed by the normal), the number of triangles and one line per triangle (1-based vertex numbers, optionally preceded by the triangle number). The triangle orientation differs between programs: triangles are reordered, if needed, so that the normals point outwards. Vertex normals, if present, are stored as `values[:normals]`.

# Arguments

- `file_name::String`: name of the file to load
- `frame::Symbol=:tkr`: coordinate frame of the vertices (MNE: MRI surface RAS, `:tkr`)

# Returns

- `NeuroAnalyzer.SURFACE`

# See also

`import_surf()`, `import_bem()`
"""
function import_tri(file_name::String; frame::Symbol = :tkr)::NA.SURFACE
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    frame in _MRI_FRAMES || throw(ArgumentError("frame must be one of $(_MRI_FRAMES)."))

    lines = filter(!isempty, strip.(readlines(file_name)))
    num(s) = tryparse(Float64, s)
    bad() = throw(ArgumentError("$file_name is not an MNE ASCII triangle file (.tri)."))
    (isempty(lines) || isnothing(tryparse(Int64, lines[1]))) && bad()
    nv = parse(Int64, lines[1])
    nv > 0 && length(lines) >= nv + 2 || bad()
    nt = tryparse(Int64, lines[nv + 2])
    (isnothing(nt) || nt <= 0 || length(lines) < nv + 2 + nt) && bad()

    # vertices: 3 or 6 values (x, y, z [, normal]), with the vertex number: 4 or 7
    rows = [split(l) for l in lines[2:(nv + 1)]]
    nc = length(rows[1])
    nc in (3, 4, 6, 7) && all(r -> length(r) == nc, rows) || bad()
    i0 = nc in (4, 7) ? 1 : 0
    m = [num(r[i0 + j]) for r in rows, j = 1:(nc - i0)]
    any(isnothing, m) && bad()
    m = Float64.(m)
    vertices = m[:, 1:3]
    values = Dict{Symbol, Matrix{Float64}}()
    size(m, 2) == 6 && (values[:normals] = m[:, 4:6])

    # triangles: 3 vertex numbers, with the triangle number: 4
    rows = [split(l) for l in lines[(nv + 3):(nv + 2 + nt)]]
    tc = length(rows[1])
    tc in (3, 4) && all(r -> length(r) == tc, rows) || bad()
    f = [tryparse(Int64, r[tc - 3 + j]) for r in rows, j = 1:3]
    any(isnothing, f) && bad()
    faces = Int64.(f)
    all(x -> 1 <= x <= nv, faces) ||
        throw(ArgumentError("$file_name: triangles refer to vertices outside [1, $nv]."))

    # outward normals: positive signed volume
    faces, flipped = _mesh_outward(vertices, faces)

    _info("Imported: $nv vertices, $nt triangles")
    return NA.SURFACE(
        vertices,
        faces;
        values = values,
        frame = frame,
        header = Dict{Symbol, Any}(
            :file_name => file_name,
            :file_type => "MNE ASCII triangles",
            :reoriented => flipped,
        ),
    )
end
