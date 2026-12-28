export import_bst_surf

"""
    import_bst_surf(file_name)

Load a Brainstorm surface (`tess_*.mat`, e.g. `tess_head.mat`, `tess_innerskull.mat`, `tess_cortex_pial_low.mat`) and return a `NeuroAnalyzer.SURFACE` object.

Brainstorm stores surfaces in meters, in its subject coordinate system (SCS, the CTF convention): origin midway between the preauricular points (LPA, RPA), x axis towards the nasion, y axis towards LPA, z axis upwards. The coordinates are converted to mm and rotated to the NeuroAnalyzer orientation (x towards RPA, y towards the nasion, z upwards), `frame = :head`; landmarks of the same subject (`import_landmarks()` of `subjectimage_T1.mat`) are in the same coordinates. Triangles are oriented with normals pointing outwards (Brainstorm surfaces point inwards). The curvature and the sulcal map are kept as per-vertex values (`:curvature`, `:sulc`) if present.

# Arguments

- `file_name::String`: name of the file to load (`.mat`)

# Returns

- `NeuroAnalyzer.SURFACE`

# See also

`import_bst_mri()`, `import_ft_surf()`, `plot_surface()`
"""
function import_bst_surf(file_name::String)::NA.SURFACE
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    lowercase(splitext(file_name)[2]) == ".mat" ||
        throw(ArgumentError("$file_name is not a MAT file."))
    d = try
        MAT.matread(file_name)
    catch err
        throw(ArgumentError("$file_name cannot be read: $(sprint(showerror, err))."))
    end
    (haskey(d, "Vertices") && haskey(d, "Faces")) ||
        throw(
            ArgumentError(
                "$file_name is not a Brainstorm surface (no Vertices and Faces).",
            ),
        )
    vert = d["Vertices"]
    fc = d["Faces"]
    (vert isa AbstractMatrix{<:Real} && size(vert, 2) == 3 && !isempty(vert)) ||
        throw(ArgumentError("$file_name: Vertices must be a non-empty n × 3 matrix."))
    (fc isa AbstractMatrix{<:Real} && size(fc, 2) == 3 && !isempty(fc)) ||
        throw(ArgumentError("$file_name: Faces must be a non-empty m × 3 matrix."))
    all(x -> isinteger(x) && 1 <= x <= size(vert, 1), fc) ||
        throw(ArgumentError("$file_name: Faces contains invalid vertex indices."))

    # SCS (m, ALS) → mm, RAS orientation
    v = _als2ras(1000 .* Float64.(vert))
    faces, flipped = _mesh_outward(v, Int64.(fc))

    # per-vertex values (empty in most template files)
    vals = Dict{Symbol, Matrix{Float64}}()
    for (k, s) in ("Curvature" => :curvature, "SulciMap" => :sulc)
        x = get(d, k, nothing)
        x isa AbstractArray{<:Real} && length(x) == size(v, 1) &&
            (vals[s] = reshape(Float64.(vec(x)), :, 1))
    end

    comment = get(d, "Comment", "")
    _info(
        "Imported: $(size(faces, 1)) triangles, $(size(v, 1)) vertices (Brainstorm SCS → head frame, mm)",
    )
    flipped && _info("Triangles reversed: normals point outwards")

    header = Dict{Symbol, Any}(
        :file_name => file_name,
        :file_type => "Brainstorm surface",
        :comment => comment isa AbstractString ? String(comment) : "",
        :coord_system => "SCS",
        :unit => :mm,
    )
    return NA.SURFACE(v, faces; values = vals, frame = :head, header = header)
end
