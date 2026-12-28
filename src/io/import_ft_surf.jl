export import_ft_surf

# FieldTrip length units → mm
const _FT_SURF_UNIT_MM =
    Dict("m" => 1000.0, "dm" => 100.0, "cm" => 10.0, "mm" => 1.0, "um" => 0.001)
# FieldTrip coordinate systems → (frame, ALS orientation)
const _FT_SURF_FRAMES = Dict(
    "mni" => (:mni, false), "spm" => (:mni, false), "tal" => (:mni, false),
    "fsaverage" => (:mni, false), "acpc" => (:ras, false), "scanras" => (:ras, false),
    "neuromag" => (:head, false), "elekta" => (:head, false),
    "ctf" => (:head, true), "bti" => (:head, true), "4d" => (:head, true),
)

# meshes (struct with pos and tri) in a MAT variable: a struct, a struct array or a head
# model with boundaries (bnd); fields of the parent (unit, coordsys, cond, tissuelabel) are
# inherited
function _ft_meshes(x, parent::Dict = Dict{String, Any}())::Vector{Dict{String, Any}}
    out = Dict{String, Any}[]
    if x isa AbstractDict
        if haskey(x, "pos") && haskey(x, "tri")
            m = Dict{String, Any}(x)
            for k in ("unit", "coordsys")
                !haskey(m, k) && haskey(parent, k) && (m[k] = parent[k])
            end
            push!(out, m)
        elseif haskey(x, "bnd")
            ms = _ft_meshes(x["bnd"], Dict{String, Any}(x))
            cond = get(x, "cond", nothing)
            tl = get(x, "tissuelabel", nothing)
            for (i, m) in enumerate(ms)
                cond isa AbstractArray && length(cond) == length(ms) &&
                    (m["_conductivity"] = Float64(vec(cond)[i]))
                tl isa AbstractArray && length(tl) == length(ms) && !haskey(m, "tissue") &&
                    (m["tissue"] = vec(tl)[i])
            end
            append!(out, ms)
        end
    elseif x isa MAT.MatlabStructArray
        if "pos" in x.names && "tri" in x.names
            for i in eachindex(x["pos"])
                append!(
                    out,
                    _ft_meshes(Dict{String, Any}(n => x[n][i] for n in x.names), parent),
                )
            end
        end
    end
    return out
end

"""
    import_ft_surf(file_name; <keyword arguments>)

Load the triangle meshes of a FieldTrip MAT file and return them as `NeuroAnalyzer.SURFACE` objects: meshes (`mesh`, `bnd`, `surface`: structures with `pos` and `tri`) and boundaries of head models (`headmodel.bnd`, `vol.bnd`, e.g. the 3-layer BEM `standard_bem.mat`: scalp, skull, brain).

Coordinates are converted to mm (field `unit`). The coordinate system (field `coordsys`) gives the frame: `mni`, `spm`, `tal`, `fsaverage` → `:mni`; `acpc`, `scanras` → `:ras`; `neuromag` → `:head`; `ctf`, `bti`, `4d` → `:head`, rotated to the NeuroAnalyzer orientation (x towards RPA, y towards the nasion); otherwise `:unknown`. Triangles are oriented with normals pointing outwards (FieldTrip BEM surfaces point inwards). Per-vertex fields (e.g. `curv`, `sulc`, `hemisphere`) are kept as values; tissue labels and conductivities of head models are stored in the header (`:tissue`, `:conductivity`, S/m).

# Arguments

- `file_name::String`: name of the file to load (`.mat`)
- `unit::Union{Nothing, Symbol}=nothing`: unit of the coordinates (`:m`, `:cm`, `:mm`), overrides the unit of the file; `nothing`: unit of the file (mm if not given)
- `frame::Union{Nothing, Symbol}=nothing`: coordinate frame (`:ras`, `:tkr`, `:mni`, `:head`, `:unknown`), overrides the coordinate system of the file (no rotation), e.g. `frame = :mni` for the FieldTrip templates without `coordsys`; `nothing`: from the file

# Returns

- `Vector{NeuroAnalyzer.SURFACE}`: meshes in the order of the file (head models: order of the boundaries)

# See also

`import_ft()`, `import_bst_surf()`, `plot_surface()`
"""
function import_ft_surf(
    file_name::String;
    unit::Union{Nothing, Symbol} = nothing,
    frame::Union{Nothing, Symbol} = nothing,
)::Vector{NA.SURFACE}
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    lowercase(splitext(file_name)[2]) == ".mat" ||
        throw(ArgumentError("$file_name is not a MAT file."))
    isnothing(unit) || _check_var(unit, [:m, :cm, :mm], "unit")
    isnothing(frame) || frame in _MRI_FRAMES ||
        throw(ArgumentError("frame must be one of $(_MRI_FRAMES)."))
    d = try
        MAT.matread(file_name)
    catch err
        throw(ArgumentError("$file_name cannot be read: $(sprint(showerror, err))."))
    end
    meshes = reduce(
        vcat,
        [_ft_meshes(d[k]) for k in sort(collect(keys(d)))];
        init = Dict{String, Any}[],
    )
    isempty(meshes) &&
        throw(ArgumentError("$file_name contains no FieldTrip triangle meshes."))

    srfs = NA.SURFACE[]
    for (i, m) in enumerate(meshes)
        pos = m["pos"]
        tri = m["tri"]
        (pos isa AbstractMatrix{<:Real} && size(pos, 2) == 3 && !isempty(pos)) ||
            throw(
                ArgumentError("$file_name: mesh $i: pos must be a non-empty n × 3 matrix."),
            )
        (tri isa AbstractMatrix{<:Real} && size(tri, 2) == 3 && !isempty(tri)) ||
            throw(
                ArgumentError("$file_name: mesh $i: tri must be a non-empty m × 3 matrix."),
            )
        all(x -> isinteger(x) && 1 <= x <= size(pos, 1), tri) ||
            throw(
                ArgumentError("$file_name: mesh $i: tri contains invalid vertex indices."),
            )
        n = size(pos, 1)

        # unit
        u_file = get(m, "unit", nothing)
        u = if !isnothing(unit)
            string(unit)
        elseif u_file isa AbstractString && haskey(_FT_SURF_UNIT_MM, lowercase(u_file))
            lowercase(u_file)
        else
            _info("Mesh $i: no unit in the file, mm assumed")
            "mm"
        end
        v = _FT_SURF_UNIT_MM[u] .* Float64.(pos)

        # frame
        cs = get(m, "coordsys", nothing)
        cs = cs isa AbstractString ? lowercase(cs) : nothing
        f, als =
            isnothing(frame) ? get(_FT_SURF_FRAMES, something(cs, ""), (:unknown, false)) :
            (frame, false)
        als && (v = _als2ras(v))
        faces, flipped = _mesh_outward(v, Int64.(tri))

        # per-vertex values
        vals = Dict{Symbol, Matrix{Float64}}()
        for (k, x) in m
            k in ("pos", "tri", "nrm", "unit", "coordsys", "tissue") && continue
            startswith(k, "_") && continue
            x isa AbstractArray{<:Real} && ndims(x) <= 2 && size(x, 1) == n &&
                (vals[Symbol(k)] = Float64.(reshape(x, n, :)))
        end

        tissue = get(m, "tissue", nothing)
        header = Dict{Symbol, Any}(
            :file_name => file_name,
            :file_type => "FieldTrip mesh",
            :mesh => i,
            :unit => :mm,
            :coord_system => cs,
            :tissue => tissue isa AbstractString ? String(tissue) : nothing,
            :conductivity => get(m, "_conductivity", nothing),
        )
        lbl =
            m isa AbstractDict && haskey(m, "hemispherelabel") ? m["hemispherelabel"] :
            nothing
        lbl isa AbstractArray && (header[:hemisphere_label] = String.(vec(lbl)))
        _info(
            "Imported mesh $i: $(size(faces, 1)) triangles, $n vertices" *
            "$(isnothing(cs) ? "" : " ($cs)")$(flipped ? "; triangles reversed (normals outwards)" : "")",
        )
        push!(srfs, NA.SURFACE(v, faces; values = vals, frame = f, header = header))
    end
    return srfs
end
