export import_src

# FIFF source space types (FIFFV_MNE_SPACE_*) and identifiers of the cortical surfaces
const _FIFF_SRC_TYPE = Dict(1 => :surface, 2 => :volume, 3 => :discrete)
const _FIFF_SRC_HEMI = Dict(101 => :lh, 102 => :rh)

"""
    import_src(file_name)

Load a source space of MNE-Python (`*-src.fif`, e.g. `sample-oct-6-src.fif` made by `setup_source_space()`, `sample-vol-5-src.fif` made by `setup_volume_source_space()`) and return a `NeuroAnalyzer.SOURCESPACE` object.

Only the sources in use are kept (e.g. 4098 of about 155000 vertices of each white matter surface for `oct-6`), in the order of the file (cortical surfaces: left, right hemisphere), the order of the columns of the forward solutions. For each source: position (m converted to mm), normal (cortical surfaces: normal to the white matter surface), space and index of the vertex in the full surface or grid of its space (1-based). Triangles between the sources (cortical surfaces) are renumbered to the sources of their space; triangles with sources excluded after the triangulation (e.g. sources too close to the inner skull in forward solutions) are dropped. Volume grids: the grid size and the transform from the grid voxels to the coordinates (mm) are stored in `header[:spaces]`. Source spaces with patch information (`mne_source_space_nearest`) give the normals of the cortical patches (`header[:patch_normals]`: normalized sum of the normals of the vertices nearest to each source, used by `inverse_operator()`). The coordinate frame is `:tkr` (MRI surface RAS, the frame of the FreeSurfer surfaces and of `import_bem()`) or `:head`.

# Arguments

- `file_name::String`: name of the file to load (`.fif`, `.fif.gz`)

# Returns

- `NeuroAnalyzer.SOURCESPACE`

# See also

`export_src()`, `source_space()`, `source_space_volume()`, `import_stc()`
"""
function import_src(file_name::String)::NA.SOURCESPACE
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    _is_fiff_name(file_name) ||
        throw(ArgumentError("$file_name is not a FIFF file (.fif, .fif.gz)."))

    _, _, _, fo = _fiff_read_tags(file_name; skip = _FIFF_SRC_SKIP)
    return _fiff_src(fo, file_name)
end

# tags of the source spaces that are not imported (large matrices of the volume source spaces
# and the full surfaces)
const _FIFF_SRC_SKIP = [
    "data_buffer",
    "mne_source_space_dist",
    "mne_source_space_interpolator",
    "mne_source_space_nearest_dist",
    "mne_source_space_neighbors",
    "mne_source_space_triangles",
    "mne_source_space_vertices",
]

# sums of the normals n of the vertices nearest to each source (nearest: 0-based numbers of the
# source vertices; row: vertex → source, 0: not a source)
function _patch_normals(
    n::Matrix{Float64},
    nearest::Vector{Int64},
    row::Vector{Int64},
    n_src::Int64,
)::Matrix{Float64}
    acc = zeros(n_src, 3)
    for c = 1:3, (j, v) in enumerate(nearest)
        r = 0 <= v < length(row) ? row[v + 1] : 0
        r > 0 && (acc[r, c] += n[j, c])
    end
    return acc
end

# source spaces of a FIFF object (see _fiff_read_tags())
function _fiff_src(fo::Vector{Any}, file_name::String)::NA.SOURCESPACE
    insts = _fiff_instances(fo, "mne_source_space")
    isempty(insts) && throw(ArgumentError("$file_name contains no source spaces."))

    pos = Matrix{Float64}[]
    nn = Matrix{Float64}[]
    space = Int64[]
    vert = Int64[]
    names = Symbol[]
    kinds = Symbol[]
    tris = Matrix{Int64}[]
    info = Dict{Symbol, Any}[]
    frames = Symbol[]
    patch = Matrix{Float64}[]
    has_patch = false
    for (k, i) in enumerate(insts)
        g(t) = _fiff_get(fo, t; block = "mne_source_space", inst = i)
        rr = g("mne_source_space_points")
        rr isa AbstractMatrix ||
            throw(ArgumentError("$file_name: source space without points."))
        npt = size(rr, 1)
        sel = g("mne_source_space_selection")
        used = isnothing(sel) ? collect(1:npt) : findall(!=(0), vec(sel))
        isempty(used) &&
            throw(ArgumentError("$file_name: source space $k has no sources in use."))
        n = g("mne_source_space_normals")
        n isa AbstractMatrix && size(n) == size(rr) || (n = repeat([0.0 0.0 1.0], npt))
        t = g("mne_source_space_type")
        kind = isnothing(t) ? :surface : get(_FIFF_SRC_TYPE, Int(first(t)), :discrete)
        id = g("mne_source_space_id")
        id = isnothing(id) ? -1 : Int64(first(id))
        cf = g("mne_coord_frame")
        push!(frames, isnothing(cf) ? :tkr : get(_FIFF_FRAMES, Int(first(cf)), :unknown))

        # cortical patch statistics: normal of each source = normalized sum of the normals of
        # the vertices of its patch (the vertices nearest to it), as use_cps of MNE-Python
        nearest = g("mne_source_space_nearest")
        pn = Float64.(n[used, :])
        if !isnothing(nearest) && length(nearest) == npt
            row = zeros(Int64, npt)
            row[used] = 1:length(used)
            acc = _patch_normals(_f64(n), Int64.(vec(nearest)), row, length(used))
            nrm = sqrt.(sum(abs2, acc; dims = 2))
            ok = vec(nrm .> 0)
            pn[ok, :] = acc[ok, :] ./ nrm[ok]
            has_patch = true
        end
        push!(patch, pn)

        # triangles between the sources in use: vertex numbers of the full surface → sources
        ut = g("mne_source_space_use_triangles")
        if ut isa AbstractMatrix && !isempty(ut)
            remap = zeros(Int64, npt)
            remap[used] = 1:length(used)
            t_src = remap[Int64.(ut)]
            # sources excluded after the triangulation (e.g. too close to the inner skull in a
            # forward solution): triangles with excluded vertices are dropped
            keep = vec(all(!=(0), t_src; dims = 2))
            if !all(keep)
                _info(
                    "Source space $k: $(count(!, keep)) triangles with excluded sources dropped",
                )
                t_src = t_src[keep, :]
            end
        else
            t_src = zeros(Int64, 0, 3)
        end

        # volume grid: size and transform from the grid voxels to mm
        si = Dict{Symbol, Any}(:id => id, :npoints => npt)
        if kind === :volume
            dims = g("mne_source_space_voxel_dims")
            ct = filter(
                c -> c isa Tuple && length(c) == 6 && c[1] == 2001,
                _fiff_getall(fo, "coord_trans"; block = "mne_source_space", inst = i),
            )
            if isnothing(dims) || isempty(ct)
                kind = :discrete   # as MNE-Python: no grid information
            else
                si[:shape] = Int64.(vec(dims))
                si[:vox2mm] = [1000 .* ct[1][3] 1000 .* ct[1][4]; 0 0 0 1]
            end
        end
        name = kind === :surface ? get(_FIFF_SRC_HEMI, id, :surface) : kind
        # unique names: volume, volume_2, ...
        name in names && (
            name = Symbol(
                name,
                "_",
                count(x -> startswith(string(x), string(name)), names) + 1,
            )
        )

        push!(pos, 1000 .* Float64.(rr[used, :]))
        push!(nn, Float64.(n[used, :]))
        append!(space, fill(k, length(used)))
        append!(vert, used)
        push!(names, name)
        push!(kinds, kind)
        push!(tris, t_src)
        push!(info, si)
    end
    allequal(frames) ||
        throw(ArgumentError("$file_name: source spaces in different coordinate frames."))

    subj = _fiff_get(fo, "subj_his_id"; block = "mne_source_space")
    _info(
        "Imported: $(length(space)) sources in $(length(names)) space$(length(names) == 1 ? "" : "s") " *
        "($(join(["$(n): $(count(==(k), space))" for (k, n) in enumerate(names)], ", ")))",
    )
    header = Dict{Symbol, Any}(
        :file_name => file_name,
        :file_type => "FIFF",
        :subject => isnothing(subj) ? "" : String(subj),
        :spaces => info,
    )
    # patch normals (cortical patch statistics; normals for spaces without patch information)
    has_patch && (header[:patch_normals] = reduce(vcat, patch))
    return NA.SOURCESPACE(
        reduce(vcat, pos),
        reduce(vcat, nn),
        space,
        vert,
        names,
        kinds,
        tris,
        first(frames),
        header,
        String[],
    )
end
