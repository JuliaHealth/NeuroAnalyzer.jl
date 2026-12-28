export import_bem

# FIFF BEM surface identifiers (FIFFV_BEM_SURF_ID_*): name, innermost first
const _FIFF_BEM_SURF =
    Dict(1 => "inner_skull", 2 => "csf", 3 => "outer_skull", 4 => "scalp")
# FIFF BEM approximation (FIFFV_BEM_APPROX_*): collocation method
const _FIFF_BEM_APPROX = Dict(1 => :constant, 2 => :linear)
# default conductivities (S/m) of MNE-Python, innermost first: brain, skull, scalp
const _BEM_SIGMA = Dict(1 => [0.3], 3 => [0.3, 0.006, 0.3])

# BEM surface files of FreeSurfer/MNE (bem/ folder of a subject), innermost first
const _BEM_FILES = ("inner_skull", "outer_skull", "outer_skin")

"""
    import_bem(path; <keyword arguments>)
    import_bem(file_names; <keyword arguments>)

Load or assemble a boundary element model (BEM) and return a `NeuroAnalyzer.BEM` object.

A complete model (surfaces, conductivities and, optionally, the solution) is stored only in the FIFF files of MNE-Python:

- BEM model (`*-bem.fif`, e.g. `sample-5120-5120-5120-bem.fif`, `make_bem_model()`) or BEM solution (`*-bem-sol.fif`, `make_bem_solution()`); conductivities from the file (1 layer: 0.3 S/m; 3 layers: 0.3, 0.006, 0.3 S/m if missing); vertex coordinates converted from m to mm; vertex normals stored as `values[:normals]`; frame `:tkr` or `:head`

The surface files of a FreeSurfer subject (`bem/` folder, made by `mne watershed_bem` or `mne flash_bem`) are not models: each file holds one surface only (`inner_skull`, `outer_skull`, `outer_skin`, as FreeSurfer surfaces `.surf` or MNE ASCII triangles `.tri`; each can be loaded as a `SURFACE` with `import_surf(file_name; tkr = true)` or `import_tri()`). From them, a model is assembled: the surfaces are ordered by their names, the conductivities are given by `conductivity` (default: 1 layer: 0.3 S/m; 3 layers: 0.3, 0.006, 0.3 S/m), and there is no solution (`bem_solve()`). Two ways:

- the `bem/` folder: `.surf` is used if both `.surf` and `.tri` exist; 3 layers, or 1 layer (inner skull) with `layers = 1`
- a vector of surface files, innermost first; other surfaces (e.g. the cortex: `lh.white`, `rh.pial`) are not BEM surfaces and are not accepted (`import_surf()`)

Surfaces are ordered innermost first (inner skull, outer skull, scalp); MNE-Python FIFF files store them outermost first, the blocks of the solution matrix are reordered accordingly. Surfaces read from `.surf` and `.tri` files are in MRI surface RAS (`:tkr`), the frame of the MNE-Python BEM models. The model is checked when it is created (closed surfaces with the normals pointing outwards, ordered innermost first); if the surfaces cross, a warning is shown and the model must be repaired (`bem_repair()`).

# Arguments

- `path::String`: FIFF file (`.fif`, `.fif.gz`) or `bem/` folder
- `file_names::Vector{String}`: surface files `inner_skull`, `outer_skull`, `outer_skin` (`.surf`, `.tri`), innermost first
- `layers::Int64=3`: number of layers read from a `bem/` folder: 1 (inner skull) or 3
- `conductivity::Union{Nothing, AbstractVector{<:Real}}=nothing`: conductivities (S/m), innermost first; `nothing`: from the FIFF file, otherwise 1 layer: 0.3; 3 layers: 0.3, 0.006, 0.3

# Returns

- `NeuroAnalyzer.BEM`

# See also

`bem_decimate()`, `bem_repair()`, `bem_solve()`, `export_bem()`, `forward()`, `dipole_fit()`
"""
function import_bem(
    path::String;
    layers::Int64 = 3,
    conductivity::Union{Nothing, AbstractVector{<:Real}} = nothing,
)::NA.BEM
    if isdir(path)
        layers in (1, 3) || throw(ArgumentError("layers must be 1 or 3."))
        files = String[]
        for n in _BEM_FILES[1:layers]
            f = findfirst(isfile, [joinpath(path, n * e) for e in (".surf", ".tri")])
            isnothing(f) &&
                throw(ArgumentError("$path: $n.surf or $n.tri not found."))
            push!(files, joinpath(path, n * (".surf", ".tri")[f]))
        end
        bem = import_bem(files; conductivity = conductivity)
        bem.header[:file_name] = path
        return bem
    end
    bem = _import_bem_fiff(path)
    if !isnothing(conductivity)
        bem = NA.BEM(
            bem.surfaces,
            conductivity;
            solution = bem.solution,
            method = bem.method,
            header = bem.header,
        )
    end
    return bem
end

function import_bem(
    file_names::AbstractVector{<:AbstractString};
    conductivity::Union{Nothing, AbstractVector{<:Real}} = nothing,
)::NA.BEM
    isempty(file_names) && throw(ArgumentError("file_names must not be empty."))
    if isnothing(conductivity)
        haskey(_BEM_SIGMA, length(file_names)) || throw(
            ArgumentError("conductivity must be given for $(length(file_names)) layers."),
        )
        conductivity = _BEM_SIGMA[length(file_names)]
    end
    surfs = NA.SURFACE[]
    for f in file_names
        # BEM surfaces only (not cortical surfaces, e.g. lh.white, rh.pial: import_surf())
        splitext(basename(f))[1] in _BEM_FILES || throw(
            ArgumentError(
                "$f is not a BEM surface ($(join(_BEM_FILES, ", ")); .surf or .tri); " *
                "other surfaces can be loaded with import_surf() or import_tri().",
            ),
        )
        ext = lowercase(splitext(f)[2])
        s = if ext == ".surf"
            import_surf(String(f); tkr = true)
        elseif ext == ".tri"
            import_tri(String(f))
        else
            throw(ArgumentError("$f: BEM surfaces must be .surf or .tri files."))
        end
        n = splitext(basename(f))[1]
        s.header[:surface] = n == "outer_skin" ? "scalp" : n
        push!(surfs, s)
    end
    bem = NA.BEM(
        surfs,
        conductivity;
        header = Dict{Symbol, Any}(:files => String.(file_names), :file_type => "surfaces"),
    )
    _info("Imported: BEM, $(length(surfs)) layer$(length(surfs) == 1 ? "" : "s")")
    _bem_warn_crossings(bem)
    return bem
end

# MNE-Python FIFF: BEM surfaces and solution
function _import_bem_fiff(file_name::String)::NA.BEM
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    _is_fiff_name(file_name) ||
        throw(
            ArgumentError(
                "$file_name is not a FIFF file (.fif, .fif.gz) or a bem/ folder.",
            ),
        )

    _, _, _, fo = _fiff_read_tags(file_name)
    insts = _fiff_instances(fo, "bem_surf")
    isempty(insts) && throw(ArgumentError("$file_name contains no BEM surfaces."))

    # coordinate frame of the model (MNE: MRI surface RAS)
    cf = _fiff_get(fo, "bem_coord_frame"; block = "bem")
    isnothing(cf) && (cf = _fiff_get(fo, "mne_coord_frame"; block = "bem_surf"))
    frame = isnothing(cf) ? :tkr : get(_FIFF_FRAMES, Int(first(cf)), :unknown)

    # surfaces, in file order
    ids = Int64[]
    sigma = Union{Nothing, Float64}[]
    surfs = NA.SURFACE[]
    for i in insts
        g(t) = _fiff_get(fo, t; block = "bem_surf", inst = i)
        nodes = g("bem_surf_nodes")
        tris = g("bem_surf_triangles")
        (nodes isa AbstractMatrix && tris isa AbstractMatrix) ||
            throw(ArgumentError("$file_name: BEM surface without vertices or triangles."))
        id = g("bem_surf_id")
        id = isnothing(id) ? 0 : Int64(first(id))
        s = g("bem_sigma")
        nn = g("bem_surf_normals")
        values = Dict{Symbol, Matrix{Float64}}()
        nn isa AbstractMatrix && size(nn) == size(nodes) &&
            (values[:normals] = Float64.(nn))
        name = get(_FIFF_BEM_SURF, id, "surface")
        push!(ids, id)
        # float32 in the file: shortest decimal representation (0.3, not 0.30000001192092896)
        push!(sigma, isnothing(s) ? nothing : parse(Float64, string(Float32(first(s)))))
        push!(
            surfs,
            NA.SURFACE(
                1000 .* Float64.(nodes),
                Int64.(tris);
                values = values,
                frame = frame,
                header = Dict{Symbol, Any}(
                    :surface => name,
                    :id => id,
                    :file_name => file_name,
                ),
            ),
        )
    end

    # innermost first: by identifier (brain < CSF < skull < head), otherwise reverse file order
    p =
        all(in(keys(_FIFF_BEM_SURF)), ids) && allunique(ids) ? sortperm(ids) :
        collect(length(ids):-1:1)
    surfs = surfs[p]
    sigma = sigma[p]
    if any(isnothing, sigma)
        haskey(_BEM_SIGMA, length(surfs)) ||
            throw(ArgumentError("$file_name: conductivities are missing."))
        _info("Conductivities are missing in the file, MNE-Python defaults are used")
        sigma = _BEM_SIGMA[length(surfs)]
    end

    # solution: blocks of rows/columns per surface (vertices or triangles) in file order
    sol = _fiff_get(fo, "bem_pot_solution"; block = "bem")
    approx = _fiff_get(fo, "bem_approx"; block = "bem")
    method =
        isnothing(approx) ? :linear : get(_FIFF_BEM_APPROX, Int(first(approx)), :unknown)
    method in _BEM_METHODS ||
        throw(ArgumentError("$file_name: unsupported BEM approximation $(first(approx))."))
    if isnothing(sol)
        sol = zeros(0, 0)
    else
        n = [
            method === :linear ? size(s.vertices, 1) : size(s.faces, 1) for
            s in surfs[invperm(p)]
        ]
        off = cumsum([0; n])
        blocks = [(off[i] + 1):off[i + 1] for i in eachindex(n)]
        idx = reduce(vcat, collect.(blocks[p]))
        sol = Float64.(sol)[idx, idx]
    end

    _info(
        "Imported: BEM, $(length(surfs)) layer$(length(surfs) == 1 ? "" : "s") " *
        "($(join([s.header[:surface] for s in surfs], ", "))), " *
        (isempty(sol) ? "no solution" : "solution $(size(sol, 1)) × $(size(sol, 2))"),
    )
    header = Dict{Symbol, Any}(
        :file_name => file_name,
        :file_type => "FIFF",
        :solver => isempty(sol) ? nothing : "MNE-Python",
        :surface_ids => ids[p],
    )
    bem = NA.BEM(surfs, Float64.(sigma); solution = sol, method = method, header = header)
    _bem_warn_crossings(bem)
    return bem
end
