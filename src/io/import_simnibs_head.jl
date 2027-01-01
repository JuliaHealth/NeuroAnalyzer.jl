export import_simnibs_head

# surfaces of a SimNIBS head model, innermost first: name, name of the surface as in BEM
# models, tags of the tissues of the layer; each surface is the outer boundary of its layer
# and all layers inside it (:scalp: all tissues, i.e. also eyes, muscles, cartilage and fat)
const _SIMNIBS_LAYERS = (
    (:white, "white", [1]),
    (:grey, "grey", [2]),
    (:csf, "inner_skull", [3, 9]),
    (:skull, "outer_skull", [4, 7, 8]),
    (:scalp, "scalp", [5]),
)
# tags of tissues: 1–99 (electrodes: 100–499, gel and saline: 500–999)
const _SIMNIBS_TISSUES = 1:99

# number of nodes of the Gmsh element types: line, triangle, tetrahedron, point
const _MSH_NODES = Dict(1 => 2, 2 => 3, 4 => 4, 15 => 1)

# tetrahedral mesh of a Gmsh 2 binary file (.msh, written by SimNIBS): coordinates of the nodes
# (3 × nodes, mm), tetrahedra (4 × n, node indices) and their tags; the triangles are not
# returned (the surfaces are built from the tetrahedra)
function _read_msh(
    file_name::String,
)::Tuple{Matrix{Float64}, Matrix{Int32}, Vector{Int32}}
    bad(s) = throw(ArgumentError("$file_name cannot be read: $s."))
    open(file_name) do io
        readline(io) == "\$MeshFormat" || bad("it is not a Gmsh file (.msh)")
        fmt = split(readline(io))
        (length(fmt) == 3 && startswith(fmt[1], "2") && fmt[2] == "1" && fmt[3] == "8") ||
            bad("only binary files of the Gmsh format 2 (SimNIBS) are supported")
        try
            read(io, Int32) == 1 || bad("the byte order is not supported")
            # section: number of its nodes or elements
            section(s) = begin
                while readline(io) != s
                    eof(io) && bad("section $s not found")
                end
                return parse(Int64, readline(io))
            end
            # nodes: number (Int32), x, y, z (Float64)
            n = section("\$Nodes")
            b = read!(io, Matrix{UInt8}(undef, 28, n))
            id = vec(reinterpret(Int32, b[1:4, :]))
            xyz = Matrix{Float64}(reinterpret(Float64, b[5:28, :]))
            # elements: blocks of one type: header (type, number of elements, number of tags),
            # elements (number, tags, nodes)
            n = section("\$Elements")
            tets = Matrix{Int32}[]
            tags = Vector{Int32}[]
            done = 0
            while done < n
                type, m, nt = read!(io, Vector{Int32}(undef, 3))
                haskey(_MSH_NODES, type) && m > 0 && nt >= 0 ||
                    bad("unsupported elements (type $type)")
                x = read!(io, Matrix{Int32}(undef, 1 + nt + _MSH_NODES[type], m))
                if type == 4
                    nt > 0 || bad("the tetrahedra have no tissue tags")
                    push!(tets, x[(end - 3):end, :])
                    push!(tags, x[2, :])
                end
                done += m
            end
            isempty(tets) && bad("no tetrahedra")
            tet = reduce(hcat, tets)
            # node numbers → indices
            id == 1:length(id) || _msh_index!(tet, id)
            all(k -> 1 <= k <= length(id), tet) || bad("unknown nodes")
            return xyz, tet, reduce(vcat, tags)
        catch err
            err isa EOFError && bad("the file is not complete")
            rethrow()
        end
    end
end

# replace the node numbers by the indices of the nodes (0: unknown number)
function _msh_index!(tet::Matrix{Int32}, id::AbstractVector{Int32})::Nothing
    idx = Dict{Int32, Int32}(k => i for (i, k) in enumerate(id))
    for i in eachindex(tet)
        tet[i] = get(idx, tet[i], Int32(0))
    end
    return nothing
end

# nodes of the face k (opposite to the node k) of the tetrahedron t, in ascending order
@inline function _tet_face(tet::Matrix{Int32}, t::Int64, k::Int64)::NTuple{3, Int32}
    @inbounds a = tet[k == 1 ? 2 : 1, t]
    @inbounds b = tet[k <= 2 ? 3 : 2, t]
    @inbounds c = tet[k <= 3 ? 4 : 3, t]
    a, b = minmax(a, b)
    b, c = minmax(b, c)
    a, b = minmax(a, b)
    return a, b, c
end

# nodes of the face k of the tetrahedron t, the normal pointing out of the tetrahedron
function _tet_face_out(
    xyz::Matrix{Float64},
    tet::Matrix{Int32},
    t::Int64,
    k::Int64,
)::NTuple{3, Int64}
    a, b, c = Int64.(_tet_face(tet, t, k))
    d = tet[k, t]
    u, v, w = ntuple(3) do i
        n = (a, b, c)[i]
        return (xyz[1, n] - xyz[1, d], xyz[2, n] - xyz[2, d], xyz[3, n] - xyz[3, d])
    end
    det =
        u[1] * (v[2] * w[3] - v[3] * w[2]) - u[2] * (v[1] * w[3] - v[3] * w[1]) +
        u[3] * (v[1] * w[2] - v[2] * w[1])
    return det > 0 ? (a, b, c) : (a, c, b)
end

# faces of a tetrahedral mesh between tetrahedra of different layers (air: number of the layer
# of the tetrahedra outside the head, the highest): nodes (the normal points from the inner to
# the outer layer) and the layers on both sides (inner, outer)
function _tet_interfaces(
    xyz::Matrix{Float64},
    tet::Matrix{Int32},
    layer::Vector{Int64},
    air::Int64,
)::Tuple{Vector{NTuple{3, Int64}}, Vector{NTuple{2, Int64}}}
    # faces sorted by their smallest node (counting sort): the other two nodes, face number
    ptr = zeros(Int64, size(xyz, 2) + 1)
    for t in axes(tet, 2), k = 1:4
        layer[t] == air || (ptr[_tet_face(tet, t, k)[1] + 1] += 1)
    end
    cumsum!(ptr, ptr)
    pos = copy(ptr)
    fc = Vector{Tuple{Int32, Int32, Int64}}(undef, ptr[end])
    for t in axes(tet, 2), k = 1:4
        layer[t] == air && continue
        a, b, c = _tet_face(tet, t, k)
        pos[a] += 1
        fc[pos[a]] = (b, c, 4 * (t - 1) + k)
    end
    nodes = NTuple{3, Int64}[]
    sides = NTuple{2, Int64}[]
    for a in axes(xyz, 2)
        r = (ptr[a] + 1):ptr[a + 1]
        for i in r
            b, c, f = fc[i]
            t, k = fldmod1(f, 4)
            # layer on the other side of the face
            l = air
            for j in r
                if j != i && fc[j][1] == b && fc[j][2] == c
                    l = layer[fld1(fc[j][3], 4)]
                    break
                end
            end
            layer[t] < l || continue
            push!(nodes, _tet_face_out(xyz, tet, t, k))
            push!(sides, (layer[t], l))
        end
    end
    return nodes, sides
end

# first vertex of the connected part of the vertex i
function _part_root!(parent::Vector{Int64}, i::Int64)::Int64
    while parent[i] != i
        parent[i] = parent[parent[i]]
        i = parent[i]
    end
    return i
end

# triangles of the largest connected part of a surface (sharing at least one vertex)
function _largest_part(f::Vector{NTuple{3, Int64}}, n::Int64)::Vector{NTuple{3, Int64}}
    parent = collect(1:n)
    for (a, b, c) in f
        parent[_part_root!(parent, b)] = _part_root!(parent, a)
        parent[_part_root!(parent, c)] = _part_root!(parent, a)
    end
    r = [_part_root!(parent, t[1]) for t in f]
    num = zeros(Int64, n)
    for i in r
        num[i] += 1
    end
    return f[r .== argmax(num)]
end

# vertices (n × 3) of the triangles of a mesh and the triangles with their indices
function _surface_vertices(
    xyz::Matrix{Float64},
    f::Vector{NTuple{3, Int64}},
)::Tuple{Matrix{Float64}, Matrix{Int64}}
    used = falses(size(xyz, 2))
    for t in f, k in t
        used[k] = true
    end
    idx = cumsum(used)
    return permutedims(xyz[:, used]), [idx[t[j]] for t in f, j = 1:3]
end

# tissues of a head model (tag, name, color): label file of the segmentation (no rows if there
# is none)
function _simnibs_tissues(path::String)::DataFrame
    df = DataFrame(:tag => Int64[], :tissue => String[], :color => GLMakie.RGBf[])
    for f in readdir(path; join = true)
        occursin(r"^final_tissues_.*LUT\.txt$", basename(f)) || continue
        for l in eachline(f)
            m = match(r"^\s*(\d+)\s+(\S+)\s+(\d+)\s+(\d+)\s+(\d+)", l)
            isnothing(m) && continue
            rgb = parse.(Int64, (m[3], m[4], m[5])) ./ 255
            push!(df, (parse(Int64, m[1]), replace(m[2], "_" => " "), GLMakie.RGBf(rgb...)))
        end
        return df
    end
    return df
end

"""
    import_simnibs_head(path; <keyword arguments>)

Load a head model created by SimNIBS `charm`: the surfaces of the scalp, skull, cerebrospinal fluid, grey and white matter and the segmentation of the tissues, e.g. for plots, for the projection of electrodes on the scalp (`locs_project()`) and for coregistration (`coregister()`).

`path` is the folder of the head model (`m2m_<subject>`, with the mesh `<subject>.msh` and the segmentation `final_tissues.nii.gz`) or a mesh file (`.msh`, no segmentation).

Each surface is the outer boundary of a layer of the head and of everything inside it, so that the surfaces are closed and nested:

- `:scalp`: all tissues, i.e. the surface of the head (electrodes and gel of a simulation are not included)
- `:skull`: compact and spongy bone, cerebrospinal fluid, blood and brain, i.e. the outer surface of the skull
- `:csf`: cerebrospinal fluid, blood and brain, i.e. approximately the inner surface of the skull, with the spinal canal and the large blood vessels of the neck
- `:grey`: grey and white matter, i.e. the pial surface, with the cerebellum, brainstem and spinal cord
- `:white`: white matter

The surfaces are calculated from the tetrahedra of the mesh. The triangles stored in the file are not used: SimNIBS labels each boundary with one tissue only, so the triangles of one tissue are usually not a closed surface.

The coordinates of the surfaces and of the segmentation are the same: mm, in the space of the T1-weighted MRI of the subject (`frame = :ras`).

The surfaces are not suitable for a boundary element model (`NeuroAnalyzer.BEM`): they are too detailed, touch each other where there is no tissue between them and have holes (e.g. the foramina of the skull); use `run_freesurfer()`.

# Arguments

- `path::String`: folder of the head model (`m2m_<subject>`) or a mesh file (`.msh`)
- `surfaces::Vector{Symbol}=[:scalp, :skull, :csf, :grey, :white]`: surfaces to load; surfaces of tissues that are not in the mesh are skipped; an empty vector: no surfaces (the mesh is not read)
- `segmentation::Bool=true`: if `true`, load the segmentation of the tissues
- `largest::Bool=true`: if `true`, keep only the largest connected part of each surface, without e.g. air cavities, isolated pieces of tissue and vertebrae; `false`: all parts
- `frame::Symbol=:ras`: coordinate frame: `:ras` (space of the subject) or `:mni` (head model of the MNI template, `m2m_MNI152`)

# Returns

Named tuple:

- `surfaces::Dict{Symbol, NeuroAnalyzer.SURFACE}`: surfaces
- `segmentation::Union{Nothing, NeuroAnalyzer.MRI}`: segmentation: tags of the tissues, 0: background (`nothing` if there is no segmentation)
- `tissues::DataFrame`: tissues of the label file of the segmentation: `:tag`, `:tissue` (name), `:color` (no rows without the file)
- `header::Dict{Symbol, Any}`: `:program`, `:subject`, `:path`

# See also

`import_simnibs()`, `run_simnibs()`, `run_freesurfer()`

# Examples

```julia
head = import_simnibs_head("m2m_ernie")
plot(head.surfaces[:scalp])
lut = Dict(head.tissues.tag .=> head.tissues.color)
plot(head.segmentation; type = :volume, labels = true, lut = lut)
```
"""
function import_simnibs_head(
    path::String;
    surfaces::Vector{Symbol} = [:scalp, :skull, :csf, :grey, :white],
    segmentation::Bool = true,
    largest::Bool = true,
    frame::Symbol = :ras,
)::@NamedTuple{
    surfaces::Dict{Symbol, NA.SURFACE},
    segmentation::Union{Nothing, NA.MRI},
    tissues::DataFrame,
    header::Dict{Symbol, Any},
}
    # validate
    isdir(path) || isfile(path) ||
        throw(ArgumentError("Folder or file $path does not exist."))
    _check_var(frame, [:ras, :mni], "frame")
    names = [l[1] for l in _SIMNIBS_LAYERS]
    all(in(names), surfaces) ||
        throw(
            ArgumentError(
                "surfaces must be one or more of $(join(":" .* string.(reverse(names)), ", ")).",
            ),
        )

    # files of the head model
    if isdir(path)
        subject = replace(basename(rstrip(abspath(path), ['/', '\\'])), r"^m2m_" => "")
        f_msh = joinpath(path, subject * ".msh")
        if !isfile(f_msh)
            fs = filter(endswith(".msh"), readdir(path; join = true))
            length(fs) == 1 && (f_msh = fs[1])
        end
        f_seg = joinpath(path, "final_tissues.nii.gz")
        tissues = _simnibs_tissues(path)
    else
        lowercase(splitext(path)[2]) == ".msh" ||
            throw(ArgumentError("$path is not a mesh of a SimNIBS head model (.msh)."))
        subject = splitext(basename(path))[1]
        f_msh = path
        f_seg = ""
        tissues = _simnibs_tissues(dirname(abspath(path)))
    end

    # surfaces
    srfs = Dict{Symbol, NA.SURFACE}()
    if !isempty(surfaces)
        isfile(f_msh) || throw(ArgumentError("Mesh of the head model not found: $f_msh."))
        xyz, tet, tags = _read_msh(f_msh)
        # layer of each tetrahedron, innermost: 1; air, electrodes: the highest
        n = length(_SIMNIBS_LAYERS)
        lut = Dict(t => i for (i, l) in enumerate(_SIMNIBS_LAYERS) for t in l[3])
        layer = [t in _SIMNIBS_TISSUES ? get(lut, Int64(t), n) : n + 1 for t in tags]
        present = Set(tags)
        nodes, sides = _tet_interfaces(xyz, tet, layer, n + 1)
        for (i, (name, surface, own)) in enumerate(_SIMNIBS_LAYERS)
            name in surfaces || continue
            if !any(in(present), own)
                _info("No tissue of the surface :$name in the mesh")
                continue
            end
            f = nodes[[s[1] <= i < s[2] for s in sides]]
            largest && (f = _largest_part(f, size(xyz, 2)))
            vertices, faces = _surface_vertices(xyz, f)
            srfs[name] = NA.SURFACE(
                vertices,
                faces;
                frame = frame,
                header = Dict{Symbol, Any}(
                    :file_name => f_msh,
                    :file_type => "SimNIBS head mesh",
                    :surface => surface,
                    :subject => subject,
                    :program => "SimNIBS",
                ),
            )
        end
    end

    # segmentation
    seg = nothing
    if segmentation && isfile(f_seg)
        seg = import_nifti(f_seg; frame = frame)
        merge!(
            seg.header,
            Dict{Symbol, Any}(
                :quantity => :tissue,
                :subject => subject,
                :program => "SimNIBS",
            ),
        )
    elseif segmentation
        _info("No segmentation (final_tissues.nii.gz) in $path")
    end

    _info(
        "Imported SimNIBS head model $subject: $(length(srfs)) surface$(length(srfs) == 1 ? "" : "s")" *
        (isnothing(seg) ? "" : ", segmentation"),
    )

    return (
        surfaces = srfs,
        segmentation = seg,
        tissues = tissues,
        header = Dict{Symbol, Any}(
            :program => "SimNIBS",
            :subject => subject,
            :path => path,
        ),
    )
end
