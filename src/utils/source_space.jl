export source_space
export source_space_volume

# vertices of the icosahedron (MNE-Python/MNE-C orientation) and its triangles (0-based)
const _ICO_RR = let
    z = 1 / sqrt(5)
    r = 2 / sqrt(5)
    up = [[r * cosd(a), r * sind(a), z] for a in (0, 72, 144, -144, -72)]
    lo = [[r * cosd(a), r * sind(a), -z] for a in (-36, 36, 108, 180, -108)]
    permutedims(reduce(hcat, [[[0.0, 0, 1]]; up; lo; [[0.0, 0, -1]]]))
end
const _ICO_TRIS = [
    0 3 4; 0 4 5; 0 5 1; 0 1 2; 0 2 3; 3 2 8; 3 8 9; 3 9 4; 4 9 10; 4 10 5;
    5 10 6; 5 6 1; 1 6 7; 1 7 2; 2 7 8; 8 11 9; 9 11 10; 10 11 6; 6 11 7; 7 11 8
]

# subdivided icosahedron (as MNE-C: new vertices in the order m(v0,v2), m(v1,v2), m(v0,v1));
# the vertex order of MNE-Python is reproduced for grades 0-4
function _ico_surface(grade::Int64)::Tuple{Matrix{Float64}, Matrix{Int64}}
    rr = [_ICO_RR[i, :] for i in 1:12]
    tris = _ICO_TRIS .+ 1
    for _ in 1:grade
        edge = Dict{Tuple{Int64, Int64}, Int64}()
        mid(i, j) = get!(edge, (min(i, j), max(i, j))) do
            m = rr[i] .+ rr[j]
            push!(rr, m ./ LinearAlgebra.norm(m))
            length(rr)
        end
        new = Vector{Vector{Int64}}()
        for t in eachrow(tris)
            v0, v1, v2 = t
            m02 = mid(v0, v2)
            m12 = mid(v1, v2)
            m01 = mid(v0, v1)
            append!(new, [[v0, m01, m02], [m02, m12, v2], [m01, m12, m02], [m01, v1, m12]])
        end
        tris = permutedims(reduce(hcat, new))
    end
    return permutedims(reduce(hcat, rr)), tris
end

# subdivided octahedron (as MNE-Python _tessellate_sphere)
function _oct_surface(level::Int64)::Tuple{Matrix{Float64}, Matrix{Int64}}
    rr = Float64[1 0 0; -1 0 0; 0 1 0; 0 -1 0; 0 0 1; 0 0 -1]
    tris = [0 4 2; 2 4 1; 1 4 3; 3 4 0; 0 2 5; 2 1 5; 1 3 5; 3 0 5][:, [3, 2, 1]] .+ 1
    nm(x) = x ./ sqrt.(sum(x .^ 2; dims = 2))
    for _ in 2:level
        nt = size(tris, 1)
        a = nm(rr[tris[:, 1], :] .+ rr[tris[:, 3], :])
        b = nm(rr[tris[:, 1], :] .+ rr[tris[:, 2], :])
        c = nm(rr[tris[:, 2], :] .+ rr[tris[:, 3], :])
        n0 = size(rr, 1)
        ai = (n0 + 1):(n0 + nt)
        bi = ai .+ nt
        ci = bi .+ nt
        rr = [rr; a; b; c]
        new = zeros(Int64, 4 * nt, 3)
        for k in 1:nt
            new[4k - 3, :] = [tris[k, 1], bi[k], ai[k]]
            new[4k - 2, :] = [bi[k], tris[k, 2], ci[k]]
            new[4k - 1, :] = [ai[k], bi[k], ci[k]]
            new[4k, :] = [ai[k], ci[k], tris[k, 3]]
        end
        tris = new
    end
    # unique vertices, numbered in the order of the triangles
    out = zeros(size(rr))
    n = 0
    t2 = similar(tris)
    for k in axes(tris, 1), j in 1:3
        co = rr[tris[k, j], :]
        idx = n == 0 ? nothing : findfirst(i -> LinearAlgebra.dot(@view(out[i, :]), co) > 0.99999, 1:n)
        if isnothing(idx)
            n += 1
            out[n, :] = co
            t2[k, j] = n
        else
            t2[k, j] = idx
        end
    end
    return out[1:n, :], t2
end

# vertex normals of a triangle mesh: sum of the unit normals of the triangles of each
# vertex, normalized (as MNE-Python complete_surface_info)
function _vertex_normals(v::AbstractMatrix{<:Real}, f::AbstractMatrix{<:Integer})::Matrix{Float64}
    nn = zeros(size(v))
    for t in eachrow(f)
        n = LinearAlgebra.cross(v[t[2], :] .- v[t[1], :], v[t[3], :] .- v[t[1], :])
        ln = LinearAlgebra.norm(n)
        ln > 0 && (n ./= ln)
        for i in t
            nn[i, :] .+= n
        end
    end
    s = sqrt.(sum(nn .^ 2; dims = 2))
    s[s .== 0] .= 1
    return nn ./ s
end

"""
    source_space(subject_dir; <keyword arguments>)

Create a cortical source space of a FreeSurfer subject, as `setup_source_space()` of MNE-Python: the vertices of the white matter surface (`surf/?h.white`) closest to the vertices of a subdivided octahedron or icosahedron on the spherical registration of the subject (`surf/?h.sphere`), so that the sources are evenly spaced on the cortex. The source orientations are the normals of the white matter surface; the triangles of the subdivided polyhedron connect the sources (cortical surface for plots).

| `spacing` | sources per hemisphere | spacing (mm) |
| --------- | ---------------------- | ------------ |
| `"oct5"`  | 1026                   | 9.9          |
| `"oct6"`  | 4098                   | 4.9          |
| `"ico4"`  | 2562                   | 6.2          |
| `"ico5"`  | 10242                  | 3.1          |
| `"all"`   | all vertices           |              |

The sources are identical to those of MNE-Python for `oct` spacings (the default of MNE-Python). For `ico` spacings, MNE-Python uses an icosahedron with rounded coordinates (from MNE-C): about 0.6% of the sources (e.g. 30 of 5124 for `"ico4"` of the MNE-Python sample subject) are at a neighboring vertex.

# Arguments

- `subject_dir::String`: folder of the FreeSurfer subject (with `surf/`)
- `spacing::String="oct6"`: `"oct<n>"` (n = 1-7), `"ico<n>"` (n = 0-6) or `"all"`
- `surface::String="white"`: cortical surface (`surf/?h.<surface>`)

# Returns

- `NeuroAnalyzer.SOURCESPACE`: spaces `:lh`, `:rh`; frame `:tkr` (MRI surface RAS)
"""
function source_space(
    subject_dir::String;
    spacing::String = "oct6",
    surface::String = "white",
)::NeuroAnalyzer.SOURCESPACE
    isdir(joinpath(subject_dir, "surf")) ||
        throw(ArgumentError("$subject_dir is not a FreeSurfer subject folder (no surf/)."))
    m = match(r"^(oct|ico)(\d)$", spacing)
    spacing == "all" || !isnothing(m) ||
        throw(ArgumentError("spacing must be \"oct<n>\", \"ico<n>\" or \"all\"."))
    poly = if isnothing(m)
        nothing
    elseif m[1] == "oct"
        1 <= parse(Int, m[2]) <= 7 || throw(ArgumentError("oct spacing must be oct1-oct7."))
        _oct_surface(parse(Int, m[2]))
    else
        parse(Int, m[2]) <= 6 || throw(ArgumentError("ico spacing must be ico0-ico6."))
        _ico_surface(parse(Int, m[2]))
    end

    pos = Matrix{Float64}[]
    nn = Matrix{Float64}[]
    space = Int64[]
    vert = Int64[]
    tris = Matrix{Int64}[]
    for (k, hemi) in enumerate(("lh", "rh"))
        f = joinpath(subject_dir, "surf", "$hemi.$surface")
        isfile(f) || throw(ArgumentError("$f not found."))
        srf = import_surf(f; tkr = true)
        nv = size(srf.vertices, 1)
        normals = _vertex_normals(srf.vertices, srf.faces)
        if isnothing(poly)
            used = collect(1:nv)
            t_src = Matrix{Int64}(srf.faces)
        else
            fs = joinpath(subject_dir, "surf", "$hemi.sphere")
            isfile(fs) || throw(ArgumentError("$fs not found."))
            sph = import_surf(fs; tkr = true).vertices
            size(sph, 1) == nv ||
                throw(ArgumentError("$fs and $f have different numbers of vertices."))
            sph = sph ./ sqrt.(sum(sph .^ 2; dims = 2))
            # closest vertex of the sphere to each point of the polyhedron
            prr, ptris = poly
            mmap = zeros(Int64, size(prr, 1))
            Threads.@threads for i in axes(prr, 1)
                mmap[i] = argmax(sph * prr[i, :])
            end
            # vertices taken twice: largest free neighbor (as MNE-Python)
            adj = _coreg_adjacency(srf)
            inuse = falses(nv)
            for i in eachindex(mmap)
                if inuse[mmap[i]]
                    neigh = sort(setdiff(unique(vec(srf.faces[adj[mmap[i]], :])), mmap[i]))
                    free = filter(x -> !inuse[x], neigh)
                    isempty(free) && throw(ArgumentError("No free neighbor of vertex $(mmap[i]) ($hemi)."))
                    mmap[i] = last(free)
                end
                inuse[mmap[i]] = true
            end
            used = findall(inuse)
            remap = zeros(Int64, nv)
            remap[used] = 1:length(used)
            t_src = remap[mmap[ptris]]
        end
        push!(pos, srf.vertices[used, :])
        push!(nn, normals[used, :])
        append!(space, fill(k, length(used)))
        append!(vert, used)
        push!(tris, t_src)
    end
    _info("Source space ($spacing): $(count(==(1), space)) + $(count(==(2), space)) sources (lh + rh)")
    return NeuroAnalyzer.SOURCESPACE(
        reduce(vcat, pos),
        reduce(vcat, nn),
        space,
        vert,
        [:lh, :rh],
        [:surface, :surface],
        tris,
        :tkr,
        Dict{Symbol, Any}(:subject_dir => subject_dir, :spacing => spacing, :surface => surface),
        String[],
    )
end

"""
    source_space_volume(surface; <keyword arguments>)

Create a volume source space: the points of a regular grid inside a closed surface (usually the inner skull), as `setup_volume_source_space()` of MNE-Python. The grid is aligned with the coordinates (points at multiples of `pos`); points outside the surface, closer than `mindist` to it or closer than `exclude` to its center are omitted. Source orientations are not defined by the anatomy (normals: z).

# Arguments

- `surface::Union{NeuroAnalyzer.SURFACE, NeuroAnalyzer.BEM}`: closed surface, e.g. the inner skull (`import_surf()`); a BEM model: its innermost surface
- `pos::Real=5.0`: grid spacing (mm)
- `mindist::Real=5.0`: minimum distance of the sources to the surface (mm)
- `exclude::Real=0.0`: minimum distance of the sources to the center of the surface (mm)

# Returns

- `NeuroAnalyzer.SOURCESPACE`: space `:volume`; grid size and voxel → mm transform in `header[:spaces]`
"""
function source_space_volume(
    surface::Union{NeuroAnalyzer.SURFACE, NeuroAnalyzer.BEM};
    pos::Real = 5.0,
    mindist::Real = 5.0,
    exclude::Real = 0.0,
)::NeuroAnalyzer.SOURCESPACE
    srf = surface isa NeuroAnalyzer.BEM ? surface.surfaces[1] : surface
    pos > 0 || throw(ArgumentError("pos must be > 0."))
    mindist >= 0 || throw(ArgumentError("mindist must be ≥ 0."))
    exclude >= 0 || throw(ArgumentError("exclude must be ≥ 0."))
    v = srf.vertices
    cm = vec(sum(v; dims = 1)) ./ size(v, 1)
    maxdist = maximum(LinearAlgebra.norm.(eachrow(v .- cm')))
    # grid indices (as MNE-Python): beyond the extent of the surface
    gi(x) = x > 0 ? floor(Int, abs(x) / pos) + 1 : -floor(Int, abs(x) / pos) - 1
    minn = gi.(vec(minimum(v; dims = 1)))
    maxn = gi.(vec(maximum(v; dims = 1)))
    ns = maxn .- minn .+ 1
    # x fastest, then y, then z
    grid = [Float64[x, y, z] .* pos for z in minn[3]:maxn[3] for y in minn[2]:maxn[2] for x in minn[1]:maxn[1]]
    rr = permutedims(reduce(hcat, grid))
    d = LinearAlgebra.norm.(eachrow(rr .- cm'))
    ok = (d .>= exclude) .& (d .<= maxdist)
    idx = findall(ok)
    inside = _inside_surface(rr[idx, :], srf)
    ok[idx[.!inside]] .= false
    if mindist > 0
        idx = findall(ok)
        dmin = zeros(length(idx))
        Threads.@threads for i in eachindex(idx)
            dmin[i] = sqrt(minimum(sum((v .- rr[idx[i], :]') .^ 2; dims = 2)))
        end
        ok[idx[dmin .< mindist]] .= false
    end
    used = findall(ok)
    isempty(used) && throw(ArgumentError("No grid points inside the surface."))
    vox2mm = Float64[pos 0 0 minn[1] * pos; 0 pos 0 minn[2] * pos; 0 0 pos minn[3] * pos; 0 0 0 1]
    _info("Volume source space: $(length(used)) sources (grid $(join(ns, " × ")), $pos mm)")
    return NeuroAnalyzer.SOURCESPACE(
        rr[used, :],
        repeat([0.0 0.0 1.0], length(used)),
        fill(1, length(used)),
        used,
        [:volume],
        [:volume],
        [zeros(Int64, 0, 3)],
        srf.frame,
        Dict{Symbol, Any}(:spaces => [Dict{Symbol, Any}(:shape => collect(ns), :vox2mm => vox2mm, :npoints => prod(ns))]),
        String[],
    )
end

# points inside a closed triangle mesh: total solid angle of the triangles (van Oosterom and
# Strackee, 1983) is ±4π inside, 0 outside
function _inside_surface(p::AbstractMatrix{<:Real}, srf::NeuroAnalyzer.SURFACE)::BitVector
    v = srf.vertices
    f = srf.faces
    inside = falses(size(p, 1))
    Threads.@threads for i in axes(p, 1)
        x = p[i, :]
        tot = 0.0
        for t in eachrow(f)
            a = v[t[1], :] .- x
            b = v[t[2], :] .- x
            c = v[t[3], :] .- x
            la, lb, lc = LinearAlgebra.norm(a), LinearAlgebra.norm(b), LinearAlgebra.norm(c)
            num = LinearAlgebra.dot(a, LinearAlgebra.cross(b, c))
            den = la * lb * lc + LinearAlgebra.dot(a, b) * lc + LinearAlgebra.dot(a, c) * lb + LinearAlgebra.dot(b, c) * la
            tot += 2 * atan(num, den)
        end
        inside[i] = abs(tot) > 2π
    end
    return inside
end
