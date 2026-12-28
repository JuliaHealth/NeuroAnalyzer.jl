export voxel_size
export vox2mm
export mm2vox

"""
    vox2mm(mri, ijk)

Convert voxel indices of an MRI volume to coordinates (mm, in the frame of the volume): `[x, y, z, 1] = affine * [i, j, k, 1]`.

# Arguments

- `mri::NeuroAnalyzer.MRI`: MRI volume(s)
- `ijk::AbstractVecOrMat{<:Real}`: 0-based voxel indices (may be fractional): a vector (i, j, k) or a matrix of points × 3; the Julia index of voxel (i, j, k) is `data[i + 1, j + 1, k + 1, :]`

# Returns

- `Vector{Float64}` or `Matrix{Float64}`: coordinates (x, y, z) in mm, in the shape of `ijk`

# See also

`mm2vox()`, `voxel_size()`

# Examples

```julia
mri = import_mgh("T1.mgz")
vox2mm(mri, [128, 128, 128])
```
"""
function vox2mm(mri::NA.MRI, ijk::AbstractVector{<:Real})::Vector{Float64}
    length(ijk) == 3 || throw(ArgumentError("ijk must have 3 elements (i, j, k)."))
    return mri.affine[1:3, 1:3] * ijk .+ mri.affine[1:3, 4]
end

function vox2mm(mri::NA.MRI, ijk::AbstractMatrix{<:Real})::Matrix{Float64}
    size(ijk, 2) == 3 || throw(ArgumentError("ijk must have 3 columns (i, j, k)."))
    return ijk * mri.affine[1:3, 1:3]' .+ mri.affine[1:3, 4]'
end

"""
    mm2vox(mri, xyz)

Convert coordinates (mm, in the frame of the volume) to voxel indices of an MRI volume: `[i, j, k, 1] = inv(affine) * [x, y, z, 1]`.

# Arguments

- `mri::NeuroAnalyzer.MRI`: MRI volume(s)
- `xyz::AbstractVecOrMat{<:Real}`: coordinates in mm: a vector (x, y, z) or a matrix of points × 3

# Returns

- `Vector{Float64}` or `Matrix{Float64}`: 0-based voxel indices (fractional; round to get the nearest voxel), in the shape of `xyz`; the Julia index of voxel (i, j, k) is `data[i + 1, j + 1, k + 1, :]`

# See also

`vox2mm()`, `voxel_size()`

# Examples

```julia
mri = import_mgh("T1.mgz")
ijk = round.(Int64, mm2vox(mri, [0, 0, 20]))
mri.data[(ijk .+ 1)..., 1]
```
"""
function mm2vox(mri::NA.MRI, xyz::AbstractVector{<:Real})::Vector{Float64}
    length(xyz) == 3 || throw(ArgumentError("xyz must have 3 elements (x, y, z)."))
    return mri.affine[1:3, 1:3] \ (xyz .- mri.affine[1:3, 4])
end

function mm2vox(mri::NA.MRI, xyz::AbstractMatrix{<:Real})::Matrix{Float64}
    size(xyz, 2) == 3 || throw(ArgumentError("xyz must have 3 columns (x, y, z)."))
    return (mri.affine[1:3, 1:3] \ (xyz .- mri.affine[1:3, 4]')')'
end

"""
    voxel_size(mri)

Return the voxel size of an MRI volume: the lengths of the voxel axes in mm (the columns of the affine).

# Arguments

- `mri::NeuroAnalyzer.MRI`: MRI volume(s)

# Returns

- `Vector{Float64}`: voxel size along the 3 voxel axes (mm)

# See also

`mm2vox()`, `vox2mm()`
"""
function voxel_size(mri::NA.MRI)::Vector{Float64}
    return [LinearAlgebra.norm(@view(mri.affine[1:3, i])) for i = 1:3]
end

function Base.show(io::IO, ::MIME"text/plain", mri::NA.MRI)
    nx, ny, nz, nv = size(mri.data)
    vs = round.(voxel_size(mri); digits = 3)
    println(io, "NeuroAnalyzer MRI")
    println(io, "  size: $nx × $ny × $nz voxels, $nv volume$(nv == 1 ? "" : "s")")
    println(io, "  voxel size: $(vs[1]) × $(vs[2]) × $(vs[3]) mm")
    print(io, "  frame: $(mri.frame)")
    haskey(mri.header, :file_name) && print(io, "\n  file: $(mri.header[:file_name])")
    return nothing
end

Base.show(io::IO, mri::NA.MRI) =
    print(io, "MRI($(join(size(mri.data), " × ")), $(mri.frame))")

function Base.show(io::IO, ::MIME"text/plain", srf::NA.SURFACE)
    println(io, "NeuroAnalyzer SURFACE")
    println(io, "  vertices: $(size(srf.vertices, 1)), triangles: $(size(srf.faces, 1))")
    vals = [
        "$k ($(size(srf.values[k], 2)) component$(size(srf.values[k], 2) == 1 ? "" : "s"))"
        for k in sort(collect(keys(srf.values)))
    ]
    println(io, "  values: $(isempty(vals) ? "none" : join(vals, ", "))")
    print(io, "  frame: $(srf.frame)")
    haskey(srf.header, :file_name) && print(io, "\n  file: $(srf.header[:file_name])")
    return nothing
end

Base.show(io::IO, srf::NA.SURFACE) = print(
    io,
    "SURFACE($(size(srf.vertices, 1)) vertices, $(size(srf.faces, 1)) triangles, $(srf.frame))",
)

function Base.show(io::IO, ::MIME"text/plain", bem::NA.BEM)
    println(io, "NeuroAnalyzer BEM")
    println(io, "  layers: $(length(bem.surfaces)) (innermost first)")
    for (s, c) in zip(bem.surfaces, bem.conductivity)
        # surface type, otherwise the file name (e.g. inner_skull.surf), otherwise "surface"
        name =
            haskey(s.header, :surface) ? string(s.header[:surface]) :
            haskey(s.header, :file_name) ? basename(string(s.header[:file_name])) :
            "surface"
        println(
            io,
            "    $name: $(size(s.vertices, 1)) vertices, $(size(s.faces, 1)) triangles, σ = $c S/m",
        )
    end
    sol =
        isempty(bem.solution) ? "not computed" :
        "$(size(bem.solution, 1)) × $(size(bem.solution, 2)) ($(bem.method) collocation)"
    println(io, "  solution: $sol")
    print(io, "  frame: $(bem.frame)")
    haskey(bem.header, :file_name) && print(io, "\n  file: $(bem.header[:file_name])")
    return nothing
end

Base.show(io::IO, bem::NA.BEM) = print(
    io,
    "BEM($(length(bem.surfaces)) layer$(length(bem.surfaces) == 1 ? "" : "s"), " *
    "$(isempty(bem.solution) ? "not solved" : "solved"), $(bem.frame))",
)

function Base.show(io::IO, ::MIME"text/plain", src::NA.SOURCESPACE)
    println(io, "NeuroAnalyzer SOURCESPACE")
    println(io, "  sources: $(size(src.pos, 1))")
    for (k, (n, t)) in enumerate(zip(src.spaces, src.kind))
        ns = count(==(k), src.space)
        nt = size(src.triangles[k], 1)
        println(io, "    $n ($t): $ns sources" * (nt > 0 ? ", $nt triangles" : ""))
    end
    print(io, "  frame: $(src.frame)")
    haskey(src.header, :file_name) && print(io, "\n  file: $(src.header[:file_name])")
    return nothing
end

Base.show(io::IO, src::NA.SOURCESPACE) = print(
    io,
    "SOURCESPACE($(size(src.pos, 1)) sources, $(join(string.(src.spaces), " + ")), $(src.frame))",
)

function Base.show(io::IO, ::MIME"text/plain", fwd::NA.FORWARD)
    println(io, "NeuroAnalyzer FORWARD")
    types = ["$(t) $(count(==(t), fwd.channel_type))" for t in unique(fwd.channel_type)]
    println(io, "  channels: $(length(fwd.labels)) ($(join(types, ", ")))")
    println(
        io,
        "  sources: $(size(fwd.src.pos, 1)) ($(join(string.(fwd.src.spaces), ", "))), $(fwd.orientation) orientation",
    )
    println(io, "  gain: $(size(fwd.gain, 1)) × $(size(fwd.gain, 2))")
    print(io, "  frame: $(fwd.frame)")
    haskey(fwd.header, :file_name) && print(io, "\n  file: $(fwd.header[:file_name])")
    return nothing
end

Base.show(io::IO, fwd::NA.FORWARD) = print(
    io,
    "FORWARD($(length(fwd.labels)) channels, $(size(fwd.src.pos, 1)) sources, $(fwd.orientation), $(fwd.frame))",
)

function Base.show(io::IO, ::MIME"text/plain", nc::NA.NOISECOV)
    println(io, "NeuroAnalyzer NOISECOV")
    types = ["$(t) $(count(==(t), nc.channel_type))" for t in unique(nc.channel_type)]
    println(io, "  channels: $(length(nc.labels)) ($(join(types, ", ")))")
    println(io, "  degrees of freedom: $(nc.nfree)")
    print(io, "  method: $(nc.method)")
    nc.shrinkage > 0 && print(io, ", shrinkage $(round(nc.shrinkage; sigdigits = 3))")
    nc.reg > 0 && print(io, ", regularization $(nc.reg)")
    haskey(nc.header, :file_name) && print(io, "\n  file: $(nc.header[:file_name])")
    return nothing
end

Base.show(io::IO, nc::NA.NOISECOV) =
    print(io, "NOISECOV($(length(nc.labels)) channels, $(nc.method), nfree = $(nc.nfree))")

function Base.show(io::IO, ::MIME"text/plain", stc::NA.SOURCEESTIMATE)
    println(io, "NeuroAnalyzer SOURCEESTIMATE")
    kind = size(stc.data, 2) == 1 ? "scalar" : "vector (x, y, z)"
    println(
        io,
        "  sources: $(size(stc.data, 1)) ($(join(string.(stc.src.spaces), ", "))), $kind",
    )
    t = stc.time
    tr = length(t) == 1 ? "$(_show_r(t[1])) s" : "$(_show_r(t[1]))–$(_show_r(t[end])) s"
    println(io, "  time point$(_pl(t)): $(length(t)) ($tr)")
    println(io, "  measure: $(stc.measure)" * (isempty(stc.units) ? "" : " ($(stc.units))"))
    print(io, "  frame: $(stc.src.frame)")
    haskey(stc.header, :file_name) && print(io, "\n  file: $(stc.header[:file_name])")
    return nothing
end

Base.show(io::IO, stc::NA.SOURCEESTIMATE) = print(
    io,
    "SOURCEESTIMATE($(size(stc.data, 1)) sources, $(length(stc.time)) time point$(_pl(stc.time)), " *
    "$(size(stc.data, 2) == 1 ? "scalar" : "vector"), $(stc.measure))",
)

function Base.show(io::IO, ::MIME"text/plain", inv::NA.INVERSE)
    println(io, "NeuroAnalyzer INVERSE")
    types = ["$(t) $(count(==(t), inv.channel_type))" for t in unique(inv.channel_type)]
    println(io, "  channels: $(length(inv.labels)) ($(join(types, ", ")))")
    ori =
        inv.orientation === :fixed ? "fixed" :
        inv.loose < 1 ? "loose ($(_show_r(inv.loose)))" : "free"
    println(
        io,
        "  sources: $(size(inv.src.pos, 1)) ($(join(string.(inv.src.spaces), ", "))), $ori orientation",
    )
    dep = inv.depth == 0 ? "none" : isnan(inv.depth) ? "yes" : _show_r(inv.depth)
    println(io, "  depth weighting: $dep")
    println(io, "  rank: $(length(inv.sing))")
    print(io, "  frame: $(inv.frame)")
    haskey(inv.header, :file_name) && print(io, "\n  file: $(inv.header[:file_name])")
    return nothing
end

Base.show(io::IO, inv::NA.INVERSE) = print(
    io,
    "INVERSE($(length(inv.labels)) channels, $(size(inv.src.pos, 1)) sources, " *
    "$(inv.orientation === :fixed ? "fixed" : inv.loose < 1 ? "loose" : "free"), $(inv.frame))",
)
