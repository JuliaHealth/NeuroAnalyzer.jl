export voxel_size

"""
    voxel_size(mri)

Return the voxel size of an MRI volume: the lengths of the voxel axes in mm (the columns of the affine).

# Arguments

- `mri::NeuroAnalyzer.MRI`: MRI volume(s)

# Returns

- `Vector{Float64}`: voxel size along the 3 voxel axes (mm)
"""
function voxel_size(mri::NeuroAnalyzer.MRI)::Vector{Float64}
    return [LinearAlgebra.norm(@view(mri.affine[1:3, i])) for i = 1:3]
end

function Base.show(io::IO, ::MIME"text/plain", mri::NeuroAnalyzer.MRI)
    nx, ny, nz, nv = size(mri.data)
    vs = round.(voxel_size(mri); digits = 3)
    println(io, "NeuroAnalyzer MRI")
    println(io, "  size: $nx × $ny × $nz voxels, $nv volume$(nv == 1 ? "" : "s")")
    println(io, "  voxel size: $(vs[1]) × $(vs[2]) × $(vs[3]) mm")
    print(io, "  frame: $(mri.frame)")
    haskey(mri.header, :file_name) && print(io, "\n  file: $(mri.header[:file_name])")
    return nothing
end

Base.show(io::IO, mri::NeuroAnalyzer.MRI) =
    print(io, "MRI($(join(size(mri.data), " × ")), $(mri.frame))")

function Base.show(io::IO, ::MIME"text/plain", srf::NeuroAnalyzer.SURFACE)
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

Base.show(io::IO, srf::NeuroAnalyzer.SURFACE) = print(
    io,
    "SURFACE($(size(srf.vertices, 1)) vertices, $(size(srf.faces, 1)) triangles, $(srf.frame))",
)
