export scalp_surface

"""
    scalp_surface(mri; <keyword arguments>)

Extract the scalp surface (head shape) of an MRI volume, e.g. for coregistration of electrode or sensor positions and for plots.

The head is separated from the air by an intensity threshold (no tissue segmentation): the largest connected region above the threshold is kept, cavities inside it (sinuses, airways, dark tissue) are filled, the mask is smoothed and its boundary is extracted with the marching cubes algorithm. Triangles are oriented with normals pointing outwards. Vertex coordinates are in mm, in the coordinate frame of the volume.

# Arguments

- `mri::NeuroAnalyzer.MRI`: MRI volume(s), preferably T1-weighted
- `threshold::Union{Nothing, Real}=nothing`: intensity threshold separating the head from the air; `nothing`: 10% of the 99th percentile of the intensities
- `volume::Int64=1`: volume to use
- `step::Int64=2`: use every `step`-th voxel along each axis (larger: coarser and smaller mesh; 1: full resolution)
- `smooth::Real=1.0`: standard deviation (in voxels of the subsampled grid) of the Gaussian smoothing of the head mask; 0: no smoothing

# Returns

- `NeuroAnalyzer.SURFACE`

# See also

`import_nifti()`, `coregister()`, `plot_surface()`

# Examples

```julia
scalp = scalp_surface(import_mgh("T1.mgz"))
plot_surface(scalp; gui = false)
```
"""
function scalp_surface(
    mri::NA.MRI;
    threshold::Union{Nothing, Real} = nothing,
    volume::Int64 = 1,
    step::Int64 = 2,
    smooth::Real = 1.0,
)::NA.SURFACE
    # validate
    1 <= volume <= size(mri.data, 4) ||
        throw(ArgumentError("volume must be in [1, $(size(mri.data, 4))]."))
    step >= 1 || throw(ArgumentError("step must be ≥ 1."))
    smooth >= 0 || throw(ArgumentError("smooth must be ≥ 0."))

    v = mri.data[1:step:end, 1:step:end, 1:step:end, volume]
    all(>=(2), size(v)) ||
        throw(ArgumentError("The volume is too small for step = $step."))
    if isnothing(threshold)
        threshold = 0.1 * quantile(filter(isfinite, vec(v)), 0.99)
    end

    # head mask: largest connected region above the threshold
    m = v .> threshold
    any(m) || throw(ArgumentError("No voxels above the threshold ($threshold)."))
    lab = ImageMorphology.label_components(m)
    n = zeros(Int64, maximum(lab))
    for l in lab
        l > 0 && (n[l] += 1)
    end
    # padded by one voxel of air on each side, so that the surface is closed; cavities
    # (air not connected to the outside) are filled
    head = falses(size(m) .+ 2)
    head[2:(end - 1), 2:(end - 1), 2:(end - 1)] .= lab .== argmax(n)
    air = ImageMorphology.label_components(.!head)
    f = Float32.(air .!= air[1, 1, 1])
    smooth > 0 && (
        f = ImageFiltering.imfilter(
            f,
            ImageFiltering.Kernel.gaussian((smooth, smooth, smooth)),
        )
    )

    # boundary (0.5 level) by marching cubes; vertices in 0-based voxel indices of the
    # padded, subsampled grid
    mc = MarchingCubes.MC(f, Int64)
    MarchingCubes.march(mc, 0.5f0)
    isempty(mc.triangles) && throw(ArgumentError("No surface found."))
    vox = Float64[mc.vertices[i][k] - 1 for i in eachindex(mc.vertices), k = 1:3]
    faces = Int64[mc.triangles[i][k] for i in eachindex(mc.triangles), k = 1:3]

    # voxel indices of the subsampled grid → mm
    a = mri.affine * LinearAlgebra.Diagonal([step, step, step, 1.0])
    vertices = (a[1:3, 1:3] * vox' .+ a[1:3, 4])'

    # outward normals: positive enclosed (signed) volume
    sv = 0.0
    for t in eachrow(faces)
        sv += LinearAlgebra.dot(
            @view(vertices[t[1], :]),
            LinearAlgebra.cross(@view(vertices[t[2], :]), @view(vertices[t[3], :])),
        )
    end
    sv < 0 && (faces = faces[:, [1, 3, 2]])

    _info(
        "Scalp surface: threshold $(round(threshold; sigdigits = 4)), " *
        "$(size(vertices, 1)) vertices, $(size(faces, 1)) triangles",
    )

    header = Dict{Symbol, Any}(
        :surface => "scalp",
        :file_name => get(mri.header, :file_name, ""),
        :threshold => Float64(threshold),
        :step => step,
        :smooth => Float64(smooth),
    )
    srf = NA.SURFACE(vertices, faces; frame = mri.frame, header = header)
    push!(
        srf.history,
        "scalp_surface(MRI, threshold = $threshold, volume = $volume, step = $step, smooth = $smooth)",
    )
    return srf
end
