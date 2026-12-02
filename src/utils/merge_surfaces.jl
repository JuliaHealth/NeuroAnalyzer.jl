export merge_surfaces

"""
    merge_surfaces(srf...)
    merge_surfaces(srfs)

Merge surfaces into one `NeuroAnalyzer.SURFACE` object, e.g. the left and right hemispheres (`?h.pial`, `?h.inflated`, see `import_inflated()`) or the scalp and the cortex, to plot or process them together.

- vertices: the vertices of the surfaces, one after the other; triangles: renumbered accordingly
- values: the per-vertex values present in all surfaces with the same number of components (e.g. `:sulc` and `:curv` of both hemispheres); other values are not kept
- header: `:surfaces` (the headers of the merged surfaces) and `:vertices` (for each surface, the range of its vertices in the merged surface, e.g. to assign or extract per-vertex values of one hemisphere)

All surfaces must be in the same coordinate frame (see `surface_transform()`).

# Arguments

- `srf::NeuroAnalyzer.SURFACE...` or `srfs::AbstractVector{NeuroAnalyzer.SURFACE}`: at least two surfaces

# Returns

- `NeuroAnalyzer.SURFACE`
"""
function merge_surfaces(srfs::AbstractVector{NeuroAnalyzer.SURFACE})::NeuroAnalyzer.SURFACE
    # validate
    length(srfs) >= 2 || throw(ArgumentError("At least 2 surfaces must be given."))
    frames = unique([s.frame for s in srfs])
    length(frames) == 1 || throw(
        ArgumentError(
            "Surfaces must be in the same coordinate frame (frames: $(join(":" .* string.(frames), ", "))); see surface_transform().",
        ),
    )

    # vertices and triangles (renumbered)
    nv = [size(s.vertices, 1) for s in srfs]
    first_v = cumsum([0; nv[1:(end - 1)]])
    vertices = reduce(vcat, [s.vertices for s in srfs])
    faces = reduce(vcat, [s.faces .+ first_v[k] for (k, s) in enumerate(srfs)])

    # values present in all surfaces, with the same number of components
    values = Dict{Symbol, Matrix{Float64}}()
    dropped = Symbol[]
    for k in unique(reduce(vcat, [collect(keys(s.values)) for s in srfs]))
        if all(s -> haskey(s.values, k), srfs) &&
           length(unique([size(s.values[k], 2) for s in srfs])) == 1
            values[k] = reduce(vcat, [s.values[k] for s in srfs])
        else
            push!(dropped, k)
        end
    end
    isempty(dropped) || _info(
        "Values not present in all surfaces (or with different numbers of components) are not kept: $(join(":" .* string.(sort(dropped)), ", "))",
    )

    header = Dict{Symbol, Any}(
        :file_type => "merged surfaces",
        :surfaces => [deepcopy(s.header) for s in srfs],
        :vertices => [(first_v[k] + 1):(first_v[k] + nv[k]) for k in eachindex(srfs)],
    )
    srf_new = NeuroAnalyzer.SURFACE(
        vertices,
        faces,
        values,
        frames[1],
        header,
        String[],
    )
    push!(srf_new.history, "merge_surfaces($(length(srfs)) surfaces)")

    return srf_new
end

merge_surfaces(srf::NeuroAnalyzer.SURFACE...)::NeuroAnalyzer.SURFACE =
    merge_surfaces(collect(NeuroAnalyzer.SURFACE, srf))
