export merge_surfaces

"""
    merge_surfaces(srfs...)
    merge_surfaces(srfs)

Merge surfaces into one `NeuroAnalyzer.SURFACE` object, e.g. the left and right hemispheres (`?h.pial`, `?h.inflated`, see `import_inflated()`) or the scalp and the cortex, to plot or process them together.

- vertices: the vertices of the surfaces, one after the other; triangles: renumbered accordingly
- values: the per-vertex values present in all surfaces with the same number of components (e.g. `:sulc` and `:curv` of both hemispheres); other values are not kept
- atlas labels (`surface_annot!()`): the regions of the surfaces are joined in one table (`header[:regions]`; regions with the same name and color, e.g. of both hemispheres, are one region) and the labels refer to this table, so `plot_surface()` shows the regions of all surfaces in their colors
- header: `:surfaces` (the headers of the merged surfaces) and `:vertices` (for each surface, the range of its vertices in the merged surface, e.g. to assign or extract per-vertex values of one hemisphere)

All surfaces must be in the same coordinate frame (see `surface_transform()`).

# Arguments

- `srfs::NeuroAnalyzer.SURFACE...` or `srfs::AbstractVector{NeuroAnalyzer.SURFACE}`: at least two surfaces

# Returns

- `NeuroAnalyzer.SURFACE`

# See also

`import_surf()`, `plot_surface()`
"""
function merge_surfaces(srfs::AbstractVector{NA.SURFACE})::NA.SURFACE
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

    # atlas labels: one table of regions, labels renumbered accordingly
    regions = Dict{Symbol, DataFrame}()
    for k in collect(keys(values))
        tabs = [get(get(s.header, :regions, Dict()), k, nothing) for s in srfs]
        all(isnothing, tabs) && continue
        if any(isnothing, tabs)
            _warn(
                "Values :$k are atlas labels only in some surfaces, the regions are not kept.",
            )
            continue
        end
        regions[k], labels = _merge_regions(tabs, [s.values[k] for s in srfs])
        values[k] = reduce(vcat, labels)
    end

    header = Dict{Symbol, Any}(
        :file_type => "merged surfaces",
        :surfaces => [deepcopy(s.header) for s in srfs],
        :vertices => [(first_v[k] + 1):(first_v[k] + nv[k]) for k in eachindex(srfs)],
    )
    isempty(regions) || (header[:regions] = regions)
    srf_new = NA.SURFACE(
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

# join the tables of regions `tabs` (`surface_annot!()`): regions with the same name and color
# are one region (`n`: sum of their vertices); returns the table and the labels of each surface
# as rows of this table (0: no region)
function _merge_regions(
    tabs::AbstractVector,
    labels::AbstractVector,
)::Tuple{DataFrame, Vector{Matrix{Float64}}}
    out = DataFrame(; name = String[], r = Int64[], g = Int64[], b = Int64[], n = Int64[])
    row = Dict{Tuple{String, Int64, Int64, Int64}, Int64}()
    labels_new = Matrix{Float64}[]
    for (tab, l) in zip(tabs, labels)
        idx = map(eachrow(tab)) do reg
            key = (reg.name, reg.r, reg.g, reg.b)
            if haskey(row, key)
                out.n[row[key]] += reg.n
            else
                push!(out, (key..., reg.n))
                row[key] = DataFrames.nrow(out)
            end
            return row[key]
        end
        push!(labels_new, [1 <= x <= length(idx) ? idx[Int64(x)] : 0 for x in l])
    end
    return out, labels_new
end

merge_surfaces(srf::NA.SURFACE...)::NA.SURFACE =
    merge_surfaces(collect(NA.SURFACE, srf))
