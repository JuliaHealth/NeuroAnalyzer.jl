export import_annot
export surface_annot!

"""
    import_annot(file_name)

Load a FreeSurfer annotation (cortical parcellation, atlas labels), e.g. `lh.aparc.annot` (Desikan-Killiany atlas, 34 regions per hemisphere), `lh.aparc.a2009s.annot` (Destrieux atlas, 74 regions per hemisphere), `lh.aparc.DKTatlas.annot` (Desikan-Killiany-Tourville).

The annotation assigns a region to each vertex of the cortical surfaces of the subject (`?h.white`, `?h.pial`, `?h.inflated`, `import_surf()`; same number and order of vertices). Vertices without a region (value 0 or a value not in the color table, e.g. the medial wall) have label 0.

# Arguments

- `file_name::String`: name of the file to load (`.annot`)

# Returns

Named tuple:

- `labels::Vector{Int64}`: region of each vertex (row of `regions`; 0: no region)
- `regions::DataFrame`: one row per region of the color table: `:name`, `:r`, `:g`, `:b` (color, 0-255), `:n` (number of vertices)

# See also

`import_curv()`, `import_inflated()`, `import_surf()`, `surface_annot!()`, `plot_surface()`
"""
function import_annot(
    file_name::String,
)::@NamedTuple{labels::Vector{Int64}, regions::DataFrame}
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    bytes = read(file_name)
    io = IOBuffer(bytes)
    bad() = throw(ArgumentError("$file_name is not a FreeSurfer annotation file (.annot)."))
    rd() = bytesavailable(io) >= 4 ? Int64(ntoh(read(io, Int32))) : bad()
    rdstr(n) =
        (n >= 0 && bytesavailable(io) >= n) ?
        String(filter(!=(0x00), read(io, n))) : bad()

    # vertices: (vertex number, packed RGB value)
    nv = rd()
    nv > 0 && bytesavailable(io) >= 8 * nv || bad()
    vals = zeros(Int64, nv)
    for _ = 1:nv
        v = rd()
        x = rd()
        0 <= v < nv || bad()
        vals[v + 1] = x
    end

    # color table
    names = String[]
    rgb = Vector{Int64}[]
    if bytesavailable(io) >= 8
        tag = rd()
        tag == 1 || bad()
        n = rd()
        if n > 0
            # old format: entries in order
            rdstr(rd())     # original color table file
            for _ = 1:n
                push!(names, rdstr(rd()))
                push!(rgb, [rd() for _ = 1:4])
            end
        else
            # new format (version 2): numbered entries
            -n == 2 || throw(
                ArgumentError("$file_name: color table version $(-n) is not supported."),
            )
            rd()            # largest entry number + 1
            rdstr(rd())     # original color table file
            for _ = 1:rd()
                rd()        # entry number
                push!(names, rdstr(rd()))
                push!(rgb, [rd() for _ = 1:4])
            end
        end
    end
    isempty(names) && throw(ArgumentError("$file_name has no color table."))

    # packed value (r + g × 2⁸ + b × 2¹⁶) → region
    region = Dict{Int64, Int64}()
    for (i, c) in enumerate(rgb)
        v = c[1] + c[2] * 2^8 + c[3] * 2^16
        haskey(region, v) || (region[v] = i)
    end
    labels = [x == 0 ? 0 : get(region, x, 0) for x in vals]
    regions = DataFrame(
        :name => names,
        :r => [c[1] for c in rgb],
        :g => [c[2] for c in rgb],
        :b => [c[3] for c in rgb],
        :n => [count(==(i), labels) for i in eachindex(names)],
    )
    _info(
        "Imported: $nv vertices, $(count(>(0), regions.n)) of $(length(names)) regions in use, $(count(==(0), labels)) vertices without a region",
    )
    return (labels = labels, regions = regions)
end

"""
    surface_annot!(srf, file_name; <keyword arguments>)

Add a FreeSurfer annotation (atlas labels, `import_annot()`) to a cortical surface of the same subject and hemisphere: the region of each vertex is stored in `srf.values[name]` (0: no region) and the regions (names, colors) in `srf.header[:regions][name]`. `plot_surface(srf; values = name)` shows the regions in their colors.

# Arguments

- `srf::NeuroAnalyzer.SURFACE`: cortical surface (`import_surf()`, e.g. `lh.white`, `lh.pial`, `lh.inflated`)
- `file_name::String`: annotation file (e.g. `lh.aparc.annot`, `lh.aparc.a2009s.annot`)
- `name::Symbol=:aparc`: name of the annotation in `srf.values`

# Returns

- `Nothing`

# See also

`import_annot()`, `plot_surface()`, `stc_surface()`

# Examples

```julia
srf = import_surf("lh.pial")
surface_annot!(srf, "lh.aparc.annot")
plot_surface(srf; values = :aparc, gui = false)
```
"""
function surface_annot!(srf::NA.SURFACE, file_name::String; name::Symbol = :aparc)::Nothing
    a = import_annot(file_name)
    length(a.labels) == size(srf.vertices, 1) || throw(
        ArgumentError(
            "The annotation has $(length(a.labels)) vertices, the surface $(size(srf.vertices, 1)): they must belong to the same subject and hemisphere.",
        ),
    )
    srf.values[name] = reshape(Float64.(a.labels), :, 1)
    haskey(srf.header, :regions) || (srf.header[:regions] = Dict{Symbol, DataFrame}())
    srf.header[:regions][name] = a.regions
    push!(srf.history, "surface_annot!(SURFACE, \"$file_name\"; name = :$name)")
    return nothing
end
