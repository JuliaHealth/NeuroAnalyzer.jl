export import_stc

"""
    import_stc(file_name, src; <keyword arguments>)

Load a source estimate of MNE-Python or MNE-C (`.stc`: sources × time points, `.w`: one time point, e.g. sensitivity maps) and return a `NeuroAnalyzer.SOURCEESTIMATE` object.

The files contain the vertex numbers of the sources and their values, but not their positions: the sources are taken from the source space of the estimate (`import_src()`, `source_space()`, `source_space_volume()`, the source space of a forward solution `fwd.src`).

- cortical surfaces: `*-lh.stc` and `*-rh.stc` (`*-lh.w`, `*-rh.w`) are the left and right hemisphere (spaces `:lh` and `:rh` of `src`); given one of them, the other is loaded as well when it exists
- other files (e.g. `*-vl.stc` of a volume source estimate): the only volume or discrete space of `src`

The source estimate contains the sources of `src` with values in the files, in the order of `src` (e.g. without the sources excluded from the forward solution); vertices of the files that are not in `src` are an error (a different source space). The values are those of the file (MNE-Python: A·m for currents, unitless for dSPM and sLORETA): give their meaning with `measure` and `units`. Vector source estimates of MNE-Python are saved only as HDF5 files (`.h5`) and are not supported.

# Arguments

- `file_name::String`: name of the file to load (`.stc` or `.w`)
- `src::NeuroAnalyzer.SOURCESPACE`: source space of the estimate
- `measure::Symbol=:unknown`: what the values are (`:current`, `:amplitude`, `:dspm`, `:sloreta`, `:eloreta`, `:power`, `:unknown`)
- `units::String=""`: units of the values (e.g. `"A·m"`)

# Returns

- `NeuroAnalyzer.SOURCEESTIMATE`

# See also

`export_stc()`, `import_src()`, `plot(stc, srf)`, `apply_inverse()`
"""
function import_stc(
    file_name::String,
    src::NA.SOURCESPACE;
    measure::Symbol = :unknown,
    units::String = "",
)::NA.SOURCEESTIMATE
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    stem, ext = splitext(file_name)
    ext = lowercase(ext)
    ext in (".stc", ".w") ||
        throw(ArgumentError("$file_name is not a source estimate file (.stc, .w)."))
    measure in _STC_MEASURES ||
        throw(ArgumentError("measure must be one of $(_STC_MEASURES)."))

    # files and the spaces of src they belong to
    m = match(r"^(.*)-(lh|rh)$", stem)
    files = Tuple{String, Int64}[]
    if !isnothing(m)
        for h in ("lh", "rh")
            f = "$(m[1])-$h$(splitext(file_name)[2])"
            isfile(f) || continue
            k = findfirst(==(Symbol(h)), src.spaces)
            isnothing(k) && throw(ArgumentError("src has no space :$h (for $f)."))
            push!(files, (f, k))
        end
    else
        k = findall(in((:volume, :discrete)), src.kind)
        length(k) == 1 ||
            throw(
                ArgumentError(
                    "src must have one volume or discrete space for $file_name ($(length(k)) found).",
                ),
            )
        push!(files, (file_name, k[1]))
    end

    # read the files: vertices (1-based), values (vertices × time points), time (s)
    parts = [ext == ".stc" ? _read_stc(f) : _read_w(f) for (f, _) in files]
    time = parts[1].time
    all(p -> length(p.time) == length(time) && p.time ≈ time, parts) ||
        throw(ArgumentError("The files of $file_name have different time points."))

    # rows of the files for the sources of src
    row = zeros(Int64, size(src.pos, 1))
    file = zeros(Int64, size(src.pos, 1))
    for (j, ((f, k), p)) in enumerate(zip(files, parts))
        sk = findall(==(k), src.space)
        lookup = Dict(v => i for (i, v) in zip(sk, src.vertices[sk]))
        missing_v = setdiff(p.vertices, keys(lookup))
        isempty(missing_v) || throw(
            ArgumentError(
                "$f: $(length(missing_v)) vertices are not in the space :$(src.spaces[k]) of src (a different source space?).",
            ),
        )
        for (r, v) in enumerate(p.vertices)
            i = lookup[v]
            row[i] == 0 || throw(ArgumentError("$f: vertex $v appears more than once."))
            row[i] = r
            file[i] = j
        end
    end
    keep = row .> 0
    src_new = _src_subset(src, keep)
    data =
        reduce(vcat, [permutedims(parts[file[i]].values[row[i], :]) for i in findall(keep)])

    _info(
        "Imported: $(size(data, 1)) sources ($(join(string.(src_new.spaces), ", "))), " *
        "$(length(time)) time point$(_pl(time))",
    )
    stc = NA.SOURCEESTIMATE(data, src_new, time; measure = measure, units = units)
    stc.header[:file_name] = file_name
    stc.header[:files] = first.(files)
    stc.header[:file_type] = ext == ".stc" ? "STC" : "W"
    return stc
end

# MNE .stc (big endian): tmin (ms), tstep (ms) as float32; number of vertices and the vertex
# numbers (0-based) as uint32; number of time points (uint32); values (float32), time point by
# time point
function _read_stc(
    file_name::String,
)::@NamedTuple{vertices::Vector{Int64}, values::Matrix{Float64}, time::Vector{Float64}}
    open(file_name, "r") do fid
        tmin = Float64(ntoh(read(fid, Float32)))
        tstep = Float64(ntoh(read(fid, Float32)))
        nv = Int64(ntoh(read(fid, UInt32)))
        vertices = Int64.(ntoh.(read!(fid, Vector{UInt32}(undef, nv)))) .+ 1
        nt = Int64(ntoh(read(fid, UInt32)))
        filesize(file_name) == 16 + 4 * nv + 4 * nv * nt ||
            throw(
                ArgumentError(
                    "$file_name is not a valid STC file (size does not match $nv vertices × $nt time points).",
                ),
            )
        v = Float64.(ntoh.(read!(fid, Vector{Float32}(undef, nv * nt))))
        # tmin and tstep in ms; time points as MNE-Python: tmin + k * tstep
        time = (tmin .+ (0:(nt - 1)) .* tstep) ./ 1000
        return (vertices = vertices, values = reshape(v, nv, nt), time = collect(time))
    end
end

# MNE .w (big endian): 2 bytes (latency, not used); number of vertices (3-byte integer); for
# each vertex: vertex number (0-based, 3-byte integer) and value (float32)
function _read_w(
    file_name::String,
)::@NamedTuple{vertices::Vector{Int64}, values::Matrix{Float64}, time::Vector{Float64}}
    read3(fid) = (
        b = read(fid, 3);
        length(b) == 3 || throw(EOFError());
        (Int64(b[1]) << 16) | (Int64(b[2]) << 8) | Int64(b[3])
    )
    open(file_name, "r") do fid
        skip(fid, 2)
        nv = read3(fid)
        filesize(file_name) == 5 + 7 * nv ||
            throw(
                ArgumentError(
                    "$file_name is not a valid w file (size does not match $nv vertices).",
                ),
            )
        vertices = zeros(Int64, nv)
        values = zeros(nv, 1)
        for i = 1:nv
            vertices[i] = read3(fid) + 1
            values[i] = Float64(ntoh(read(fid, Float32)))
        end
        return (vertices = vertices, values = values, time = [0.0])
    end
end
