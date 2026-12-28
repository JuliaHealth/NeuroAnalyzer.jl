export export_stc

"""
    export_stc(file_name, stc; <keyword arguments>)

Save a scalar source estimate as source estimate files of MNE-Python and MNE-C (`mne.read_source_estimate()`, `import_stc()`):

- cortical source spaces (`:lh`, `:rh`): `<name>-lh.stc` and `<name>-rh.stc` (a hemisphere without sources is saved without vertices)
- a volume or discrete source space: `<name>-vl.stc`
- `.w` files (`file_name` ending with `.w`, one time point, e.g. sensitivity maps): `<name>-lh.w` and `<name>-rh.w`, cortical source spaces only

`<name>` is `file_name` without the extension and the `-lh`, `-rh`, `-vl` suffix. The files contain the vertex numbers of the sources (`stc.src.vertices`), the time of the first time point and the time step (in ms; `.stc`: the time points must be evenly spaced) and the values as Float32 (in the units of `stc`; MNE-Python: A·m for currents). Vector source estimates (saved by MNE-Python as HDF5 files only) and estimates of mixed source spaces are not supported.

# Arguments

- `file_name::String`: name of the file to save (`.stc` or `.w`)
- `stc::NeuroAnalyzer.SOURCEESTIMATE`
- `overwrite::Bool=false`: overwrite existing files

# Returns

- `Vector{String}`: names of the saved files

# See also

`export_bem()`, `export_fwd()`, `export_inv()`, `export_src()`, `export_trans()`, `export_cov()`, `import_stc()`
"""
function export_stc(
    file_name::String,
    stc::NA.SOURCEESTIMATE;
    overwrite::Bool = false,
)::Vector{String}
    # validate
    stem, ext = splitext(file_name)
    ext = lowercase(ext)
    ext in (".stc", ".w") || throw(ArgumentError("file_name must end with .stc or .w."))
    size(stc.data, 2) == 1 ||
        throw(
            ArgumentError(
                "Only scalar source estimates can be saved (vector estimates: use a component or the amplitude).",
            ),
        )
    nt = length(stc.time)
    ext == ".w" && nt != 1 &&
        throw(
            ArgumentError(
                ".w files have one time point; stc has $nt (select one time point).",
            ),
        )
    if nt > 1
        dt = diff(stc.time)
        all(d -> isapprox(d, dt[1]; rtol = 1e-6), dt) ||
            throw(ArgumentError(".stc files need evenly spaced time points."))
    end
    stem = replace(stem, r"-(lh|rh|vl)$" => "")

    # files: (name, sources of stc)
    kinds = unique(stc.src.kind)
    files = Tuple{String, Vector{Int64}}[]
    if kinds == [:surface]
        all(in((:lh, :rh)), stc.src.spaces) ||
            throw(ArgumentError("The cortical spaces must be :lh and :rh."))
        for h in (:lh, :rh)
            k = findfirst(==(h), stc.src.spaces)
            s = isnothing(k) ? Int64[] : findall(==(k), stc.src.space)
            push!(files, ("$stem-$h$ext", s))
        end
    elseif length(stc.src.spaces) == 1 && stc.src.kind[1] in (:volume, :discrete)
        ext == ".w" && throw(ArgumentError(".w files are for cortical source spaces only."))
        push!(files, ("$stem-vl$ext", collect(axes(stc.data, 1))))
    else
        throw(
            ArgumentError(
                "Only cortical (:lh, :rh) or single volume/discrete source spaces can be saved.",
            ),
        )
    end
    for (f, _) in files
        !overwrite && isfile(f) &&
            throw(
                ArgumentError("File $f cannot be saved, to overwrite use overwrite=true."),
            )
    end

    for (f, s) in files
        # vertices in increasing order (as MNE-Python)
        s = s[sortperm(stc.src.vertices[s])]
        v = stc.src.vertices[s] .- 1
        vals = stc.data[s, 1, :]
        if ext == ".stc"
            _write_stc(f, v, vals, stc.time)
        else
            _write_w(f, v, vec(vals))
        end
    end
    _info(
        "Saved: $(size(stc.data, 1)) sources, $nt time point$(_pl(stc.time)) to $(join(first.(files), ", "))",
    )

    return first.(files)
end

# MNE .stc (big endian): tmin, tstep (ms, float32); number of vertices, vertex numbers (0-based,
# uint32); number of time points (uint32); values (float32), time point by time point
function _write_stc(
    file_name::String,
    v::AbstractVector{<:Integer},
    vals::AbstractMatrix{<:Real},
    time::AbstractVector{<:Real},
)::Nothing
    tstep = length(time) > 1 ? (time[end] - time[1]) / (length(time) - 1) : 0.0
    open(file_name, "w") do fid
        write(fid, hton(Float32(1000 * time[1])))
        write(fid, hton(Float32(1000 * tstep)))
        write(fid, hton(UInt32(length(v))))
        write(fid, hton.(UInt32.(v)))
        write(fid, hton(UInt32(length(time))))
        return write(fid, hton.(Float32.(vec(vals))))
    end
    return nothing
end

# MNE .w (big endian): 2 bytes (latency: 0); number of vertices (3-byte integer); vertex number
# (0-based, 3-byte integer) and value (float32) of each vertex
function _write_w(
    file_name::String,
    v::AbstractVector{<:Integer},
    vals::AbstractVector{<:Real},
)::Nothing
    write3(fid, x) = write(fid, UInt8[(x >> 16) & 0xff, (x >> 8) & 0xff, x & 0xff])
    all(<(2^24), v) && length(v) < 2^24 ||
        throw(ArgumentError(".w files store vertex numbers < 2²⁴."))
    open(file_name, "w") do fid
        write(fid, zeros(UInt8, 2))
        write3(fid, length(v))
        for (x, y) in zip(v, vals)
            write3(fid, x)
            write(fid, hton(Float32(y)))
        end
    end
    return nothing
end
