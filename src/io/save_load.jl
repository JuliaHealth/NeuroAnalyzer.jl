export save_neuro
export load_neuro

# NeuroAnalyzer NEURO file layout (HDF5, see save_neuro()); the version is increased when the
# layout changes, files of older versions are converted by _neuro_migrate!()
const _NEURO_FORMAT = "NeuroAnalyzer NEURO"
const _NEURO_FORMAT_VERSION = 1

"""
    save_neuro(obj; <keyword arguments>)

Save `NeuroAnalyzer.NEURO` object to `file_name` file (HDF5).

The file layout (readable by any HDF5 software, e.g. h5py, MATLAB `h5read()`, HDFView):

- root attributes: `format` ("NeuroAnalyzer NEURO"), `format_version` (1), `neuroanalyzer_version`
- `/data`: signals, Julia array of size channels × samples × epochs (attribute `dimensions`); HDF5 stores arrays in row-major order, so other software sees it as epochs × samples × channels; chunked (one chunk per channel and epoch, up to 2^17 samples) and compressed
- `/time_pts`, `/epoch_time`: time points (s)
- `/history`: processing history (strings)
- `/header/notes`: notes (string)
- `/header/subject`, `/header/recording`: header dictionaries, one member per field
- `/markers`, `/epochs`, `/locs`: tables, one dataset per column (group attribute `columns`: column order)

Values that are not numbers, strings or arrays of them (e.g. symbols, vectors of vectors, dictionaries, tables) are stored as groups or datasets with the `na_type` attribute describing them.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `file_name::String`: name of the file to save to (`.hdf`)
- `overwrite::Bool=false`: if `true`, overwrite an existing file
- `compress::Int64=1`: compression (deflate) level of `/data`, 0 (no compression, fastest) to 9; higher levels make slightly smaller files but are slower

# Returns

- `Nothing`

# See also

`load_neuro()`, `export_recording()`, `save_study()`

# Examples

```julia
save_neuro(eeg; file_name = "eeg.hdf")
eeg = load_neuro("eeg.hdf")
```
"""
function save_neuro(
    obj::NA.NEURO;
    file_name::String,
    overwrite::Bool = false,
    compress::Int64 = 1,
)::Nothing
    # validate
    (isfile(file_name) && !overwrite) && throw(
        ArgumentError("File $file_name cannot be saved, to overwrite use overwrite=true."),
    )
    lowercase(splitext(file_name)[2]) == ".hdf" ||
        throw(ArgumentError("Filename extension must be .hdf"))
    _in(compress, (0, 9), "compress")

    obj.header.recording[:file_name] = file_name

    # written to a temporary file: an existing file is replaced only if saving succeeds
    tmp_file = file_name * ".tmp"
    try
        HDF5.h5open(tmp_file, "w") do f
            a = HDF5.attributes(f)
            a["format"] = _NEURO_FORMAT
            a["format_version"] = _NEURO_FORMAT_VERSION
            a["neuroanalyzer_version"] = string(pkgversion(NA))

            d = obj.data
            if compress > 0 && all(>(0), size(d))
                ds = HDF5.create_dataset(
                    f, "data", Float64, size(d);
                    chunk = (1, min(size(d, 2), 2^17), 1), shuffle = true,
                    deflate = compress,
                )
                _h5_write_chunks(ds, d, compress)
            else
                f["data"] = d
            end
            HDF5.attributes(f["data"])["dimensions"] = ["channel", "sample", "epoch"]
            f["time_pts"] = Vector{Float64}(obj.time_pts)
            f["epoch_time"] = Vector{Float64}(obj.epoch_time)
            f["history"] = Vector{String}(obj.history)

            h = HDF5.create_group(f, "header")
            h["notes"] = obj.header.notes
            _h5_write(h, "subject", obj.header.subject; path = "header/subject")
            _h5_write(h, "recording", obj.header.recording; path = "header/recording")

            _h5_write(f, "markers", obj.markers)
            _h5_write(f, "epochs", obj.epochs)
            return _h5_write(f, "locs", obj.locs)
        end
        mv(tmp_file, file_name; force = true)
    finally
        rm(tmp_file; force = true)
    end

    return nothing
end

"""
    load_neuro(file_name; <keyword arguments>)

Load `NeuroAnalyzer.NEURO` object from `file_name` file (saved by `save_neuro()` of NeuroAnalyzer v0.26.12 or later).

Selected channels and/or epochs may be loaded: only these signals are read from the file.

# Arguments

- `file_name::String`: name of the file to load
- `ch::Union{Nothing, String, Vector{String}, Regex}=nothing`: channel name(s) to load (default: all); NIRS: selecting an intensity or OD channel also loads the channels of the same optode pair at the other wavelengths
- `ep::Union{Nothing, Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) to load; `:all` (or `nothing`): all epochs; averaged objects loaded without epoch 1 (the average) are EEG or MEG objects

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`save_neuro()`
"""
function load_neuro(
    file_name::String;
    ch::Union{Nothing, String, Vector{String}, Regex} = nothing,
    ep::Union{Nothing, Int64, AbstractVector{<:Integer}, Symbol} = :all,
)::NA.NEURO
    # validate
    if ep isa Symbol
        ep === :all || throw(
            ArgumentError("ep must be an epoch number, a vector of epoch numbers or :all."),
        )
        ep = nothing
    end
    ep isa AbstractVector && (ep = collect(Int64, ep))
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))

    fmt = _neuro_format_version(file_name)
    isnothing(fmt) && throw(
        ArgumentError(
            "$file_name is not a NeuroAnalyzer file of v0.26.12 or later (files saved with JLD2 by older versions of NeuroAnalyzer are not supported).",
        ),
    )
    fmt > _NEURO_FORMAT_VERSION && throw(
        ArgumentError(
            "$file_name was saved by a newer version of NeuroAnalyzer (file format version $fmt); update NeuroAnalyzer to load it.",
        ),
    )
    obj = HDF5.h5open(f -> _load_neuro_hdf5(f, fmt; ch = ch, ep = ep), file_name, "r")

    (isnothing(ch) && isnothing(ep)) || _history!(obj, "load_neuro", (; ch, ep))

    _info(
        "Loaded: " *
        _datatype_label(obj) *
        " ($(nchannels(obj)) × $(epoch_len(obj)) × $(nepochs(obj)); $(round(obj.time_pts[end], digits = 2)) s)",
    )

    return obj
end

# write the signal `d` to the dataset `ds` (chunks of one channel and epoch, filters: shuffle
# and deflate): the chunks are compressed here in parallel, as HDF5 compresses them one at a
# time (and only one thread can use HDF5); the file is the same as written by HDF5
function _h5_write_chunks(
    ds::HDF5.Dataset,
    d::AbstractArray{<:Real, 3},
    level::Int64,
)::Nothing
    n = HDF5.get_chunk(ds)[2]
    idx = vec(CartesianIndices((size(d, 1), cld(size(d, 2), n), size(d, 3))))
    # compressed chunks are kept in the memory until they are written: up to 256 MB at once
    for part in Iterators.partition(idx, max(Threads.nthreads(), 2^28 ÷ (8 * n)))
        z = Vector{Vector{UInt8}}(undef, length(part))
        Threads.@threads for r in _sample_blocks(length(part), 1; min_len = 1)
            x = Vector{Float64}(undef, n)
            s = Vector{UInt8}(undef, 8 * n)
            codec = CodecZlib.ZlibCompressor(; level = level)
            CodecZlib.TranscodingStreams.initialize(codec)
            try
                for i in r
                    ch_idx, k, ep_idx = Tuple(part[i])
                    t = ((k - 1) * n + 1):min(k * n, size(d, 2))
                    # the last chunk is stored whole
                    fill!(x, 0)
                    copyto!(x, @view(d[ch_idx, t, ep_idx]))
                    # shuffle filter: first bytes of all samples, then the second ones, …
                    b = reinterpret(reshape, UInt8, x)
                    permutedims!(reshape(s, n, 8), b, (2, 1))
                    z[i] = transcode(codec, s)
                end
            finally
                CodecZlib.TranscodingStreams.finalize(codec)
            end
        end
        for (i, c) in enumerate(part)
            HDF5.do_write_chunk(ds, (c[1], (c[2] - 1) * n + 1, c[3]), z[i])
        end
    end
    return nothing
end

# file format version of a NEURO file written by save_neuro(); nothing: an HDF5 file without
# the format attribute (e.g. a JLD2 file of an older version)
function _neuro_format_version(file_name::String)::Union{Nothing, Int64}
    HDF5.ishdf5(file_name) || throw(
        ArgumentError("$file_name is not a NeuroAnalyzer file (not an HDF5 file)."),
    )
    return HDF5.h5open(file_name, "r") do f
        a = HDF5.attributes(f)
        haskey(a, "format") || return nothing
        fmt = string(read(a["format"]))
        fmt == _STUDY_FORMAT && throw(
            ArgumentError(
                "$file_name contains a NeuroAnalyzer study (use load_study()).",
            ),
        )
        fmt == _NEURO_FORMAT ||
            throw(ArgumentError("$file_name is not a NeuroAnalyzer file ($fmt)."))
        return Int64(read(a["format_version"]))
    end
end

# conversion of files of older format versions (to the current layout, before reading)
function _neuro_migrate(::HDF5.File, ::Int64)::Nothing
    # format version 1 is the first version
    return nothing
end

# averages had the data types "erp" (EEG), "erf" (MEG) and "nirs" before v0.29.0; averaged NIRS
# epochs are recognized by the unknown onset (NaN) of epoch 1 (imported averages of several
# conditions, one in each epoch, stay "nirs")
function _migrate_average!(obj::NA.NEURO)::Nothing
    rec = obj.header.recording
    dt = rec[:data_type]
    if dt == "nirs"
        ep = _epochs_table(obj)
        isnan(ep.onset[1]) || return nothing
        n = DataFrames.nrow(ep)
        n == 1 || get(rec, :nave, 0) > 0 || !all(isnan, ep.onset) ||
            ep.source[1] == "grand average" || return nothing
    elseif !(dt in ("erp", "erf"))
        return nothing
    end
    rec[:data_type] = "avg"
    return nothing
end

# read the HDF5 layout (see save_neuro())
function _load_neuro_hdf5(
    f, fmt::Int64;
    ch::Union{Nothing, String, Vector{String}, Regex} = nothing,
    ep::Union{Nothing, Int64, Vector{Int64}, AbstractUnitRange{Int64}} = nothing,
)::NA.NEURO
    _neuro_migrate(f, fmt)
    for k in ("data", "time_pts", "epoch_time", "history", "header", "markers", "epochs",
        "locs")
        haskey(f, k) || throw(ArgumentError("The file is damaged (no /$k)."))
    end

    h = f["header"]
    subject = Dict{Symbol, Any}(_h5_read(h["subject"]))
    recording = Dict{Symbol, Any}(_h5_read(h["recording"]))
    # head measurements added after format version 1: -1 (unknown) in older files
    for k in (:head_circumference, :nasion_inion, :tragus_tragus)
        haskey(subject, k) || (subject[k] = -1)
    end
    # the file size was stored in the header of older files
    delete!(recording, :file_size_mb)
    header = NA.HEADER(subject, recording, read(h["notes"]))
    hist = read(f["history"])
    history = isempty(hist) ? String[] : Vector{String}(hist)

    ds = f["data"]
    ch_n, ep_len, ep_n = size(ds)
    # the header and metadata are selected on an object without samples (the data are
    # read afterwards)
    obj = NA.NEURO(
        header, history, _h5_read(f["markers"]), _h5_read(f["epochs"]),
        _h5_read(f["locs"]), Vector{Float64}(read(f["time_pts"])),
        Vector{Float64}(read(f["epoch_time"])), zeros(Float64, ch_n, 0, ep_n),
    )

    # MEP of v0.28.0 and older (one channel per pulse): converted with all channels
    if _is_old_mep(recording) && !(isnothing(ch) && isnothing(ep))
        obj = _load_neuro_hdf5(f, fmt)
        n_h = length(obj.history)
        isnothing(ch) || keep_channel!(obj; ch = ch)
        isnothing(ep) || keep_epoch!(obj; ep = sort(unique(_n2v(ep))))
        resize!(obj.history, n_h)
        return obj
    end

    # averages: data types "erp", "erf" and "nirs" in files of v0.28.0 and older
    _migrate_average!(obj)

    # channels
    ch_idx = collect(1:ch_n)
    if !isnothing(ch)
        ch_idx = get_channel(obj; ch = ch)
        ch_idx = unique(ch_idx isa Integer ? [Int64(ch_idx)] : Vector{Int64}(ch_idx))
        isempty(ch_idx) && throw(ArgumentError("No channels selected."))
        _nirs_n_opt(obj.header.recording) > 0 &&
            (ch_idx = _nirs_pair_wl(obj, ch_idx; msg = "Also loading"))
        sort!(ch_idx)
        length(ch_idx) < ch_n && _select_channels!(obj, ch_idx)
    end

    # number of averaged epochs: not stored in files of v0.28.0 and older
    rec = obj.header.recording
    haskey(rec, :nave) || (rec[:nave] = _nave(obj) > 1 ? _nave(obj) : 0)

    # epochs
    ep_idx = collect(1:ep_n)
    if !isnothing(ep)
        ep_idx = sort(unique(_n2v(ep)))
        isempty(ep_idx) && throw(ArgumentError("No epochs selected."))
        all(e -> 1 <= e <= ep_n, ep_idx) ||
            throw(ArgumentError("ep must be in [1, $ep_n]."))
        if length(ep_idx) < ep_n
            1 in ep_idx || _remove_average!(obj)
            obj.epochs =
                DataFrames.nrow(obj.epochs) == ep_n ? obj.epochs[ep_idx, :] :
                DataFrame()
            _delete_epoch_markers!(
                obj.markers, setdiff(1:ep_n, ep_idx), ep_len / sr(obj),
            )
        end
    end

    # signals: contiguous runs of channels of each epoch (HDF5 reads ranges)
    if length(ch_idx) == ch_n && length(ep_idx) == ep_n
        obj.data = read(ds)
    else
        data = Array{Float64, 3}(undef, length(ch_idx), ep_len, length(ep_idx))
        runs = UnitRange{Int64}[]
        for c in ch_idx
            if !isempty(runs) && last(runs[end]) == c - 1
                runs[end] = first(runs[end]):c
            else
                push!(runs, c:c)
            end
        end
        for (k, e) in enumerate(ep_idx)
            pos = 1
            for r in runs
                data[pos:(pos + length(r) - 1), :, k] = ds[r, :, e]
                pos += length(r)
            end
        end
        obj.data = data
        length(ep_idx) < ep_n && ((obj.time_pts, obj.epoch_time) = _get_t(obj))
    end
    obj.epochs = _epochs_table(obj)
    _migrate_mep!(obj)

    return obj
end
