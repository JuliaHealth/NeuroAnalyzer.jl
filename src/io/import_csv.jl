export import_csv

"""
    import_csv(file_name; <keyword arguments>)

Load a CSV (or gzip-compressed CSV) file and return a `NeuroAnalyzer.NEURO` object.

The file layout (time × channels or channels × time) is detected automatically from the type of the first column:

- **Time × channels**: first column is numeric (time axis); remaining columns are channels labelled by their header row.
- **Channels × time**: first column is a string (channel names); remaining column headers are parsed as time points.

The time axis must be in milliseconds. Sampling rate is inferred from the mean step between time points; the imported time axis starts at 0.

Gzip-compressed files (`.csv.gz`) are decompressed automatically by `CSV.jl`.

# Arguments

- `file_name::String`: path to the `.csv` or `.csv.gz` file
- `detect_type::Bool=true`: infer channel type from channel label
- `clean_labels::Bool=true`: normalize channel labels (see `import_recording()`)
- `line_frequency::Real=50`: power line frequency in Hz (50 or 60; not stored in the file), saved in the header (`obj.header.recording[:line_frequency]`)

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`export_csv()`, `import_recording()`
"""
function import_csv(
    file_name::String;
    detect_type::Bool = true,
    clean_labels::Bool = true,
    line_frequency::Real = 50,
)::NA.NEURO
    # validate
    line_frequency > 0 || throw(ArgumentError("line_frequency must be > 0."))
    isfile(file_name) ||
        throw(ArgumentError("File $file_name cannot be loaded."))
    detect_format(file_name) in [:csv, :csv_gz] ||
        throw(ArgumentError("$file_name is not CSV file."))

    file_type = "CSV"

    # ------------------------------------------------------------------ #
    # detect layout and extract time axis + signal matrix                 #
    # ------------------------------------------------------------------ #
    # layout: rows = channels, columns = time points
    wide = _csv_channel_rows(file_name)
    time_pts_raw, clabels_tmp, data = if !isnothing(wide)
        wide
    else
        df = CSV.read(
            file_name,
            DataFrame;
            stringtype = String,
        )
        if eltype(df[!, 1]) <: Real
            # layout: rows = time points, columns = channels
            # first column is the time axis; remaining columns are channels
            x = Array{Float64, 3}(undef, DataFrames.ncol(df) - 1, DataFrames.nrow(df), 1)
            for k in axes(x, 1)
                x[k, :, 1] .= df[!, k + 1]
            end
            Float64.(df[!, 1]), String.(names(df)[2:end]), x
        else
            # layout: rows = channels, columns = time points
            # first column holds channel names; remaining column headers are time
            parse.(Float64, names(df)[2:end]),
            string.(df[:, 1]),
            reshape(Matrix{Float64}(df[!, 2:end]), DataFrames.nrow(df), :, 1)
        end
    end
    ch_n = size(data, 1)

    # ------------------------------------------------------------------ #
    # sampling rate                                                      #
    # ------------------------------------------------------------------ #
    length(time_pts_raw) >= 2 ||
        throw(ArgumentError("$file_name must contain at least 2 time points."))
    # time is in ms; the mean step is more robust to rounding than the first step alone
    dt = (time_pts_raw[end] - time_pts_raw[1]) / (length(time_pts_raw) - 1)
    dt > 0 || throw(ArgumentError("Time points in $file_name must be increasing."))
    # NeuroAnalyzer stores integer sampling rates (non-integer rates are resampled)
    data, sampling_rate = _integer_rate(data, 1000 / dt)

    # ------------------------------------------------------------------ #
    # Reconstruct a canonical time axis (in seconds) starting at 0       #
    # ------------------------------------------------------------------ #
    n_samples = size(data, 2) * size(data, 3)
    time_pts = _time_axis(n_samples, sampling_rate)
    epoch_time =
        _time_axis(size(data, 2), sampling_rate)

    # ------------------------------------------------------------------ #
    # channel metadata                                                   #
    # ------------------------------------------------------------------ #
    clabels = clean_labels ? _clean_labels(clabels_tmp) : String.(strip.(clabels_tmp))
    ch_type = detect_type ? _set_channel_types(clabels, "eeg") : repeat(["eeg"], ch_n)
    units = [_ch_units(ch_type[idx]) for idx = 1:ch_n]

    markers = DataFrame(
        :type => String[],
        :start => Float64[],
        :length => Float64[],
        :value => String[],
        :channel => Vector{String}[],
    )

    # ------------------------------------------------------------------ #
    # assemble NEURO object                                               #
    # ------------------------------------------------------------------ #
    s = _create_subject(;
        id = "", first_name = "", middle_name = "", last_name = "",
        handedness = "", head_circumference = -1, nasion_inion = -1, tragus_tragus = -1,
        weight = -1, height = -1,
    )
    r = _create_recording_eeg(;
        data_type = "eeg",
        file_name = file_name,
        file_type = file_type,
        recording = "",
        recording_date = "",
        recording_time = "",
        channel_type = ch_type,
        channel_order = _sort_channels(ch_type),
        reference = _detect_montage(clabels_tmp, ch_type, "eeg"),
        clabels = clabels,
        transducers = repeat([""], ch_n),
        units = units,
        prefiltering = repeat([""], ch_n),
        line_frequency = line_frequency,
        sampling_rate = sampling_rate,
        gain = ones(ch_n),
        bad_channels = zeros(Bool, ch_n),
    )
    hdr = _create_header(; subject = s, recording = r)

    locs = _initialize_locs()
    obj = NA.NEURO(hdr, String[], markers, locs, time_pts, epoch_time, data)
    _initialize_locs!(obj)

    _imported(obj)

    return obj
end

# CSV file with channels in rows (time points, channel names, channels × samples × 1), without a
# table that has a column for each time point; `nothing` if the file has another layout or needs
# CSV.jl (quoted or missing values, other delimiters)
function _csv_channel_rows(
    file_name::String,
)::Union{Nothing, Tuple{Vector{Float64}, Vector{String}, Array{Float64, 3}}}
    return open(file_name, "r") do fid
        gz = read(fid, 2) == UInt8[0x1f, 0x8b]
        seekstart(fid)
        io = gz ? CodecZlib.GzipDecompressorStream(fid) : fid
        # header: name of the first column, time points
        hdr = readline(io)
        delims = Base.filter(d -> occursin(d, hdr), [',', '\t', ';'])
        length(delims) == 1 || return nothing
        delim = UInt8(delims[1])
        time_pts = Vector{Float64}(undef, count(==(delims[1]), hdr))
        o = findfirst(==(delim), codeunits(hdr))
        _parse_numbers!(time_pts, hdr, (o + 1):ncodeunits(hdr), delim) || return nothing

        txt = String(read(io))
        occursin('"', txt) && return nothing
        lines = _line_ranges(txt)
        isempty(lines) && return nothing
        clabels = fill("", length(lines))
        x = Matrix{Float64}(undef, length(time_pts), length(lines))
        ok = zeros(Bool, length(lines))
        Threads.@threads for k in eachindex(lines)
            l = _csv_channel_row!(view(x, :, k), txt, lines[k], delim)
            isnothing(l) || (clabels[k] = l; ok[k] = true)
        end
        all(ok) || return nothing
        return time_pts, clabels, reshape(permutedims(x), length(lines), :, 1)
    end
end

# channel name (returned) and values (→ x) in the bytes r of the text; `nothing`: not a row of a
# channel
function _csv_channel_row!(
    x::AbstractVector{Float64},
    txt::String,
    r::UnitRange{Int64},
    delim::UInt8,
)::Union{Nothing, String}
    b = codeunits(txt)
    o = findnext(==(delim), b, first(r))
    (isnothing(o) || o > last(r)) && return nothing
    l = String(b[first(r):(o - 1)])
    # channel names, not numbers
    (!isempty(l) && isletter(first(l)) && isnothing(tryparse(Float64, l))) || return nothing
    return _parse_numbers!(x, txt, (o + 1):last(r), delim) ? l : nothing
end
