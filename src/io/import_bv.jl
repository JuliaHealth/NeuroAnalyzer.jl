export import_bv
"""
    import_bv(file_name; <keyword arguments>)

Load a BrainVision BV/BVCDF recording and return a `NeuroAnalyzer.NEURO` object.

At minimum two files are required: a `.vhdr` (or `.ahdr`) header file and the corresponding `.eeg` signal file. Event markers are loaded automatically from the `.vmrk` file when present, or from a BIDS-style `_events.tsv` sidecar.

The signal may be stored as binary data or as text (`DataFormat=ASCII`, exported by BrainVision Analyzer; decimal point or comma, channels in columns or in rows).

Segmented files (BrainVision Analyzer: `SegmentationType` and `SegmentDataPoints` of the header) are imported as epochs: the epoch time is relative to the `Time 0` markers of the segments, the condition of an epoch is the description of its `Time 0` marker or, if it is empty, of the stimulus or response marker at time 0. An averaged file (`Averaged=YES`) with one segment is an object of data type `erp`, its number of averaged segments is stored in the header notes; the averages of a file with several segments are imported as epochs. The `Time 0` markers and the `New Segment` markers at the start of the segments are not kept.

The additional channel that BrainVision Recorder writes to the signal files of V-Amp recordings (`.ahdr`) is removed.

Channel locations are read from the `[Coordinates]` section of the header when available (no unit if the electrodes are on the unit sphere, otherwise in mm), impedances of the electrodes from the impedance table of BrainVision Recorder (`[Comment]` section; `obj.header.recording[:impedance]`, in kΩ). A BIDS JSON sidecar (`.json`) is parsed for the task (header notes).

# Arguments

- `file_name::String`: path to the `.vhdr` or `.ahdr` header file
- `detect_type::Bool=true`: infer channel type from channel label
- `clean_labels::Bool=true`: normalize channel labels (see `import_recording()`)
- `line_frequency::Real=50`: power line frequency in Hz (50 or 60; not stored in the file), saved in the header (`obj.header.recording[:line_frequency]`)

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`export_bv()`, `import_recording()`
"""
function import_bv(
    file_name::String;
    detect_type::Bool = true,
    clean_labels::Bool = true,
    line_frequency::Real = 50,
)::NA.NEURO
    # validate
    line_frequency > 0 || throw(ArgumentError("line_frequency must be > 0."))
    isfile(file_name) ||
        throw(ArgumentError("File $file_name cannot be loaded."))
    detect_format(file_name) === :bv ||
        throw(ArgumentError("$file_name is not BrainVision file."))
    lowercase(splitext(file_name)[2]) in (".vhdr", ".ahdr") ||
        throw(ArgumentError("file_name must be a .vhdr or .ahdr file."))

    # ------------------------------------------------------------------ #
    # read and pre-process header lines                                  #
    # ------------------------------------------------------------------ #
    vhdr = try
        readlines(file_name)
    catch
        throw(ArgumentError("File $file_name cannot be loaded."))
    end

    # strip UTF-8 BOM (EF BB BF) if present on the first line
    vhdr[1] = replace(vhdr[1], '\ufeff' => "")
    startswith(lowercase(replace(vhdr[1], " " => "")), "brainvision") ||
        throw(ArgumentError("$file_name is not a BrainVision .VHDR file."))

    file_type = "BrainVision"

    # remove comment lines (lines starting with ';')
    Base.filter!(l -> !startswith(l, ';'), vhdr)

    # header lines with spaces (channel table of the [Comment] section)
    vhdr_raw = copy(vhdr)
    # Remove all spaces so key=value parsing is whitespace-insensitive.
    vhdr = replace.(vhdr, " " => "")

    # ------------------------------------------------------------------ #
    # helper: extract the value for a given key from the header lines    #
    # returns `nothing` when the key is absent                           #
    # ------------------------------------------------------------------ #
    function vhdr_get(key)
        matches = vhdr[startswith.(lowercase.(vhdr), lowercase(key) * "=")]
        # limit = 2: the value itself may contain '='
        return isempty(matches) ? nothing : split(matches[1], '='; limit = 2)[2]
    end

    # ------------------------------------------------------------------ #
    # parse scalar header fields                                         #
    # ------------------------------------------------------------------ #
    eeg_file = something(vhdr_get("DataFile"), "")
    marker_file = something(vhdr_get("MarkerFile"), "")
    data_format = lowercase(something(vhdr_get("DataFormat"), ""))
    data_orientation = lowercase(something(vhdr_get("DataOrientation"), ""))
    binary_format = lowercase(something(vhdr_get("BinaryFormat"), ""))
    data_domain = lowercase(something(vhdr_get("DataType"), "timedomain"))
    data_domain == "timedomain" || throw(
        ArgumentError(
            "$file_name: data type \"$data_domain\" is not supported, only signals in the time domain.",
        ),
    )
    ch_n = parse(Int64, something(vhdr_get("NumberOfChannels"), "0"))
    sampling_interval = parse(Float64, something(vhdr_get("SamplingInterval"), "0"))
    averaged = lowercase(something(vhdr_get("Averaged"), "no")) == "yes"
    averaged_segments =
        something(tryparse(Int64, something(vhdr_get("AveragedSegments"), "0")), 0)
    # data points of a segment (0: continuous recording)
    segment_points =
        something(tryparse(Int64, something(vhdr_get("SegmentDataPoints"), "0")), 0)
    segmentation = lowercase(something(vhdr_get("SegmentationType"), "notsegmented"))
    (averaged || segmentation != "notsegmented") || (segment_points = 0)

    dir = dirname(file_name)
    eeg_file = replace(eeg_file, raw"$b" => dir)
    marker_file = replace(marker_file, raw"$b" => dir)

    # ------------------------------------------------------------------ #
    # locate section indices                                             #
    # ------------------------------------------------------------------ #
    channels_idx = findfirst(l -> startswith(lowercase(l), "[channelinfos]"), vhdr)
    locs_idx = findfirst(l -> startswith(lowercase(l), "[coordinates]"), vhdr)
    soft_filt_idx = findfirst(l -> startswith(lowercase(l), "softwarefilters"), vhdr)
    channels_idx = something(channels_idx, 0)
    locs_idx = something(locs_idx, 0)
    soft_filt_idx = something(soft_filt_idx, 0)

    # ------------------------------------------------------------------ #
    # software filters (informational only)                              #
    # ------------------------------------------------------------------ #
    soft_filt = false
    if soft_filt_idx != 0 && soft_filt_idx + 2 <= length(vhdr)
        if lowercase(vhdr[soft_filt_idx + 2]) != "disabled"
            _info(
                "Embedded software filters are not implemented yet; " *
                "if you have such a file, please send it to adam.wysokinski@neuroanalyzer.org",
            )
        end
    end
    # BIDS sidecars: sub-01_task-x_eeg.vhdr → sub-01_task-x_channels.tsv / _events.tsv
    # (only the "_eeg" suffix of the file name is replaced, not "eeg" elsewhere in the path)
    bids_base = splitext(file_name)[1]
    bids_base = endswith(bids_base, "_eeg") ? bids_base[1:(end - 4)] : ""
    soft_filt_file = bids_base == "" ? "" : bids_base * "_channels.tsv"
    events_file = bids_base == "" ? "" : bids_base * "_events.tsv"
    isfile(soft_filt_file) && (
        soft_filt =
            CSV.read(soft_filt_file, DataFrame; stringtype = String, missingstring = "n/a")
    )

    # ------------------------------------------------------------------ #
    # optional BIDS JSON sidecar                                         #
    # ------------------------------------------------------------------ #
    # extract once
    ext = splitext(file_name)[2]
    js_file = replace(file_name, ext => ".json")
    e_name = ""
    e_notes = ""
    r_notes = ""
    ref = ""
    if isfile(js_file)
        js = JSON.parsefile(js_file; dicttype = Dict{String, Any})
        "TaskName" in keys(js) && (e_name = js["TaskName"])
        "TaskDescription" in keys(js) && (e_notes = js["TaskDescription"])
        "ManufacturersModelName" in keys(js) && (r_notes = js["ManufacturersModelName"])
        "EEGReference" in keys(js) && (ref = js["EEGReference"])
    end

    # ------------------------------------------------------------------ #
    # per-channel metadata from [ChannelInfos]                           #
    # ------------------------------------------------------------------ #
    patient = ""
    recording = ""
    recording_date = ""
    recording_time = ""
    transducers = repeat([""], ch_n)
    units = repeat([""], ch_n)
    gain = ones(ch_n)
    prefiltering = repeat([""], ch_n)
    # filters of the channel table in [Comment] (BrainVision Recorder, export_bv()); a BIDS
    # channels.tsv (below) overrides them
    bv_filt = _bv_filter_table(vhdr_raw, ch_n)
    isnothing(bv_filt) || (prefiltering = bv_filt)
    clabels = repeat([""], ch_n)
    ref_chs = repeat([""], ch_n)

    for idx = 1:ch_n
        fields = split(split(vhdr[idx + channels_idx], '='; limit = 2)[2], ',')
        clabels[idx] = _bv_unescape(fields[1])
        ref_chs[idx] = length(fields) >= 2 ? fields[2] : ""
        if length(fields) >= 3 && fields[3] != ""
            gain[idx] = parse(Float64, fields[3])
        end
        # unit field is optional; BrainVision default is μV
        units[idx] = length(fields) >= 4 && fields[4] != "" ? fields[4] : "μV"
    end

    # impedances of the electrodes (the labels as in [ChannelInfos])
    impedance = _bv_impedance(vhdr_raw, clabels)

    # ------------------------------------------------------------------ #
    # apply channel-list sidecar (channels.tsv) when present             #
    # ------------------------------------------------------------------ #
    if soft_filt !== false
        DataFrames.nrow(soft_filt) == ch_n || throw(
            ArgumentError(
                "$soft_filt_file lists $(DataFrames.nrow(soft_filt)) channels, $file_name has $ch_n.",
            ),
        )
        clabels = string.(soft_filt[!, :name])
        "units" in names(soft_filt) && (soft_filt[!, :unit] = soft_filt[!, :units])
        "unit" in names(soft_filt) &&
            (
                units = [
                    ismissing(u) ? units[i] : string(u) for
                    (i, u) in enumerate(soft_filt[!, :unit])
                ]
            )
        # BIDS: low_cutoff is the high-pass and high_cutoff the low-pass frequency
        fmt(v) =
            ismissing(v) || !(v isa Real) ? "n/a" : string(round(v; digits = 4)) * " Hz"
        if "low_cutoff" in names(soft_filt) && "high_cutoff" in names(soft_filt)
            prefiltering = [
                "HP: $(fmt(soft_filt[i, :low_cutoff])), LP: $(fmt(soft_filt[i, :high_cutoff]))"
                for i = 1:ch_n
            ]
        end
    end
    clabels = clean_labels ? _clean_labels(clabels) : String.(strip.(clabels))

    ch_type = if detect_type
        _set_channel_types(clabels, "eeg")
    else
        repeat(["eeg"], ch_n)
    end

    # now that ch_type is defined, apply any overrides from the sidecar
    if soft_filt !== false
        if "type" in names(soft_filt)
            for idx = 1:ch_n
                t = soft_filt[idx, :type]
                !ismissing(t) && lowercase(t) in ("eeg", "eog", "ecg", "emg") &&
                    (ch_type[idx] = lowercase(t))
            end
        end
    end

    # file units → NeuroAnalyzer units (V / mV / nV → μV for μV channel types)
    units, u_scale = _resolve_units(units, ch_type)

    # ------------------------------------------------------------------ #
    # channel locations from [Coordinates]                               #
    # ------------------------------------------------------------------ #
    # Ch<n>=<Radius>,<Theta>,<Phi>: theta is the inclination from the z axis (Cz; negative on
    # the left), phi the azimuth from the x axis (T7 → T8), in degrees; radius 0: no position
    bv_xyz = fill(NaN, ch_n, 3)
    bv_radius = 0.0
    if locs_idx != 0
        for l in vhdr[(locs_idx + 1):end]
            startswith(l, '[') && break
            m = match(r"^ch(\d+)=([^,]+),([^,]+),([^,]+)"i, l)
            isnothing(m) && continue
            k = parse(Int64, m[1])
            v = tryparse.(Float64, (m[2], m[3], m[4]))
            (1 <= k <= ch_n && !any(isnothing, v) && v[1] > 0) || continue
            bv_xyz[k, :] =
                v[1] .* [sind(v[2]) * cosd(v[3]), sind(v[2]) * sind(v[3]), cosd(v[2])]
            bv_radius = max(bv_radius, v[1])
        end
    end
    locs = _xyz_locs(clabels, bv_xyz)

    # sampling interval is in μs; convert to Hz.
    sampling_rate = round(Int64, 1 / (sampling_interval / 1.0e6))

    # samples and types of the markers of the .vmrk file (segments)
    mrk_pos = Int64[]
    mrk_type = String[]

    # ------------------------------------------------------------------ #
    # event markers                                                      #
    # ------------------------------------------------------------------ #
    if marker_file != ""
        # Resolve relative marker path against the header file's directory.
        isabspath(marker_file) || (marker_file = joinpath(dir, marker_file))
        isfile(marker_file) ||
            throw(ArgumentError("Marker file $marker_file cannot be loaded."))

        vmrk = readlines(marker_file)
        vmrk[1][1] == '\ufeff' && (vmrk[1] = vmrk[1][4:end])
        Base.filter!(l -> !startswith(l, ';'), vmrk)
        startswith(lowercase(replace(vmrk[1], " " => "")), "brainvision") ||
            throw(ArgumentError("$marker_file is not a valid BrainVision .VMRK file."))

        markers_idx = something(
            findfirst(
                l -> startswith(lowercase(replace(l, " " => "")), "[markerinfos]"),
                vmrk,
            ),
            0,
        )

        # keep only lines that start with "Mk" (case-insensitive marker entries).
        mk_lines =
            Base.filter(l -> startswith(lowercase(l), "mk"), vmrk[(markers_idx + 1):end])
        n_mk = length(mk_lines)

        m_id = repeat([""], n_mk)
        m_desc = repeat(["marker"], n_mk)
        m_pos = zeros(Int64, n_mk)
        m_len = zeros(Int64, n_mk)
        m_ch = zeros(Int64, n_mk)
        m_date = ""

        for (idx, line) in enumerate(mk_lines)
            fields = split(split(line, '='; limit = 2)[2], ',')
            m_id[idx] = _bv_unescape(fields[1])
            fields[2] != "" && (m_desc[idx] = _bv_unescape(fields[2]))
            m_pos[idx] = parse(Int64, fields[3])
            m_len[idx] = parse(Int64, fields[4])
            m_ch[idx] = parse(Int64, fields[5])
            # date and time of the recording: the first New Segment marker with a date
            # (yyyymmddhhmmssuuuuuu; zeros: unknown)
            isempty(m_date) && length(fields) >= 6 &&
                occursin(r"^\d{14}", fields[6]) && !startswith(fields[6], "0000") &&
                (m_date = string(fields[6]))
        end

        # marker positions are 1-based sample numbers; lengths are numbers of samples
        markers = DataFrame(
            # BrainVision marker types (Stimulus, Response, Comment, New Segment, …) → standard types
            :type => [_marker_type(t) for t in m_id],
            :start => s2t.(max.(m_pos, 1), sampling_rate),
            :length => n2t.(m_len, sampling_rate),
            :value => m_desc,
            :channel => [_mrk_ch(c, clabels) for c in m_ch],
        )
        if !isempty(m_date)
            recording_date = "$(m_date[1:4])-$(m_date[5:6])-$(m_date[7:8])"
            recording_time = "$(m_date[9:10]):$(m_date[11:12]):$(m_date[13:14])"
        end
        mrk_type = lowercase.(strip.(m_id))
        mrk_pos = max.(m_pos, 1)

    elseif isfile(events_file)
        # BIDS events.tsv: onset and duration in seconds; sample is 0-based
        vmrk = CSV.read(events_file, DataFrame; stringtype = String, missingstring = "n/a")
        # other columns of events.tsv are kept as extra marker columns
        markers = _bids_events(vmrk, sampling_rate)
    else
        markers = DataFrame(
            :type => String[], :start => Float64[],
            :length => Float64[], :value => String[], :channel => Vector{String}[],
        )
    end

    # ------------------------------------------------------------------ #
    # signal data                                                         #
    # ------------------------------------------------------------------ #
    isabspath(eeg_file) || (eeg_file = joinpath(dir, eeg_file))
    isfile(eeg_file) ||
        throw(ArgumentError("Signal file $eeg_file cannot be loaded."))

    data_orientation in ("multiplexed", "vectorized") || throw(
        ArgumentError(
            "Data orientation \"$data_orientation\" is not supported. " *
            "Please send this file to adam.wysokinski@neuroanalyzer.org",
        ),
    )
    # per-channel resolution (gain) and unit conversion
    gain .*= u_scale

    if data_format == "binary"
        T = if binary_format == "int_16"
            Int16
        elseif binary_format == "ieee_float_32"
            Float32
        else
            throw(
                ArgumentError(
                    "Binary format \"$binary_format\" is not supported. " *
                    "Please send this file to adam.wysokinski@neuroanalyzer.org",
                ),
            )
        end

        # V-Amp files (.ahdr): an additional channel, not listed in the header
        ch_all = lowercase(splitext(file_name)[2]) == ".ahdr" ? ch_n + 1 : ch_n
        # (a trailing incomplete sample is ignored)
        n_val = filesize(eeg_file) ÷ sizeof(T)
        n_samples = n_val ÷ ch_all
        n_samples > 0 || throw(ArgumentError("Signal file $eeg_file is empty."))

        data = zeros(ch_n, n_samples, 1)
        if data_orientation == "multiplexed"
            # samples of all channels for time point 1, then 2, …
            raw = Matrix{T}(undef, ch_all, n_samples)
            read!(eeg_file, raw)
            _scale_samples!(data, raw, ltoh, gain)
        else
            # all samples of channel 1, then 2, …
            raw = Matrix{T}(undef, n_samples, ch_all)
            read!(eeg_file, raw)
            _transpose_samples!(@view(data[:, :, 1]), raw, ltoh, gain)
        end
    elseif data_format == "ascii"
        int_key(k) = something(tryparse(Int64, something(vhdr_get(k), "0")), 0)
        data = _bv_ascii(
            eeg_file,
            ch_n;
            vectorized = data_orientation == "vectorized",
            n = int_key("DataPoints"),
            decimal = something(vhdr_get("DecimalSymbol"), "."),
            skip_lines = int_key("SkipLines"),
            skip_columns = int_key("SkipColumns"),
        )
        data .*= gain
        n_samples = size(data, 2)
    else
        throw(
            ArgumentError(
                "Data format \"$data_format\" is not supported. " *
                "Please send this file to adam.wysokinski@neuroanalyzer.org",
            ),
        )
    end

    # ------------------------------------------------------------------ #
    # time axes                                                          #
    # ------------------------------------------------------------------ #
    # segments: epochs
    ep_t0 = 0.0
    ep_cond = String[]
    if segment_points > 0
        n_samples % segment_points == 0 || throw(
            ArgumentError(
                "$eeg_file: the number of samples ($n_samples) is not a multiple of the segment length ($segment_points).",
            ),
        )
        ep_n = n_samples ÷ segment_points
        data = reshape(data, ch_n, segment_points, ep_n)
        ep_t0, ep_cond, keep =
            _bv_segments(mrk_type, mrk_pos, markers, segment_points, ep_n, sampling_rate)
        markers = markers[keep, :]
    end
    data_type = averaged && size(data, 3) == 1 ? "erp" : "eeg"
    time_pts = _time_axis(n_samples, sampling_rate)
    epoch_time = _time_axis(size(data, 2), sampling_rate; t0 = ep_t0)

    # ------------------------------------------------------------------ #
    # assemble NEURO object                                              #
    # ------------------------------------------------------------------ #
    s = _create_subject(;
        id = "", first_name = "", middle_name = "",
        last_name = string(patient), handedness = "",
        head_circumference = -1, nasion_inion = -1, tragus_tragus = -1,
        weight = -1, height = -1,
    )
    r = _create_recording_eeg(;
        data_type = data_type,
        file_name = file_name,
        file_type = file_type,
        recording = string(recording),
        recording_date = recording_date,
        recording_time = _time_separator(recording_time),
        channel_type = ch_type,
        channel_order = _sort_channels(ch_type),
        reference = ref,
        clabels = clabels,
        transducers = transducers,
        units = units,
        prefiltering = prefiltering,
        line_frequency = line_frequency,
        sampling_rate = sampling_rate,
        gain = gain,
        impedance = impedance,
        bad_channels = zeros(Bool, ch_n),
    )
    data_type == "erp" && (r[:nave] = max(0, averaged_segments))
    hdr = _create_header(;
        subject = s,
        recording = r,
        notes = _header_notes(
            "Task" => e_name, "" => e_notes, "Amplifier model" => r_notes,
            "Averaged segments" =>
                averaged && averaged_segments > 0 ? string(averaged_segments) : "",
        ),
    )

    obj = NA.NEURO(hdr, String[], markers, locs, time_pts, epoch_time, data)
    if any(!isempty, ep_cond)
        obj.epochs[!, :condition] = ep_cond
        _info("Epoch conditions: $(Base.join(unique(ep_cond), ", "))")
    end
    # [Coordinates]: radius 1: the unit sphere (no unit), otherwise mm
    if DataFrames.nrow(locs) > 0
        _set_locs_coord!(obj, "", bv_radius > 1.5 ? "mm" : "")
    else
        _initialize_locs!(obj)
    end

    _imported(obj)

    return obj
end

"""
    _bv_ascii(file_name, ch_n; <keyword arguments>)

Signal of a BrainVision file stored as text (`DataFormat=ASCII`): numbers separated by spaces or tabs, one line per time point (multiplexed) or per channel (vectorized).

# Arguments

- `file_name::String`: signal file
- `ch_n::Int64`: number of channels
- `vectorized::Bool`: one line per channel
- `n::Int64`: number of time points (`DataPoints` of the header, 0: unknown); used only for vectorized files, to find the names of the channels that are not counted in `skip_columns`
- `decimal::AbstractString`: decimal symbol
- `skip_lines::Int64`: number of lines before the signal (e.g. names of the channels)
- `skip_columns::Int64`: number of columns before the signal

# Returns

- `Array{Float64, 3}`: channels × time points × 1
"""
function _bv_ascii(
    file_name::String,
    ch_n::Int64;
    vectorized::Bool,
    n::Int64,
    decimal::AbstractString,
    skip_lines::Int64,
    skip_columns::Int64,
)::Array{Float64, 3}
    txt = read(file_name, String)
    decimal in ("", ".") || (txt = replace(txt, decimal => "."))
    # (numbers of the lines are kept for the error messages)
    lines = [
        (i, l) for
        (i, l) in enumerate(eachsplit(txt, '\n')) if i > skip_lines && !all(isspace, l)
    ]
    isempty(lines) && throw(ArgumentError("Signal file $file_name is empty."))
    vectorized && length(lines) != ch_n &&
        throw(
            ArgumentError(
                "$file_name contains $(length(lines)) channels, the header lists $ch_n.",
            ),
        )

    # numbers in a line
    n_val = if !vectorized
        ch_n
    elseif n > 0
        n
    else
        length(split(lines[1][2])) - skip_columns
    end
    n_val > 0 || throw(ArgumentError("Signal file $file_name is empty."))

    x = Matrix{Float64}(undef, n_val, length(lines))
    for (k, (i, l)) in enumerate(lines)
        v = split(l)
        # the numbers are at the end of the line; the name of the channel (one line per channel)
        # may contain spaces or not be counted in SkipColumns
        n_skip = length(v) - n_val
        ok =
            n_skip == skip_columns ||
            (vectorized && n_skip > skip_columns && isnothing(tryparse(Float64, v[1])))
        ok || throw(
            ArgumentError(
                "$file_name, line $i: $(length(v) - skip_columns) values found, $n_val expected.",
            ),
        )
        for j = 1:n_val
            y = tryparse(Float64, v[n_skip + j])
            isnothing(y) && throw(
                ArgumentError("$file_name, line $i: \"$(v[n_skip + j])\" is not a number."),
            )
            x[j, k] = y
        end
    end
    vectorized && (x = permutedims(x))
    return reshape(x, size(x, 1), size(x, 2), 1)
end

"""
    _bv_segments(mrk_type, mrk_pos, markers, n, ep_n, fs)

Time 0 and conditions of the segments (`ep_n` segments of `n` samples) of a BrainVision file from its markers (`mrk_type`: BrainVision types in lower case, `mrk_pos`: samples, `markers`: the markers table).

# Returns

- `Float64`: time of the first sample of the segments, in s (0 if the `Time 0` markers are missing or are not at the same position in all segments)
- `Vector{String}`: condition of each segment
- `Vector{Bool}`: markers to keep (all except `Time 0` and `New Segment` at the start of a segment)
"""
function _bv_segments(
    mrk_type::Vector{String},
    mrk_pos::Vector{Int64},
    markers::DataFrame,
    n::Int64,
    ep_n::Int64,
    fs::Int64,
)::Tuple{Float64, Vector{String}, Vector{Bool}}
    cond = fill("", ep_n)
    # (events.tsv instead of a .vmrk file)
    length(mrk_type) == DataFrames.nrow(markers) ||
        return 0.0, cond, trues(DataFrames.nrow(markers))
    keep = [
        !(t == "time 0" || (t == "new segment" && (p - 1) % n == 0)) for
        (t, p) in zip(mrk_type, mrk_pos)
    ]
    zero_mrk = findall(==("time 0"), mrk_type)
    isempty(zero_mrk) && return 0.0, cond, keep
    offset = [mod(mrk_pos[k] - 1, n) for k in zero_mrk]
    if !allequal(offset)
        _warn(
            "Time 0 is not at the same position in all segments; the epochs start at 0 s.",
        )
        return 0.0, cond, keep
    end
    for k in zero_mrk
        e = (mrk_pos[k] - 1) ÷ n + 1
        e <= ep_n || continue
        # (markers without a description have the value "marker")
        v = markers[k, :value]
        if v == "marker"
            m = findfirst(
                j ->
                    mrk_pos[j] == mrk_pos[k] && markers[j, :type] in ("stim", "response"),
                eachindex(mrk_pos),
            )
            v = isnothing(m) ? "" : markers[m, :value]
        end
        cond[e] = v
    end
    return -offset[1] / fs, cond, keep
end

"""
    _bv_filter_table(vhdr, ch_n)

Filters of the channels from the channel table of the `[Comment]` section of a BrainVision header (written by BrainVision Recorder and `export_bv()`), e.g.

```
#     Name      Phys. Chn.    Resolution / Unit   Low Cutoff [s]   High Cutoff [Hz]   Notch [Hz]
1     Fp1       1                0.1 µV             10               1000               50
```

The columns are found by their positions in the header line (other columns may follow). Low cutoff (high-pass): a time constant in s (`[s]`) or a frequency (`[Hz]`), `DC`: none; high cutoff (low-pass): `Off`: none; notch: frequencies separated by `/`, `Off`: none.

# Returns

- `Union{Nothing, Vector{String}}`: filter description of each channel (as `_prefilter_freqs()` reads it), `nothing` if there is no table
"""
function _bv_filter_table(vhdr::Vector{String}, ch_n::Int64)::Union{Nothing, Vector{String}}
    h = findfirst(
        l ->
            startswith(strip(l), "#") && occursin("Low Cutoff", l) &&
            occursin("High Cutoff", l), vhdr)
    isnothing(h) && return nothing
    # positions in characters (the table may contain non-ASCII characters, e.g. µ)
    hc = collect(vhdr[h])
    hl = String(hc)
    cpos(b) = length(hl, 1, b)
    pos(c) = (r = findfirst(c, hl); isnothing(r) ? 0 : cpos(first(r)))
    starts = [pos("Low Cutoff"), pos("High Cutoff"), pos("Notch")]
    (starts[1] == 0 || starts[2] == 0) && return nothing
    # column starts: a non-space character after at least 2 spaces
    col_starts =
        [i for i = 3:length(hc) if hc[i] != ' ' && hc[i - 1] == ' ' && hc[i - 2] == ' ']
    function col_end(s)
        k = findfirst(>(s), col_starts)
        return isnothing(k) ? typemax(Int64) : col_starts[k] - 1
    end
    low_s = occursin(r"Low Cutoff\s*\[s\]"i, hl)
    num(x) = tryparse(Float64, replace(strip(x), "," => "."))
    out = fill("", ch_n)
    found = false
    for l in vhdr[(h + 1):end]
        m = match(r"^\s*(\d+)\s", l)
        if isnothing(m)
            isempty(strip(l)) ? continue : break
        end
        i = parse(Int64, m[1])
        1 <= i <= ch_n || continue
        lc = collect(l)
        field(c) = (
            s = starts[c];
            s == 0 || s > length(lc) ? "" :
            String(lc[s:min(length(lc), col_end(s))])
        )
        lo, hi, nt = field(1), field(2), field(3)
        parts = String[]
        v = num(lo)
        !isnothing(v) && v > 0 && push!(parts, "HP: $v " * (low_s ? "s" : "Hz"))
        v = num(hi)
        !isnothing(v) && v > 0 && push!(parts, "LP: $v Hz")
        for n in split(nt, '/')
            v = num(n)
            !isnothing(v) && v > 0 && push!(parts, "N: $v Hz")
        end
        out[i] = join(parts, " ")
        found = true
    end
    return found ? out : nothing
end

# BrainVision text: a comma in a label or description is written as "\\1" (backslash and 1);
# some files contain the control character U+0001 instead
_bv_unescape(s::AbstractString)::String = replace(string(s), "\\1" => ",", "\x01" => ",")

"""
    _bv_impedance(vhdr, clabels)

Impedances (kΩ) of the electrodes of the channels `clabels` from the impedance table that BrainVision Recorder writes in the `[Comment]` section of the header, e.g.

```
Impedance [kOhm] at 11:55:00 :
Fp1:          5
ECG+:        23
ECG-:        36
Ref:          9
```

Bipolar channels (`ECG+` and `ECG-`): the higher impedance of both electrodes. Entries that are not numbers (`???`, `Out of Range!`) are unknown. If the header contains several tables, the last one is used.

# Returns

- `Vector{Float64}`: impedance of each channel, `NaN`: unknown
"""
function _bv_impedance(vhdr::Vector{String}, clabels::Vector{String})::Vector{Float64}
    out = fill(NaN, length(clabels))
    h = findlast(l -> occursin(r"^\s*impedance\s*\[\s*[kM]?ohm\s*\]"i, l), vhdr)
    isnothing(h) && return out
    u = match(r"\[\s*([kM]?)ohm"i, vhdr[h])[1]
    scale = isempty(u) ? 1e-3 : u == "M" ? 1e3 : 1.0
    # labels without spaces, as in the parsed header
    tab = Dict{String, Float64}()
    for l in vhdr[(h + 1):end]
        m = match(r"^(.+?):\s+(\S.*?)\s*$", l)
        isnothing(m) && break
        v = tryparse(Float64, replace(m[2], "," => "."))
        tab[replace(m[1], " " => "")] = isnothing(v) || v < 0 ? NaN : v * scale
    end
    for (i, l) in enumerate(replace.(clabels, " " => ""))
        out[i] =
            haskey(tab, l) ? tab[l] : max(get(tab, l * "+", NaN), get(tab, l * "-", NaN))
    end
    return out
end
