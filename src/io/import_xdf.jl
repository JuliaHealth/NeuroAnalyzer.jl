export import_xdf

"""
    import_xdf(file_name; <keyword arguments>)

Load Extensible Data Format (XDF) and return `NeuroAnalyzer.NEURO` object.

The EEG stream is imported as the signal; its channel labels, types, units and measured positions (in mm) are read from the description of the stream (`desc/channels`), channels without a label are called `<stream name>-<number>`. Event streams (type `Markers` or similar, or streams of strings) are imported as markers; other streams (e.g. motion capture, audio, gaze) are not imported.

# Arguments

- `file_name::String`: name of the file to load
- `detect_type::Bool=true`: infer the types of the channels without a type in the file from their labels
- `clean_labels::Bool=true`: normalize channel labels (see `import_recording()`)
- `line_frequency::Real=50`: power line frequency in Hz (50 or 60; not stored in the file), saved in the header (`obj.header.recording[:line_frequency]`)

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`import_recording()`
"""
function import_xdf(
    file_name::String;
    detect_type::Bool = true,
    clean_labels::Bool = true,
    line_frequency::Real = 50,
)::NA.NEURO
    # validate
    line_frequency > 0 || throw(ArgumentError("line_frequency must be > 0."))
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    detect_format(file_name) === :xdf ||
        throw(ArgumentError("$file_name is not XDF file."))

    streams = try
        read_xdf(file_name)
    catch err
        throw(ArgumentError("File $file_name cannot be loaded: $err"))
    end

    s_names = collect(keys(streams))

    n_ch = 0
    for s_idx in s_names
        n_ch += streams[s_idx]["nchannels"]
    end
    n_ch > 0 || throw(ArgumentError("No channels data found in the $file_name."))

    stream_nchannels = zeros(length(s_names))
    stream_name = repeat([""], length(s_names))
    stream_srate = zeros(length(s_names))
    stream_type = repeat([""], length(s_names))
    for s_idx in eachindex(s_names)
        stream_nchannels[s_idx] = streams[s_names[s_idx]]["nchannels"]
        stream_name[s_idx] = streams[s_names[s_idx]]["name"]
        stream_srate[s_idx] = Float64(streams[s_names[s_idx]]["srate"])
        stream_type[s_idx] = streams[s_names[s_idx]]["type"]
    end

    time = Vector{Vector{Float64}}(undef, length(s_names))
    clock = Vector{Vector{Float64}}(undef, length(s_names))
    offset = Vector{Vector{Float64}}(undef, length(s_names))
    # (samples × channels; numbers or strings)
    data = Vector{AbstractMatrix}(undef, length(s_names))
    for s_idx in eachindex(s_names)
        time[s_idx] = streams[s_names[s_idx]]["time"]
        clock[s_idx] = streams[s_names[s_idx]]["clock"]
        offset[s_idx] = streams[s_names[s_idx]]["offset"]
        data[s_idx] = streams[s_names[s_idx]]["data"]
    end

    # find EEG stream
    eeg_idx = findall(n -> lowercase(strip(n)) == "eeg", stream_type)
    # event streams: markers; other streams (e.g. motion capture, audio) are not imported
    is_event =
        [
            occursin(r"marker|event|stim|trigger"i, stream_type[k]) ||
                streams[s_names[k]]["dtype"] <: AbstractString for k in eachindex(s_names)
        ]
    other_idx = setdiff(findall(is_event), eeg_idx)
    skipped_idx = setdiff(eachindex(s_names), eeg_idx, other_idx)
    isempty(skipped_idx) || _info(
        "Streams not imported: $(join(["$(stream_name[k]) ($(stream_type[k]))" for k in skipped_idx], ", "))",
    )
    length(eeg_idx) > 0 || throw(ArgumentError("EEG streams not found in the $file_name."))
    length(eeg_idx) == 1 || throw(
        ArgumentError(
            "Importing files with > 1 EEG streams is not implemented yet; if you have such a file, please send it to adam.wysokinski@neuroanalyzer.org",
        ),
    )

    eeg_idx = eeg_idx[1]
    srate = Float64(streams[s_names[eeg_idx]]["srate"])
    srate > 0 || throw(
        ArgumentError(
            "The EEG stream in $file_name has an irregular sampling rate; not supported.",
        ),
    )
    # all marker times are relative to the first EEG sample
    time_pts0 = time[eeg_idx][1]
    eeg_data = reshape(Float64.(data[eeg_idx]'), size(data[eeg_idx], 2), :, 1)
    # NeuroAnalyzer stores integer sampling rates (non-integer rates are resampled)
    ch_n = size(eeg_data, 1)
    clabels, ch_type, units, xyz, ref =
        _xdf_channels(streams[s_names[eeg_idx]]["header"], stream_name[eeg_idx], ch_n)
    guess =
        detect_type ? _set_channel_types(_clean_labels(clabels), "eeg") : fill("eeg", ch_n)
    ch_type = [isempty(ch_type[k]) ? guess[k] : ch_type[k] for k = 1:ch_n]
    clean_labels && (clabels = _clean_labels(clabels))
    units, u_scale = _resolve_units(units, ch_type)
    eeg_data .*= u_scale
    eeg_data, sampling_rate =
        _integer_rate(eeg_data, srate; nearest = findall(==("mrk"), ch_type))
    # regular time axis (LSL time stamps jitter)
    time_pts = _time_axis(size(eeg_data, 2), sampling_rate)
    epoch_time = time_pts

    markers = DataFrame(
        :type => String[],
        :start => Float64[],
        :length => Float64[],
        :value => String[],
        :channel => Vector{String}[],
    )
    for idx in other_idx
        # skip empty streams (do not stop at the first one)
        length(streams[s_names[idx]]["data"]) == 0 && continue
        for data_idx = 1:streams[s_names[idx]]["nchannels"]
            append!(
                markers,
                Dict(
                    :type => repeat(["stim"], length(time[idx])),
                    :start => time[idx] .- time_pts0,
                    :length => zeros(length(time[idx])),
                    :value => string.(data[idx][:, data_idx]),
                    :channel => [String[] for _ = 1:length(time[idx])],
                ),
            )
        end
    end
    # keep markers that fall within the EEG recording
    t_end = time_pts[end]
    markers = markers[(markers[!, :start] .>= 0) .& (markers[!, :start] .<= t_end), :]
    sort!(markers, :start)

    file_type = "XDF"

    data_type = "eeg"

    s = _create_subject(;
        id = "",
        first_name = "",
        middle_name = "",
        last_name = "",
        head_circumference = -1,
        nasion_inion = -1,
        tragus_tragus = -1,
        handedness = "",
        weight = -1,
        height = -1,
    )
    rec_date, rec_time = _xdf_date_time(file_name)
    r = _create_recording_eeg(;
        data_type = data_type,
        file_name = file_name,
        file_type = file_type,
        recording = "",
        recording_date = rec_date,
        recording_time = rec_time,
        channel_type = ch_type,
        channel_order = _sort_channels(ch_type),
        reference = ref,
        clabels = clabels,
        transducers = repeat([""], ch_n),
        units = units,
        prefiltering = repeat([""], ch_n),
        line_frequency = line_frequency,
        sampling_rate = sampling_rate,
        gain = u_scale,
        bad_channels = zeros(Bool, ch_n),
    )

    hdr = _create_header(; subject = s, recording = r)

    history = String[]

    locs = _xyz_locs(clabels, xyz)

    obj = NA.NEURO(hdr, history, markers, locs, time_pts, epoch_time, eeg_data)
    if DataFrames.nrow(locs) > 0
        _set_locs_coord!(obj, "", "mm")
    else
        _initialize_locs!(obj)
    end
    _imported(obj)

    return obj
end

# channel types of XDF streams → NeuroAnalyzer types (other names: "": unknown)
const _XDF_CH_TYPE = Dict(
    "eeg" => "eeg", "eog" => "eog", "emg" => "emg", "ecg" => "ecg", "ekg" => "ecg",
    "ieeg" => "ieeg", "seeg" => "seeg", "ecog" => "ecog", "ref" => "ref",
    "aux" => "other", "misc" => "other", "resp" => "other", "gsr" => "eda",
    "eda" => "eda",
    "acc" => "accel", "accelerometer" => "accel", "trigger" => "mrk", "trig" => "mrk",
    "stim" => "mrk", "marker" => "mrk", "markers" => "mrk", "triggers" => "mrk",
)

# units of XDF streams (names; symbols are recognized by _normalize_unit())
const _XDF_UNIT = Dict(
    "microvolts" => "μV", "microvolt" => "μV", "millivolts" => "mV",
    "millivolt" => "mV",
    "volts" => "V", "volt" => "V", "nanovolts" => "nV", "nanovolt" => "nV",
)

# date and time of an XDF file (local time of the recording computer), from the XML of its first
# chunk (file header), e.g. <datetime>2022-01-19T15:29:16+0000</datetime>; "": not given
function _xdf_date_time(file_name::String)::Tuple{String, String}
    s = String(Char.(open(io -> read(io, 4096), file_name)))
    m = match(r"<datetime>\s*(\d{4}-\d\d-\d\d)T(\d\d:\d\d:\d\d)", s)
    return isnothing(m) ? ("", "") : (String(m[1]), String(m[2]))
end

"""
    _xdf_channels(header, name, ch_n)

Labels, types (`""`: not given), units (EEG: μV if not given), positions (`ch_n` × 3, in mm, +x: right, +y: front, +z: top; `NaN`: not given) and reference of the `ch_n` channels of an XDF stream called `name`, from the XML header of the stream (`desc/channels/channel`, `desc/reference`; XDF EEG meta-data specification).
"""
function _xdf_channels(
    header::AbstractString,
    name::String,
    ch_n::Int64,
)::Tuple{Vector{String}, Vector{String}, Vector{String}, Matrix{Float64}, String}
    clabels = ["$name-$idx" for idx = 1:ch_n]
    ch_type = fill("", ch_n)
    units = fill("", ch_n)
    xyz = fill(NaN, ch_n, 3)
    ref = ""
    desc = try
        _xml_child(
            EzXML.root(EzXML.parsexml(strip(header, ['\0', ' ', '\n', '\r', '\t']))),
            "desc",
        )
    catch err
        err isa EzXML.XMLError || rethrow()
        _warn(
            "The description of the stream $name is not valid XML; channel labels not read.",
        )
        nothing
    end
    isnothing(desc) && return clabels, ch_type, units, xyz, ref

    chs = _xml_child(desc, "channels")
    ch = isnothing(chs) ? EzXML.Node[] : _xml_children(chs, "channel")
    if length(ch) == ch_n
        labels = _xml_text.(ch, "label")
        for (k, c) in enumerate(ch)
            # (a label used by several channels does not identify them)
            isempty(labels[k]) || count(==(labels[k]), labels) > 1 ||
                (clabels[k] = labels[k])
            ch_type[k] = get(_XDF_CH_TYPE, lowercase(_xml_text(c, "type")), "")
            u = _xml_text(c, "unit")
            units[k] = get(_XDF_UNIT, lowercase(u), u)
            loc = _xml_child(c, "location")
            isnothing(loc) && continue
            v = [tryparse(Float64, _xml_text(loc, a)) for a in ("X", "Y", "Z")]
            any(isnothing, v) || (xyz[k, :] = v)
        end
    elseif !isempty(ch)
        _warn(
            "The stream $name describes $(length(ch)) channels, but has $ch_n; channel labels not read.",
        )
    end

    r = _xml_child(desc, "reference")
    if !isnothing(r)
        if lowercase(_xml_text(r, "common_average")) == "yes"
            ref = "average"
        else
            l = [String(strip(EzXML.nodecontent(n))) for n in _xml_children(r, "label")]
            Base.filter!(!isempty, l)
            isempty(l) || (ref = "common ($(join(l, ", ")))")
        end
    end
    return clabels, ch_type, units, xyz, ref
end
