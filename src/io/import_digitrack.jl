export import_digitrack

"""
    import_digitrack(file_name; <keyword arguments>)

Load a Digitrack ASCII EEG file and return a `NeuroAnalyzer.NEURO` object.

The Digitrack ASCII format has a 3-line text header followed by one line per channel (label and prefiltering, tab-separated), a blank separator line, and then tab-separated signal samples (one column per channel per row).

# Arguments

- `file_name::String`: path to the Digitrack ASCII file
- `detect_type::Bool=true`: infer channel type from channel label
- `clean_labels::Bool=true`: normalize channel labels (see `import_recording()`)
- `line_frequency::Real=50`: power line frequency in Hz (50 or 60; not stored in the file), saved in the header (`obj.header.recording[:line_frequency]`)

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`import_dtee()`, `import_recording()`
"""
function import_digitrack(
    file_name::String;
    detect_type::Bool = true,
    clean_labels::Bool = true,
    line_frequency::Real = 50,
)::NA.NEURO
    # validate
    line_frequency > 0 || throw(ArgumentError("line_frequency must be > 0."))
    isfile(file_name) ||
        throw(ArgumentError("File $file_name cannot be loaded."))

    # ------------------------------------------------------------------ #
    # parse the text header                                              #
    # ------------------------------------------------------------------ #
    # all header reads share a single open/close via the `do` block
    recording_date, recording_time, sampling_rate, clabels, prefiltering, data =
        open(file_name, "r") do fid

            # line 1: start time
            buffer = readline(fid)
            occursin("Start time ", buffer) ||
                throw(ArgumentError("$file_name is not a Digitrack file."))

            buffer = replace(buffer, "Start time " => "")
            parts = split(buffer, " ")
            recording_date = parts[1]
            recording_time = parts[2]

            # line 2: sampling rate (decimal separator may be a comma)
            buffer = readline(fid)
            buffer = replace(replace(buffer, "Sampling rate " => ""), "," => ".")
            sampling_rate = round(Int64, parse(Float64, replace(buffer, " Hz" => "")))

            # line 3: skip (section separator in Digitrack format)
            readline(fid)

            # channel header block: one "label\tprefiltering\n" line per channel, terminated by a blank line
            channels = String[]
            buffer = readline(fid)
            while buffer != ""
                push!(channels, buffer)
                buffer = readline(fid)
            end

            ch_n = length(channels)
            clabels = Vector{String}(undef, ch_n)
            prefiltering = Vector{String}(undef, ch_n)

            for idx = 1:ch_n
                fields = split(channels[idx], "\t")
                clabels[idx] = fields[1]
                prefiltering[idx] = length(fields) >= 2 ? fields[2] : ""
            end

            # signal data block: one row per time point, tab-separated values
            data = _digitrack_samples(read(fid), ch_n, file_name)

            return recording_date,
            recording_time,
            sampling_rate,
            clabels,
            prefiltering,
            data
        end
    # file closed here in all cases, including exceptions

    # ------------------------------------------------------------------ #
    # channel metadata                                                    #
    # ------------------------------------------------------------------ #
    ch_n = length(clabels)
    # (the reference may be a part of the labels, which is removed from the clean labels)
    raw_labels = clabels
    clabels = clean_labels ? _clean_labels(clabels) : String.(strip.(clabels))
    ch_type = detect_type ? _set_channel_types(clabels, "eeg") : repeat(["eeg"], ch_n)
    # Digitrack exports all channels in μV: e.g. an ECG channel stays in μV (its default unit would be mV)
    units, _ = _resolve_units(fill("μV", ch_n), ch_type)

    markers = DataFrame(
        :type => String[],
        :start => Float64[],
        :length => Float64[],
        :value => String[],
        :channel => Vector{String}[],
    )

    # ------------------------------------------------------------------ #
    # time axes                                                            #
    # ------------------------------------------------------------------ #
    n_samples = size(data, 2) * size(data, 3)
    time_pts = _time_axis(n_samples, sampling_rate)
    epoch_time =
        _time_axis(size(data, 2), sampling_rate)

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
        file_type = "Digitrack",
        recording = "",
        recording_date = string(recording_date),
        recording_time = _time_separator(recording_time),
        channel_type = ch_type,
        channel_order = _sort_channels(ch_type),
        reference = _detect_montage(raw_labels, ch_type, "eeg"),
        clabels = clabels,
        transducers = repeat([""], ch_n),
        units = units,
        prefiltering = string.(prefiltering),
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

# signals of a DigiTrack file (channels × samples × 1): one line per time point, tab-separated
# values (decimal separator may be a comma) with a trailing tab; blank lines are ignored
function _digitrack_samples(
    raw::Vector{UInt8},
    ch_n::Int64,
    file_name::String,
)::Array{Float64, 3}
    txt = String(replace!(raw, UInt8(',') => UInt8('.')))
    lines = _line_ranges(txt)
    data = zeros(ch_n, length(lines), 1)
    ok = zeros(Bool, length(lines))
    Threads.@threads for idx in eachindex(lines)
        r = lines[idx]
        codeunit(txt, last(r)) == UInt8('\t') && (r = first(r):(last(r) - 1))
        ok[idx] = _parse_numbers!(view(data, :, idx, 1), txt, r, UInt8('\t'))
    end
    # lines with errors
    for idx in findall(!, ok)
        signals = split(String(codeunits(txt)[lines[idx]]), "\t")
        isempty(signals[end]) && pop!(signals)
        length(signals) == ch_n || throw(
            ArgumentError(
                "$file_name: data line $idx has $(length(signals)) values, expected $ch_n.",
            ),
        )
        data[:, idx, 1] = parse.(Float64, signals)
    end
    return data
end
