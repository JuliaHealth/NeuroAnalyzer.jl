export import_ncs

"""
    import_ncs(file_name; <keyword arguments>)

Load a Neuralynx Continuously Sampled Channels (CSC/NCS) file and return a
`NeuroAnalyzer.NEURO` object.

NCS files have a fixed 16 KiB text header followed by data blocks of 1044 bytes each. Each block contains a timestamp, channel number, sampling frequency, valid sample count, and 512 Int16 samples. Blocks with fewer than 512 valid samples are handled correctly.

The channel label is the name of the acquisition entity (`AcqEntName` of the header; older files: `NLX_Base_Class_Name`), or `Ch<n>` (`n`: number of the AD channel) if there is none. If the input was inverted by the acquisition system (`InputInverted` of the header), the signal is inverted back, so that its polarity is that of the electrodes.

Gaps of the recording (blocks that do not follow one another in time) are not filled: the blocks are joined and each gap is marked with a marker of type `boundary` (value: the duration of the gap).

Events are read from the Neuralynx event file (`.nev`) in the folder of the signal file, if there is one (`Events.nev`, or the only `.nev` file): TTL inputs are markers of type `stim` (value: the TTL value in decimal; changes to 0 are skipped), other events (e.g. comments of the operator) of type `annotation` (value: the text of the event). Events outside the recording are skipped, events within a gap are placed at the gap.

# Arguments

- `file_name::String`: path to the `.ncs` file
- `line_frequency::Real=50`: power line frequency in Hz (50 or 60; not stored in the file), saved in the header (`obj.header.recording[:line_frequency]`)

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`import_recording()`
"""
function import_ncs(file_name::String; line_frequency::Real = 50)::NA.NEURO
    # validate
    line_frequency > 0 || throw(ArgumentError("line_frequency must be > 0."))
    isfile(file_name) ||
        throw(ArgumentError("File $file_name cannot be loaded."))
    detect_format(file_name) === :ncs ||
        throw(ArgumentError("$file_name is not an NCS file."))

    file_type = "CSC"

    # fixed layout constants (Neuralynx NCS specification)
    HEADER_SIZE = 16 * 1024 # 16 KiB ASCII header
    SAMPLES_PER_BLOCK = 512
    BLOCK_SIZE = 8 + 4 + 4 + 4 + SAMPLES_PER_BLOCK * 2 # = 1044 bytes

    # ------------------------------------------------------------------ #
    # parse ASCII header                                                 #
    # ------------------------------------------------------------------ #
    ADBitVolts = 1.0
    sampling_rate = nothing
    ADChannel = nothing
    ADGain = 1.0
    AmpGain = 1.0
    AmpLowCut = 0.0
    AmpHiCut = 0.0
    ch_name = ""
    inverted = false

    rec_date, rec_time = "", ""

    raw = open(file_name, "r") do fid

        # parse 16 KiB text header
        header = split(
            strip(replace(String(Char.(read(fid, HEADER_SIZE))), '\0' => "")),
            r"\r?\n",
        )
        rec_date, rec_time = _ncs_date_time(join(header, '\n'))
        # "-Key Value": strip only the leading dash (values may be negative)
        header = [lstrip(strip(l), '-') for l in header]
        Base.filter!(l -> !isempty(l) && l[1] != '#', header)

        # name of the channel (may contain spaces), polarity
        fields = Dict(
            String(m[1]) => String(strip(m[2], [' ', '\t', '"'])) for
            m in match.(r"^(\S+)\s+(.*)$", header) if !isnothing(m)
        )
        ch_name = get(fields, "AcqEntName", get(fields, "NLX_Base_Class_Name", ""))
        inverted = lowercase(get(fields, "InputInverted", "")) == "true"

        for h in split.(header)
            if length(h) == 2
                h[1] == "ADBitVolts" && (ADBitVolts = parse(Float64, h[2]))
                h[1] == "SamplingFrequency" &&
                    (sampling_rate = round(Int64, parse(Float64, h[2])))
                h[1] == "ADChannel" && (ADChannel = parse(Int64, h[2]))
                h[1] == "ADGain" && (ADGain = parse(Float64, h[2]))
                h[1] == "AmpGain" && (AmpGain = parse(Float64, h[2]))
                h[1] == "AmpLowCut" && (AmpLowCut = parse(Float64, h[2]))
                h[1] == "AmpHiCut" && (AmpHiCut = parse(Float64, h[2]))
            end
        end

        isnothing(sampling_rate) &&
            throw(ArgumentError("NCS header in $file_name is missing SamplingFrequency."))

        # ------------------------------------------------------------ #
        # read data blocks                                             #
        # ------------------------------------------------------------ #
        data_size = filesize(file_name) - HEADER_SIZE
        n_blocks = div(data_size, BLOCK_SIZE)

        return read(fid, n_blocks * BLOCK_SIZE)
    end
    # file closed here in all cases

    # block: time stamp (UInt64), channel number, sampling frequency, number of valid samples
    # (UInt32), samples (Int16)
    n_blocks = length(raw) ÷ BLOCK_SIZE
    b = reshape(raw, BLOCK_SIZE, n_blocks)
    qwTimeStamp = Int64.(ltoh.(vec(reinterpret(UInt64, b[1:8, :]))))
    dwChannelNumber = Int64.(ltoh.(vec(reinterpret(UInt32, b[9:12, :]))))
    dwNumValidSamples = Int64.(ltoh.(vec(reinterpret(UInt32, b[17:20, :]))))

    # ------------------------------------------------------------------ #
    # samples, scaled to μV                                              #
    # ------------------------------------------------------------------ #
    gain = ADBitVolts * 1.0e6 * (inverted ? -1 : 1)   # ADC LSB → μV
    # a block never holds more than 512 samples
    data = _ncs_samples(
        raw,
        BLOCK_SIZE,
        20,
        clamp.(dwNumValidSamples, 0, SAMPLES_PER_BLOCK),
        gain,
    )

    ch_n = length(unique(dwChannelNumber))
    ch_n > 1 && _warn(
        "Multi-channel NCS files are not implemented yet; " *
        "please send this file to adam.wysokinski@neuroanalyzer.org",
    )

    # no name: ADChannel number, or "Ch0" if it is also missing
    clabels = [!isempty(ch_name) ? ch_name : isnothing(ADChannel) ? "Ch0" : "Ch$ADChannel"]
    ch_type = repeat(["ieeg"], ch_n)
    units = [_ch_units(ch_type[idx]) for idx = 1:ch_n]  # "μV" for ieeg

    filter_str =
        (AmpLowCut != 0 && AmpHiCut != 0) ?
        "HP: $AmpLowCut Hz, LP: $AmpHiCut Hz" : ""

    # gaps between the blocks (time stamps in μs), events
    starts = isempty(qwTimeStamp) ? Float64[] : (qwTimeStamp .- qwTimeStamp[1]) ./ 1e6
    markers = _ncs_boundaries(starts, dwNumValidSamples, sampling_rate)
    nev_file = _ncs_event_file(dirname(abspath(file_name)))
    if !isempty(nev_file) && !isempty(qwTimeStamp)
        append!(
            markers,
            _nev_markers(
                nev_file, qwTimeStamp[1], starts, dwNumValidSamples, sampling_rate,
            ),
        )
        sort!(markers, :start)
    end

    # -------------------------------------------------------------------- #
    # time axes (6-digit precision - NCS timestamps are microsecond-based) #
    # -------------------------------------------------------------------- #
    n_samples = size(data, 2) * size(data, 3)
    time_pts = _time_axis(n_samples, sampling_rate)
    epoch_time =
        _time_axis(size(data, 2), sampling_rate)

    # ------------------------------------------------------------------ #
    # assemble NEURO object                                              #
    # ------------------------------------------------------------------ #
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
    r = _create_recording_eeg(;
        data_type = "ieeg",
        file_name = file_name,
        file_type = file_type,
        recording = "",
        recording_date = rec_date,
        recording_time = rec_time,
        channel_type = ch_type,
        channel_order = _sort_channels(ch_type),
        reference = "",
        clabels = clabels,
        transducers = repeat([""], ch_n),
        units = units,
        prefiltering = isempty(filter_str) ? repeat([""], ch_n) :
                       repeat([filter_str], ch_n),
        line_frequency = line_frequency,
        sampling_rate = sampling_rate,
        gain = ones(ch_n),
        bad_channels = zeros(Bool, ch_n),
    )
    hdr = _create_header(;
        subject = s, recording = r, notes = _header_notes("Filter" => filter_str),
    )

    locs = _initialize_locs()
    obj = NA.NEURO(hdr, String[], markers, locs, time_pts, epoch_time, data)
    _initialize_locs!(obj)

    _imported(obj)

    return obj
end

# valid samples of all blocks (`n_valid`: their numbers in each block), multiplied by `gain`; the
# samples start at the byte `at` of a block
function _ncs_samples(
    raw::Vector{UInt8},
    block_size::Int64,
    at::Int64,
    n_valid::Vector{Int64},
    gain::Float64,
)::Array{Float64, 3}
    data = Array{Float64, 3}(undef, 1, sum(n_valid), 1)
    j = 0
    for (k, n) in enumerate(n_valid)
        o = (k - 1) * block_size + at + 1
        for i = 0:(n - 1)
            data[j += 1] = _raw_sample(raw, o + 2 * i, Int16) * gain
        end
    end
    return data
end

# date and time when a Neuralynx file was opened, from its text header: "-TimeCreated 2023/11/02
# 13:39:27", older files: "## Time Opened: (m/d/y): 11/2/2023  At Time: 13:39:27.150"; "": not given
function _ncs_date_time(header::AbstractString)::Tuple{String, String}
    m = match(r"-TimeCreated\s+(\d{4})/(\d{1,2})/(\d{1,2})\s+(\d{1,2}:\d\d:\d\d)", header)
    isnothing(m) ||
        return join((m[1], lpad(m[2], 2, '0'), lpad(m[3], 2, '0')), "-"),
        lpad(m[4], 8, '0')
    m = match(
        r"Time Opened\D*(\d{1,2})/(\d{1,2})/(\d{4})\D*(\d{1,2}):(\d{1,2}):(\d{1,2})", header,
    )
    isnothing(m) && return "", ""
    return join((m[3], lpad(m[1], 2, '0'), lpad(m[2], 2, '0')), "-"),
    join(lpad.((m[4], m[5], m[6]), 2, '0'), ":")
end

# markers of the gaps between the blocks (`starts`: their times in s, `n_valid`: their numbers of
# samples); time stamps are rounded to 1 μs and the clocks may drift: gaps of > 1.5 samples
function _ncs_boundaries(
    starts::Vector{Float64},
    n_valid::Vector{Int64},
    fs::Int64,
)::DataFrame
    gaps = diff(starts) .- n_valid[1:(end - 1)] ./ fs
    idx = findall(>(1.5 / fs), gaps)
    isempty(idx) || _info("$(length(idx)) gap(s) found, marked with boundary markers")
    return _boundary_markers(
        cumsum(n_valid)[idx] ./ fs,
        ["gap: $(round(gaps[k]; digits = 6)) s" for k in idx],
    )
end

# event file of a Neuralynx folder: Events.nev, or the only .nev file ("": none)
function _ncs_event_file(dir::String)::String
    f = Base.filter(f -> lowercase(splitext(f)[2]) == ".nev", readdir(dir))
    k = findfirst(x -> lowercase(x) == "events.nev", f)
    isnothing(k) && length(f) > 1 &&
        _warn(
            "Several event files ($(join(f, ", "))), none is Events.nev: events not read.",
        )
    return !isnothing(k) ? joinpath(dir, f[k]) : length(f) == 1 ? joinpath(dir, f[1]) : ""
end

"""
    _nev_markers(file_name, t0, starts, n_valid, fs)

Markers of a Neuralynx event file (`.nev`: a 16 KiB text header and records of 184 bytes), at the samples of the signal: `t0`: time stamp of its first block (μs), `starts`: times of the blocks (s, from `t0`), `n_valid`: their numbers of samples.
"""
function _nev_markers(
    file_name::String,
    t0::Int64,
    starts::Vector{Float64},
    n_valid::Vector{Int64},
    fs::Int64,
)::DataFrame
    markers = _boundary_markers(Float64[], String[])
    buf = read(file_name)
    startswith(String(buf[1:min(end, 8)]), "########") || begin
        _warn("$file_name is not a Neuralynx event file; events not read.")
        return markers
    end
    rec = 184
    # samples before each block
    before = cumsum(n_valid) .- n_valid
    ev = NamedTuple[]
    for p = 16384:rec:(length(buf) - rec)
        val(T, o) = ltoh(only(reinterpret(T, buf[(p + o + 1):(p + o + sizeof(T))])))
        # record: 3 × Int16, UInt64 time stamp, Int16 event ID, UInt16 TTL value, Int16 CRC,
        # 2 × Int16, 8 × Int32, 128 characters
        t = (Int64(val(UInt64, 6)) - t0) / 1e6
        k = searchsortedlast(starts, t)
        # (before the first block, after the last one)
        (k == 0 || (k == length(starts) && t > starts[k] + n_valid[k] / fs)) && continue
        start = (before[k] + min((t - starts[k]) * fs, n_valid[k])) / fs
        txt = buf[(p + 57):(p + rec)]
        txt = strip(
            _tal_string(txt[1:(something(findfirst(iszero, txt), length(txt) + 1) - 1)]),
        )
        push!(ev, (; start, ttl = Int64(val(UInt16, 16)), txt = String(txt)))
    end
    # TTL inputs: "TTL Input on <system> board <n> port <n> value (0x0001)."; the port is added
    # to the value if several ports were used
    port(x) = (m = match(r"port (\d+)"i, x.txt); isnothing(m) ? "" : String(m[1]))
    is_ttl(x) = occursin(r"^TTL "i, x.txt) || (x.ttl != 0 && isempty(x.txt))
    ports = unique(port.(Base.filter(is_ttl, ev)))
    for (i, x) in enumerate(ev)
        if is_ttl(x)
            x.ttl == 0 && continue
            # duration: until the next change of the value of the port (0: not known)
            j = findnext(y -> is_ttl(y) && port(y) == port(x), ev, i + 1)
            len =
                isnothing(j) || ev[j].ttl == x.ttl ? 0.0 : max(ev[j].start - x.start, 0.0)
            v = length(ports) > 1 ? "port $(port(x)): $(x.ttl)" : string(x.ttl)
            push!(markers, ("stim", x.start, len, v, String[]))
        elseif !isempty(x.txt)
            push!(markers, ("annotation", x.start, 0.0, x.txt, String[]))
        end
    end
    _info(
        "Events: $(DataFrames.nrow(markers)) of $(length(ev)) read from $(basename(file_name))",
    )
    return markers
end
