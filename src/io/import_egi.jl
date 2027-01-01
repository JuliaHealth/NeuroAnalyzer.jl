export import_egi

# EGI / Magstim EGI (Net Station) recordings: MFF folders (.mff) and simple binary files (.raw)

"""
    import_egi(file_name; <keyword arguments>)

Load an EGI (Magstim EGI, Net Station) recording and return a `NeuroAnalyzer.NEURO` object.

**MFF** (`.mff`: a folder with binary signals and XML files):

- signals: EEG (`E1`, `E2`, … or the names of the sensor layout, and the vertex reference `VREF`) and, if recorded, physiological (PNS) channels (ECG, EMG, EOG, other: type `other`); the gain calibration of the file (`GCAL`) is applied; values in μV (PNS channels: units of the file)
- impedances of the electrodes (kΩ), if they were measured (`ICAL`): `obj.header.recording[:impedance]`
- channel locations: `coordinates.xml` (cm; x towards the right ear, y towards the nose, z up)
- events (all `Events_*.xml` tracks): markers of type `stim`, the event code is the value of the marker; labels, descriptions and keys of the events (e.g. of E-Prime: `cel#`, `obs#`) are extra marker columns (columns without values are skipped, labels equal to the codes as well)
- pauses: the signal is not stored during pauses of the recording. The parts are concatenated and the joins are marked with `boundary` markers (value `PAUSE`); event times are shifted by the preceding pauses, events during a pause are placed at the join. The pauses are listed in the header notes
- segmented files (`categories.xml`): each segment is an epoch, its category is the condition of the epoch and the epoch time is relative to the event of the segment. Segments marked as bad are rejected epochs (`obj.epochs.reject`); channels bad in all segments are bad channels, channels bad in some segments are added as markers of type `BAD` spanning these epochs
- averaged files: one category is imported (`category`) as an object of data type `avg`, with the average as its only epoch (epoch 1, as the average of `average_epochs()`); the number of averaged segments is stored in the header notes

**Simple binary** (`.raw`, versions 2–7: 16-bit integer, single and double precision; continuous and segmented):

- the file contains neither channel names nor locations: channels are named `E1`, `E2`, …; the vertex reference, if exported, is the last channel. Locations can be loaded with `load_locs()` (e.g. from the `coordinates.xml` file of an `.mff` recording with the same net)
- integer data are scaled with the range and resolution of the amplifier, if they are stored in the file; values in μV
- event channels are imported as markers (the 4-character event code is the value; consecutive samples of an event are one marker)
- segmented files: each segment is an epoch, its category is the condition of the epoch; the epoch time is relative to the first sample at which every segment has an event. Continuous files with the events `epoc` (start of an epoch) and `tim0` (time 0) are imported as epochs if all of them have the same length; otherwise the starts of the epochs are marked with `boundary` markers

# Arguments

- `file_name::String`: name of the `.mff` folder or of the `.raw` file
- `category::Union{Nothing, String, Int64}=nothing`: category (name or number) of a segmented or averaged file; `nothing`: all categories of segmented files (their segments must have the same length), the first category of averaged files
- `clean_labels::Bool=true`: normalize the labels of named channels (see `import_recording()`)
- `line_frequency::Real=50`: power line frequency in Hz (50 or 60; not stored in the file), saved in the header (`obj.header.recording[:line_frequency]`)

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`import_recording()`
"""
function import_egi(
    file_name::String;
    category::Union{Nothing, String, Int64} = nothing,
    clean_labels::Bool = true,
    line_frequency::Real = 50,
)::NA.NEURO
    # validate
    line_frequency > 0 || throw(ArgumentError("line_frequency must be > 0."))
    if isdir(file_name)
        # "x.mff/" → "x.mff"
        dir = String(rstrip(file_name, ['/', '\\']))
        _is_mff(dir) ||
            throw(
                ArgumentError(
                    "$dir is not an EGI MFF recording (info.xml or signal1.bin not found).",
                ),
            )
        return _import_mff(dir, category, clean_labels, line_frequency)
    end
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    _is_egi_raw(open(io -> read(io, 36), file_name)) ||
        throw(ArgumentError("$file_name is not an EGI simple binary file."))
    return _import_egi_raw(file_name, category, line_frequency)
end

# ------------------------------------------------------------------------------
# format detection
# ------------------------------------------------------------------------------

_is_mff(dir::String)::Bool =
    isfile(joinpath(dir, "info.xml")) && isfile(joinpath(dir, "signal1.bin"))

# simple binary: big-endian header with the version (2–7), a valid date, sampling rate and
# number of channels
function _is_egi_raw(buf::AbstractVector{UInt8})::Bool
    length(buf) >= 36 || return false
    v = ntoh(only(reinterpret(Int32, buf[1:4])))
    2 <= v <= 7 || return false
    y, mo, d, h, mi, s = ntoh.(reinterpret(Int16, buf[5:16]))
    fs, ch_n = ntoh.(reinterpret(Int16, buf[21:24]))
    return 1980 <= y <= 2200 && 1 <= mo <= 12 && 1 <= d <= 31 && 0 <= h <= 23 &&
           0 <= mi <= 59 && 0 <= s <= 60 && fs > 0 && ch_n > 0
end

# ------------------------------------------------------------------------------
# shared by both formats
# ------------------------------------------------------------------------------

_egi_markers()::DataFrame = DataFrame(
    :type => String[],
    :start => Float64[],
    :length => Float64[],
    :value => String[],
    :channel => Vector{String}[],
)

# segments (categories `cats`, one per segment) to import: indices of the segments
function _egi_category(
    file_name::String,
    cats::Vector{String},
    names::Vector{String},
    category::Union{String, Int64},
)::Vector{Int64}
    lst = Base.join(["$i: $n" for (i, n) in enumerate(names)], ", ")
    if category isa Int64
        category in eachindex(names) ||
            throw(ArgumentError("category must be in [1, $(length(names))] ($lst)."))
        category = names[category]
    end
    category in names ||
        throw(ArgumentError("$file_name has no category \"$category\" ($lst)."))
    return findall(==(category), cats)
end

function _egi_object(;
    file_name::String,
    file_type::String,
    data_type::String,
    data::Array{Float64, 3},
    sampling_rate::Int64,
    t0::Float64,
    clabels::Vector{String},
    ch_type::Vector{String},
    units::Vector{String},
    gain::Vector{Float64},
    impedance::Vector{Float64} = fill(NaN, length(clabels)),
    bad_channels::Vector{Bool},
    reference::String,
    markers::DataFrame,
    locs::DataFrame,
    subject::Dict,
    recording::String,
    start::Union{Nothing, DateTime},
    notes::String,
    line_frequency::Real,
)::NA.NEURO
    ch_n, n, ep_n = size(data)
    r = _create_recording_eeg(;
        data_type = data_type,
        file_name = file_name,
        file_type = file_type,
        recording = recording,
        recording_date = isnothing(start) ? "" : Dates.format(start, "yyyy-mm-dd"),
        recording_time = isnothing(start) ? "" :
                         Dates.format(start, "HH:MM:SS") * "." *
                         lpad(Dates.millisecond(start) ÷ 10, 2, '0'),
        channel_type = ch_type,
        channel_order = _sort_channels(ch_type),
        reference = reference,
        clabels = clabels,
        transducers = repeat([""], ch_n),
        units = units,
        prefiltering = repeat([""], ch_n),
        line_frequency = line_frequency,
        sampling_rate = sampling_rate,
        gain = gain,
        impedance = impedance,
        bad_channels = bad_channels,
    )
    obj = NA.NEURO(
        _create_header(; subject = subject, recording = r, notes = notes),
        String[],
        sort(markers, :start),
        locs,
        _time_axis(n * ep_n, sampling_rate),
        _time_axis(n, sampling_rate; t0 = t0),
        data,
    )
    if DataFrames.nrow(locs) > 0
        _set_locs_coord!(obj, "", "cm")
        _info("Locs for $(DataFrames.nrow(locs)) channels found")
    else
        _initialize_locs!(obj)
    end
    return obj
end

# ------------------------------------------------------------------------------
# MFF
# ------------------------------------------------------------------------------

function _import_mff(
    dir::String,
    category::Union{Nothing, String, Int64},
    clean_labels::Bool,
    line_frequency::Real,
)::NA.NEURO
    # recording: start and time unit of the file (MFF 3: μs, older files: ns)
    info = _xml_root(joinpath(dir, "info.xml"))
    rec_time = _xml_text(info, "recordTime")
    rec_ns = _mff_time(rec_time)
    isnothing(rec_ns) &&
        throw(ArgumentError("$dir: the start of the recording ($rec_time) cannot be read."))
    unit = _xml_text(info, "mffVersion", "0") == "0" ? 1 : 1000

    # signals: EEG and (optional) PNS
    eeg_i, pns_i = _mff_signals(dir)
    data, blocks, fs = _mff_read_signal(joinpath(dir, "signal$eeg_i.bin"))
    gain = _mff_calibration(dir, eeg_i, size(data, 1), "GCAL", 1.0)
    impedance = _mff_calibration(dir, eeg_i, size(data, 1), "ICAL", NaN)
    clabels = _mff_labels(dir, size(data, 1))
    n_eeg = length(clabels)
    ch_type = fill("eeg", n_eeg)
    units = fill("μV", n_eeg)
    if !isnothing(pns_i)
        p_data, _, p_fs = _mff_read_signal(joinpath(dir, "signal$pns_i.bin"))
        if p_fs == fs && size(p_data, 2) == size(data, 2)
            p = _mff_pns(dir, p_data)
            p_n = length(p.labels)
            data = vcat(data, p_data[1:p_n, :])
            append!(gain, _mff_calibration(dir, pns_i, p_n, "GCAL", 1.0))
            append!(impedance, fill(NaN, p_n))
            append!(clabels, p.labels)
            append!(ch_type, p.types)
            append!(units, p.units)
        else
            _warn(
                "PNS channels do not match the EEG signal (sampling rate or length); not imported.",
            )
        end
    end
    units, scale = _resolve_units(units, ch_type)
    gain .*= scale
    data .*= gain
    clean_labels && (clabels = _clean_labels(clabels))

    # epochs: uninterrupted parts of the recording
    parts = _mff_parts(dir, blocks, unit, fs)
    segs = _mff_segments(dir, unit)
    events, ev_out = _mff_events(dir, rec_ns, unit, parts, fs)

    notes = Pair{String, String}["Sensor layout" => _mff_layout_name(dir)]
    bad = zeros(Bool, length(clabels))
    markers = events
    data_type = "eeg"
    t0 = 0.0
    ep = nothing
    # number of averaged segments
    nave = 0

    if isempty(segs)
        isnothing(category) || throw(
            ArgumentError("$dir is not a segmented or averaged file (no categories)."),
        )
        pauses = String[]
        for k = 2:length(parts)
            gap = (parts[k].t1 - parts[k - 1].t2) / 1e9
            gap > 0 || continue
            _markers_push!(
                markers,
                (
                    type = "boundary",
                    start = parts[k].s0 / fs,
                    length = 0.0,
                    value = "PAUSE",
                    channel = String[],
                ),
            )
            push!(
                pauses,
                "$(round(gap, digits = 3)) s at $(round(parts[k].s0 / fs, digits = 3)) s",
            )
        end
        isempty(pauses) || _info("Pauses of the recording: $(Base.join(pauses, ", "))")
        push!(notes, "Pauses" => Base.join(pauses, ", "))
        ev_out > 0 && _info("$ev_out event$(_pl(ev_out)) outside the recording skipped")
        data = reshape(data, size(data)..., 1)
    else
        cats = [s.category for s in segs]
        cat_names = unique(cats)
        # averages: all segments are called "Average"
        averaged = all(s -> s.name == "Average", segs)
        if averaged && isnothing(category)
            category = 1
            length(cat_names) > 1 && _info(
                "Averaged file with $(length(cat_names)) categories: $(Base.join(cat_names, ", ")); importing \"$(cat_names[1])\" (use `category` to choose another one)",
            )
        end
        isnothing(category) || (segs = segs[_egi_category(dir, cats, cat_names, category)])

        # samples of the segments
        n = [round(Int64, (s.t2 - s.t1) * fs / 1e9) for s in segs]
        if !allequal(n)
            lens = unique(["$(s.category): $k" for (s, k) in zip(segs, n)])
            throw(
                ArgumentError(
                    "$dir: segments have different lengths (samples; $(Base.join(lens, ", "))); choose one category with `category`.",
                ),
            )
        end
        n = n[1]
        s0 = Int64[]
        for s in segs
            pos = _mff_position(s.t1, parts, fs)
            k = isnothing(pos) ? -1 : round(Int64, pos * fs)
            (n > 0 && 0 <= k <= size(data, 2) - n) ||
                throw(
                    ArgumentError(
                        "$dir: a segment of category \"$(s.category)\" is outside the signal.",
                    ),
                )
            push!(s0, k)
        end
        signal = data
        data = zeros(size(signal, 1), n, length(s0))
        for (e, k) in enumerate(s0)
            data[:, :, e] = @view signal[:, (k + 1):(k + n)]
        end

        # epoch time: relative to the event of the segment
        off = [(s.ev - s.t1) / 1e9 for s in segs]
        maximum(off) - minimum(off) > 1 / fs &&
            _warn(
                "The events of the segments are at different times; the epoch time is relative to the event of the first segment.",
            )
        t0 = off[1] == 0 ? 0.0 : -off[1]

        # events of the imported segments
        rows = Int64[]
        start = Float64[]
        for (e, k) in enumerate(s0), r = 1:DataFrames.nrow(events)
            pos = events[r, :start] - k / fs
            -1e-9 <= pos < n / fs - 1e-9 || continue
            push!(rows, r)
            push!(start, max(pos, 0.0) + (e - 1) * n / fs)
        end
        markers = events[rows, :]
        markers[!, :start] = start

        # bad channels
        ch_bad = falses(length(clabels), length(segs))
        for (e, s) in enumerate(segs), (sig, ch) in s.bad
            idx = sig == eeg_i ? ch : (sig == pns_i ? ch + n_eeg : 0)
            1 <= idx <= (sig == eeg_i ? n_eeg : length(clabels)) && (ch_bad[idx, e] = true)
        end
        bad = Vector{Bool}(vec(all(ch_bad; dims = 2)))
        for e in eachindex(segs)
            lbl = clabels[ch_bad[:, e] .& .!bad]
            isempty(lbl) && continue
            _markers_push!(
                markers,
                (
                    type = "BAD",
                    start = (e - 1) * n / fs,
                    length = n / fs,
                    value = "bad channel (EGI)",
                    channel = lbl,
                ),
            )
        end

        if averaged && length(segs) == 1
            data_type = "avg"
            push!(notes, "Averaged segments" => segs[1].n_avg)
            nave = something(tryparse(Int64, segs[1].n_avg), 0)
        end
        ep = (
            condition = [s.category for s in segs],
            reject = [s.status == "bad" for s in segs],
            onset = [s.t1 / 1e9 for s in segs],
        )
    end

    subject, s_notes = _mff_subject(dir)
    ref = _mff_reference(dir)
    amp = _xml_text(info, "ampType")
    obj = _egi_object(;
        file_name = dir,
        file_type = "EGI MFF",
        data_type = data_type,
        data = data,
        sampling_rate = fs,
        t0 = t0,
        clabels = clabels,
        ch_type = ch_type,
        units = units,
        gain = gain,
        impedance = impedance,
        bad_channels = bad,
        reference = ref,
        markers = markers,
        locs = _mff_locs(dir, clabels[1:n_eeg]),
        subject = subject,
        recording = amp,
        start = _mff_local_time(rec_time),
        notes = _header_notes(notes..., s_notes...),
        line_frequency = line_frequency,
    )
    obj.header.recording[:nave] = nave
    if !isnothing(ep)
        obj.epochs[!, :condition] = ep.condition
        obj.epochs[!, :reject] = ep.reject
        obj.epochs[!, :onset] = ep.onset
        _info("Epoch conditions: $(Base.join(unique(ep.condition), ", "))")
    end
    _imported(obj)
    return obj
end

const _MFF_TIME =
    r"^(\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2})(?:\.(\d{1,9}))?\d*(?:(Z)|([+-])(\d{2}):?(\d{2}))?$"

# time stamp with a UTC offset → ns since the Unix epoch (`nothing` if it cannot be read)
function _mff_time(s::AbstractString)::Union{Nothing, Int64}
    m = match(_MFF_TIME, strip(s))
    isnothing(m) && return nothing
    t = tryparse(DateTime, m[1])
    isnothing(t) && return nothing
    ns = round(Int64, Dates.datetime2unix(t)) * 1_000_000_000
    isnothing(m[2]) || (ns += parse(Int64, rpad(m[2], 9, '0')))
    if !isnothing(m[4])
        off = (parse(Int64, m[5]) * 3600 + parse(Int64, m[6]) * 60) * 1_000_000_000
        ns -= m[4] == "+" ? off : -off
    end
    return ns
end

# local date and time of a time stamp
function _mff_local_time(s::AbstractString)::Union{Nothing, DateTime}
    m = match(_MFF_TIME, strip(s))
    isnothing(m) && return nothing
    t = tryparse(DateTime, m[1])
    (isnothing(t) || isnothing(m[2])) && return t
    return t + Dates.Millisecond(parse(Int64, rpad(m[2], 9, '0')) ÷ 1_000_000)
end

# numbers of the EEG and PNS signals (signal<i>.bin; type of the signal: info<i>.xml)
function _mff_signals(dir::String)::Tuple{Int64, Union{Nothing, Int64}}
    eeg = nothing
    pns = nothing
    for f in sort(readdir(dir))
        m = match(r"^signal(\d+)\.bin$", f)
        isnothing(m) && continue
        i = parse(Int64, m[1])
        x = joinpath(dir, "info$i.xml")
        isfile(x) || continue
        r = _xml_root(x)
        isnothing(eeg) && !isempty(_xml_find(r, "EEG")) && (eeg = i)
        isnothing(pns) && !isempty(_xml_find(r, "PNSData")) && (pns = i)
    end
    isnothing(eeg) && throw(ArgumentError("$dir contains no EEG signal."))
    return eeg, pns
end

# binary signal: blocks, each with a header (version 0: header of the preceding block) and the
# samples of the channels one after another; returns the data (channels × samples), the number
# of samples of each block and the sampling rate
function _mff_read_signal(file_name::String)::Tuple{Matrix{Float64}, Vector{Int64}, Int64}
    err(msg) = throw(ArgumentError("$file_name: $msg"))
    rd(io) = Int64(ltoh(read(io, Int32)))
    # position, channels and samples of the blocks
    pos = Int64[]
    len = Int64[]
    total = Int64[]
    ch_n = 0
    fs = 0
    T = Float32
    sz = filesize(file_name)
    return open(file_name) do io
        ds = 0
        n = 0
        while position(io) < sz
            p0 = position(io)
            sz - p0 >= 4 || err("truncated block header.")
            if rd(io) != 0
                sz - p0 >= 16 || err("truncated block header.")
                hs, ds, nc = rd(io), rd(io), rd(io)
                (nc > 0 && ds > 0 && hs >= 16 + 8 * nc && p0 + hs <= sz) ||
                    err("invalid block header.")
                (ch_n == 0 || nc == ch_n) ||
                    err("the number of channels changes between blocks.")
                ch_n = nc
                offs = [rd(io) for _ = 1:nc]
                # depth (bits; 1 byte) and sampling rate (3 bytes) of each channel
                df = [ltoh(read(io, UInt32)) for _ = 1:nc]
                (allequal(df) && (fs == 0 || fs == Int64(df[1] >> 8))) ||
                    err(
                        "channels with different sampling rates or sample sizes are not supported.",
                    )
                fs = Int64(df[1] >> 8)
                depth = df[1] & 0xff
                T =
                    depth == 32 ? Float32 :
                    depth == 64 ? Float64 :
                    depth == 16 ? Int16 :
                    err("unsupported sample size ($depth bits).")
                # samples per channel: from the offsets of the channels; in some files with PNS
                # signals each channel is stored with fewer samples than the offsets imply (the
                # samples follow one another, the offsets are wrong)
                b = nc > 1 ? offs[2] : ds
                (fs > 0 && b > 0 && ds % sizeof(T) == 0 && b % sizeof(T) == 0) ||
                    err("invalid block header.")
                n = b ÷ sizeof(T)
                (
                    all(offs[i] == (i - 1) * b for i = 1:nc) && offs[nc] < ds <= nc * b &&
                    ds % (nc * sizeof(T)) == 0
                ) ||
                    err("channels with different numbers of samples are not supported.")
                seek(io, p0 + hs)
            elseif isempty(pos)
                err("the first block has no header.")
            end
            position(io) + ds <= sz || err("truncated signal.")
            push!(pos, position(io))
            push!(len, n)
            push!(total, ds ÷ sizeof(T))
            skip(io, ds)
        end
        isempty(pos) && err("no signal.")
        data = zeros(ch_n, sum(len))
        s = 0
        n_miss = 0
        for (p, n, nt) in zip(pos, len, total)
            seek(io, p)
            # samples stored for each channel; the missing ones at the end of the block: 0
            m = nt ÷ ch_n
            buf = read!(io, Matrix{T}(undef, m, ch_n))
            _transpose_samples!(@view(data[:, (s + 1):(s + m)]), buf, ltoh, ones(ch_n))
            n_miss += n - m
            s += n
        end
        n_miss > 0 && _warn(
            "$(basename(file_name)): $n_miss sample$(_pl(n_miss)) of each channel missing at the end of the signal blocks, set to 0.",
        )
        return data, len, fs
    end
end

# calibration of the channels of signal<i>.bin: gain (`type`: GCAL) or impedance of the
# electrodes in kΩ (ICAL); `default`: values not stored
function _mff_calibration(
    dir::String,
    i::Int64,
    ch_n::Int64,
    type::String,
    default::Float64,
)::Vector{Float64}
    g = fill(default, ch_n)
    for c in _xml_find(_xml_root(joinpath(dir, "info$i.xml")), "calibration")
        _xml_text(c, "type") == type || continue
        for ch in _xml_find(c, "ch")
            k = tryparse(Int64, something(_xml_attr(ch, "n"), ""))
            v = tryparse(Float64, strip(EzXML.nodecontent(ch)))
            (isnothing(k) || isnothing(v) || !(1 <= k <= ch_n)) && continue
            g[k] = v
        end
        break
    end
    return g
end

# sensor of an MFF sensor file, see _mff_sensors()
const _MFF_SENSOR = @NamedTuple{
    name::String,
    number::String,
    type::String,
    x::Float64,
    y::Float64,
    z::Float64,
}

# sensors of an MFF sensor file (sensorLayout.xml, coordinates.xml): name, number, type (0: EEG,
# 1: reference, 2: other points) and position
function _mff_sensors(file_name::String)::Vector{_MFF_SENSOR}
    isfile(file_name) || return _MFF_SENSOR[]
    num(s, k) = something(tryparse(Float64, _xml_text(s, k)), NaN)
    out = _MFF_SENSOR[]
    for s in _xml_find(_xml_root(file_name), "sensor")
        nm = _xml_text(s, "name")
        push!(
            out,
            (
                name = nm == "None" ? "" : nm, number = _xml_text(s, "number"),
                type = _xml_text(s, "type"), x = num(s, "x"), y = num(s, "y"),
                z = num(s, "z"),
            ),
        )
    end
    return out
end

# EEG and reference sensors of the layout, in the order of the channels of the signal
_mff_eeg_sensors(dir::String) =
    Base.filter(s -> s.type in ("0", "1"), _mff_sensors(joinpath(dir, "sensorLayout.xml")))

function _mff_layout_name(dir::String)::String
    f = joinpath(dir, "sensorLayout.xml")
    return isfile(f) ? _xml_text(_xml_root(f), "name") : ""
end

function _mff_labels(dir::String, ch_n::Int64)::Vector{String}
    s = _mff_eeg_sensors(dir)
    if length(s) != ch_n
        _warn(
            "The sensor layout has $(length(s)) channels, the signal $ch_n; channels are named E1, E2, …",
        )
        return ["E$i" for i = 1:ch_n]
    end
    lbl = _mff_sensor_label.(s)
    return allunique(lbl) ? lbl : ["E$i" for i = 1:ch_n]
end

# label of an EEG or reference sensor
_mff_sensor_label(s::NamedTuple)::String =
    s.type == "1" ? "VREF" : isempty(s.name) ? "E" * s.number : s.name

# channel locations (cm), matched with the channels by the numbers of the sensors
function _mff_locs(dir::String, clabels::Vector{String})::DataFrame
    s = _mff_eeg_sensors(dir)
    length(s) == length(clabels) || return _initialize_locs()
    xyz = Dict(
        (c.type == "1" ? "ref" : c.number) => (c.x, c.y, c.z)
        for c in _mff_sensors(joinpath(dir, "coordinates.xml")) if c.type in ("0", "1")
    )
    return _mff_locs_table(
        clabels,
        [get(xyz, c.type == "1" ? "ref" : c.number, (NaN, NaN, NaN)) for c in s],
    )
end

# locations from labels and positions; positions that are not finite (unknown) are skipped
function _mff_locs_table(
    clabels::Vector{String},
    xyz::Vector{NTuple{3, Float64}},
)::DataFrame
    locs = _initialize_locs()
    for (l, p) in zip(clabels, xyz)
        all(isfinite, p) && push!(locs, (l, 0.0, 0.0, p..., 0.0, 0.0, 0.0))
    end
    if DataFrames.nrow(locs) > 0
        _locs_convert!(locs; from = :cart, to = [:sph, :pol])
    end
    return locs
end

# sensors of an EGI coordinates.xml file (cm)
function _egi_coordinates(file_name::String)::Vector{_MFF_SENSOR}
    EzXML.nodename(_xml_root(file_name)) == "coordinates" ||
        throw(ArgumentError("$file_name is not an EGI coordinates file (coordinates.xml)."))
    return _mff_sensors(file_name)
end

# PNS channels: labels, types and units; signals without a sensor are dropped if they are zero
function _mff_pns(
    dir::String,
    data::Matrix{Float64},
)::@NamedTuple{
    labels::Vector{String},
    types::Vector{String},
    units::Vector{String},
}
    f = joinpath(dir, "pnsSet.xml")
    sensors = isfile(f) ? _xml_find(_xml_root(f), "sensor") : EzXML.Node[]
    n = size(data, 1)
    while n > length(sensors) && all(iszero, @view data[n, :])
        n -= 1
    end
    labels = String[]
    types = String[]
    units = String[]
    for i = 1:n
        nm = i <= length(sensors) ? _xml_text(sensors[i], "name") : ""
        push!(labels, isempty(nm) ? "PNS$i" : nm)
        push!(units, i <= length(sensors) ? _xml_text(sensors[i], "unit") : "")
        l = uppercase(nm)
        push!(
            types,
            (occursin("ECG", l) || occursin("EKG", l)) ? "ecg" :
            occursin("EMG", l) ? "emg" : occursin("EOG", l) ? "eog" : "other",
        )
    end
    # unique labels
    for i in eachindex(labels)
        labels[i] in labels[1:(i - 1)] && (labels[i] *= " (PNS$i)")
    end
    return (labels = labels, types = types, units = units)
end

# uninterrupted parts of the recording (epochs.xml): start and end (ns since the start of the
# recording), number of samples before the part and in the part
function _mff_parts(
    dir::String,
    blocks::Vector{Int64},
    unit::Int64,
    fs::Int64,
)::Vector{@NamedTuple{t1::Int64, t2::Int64, s0::Int64, n::Int64}}
    f = joinpath(dir, "epochs.xml")
    whole = [(t1 = 0, t2 = round(Int64, sum(blocks) * 1e9 / fs), s0 = 0, n = sum(blocks))]
    isfile(f) || return whole
    parts = eltype(whole)[]
    s0 = 0
    for e in _xml_find(_xml_root(f), "epoch")
        v = [
            tryparse(Int64, _xml_text(e, k)) for
            k in ("beginTime", "endTime", "firstBlock", "lastBlock")
        ]
        (any(isnothing, v) || !(1 <= v[3] <= v[4] <= length(blocks))) &&
            throw(ArgumentError("$f: invalid epoch."))
        n = sum(blocks[v[3]:v[4]])
        push!(parts, (t1 = v[1] * unit, t2 = v[2] * unit, s0 = s0, n = n))
        s0 += n
    end
    isempty(parts) && return whole
    s0 == sum(blocks) ||
        throw(ArgumentError("$f: the epochs have $s0 samples, the signal $(sum(blocks))."))
    all(p -> abs((p.t2 - p.t1) * fs / 1e9 - p.n) <= 1, parts) ||
        _warn(
            "$f: durations of the epochs do not match the signal; event times may be inaccurate.",
        )
    return parts
end

# time (ns since the start of the recording) → time in the concatenated signal (s); during a
# pause: the join; `nothing`: outside the recording
function _mff_position(
    t::Int64,
    parts::Vector{<:NamedTuple},
    fs::Int64,
)::Union{Nothing, Float64}
    t < parts[1].t1 && return nothing
    for p in parts
        t < p.t1 && return p.s0 / fs
        t < p.t2 && return p.s0 / fs + (t - p.t1) / 1e9
    end
    return nothing
end

# events of all tracks: markers and the number of events outside the recording
function _mff_events(
    dir::String,
    rec_ns::Int64,
    unit::Int64,
    parts::Vector{<:NamedTuple},
    fs::Int64,
)::Tuple{DataFrame, Int64}
    markers = _egi_markers()
    label = String[]
    description = String[]
    keys_ev = Dict{String, String}[]
    n_out = 0
    for f in sort(readdir(dir))
        (startswith(f, "Events") && lowercase(splitext(f)[2]) == ".xml") || continue
        for e in _xml_find(_xml_root(joinpath(dir, f)), "event")
            t = _mff_time(_xml_text(e, "beginTime"))
            pos = isnothing(t) ? nothing : _mff_position(t - rec_ns, parts, fs)
            if isnothing(pos)
                n_out += 1
                continue
            end
            d = something(tryparse(Int64, _xml_text(e, "duration")), 0)
            push!(markers, ("stim", pos, d * unit / 1e9, _xml_text(e, "code"), String[]))
            push!(label, _xml_text(e, "label"))
            push!(description, _xml_text(e, "description"))
            push!(
                keys_ev,
                Dict(
                    _xml_text(k, "keyCode") => _xml_text(k, "data") for
                    k in _xml_find(e, "key")
                ),
            )
        end
    end
    # extra columns
    any(!isempty(l) && l != v for (l, v) in zip(label, markers.value)) &&
        (markers[!, :label] = label)
    any(!isempty, description) && (markers[!, :description] = description)
    for k in sort(unique(Iterators.flatten(keys.(keys_ev))))
        isempty(k) && continue
        v = [get(d, k, "") for d in keys_ev]
        all(isempty, v) && continue
        num = [isempty(x) ? missing : tryparse(Int64, x) for x in v]
        markers[!, k in names(markers) ? "key_$k" : k] =
            any(isnothing, num) ? v : Vector{Union{Missing, Int64}}(num)
    end
    return markers, n_out
end

# segment of a category, see _mff_segments()
const _MFF_SEGMENT = @NamedTuple{
    category::String,
    name::String,
    status::String,
    t1::Int64,
    t2::Int64,
    ev::Int64,
    n_avg::String,
    bad::Vector{Tuple{Int64, Int64}},
}

# segments of the categories (categories.xml) in the order of the signal; times in ns
function _mff_segments(dir::String, unit::Int64)::Vector{_MFF_SEGMENT}
    f = joinpath(dir, "categories.xml")
    segs = _MFF_SEGMENT[]
    isfile(f) || return segs
    for c in _xml_find(_xml_root(f), "cat"), s in _xml_find(c, "seg")
        t1 = tryparse(Int64, _xml_text(s, "beginTime"))
        t2 = tryparse(Int64, _xml_text(s, "endTime"))
        (isnothing(t1) || isnothing(t2)) && throw(ArgumentError("$f: invalid segment."))
        ev = something(tryparse(Int64, _xml_text(s, "evtBegin")), t1)
        # (signal, channel) of the bad channels
        bad = Tuple{Int64, Int64}[]
        for ch in _xml_find(s, "channels")
            _xml_attr(ch, "exclusion") == "badChannels" || continue
            sig = tryparse(Int64, something(_xml_attr(ch, "signalBin"), "1"))
            isnothing(sig) && continue
            append!(
                bad,
                [
                    (sig, parse(Int64, x)) for
                    x in split(EzXML.nodecontent(ch)) if all(isdigit, x)
                ],
            )
        end
        n_avg = ""
        for k in _xml_find(s, "key")
            _xml_text(k, "keyCode") == "#seg" && (n_avg = _xml_text(k, "data"))
        end
        push!(
            segs,
            (
                category = _xml_text(c, "name"), name = _xml_text(s, "name"),
                status = lowercase(something(_xml_attr(s, "status"), "")),
                t1 = t1 * unit, t2 = t2 * unit, ev = ev * unit, n_avg = n_avg, bad = bad,
            ),
        )
    end
    return sort(segs; by = s -> s.t1)
end

# subject (subject.xml, subjects/*.xml of averaged files) and header notes
function _mff_subject(dir::String)::Tuple{Dict, Vector{Pair{String, String}}}
    files = [joinpath(dir, "subject.xml")]
    d = joinpath(dir, "subjects")
    isdir(d) && append!(
        files,
        [joinpath(d, f) for f in readdir(d) if lowercase(splitext(f)[2]) == ".xml"],
    )
    v = Dict{String, String}()
    i = findfirst(isfile, files)
    if !isnothing(i)
        for x in _xml_find(_xml_root(files[i]), "field")
            v[_xml_text(x, "name")] = _xml_text(x, "data")
        end
    end
    val(k...) =
        something(findfirst(!isempty, [get(v, x, "") for x in k]), 0) |>
        j -> j == 0 ? "" : get(v, k[j], "")
    s = _create_subject(;
        id = val("Patient ID", "localIdentifier"),
        first_name = val("First (Given) Name", "givenNames"),
        middle_name = "",
        last_name = val("Last (Family) Name", "familyNames"),
        handedness = lowercase(val("Handedness", "handedness")),
        head_circumference = -1, nasion_inion = -1, tragus_tragus = -1,
        weight = -1, height = -1,
    )
    return s, ["Age" => val("Age", "age"), "Sex" => lowercase(val("Gender", "gender"))]
end

# reference: the vertex electrode, unless the file was re-referenced to the average (history.xml)
function _mff_reference(dir::String)::String
    f = joinpath(dir, "history.xml")
    if isfile(f)
        for e in _xml_find(_xml_root(f), "entry")
            isempty(_xml_find(e, "method")) && continue
            EzXML.nodecontent(_xml_find(e, "method")[1]) == "Montage Operations Tool" ||
                continue
            any(
                s -> occursin("Average Reference", EzXML.nodecontent(s)),
                _xml_find(e, "setting"),
            ) &&
                return "average"
        end
    end
    return "common (VREF)"
end

# ------------------------------------------------------------------------------
# simple binary
# ------------------------------------------------------------------------------

function _import_egi_raw(
    file_name::String,
    category::Union{Nothing, String, Int64},
    line_frequency::Real,
)::NA.NEURO
    h = _egi_raw_read(file_name)
    fs, ch_n = h.fs, h.ch_n
    data, ev = h.data, h.events
    cats, onset = h.cats, h.onset
    t0 = 0.0
    bounds = Int64[]

    if h.segmented
        # time 0: the first sample at which every segment has an event
        i = findfirst(
            s -> all(any(!iszero, @view ev[:, s, e]) for e in axes(ev, 3)),
            axes(ev, 2),
        )
        (size(ev, 1) == 0 || isnothing(i)) || (t0 = -(i - 1) / fs)
        if !isnothing(category)
            idx = _egi_category(file_name, cats, h.cat_names, category)
            isempty(idx) &&
                throw(ArgumentError("$file_name has no segments of this category."))
            data, ev, cats, onset = data[:, :, idx], ev[:, :, idx], cats[idx], onset[idx]
        end
    else
        isnothing(category) ||
            throw(ArgumentError("$file_name is not a segmented file (no categories)."))
        # epoch-marked continuous files
        k_ep = findfirst(==("epoc"), h.codes)
        k_t0 = findfirst(==("tim0"), h.codes)
        if !isnothing(k_ep)
            st = findall(!iszero, @view ev[k_ep, :, 1])
            z = isnothing(k_t0) ? Int64[] : findall(!iszero, @view ev[k_t0, :, 1])
            len = diff([st; size(data, 2) + 1])
            if !isempty(st) && st[1] == 1 && !isempty(z) && allequal(len)
                n = len[1]
                t0 = -(z[1] - 1) / fs
                data = reshape(data, ch_n, n, :)
                ev = reshape(ev, size(ev, 1), n, :)
                cats = fill("", size(data, 3))
                onset = (st .- 1) ./ fs
            else
                bounds = Base.filter(>(1), st)
            end
        end
    end
    t0 == 0 && (t0 = 0.0)

    # event channels: consecutive samples with the same value are one event
    markers = _egi_markers()
    n = size(data, 2)
    for (k, code) in enumerate(h.codes), e in axes(ev, 3)
        code in ("epoc", "tim0") && continue
        s = 1
        while s <= n
            if iszero(ev[k, s, e])
                s += 1
                continue
            end
            s2 = s
            while s2 < n && ev[k, s2 + 1, e] == ev[k, s, e]
                s2 += 1
            end
            push!(
                markers,
                ("stim", ((e - 1) * n + s - 1) / fs, (s2 - s + 1) / fs, code, String[]),
            )
            s = s2 + 1
        end
    end
    for s in bounds
        push!(markers, ("boundary", (s - 1) / fs, 0.0, "epoc", String[]))
    end

    obj = _egi_object(;
        file_name = file_name,
        file_type = "EGI simple binary",
        data_type = "eeg",
        data = data,
        sampling_rate = fs,
        t0 = t0,
        clabels = ["E$i" for i = 1:ch_n],
        ch_type = fill("eeg", ch_n),
        units = fill("μV", ch_n),
        gain = fill(h.gain, ch_n),
        bad_channels = zeros(Bool, ch_n),
        reference = "common",
        markers = markers,
        locs = _initialize_locs(),
        subject = _create_subject(;
            id = "", first_name = "", middle_name = "", last_name = "",
            handedness = "", head_circumference = -1, nasion_inion = -1,
            tragus_tragus = -1,
            weight = -1, height = -1,
        ),
        recording = "",
        start = h.start,
        notes = "",
        line_frequency = line_frequency,
    )
    if length(cats) == size(data, 3)
        obj.epochs[!, :condition] = cats
        obj.epochs[!, :onset] = onset
        c = Base.filter(!isempty, unique(cats))
        isempty(c) || _info("Epoch conditions: $(Base.join(c, ", "))")
    end
    _imported(obj)
    return obj
end

# read a simple binary file (big-endian): data (channels × samples × segments, μV) and event
# channels
function _egi_raw_read(
    file_name::String,
)::@NamedTuple{
    fs::Int64,
    ch_n::Int64,
    start::Union{Nothing, DateTime},
    gain::Float64,
    segmented::Bool,
    cat_names::Vector{String},
    cats::Vector{String},
    onset::Vector{Float64},
    codes::Vector{String},
    data::Array{Float64, 3},
    events::Array{Float64, 3},
}
    return open(file_name) do io
        i16() = Int64(ntoh(read(io, Int16)))
        i32() = Int64(ntoh(read(io, Int32)))
        err(msg) = throw(ArgumentError("$file_name: $msg"))
        codes(n) = [String(strip(String(read(io, 4)), ['\0', ' '])) for _ = 1:n]
        version = i32()
        y, mo, d, hh, mi, s = [i16() for _ = 1:6]
        ms = i32()
        start = try
            DateTime(y, mo, d, hh, mi, s) + Dates.Millisecond(ms)
        catch
            nothing
        end
        fs, ch_n = i16(), i16()
        i16() # gain of the amplifier (not used: included in the range)
        bits, range = i16(), i16()
        T = version in (2, 3) ? Int16 : version in (4, 5) ? Float32 : Float64
        segmented = isodd(version)
        cat_names = String[]
        seg_n = 1
        if segmented
            for _ = 1:i16()
                push!(cat_names, String(read(io, Int64(read(io, UInt8)))))
            end
            seg_n = i16()
        end
        n = i32()
        ev_n = i16()
        (n > 0 && seg_n > 0 && ev_n >= 0) || err("invalid header.")
        ev_codes = codes(ev_n)

        frame = (ch_n + ev_n) * sizeof(T)
        left = filesize(file_name) - position(io)
        if left < seg_n * (n * frame + (segmented ? 6 : 0))
            segmented && err("truncated file.")
            _warn("The file is truncated: $(left ÷ frame) of $n samples found.")
            n = left ÷ frame
            n > 0 || err("no signal.")
        end
        gain = bits != 0 && range != 0 ? range / 2.0^bits : 1.0
        data = zeros(ch_n, n, seg_n)
        events = zeros(ev_n, n, seg_n)
        cats = String[]
        onset = Float64[]
        for e = 1:seg_n
            if segmented
                c = i16()
                push!(cats, c in eachindex(cat_names) ? cat_names[c] : string(c))
                # time stamp of the segment (ms)
                push!(onset, i32() / 1000)
            end
            buf = Matrix{T}(undef, ch_n + ev_n, n)
            read!(io, buf)
            _scale_samples!(@view(data[:, :, e]), buf, ntoh, fill(Float64(gain), ch_n))
            _scale_samples!(
                @view(events[:, :, e]), buf, ntoh, ones(ev_n);
                rows = (ch_n + 1):(ch_n + ev_n),
            )
        end
        return (
            fs = fs, ch_n = ch_n, start = start, gain = gain, segmented = segmented,
            cat_names = cat_names, cats = cats, onset = onset, codes = ev_codes,
            data = data, events = events,
        )
    end
end
