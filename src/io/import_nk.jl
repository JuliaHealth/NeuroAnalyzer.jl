export import_nk

# Nihon Kohden recordings: signals (.eeg) and the files of the same name: patient (.pnt), channel
# labels (.21e), events (.log) and comments (.cmt). The layout of the files follows nk2edf (T. van
# Beelen) and the readers of MNE-Python and Brainstorm; the comments were decoded from sample files.

"""
    import_nk(file_name; <keyword arguments>)

Load a Nihon Kohden recording and return a `NeuroAnalyzer.NEURO` object.

A recording is a set of files with the same name, in the same folder:

| file   | contents                                 | if missing               |
| ------ | ---------------------------------------- | ------------------------ |
| `.eeg` | signals                                  | (required)               |
| `.21e` | labels of the channels, system reference | default labels are used  |
| `.log` | events                                   | no events                |
| `.cmt` | texts of the comments                    | comments are `P_COMMENT` |
| `.pnt` | patient                                  | no patient information   |

- systems: EEG-1100, EEG-2100, QI-403A, DAE-2100D and EEG-1200A
- channels: electrodes are of type `eeg` (or another type shown by their label, see `detect_type`); the ground electrode (`E`), auxiliary inputs with default names (`X1`, …) or without a name (`Ch257`, …), DC inputs and mark channels are `other`. The last channel (`Events`, type `mrk`) contains the event codes stored with the signal
- units: μV; DC inputs and mark channels: mV
- events: markers of type `annotation`, the value is the text of the event
- pauses of the recording: the parts are joined and the joins are marked with markers of type `boundary` (value: duration of the pause, precise to 1 s)

The files do not contain the positions of the electrodes (see `load_locs()`).

# Arguments

- `file_name::String`: name of the `.eeg` file or of another file of the recording
- `block::Int64=0`: number of the part of the recording to import; `0`: all parts, they must have the same channels and sampling rate. Events are imported only if all parts are, or there is only one
- `encoding::String=""`: encoding of the texts (labels, events, patient), e.g. `"GBK"` (Chinese), `"SHIFT_JIS"` (Japanese), `"EUC-KR"` (Korean); `""`: UTF-8, or Latin-1 if the text is not valid UTF-8
- `detect_type::Bool=true`: infer the types of the channels from their labels; `false`: `eeg`, `other` and `mrk` only
- `clean_labels::Bool=true`: normalize the labels of the channels (see `import_recording()`)
- `line_frequency::Real=50`: power line frequency in Hz (50 or 60; not stored in the file), saved in the header (`obj.header.recording[:line_frequency]`)

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`import_recording()`
"""
function import_nk(
    file_name::String;
    block::Int64 = 0,
    encoding::String = "",
    detect_type::Bool = true,
    clean_labels::Bool = true,
    line_frequency::Real = 50,
)::NA.NEURO
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    line_frequency > 0 || throw(ArgumentError("line_frequency must be > 0."))
    f_eeg = _companion_file(file_name, ".eeg")
    isempty(f_eeg) &&
        throw(ArgumentError("The signal file (.eeg) of $file_name is missing."))
    buf = read(f_eeg)
    _is_nk(buf) || throw(ArgumentError("$f_eeg is not a Nihon Kohden file."))
    if !isempty(encoding)
        try
            StringEncodings.decode(UInt8[0x41], encoding)
        catch
            throw(ArgumentError("Unknown encoding: $encoding."))
        end
    end

    # parts of the recording
    parts = try
        _nk_blocks(buf)
    catch err
        err isa BoundsError || rethrow()
        throw(ArgumentError("$f_eeg is damaged or incomplete."))
    end
    isempty(parts) && throw(ArgumentError("$f_eeg contains no signals."))
    0 <= block <= length(parts) ||
        throw(ArgumentError("block must be in [0, $(length(parts))]."))
    all_parts = block == 0 || length(parts) == 1
    block > 0 && (parts = parts[block:block])
    allequal((p.index, p.fs) for p in parts) || throw(
        ArgumentError(
            "The parts of $f_eeg have different channels or sampling rates; use `block` to import one of them.",
        ),
    )
    idx, fs = parts[1].index, parts[1].fs
    ch_n = length(idx) + 1

    # signals: unsigned 16-bit integers, channels × samples; the last channel: events
    n = sum(p.n for p in parts)
    micro = _nk_is_micro.(idx)
    offset = [ifelse.(micro, -3200.0, -12002.9); 0.0]
    gain = [ifelse.(micro, 6399.902, 24005.46) ./ 65535; 1.0]
    data = zeros(ch_n, n, 1)
    from = 0
    for p in parts
        x = reshape(
            reinterpret(UInt16, @view(buf[(p.address + 1):(p.address + 2 * ch_n * p.n)])),
            ch_n, p.n,
        )
        @views data[:, (from + 1):(from + p.n), 1] .= ltoh.(x) .* gain .+ offset
        from += p.n
    end

    # channel labels, types and units
    el = _nk_electrodes(_companion_file(f_eeg, ".21e"), encoding)
    default = _nk_default_labels()
    clabels = [get(el.labels, i, get(default, i, "Ch$(i + 1)")) for i in idx]
    ch_type = [
        _nk_channel_type(i, l, get(default, i, ""), detect_type) for
        (i, l) in zip(idx, clabels)
    ]
    push!(clabels, "Events")
    push!(ch_type, "mrk")
    clean_labels && (clabels = _clean_labels(clabels))
    clabels = _nk_unique(clabels)
    units, mult = _resolve_units([ifelse.(micro, "μV", "mV"); ""], ch_type)
    data .*= mult

    # events, comments, pauses
    starts = cumsum([0; [p.n for p in parts[1:(end - 1)]]]) ./ fs
    markers = _nk_pauses(parts, starts)
    f_log = _companion_file(f_eeg, ".log")
    if isempty(f_log)
        _info("No event file (.log) found")
    elseif all_parts
        append!(
            markers, _nk_events(f_log, _companion_file(f_eeg, ".cmt"), encoding, n / fs),
        )
        sort!(markers, :start)
    else
        _info("Events are not imported with a single part of the recording")
    end

    p = _nk_patient(_companion_file(f_eeg, ".pnt"), encoding)
    s = _create_subject(;
        id = p.id, first_name = "", middle_name = "", last_name = p.name,
        head_circumference = -1, nasion_inion = -1, tragus_tragus = -1,
        handedness = "", weight = -1, height = -1,
    )
    start = parts[1].start
    r = _create_recording_eeg(;
        data_type = "eeg",
        file_name = f_eeg,
        file_type = "NK",
        recording = "",
        recording_date = isnothing(start) ? "" : Dates.format(start, "yyyy-mm-dd"),
        recording_time = isnothing(start) ? "" : Dates.format(start, "HH:MM:SS"),
        channel_type = ch_type,
        channel_order = _sort_channels(ch_type),
        reference = el.reference,
        clabels = clabels,
        transducers = repeat([""], ch_n),
        units = units,
        prefiltering = repeat([""], ch_n),
        line_frequency = line_frequency,
        sampling_rate = fs,
        gain = gain .* mult,
        bad_channels = zeros(Bool, ch_n),
    )
    notes = _header_notes(
        "System" => strip(_nk_text(buf[1:16], "")),
        "Amplifier" => strip(_nk_text(buf[112:122], "")),
    )
    obj = NA.NEURO(
        _create_header(; subject = s, recording = r, notes = notes),
        String[],
        markers,
        _initialize_locs(),
        _time_axis(n, fs),
        _time_axis(n, fs),
        data,
    )
    _initialize_locs!(obj)
    _imported(obj)
    return obj
end

# is it a file of a Nihon Kohden recording (.eeg, .pnt, .log, .cmt, …)?
_is_nk(b::AbstractVector{UInt8})::Bool =
    length(b) >= 146 && all(
        o -> occursin(
            r"^(EEG-1100[ABC]|EEG-1200A|EEG-2100 |QI-403A  |DAE-2100D) V\d\d\.\d\d$",
            String(b[(o + 1):(o + 16)]),
        ),
        # signatures of the device block and of the control block
        (0, 129),
    )

# little-endian unsigned integer at the position `o` (from 0)
_nk_u16(b::Vector{UInt8}, o::Integer)::Int64 = _ant_uint(b, Int64(o), 2)
_nk_u32(b::Vector{UInt8}, o::Integer)::Int64 = _ant_uint(b, Int64(o), 4)

# text (up to the first zero byte) in the given encoding ("": UTF-8 or Latin-1)
function _nk_text(b::AbstractVector{UInt8}, encoding::String)::String
    b = Vector{UInt8}(b[1:(something(findfirst(iszero, b), length(b) + 1) - 1)])
    isempty(encoding) || return try
        StringEncodings.decode(b, encoding)
    catch
        # (a text cut in the middle of a character)
        String(Char.(b))
    end
    s = String(copy(b))
    return isvalid(s) ? s : String(Char.(b))
end

# part of a recording, see _nk_blocks()
const _NK_PART = @NamedTuple{
    address::Int64,
    index::Vector{Int64},
    fs::Int64,
    n::Int64,
    start::Union{Nothing, DateTime},
}

"""
    _nk_blocks(b)

Parts of a Nihon Kohden recording (`b`: contents of the `.eeg` file): position of the signals (from 0), indices of the channels (from 0), sampling rate, number of samples and start (`nothing`: unknown).

The device block (position 0) has the number (0x91) and the positions (0x92, every 20 bytes) of the control blocks, which have the number (17) and the positions (18, every 20 bytes) of the data blocks. A data block has the start (20: 6 bytes, BCD), the sampling rate (26), the duration in 0.1 s (28), the number of channels (38), 10 bytes for each channel (39, the first one is its index) and the signals. The signals of EEG-1200A recordings are in extended blocks, see `_nk_ext_blocks()`; these standard blocks contain only one channel.
"""
function _nk_blocks(b::Vector{UInt8})::Vector{_NK_PART}
    parts = _NK_PART[]
    for c = 0:(b[0x91 + 1] - 1)
        ctl = _nk_u32(b, 0x92 + 20 * c)
        ctl == 0 && continue
        for d = 0:(b[ctl + 17 + 1] - 1)
            o = _nk_u32(b, ctl + 18 + 20 * d)
            o == 0 && continue
            ch_n = Int64(b[o + 38 + 1])
            fs = _nk_u16(b, o + 26) & 0x3fff
            push!(
                parts,
                (
                    address = o + 39 + 10 * ch_n,
                    index = Int64[b[o + 39 + 10 * k + 1] for k = 0:(ch_n - 1)],
                    fs = fs,
                    n = _nk_u32(b, o + 28) * fs ÷ 10,
                    start = _nk_start(b[(o + 21):(o + 26)]),
                ),
            )
        end
    end
    if b[1:9] == b"EEG-1200A"
        ext = _nk_ext_blocks(b)
        isempty(ext) || (parts = ext)
    end
    Base.filter!(p -> p.n > 0 && p.fs > 0 && !isempty(p.index), parts)
    # recordings that were not closed properly
    for (k, p) in enumerate(parts)
        n = max(0, (length(b) - p.address) ÷ (2 * (length(p.index) + 1)))
        n < p.n || continue
        _warn("The signals of part $k are incomplete: $n of $(p.n) samples.")
        parts[k] = (; p..., n = n)
    end
    return Base.filter(p -> p.n > 0, parts)
end

"""
    _nk_ext_blocks(b)

Parts of a Nihon Kohden recording stored in extended blocks (EEG-1200A), empty if there are none; see `_nk_blocks()`.

The position of the extended device block is at 0x3EE (0: none). It has the number (17) and the positions (18, every 24 bytes: 64-bit position, 16 bytes of text) of the control blocks, which have the number (17) and the positions (20, every 24 bytes) of the data blocks. A data block has the start (20: `yyyymmddhhmmss`), the sampling rate (40), the duration in 0.1 s (44), the number of channels (68: 16 bits), 10 bytes for each channel (72, the first two are its index) and the signals.
"""
function _nk_ext_blocks(b::Vector{UInt8})::Vector{_NK_PART}
    parts = _NK_PART[]
    ext = _nk_u32(b, 0x3ee)
    ext == 0 && return parts
    ctls = [_ant_uint(b, ext + 18 + 24 * c, 8) for c = 0:(b[ext + 17 + 1] - 1)]
    for ctl in ctls, d = 0:(b[ctl + 17 + 1] - 1)
        o = _ant_uint(b, ctl + 20 + 24 * d, 8)
        ch_n = _nk_u16(b, o + 68)
        fs = _nk_u32(b, o + 40)
        address = o + 72 + 10 * ch_n
        push!(
            parts,
            (
                address = address,
                index = Int64[_nk_u16(b, o + 72 + 10 * k) for k = 0:(ch_n - 1)],
                fs = fs,
                n = _nk_u32(b, o + 44) * fs ÷ 10,
                start = tryparse(
                    DateTime,
                    String(Char.(b[(o + 21):(o + 34)])),
                    dateformat"yyyymmddHHMMSS",
                ),
            ),
        )
    end
    # duration not saved: the signals are at the end of the file
    if !isempty(parts) && parts[end].n == 0
        p = parts[end]
        n = (length(b) - p.address) ÷ (2 * (length(p.index) + 1))
        parts[end] = (; p..., n = max(0, n))
    end
    return parts
end

# start of a data block: year, month, day, hour, minute, second (binary-coded decimals)
function _nk_start(b::Vector{UInt8})::Union{Nothing, DateTime}
    v = [10 * Int64(x >> 4) + Int64(x & 0x0f) for x in b]
    v[1] += v[1] < 70 ? 2000 : 1900
    return isnothing(Dates.validargs(DateTime, v..., 0)) ? DateTime(v...) : nothing
end

function _nk_pauses(parts::Vector{_NK_PART}, starts::Vector{Float64})::DataFrame
    gap = map(2:length(parts)) do k
        p, q = parts[k - 1], parts[k]
        any(isnothing, (p.start, q.start)) && return ""
        s = round(Int64, Dates.value(q.start - p.start) / 1000 - p.n / p.fs)
        return s >= 0 ? "gap: $s s" : ""
    end
    isempty(gap) || _info("$(length(gap)) pause(s) found, marked with boundary markers")
    return _boundary_markers(starts[2:end], Vector{String}(gap))
end

# ------------------------------------------------------------------------------
# channels
# ------------------------------------------------------------------------------

# default labels of the channels: index (from 0) => label
function _nk_default_labels()::Dict{Int64, String}
    l = [
        [
            "Fp1",
            "Fp2",
            "F3",
            "F4",
            "C3",
            "C4",
            "P3",
            "P4",
            "O1",
            "O2",
            "F7",
            "F8",
            "T3",
            "T4",
        ]
        ["T5", "T6", "Fz", "Cz", "Pz", "E", "PG1", "PG2", "A1", "A2", "T1", "T2"]
        ["X$i" for i = 1:11]
        ["NA$i" for i = 1:5]
        ["DC$(lpad(i, 2, '0'))" for i = 1:32]
        ["BN1", "BN2", "Mark1", "Mark2"]
        ["NA$i" for i = 6:27]
        ["X12/BP1", "X13/BP2", "X14/BP3", "X15/BP4"]
        ["X$i" for i = 16:165]
        ["NA28", "Z"]
    ]
    return Dict(k - 1 => v for (k, v) in enumerate(l))
end

# inputs in μV (±3.2 mV); others (DC inputs: 42-73, marks: 76, 77) in mV (±12 V)
_nk_is_micro(i::Int64)::Bool = !(42 <= i <= 73 || i in (76, 77))

function _nk_channel_type(
    i::Int64,
    label::String,
    default::String,
    detect_type::Bool,
)::String
    _nk_is_micro(i) || return "other"
    # ground electrode; auxiliary inputs that were not named; not used
    (i == 19 && label == "E") && return "other"
    (label == default && occursin(r"^(X\d|NA\d|Z$)", label)) && return "other"
    # an input without a label and without a default one
    (isempty(default) && label == "Ch$(i + 1)") && return "other"
    return detect_type ? _set_channel_types([label], "eeg")[1] : "eeg"
end

function _nk_unique(l::Vector{String})::Vector{String}
    seen = Dict{String, Int64}()
    return map(l) do x
        seen[x] = get(seen, x, 0) + 1
        return seen[x] == 1 ? x : "$x #$(seen[x])"
    end
end

# .21e file: labels of the channels (sections ELECTRODE and REFERENCE: `<index>=<label>`) and
# system reference
function _nk_electrodes(
    file_name::String,
    encoding::String,
)::@NamedTuple{
    labels::Dict{Int64, String},
    reference::String,
}
    labels = Dict{Int64, String}()
    reference = ""
    if isempty(file_name)
        _warn("No channel file (.21e) found: default channel labels are used.")
        return (labels = labels, reference = reference)
    end
    section = ""
    for l in split(_nk_text(read(file_name), encoding), r"\r?\n")
        l = strip(l)
        if startswith(l, '[')
            section = l
        elseif section in ("[ELECTRODE]", "[REFERENCE]")
            m = match(r"^(\d+)=(.*)$", l)
            (isnothing(m) || isempty(strip(m[2]))) && continue
            labels[parse(Int64, m[1])] = String(strip(m[2]))
        elseif startswith(l, "SystemReference=")
            r = Base.filter(!isempty, strip.(split(split(l, '='; limit = 2)[2], ',')))
            isempty(r) || (reference = "common ($(join(r, ", ")))")
        end
    end
    return (labels = labels, reference = reference)
end

# ------------------------------------------------------------------------------
# events and patient
# ------------------------------------------------------------------------------

# records (45 bytes) of the block at the position given in the k-th entry (from 0) of a .log file
function _nk_log_block(b::Vector{UInt8}, k::Int64)::Vector{Vector{UInt8}}
    e = 0x92 + 20 * k
    e + 4 <= length(b) || return Vector{UInt8}[]
    o = _nk_u32(b, e)
    0 < o < length(b) - 20 || return Vector{UInt8}[]
    n = min(Int64(b[o + 18 + 1]), (length(b) - o - 20) ÷ 45)
    return [b[(o + 20 + 45 * i + 1):(o + 20 + 45 * (i + 1))] for i = 0:(n - 1)]
end

"""
    _nk_events(f_log, f_cmt, encoding, duration)

Events of a Nihon Kohden recording as markers. A record of the `.log` file has a text (20 bytes), the time in the recording (hhmmss) and the clock time (`(yymmddhhmmss)`); the record of the same number in the corresponding block of additional data (22 blocks further) has the rest of the text and the microseconds. Comments (`P_COMMENT`) have their texts in the `.cmt` file.
"""
function _nk_events(
    f_log::String,
    f_cmt::String,
    encoding::String,
    duration::Float64,
)::DataFrame
    m = _boundary_markers(Float64[], String[])
    b = read(f_log)
    if !_is_nk(b)
        _warn("$f_log is not a Nihon Kohden event file; events not read.")
        return m
    end
    comments = _nk_comments(f_cmt, encoding)
    num(x) = tryparse(Int64, String(x))
    skipped = 0
    n_blocks = Int64(b[0x91 + 1])
    for k = 0:(n_blocks - 1)
        log = _nk_log_block(b, k)
        sub = n_blocks <= 21 ? _nk_log_block(b, k + 22) : Vector{UInt8}[]
        for (i, r) in enumerate(log)
            t = num.((r[21:22], r[23:24], r[25:26]))
            any(isnothing, t) && continue
            text, start = r[1:20], sum(t .* (3600, 60, 1)) + 0.0
            clock = tryparse(
                DateTime,
                "20" * String(Char.(r[28:39])),
                dateformat"yyyymmddHHMMSS",
            )
            if length(sub) == length(log)
                iszero(sub[i][1]) || (text = [text; sub[i][1:20]])
                start += something(num(sub[i][25:30]), 0) / 1.0e6
                isnothing(clock) ||
                    (
                        clock += Millisecond(
                            round(Int64, something(num(sub[i][35:40]), 0) / 1000),
                        )
                    )
            end
            value = String(strip(_nk_text(text, encoding)))
            if value == "P_COMMENT" && !isnothing(clock)
                # times of the comments and of the events may differ by the rounding
                c = findfirst(c -> abs(Dates.value(c.time - clock)) <= 2, comments)
                isnothing(c) || isempty(comments[c].text) || (value = comments[c].text)
            end
            if start > duration
                skipped += 1
                continue
            end
            push!(m, ("annotation", start, 0.0, value, String[]))
        end
    end
    skipped > 0 && _info("$skipped event$(_pl(skipped)) outside the signal skipped")
    return m
end

# comments of a .cmt file: a header (17: its size, 21: number of comments, 37: size of a record),
# records: a number, time (yyyymmddhhmmss and microseconds), 6 numbers, text
function _nk_comments(
    file_name::String,
    encoding::String,
)::Vector{@NamedTuple{
    time::DateTime,
    text::String,
}}
    c = NamedTuple{(:time, :text), Tuple{DateTime, String}}[]
    isempty(file_name) && return c
    b = read(file_name)
    _is_nk(b) || return c
    o = _nk_u32(b, 0x92)
    0 < o <= length(b) - 41 || return c
    n, sz = _nk_u32(b, o + 21), _nk_u32(b, o + 37)
    sz > 48 || return c
    o += _nk_u32(b, o + 17)
    for _ = 1:n
        o + 48 <= length(b) || break
        t = tryparse(
            DateTime,
            String(Char.(b[(o + 5):(o + 18)])),
            dateformat"yyyymmddHHMMSS",
        )
        us = tryparse(Int64, String(Char.(b[(o + 19):(o + 24)])))
        isnothing(t) || isnothing(us) ||
            push!(
                c,
                (
                    time = t + Millisecond(round(Int64, us / 1000)),
                    text = String(
                        strip(_nk_text(b[(o + 49):min(o + sz, length(b))], encoding)),
                    ),
                ),
            )
        o += sz
    end
    return c
end

# patient: identifier and name
function _nk_patient(
    file_name::String,
    encoding::String,
)::@NamedTuple{
    id::String,
    name::String,
}
    isempty(file_name) && return (id = "", name = "")
    b = read(file_name)
    _is_nk(b) && length(b) >= 1602 || return (id = "", name = "")
    return (
        id = String(strip(_nk_text(b[1541:1550], encoding))),
        name = String(strip(_nk_text(b[1583:1602], encoding))),
    )
end
