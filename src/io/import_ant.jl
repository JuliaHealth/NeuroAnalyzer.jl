export import_ant

# ANT Neuro (eego, EEProbe) recordings: .cnt (a RIFF or RF64 container), with optional events and
# impedances (.evt) and pauses of the recording (.seg)

"""
    import_ant(file_name; <keyword arguments>)

Load an ANT Neuro recording (eego, EEProbe; `.cnt`) and return a `NeuroAnalyzer.NEURO` object.

Neuroscan recordings have the same extension, but another format (see `import_cnt()`); `import_recording()` recognizes both.

- signals: compressed 16- and 32-bit integers (without loss), 32-bit (RIFF) and 64-bit (RF64) containers
- reference: the common reference of the channels; channels with another reference are listed in the header notes
- channels: channels with a common reference are EEG, bipolar and auxiliary inputs are of type `other`, unless their labels show another type (see `detect_type`)
- triggers: markers of type `stim`, the value is the code of the trigger
- events of the event file (`.evt`, of the same name, in the same folder): their durations and conditions (extra column `condition` of the markers); events without a code and disconnections of the amplifier are markers of type `annotation`
- impedances of the electrodes (event file; kΩ): the most recent known measurement of each electrode, in `obj.header.recording[:impedance]`
- pauses of the recording: the parts are joined and the joins are marked with markers of type `boundary` (value: duration of the pause, if there is a segment file, `.seg`)

The files do not contain the positions of the electrodes (see `load_locs()`).

Sampling rates that are not integers are converted (see `import_recording()`).

# Arguments

- `file_name::String`: name of the `.cnt` file
- `detect_type::Bool=true`: infer the types of the channels from their labels (e.g. `VEOG` → `eog`); `false`: `eeg` or `other` only
- `clean_labels::Bool=true`: normalize the labels of the channels (see `import_recording()`)
- `line_frequency::Real=50`: power line frequency in Hz (50 or 60; not stored in the file), saved in the header (`obj.header.recording[:line_frequency]`)

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`import_recording()`
"""
function import_ant(
    file_name::String;
    detect_type::Bool = true,
    clean_labels::Bool = true,
    line_frequency::Real = 50,
)::NA.NEURO
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    line_frequency > 0 || throw(ArgumentError("line_frequency must be > 0."))
    _is_ant(file_name) || throw(ArgumentError("$file_name is not an ANT Neuro file."))

    buf = read(file_name)
    chunks = _ant_chunks(buf)
    for c in ("eeph", "raw3/chan", "raw3/ep  ", "raw3/data")
        haskey(chunks, c) || throw(
            ArgumentError(
                "$file_name: chunk \"$c\" is missing (incomplete file or unsupported data).",
            ),
        )
    end
    w = buf[1:4] == b"RF64" ? 8 : 4
    hdr = _ant_sections(buf[chunks["eeph"]])
    info =
        haskey(chunks, "info") ? _ant_sections(buf[chunks["info"]]) :
        Dict{String, Vector{String}}()
    fs = _ant_number(hdr, "Sampling Rate")
    n = round(Int64, _ant_number(hdr, "Samples"))
    ch = _ant_channels(hdr)
    ch_n = length(ch)
    fs > 0 && n > 0 && ch_n > 0 || throw(ArgumentError("$file_name: invalid header."))

    data = try
        _ant_decode(buf, chunks, w, ch_n, n)
    catch err
        err isa BoundsError || rethrow()
        throw(ArgumentError("$file_name: the signal is damaged or incomplete."))
    end

    # channel labels, types and units
    clabels = [c.label for c in ch]
    ch_type = _ant_channel_types(ch, detect_type)
    clean_labels && (clabels = _clean_labels(clabels))
    units, gain = _resolve_units([c.unit for c in ch], ch_type)
    gain .*= [c.gain for c in ch]
    data .*= gain

    # the most common reference, channels with another one
    refs = [c.ref for c in ch if !isempty(c.ref)]
    ref = isempty(refs) ? "" : argmax(r -> count(==(r), refs), unique(refs))
    other_refs = ["$(c.label)-$(c.ref)" for c in ch if !isempty(c.ref) && c.ref != ref]

    # start of the recording: day number (from 1899-12-30) and fraction of a second
    d0 = _ant_number(info, "StartDate")
    t0 = d0 > 0 ? (d0, _ant_number(info, "StartFraction")) : nothing
    start =
        d0 > 0 ?
        DateTime(1899, 12, 30) + Millisecond(round(Int64, 1000 * _ant_seconds(t0...))) :
        nothing

    # parts of the recording, events, impedances
    trg =
        haskey(chunks, "evt ") ? _ant_triggers(buf[chunks["evt "]], w) :
        Tuple{Int64, String}[]
    parts = _ant_parts(file_name, trg, t0, n, fs)
    evt = _ant_events(file_name)
    markers = _ant_markers(trg, evt, parts, t0, n, fs)
    imp = _ant_impedance(evt, ch_n)

    # integer sampling rate; the markers stay at their samples
    data, sampling_rate = _integer_rate(data, fs; nearest = findall(==("mrk"), ch_type))
    if sampling_rate != fs
        k = size(data, 2) / n * fs / sampling_rate
        markers[!, :start] .*= k
        markers[!, :length] .*= k
    end

    txt(k) = strip(join(get(info, k, String[]), " "))
    names = split(txt("SubjectName"))
    s = _create_subject(;
        id = String(txt("SubjectID")),
        first_name = length(names) > 1 ? String(names[1]) : "",
        middle_name = String(join(names[2:(end - 1)], " ")),
        last_name = isempty(names) ? "" : String(names[end]),
        head_circumference = -1, nasion_inion = -1, tragus_tragus = -1,
        handedness = get(Dict("L" => "left", "R" => "right"), txt("SubjectHandedness"), ""),
        weight = -1, height = -1,
    )
    r = _create_recording_eeg(;
        data_type = "eeg",
        file_name = file_name,
        file_type = "ANT",
        recording = "",
        recording_date = isnothing(start) ? "" : Dates.format(start, "yyyy-mm-dd"),
        recording_time = isnothing(start) ? "" : Dates.format(start, "HH:MM:SS"),
        channel_type = ch_type,
        channel_order = _sort_channels(ch_type),
        reference = isempty(ref) ? "" : "common ($ref)",
        clabels = clabels,
        transducers = repeat([""], ch_n),
        units = units,
        prefiltering = repeat([""], ch_n),
        line_frequency = line_frequency,
        sampling_rate = sampling_rate,
        gain = gain,
        bad_channels = zeros(Bool, ch_n),
        impedance = imp,
    )
    notes = _header_notes(
        "Amplifier" => strip(txt("MachineMake") * " " * txt("MachineModel")),
        "Channels with another reference" => join(other_refs, ", "),
        "Comments" => replace(txt("Comment"), r"\s+" => " "),
    )
    obj = NA.NEURO(
        _create_header(; subject = s, recording = r, notes = notes),
        String[],
        markers,
        _initialize_locs(),
        _time_axis(size(data, 2), sampling_rate),
        _time_axis(size(data, 2), sampling_rate),
        data,
    )
    _initialize_locs!(obj)
    _imported(obj)
    return obj
end

# is it an ANT Neuro file (a RIFF or RF64 container of the form `CNT `)?
_is_ant(file_name::String)::Bool = _is_ant(open(io -> read(io, 16), file_name))
_is_ant(b::Vector{UInt8})::Bool =
    length(b) >= 16 &&
    (
        (b[1:4] == b"RIFF" && b[9:12] == b"CNT ") ||
        (b[1:4] == b"RF64" && b[13:16] == b"CNT ")
    )

# ------------------------------------------------------------------------------
# container and header
# ------------------------------------------------------------------------------

# byte ranges of the chunks of a container; chunks of a list: "<list>/<chunk>"
function _ant_chunks(buf::Vector{UInt8})::Dict{String, UnitRange{Int64}}
    chunks = Dict{String, UnitRange{Int64}}()
    # chunk sizes: 32 bits (RIFF) or 64 bits (RF64)
    w = buf[1:4] == b"RF64" ? 8 : 4
    function walk(o, stop, prefix)
        while o + 4 + w <= stop
            id = String(buf[(o + 1):(o + 4)])
            sz = _ant_uint(buf, o + 4, w)
            from = o + 4 + w
            # (a recording that was not closed properly may have wrong sizes)
            to = 0 <= sz <= stop - from ? from + sz : stop
            if id == "LIST" && to - from >= 4
                walk(from + 4, to, String(buf[(from + 1):(from + 4)]) * "/")
            else
                get!(chunks, prefix * id, (from + 1):to)
            end
            # chunks start at even positions
            o = to + isodd(to - from)
        end
        return nothing
    end
    walk(8 + w, length(buf), "")
    return chunks
end

# little-endian unsigned integer of `w` bytes at the position `o` (from 0)
_ant_uint(b::AbstractVector{UInt8}, o::Int64, w::Int64)::Int64 =
    reduce(|, Int64(b[o + k]) << (8 * (k - 1)) for k = 1:w)

# sections of a text chunk: `[name]` followed by lines
function _ant_sections(b::Vector{UInt8})::Dict{String, Vector{String}}
    s = String(copy(b))
    isvalid(s) || (s = String(Char.(b)))
    d = Dict{String, Vector{String}}()
    name = ""
    for l in split(replace(s, '\0' => ""), r"\r?\n")
        m = match(r"^\[([A-Za-z ]+)\]\s*$", l)
        if !isnothing(m)
            name = String(m[1])
            d[name] = String[]
        elseif !isempty(name) && !isempty(strip(l))
            push!(d[name], String(strip(l)))
        end
    end
    return d
end

function _ant_number(d::Dict{String, Vector{String}}, k::String)::Float64
    v = get(d, k, String[])
    return isempty(v) ? 0.0 : something(tryparse(Float64, v[1]), 0.0)
end

# channel of the header
const _ANT_CHANNEL = @NamedTuple{
    label::String,
    gain::Float64,
    unit::String,
    ref::String,
}

# channels: `<label> <gain> <resolution> <unit> REF:<reference>`
function _ant_channels(hdr::Dict{String, Vector{String}})::Vector{_ANT_CHANNEL}
    ch = _ANT_CHANNEL[]
    for l in get(hdr, "Basic Channel Data", String[])
        startswith(l, ';') && continue
        m = match(r"^(.+?)\s+([-+.\deE]+)\s+([-+.\deE]+)\s+(\S+)(.*)$", l)
        isnothing(m) && throw(ArgumentError("Invalid channel in the header: $l"))
        ref = match(r"REF:(\S+)", m[5])
        push!(
            ch,
            (
                label = String(m[1]),
                gain = parse(Float64, m[2]) * parse(Float64, m[3]),
                unit = String(m[4]),
                ref = isnothing(ref) ? "" : String(ref[1]),
            ),
        )
    end
    return ch
end

# channels with a common reference: EEG, others (bipolar and auxiliary inputs): other; the labels
# may show another type (EOG, ECG, …), but electrodes of some caps have names like RR1 or LM
function _ant_channel_types(ch::Vector{_ANT_CHANNEL}, detect_type::Bool)::Vector{String}
    has_ref = any(c -> !isempty(c.ref), ch)
    default = [has_ref && isempty(c.ref) ? "other" : "eeg" for c in ch]
    detect_type || return default
    t = _set_channel_types([c.label for c in ch], "eeg")
    return [x in ("eeg", "other") ? d : x for (x, d) in zip(t, default)]
end

# ------------------------------------------------------------------------------
# signal
# ------------------------------------------------------------------------------

# `n` (≤ 32) bits at the bit position `p` (from 0), the most significant first
@inline function _ant_bits(b::AbstractVector{UInt8}, p::Int64, n::Int64)::Int64
    o = p >> 3
    x =
        UInt64(b[o + 1]) << 32 | UInt64(b[o + 2]) << 24 | UInt64(b[o + 3]) << 16 |
        UInt64(b[o + 4]) << 8 | UInt64(b[o + 5])
    return (x << (24 + (p & 7))) >> (64 - n) % Int64
end

# as above, a signed integer
@inline function _ant_sbits(b::AbstractVector{UInt8}, p::Int64, n::Int64)::Int64
    v = _ant_bits(b, p, n)
    return n > 0 && (v >> (n - 1)) == 1 ? v - (1 << n) : v
end

"""
    _ant_decode(buf, chunks, w, ch_n, n)

Signal (channels × samples × 1, not scaled) of an ANT Neuro file.

The signal is divided into epochs of the same length (chunk `ep  `: the length, then the positions of the epochs in the chunk `data`); an epoch has one block for each channel, in the order of the chunk `chan`. A block starts with the method (4 bits; bit 4: 32-bit values, otherwise 16-bit). Method 0: the values are not compressed. Other methods: the number of bits of the residuals and of the exceptions (6 bits each, 16-bit values: 4 bits), the first value and the residuals of the prediction; the lowest negative residual means that an exception (a residual with more bits) follows. Predictions: 1: the previous value, 2: linear extrapolation of the two previous values, 3: the previous value and the change of the previous channel.
"""
function _ant_decode(
    buf::Vector{UInt8},
    chunks::Dict{String, UnitRange{Int64}},
    w::Int64,
    ch_n::Int64,
    n::Int64,
)::Array{Float64, 3}
    seq = [
        _ant_uint(buf, o, 2) + 1 for
        o in range(first(chunks["raw3/chan"]) - 1; step = 2, length = ch_n)
    ]
    isperm(seq) || throw(ArgumentError("Invalid order of the channels in the file."))
    r = chunks["raw3/ep  "]
    ep = [
        _ant_uint(buf, o, w) for o in range(first(r) - 1; step = w, length = length(r) ÷ w)
    ]
    len, offs = ep[1], ep[2:end]
    len > 0 && length(offs) == cld(n, len) ||
        throw(
            ArgumentError(
                "The signal is incomplete: $(length(offs)) block(s) of $len samples, $n samples expected.",
            ),
        )
    # (bits are read 5 bytes at a time)
    raw = [@view(buf[chunks["raw3/data"]]); zeros(UInt8, 5)]
    stops = [offs[2:end]; length(raw) - 5]
    data = zeros(ch_n, n, 1)
    ok = fill(true, length(offs))
    Threads.@threads for e in eachindex(offs)
        from = (e - 1) * len
        k = min(len, n - from)
        x, y = zeros(Int64, k), zeros(Int64, k)
        p = 8 * offs[e]
        for c in seq
            p = p < 8 * stops[e] ? _ant_block!(x, y, raw, p) : typemax(Int64)
            p > 8 * stops[e] && (ok[e] = false; break)
            data[c, (from + 1):(from + k), 1] = x
            x, y = y, x
        end
    end
    all(ok) || throw(ArgumentError("The signal of the file is damaged."))
    return data
end

# decode a block at the bit position `p` into `x` (`y`: values of the previous channel);
# returns the position of the next block
function _ant_block!(x::Vector{Int64}, y::Vector{Int64}, b::Vector{UInt8}, p::Int64)::Int64
    method = _ant_bits(b, p, 4)
    bits, nw = method & 8 == 0 ? (16, 4) : (32, 6)
    method &= 7
    method > 3 && return typemax(Int64)
    if method == 0
        # the values start at the next byte
        p += 8
        for i in eachindex(x)
            x[i] = _ant_sbits(b, p, bits)
            p += bits
        end
        return p
    end
    nb = _ant_bits(b, p + 4, nw)
    nx = _ant_bits(b, p + 4 + nw, nw)
    # 4 bits: 0 means 16
    nw == 4 && (nb = nb == 0 ? 16 : nb; nx = nx == 0 ? 16 : nx)
    (nb == 0 || max(nb, nx) > 32) && return typemax(Int64)
    p += 4 + 2 * nw
    x[1] = _ant_sbits(b, p, bits)
    p += bits
    lowest = -(1 << (nb - 1))
    for i = 2:length(x)
        v = _ant_sbits(b, p, nb)
        p += nb
        if v == lowest && nx != nb
            v = _ant_sbits(b, p, nx)
            p += nx
        end
        x[i] =
            v + (
                method == 1 || (method == 2 && i == 2) ? x[i - 1] :
                method == 2 ? 2 * x[i - 1] - x[i - 2] : x[i - 1] + y[i] - y[i - 1]
            )
    end
    # blocks start at whole bytes
    return 8 * cld(p, 8)
end

# ------------------------------------------------------------------------------
# events
# ------------------------------------------------------------------------------

# time in s of a day number and a fraction of a second (the days are precise to a second)
_ant_seconds(day::Float64, fraction::Float64)::Float64 = round(day * 86400) + fraction

# triggers of the chunk `evt `: sample (from 0) and code (8 characters); "__": start of a new part
# of the recording
function _ant_triggers(b::Vector{UInt8}, w::Int64)::Vector{Tuple{Int64, String}}
    return [
        (
            _ant_uint(b, o, w),
            String(strip(replace(String(Char.(b[(o + w + 1):(o + w + 8)])), '\0' => ' '))),
        )
        for o in range(0; step = w + 8, length = length(b) ÷ (w + 8))
    ]
end

# parts of the recording (between pauses): first sample (from 0) and start (s from the start of
# the recording; NaN: unknown)
function _ant_parts(
    file_name::String,
    trg::Vector{Tuple{Int64, String}},
    t0::Union{Nothing, Tuple{Float64, Float64}},
    n::Int64,
    fs::Float64,
)::Vector{Tuple{Int64, Float64}}
    f = _companion_file(file_name, ".seg")
    if !isempty(f) && !isnothing(t0)
        # start (day, fraction of a second) and number of samples of all parts but the first
        seg = [tryparse.(Float64, split(l)) for l in eachline(f) if !occursin("=", l)]
        seg = [Float64.(s) for s in seg if length(s) == 3 && !any(isnothing, s)]
        smp = n .- reverse(cumsum(reverse([round(Int64, s[3]) for s in seg])))
        t = [_ant_seconds(s[1], s[2]) - _ant_seconds(t0...) for s in seg]
        k = findall(>(0), smp)
        issorted([0; t[k]]) && return [(0, 0.0); collect(zip(smp[k], t[k]))]
        _warn("The segment file ($f) does not match the recording; ignored.")
    end
    return [(0, 0.0); [(s, NaN) for (s, c) in trg if c == "__" && 0 < s < n]]
end

# event of the event file, see _ant_events()
const _ANT_EVENT = @NamedTuple{
    day::Float64,
    fraction::Float64,
    duration::Float64,
    code::String,
    text::String,
    impedance::Vector{Float64},
}

# codes of disconnections of the amplifier
const _ANT_AMP = Dict("9001" => "Amplifier disconnected", "9002" => "Amplifier reconnected")

function _ant_markers(
    trg::Vector{Tuple{Int64, String}},
    evt::Vector{_ANT_EVENT},
    parts::Vector{Tuple{Int64, Float64}},
    t0::Union{Nothing, Tuple{Float64, Float64}},
    n::Int64,
    fs::Float64,
)::DataFrame
    # sample, length (s), code, condition
    ev = [(Float64(s), 0.0, c, "") for (s, c) in trg if c != "__" && s < n]
    skipped = 0
    for e in evt
        (isempty(e.impedance) && !isnothing(t0)) || continue
        t = _ant_seconds(e.day, e.fraction) - _ant_seconds(t0...)
        # samples are not stored during the pauses
        k = something(findlast(p -> p[2] <= t + 0.5 / fs, parts), 1)
        stop = k < length(parts) ? parts[k + 1][1] : n
        s = parts[k][1] + (t - parts[k][2]) * fs
        if s < -0.5 || (k == length(parts) && s >= n)
            skipped += 1
            continue
        end
        # samples of the event file are counted from 1 (an event at the start of a part: from 0)
        s = clamp(round(s) - 1, parts[k][1], stop)
        # the same event may also be a trigger of the signal file
        i = findfirst(x -> x[3] == e.code && abs(x[1] - s) <= 2 && isempty(x[4]), ev)
        if isempty(e.code) || isnothing(i)
            push!(ev, (s, e.duration, e.code, e.text))
        else
            ev[i] = (ev[i][1], e.duration, e.code, e.text)
        end
    end
    skipped > 0 && _info("$skipped event$(_pl(skipped)) outside the signal skipped")
    any(p -> isnan(p[2]), parts) && any(e -> isempty(e.impedance), evt) &&
        _warn(
            "The recording has pauses of unknown duration (there is no .seg file): times of the events of the .evt file may be wrong.",
        )

    m = DataFrame(
        :type => String[], :start => Float64[], :length => Float64[],
        :value => String[],
        :channel => Vector{String}[], :condition => String[],
    )
    for (s, len, code, text) in ev
        amp = haskey(_ANT_AMP, code)
        type = isempty(code) || amp ? "annotation" : "stim"
        value = amp ? _ANT_AMP[code] : isempty(code) ? text : code
        push!(m, (type, s / fs, len, value, String[], type == "stim" ? text : ""))
    end
    b = parts[2:end]
    gap = [
        isnan(p[2]) ? "" : "gap: $(round(p[2] - q[2] - (p[1] - q[1]) / fs; digits = 3)) s" for
        (q, p) in zip(parts, b)
    ]
    length(b) > 0 && _info("$(length(b)) pause(s) found, marked with boundary markers")
    bm = _boundary_markers([p[1] / fs for p in b], gap)
    bm[!, :condition] .= ""
    append!(m, bm)
    all(isempty, m.condition) && DataFrames.select!(m, DataFrames.Not(:condition))
    return sort!(m, :start)
end

"""
    _ant_events(file_name)

Events of the event file (`.evt`) of an ANT Neuro recording: day number and fraction of a second of the event, duration (s), code (`EventCode`), text (condition or description) and impedances (kΩ, `NaN`: unknown; empty: another event).

The file is a sequence of objects: the marker 0xFFFFFFFF and the name of the class (`class dc…_c`), followed by its fields. All events start with the same fields; fields added by some classes are not needed and are skipped (up to the next object).
"""
function _ant_events(file_name::String)::Vector{_ANT_EVENT}
    ev = _ANT_EVENT[]
    f = _companion_file(file_name, ".evt")
    isempty(f) && return ev
    b = read(f)
    o = Ref(0)
    num(T) = (
        v = ltoh(only(reinterpret(T, b[(o[] + 1):(o[] + sizeof(T))])));
        o[] += sizeof(T);
        v
    )
    function str()
        # length: 1 byte, or 0xFF and 2 bytes
        k = Int64(num(UInt8))
        k == 0xff && (k = Int64(num(UInt16)))
        o[] += k
        return String(Char.(b[(o[] - k + 1):o[]]))
    end
    # value of the given type (Windows VARIANT): numbers, text or an array of numbers
    function variant()
        t = num(UInt16)
        num_types = Dict(2 => Int16, 3 => Int32, 4 => Float32, 5 => Float64, 11 => Int16)
        haskey(num_types, t) && return num(num_types[t])
        if t == 8
            k = Int64(num(UInt32))
            o[] += k
            return transcode(
                String,
                collect(ltoh.(reinterpret(UInt16, b[(o[] - k + 1):o[]]))),
            )
        elseif t == 0x200c
            T = num_types[num(UInt16)]
            num(UInt32)
            return [num(T) for _ = 1:num(UInt32)]
        end
        return throw(ArgumentError("Unknown type of value: $t"))
    end
    heads = [
        k for k = 1:(length(b) - 13) if
        b[k] == 0xff && b[k + 1] == 0xff && b[k + 2] == 0xff && b[k + 3] == 0xff &&
            @view(b[(k + 5):(k + 12)]) == b"class dc"
    ]
    failed = 0
    for h in heads
        o[] = h + 3
        cls = str()
        cls == "class dcEventsLibrary_c" && continue
        try
            # identifier, GUID, a field that is always 0; name of the event, name given by the user
            o[] += 4 + 16 + 4
            str()
            str()
            # type, state, original or not
            o[] += 4 + 4 + 1
            duration, _, day, fraction = (num(Float64) for _ = 1:4)
            code, text, imp = "", "", Float64[]
            for _ = 1:num(Int32)
                k, v = str(), variant()
                str()
                k == "EventCode" && (code = string(v))
                k == "Condition" && (text = string(strip(v)))
                # 2147483.75 (2³¹ / 1000): not measured
                k == "Impedance" && v isa Vector &&
                    (imp = [0 <= x < 2.0e6 ? Float64(x) : NaN for x in v])
            end
            if cls == "class dcEventMarker_c" && isempty(imp)
                # channels, description
                str()
                str()
                isempty(text) && (text = strip(str()))
            end
            push!(ev, (day, fraction, duration, code, text, imp))
        catch err
            err isa Union{BoundsError, ArgumentError, KeyError} || rethrow()
            failed += 1
        end
    end
    failed > 0 && _warn("$failed event(s) of $f could not be read.")
    return ev
end

# most recent known impedance of each channel
function _ant_impedance(evt::Vector{_ANT_EVENT}, ch_n::Int64)::Vector{Float64}
    imp = fill(NaN, ch_n)
    for e in sort(evt; by = e -> _ant_seconds(e.day, e.fraction))
        for (k, v) in enumerate(e.impedance)
            k <= ch_n && !isnan(v) && (imp[k] = v)
        end
    end
    return imp
end
