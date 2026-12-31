export import_alice4

# Native Alice 4 recordings: the layout of the files was decoded from a recording that was also
# available as an EDF export (the samples are identical). All numbers are little-endian, a file is
# a header with a directory of tables, a table is a set of items of the same size, an item starts
# with its tag (2 bytes) and size (3 bytes).

"""
    import_alice4(file_name; <keyword arguments>)

Load a recording of the Alice 4 Polysomnography System, native or exported to EDF, and return a `NeuroAnalyzer.NEURO` object.

EDF files exported from Alice 4 are non-conforming in two ways, both handled by `import_edf`, to which this function delegates after checking the header:
- The `data_records` header field is always `-1` (unknown); the true record count is inferred from file size.
- Channels may have different sampling rates; they are upsampled to the highest rate using Fourier resampling.

A native recording is a folder of files with the same number:

| file                               | contents                                  |
| ---------------------------------- | ----------------------------------------- |
| `d<number>.001`, `d<number>.002`, … | signals (one file: a part of the recording) |
| `e<number>.rsl`                    | scored events (optional)                  |

- signals: the same values as in the EDF export; channels are upsampled to the highest rate as well. EEG and EOG are in μV, the other channels (including EMG and ECG) are raw values of the converter, as their scale is not stored
- events: markers of type `annotation`, the value is the name of the event (e.g. `"Leg Mvmt"`, `"Arousal"`, `"Obstructive Apnea"`)
- parts that do not follow each other in time (a pause or a missing file) are joined and the joins are marked with markers of type `boundary` (value: duration of the gap)

Sleep stages, trends and calculated parameters (the other `.rsl` files) are not imported.

# Arguments

- `file_name::String`: name of the EDF file, of the folder of a native recording, or of one of its `.001`, …, `.rsl` files
- `detect_type::Bool=true`: infer channel type from channel label (EDF) or from the type of the channel stored in the file (native)
- `clean_labels::Bool=true`: normalize channel labels (see `import_recording()`)
- `line_frequency::Real=50`: power line frequency in Hz (50 or 60; not stored in the file), saved in the header (`obj.header.recording[:line_frequency]`)

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`import_edf()`, `import_recording()`
"""
function import_alice4(
    file_name::String;
    detect_type::Bool = true,
    clean_labels::Bool = true,
    line_frequency::Real = 50,
)::NA.NEURO
    # validate
    (isfile(file_name) || isdir(file_name)) ||
        throw(ArgumentError("File $file_name cannot be loaded."))
    line_frequency > 0 || throw(ArgumentError("line_frequency must be > 0."))

    native = isdir(file_name) ? !isempty(_alice4_files(file_name)) : _is_alice4(file_name)
    native && return _import_alice4_native(
        file_name;
        detect_type = detect_type,
        clean_labels = clean_labels,
        line_frequency = line_frequency,
    )
    isdir(file_name) &&
        throw(ArgumentError("Folder $file_name does not contain an Alice 4 recording."))

    header = open(io -> read(io, 256), file_name)
    length(header) == 256 ||
        throw(ArgumentError("$file_name is not a valid EDF file (header too short)."))

    # bytes 1–8: version; must be 0 for EDF
    tryparse(Int, strip(String(Char.(header[1:8])))) == 0 ||
        throw(ArgumentError("$file_name is not a valid EDF file (version ≠ 0)."))
    # bytes 89–168: local recording identification
    occursin("Alice 4", String(Char.(header[89:168]))) ||
        throw(ArgumentError("$file_name is not a valid Alice 4 EDF file."))

    return import_edf(
        file_name;
        detect_type = detect_type,
        clean_labels = clean_labels,
        line_frequency = line_frequency,
    )
end

# is it a file of a native recording: tag 0x1001, size of the header (137), 0xa5e1
_is_alice4(b::AbstractVector{UInt8})::Bool =
    length(b) >= 137 && b[1:7] == UInt8[0x01, 0x10, 0x89, 0x00, 0x00, 0xe1, 0xa5]
_is_alice4(file_name::String)::Bool = _is_alice4(open(io -> read(io, 137), file_name))

# signal files (d<number>.<part>) of a native recording, given its folder or one of its files, in
# the order of parts
function _alice4_files(file_name::String)::Vector{String}
    dir = isdir(file_name) ? file_name : dirname(abspath(file_name))
    # recording number: as in the file name, whatever its first letter
    m =
        isdir(file_name) ? nothing :
        match(r"^[a-z](\d+)\.(\d{3,}|rsl)$"i, basename(file_name))
    isdir(file_name) || !isnothing(m) || return String[]
    parts = Tuple{String, Int64, String}[]
    for f in readdir(dir)
        p = match(r"^d(\d+)\.(\d{3,})$"i, f)
        isnothing(p) || (!isnothing(m) && p[1] != m[1]) && continue
        isnothing(p) || push!(parts, (p[1], parse(Int64, p[2]), joinpath(dir, f)))
    end
    Base.filter!(p -> isfile(p[3]) && _is_alice4(p[3]), parts)
    n = unique(first.(parts))
    length(n) > 1 && throw(
        ArgumentError(
            "Folder $file_name contains $(length(n)) recordings; use the name of a file of one of them.",
        ),
    )
    return last.(sort!(parts))
end

# tables of a file: tag of the items => items (position from 0, number, size)
function _alice4_tables(
    b::Vector{UInt8},
)::Dict{Int64, NamedTuple{(:at, :n, :size), NTuple{3, Int64}}}
    d = Dict{Int64, NamedTuple{(:at, :n, :size), NTuple{3, Int64}}}()
    for o = 7:19:(137 - 19)
        # an entry: tag 0x1004, size 19, position, number and size of the items, their tag
        b[(o + 1):(o + 2)] == UInt8[0x04, 0x10] || break
        t = (
            at = _ant_uint(b, o + 5, 4),
            n = _ant_uint(b, o + 9, 4),
            size = _ant_uint(b, o + 13, 4),
        )
        t.at + t.n * t.size <= length(b) ||
            (t = (; t..., n = max(0, length(b) - t.at) ÷ max(1, t.size)))
        get!(d, _ant_uint(b, o + 17, 2), t)
    end
    return d
end

_alice4_text(b::AbstractVector{UInt8})::String =
    String(strip(String(Char.(b[1:(something(findfirst(iszero, b), length(b) + 1) - 1)]))))

# channels: label, type, sampling rate, position in an item with 1 s of signals, bits per sample
function _alice4_channels(
    b::Vector{UInt8},
    t::NamedTuple,
)::Vector{
    @NamedTuple{
        label::String,
        type::Int64,
        fs::Int64,
        size::Int64,
        at::Int64,
        bits::Int64,
    },
}
    return map(0:(t.n - 1)) do k
        o = t.at + k * t.size
        return (
            label = _alice4_text(@view(b[(o + 6):(o + 20)])),
            type = Int64(b[o + 21]),
            fs = _ant_uint(b, o + 21, 2),
            size = _ant_uint(b, o + 23, 2),
            at = _ant_uint(b, o + 25, 2),
            bits = Int64(b[o + 30]),
        )
    end
end

# samples of a channel in 1 s: 10 bits (4 samples in 5 bytes, the first bit is the highest one),
# 8 bits, or 4 bits (the higher half of a byte)
function _alice4_samples!(
    x::AbstractVector{Float64},
    b::AbstractVector{UInt8},
    bits::Int64,
)::Nothing
    if bits == 10
        for k in eachindex(x)
            o, s = divrem(10 * (k - 1), 8)
            x[k] = ((Int64(b[o + 1]) << 8 | b[o + 2]) >> (6 - s)) & 0x03ff
        end
    elseif bits == 8
        x .= b
    else
        x .= b .>> 4
    end
    return nothing
end

# types of the channels: code in the file => type (others: respiration, SaO₂, sound, position, …)
const _ALICE4_CHANNEL_TYPE = Dict{Int64, String}(
    0x02 => "eeg", 0x03 => "emg", 0x04 => "eog", 0x05 => "ecg", 0x17 => "emg",
)

function _import_alice4_native(
    file_name::String;
    detect_type::Bool,
    clean_labels::Bool,
    line_frequency::Real,
)::NA.NEURO
    files = _alice4_files(file_name)
    isempty(files) &&
        throw(
            ArgumentError("The signal files (d<number>.001, …) of $file_name are missing."),
        )

    # parts of the recording
    parts = try
        map(files) do f
            b = read(f)
            t = _alice4_tables(b)
            return (
                file = f, buf = b, chs = _alice4_channels(b, t[0x1005]),
                sig = t[0x1006],
                start = _ant_uint(b, 273, 4), n = t[0x1006].n,
            )
        end
    catch err
        err isa Union{BoundsError, KeyError} || rethrow()
        throw(ArgumentError("The signal files of $file_name are damaged or incomplete."))
    end
    Base.filter!(p -> p.n > 0 && !isempty(p.chs), parts)
    isempty(parts) && throw(ArgumentError("$file_name contains no signals."))
    chs = parts[1].chs
    all(p -> p.chs == chs, parts) || throw(
        ArgumentError(
            "The parts of the recording have different channels or sampling rates.",
        ),
    )
    for c in chs
        (c.bits in (4, 8, 10) && c.fs > 0 && c.size == cld(c.fs * max(c.bits, 8), 8)) ||
            throw(
                ArgumentError(
                    "Channel $(c.label): unsupported encoding ($(c.bits) bits, $(c.fs) Hz).",
                ),
            )
        all(p -> 5 + c.at + c.size <= p.sig.size, parts) ||
            throw(ArgumentError("Channel $(c.label): invalid position of the samples."))
    end

    # signals
    ch_n = length(chs)
    n = sum(p.n for p in parts)
    first_s = cumsum([0; [p.n for p in parts[1:(end - 1)]]])
    sig = [zeros(c.fs * n) for c in chs]
    gain = ones(ch_n)
    Threads.@threads for ch = 1:ch_n
        c = chs[ch]
        for (p, s0) in zip(parts, first_s), s = 0:(p.n - 1)
            o = p.sig.at + s * p.sig.size + 5 + c.at
            _alice4_samples!(
                @view(sig[ch][((s0 + s) * c.fs + 1):((s0 + s + 1) * c.fs)]),
                @view(p.buf[(o + 1):(o + c.size)]),
                c.bits,
            )
        end
        # EEG and EOG: ±156.25 μV
        c.type in (0x02, 0x04) &&
            (gain[ch] = _phys_scale!(sig[ch], 0, 2^c.bits - 1, -156.25, 156.25))
    end

    # labels, types and units
    clabels = [c.label for c in chs]
    # (the reference may be a part of the labels, which is removed from the clean labels)
    raw_labels = clabels
    clean_labels && (clabels = _clean_labels(clabels))
    clabels = _nk_unique(clabels)
    ch_type =
        detect_type ? [get(_ALICE4_CHANNEL_TYPE, c.type, "other") for c in chs] :
        repeat(["eeg"], ch_n)
    units, mult = _resolve_units([c.type in (0x02, 0x04) ? "μV" : "" for c in chs], ch_type)
    for ch in findall(!isone, mult)
        sig[ch] .*= mult[ch]
        gain[ch] *= mult[ch]
    end
    data, resampled = _merge_channels(sig)
    fs = maximum(c.fs for c in chs)
    resampled && _info("Channels upsampled to $fs Hz")

    # gaps between the parts, events; times in the files include the gaps
    t0 = parts[1].start
    clock = [p.start - t0 for p in parts]
    gaps = [clock[k] - clock[k - 1] - parts[k - 1].n for k = 2:length(parts)]
    joins = findall(!iszero, gaps)
    isempty(joins) || _info("$(length(joins)) gap(s) found, marked with boundary markers")
    markers = _boundary_markers(
        Float64[first_s[k + 1] for k in joins],
        String[gaps[k] > 0 ? "gap: $(gaps[k]) s" : "" for k in joins],
    )
    f_ev = replace(basename(files[1]), r"^d(\d+)\..*$"i => s"e\1.rsl")
    f_ev = _companion_file(joinpath(dirname(files[1]), f_ev), ".rsl")
    if isempty(f_ev)
        _info("No event file (.rsl) found")
    else
        skipped = 0
        for (t, len, value) in _alice4_events(f_ev)
            k = findlast(<=(t), clock)
            if isnothing(k) || t - clock[k] > parts[k].n
                skipped += 1
                continue
            end
            push!(markers, ("annotation", first_s[k] + t - clock[k], len, value, String[]))
        end
        skipped > 0 && _info("$skipped event$(_pl(skipped)) outside the signal skipped")
        sort!(markers, :start)
    end

    # patient: recording number, name
    t = get(_alice4_tables(parts[1].buf), 0x1002, nothing)
    patient =
        isnothing(t) || t.n == 0 || t.size < 28 ? "" :
        _alice4_text(@view(parts[1].buf[(t.at + 9):(t.at + 28)]))
    s = _create_subject(;
        id = "", first_name = "", middle_name = "", last_name = patient,
        head_circumference = -1, nasion_inion = -1, tragus_tragus = -1,
        handedness = "", weight = -1, height = -1,
    )
    # (local time)
    start = Dates.unix2datetime(t0)
    r = _create_recording_eeg(;
        data_type = "eeg",
        file_name = files[1],
        file_type = "Alice 4",
        recording = String(match(r"^d(\d+)"i, basename(files[1]))[1]),
        recording_date = Dates.format(start, "yyyy-mm-dd"),
        recording_time = Dates.format(start, "HH:MM:SS"),
        channel_type = ch_type,
        channel_order = _sort_channels(ch_type),
        reference = _detect_montage(raw_labels, ch_type, "eeg"),
        clabels = clabels,
        transducers = repeat([""], ch_n),
        units = units,
        prefiltering = repeat([""], ch_n),
        line_frequency = line_frequency,
        sampling_rate = fs,
        gain = gain,
        bad_channels = zeros(Bool, ch_n),
    )
    time_pts = _time_axis(size(data, 2), fs)
    obj = NA.NEURO(
        _create_header(; subject = s, recording = r),
        String[],
        markers,
        _initialize_locs(),
        time_pts,
        copy(time_pts),
        data,
    )
    _initialize_locs!(obj)
    _imported(obj)
    return obj
end

# scored events: start and length (s from the start of the recording), name. Items 0x102b: code (5)
# and name (6, 20 bytes) of a type of events; items 0x100a: code (5), start (7) and length (11) in
# 0.5 s
function _alice4_events(file_name::String)::Vector{Tuple{Float64, Float64, String}}
    b = read(file_name)
    d = _is_alice4(b) ? _alice4_tables(b) : Dict()
    if !haskey(d, 0x100a)
        _warn("$file_name is not an Alice 4 event file; events not read.")
        return Tuple{Float64, Float64, String}[]
    end
    items(tag) =
        haskey(d, tag) ? range(d[tag].at; step = d[tag].size, length = d[tag].n) : (1:0)
    names =
        Dict(b[o + 6] => _alice4_text(@view(b[(o + 7):(o + 26)])) for o in items(0x102b))
    return [
        (
            _ant_uint(b, o + 7, 4) / 2, _ant_uint(b, o + 11, 2) / 2,
            get(names, b[o + 6], "event $(b[o + 6])"),
        ) for o in items(0x100a)
    ]
end
