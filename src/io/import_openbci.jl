export import_openbci

# text files of the OpenBCI GUI: header lines starting with `%`, a line with the names of the columns
# (since version 5) and one line per sample:
# - versions 1-4: index, EXG, accelerometer, [time], [Unix time in ms]
# - versions 5-6: index, EXG, accelerometer, other columns of the board, Unix time in s, [marker],
#   date and time
# The columns, the sample index and the auxiliary columns follow the source code of the OpenBCI GUI
# (DataWriterODF, PacketLossTracker) and of BrainFlow.

"""
    import_openbci(file_name; <keyword arguments>)

Load a recording of the OpenBCI GUI (text file, `OpenBCI-RAW-*.txt`; also saved as `.csv`) and return a `NeuroAnalyzer.NEURO` object.

- boards: Cyton (8 channels), Cyton + Daisy (16 channels) and Ganglion (4 channels); files of all versions of the GUI
- electrodes: channels `EXG 1`, `EXG 2`, … (column `EXG Channel 0`, `EXG Channel 1`, …; their positions are not stored in the file) of type `eeg`, in μV; other signals (EMG, ECG, EOG) have to be marked with `set_channel_type!()`
- accelerometer: channels `Accel X`, `Accel Y` and `Accel Z` of type `accel`, in m/s²; not imported if it was off (only zeros)
- pins of the Cyton board: `D11`, `D12`, `D13`, `D17`, `D18` (digital) or `A5`, `A6`, `A7` (analog) of type `other`, only if the board was in the digital or analog mode
- markers sent to the GUI: markers of type `stim`, the value is the number of the marker
- lost samples (packets that were not received, found from the sample index, and pauses of at least 1 s): the signal is not filled; the joins are marked with markers of type `boundary` (value: duration of the gap)

The signals are not filtered and contain the offset of the electrodes (up to ±187500 μV); remove it before the analysis, e.g. with a high-pass filter.

Auxiliary files of the GUI (`OpenBCI-RAW-Aux-*`), files of BrainFlow (`BrainFlow-RAW_*.csv`) and of the SD card of the board are not supported.

# Arguments

- `file_name::String`: name of the file to load
- `line_frequency::Real=50`: power line frequency in Hz (50 or 60; not stored in the file), saved in the header (`obj.header.recording[:line_frequency]`)

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`import_recording()`, `import_xdf()`

# Examples

```julia
eeg = import_openbci("OpenBCI-RAW-2024-01-31_15-13-49.txt")
```
"""
function import_openbci(file_name::String; line_frequency::Real = 50)::NA.NEURO
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    line_frequency > 0 || throw(ArgumentError("line_frequency must be > 0."))
    _is_openbci(open(io -> read(io, 64), file_name)) ||
        throw(ArgumentError("$file_name is not a recording of the OpenBCI GUI."))

    f = _openbci_read(file_name)
    n = length(f.idx)

    # channels
    clabels = ["EXG $k" for k in axes(f.exg, 1)]
    ch_type = fill("eeg", length(clabels))
    units = fill("μV", length(clabels))
    gain = ones(length(clabels))
    data = f.exg
    acc = _openbci_hold(f.accel)
    if any(!iszero, acc)
        # g → m/s²
        data = vcat(data, acc .* 9.80665)
        append!(clabels, ["Accel X", "Accel Y", "Accel Z"])
        append!(ch_type, fill("accel", 3))
        append!(units, fill("m/s²", 3))
        append!(gain, fill(9.80665, 3))
    end
    pin_labels, pins = _openbci_pins(f.other, f.analog)
    if !isempty(pin_labels)
        data = vcat(data, pins)
        append!(clabels, pin_labels)
        append!(ch_type, fill("other", length(pin_labels)))
        append!(units, fill("", length(pin_labels)))
        append!(gain, ones(length(pin_labels)))
    end
    ch_n = length(clabels)

    # markers sent to the GUI, lost samples
    m = findall(x -> x != 0 && !isnan(x), f.marker)
    markers = DataFrame(
        :type => fill("stim", length(m)),
        :start => (m .- 1) ./ f.fs,
        :length => zeros(length(m)),
        :value => [_code_str(_event_code(f.marker[k])) for k in m],
        :channel => [String[] for _ in m],
    )
    gaps = _openbci_gaps(f.idx, f.time, f.fs, size(f.exg, 1))
    lost = findall(>(0), gaps)
    if !isempty(lost)
        _info(
            "$(length(lost)) gap$(_pl(length(lost))) of the signal (lost samples; " *
            "$(round(sum(gaps); digits = 3)) s), marked with boundary markers",
        )
        append!(
            markers,
            _boundary_markers(
                (lost .- 1) ./ f.fs,
                ["gap: $(round(gaps[k]; digits = 3)) s" for k in lost],
            ),
        )
        sort!(markers, :start)
    end

    data, sampling_rate = _integer_rate(reshape(data, ch_n, n, 1), f.fs)
    start = _openbci_start(f.start, f.time)

    s = _create_subject(;
        id = "", first_name = "", middle_name = "", last_name = "",
        head_circumference = -1, nasion_inion = -1, tragus_tragus = -1,
        handedness = "", weight = -1, height = -1,
    )
    r = _create_recording_eeg(;
        data_type = "eeg",
        file_name = file_name,
        file_type = "OpenBCI",
        recording = "",
        recording_date = start[1],
        recording_time = start[2],
        channel_type = ch_type,
        channel_order = _sort_channels(ch_type),
        reference = "",
        clabels = clabels,
        transducers = repeat([""], ch_n),
        units = units,
        prefiltering = repeat([""], ch_n),
        line_frequency = line_frequency,
        sampling_rate = sampling_rate,
        gain = gain,
        bad_channels = zeros(Bool, ch_n),
    )
    obj = NA.NEURO(
        _create_header(;
            subject = s,
            recording = r,
            notes = _header_notes("Board" => f.board),
        ),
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

# is it a file of the OpenBCI GUI?
_is_openbci(b::Vector{UInt8})::Bool =
    startswith(chopprefix(String(copy(b)), "\ufeff"), "%OpenBCI Raw ")

"""
    _openbci_read(file_name)

Contents of a file of the OpenBCI GUI.

# Returns

- `NamedTuple`:
    - `board::String`: name of the board, `""`: not given
    - `fs::Float64`: sampling rate in Hz
    - `idx::Vector{Float64}`: sample index
    - `exg::Matrix{Float64}`: electrodes × samples, μV
    - `accel::Matrix{Float64}`: accelerometer, 3 × samples (g)
    - `other::Matrix{Float64}`: 7 other columns of the Cyton board × samples (end byte and 6 auxiliary bytes of the packet; 0 × samples: another board or an old file)
    - `analog::Matrix{Float64}`: 3 analog columns of the Cyton board × samples (as above)
    - `time::Vector{Float64}`: Unix time of the samples in s, empty: not given
    - `marker::Vector{Float64}`: numbers of the markers, empty: not given
    - `start::String`: date and time (or time) of the first sample
"""
function _openbci_read(
    file_name::String,
)::@NamedTuple{
    board::String,
    fs::Float64,
    idx::Vector{Float64},
    exg::Matrix{Float64},
    accel::Matrix{Float64},
    other::Matrix{Float64},
    analog::Matrix{Float64},
    time::Vector{Float64},
    marker::Vector{Float64},
    start::String,
}
    l = readlines(file_name)
    l[1] = chopprefix(l[1], "\ufeff")
    k = something(findfirst(x -> !startswith(x, "%"), l), length(l) + 1)
    hdr = join(l[1:(k - 1)], "\n")
    startswith(hdr, "%OpenBCI Raw Aux") && throw(
        ArgumentError(
            "$file_name contains the auxiliary data only; import the file with the EXG data.",
        ),
    )
    field(re) = (x = match(re, hdr); isnothing(x) ? "" : String(strip(x[1])))
    fs = something(tryparse(Float64, field(r"%\s*Sample Rate\s*=\s*([\d.]+)")), 0.0)
    fs > 0 || throw(ArgumentError("$file_name: unknown sampling rate."))
    board = replace(field(r"%\s*Board\s*=\s*(.+)"), r"^OpenBCI_GUI\$" => "")

    # files with the name of the board have a line with the names of the columns
    names = String[]
    if !isempty(board) && k <= length(l)
        startswith(l[k], "Sample Index") && (names = strip.(split(l[k], ',')))
        k += 1
    end
    rows = @view l[k:end]
    isempty(rows) && throw(ArgumentError("$file_name contains no signals."))
    v1 = strip.(split(rows[1], ','))
    w = length(v1)
    isempty(names) || length(names) == w ||
        throw(ArgumentError("$file_name: the number of columns is not constant."))

    # columns
    n = something(tryparse(Int64, field(r"%\s*Number of channels\s*=\s*(\d+)")), 0)
    # (the oldest files do not have the number of channels)
    n == 0 && (n = maximum(x for x in (0, 4, 8, 16) if x < w))
    named(p) = findall(startswith(p), names)
    exg = isempty(names) ? collect(2:(n + 1)) : named("EXG Channel")
    acc = isempty(names) ? collect((n + 2):(n + 4)) : named("Accel Channel")
    length(exg) == n > 0 && maximum(exg) <= w ||
        throw(ArgumentError("$file_name: columns of the electrodes not found."))
    length(acc) == 3 && maximum(acc) <= w || (acc = Int64[])
    # date and time of the sample, Unix time (s or ms), marker between them
    c_text = something(findlast(contains(':'), v1), 0)
    c_time = something(
        findfirst(j -> something(tryparse(Float64, v1[j]), 0.0) > 1.0e9, (n + 2):w),
        0,
    )
    c_time > 0 && (c_time += n + 1)
    c_mrk = c_time > 0 && c_time + 2 == c_text ? c_time + 1 : 0
    # Cyton: 7 other and 3 analog columns after the accelerometer
    cyton = !isempty(acc) && startswith(board, "BoardCyton") && c_time == acc[3] + 11
    oth = cyton ? collect((acc[3] + 1):(acc[3] + 7)) : Int64[]
    ana = cyton ? collect((acc[3] + 8):(acc[3] + 10)) : Int64[]

    cols = [1; exg; acc; oth; ana; c_time; c_mrk]
    Base.filter!(>(0), cols)
    x = Matrix{Float64}(undef, length(cols), length(rows))
    # row of the matrix for each column of the file
    row_of = zeros(Int64, w)
    row_of[cols] = eachindex(cols)
    m = 0
    bad = 0
    for (i, s) in enumerate(rows)
        isempty(strip(s)) && continue
        j = 0
        ok = true
        for t in eachsplit(s, ',')
            j += 1
            j > w && break
            row_of[j] == 0 && continue
            v = tryparse(Float64, t)
            isnothing(v) && (ok = false; break)
            x[row_of[j], m + 1] = v
        end
        if ok && j == w
            m += 1
        else
            # (the last line may be incomplete)
            i == length(rows) || (bad += 1)
        end
    end
    m > 0 || throw(ArgumentError("$file_name contains no signals."))
    bad > 0 && _warn("$bad damaged line$(_pl(bad)) of $file_name skipped.")
    x = x[:, 1:m]
    part(c) = x[row_of[c], :]
    ts = c_time > 0 ? part(c_time) : Float64[]
    # ms → s
    isempty(ts) || ts[1] < 1.0e11 || (ts ./= 1000)
    return (
        board = board, fs = fs, idx = part(1), exg = part(exg),
        accel = part(acc), other = part(oth), analog = part(ana), time = ts,
        marker = c_mrk > 0 ? part(c_mrk) : Float64[],
        start = c_text > 0 ? String(v1[c_text]) : "",
    )
end

# accelerometer: the board sends it with some samples only, the others are 0 in old files; they get
# the previous values, as in the new files
function _openbci_hold(x::Matrix{Float64})::Matrix{Float64}
    y = copy(x)
    for k = 2:size(y, 2)
        all(iszero, @view(y[:, k])) && (y[:, k] = @view(y[:, k - 1]))
    end
    return y
end

"""
    _openbci_pins(other, analog)

Labels and signals of the pins of the Cyton board (see `_openbci_read()`); empty if the board was in the default mode: the packets contain the accelerometer data and these columns have no meaning.

The end byte of the packets is 0xC1 in both the digital and the analog mode. The auxiliary bytes are D11, D12, D13, D17, a byte not used and D18 (0 or 1) in the digital mode and three 16-bit numbers in the analog mode.
"""
function _openbci_pins(
    other::Matrix{Float64},
    analog::Matrix{Float64},
)::Tuple{Vector{String}, Matrix{Float64}}
    size(other, 1) == 7 && any(==(0xc1), @view(other[1, :])) ||
        return String[], zeros(0, size(other, 2))
    on = other[1, :] .== 0xc1
    pins = other[[2, 3, 4, 5, 7], :]
    # samples in another mode
    pins[:, .!on] .= 0
    all(v -> 0 <= v <= 1, pins) && return ["D11", "D12", "D13", "D17", "D18"], pins
    return ["A5", "A6", "A7"], analog .* on'
end

"""
    _openbci_gaps(idx, time, fs, n)

Duration (s) of the gap before each sample; 0: no gap.

Sample index `idx` of the boards: Cyton 0–255; Cyton + Daisy: even numbers 0–254; Ganglion: two samples have the same index, 0–99 or 0–100 (accelerometer on), 100–199 or 101–200 and 0 (accelerometer off). Gaps longer than one cycle of the index are found only from the time of the samples `time` (Unix time in s; may be empty), which is not precise: samples are received in groups.
"""
function _openbci_gaps(
    idx::Vector{Float64},
    time::Vector{Float64},
    fs::Float64,
    n::Int64,
)::Vector{Float64}
    gaps = zeros(length(idx))
    if all(x -> isinteger(x) && 0 <= x <= 255, idx)
        p = Int64.(idx)
        # length of the cycle, step and number of the samples with the same index
        len, step, same = 256, 1, 1
        if n == 4
            same = 2
            len = maximum(p) in (100, 200) ? 101 : 100
            all(x -> x == 0 || 100 <= x <= 200, p) &&
                (p = [x == 0 ? 0 : x - 100 for x in p])
            maximum(p) <= 100 || (len = 0)
        elseif all(iseven, p)
            step = 2
        end
        # samples before the first index 0 may be left from the previous recording
        first_0 = something(findfirst(==(0), p), 1)
        for k = 2:length(p)
            len == 0 && break
            d = mod(p[k] - p[k - 1], len) ÷ step
            d > 1 && k != first_0 && (gaps[k] = (d - 1) * same / fs)
        end
    end
    if !isempty(time)
        for k = 2:length(time)
            t = time[k] - time[k - 1] - 1 / fs
            t >= 1 && (gaps[k] = max(gaps[k], t))
        end
    end
    return gaps
end

# date and time of the recording: local time of the first sample; old files have only the time, the
# date is the one of the Unix time in the same time zone
function _openbci_start(s::String, time::Vector{Float64})::Tuple{String, String}
    m = match(r"^(?:(\d{4}-\d\d-\d\d) )?(\d\d:\d\d:\d\d)", s)
    isnothing(m) && return "", ""
    isnothing(m[1]) || return String(m[1]), String(m[2])
    isempty(time) && return "", String(m[2])
    utc = Dates.unix2datetime(time[1])
    # difference from UTC: from -12 to 12 h
    d = Dates.value(Dates.Time(m[2]) - Dates.Time(utc)) / 3.6e12
    d = mod(d + 12, 24) - 12
    return Dates.format(utc + Dates.Second(round(Int64, 3600 * d)), "yyyy-mm-dd"),
    String(m[2])
end
