"""
    _beep()

Play the NeuroAnalyzer notification sound and wait until it ends. If it cannot be played, a warning is shown: a recording must not be lost because of the sound.
"""
function _beep()::Nothing
    try
        _sound_play(_test_sound_load(joinpath(res_path, "beep.wav"))...)
    catch err
        err isa InterruptException && rethrow()
        _warn("The beep cannot be played: $(sprint(showerror, err))")
    end
    return nothing
end

# phases of a recording shown in the recorder/tester windows (index = phase + 1)
const _REC_STATUS = ("READY TO START", "PREPARING", "RECORDING", "FINISHED", "ERROR")
const _REC_READY = 0
const _REC_PREPARING = 1
const _REC_RECORDING = 2
const _REC_FINISHED = 3
const _REC_ERROR = 4

# gray out a Makie button (in every state: normal, hovered, pressed); clicks still have to be
# ignored by the caller
function _button_disable!(bt::GLMakie.Button)::Nothing
    for a in (:labelcolor, :labelcolor_hover, :labelcolor_active)
        getproperty(bt, a)[] = GLMakie.to_color(:gray60)
    end
    for a in (:buttoncolor, :buttoncolor_hover, :buttoncolor_active)
        getproperty(bt, a)[] = GLMakie.to_color(:gray94)
    end
    return nothing
end

# ------------------------------------------------------------------------------
# recorder(): acquisition and the file written during the recording
#
# The acquisition task only takes samples from the source and puts them in the memory, another task
# writes them to the file. Neither of them may use functions that wait for the event loop of Julia
# (sleep(), @threadcall): it runs on the main thread, which is blocked during a test
# (test_window()), and they would stop.
#
# file (.rec), little-endian: "NARECORD", length of the header in bytes (Int64), header (TOML text
# padded with new lines), then for each sample its arrival time and the values of the channels
# (Float64); markers: <name>_markers.csv (time, type, value)
# ------------------------------------------------------------------------------

const _REC_MAGIC = "NARECORD"
const _REC_FORMAT_VERSION = 1
# samples are written to the file every ... s
const _REC_WRITE_INTERVAL = 0.5
# length of the signal kept in the memory for the plot, s, and its largest number of values
const _REC_BUFFER = 60
const _REC_BUFFER_MAX = 2^25
# shortest interruption of the signal that is marked, s
const _REC_GAP = 0.05

# recordings that are running: markers of the tester are added to them
const _RECORDERS = RECORDER[]
const _RECORDERS_LOCK = ReentrantLock()

# folder of the recordings without file_name
_rec_dir()::String = joinpath(homedir(), "NeuroAnalyzer", "recordings")

_rec_markers_file(file_raw::String)::String = splitext(file_raw)[1] * "_markers.csv"

# new recording, not started yet
function _recorder(
    source::Function;
    fs::Int64,
    nch::Int64,
    label::Vector{String} = ["ch$i" for i = 1:nch],
    type::Union{String, Vector{String}} = "other",
    unit::Union{Nothing, String, Vector{String}} = nothing,
    data_type::String = "sensors",
    duration::Real = 0,
    file_name::String = "",
    overwrite::Bool = false,
    beep::Bool = false,
    prepare::Function = _nill,
    close::Function = _nill,
)::RECORDER
    # validate: nothing may fail when the recording is converted at its end
    fs > 0 || throw(ArgumentError("fs must be > 0."))
    nch > 0 || throw(ArgumentError("nch must be > 0."))
    duration >= 0 && isfinite(duration) || throw(ArgumentError("duration must be ≥ 0."))
    type = type isa String ? fill(lowercase(type), nch) : lowercase.(type)
    unit =
        isnothing(unit) ? _ch_units.(type) : unit isa String ? fill(unit, nch) : copy(unit)
    for (name, v) in (("label", label), ("type", type), ("unit", unit))
        length(v) == nch ||
            throw(ArgumentError("$name must have $nch value(s), one per channel."))
    end
    any(isempty, label) && throw(ArgumentError("label must not be empty."))
    allunique(label) || throw(ArgumentError("Labels of the channels must be unique."))
    for t in type
        t != "all" && t in _CHANNEL_TYPES ||
            throw(ArgumentError("Unknown channel type \"$t\"."))
    end
    _check_var(data_type, _DATA_TYPES, "data_type")
    if file_name != ""
        file_name = abspath(file_name)
        lowercase(splitext(file_name)[2]) == ".hdf" ||
            throw(ArgumentError("file_name must have the extension .hdf."))
        isdir(dirname(file_name)) ||
            throw(ArgumentError("Folder $(dirname(file_name)) does not exist."))
        isfile(file_name) && !overwrite &&
            throw(
                ArgumentError(
                    "File $file_name already exists; use overwrite=true to overwrite.",
                ),
            )
        # never overwritten: it may be the only copy of a recording
        raw = splitext(file_name)[1] * ".rec"
        isfile(raw) && throw(
            ArgumentError(
                "$raw is an unfinished recording: convert it with recover_recording() or delete it.",
            ),
        )
    end

    n_max = duration == 0 ? 0 : max(1, round(Int64, duration * fs))
    n = clamp(_REC_BUFFER * fs, 1, max(fs, _REC_BUFFER_MAX ÷ (nch + 1)))
    return RECORDER(
        fs, copy(label), type, unit, data_type, source, prepare, close, beep, n_max,
        file_name, "",
        "", 0, _REC_READY, false, 0, zeros(nch + 1, n), Float64[],
        @NamedTuple{time::Float64, type::String, value::String}[], (0, 0), ReentrantLock(),
        Threads.Event(true), nothing, nothing, nothing, false,
    )
end

# time since the start of the recording, s
_rec_time(r::RECORDER)::Float64 = (time_ns() - r.t0) / 1e9

# --- acquisition ---

# add samples that arrived at the time `t`: a value (one channel), one sample (a vector) or several
# samples (channels × samples)
function _rec_add!(r::RECORDER, x::AbstractVecOrMat{<:Real}, t::Float64)::Nothing
    size(x, 1) == length(r.label) || throw(
        ArgumentError(
            "The source returned $(size(x, 1)) value(s) per sample, the recording has $(length(r.label)) channel(s).",
        ),
    )
    m = size(x, 2)
    Base.@lock r.lock begin
        n = @atomic r.n
        for j = 1:(r.n_max > 0 ? min(m, r.n_max - n) : m)
            # the last one has just arrived
            tj = t - (m - j) / r.fs
            n += 1
            k = mod1(n, size(r.buffer, 2))
            r.buffer[1, k] = tj
            push!(r.pending, tj)
            for c in axes(x, 1)
                v = Float64(x[c, j])
                r.buffer[c + 1, k] = v
                push!(r.pending, v)
            end
        end
        @atomic r.n = n
    end
    return nothing
end
_rec_add!(r::RECORDER, x::Real, t::Float64)::Nothing = _rec_add!(r, [x], t)
_rec_add!(::RECORDER, x, ::Float64) = throw(
    ArgumentError("The source must return numbers or nothing, not $(typeof(x))."),
)

function _rec_marker!(
    r::RECORDER,
    type::String,
    value::String,
    t::Float64 = _rec_time(r),
)::Nothing
    lock(() -> push!(r.markers, (time = t, type = type, value = value)), r.lock)
    return nothing
end

# discard the samples that arrived during the beep
function _rec_discard(r::RECORDER)::Nothing
    t = time()
    # at most 1 s: a source that waits for new samples never returns nothing
    while !(@atomic r.stop) && time() - t < 1 && !isnothing(r.source())
    end
    return nothing
end

# compile the source and the storing of its samples without calling them: the first sample and the
# first marker do not wait for the compiler
function _rec_compile(r::RECORDER)::Nothing
    precompile(r.source, ())
    for T in Base.uniontypes(Base.promote_op(r.source))
        T !== Nothing && isconcretetype(T) && precompile(_rec_add!, (RECORDER, T, Float64))
    end
    return nothing
end

# acquisition task
function _rec_run!(r::RECORDER)::Nothing
    try
        _rec_compile(r)
        r.prepare()
        if r.beep
            _beep()
            _rec_discard(r)
        end
        (@atomic r.stop) && return nothing
        _rec_open!(r)
        r.t0 = time_ns()
        r.writer = Threads.@spawn _rec_writer!(r)
        lock(() -> push!(_RECORDERS, r), _RECORDERS_LOCK)
        @atomic r.phase = _REC_RECORDING
        t_write = time_ns()
        while !(@atomic r.stop)
            x = r.source()
            if isnothing(x)
                Libc.systemsleep(0.001)
            else
                _rec_add!(r, x, _rec_time(r))
                r.n_max > 0 && (@atomic r.n) == r.n_max && break
            end
            if time_ns() - t_write > _REC_WRITE_INTERVAL * 1e9
                notify(r.event)
                t_write = time_ns()
            end
            yield()
        end
        is_stopped = @atomic r.stop
        @atomic r.phase = _REC_FINISHED
        notify(r.event)
        r.beep && !is_stopped && _beep()
    catch err
        r.error = err
        @atomic r.phase = _REC_ERROR
        notify(r.event)
    finally
        lock(() -> filter!(x -> x !== r, _RECORDERS), _RECORDERS_LOCK)
    end
    return nothing
end

function _rec_start!(r::RECORDER)::Nothing
    (@atomic r.phase) == _REC_READY && isnothing(r.task) || return nothing
    @atomic r.phase = _REC_PREPARING
    r.task = Threads.@spawn _rec_run!(r)
    return nothing
end

# --- file ---

# append to a file; returns when the data are on the disk. The disk may be slow: garbage collections
# of other threads do not wait for it
function _rec_write(file::String, x::Vector{UInt8})::Bool
    F = Base.Filesystem
    io = F.open(
        file, F.JL_O_WRONLY | F.JL_O_CREAT | F.JL_O_APPEND | F.JL_O_DSYNC, 0o644,
    )
    n = Int32(0)
    try
        GC.@preserve x begin
            h, p, l = io.handle, pointer(x), Csize_t(length(x))
            state = ccall(:jl_gc_safe_enter, Int8, ())
            n = ccall(
                :jl_fs_write,
                Int32,
                (Base.OS_HANDLE, Ptr{UInt8}, Csize_t, Int64),
                h,
                p,
                l,
                -1,
            )
            ccall(:jl_gc_safe_leave, Cvoid, (Int8,), state)
        end
    finally
        close(io)
    end
    # a disk that is full: fewer bytes are written
    return n == length(x)
end

# create the file and write its header
function _rec_open!(r::RECORDER)::Nothing
    now = Dates.now()
    r.date = Dates.format(now, "yyyy-mm-ddTHH:MM:SS")
    if r.file_name != ""
        raw = splitext(r.file_name)[1] * ".rec"
    else
        mkpath(_rec_dir())
        name = r.data_type * "_" * Dates.format(now, "yyyymmddTHHMMSSsss") * ".rec"
        raw = joinpath(_rec_dir(), name)
    end
    isfile(raw) && throw(ArgumentError("File $raw already exists."))
    r.file_raw = raw
    h = sprint() do io
        return TOML.print(io, _rec_header(r))
    end
    h *= "\n"^mod(-ncodeunits(h), 8)
    x = vcat(
        Vector{UInt8}(_REC_MAGIC), reinterpret(UInt8, [Int64(ncodeunits(h))]),
        Vector{UInt8}(h),
    )
    _rec_write(raw, x) ||
        throw(ArgumentError("$raw cannot be written; the disk may be full."))
    write(_rec_markers_file(raw), "time,type,value\n")
    return nothing
end

_rec_header(r::RECORDER)::Dict{String, Any} = Dict{String, Any}(
    "format_version" => _REC_FORMAT_VERSION,
    "neuroanalyzer_version" => string(_VER),
    "date" => r.date,
    "data_type" => r.data_type,
    "sampling_rate" => r.fs,
    "label" => r.label,
    "type" => r.type,
    "unit" => r.unit,
)

# write new samples and markers to the files; false: failed, they stay in the memory
function _rec_flush!(r::RECORDER)::Bool
    x, m = lock(r.lock) do
        y = r.pending
        r.pending = sizehint!(Float64[], length(y))
        return y, r.markers[(r.written[2] + 1):end]
    end
    ok = false
    try
        ok = isempty(x) || _rec_write(r.file_raw, Vector{UInt8}(reinterpret(UInt8, x)))
    catch err
        err isa InterruptException && rethrow()
    end
    if !ok
        lock(() -> prepend!(r.pending, x), r.lock)
        return false
    end
    r.written = (r.written[1] + length(x) ÷ (length(r.label) + 1), r.written[2])
    isempty(m) && return true
    try
        ok = _rec_write(_rec_markers_file(r.file_raw), _test_csv(DataFrame(m), false))
    catch err
        err isa InterruptException && rethrow()
        ok = false
    end
    ok && (r.written = (r.written[1], r.written[2] + length(m)))
    return ok
end

# task that writes the files during the recording
function _rec_writer!(r::RECORDER)::Nothing
    while true
        wait(r.event)
        is_last = (@atomic r.phase) in (_REC_FINISHED, _REC_ERROR)
        if !_rec_flush!(r)
            _warn(
                "The recording cannot be written to $(r.file_raw) (the disk may be full); it continues in the memory.",
            )
            return nothing
        end
        is_last && return nothing
    end
end

# header, arrival times and channels × samples from a file of a recording; `n`: number of samples
# (-1: all complete ones)
function _rec_read(file::String, n::Int64 = -1)::Tuple{Dict{String, Any}, Matrix{Float64}}
    return open(file) do io
        filesize(file) >= 16 && String(read(io, 8)) == _REC_MAGIC ||
            throw(ArgumentError("$file is not a file of a recording."))
        l = read(io, Int64)
        16 + l <= filesize(file) && l > 0 ||
            throw(ArgumentError("$file has no complete header."))
        h = TOML.parse(String(read(io, l)))
        h["format_version"] <= _REC_FORMAT_VERSION || throw(
            ArgumentError(
                "$file was written by a newer version of NeuroAnalyzer ($(h["neuroanalyzer_version"])).",
            ),
        )
        k = length(h["label"]) + 1
        # the last sample may be incomplete
        n < 0 && (n = (filesize(file) - 16 - l) ÷ (8 * k))
        return h, read!(io, Matrix{Float64}(undef, k, n))
    end
end

function _rec_read_markers(
    file_raw::String,
)::Vector{@NamedTuple{time::Float64, type::String, value::String}}
    file = _rec_markers_file(file_raw)
    m = @NamedTuple{time::Float64, type::String, value::String}[]
    isfile(file) || return m
    x = read(file)
    # the last line may be incomplete
    n = something(findlast(==(UInt8('\n')), x), 0)
    n > 0 || return m
    for row in CSV.File(x[1:n]; types = [Float64, String, String], strict = false)
        ismissing(row.time) && continue
        push!(
            m,
            (
                time = row.time,
                type = coalesce(row.type, ""),
                value = coalesce(row.value, ""),
            ),
        )
    end
    return m
end

# --- conversion ---

# interruptions of the signal: numbers of the first samples after them and the numbers of lost samples
# The arrival times are irregular (the devices and the system send the samples in packets), but
# only later than expected, never earlier: after an interruption the smallest delay of 1 s of the
# signal is larger than before it.
function _rec_gaps(
    t::AbstractVector{<:Real},
    fs::Int64,
)::Tuple{Vector{Int64}, Vector{Int64}}
    pos, lost = Int64[], Int64[]
    n = length(t)
    min_gap = max(_REC_GAP, 1.5 / fs)
    delay(i) = t[i] - i / fs
    for i = 2:n
        t[i] - t[i - 1] > 1 / fs + min_gap || continue
        i0 = max(isempty(pos) ? 1 : pos[end], i - fs)
        d = minimum(delay, i:min(n, i + fs)) - minimum(delay, i0:(i - 1))
        d >= min_gap || continue
        push!(pos, i)
        push!(lost, round(Int64, d * fs))
    end
    return pos, lost
end

# position in the signal (s from its first sample) of the time `x`
function _rec_position(
    t::AbstractVector{<:Real},
    fs::Int64,
    gaps::Vector{Int64},
    x::Float64,
)::Float64
    n = length(t)
    i = clamp(searchsortedlast(t, x), 1, n)
    # the part of the signal without interruptions
    k = searchsortedlast(gaps, i)
    i0 = max(k == 0 ? 1 : gaps[k], i - fs)
    i1 = min(k == length(gaps) ? n : gaps[k + 1] - 1, i + fs)
    d = minimum(j -> t[j] - (j - 1) / fs, i0:i1)
    return clamp(x - d, (i0 - 1) / fs, (i1 - 1) / fs)
end

# measured sampling rate; nothing: the recording is too short
function _rec_rate(
    t::AbstractVector{<:Real},
    fs::Int64,
    lost::Int64,
)::Union{Nothing, Float64}
    n = length(t)
    n >= 10 * fs || return nothing
    delay(i) = t[i] - i / fs
    i0, i1 = argmin(delay, 1:fs), argmin(delay, (n - fs + 1):n)
    return (i1 - i0) / (t[i1] - t[i0] - lost / fs)
end

# NEURO object from the header, the arrival times with the signal, and the markers
function _rec_object(
    h::Dict{String, Any},
    x::Matrix{Float64},
    markers::Vector{@NamedTuple{time::Float64, type::String, value::String}},
)::NEURO
    size(x, 2) > 0 || throw(ArgumentError("No samples were recorded."))
    fs = Int64(h["sampling_rate"])
    obj = create_object(; data_type = h["data_type"])
    rec = obj.header.recording
    # append_channel!() needs the sampling rate of the (empty) object
    rec[:sampling_rate] = fs
    _append_channel!(
        obj;
        data = x[2:end, :, :],
        label = String.(h["label"]),
        type = String.(h["type"]),
        unit = String.(h["unit"]),
    )
    obj.time_pts, obj.epoch_time = _get_t(obj)
    date, time = split(h["date"], 'T')
    rec[:recording_date] = String(date)
    rec[:recording_time] = String(time)

    t = @view x[1, :]
    gaps, lost = _rec_gaps(t, fs)
    for i in gaps
        _markers_push!(
            obj.markers,
            (
                type = "boundary",
                start = (i - 1) / fs,
                length = 0.0,
                value = "gap",
                channel = String[],
            ),
        )
    end
    for m in markers
        _markers_push!(
            obj.markers,
            (
                type = m.type, start = _rec_position(t, fs, gaps, m.time), length = 0.0,
                value = m.value, channel = String[],
            ),
        )
    end
    sort!(obj.markers, :start)

    isempty(gaps) || _warn(
        "The signal was interrupted $(length(gaps)) time(s), about $(sum(lost)) sample(s) were lost; the places have markers of the type \"boundary\".",
    )
    rate = _rec_rate(t, fs, sum(lost; init = 0))
    isnothing(rate) || abs(rate / fs - 1) < 0.01 ||
        _warn(
            "The measured sampling rate is $(round(rate; digits = 2)) Hz, not $fs Hz.",
        )
    return obj
end

# --- window ---

# show the window `w` (see _rec_window()) until it is closed; the recording runs in another task
# (GLMakie is not thread-safe). It closes 2 s after the end of the recording
function _rec_show(r::RECORDER, w::NamedTuple, title::String)::Nothing
    screen = GLMakie.Screen(; title = title)
    display(screen, w.fig)
    t_finished = nothing
    while isopen(screen)
        w.refresh!()
        if (@atomic r.phase) == _REC_FINISHED
            isnothing(t_finished) && (t_finished = time())
            time() - t_finished >= 2 && close(screen)
        end
        sleep(0.04)
    end
    return nothing
end

# window with the signal, the status and (`record = true`) a button that starts the recording;
# `col`: column of the figure (the preceding ones are free)
function _rec_window(
    r::RECORDER;
    size::Tuple{Int64, Int64} = (1200, 650),
    record::Bool = false,
    col::Int64 = 1,
    kwargs...,
)::NamedTuple
    fig = GLMakie.Figure(; size = size, figure_padding = (10, 20, 10, 10))
    p = _plot_live!(fig, fig[1, col], r; kwargs...)
    g = fig[2, col] = GLMakie.GridLayout(; tellwidth = false)
    bt_record = record ? GLMakie.Button(g[1, 1]; label = "RECORD", width = 120) : nothing
    lb_status = GLMakie.Label(g[1, record ? 2 : 1], ""; halign = :left)
    record && GLMakie.on(_ -> _rec_start!(r), bt_record.clicks)

    function refresh!()
        phase = @atomic r.phase
        s = "Status: " * _REC_STATUS[phase + 1]
        if phase in (_REC_RECORDING, _REC_FINISHED)
            n = @atomic r.n
            s *= "  $(n ÷ r.fs) s" * (r.n_max > 0 ? " / $(r.n_max ÷ r.fs) s" : "")
        elseif phase == _REC_ERROR
            s *= ": " * first(sprint(showerror, r.error), 100)
        end
        if lb_status.text[] != s
            lb_status.text[] = s
            # RECORD works once: grayed out after it has been pressed
            record && phase != _REC_READY && _button_disable!(bt_record)
        end
        p.refresh!()
        return nothing
    end
    refresh!()
    return (; fig, bt_record, lb_status, p.ax, p.points, p.gain, refresh!)
end
