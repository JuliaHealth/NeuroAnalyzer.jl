# files with the log of a test (see test_window())
#
# The finished rows are added to the files during the test, so that a crash of Julia or a power
# failure loses only the current trial. They are formatted between two flips (about 0.1 ms) and
# written by other threads: the disk may need tens of ms, and no frame waits for it. When the window
# is closed, complete files replace those written during the test.

# longest time between two savings within a trial, s
const _TEST_LOG_INTERVAL = 1.0
# keys held down longer than this do not delay the saving, s
const _TEST_LOG_HELD = 10.0

# file open during the test
mutable struct _TestLogFile
    const name::Symbol                  # field of TESTWINDOW with the table
    const io::Base.Filesystem.File
    n::Int64                            # saved rows
end

mutable struct _TestLog
    const files::Vector{_TestLogFile}
    const tasks::Vector{Task}           # write the last rows, one for each file; false: failed
    time::Float64                       # flip after which the log was saved
    trial::Tuple{String, Int64}         # block and trial at that time
end

# names of the files
function _test_log_files(
    file_name::String,
)::@NamedTuple{
    events::String,
    flips::String,
    keys::String,
    clicks::String,
    sounds::String,
    trials::String,
    info::String,
}
    base = replace(file_name, r"\.csv$"i => "")
    return (
        events = file_name,
        flips  = base * "_flips.csv",
        keys   = base * "_keys.csv",
        clicks = base * "_clicks.csv",
        sounds = base * "_sounds.csv",
        trials = base * "_trials.csv",
        info   = base * "_info.toml",
    )
end

# rows of a table of the log
function _test_log_table(w::TESTWINDOW, name::Symbol, rows::UnitRange{Int64})::DataFrame
    name === :flips &&
        return DataFrame(; flip = rows, time = w.flips[rows], dropped = w.dropped[rows])
    return getfield(w, name)[rows, :]
end

# number of the rows, of `n`, before the first one that waits for the release of a key; `i`: 2: rows
# of keys, 3: rows of trials
function _test_log_held(w::TESTWINDOW, n::Int64, i::Int64)::Int64
    now = _test_time(w)
    for h in w.held
        k = h[i]::Int64
        k > 0 && now - w.keys.time[h[2]]::Float64 < _TEST_LOG_HELD && (n = min(n, k - 1))
    end
    return n
end

# number of the rows that will not change any more
function _test_log_ready(w::TESTWINDOW, name::Symbol)::Int64
    name === :flips && return length(w.flips)
    name === :trials && return _test_log_held(w, get(w.header, :n_finished, 0)::Int64, 3)
    if name === :events
        # the last one may be still on the screen
        n = nrow(w.events)
        return n > 0 && isnan(w.events.duration[n]::Float64) ? n - 1 : n
    elseif name === :clicks
        # the controls are assigned to the clicks before the next flip (test_controls!())
        length(w.flips) < 2 && return 0
        return searchsortedlast(w.clicks.time::Vector{Float64}, w.flips[end - 1])
    elseif name === :sounds
        # those before the first one that is still played
        isnothing(w.audio) && return nrow(w.sounds)
        # the type is given, so that this is compiled in the warm-up, not at the first sound
        a = w.audio::_TestAudio
        n = isempty(a.pending) ? nrow(w.sounds) : a.pending[1].row - 1
        # the trial of a sound requested in advance is not known yet
        return a.next_row > 0 ? min(n, a.next_row - 1) : n
    end
    return _test_log_held(w, nrow(w.keys), 2)
end

# rows as CSV; the default buffer of CSV.jl (4 MB) is too large to be allocated in each trial
function _test_csv(df::DataFrame, header::Bool; bufsize::Int64 = 2^16)::Vector{UInt8}
    io = IOBuffer()
    CSV.write(io, df; append = !header, bufsize = bufsize)
    return take!(io)
end

# write to the disk; run as a task: it waits, but not the test
function _test_log_write(io::Base.Filesystem.File, x::Vector{UInt8})::Bool
    # the function used by Base.write(); a disk that is full: fewer bytes are written
    n = @threadcall(
        :jl_fs_write,
        Int32,
        (Base.OS_HANDLE, Ptr{UInt8}, Csize_t, Int64),
        io.handle, x, length(x), -1,
    )
    return Sys.iswindows() ? n > 0 : n == length(x)
end

# open a new file of the log and write the names of the columns
function _test_log_add!(w::TESTWINDOW, name::Symbol)::Nothing
    isnothing(w.log) && return nothing
    l = w.log::_TestLog
    F = Base.Filesystem
    # DSYNC: a write ends when the data are on the disk, not in the memory of the system
    io = F.open(
        getfield(_test_log_files(w.file_name), name),
        F.JL_O_WRONLY | F.JL_O_CREAT | F.JL_O_TRUNC | F.JL_O_APPEND | F.JL_O_DSYNC,
        0o644,
    )
    push!(l.files, _TestLogFile(name, io, 0))
    write(io, _test_csv(_test_log_table(w, name, 1:0), true))
    return nothing
end

# start new files of the log
function _test_log_open!(w::TESTWINDOW)::Nothing
    w.file_name == "" && return nothing
    _test_log_close!(w)
    foreach(f -> rm(f; force = true), _test_log_files(w.file_name))
    w.log = _TestLog(_TestLogFile[], Task[], 0.0, ("", 0))
    for name in (:events, :flips, :keys, :clicks, :sounds)
        _test_log_add!(w, name)
    end
    return nothing
end

# end the saving during the test
function _test_log_close!(w::TESTWINDOW)::Nothing
    isnothing(w.log) && return nothing
    l = w.log::_TestLog
    w.log = nothing
    try
        foreach(t -> wait(t; throw = false), l.tasks)
    finally
        foreach(f -> close(f.io), l.files)
    end
    return nothing
end

# add the finished rows to the files: after a flip, if a new trial has started or some time has passed
# While the disk is busy, the rows are left for one of the next flips.
function _test_log!(w::TESTWINDOW)::Nothing
    isnothing(w.log) && return nothing
    l = w.log::_TestLog
    try
        if !isempty(l.tasks)
            # let the tasks end if their data are written; does not wait for the disk
            yield()
            all(istaskdone, l.tasks) || return nothing
            all(fetch, l.tasks) || error("the disk may be full")
            empty!(l.tasks)
        end
        trial = (w.block, w.trial)
        t = w.flips[end]
        trial != l.trial || t - l.time >= _TEST_LOG_INTERVAL || return nothing
        for f in l.files
            n = _test_log_ready(w, f.name)
            n > f.n || continue
            x = _test_csv(_test_log_table(w, f.name, (f.n + 1):n), false)
            push!(l.tasks, @async _test_log_write(f.io, x))
            f.n = n
        end
        l.trial = trial
        l.time = t
        isempty(l.tasks) || yield() # start them
    catch err
        err isa InterruptException && rethrow()
        # the test goes on; everything is saved when the window is closed
        _test_log_close!(w)
        _warn(
            "The data cannot be saved during the test ($(sprint(showerror, err))); they will be saved when the window is closed.",
        )
    end
    return nothing
end

# replace a file: the old one is kept until the new one is on the disk
function _test_log_replace(file::String, x::Vector{UInt8})::Nothing
    F = Base.Filesystem
    tmp = file * ".tmp"
    io = F.open(tmp, F.JL_O_WRONLY | F.JL_O_CREAT | F.JL_O_TRUNC | F.JL_O_DSYNC, 0o644)
    try
        write(io, x)
    finally
        close(io)
    end
    # a disk that is full is not always reported as an error
    filesize(tmp) == length(x) || error("File $file cannot be saved.")
    mv(tmp, file; force = true)
    return nothing
end

# save the settings; `interrupted`: value that stays in the file if the program ends without closing
# the window
function _test_log_info(w::TESTWINDOW; interrupted::Bool)::Nothing
    info = Dict{String, Any}(
        string(k) => v for (k, v) in w.header if
                           !(v isa Union{Ptr, Base.Process, _TestPresent})
    )
    info["refresh_rate"] = w.refresh_rate
    info["sync"] = string(w.sync)
    info["aborted"] = w.aborted
    info["interrupted"] = interrupted
    if interrupted
        # not known if the program crashes: count the rows of the file
        delete!(info, "n_finished")
    else
        info["n_flips"] = length(w.flips)
        info["n_dropped"] = sum(w.dropped)
    end
    io = IOBuffer()
    TOML.print(io, info; sorted = true)
    _test_log_replace(_test_log_files(w.file_name).info, take!(io))
    return nothing
end

# save the complete log when the window is closed
function _test_save(w::TESTWINDOW)::Nothing
    _test_log_close!(w)
    f = _test_log_files(w.file_name)
    for name in (:trials, :events, :flips, :keys, :clicks, :sounds)
        n = name === :flips ? length(w.flips) : nrow(getfield(w, name))
        if name in (:clicks, :sounds) && n == 0
            # only if used
            rm(f[name]; force = true)
        elseif name !== :trials || ncol(w.trials) > 0
            _test_log_replace(
                f[name],
                _test_csv(_test_log_table(w, name, 1:n), true; bufsize = 2^22),
            )
        end
    end
    _test_log_info(w; interrupted = false)
    return nothing
end
