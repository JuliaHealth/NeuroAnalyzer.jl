export recorder
export recorder_stop!
export recorder_marker!
export recover_recording

"""
    recorder(f; <keyword arguments>)
    recorder(port_name, parse; <keyword arguments>)
    recorder(g, f; <keyword arguments>)
    recorder(g, port_name, parse; <keyword arguments>)

Record a signal in real time, with a defined sampling rate and number of channels, from any device.

**Work in progress**: tested only with simulated devices; to be checked with a real one connected to a serial port.

The recording runs in the background and the function returns when it has started. In the meantime, `plot_cont(r)` shows the signal, and tests can be presented: `test_run()`, `test_window()`, `ftt()` and `avh()` add markers to all recordings that are running. `recorder_stop!()` ends the recording and returns it as a NEURO object.

With the first argument `g` (`do` block), the recording is stopped at the end of the block and the NEURO object is returned. After an error in the block, the samples recorded so far stay in the file (see `recover_recording()`).

# Arguments

- `g::Function`: called as `g(r)` when the recording has started
- `f::Function`: source of the signal: `f()` returns new samples or `nothing` (there are none at the moment). Samples: one number (one channel), a vector (one sample of all channels) or a matrix (channels × samples). It should return within a fraction of a second, also without new samples
- `port_name::String`: serial port, e.g. `"/dev/ttyUSB0"`
- `parse::Function`: `parse(line)` returns the values of one sample from a line of text sent by the device, or `nothing` if the line is not a sample
- `baudrate::Int64=115200`: speed of the serial port
- `fs::Int64`: sampling rate in Hz
- `nch::Int64`: number of channels
- `label::Vector{String}`: labels of the channels; default: `"ch1"`, `"ch2"`, …
- `type::Union{String, Vector{String}}="other"`: type of the channels (one for all or one for each)
- `unit::Union{Nothing, String, Vector{String}}=nothing`: units; `nothing`: the default ones of the types
- `data_type::String="sensors"`: data type of the NEURO object
- `duration::Real=0`: length of the recording in seconds; 0: until it is stopped
- `file_name::String=""`: `.hdf` file to which the NEURO object is saved at the end; empty: not saved
- `overwrite::Bool=false`: overwrite an existing `.hdf` file
- `beep::Bool=false`: play a sound at the start and at the end of the recording
- `prepare::Function`: called before the recording, e.g. to discard old samples waiting in the device (method with `f` only)
- `close::Function`: called at the end, e.g. to close the device (method with `f` only)

# Returns

- `r::NeuroAnalyzer.RECORDER`: running recording; `do` block: `NeuroAnalyzer.NEURO`

# Notes

- The samples (Float64) are written every $(_REC_WRITE_INTERVAL) s to a `.rec` file, and the markers to `_markers.csv`, next to `file_name` or in `~/NeuroAnalyzer/recordings`. `recorder_stop!()` deletes them after the NEURO object was created (and saved). After a crash of Julia or a power failure they are converted with `recover_recording()`.
- The time when each sample arrived is saved too. Interruptions of at least $(round(Int64, 1000 * _REC_GAP)) ms get a marker of the type `"boundary"` (value `"gap"`), and there is a warning if the measured sampling rate differs from `fs` by 1% or more.
- Markers are placed according to the arrival times: a constant delay of the device is not corrected.
- Markers of the tests: type `"stim"`, value: label of the stimuli (at their onset; `"blank"`: empty screen; without a label (`""`) there is no marker) or of the sound; type `"response"`, value: name of the key.
- Recording during a test needs Julia with at least 2 threads (e.g. `julia -t 4`): the main thread waits for the monitor.

# See also

`recorder_marker!()`, `recorder_stop!()`, `recover_recording()`

# Examples

```julia
# lines "eda:<value>" sent by a device 100 times per second
function read_eda(line)
    m = match(r"eda:([0-9.]+)", line)
    return isnothing(m) ? nothing : parse(Float64, m[1])
end
r = recorder("/dev/ttyUSB0", read_eda; fs = 100, nch = 1, label = ["eda1"], type = "eda", data_type = "eda")
plot_cont(r)            # check the signal and close the window
test_run("stroop.toml") # stimuli and responses are added as markers
e = recorder_stop!(r)
```
"""
function recorder(
    f::Function;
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
)::NA.RECORDER
    _wip()

    r = _recorder(
        f; fs, nch, label, type, unit, data_type, duration, file_name, overwrite, beep,
        prepare, close,
    )
    Threads.nthreads(:default) + Threads.nthreads(:interactive) > 1 || _warn(
        "Julia has only one thread: samples may be lost during a test (start it e.g. with `julia -t 4`).",
    )
    _rec_start!(r)
    while (@atomic r.phase) == _REC_PREPARING
        sleep(0.01)
    end
    if (@atomic r.phase) == _REC_ERROR && (@atomic r.n) == 0
        # not started
        _rec_close!(r)
        _rec_delete(r)
        throw(r.error)
    end
    return r
end

function recorder(
    port_name::String,
    parse::Function;
    baudrate::Int64 = 115200,
    kwargs...,
)::NA.RECORDER
    return _rec_with_port(port_name, baudrate, parse) do f, prepare, close
        return recorder(f; prepare, close, kwargs...)
    end
end

recorder(g::Function, f::Function; kwargs...)::NA.NEURO =
    _rec_block(g, recorder(f; kwargs...))

recorder(g::Function, port_name::String, parse::Function; kwargs...)::NA.NEURO =
    _rec_block(g, recorder(port_name, parse; kwargs...))

function _rec_block(g::Function, r::RECORDER)::NEURO
    try
        g(r)
    catch
        _rec_close!(r)
        _warn(
            "The samples recorded before the error are in $(r.file_raw); convert them with recover_recording().",
        )
        rethrow()
    end
    return recorder_stop!(r)
end

# open a serial port for a recording created by `f(source, prepare, close)`
function _rec_with_port(
    f::Function,
    port_name::String,
    baudrate::Int64,
    parse::Function,
)::RECORDER
    sp = _serial_open(port_name; baudrate = baudrate)
    try
        # samples buffered before the recording are discarded for 2 s
        return f(
            _serial_source(sp, parse),
            () -> _serial_flush(sp, 2),
            () -> _serial_close(sp),
        )
    catch
        _serial_close(sp)
        rethrow()
    end
end

# end the acquisition and the writing of the file, close the device
function _rec_close!(r::RECORDER)::Nothing
    r.closed && throw(ArgumentError("The recording was already stopped."))
    r.closed = true
    @atomic r.stop = true
    isnothing(r.task) || wait(r.task)
    try
        r.close()
    catch err
        _warn("The device cannot be closed: $(sprint(showerror, err))")
    end
    isnothing(r.writer) || wait(r.writer)
    return nothing
end

# delete the files written during the recording
function _rec_delete(r::RECORDER)::Nothing
    r.file_raw == "" && return nothing
    rm(r.file_raw; force = true)
    rm(_rec_markers_file(r.file_raw); force = true)
    return nothing
end

"""
    recorder_stop!(r)

Stop a recording and return it as a NEURO object, saved to `file_name` if it was given to `recorder()`. If the recording was interrupted by an error (e.g. the device was disconnected), there is a warning and the samples recorded before the error are returned.

# Arguments

- `r::NeuroAnalyzer.RECORDER`: recording started with `recorder()`

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`recorder()`, `recorder_marker!()`, `recover_recording()`

# Examples

```julia
r = recorder(read_sample; fs = 10, nch = 2, file_name = "test.hdf")
recorder_marker!(r; value = "start")
obj = recorder_stop!(r)
```
"""
function recorder_stop!(r::NA.RECORDER)::NA.NEURO
    _rec_close!(r)
    if (@atomic r.n) == 0
        _rec_delete(r)
        isnothing(r.error) || throw(r.error)
        throw(ArgumentError("No samples were recorded."))
    end
    isnothing(r.error) ||
        _warn("The recording was interrupted by an error: $(sprint(showerror, r.error))")
    # samples from the file and those that could not be written to it
    n = r.written[1]
    x = n > 0 ? _rec_read(r.file_raw, n)[2] : zeros(length(r.label) + 1, 0)
    isempty(r.pending) || (x = hcat(x, reshape(r.pending, length(r.label) + 1, :)))
    obj = _rec_object(_rec_header(r), x, r.markers)
    # deleted when the object is complete
    r.file_name == "" || save_neuro(obj; file_name = r.file_name, overwrite = true)
    _rec_delete(r)
    return obj
end

"""
    recorder_marker!(r; <keyword arguments>)

Add a marker to a running recording, at the current time.

# Arguments

- `r::NeuroAnalyzer.RECORDER`: recording started with `recorder()`
- `type::String="stim"`: type of the marker (see `add_marker!()`)
- `value::String`: value (description) of the marker

# Returns

- `Nothing`

# See also

`recorder()`, `recorder_stop!()`, `recover_recording()`

# Examples

```julia
r = recorder(read_sample; fs = 10, nch = 2, file_name = "test.hdf")
recorder_marker!(r; value = "start")
obj = recorder_stop!(r)
```
"""
function recorder_marker!(r::NA.RECORDER; type::String = "stim", value::String)::Nothing
    (@atomic r.phase) == _REC_RECORDING ||
        throw(ArgumentError("The recording is not running."))
    return _rec_marker!(r, type, value)
end

"""
    recover_recording(file_name="")

Convert a file left by a recording that was not finished (`recorder()`, `eda()`, `tpt()`), e.g. after a crash of Julia or a power failure, to a NEURO object. About the last $(_REC_WRITE_INTERVAL) s before the crash are lost.

The files (`.rec`, `_markers.csv`) are not changed; delete them after saving the object.

# Arguments

- `file_name::String=""`: file of the recording (`.rec`); empty: the last one in `~/NeuroAnalyzer/recordings` (recordings without `file_name`)

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`recorder()`, `recorder_marker!()`, `recorder_stop!()`, `eda()`, `tpt()`

# Examples

```julia
e = recover_recording("sub-01_eda.rec")
save_neuro(e; file_name = "sub-01_eda.hdf")
```
"""
function recover_recording(file_name::String = "")::NA.NEURO
    if file_name == ""
        d = _rec_dir()
        files = isdir(d) ? filter(endswith(".rec"), readdir(d; join = true)) : String[]
        isempty(files) && throw(ArgumentError("There are no unfinished recordings in $d."))
        file_name = argmax(mtime, files)
        _info("File: $file_name")
    end
    isfile(file_name) || throw(ArgumentError("File $file_name does not exist."))
    h, x = _rec_read(file_name)
    return _rec_object(h, x, _rec_read_markers(file_name))
end

function Base.show(io::IO, r::NA.RECORDER)
    n = @atomic r.n
    return print(
        io,
        "RECORDER: $(length(r.label)) channel(s), $(r.fs) Hz, $(lowercase(_REC_STATUS[(@atomic r.phase) + 1])), $(round(n / r.fs; digits = 1)) s",
    )
end

# compiled with the package: a marker is added without a delay from the first one
for T in (Float64, Vector{Float64}, Matrix{Float64})
    precompile(_rec_add!, (NA.RECORDER, T, Float64))
end
precompile(_rec_run!, (NA.RECORDER,))
precompile(_rec_writer!, (NA.RECORDER,))
for names in ((:value,), (:type, :value))
    precompile(
        Core.kwcall,
        (
            NamedTuple{names, NTuple{length(names), String}},
            typeof(recorder_marker!),
            NA.RECORDER,
        ),
    )
end
