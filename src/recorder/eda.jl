export eda

# program of the Arduino (misc/gsr.ino): 50 Hz, lines "gsr:<value>"
const _EDA_FS = 50
const _EDA_BAUDRATE = 19200
const _EDA_REGEX = r"gsr:([0-9]+\.[0-9]+)"

# value of one line sent by the device; nothing: the line is not an EDA sample
function _parse_eda_sample(line::String)::Union{Float64, Nothing}
    m = match(_EDA_REGEX, line)
    return isnothing(m) ? nothing : parse(Float64, m.captures[1])
end

# recording (not started) with the channel of eda()
_eda_recorder(f::Function; kwargs...)::RECORDER = _recorder(
    f; fs = _EDA_FS, nch = 1, label = ["eda1"], type = "eda", data_type = "eda",
    beep = true, kwargs...,
)

"""
    eda(; <keyword arguments>)

Record electrodermal activity (EDA).

**Work in progress**: tested only with a simulated device; to be checked with the Arduino and the GSR sensor.

EDA (also known as Galvanic Skin Response / skin conductance) is recorded using a Grove GSR sensor via an Arduino connected over a virtual serial port. The signal is plotted during the recording, see `plot_cont()`.

The recording is started with the button RECORD. The window closes at the end of the recording; if it is closed earlier, the samples recorded so far are returned. For a recording during a test, see `recorder()`.

# Arguments

- `duration::Int64=20`: recording duration in seconds; must be > 0
- `port_name::String="/dev/ttyUSB0"`: serial port to which the Arduino is connected
- `file_name::String=""`: `.hdf` file to which the recording is saved; empty: not saved
- `overwrite::Bool=false`: overwrite an existing file

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object (EDA) with one channel at $_EDA_FS Hz

# Notes

The samples are also written to a file during the recording: after a crash use `recover_recording()`.

# See also

`recorder()`, `tpt()`, `recover_recording()`

# Examples

```julia
obj = eda(; duration = 60, port_name = "/dev/ttyUSB0", file_name = "eda.hdf")
```
"""
function eda(;
    duration::Int64 = 20,
    port_name::String = "/dev/ttyUSB0",
    file_name::String = "",
    overwrite::Bool = false,
)::NA.NEURO
    _wip()

    duration > 0 || throw(ArgumentError("duration must be > 0."))
    r = _rec_with_port(port_name, _EDA_BAUDRATE, _parse_eda_sample) do f, prepare, close
        return _eda_recorder(f; duration, file_name, overwrite, prepare, close)
    end
    w = _rec_window(
        r;
        record = true,
        l = min(duration, _REC_BUFFER),
        title = "Electrodermal activity",
    )
    _rec_show(r, w, "NeuroRecorder: eda()")
    return recorder_stop!(r)
end
