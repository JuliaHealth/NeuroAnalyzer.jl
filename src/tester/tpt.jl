export tpt

# Serial communication constants
const _TPT_BAUDRATE = 19200 # MMA7660 Arduino firmware baud rate
const _TPT_FS = 50 # accelerometer sampling rate [Hz]

# Expected serial line format from the Arduino firmware:
#   "tpt: X Y Z AX AY AZ"
# where X/Y/Z are raw orientation ints and AX/AY/AZ are computed acceleration floats.
const _TPT_SERIAL_REGEX =
    r"(tpt\: )(\-*[0-9]+) (\-*[0-9]+) (\-*[0-9]+) (\-*[0-9]+\.[0-9]+) (\-*[0-9]+\.[0-9]+) (\-*[0-9]+\.[0-9]+)"

"""
    _parse_tpt_sample(line) -> NamedTuple | nothing

Attempt to parse one TPT serial data line into its six sensor values.

Returns a named tuple `(x, y, z, accx, accy, accz)` on success, or `nothing` if the line does not match the expected format.

Expected format: `"tpt: <x> <y> <z> <accx> <accy> <accz>"`
- `x`, `y`, `z` — raw MMA7660 orientation register values (integers)
- `accx`, `accy`, `accz` — calibrated accelerations in m/s² (floats)
"""
function _parse_tpt_sample(line::String)
    m = match(_TPT_SERIAL_REGEX, line)
    isnothing(m) && return nothing
    return (
        x = parse(Float64, m.captures[2]),
        y = parse(Float64, m.captures[3]),
        z = parse(Float64, m.captures[4]),
        accx = parse(Float64, m.captures[5]),
        accy = parse(Float64, m.captures[6]),
        accz = parse(Float64, m.captures[7]),
    )
end

# recording (not started) with the channels of tpt()
_tpt_recorder(f::Function; kwargs...)::RECORDER = _recorder(
    f;
    fs = _TPT_FS,
    nch = 6,
    label = ["pos_x", "pos_y", "pos_z", "acc_x", "acc_y", "acc_z"],
    type = ["orient", "orient", "orient", "accel", "accel", "accel"],
    unit = ["", "", "", "m/s²", "m/s²", "m/s²"],
    data_type = "tpt",
    beep = true,
    kwargs...,
)

# window of tpt(): finger image (idle / pinch), acceleration, RECORD button and status
function _tpt_window(r::RECORDER)::NamedTuple
    w = _rec_window(
        r;
        size = (1300, 650),
        record = true,
        col = 2,
        ch = ["acc_x", "acc_y", "acc_z"],
        l = min(r.n_max / r.fs, _REC_BUFFER),
        title = "Acceleration",
    )
    img_idle = rotr90(FileIO.load(joinpath(res_path, "finger_nopinch.png")))
    img_pinch = rotr90(FileIO.load(joinpath(res_path, "finger_pinch.png")))
    ax_img = GLMakie.Axis(
        w.fig[1, 1];
        aspect = GLMakie.DataAspect(),
        width = 450,
        _AXIS_LOCK_KWARGS...,
    )
    GLMakie.hidedecorations!(ax_img)
    GLMakie.hidespines!(ax_img)
    img = Observable(img_idle)
    GLMakie.image!(ax_img, img)
    function refresh!()
        w.refresh!()
        # pinching while recording
        x = (@atomic r.phase) == _REC_RECORDING ? img_pinch : img_idle
        img[] === x || (img[] = x)
        return nothing
    end
    return merge(w, (; img, refresh!))
end

"""
    tpt(; <keyword arguments>)

Perform the **Two-Point Pinch Test (TPT)**.

**Work in progress**: tested only with a simulated device; to be checked with the Arduino and the accelerometer.

Orientation and acceleration are sampled at $_TPT_FS Hz from an **MMA7660** accelerometer connected via an Arduino on a USB virtual serial port.

The test window shows a finger graphic, a live plot of the acceleration and a status label. Pressing **RECORD** flushes stale serial data for 2 seconds, then captures exactly `duration × $_TPT_FS` samples (after a beep) before closing automatically. If the window is closed before the end of the test, the samples recorded so far are returned.

# Arguments

- `duration::Int64=20`: recording duration in seconds
- `port_name::String="/dev/ttyUSB0"`: serial port path for the Arduino
- `file_name::String=""`: `.hdf` file to which the recording is saved; empty: not saved
- `overwrite::Bool=false`: overwrite an existing file

# Returns

- `NeuroAnalyzer.NEURO` with six channels sampled at $_TPT_FS Hz:

| Label   | Type     | Unit  | Description                  |
|---------|----------|-------|------------------------------|
| `pos_x` | `orient` |       | raw MMA7660 X orientation    |
| `pos_y` | `orient` |       | raw MMA7660 Y orientation    |
| `pos_z` | `orient` |       | raw MMA7660 Z orientation    |
| `acc_x` | `accel`  | m/s²  | calibrated X acceleration    |
| `acc_y` | `accel`  | m/s²  | calibrated Y acceleration    |
| `acc_z` | `accel`  | m/s²  | calibrated Z acceleration    |

# Notes

The samples are also written to a file during the recording: after a crash use `recover_recording()`.

# See also

`tpt_detect()`, `tpt_analyze()`, `recorder()`

# Examples

```julia
obj = tpt(; duration = 20, port_name = "/dev/ttyUSB0", file_name = "tpt.hdf")
tpt_analyze(obj)
```
"""
function tpt(;
    duration::Int64 = 20,
    port_name::String = "/dev/ttyUSB0",
    file_name::String = "",
    overwrite::Bool = false,
)::NA.NEURO
    _wip()

    duration > 0 || throw(ArgumentError("duration must be > 0."))
    read_sample(line) = (s = _parse_tpt_sample(line); isnothing(s) ? nothing : collect(s))
    r = _rec_with_port(port_name, _TPT_BAUDRATE, read_sample) do f, prepare, close
        return _tpt_recorder(f; duration, file_name, overwrite, prepare, close)
    end
    _rec_show(r, _tpt_window(r), "NeuroTester: tpt()")
    return recorder_stop!(r)
end
