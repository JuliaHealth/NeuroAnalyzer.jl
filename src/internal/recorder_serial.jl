# devices connected with a serial port

"""
    _check_dialout()

On Unix systems, verify that the current user belongs to the `dialout` group.

Throws `ArgumentError` if not. No-op on non-Unix platforms.
"""
function _check_dialout()::Nothing
    Sys.isunix() || return nothing
    user   = readchomp(`sh -c 'echo $USER'`)
    groups = split(readchomp(`groups`), ' ')
    "dialout" in groups || throw(
        ArgumentError("User $user does not belong to the dialout group."),
    )
    return nothing
end

# serial ports opened by `_serial_open`, by port name, so that `_serial_close(port_name)`
# can close the handle that is actually in use (LibSerialPort cannot look it up by name)
const _SERIAL_PORTS = Dict{String, LibSerialPort.SerialPort}()
const _SERIAL_PORTS_LOCK = ReentrantLock()

"""
    _serial_open(port_name; <keyword arguments>)

Open a serial port and return the `SerialPort` handle.

The handle is registered under `port_name`, so it can also be closed with `_serial_close(port_name)`. Throws if the port is already open through `_serial_open`.

# Arguments

- `port_name::String="/dev/ttyACM0"`: serial device path
- `baudrate::Int64=115200`: baud rate
- `m`: access mode (default: `LibSerialPort.SP_MODE_READ`)

# Returns

- `SerialPort`
"""
function _serial_open(
    port_name::String = "/dev/ttyACM0";
    baudrate::Int64   = 115200,
    m                 = LibSerialPort.SP_MODE_READ,
)::SerialPort
    # validate
    port_name in LibSerialPort.get_port_list() ||
        throw(ArgumentError("Serial port $port_name does not exist."))
    _check_dialout()

    lock(_SERIAL_PORTS_LOCK) do
        return haskey(_SERIAL_PORTS, port_name) && isopen(_SERIAL_PORTS[port_name]) &&
               throw(ArgumentError("Serial port $port_name is already open."))
    end

    sp = try
        LibSerialPort.open(port_name, baudrate; mode = m)
    catch err
        throw(ErrorException("Serial port $port_name cannot be opened: $err"))
    end
    lock(() -> (_SERIAL_PORTS[port_name] = sp), _SERIAL_PORTS_LOCK)
    sleep(1)

    return sp
end

"""
    _serial_listener(sp)

Read one line from `sp` if bytes are available, otherwise return `nothing`.

# Arguments

- `sp::LibSerialPort.SerialPort`: open serial port

# Returns

- `String` if data is available, `nothing` otherwise
"""
function _serial_listener(sp::LibSerialPort.SerialPort)::Union{String, Nothing}
    !isopen(sp) && return nothing
    return bytesavailable(sp) > 0 ? String(readline(sp)) : nothing
end

"""
    _serial_close(sp)

Close a serial port. Accepts an open `SerialPort` handle.

No-op if the port is already closed. The handle is removed from the registry of ports opened by `_serial_open`.
"""
function _serial_close(sp::LibSerialPort.SerialPort)::Nothing
    isopen(sp) && close(sp)
    lock(_SERIAL_PORTS_LOCK) do
        return Base.filter!(p -> p.second !== sp, _SERIAL_PORTS)
    end
    return nothing
end

"""
    _serial_close(port_name)

Close a serial port opened by `_serial_open`. Accepts a port name string.

No-op if the port is not open (or was not opened by `_serial_open`).
"""
function _serial_close(port_name::String)::Nothing
    sp = lock(() -> pop!(_SERIAL_PORTS, port_name, nothing), _SERIAL_PORTS_LOCK)
    !isnothing(sp) && isopen(sp) && close(sp)
    return nothing
end

"""
    _serial_try_open(port_name; <keyword arguments>)

Open a serial port like `_serial_open`, but return `nothing` (with an info message) instead of throwing when the port does not exist or cannot be opened. Keyword arguments are passed to `_serial_open`.

# Returns

- `Union{SerialPort, Nothing}`
"""
function _serial_try_open(port_name::String; kwargs...)::Union{SerialPort, Nothing}
    return try
        _serial_open(port_name; kwargs...)
    catch err
        _info(
            "Serial port $port_name is not available: $(err isa Exception ? sprint(showerror, err) : err)",
        )
        nothing
    end
end

"""
    _serial_button!(sp, gpio, t0, t_press, t_release, pressed)

Read all pending button events (`"<gpio>:1"` = pressed, `"<gpio>:0"` = released) from `sp`. The time of each state change (seconds since `t0`) is appended to `t_press` or `t_release`.

# Returns

- `Bool`: button state after the events
"""
function _serial_button!(
    sp::LibSerialPort.SerialPort,
    gpio::Int64,
    t0::Float64,
    t_press::Vector{Float64},
    t_release::Vector{Float64},
    pressed::Bool,
)::Bool
    while true
        line = _serial_listener(sp)
        isnothing(line) && break
        # lines may end with "\r" (CRLF)
        ev = strip(line)
        if ev == "$gpio:1" && !pressed
            push!(t_press, time() - t0)
            pressed = true
        elseif ev == "$gpio:0" && pressed
            push!(t_release, time() - t0)
            pressed = false
        end
    end
    return pressed
end

"""
    _serial_flush(sp, seconds)

Drain the serial port `sp` for `seconds` seconds, discarding all incoming data. Used to discard stale buffered samples before recording begins.
"""
function _serial_flush(sp, seconds::Real)::Nothing
    t0 = time()
    while time() - t0 <= seconds
        # wait briefly when there is nothing to read: other tasks (e.g. the window) can run
        isnothing(_serial_listener(sp)) && sleep(0.001)
    end
    return nothing
end

# source of recorder(): samples sent by a serial device as lines of text; `parse(line)` returns the
# values of the channels or nothing (not a sample)
function _serial_source(sp::LibSerialPort.SerialPort, parse::Function)::Function
    return function ()
        while true
            line = _serial_listener(sp)
            isnothing(line) && return nothing
            x = parse(line)
            isnothing(x) || return x
        end
    end
end
