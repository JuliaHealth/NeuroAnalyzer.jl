# suppress console output (warnings, info and debug messages; errors are shown)
_log_off() = Logging.disable_logging(Logging.Warn)
# restore console output
_log_on() = Logging.disable_logging(Logging.BelowMinLevel)

# print a message with a (colored) prefix, unless verbose is off
function _msg(prefix::String, color::Symbol, s::String)::Nothing
    _verbose() || return nothing
    # a progress bar (ProgressMeter) is drawn without a trailing newline: clear the
    # current line first, so the message does not continue the bar; the bar is redrawn
    # below the message at its next update
    stdout isa Base.TTY && print("\r\e[K")
    printstyled("[ $prefix: "; color = _colors() ? color : :normal)
    println(s)
    return nothing
end

"""Display info message."""
_info(s::String)::Nothing = _msg("Info", :light_cyan, s)

"""Display warning message."""
_warn(s::String)::Nothing = _msg("Warning", :yellow, s)

"""Display error message."""
_error(s::String)::Nothing = _msg("Error", :red, s)

"""Display deprecated function message."""
_deprecated(s::String)::Nothing = _warn("Function $s() is deprecated.")

"""Display deprecated function message. Provide the name of an alternative function or its call, e.g. `"info(obj, :header)"`."""
function _deprecated(s1::String, s2::String)::Nothing
    f(s) = endswith(s, ")") ? s : s * "()"
    return _warn("Function $(f(s1)) is deprecated, please use $(f(s2)) instead.")
end

"""Display WIP (Work In Progress) message."""
_wip()::Nothing =
    _warn(
        "This function has the WIP (Work In Progress) status and is not ready for production use.",
    )

# ------------------------------------------------------------------------------
# details of the computer, for _print_settings() and the messages shown when the package is loaded:
# read from the files of the system if possible, as starting programs would slow down the loading
# ------------------------------------------------------------------------------

# contents of a system file; empty: it cannot be read
function _sys_read(file::String)::String
    try
        return String(strip(read(file, String)))
    catch
        return ""
    end
end

# output of a program; empty: it is not available
function _sys_output(cmd::Cmd)::String
    try
        return read(pipeline(ignorestatus(cmd); stdin = devnull, stderr = devnull), String)
    catch
        return ""
    end
end

# macOS: `txt`: contents of SystemVersion.plist
function _sys_os_apple(txt::String)::String
    m = match(r"<key>ProductVersion</key>\s*<string>(.*?)</string>", txt)
    return isnothing(m) ? "macOS" : "macOS $(m[1])"
end

# Windows 11 has the version number 10.0; the third number is the build
function _sys_os_windows(v::VersionNumber)::String
    name = v.major == 10 ? (v.patch >= 22000 ? "11" : "10") : "$(v.major).$(v.minor)"
    return "Windows $name (build $(v.patch), $(Sys.ARCH))"
end

"""Name, version and architecture of the operating system."""
function _sys_os()::String
    if Sys.islinux()
        m = match(r"^PRETTY_NAME=\"?(.*?)\"?$"m, _sys_read("/etc/os-release"))
        name = isnothing(m) ? "Linux" : String(m[1])
        kernel = _sys_read("/proc/sys/kernel/osrelease")
        return "$name ($(kernel == "" ? "" : "kernel $kernel, ")$(Sys.ARCH))"
    elseif Sys.isapple()
        txt = _sys_read("/System/Library/CoreServices/SystemVersion.plist")
        return "$(_sys_os_apple(txt)) ($(Sys.ARCH))"
    elseif Sys.iswindows()
        return _sys_os_windows(Sys.windows_version())
    end
    return "$(Sys.KERNEL) ($(Sys.ARCH))"
end

"""Model of the processor."""
function _sys_cpu()::String
    try
        return String(strip(Sys.cpu_info()[1].model))
    catch
        return "unknown"
    end
end

# names of PCI devices in the `pci.ids` database; `ids`: "vendor:device"
function _pci_names(io::IO, ids::Vector{String})::Dict{String, String}
    names = Dict{String, String}()
    vendors = Set(first.(split.(ids, ":")))
    vendor, vendor_name = "", ""
    for l in eachline(io)
        # classes of devices, after the list of vendors
        startswith(l, "C ") && break
        (isempty(l) || startswith(l, '#') || startswith(l, "\t\t")) && continue
        if !startswith(l, '\t')
            vendor = String(first(l, 4))
            vendor in vendors || (vendor = ""; continue)
            vendor_name = String(strip(chop(l; head = 4, tail = 0)))
            for (long, short) in ("[AMD" => "AMD", "NVIDIA" => "NVIDIA", "Intel" => "Intel")
                contains(vendor_name, long) && (vendor_name = short)
            end
        elseif vendor != ""
            id = vendor * ":" * l[2:5]
            id in ids || continue
            name = String(strip(l[6:end]))
            # "Navi 33 [Radeon Pro W7500]": chip [card]
            m = match(r"^(.*?)\s*\[(.*)\]$", name)
            names[id] = "$vendor_name " * (isnothing(m) ? name : "$(m[2]) ($(m[1]))")
            length(names) == length(ids) && break
        end
    end
    return names
end

# graphics cards of a Linux computer: not with `lspci`, which wakes up the cards that are switched off
function _sys_gpus_linux(root::String = "/sys/bus/pci/devices")::Vector{String}
    isdir(root) || return String[]
    ids, drivers = String[], String[]
    for d in readdir(root; join = true)
        startswith(_sys_read(joinpath(d, "class")), "0x03") || continue
        push!(
            ids,
            join(
                (
                    replace(_sys_read(joinpath(d, f)), "0x" => "") for
                    f in ("vendor", "device")
                ),
                ":",
            ),
        )
        driver = joinpath(d, "driver")
        push!(drivers, islink(driver) ? basename(readlink(driver)) : "")
    end
    isempty(ids) && return String[]
    files = filter(isfile, ["/usr/share/misc/pci.ids", "/usr/share/hwdata/pci.ids"])
    names =
        isempty(files) ? Dict{String, String}() :
        open(io -> _pci_names(io, unique(ids)), files[1])
    return [
        get(names, id, "PCI device $id") * (driver == "" ? "" : ", driver: $driver") for
        (id, driver) in zip(ids, drivers)
    ]
end

# `txt`: output of system_profiler
_sys_gpus_apple(txt::String)::Vector{String} =
    [String(m[1]) for m in eachmatch(r"^\s*Chipset Model:\s*(.*?)\s*$"m, txt)]

# `txt`: output of reg; the same card may be there several times
_sys_gpus_windows(txt::String)::Vector{String} =
    unique(String(m[1]) for m in eachmatch(r"DriverDesc\s+REG_SZ\s+(.*?)\s*$"m, txt))

"""Names of the graphics cards; empty: not known."""
function _sys_gpus()::Vector{String}
    try
        if Sys.islinux()
            return _sys_gpus_linux()
        elseif Sys.isapple()
            # Apple silicon: a part of the processor
            Sys.ARCH === :aarch64 && return [_sys_cpu()]
            return _sys_gpus_apple(_sys_output(`system_profiler SPDisplaysDataType`))
        elseif Sys.iswindows()
            # class of the display adapters; much faster than PowerShell
            key =
                raw"HKLM\SYSTEM\CurrentControlSet\Control\Class\{4d36e968-e325-11ce-bfc1-08002be10318}"
            return _sys_gpus_windows(_sys_output(`reg query $key /s /v DriverDesc`))
        end
    catch
    end
    return String[]
end

"""Names of the graphics cards as one text."""
function _sys_gpu()::String
    x = _sys_gpus()
    return isempty(x) ? "unknown" : join(x, "; ")
end
