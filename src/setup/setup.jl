export info
export set_prefs
export version

"""Helper: print NA settings"""
function _print_settings()::Nothing
    println("     NeuroAnalyzer: $(NA._VER)")
    println("NeuroAnalyzer path: $(NA._PATH)")
    println("     Julia version: $VERSION")
    println("                OS: $(_sys_os())")
    println("               CPU: $(_sys_cpu())")
    println("               GPU: $(_sys_gpu())")
    println("      Plugins path: $plugins_path")
    println("    Resources path: $res_path")
    println(" Show progress bar: $(_progress_bar())")
    println("           Verbose: $(_verbose())")
    println("Exclude bad channels: $(_exclude_bad_channels())")
    println("Exclude bad segments: $(_exclude_bad_segments())")
    println("            Colors: $(_colors())")
    println(
        "           Threads: $(Threads.nthreads()) [set using `JULIA_NUM_THREADS` " *
        "environment variable or Julia --threads command-line option]",
    )
    return nothing
end

"""Helper: print threads warning"""
function _print_thread_warnings()::Nothing
    cpu_threads = length(Sys.cpu_info())
    n_threads   = Threads.nthreads()
    if n_threads >= cpu_threads
        println(
            "For best performance, `JULIA_NUM_THREADS` ($n_threads) should be " *
            "less than the number of CPU threads ($cpu_threads).",
        )
    end
    if get(ENV, "JULIA_COPY_STACKS", "") == "1"
        println(
            "Environment variable `JULIA_COPY_STACKS` is set to 1; " *
            "multi-threading may not work correctly.",
        )
    end
    return nothing
end

"""Helper: print package versions"""
function _print_package_versions()::Nothing
    # dependencies of NeuroAnalyzer and the versions actually loaded (read from their own
    # Project.toml), independent of the environment NeuroAnalyzer was installed in
    println("Imported packages:")
    deps = TOML.parsefile(joinpath(_PATH, "Project.toml"))["deps"]
    for pkg in sort(collect(keys(deps)); by = lowercase)
        m = get(Base.loaded_modules, Base.PkgId(Base.UUID(deps[pkg]), pkg), nothing)
        # not loaded by NeuroAnalyzer, e.g. packages used only by its tests
        isnothing(m) && continue
        println("$(lpad(pkg, 25)) $(something(pkgversion(m), "stdlib"))")
    end
    return nothing
end

"""
    info()

Show NeuroAnalyzer settings, details of the computer (operating system, processor, graphics cards) and versions of NeuroAnalyzer and imported packages.

# Arguments

Nothing

# Returns

- `Nothing`

# See also

`version()`
"""
function info()::Nothing
    _print_settings()
    _print_thread_warnings()
    println()
    _print_package_versions()
    return nothing
end

"""
    set_prefs(; <keyword arguments>)

Set and save NeuroAnalyzer preferences. Only the given preferences are changed. To change them only for some calls, use `with_prefs()`.

# Arguments

- `progress_bar::Union{Nothing, Bool}=nothing`: show progress bars; `nothing` (here and below): not changed
- `verbose::Union{Nothing, Bool}=nothing`: show messages
- `exclude_bad_channels::Union{Nothing, Bool}=nothing`: default of the `exclude_bad_channels` argument of the functions that select channels; if `true`, channels marked as bad are not used
- `exclude_bad_segments::Union{Nothing, Bool}=nothing`: default of the `exclude_bad_segments` argument of `epoch()` and of the analyses of continuous signals; if `true`, segments marked as bad (markers of type `"BAD"`) are not used
- `colors::Union{Nothing, Bool}=nothing`: show messages in color

# Returns

- `Nothing`

# See also

`with_prefs()`, `info()`

# Examples

```julia
set_prefs(; verbose = false)
set_prefs(; progress_bar = true, exclude_bad_channels = true)
```
"""
function set_prefs(;
    progress_bar::Union{Nothing, Bool} = nothing,
    verbose::Union{Nothing, Bool} = nothing,
    exclude_bad_channels::Union{Nothing, Bool} = nothing,
    exclude_bad_segments::Union{Nothing, Bool} = nothing,
    colors::Union{Nothing, Bool} = nothing,
)::Nothing
    prefs = (; progress_bar, verbose, exclude_bad_channels, exclude_bad_segments, colors)
    for (k, v) in pairs(prefs)
        isnothing(v) && continue
        setglobal!(NA, k, v)
        @set_preferences!(string(k) => v)
    end

    return nothing
end

"""
    version()

Convert NeuroAnalyzer version to string.

# Arguments

Nothing

# Returns

- `VER::String`

# See also

`info()`
"""
function version()::String
    VER =
        string(Int(NA._VER.major)) *
        "." *
        string(Int(NA._VER.minor)) *
        "." *
        string(Int(NA._VER.patch))

    return VER
end
