export info
export set_progress_bar
export set_prefs
export set_verbose
export set_colors
export set_exclude_bad_channels
export set_exclude_bad_segments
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
    set_progress_bar(value)

Change `progress_bar` preference.

# Arguments

- `value::Bool`: value

# Returns

- `Nothing`

# See also

`set_colors()`, `set_verbose()`, `set_prefs()`, `with_prefs()`
"""
function set_progress_bar(value::Bool)::Nothing
    NA.progress_bar = value
    @set_preferences!("progress_bar" => value)

    return nothing
end

"""
    set_verbose(value)

Change `verbose` preference.

# Arguments

- `value::Bool`: value

# Returns

- `Nothing`

# See also

`set_colors()`, `set_progress_bar()`, `set_prefs()`, `with_prefs()`
"""
function set_verbose(value::Bool)::Nothing
    NA.verbose = value
    @set_preferences!("verbose" => value)

    return nothing
end

"""
    set_colors(value)

Change `colors` preference.

# Arguments

- `value::Bool`: value

# Returns

- `Nothing`

# See also

`set_verbose()`, `set_progress_bar()`, `set_prefs()`, `with_prefs()`
"""
function set_colors(value::Bool)::Nothing
    NA.colors = value
    @set_preferences!("colors" => value)

    return nothing
end

"""
    set_prefs(; <keyword arguments>)

Set and save NeuroAnalyzer preferences. To change them only for some calls, use `with_prefs()`.

# Arguments

- `progress_bar::Bool`
- `verbose::Bool`
- `exclude_bad_channels::Bool`
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`
- `colors::Bool`

# Returns

- `Nothing`

# See also

`with_prefs()`, `set_colors()`, `set_verbose()`, `set_progress_bar()`, `set_exclude_bad_channels()`, `set_exclude_bad_segments()`

# Examples

```julia
set_prefs(; verbose = false, progress_bar = true, exclude_bad_channels = true,
    colors = true)
```
"""
function set_prefs(;
    progress_bar::Bool,
    verbose::Bool,
    exclude_bad_channels::Bool,
    exclude_bad_segments::Bool = NA.exclude_bad_segments,
    colors::Bool,
)::Nothing
    set_progress_bar(progress_bar)
    set_verbose(verbose)
    set_exclude_bad_channels(exclude_bad_channels)
    set_exclude_bad_segments(exclude_bad_segments)
    set_colors(colors)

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

"""
    set_exclude_bad_channels(value)

Change the `exclude_bad_channels` preference: the default of the `exclude_bad_channels` argument of the functions that select channels (if `true`, channels marked as bad are not used).

# Arguments

- `value::Bool`: value

# Returns

- `Nothing`

# See also

`set_exclude_bad_segments()`, `set_prefs()`, `with_prefs()`
"""
function set_exclude_bad_channels(value::Bool)::Nothing
    NA.exclude_bad_channels = value
    @set_preferences!("exclude_bad_channels" => value)

    return nothing
end

"""
    set_exclude_bad_segments(value)

Change the `exclude_bad_segments` preference: the default of the `exclude_bad_segments` argument of `epoch()` and of the analyses of continuous signals (if `true`, segments marked as bad, i.e. markers of type `"BAD"`, are not used).

# Arguments

- `value::Bool`: value

# Returns

- `Nothing`

# See also

`set_exclude_bad_channels()`, `set_prefs()`, `with_prefs()`
"""
function set_exclude_bad_segments(value::Bool)::Nothing
    NA.exclude_bad_segments = value
    @set_preferences!("exclude_bad_segments" => value)

    return nothing
end
