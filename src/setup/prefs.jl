export with_prefs

# preferences: the values of the session are globals of the module (`NeuroAnalyzer.verbose` etc.,
# set by `set_verbose()` etc.); `with_prefs()` replaces them only in its function and in the tasks
# started by it (`nothing`: not replaced), so that calls in parallel tasks do not affect each other
const _SCOPED_PREFS = (
    progress_bar         = ScopedValues.ScopedValue{Union{Nothing, Bool}}(nothing),
    verbose              = ScopedValues.ScopedValue{Union{Nothing, Bool}}(nothing),
    exclude_bad_channels = ScopedValues.ScopedValue{Union{Nothing, Bool}}(nothing),
    exclude_bad_segments = ScopedValues.ScopedValue{Union{Nothing, Bool}}(nothing),
    colors               = ScopedValues.ScopedValue{Union{Nothing, Bool}}(nothing),
)

# current values of the preferences; use these functions in the code, not the globals
_progress_bar()::Bool = something(_SCOPED_PREFS.progress_bar[], progress_bar)
_verbose()::Bool = something(_SCOPED_PREFS.verbose[], verbose)
_exclude_bad_channels()::Bool =
    something(_SCOPED_PREFS.exclude_bad_channels[], exclude_bad_channels)
_exclude_bad_segments()::Bool =
    something(_SCOPED_PREFS.exclude_bad_segments[], exclude_bad_segments)
_colors()::Bool = something(_SCOPED_PREFS.colors[], colors)

"""
    with_prefs(f; <keyword arguments>)

Call the function `f` (without arguments) with other values of the preferences. They are used only in `f` and in the tasks and threads started by it: the preferences of the session and of other tasks running at the same time are not changed, and nothing is saved.

Within `f`, these values have priority over those set with `set_verbose()` etc. Calls may be nested: the inner values are used.

# Arguments

- `f::Function`: function to call, usually a `do` block
- `progress_bar::Union{Nothing, Bool}=nothing`: show progress bars; `nothing` (here and below): not changed
- `verbose::Union{Nothing, Bool}=nothing`: show messages
- `exclude_bad_channels::Union{Nothing, Bool}=nothing`: default of the `exclude_bad_channels` argument of the functions that select channels, see `set_exclude_bad_channels()`
- `exclude_bad_segments::Union{Nothing, Bool}=nothing`: default of the `exclude_bad_segments` argument, see `set_exclude_bad_segments()`
- `colors::Union{Nothing, Bool}=nothing`: show messages in color

# Returns

- the value returned by `f`

# See also

`set_prefs()`, `set_verbose()`, `set_progress_bar()`

# Examples

```julia
# no messages and progress bars, analyses without bad channels
bp = with_prefs(; verbose = false, progress_bar = false, exclude_bad_channels = true) do
    band_power(eeg; ch = "eeg", flim = (8, 13))
end
```
"""
function with_prefs(
    f::Function;
    progress_bar::Union{Nothing, Bool} = nothing,
    verbose::Union{Nothing, Bool} = nothing,
    exclude_bad_channels::Union{Nothing, Bool} = nothing,
    exclude_bad_segments::Union{Nothing, Bool} = nothing,
    colors::Union{Nothing, Bool} = nothing,
)
    prefs = (; progress_bar, verbose, exclude_bad_channels, exclude_bad_segments, colors)
    new = [_SCOPED_PREFS[k] => v for (k, v) in pairs(prefs) if !isnothing(v)]
    return ScopedValues.with(f, new...)
end

# call f() without the info messages and warnings (e.g. of load_neuro())
_silent(f::Function) = with_prefs(f; verbose = false)
