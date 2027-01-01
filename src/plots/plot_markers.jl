export plot_markers

# colors of the standard marker types (positions in the categorical palette), the same in
# every plot; other types have the color of `"other"`
const _MARKER_TYPE_COLORS = Dict(
    "stim"       => 1,
    "response"   => 2,
    "annotation" => 3,
    "other"      => 4,
    "epoch"      => 5,
    "BAD"        => 6,
)

function _marker_type_color(type::String)
    type == "boundary" && return GLMakie.RGBf(0, 0, 0)
    return _group_colors(6)[get(_MARKER_TYPE_COLORS, type, 4)]
end

# order of the rows: numbers (event codes) by their value, then texts alphabetically, with
# numbers in them by their value ("s70" before "s111")
function _marker_row_key(s::String)::Tuple{Int64, Float64, String}
    x = tryparse(Float64, s)
    isnothing(x) || return (0, x, s)
    return (1, 0.0, replace(lowercase(s), r"\d+" => d -> lpad(d, 12, '0')))
end

"""
    plot(obj, :markers; <keyword arguments>)

Plot the markers (events) of an object over time: one row for each marker value with the number of its markers. The start of each marker is drawn as a vertical line, its duration as a bar; the colors show the marker types.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `value::Union{Nothing, String, Vector{String}, Regex}=nothing`: values of the plotted markers; `nothing`: any
- `type::Union{Nothing, String, Vector{String}, Regex}=nothing`: types of the plotted markers; `nothing`: any
- `by::String="value"`: marker column shown in the rows: `"value"`, `"type"` or an extra column (e.g. `"trial_type"`)
- `tlim::Tuple{Real, Real}=(obj.time_pts[1], obj.time_pts[end])`: time limits in seconds
- `xlabel::String="default"`: x-axis label, default is Time [s]
- `ylabel::String="default"`: y-axis label, default is the name of the column `by`
- `title::String="default"`: plot title, default is Markers
- `leg::Bool=true`: if `true`, draw the legend of the marker types (if there are several)
- `mono::Bool=false`: if `true`, use a monochrome palette

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`plot_markers()`, `info()`, `add_marker()`, `channel2marker()`

# Examples

```julia
plot(eeg, :markers)
plot(eeg, :markers; by = "type", tlim = (0, 60))
```
"""
function plot(obj::NA.NEURO, ::Val{:markers}; kwargs...)::GLMakie.Figure
    return _plot_element_markers(obj; kwargs...)
end

function _plot_element_markers(
    obj::NA.NEURO;
    tlim::Tuple{Real, Real} = (obj.time_pts[1], obj.time_pts[end]),
    kwargs...,
)::GLMakie.Figure
    _has_markers(obj) || throw(ArgumentError("OBJ has no markers."))
    _check_tuple(tlim, (obj.time_pts[1], obj.time_pts[end]), "tlim")
    return plot_markers(obj.markers; tlim = tlim, kwargs...)
end

"""
    plot_markers(markers; <keyword arguments>)

Plot a marker table (e.g. from `import_markers()`) over time: one row for each marker value with the number of its markers. The start of each marker is drawn as a vertical line, its duration as a bar; the colors show the marker types. If there are more than $(_EVENT_ROWS_MAX) different values, only the most frequent ones are drawn.

# Arguments

- `markers::DataFrame`: marker table (columns `type`, `start`, `length`, `value`, `channel`; times in seconds)
- `value::Union{Nothing, String, Vector{String}, Regex}=nothing`: values of the plotted markers; `nothing`: any
- `type::Union{Nothing, String, Vector{String}, Regex}=nothing`: types of the plotted markers; `nothing`: any
- `by::String="value"`: marker column shown in the rows: `"value"`, `"type"` or an extra column (e.g. `"trial_type"`)
- `tlim::Union{Nothing, Tuple{Real, Real}}=nothing`: time limits in seconds; `nothing`: from 0 to the end of the last marker
- `xlabel::String="default"`: x-axis label, default is Time [s]
- `ylabel::String="default"`: y-axis label, default is the name of the column `by`
- `title::String="default"`: plot title, default is Markers
- `leg::Bool=true`: if `true`, draw the legend of the marker types (if there are several)
- `mono::Bool=false`: if `true`, use a monochrome palette

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`info()`, `add_marker()`, `channel2marker()`
"""
function plot_markers(
    markers::DataFrame;
    value::Union{Nothing, String, Vector{String}, Regex} = nothing,
    type::Union{Nothing, String, Vector{String}, Regex} = nothing,
    by::String = "value",
    tlim::Union{Nothing, Tuple{Real, Real}} = nothing,
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    leg::Bool = true,
    mono::Bool = false,
)::GLMakie.Figure
    # validate
    _check_marker_cols(markers)
    by in ("start", "length", "channel") &&
        throw(ArgumentError("by cannot be the $by column."))
    by in names(markers) || throw(
        ArgumentError(
            "Marker column $by does not exist; available: $(join(names(markers), ", ")).",
        ),
    )
    isnothing(tlim) || tlim[1] < tlim[2] ||
        throw(ArgumentError("tlim must contain two strictly ascending values."))

    # selected markers, at least partially within the time limits
    m = markers[_marker_idx(markers, nothing, value, type), :]
    if !isnothing(tlim)
        m = m[
            (m[!, :start] .<= tlim[2]) .& (m[!, :start] .+ m[!, :length] .>= tlim[1]),
            :,
        ]
    end
    DataFrames.nrow(m) > 0 || throw(ArgumentError("No markers to plot."))
    t1 = Float64.(m[!, :start])
    len = max.(Float64.(m[!, :length]), 0.0)
    if isnothing(tlim)
        tlim = (min(0.0, minimum(t1)), maximum(t1 .+ len))
        tlim[1] < tlim[2] || (tlim = (tlim[1], tlim[1] + 1.0))
    end

    types = string.(m[!, :type])
    rows = String[ismissing(x) ? "(missing)" : string(x) for x in m[!, by]]
    utypes = sort(unique(types))
    colors =
        mono ? _trace_colors(length(utypes); mono = true) : _marker_type_color.(utypes)

    xl, yl, tt = _set_defaults(
        xlabel, ylabel, title, "Time [s]", uppercasefirst(replace(by, "_" => " ")),
        "Markers",
    )
    return _plot_events(
        t1, len, rows;
        rlabels = sort(unique(rows); by = _marker_row_key),
        groups = types,
        glabels = utypes,
        colors = colors,
        xlim = tlim,
        xaxis = :time,
        xlabel = xl,
        ylabel = yl,
        title = tt,
        # the rows are the types: no legend
        leg = leg && by != "type",
        wtitle = "plot_markers()",
    )
end
