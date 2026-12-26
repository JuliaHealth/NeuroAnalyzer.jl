# Old names of functions renamed in 0.27: they show a warning and call the new function. Only
# functions whose arguments and results are compatible with the new ones.
#
# The file is not loaded from version 0.28 on (see NeuroAnalyzer.jl).

export reorder_channel
export reorder_channel!
export plot_dipole2d
export plot_dipole3d
export iftt
export itpt
export iedar

"""
    reorder_channel(obj; <keyword arguments>)

Deprecated, use `reorder_channels()` (the same arguments).
"""
function reorder_channel(obj::NA.NEURO; kwargs...)::NA.NEURO
    _deprecated("reorder_channel", "reorder_channels")
    return reorder_channels(obj; kwargs...)
end

"""
    reorder_channel!(obj; <keyword arguments>)

Deprecated, use `reorder_channels!()` (the same arguments).
"""
function reorder_channel!(obj::NA.NEURO; kwargs...)::Nothing
    _deprecated("reorder_channel!", "reorder_channels!")
    return reorder_channels!(obj; kwargs...)
end

"""
    plot_dipole2d(d; <keyword arguments>)

Deprecated, use `plot_dipole()` with `type = :slices`.

# Arguments

- `d::NeuroAnalyzer.DIPOLE`
- `t::Int64=1`: time point

# Returns

- `GLMakie.Figure`: the plotted figure
"""
function plot_dipole2d(d::NA.DIPOLE; t::Int64 = 1)::GLMakie.Figure
    _deprecated("plot_dipole2d", "plot_dipole")
    return plot_dipole(d; t = t, type = :slices)
end

"""
    plot_dipole3d(d; <keyword arguments>)

Deprecated, use `plot_dipole()`.

# Arguments

- `d::NeuroAnalyzer.DIPOLE`
- `t::Int64=1`: time point
- `project::Bool=true`: not used, the projections of the dipole are no longer drawn

# Returns

- `GLMakie.Figure`: the plotted figure
"""
function plot_dipole3d(
    d::NA.DIPOLE;
    t::Int64 = 1,
    project::Bool = true,
)::GLMakie.Figure
    _deprecated("plot_dipole3d", "plot_dipole")
    return plot_dipole(d; t = t, gui = false)
end

"""
    iftt(; <keyword arguments>)

Deprecated, use `ftt()` (the same arguments).
"""
function iftt(; kwargs...)
    _deprecated("iftt", "ftt")
    return ftt(; kwargs...)
end

"""
    itpt(; <keyword arguments>)

Deprecated, use `tpt()` (the same arguments).
"""
function itpt(; kwargs...)::NA.NEURO
    _deprecated("itpt", "tpt")
    return tpt(; kwargs...)
end

"""
    iedar(; <keyword arguments>)

Deprecated, use `eda()` (the same arguments).
"""
function iedar(; kwargs...)::NA.NEURO
    _deprecated("iedar", "eda")
    return eda(; kwargs...)
end
