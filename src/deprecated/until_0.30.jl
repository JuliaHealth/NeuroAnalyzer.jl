# Old names of functions renamed in 0.29: they show a warning and call the new function. Only
# functions whose arguments and results are compatible with the new ones.
#
# The file is not loaded from version 0.30 on (see NeuroAnalyzer.jl).

export add_label
export add_label!
export append_epoch
export append_epoch!
export erp_auc
export erp_gfp
export erp_gfp_norm
export erp_peaks
export join_epoch
export join_epoch!
export plot_erp
export plot_erp_stack
export plot_erp_topo
export plot_study_erp
export study_average
export study_erp
export view_marker

"""
    add_label(obj; <keyword arguments>)

Deprecated, use `add_labels()` (the same arguments).
"""
function add_label(obj::NA.NEURO; kwargs...)::NA.NEURO
    _deprecated("add_label", "add_labels")
    return add_labels(obj; kwargs...)
end

"""
    add_label!(obj; <keyword arguments>)

Deprecated, use `add_labels!()` (the same arguments).
"""
function add_label!(obj::NA.NEURO; kwargs...)::Nothing
    _deprecated("add_label!", "add_labels!")
    return add_labels!(obj; kwargs...)
end

"""
    append_epoch(obj, objs...)

Deprecated, use `append_epochs()` (the same arguments).
"""
function append_epoch(obj::NA.NEURO, objs::NA.NEURO...)::NA.NEURO
    _deprecated("append_epoch", "append_epochs")
    return append_epochs(obj, objs...)
end

"""
    append_epoch!(obj, objs...)

Deprecated, use `append_epochs!()` (the same arguments).
"""
function append_epoch!(obj::NA.NEURO, objs::NA.NEURO...)::Nothing
    _deprecated("append_epoch!", "append_epochs!")
    return append_epochs!(obj, objs...)
end

"""
    join_epoch(obj1, obj2)

Deprecated, use `join_epochs()` (the same arguments).
"""
function join_epoch(obj1::NA.NEURO, obj2::NA.NEURO)::NA.NEURO
    _deprecated("join_epoch", "join_epochs")
    return join_epochs(obj1, obj2)
end

"""
    join_epoch!(obj1, obj2)

Deprecated, use `join_epochs!()` (the same arguments).
"""
function join_epoch!(obj1::NA.NEURO, obj2::NA.NEURO)::Nothing
    _deprecated("join_epoch!", "join_epochs!")
    return join_epochs!(obj1, obj2)
end

"""
    view_marker(obj)

Deprecated, use `view_markers()` (the same arguments).
"""
function view_marker(obj::NA.NEURO)::Nothing
    _deprecated("view_marker", "view_markers")
    return view_markers(obj)
end

"""
    erp_peaks(obj; <keyword arguments>)

Deprecated, use `avg_peaks()` (the same arguments).
"""
function erp_peaks(obj::NA.NEURO; kwargs...)::Matrix{Int64}
    _deprecated("erp_peaks", "avg_peaks")
    return avg_peaks(obj; kwargs...)
end

"""
    erp_auc(obj; <keyword arguments>)

Deprecated, use `avg_auc()` (the same arguments).
"""
function erp_auc(obj::NA.NEURO; kwargs...)::Vector{Float64}
    _deprecated("erp_auc", "avg_auc")
    return avg_auc(obj; kwargs...)
end

"""
    erp_gfp(obj; <keyword arguments>)

Deprecated, use `avg_gfp()` (the same arguments).
"""
function erp_gfp(obj::NA.NEURO; kwargs...)::Union{Vector{Float64}, Matrix{Float64}}
    _deprecated("erp_gfp", "avg_gfp")
    return avg_gfp(obj; kwargs...)
end

"""
    erp_gfp_norm(s)

Deprecated, use `avg_gfp_norm()` (the same arguments).
"""
function erp_gfp_norm(s::AbstractMatrix)::Matrix{Float64}
    _deprecated("erp_gfp_norm", "avg_gfp_norm")
    return avg_gfp_norm(s)
end

"""
    plot_erp(args...; <keyword arguments>)

Deprecated, use `plot_avg()` (the same arguments).
"""
function plot_erp(args...; kwargs...)
    _deprecated("plot_erp", "plot_avg")
    return plot_avg(args...; kwargs...)
end

"""
    plot_erp_stack(args...; <keyword arguments>)

Deprecated, use `plot_avg_stack()` (the same arguments).
"""
function plot_erp_stack(args...; kwargs...)
    _deprecated("plot_erp_stack", "plot_avg_stack")
    return plot_avg_stack(args...; kwargs...)
end

"""
    plot_erp_topo(args...; <keyword arguments>)

Deprecated, use `plot_avg_topo()` (the same arguments).
"""
function plot_erp_topo(args...; kwargs...)
    _deprecated("plot_erp_topo", "plot_avg_topo")
    return plot_avg_topo(args...; kwargs...)
end

"""
    plot_study_erp(args...; <keyword arguments>)

Deprecated, use `plot_study_avg()` (the same arguments).
"""
function plot_study_erp(args...; kwargs...)
    _deprecated("plot_study_erp", "plot_study_avg")
    return plot_study_avg(args...; kwargs...)
end

"""
    study_erp(args...; <keyword arguments>)

Deprecated, use `study_avg()` (the same arguments).
"""
function study_erp(args...; kwargs...)
    _deprecated("study_erp", "study_avg")
    return study_avg(args...; kwargs...)
end

"""
    study_average(args...; <keyword arguments>)

Deprecated, use `study_averages()` (the same arguments).
"""
function study_average(args...; kwargs...)
    _deprecated("study_average", "study_averages")
    return study_averages(args...; kwargs...)
end
