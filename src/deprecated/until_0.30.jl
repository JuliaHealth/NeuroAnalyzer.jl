# Old names of functions renamed in 0.29: they show a warning and call the new function. Only
# functions whose arguments and results are compatible with the new ones.
#
# The file is not loaded from version 0.30 on (see NeuroAnalyzer.jl).

export add_label
export add_label!
export append_epoch
export append_epoch!
export join_epoch
export join_epoch!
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
