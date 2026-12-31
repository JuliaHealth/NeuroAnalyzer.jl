export view_note

"""
    view_note(obj)

Return the header notes (`obj.header.notes`) stored in the object header.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object

# Returns

- `String`: header notes (empty string if no note has been set)

# See also

`edit()`, `info()`
"""
function view_note(obj::NA.NEURO)::String
    return obj.header.notes
end
