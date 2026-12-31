export npl
export npl!

"""
    npl(obj)

Calculate non-phase-locked signal.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must be averaged (`average_epochs()`)

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# See also

`average_epochs()`
"""
function npl(obj::NA.NEURO)::NA.NEURO
    obj_new = deepcopy(obj)
    npl!(obj_new)

    return obj_new
end

"""
    npl!(obj)

Replace the epochs with the non-phase-locked signal in-place.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must be averaged (`average_epochs()`); modified in-place

# Returns

- `Nothing`

# See also

`average_epochs()`
"""
function npl!(obj::NA.NEURO)::Nothing
    # validate
    _check_datatype(obj, "avg")

    for ep_idx = 2:nepochs(obj)
        obj.data[:, :, ep_idx] =
            @view(obj.data[:, :, ep_idx]) - @view(obj.data[:, :, 1])
    end
    _history!(obj, "npl", NamedTuple())

    return nothing
end
