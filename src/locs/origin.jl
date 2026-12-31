export locs_origin
export locs_origin!

"""
    locs_origin(locs; <keyword arguments>)

Move locs origin ([0, 0, 0]) along the axes.

# Arguments

- `locs::DataFrame`: channel location data
- `x::Real=0`: move origin along X axis
- `y::Real=0`: move origin along Y axis
- `z::Real=0`: move origin along Z axis

# Returns

- `DataFrame`

# See also

`locs_center()`, `locs_transform()`
"""
function locs_origin(locs::DataFrame; x::Real = 0, y::Real = 0, z::Real = 0)::DataFrame
    locs_new = deepcopy(locs)
    locs_new.loc_x .+= x
    locs_new.loc_y .+= y
    locs_new.loc_z .+= z
    locs_convert!(locs_new; from = :cart, to = [:sph, :pol])

    return locs_new
end

"""
    locs_origin!(obj; <keyword arguments>)

Move locs origin ([0, 0, 0]) along the axes in-place.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `x::Real=0`: move origin along X axis
- `y::Real=0`: move origin along Y axis
- `z::Real=0`: move origin along Z axis

# Returns

- `Nothing`

# See also

`locs_center()`, `locs_transform()`
"""
function locs_origin!(
    obj::NA.NEURO;
    x::Real = 0,
    y::Real = 0,
    z::Real = 0,
)::Nothing
    obj.locs = locs_origin(obj.locs; x = x, y = y, z = z)
    _history!(obj, "locs_origin!", (; x, y, z))

    return nothing
end

"""
    locs_origin!(locs; <keyword arguments>)

Move locs origin ([0, 0, 0]) along the axes in-place.

# Arguments

- `locs::DataFrame`: channel location data; modified in-place
- `x::Real=0`: move origin along X axis
- `y::Real=0`: move origin along Y axis
- `z::Real=0`: move origin along Z axis

# Returns

- `Nothing`

# See also

`locs_center()`, `locs_transform()`
"""
function locs_origin!(locs::DataFrame; x::Real = 0, y::Real = 0, z::Real = 0)::Nothing
    locs[!, :] = locs_origin(locs; x = x, y = y, z = z)[!, :]

    return nothing
end
