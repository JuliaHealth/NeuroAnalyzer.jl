export locs_rotate
export locs_rotate!

"""
    locs_rotate(locs; <keyword arguments>)

Rotate channel locations around an axis.

# Arguments

- `locs::DataFrame`: channel location data
- `axis::Symbol`: axis: `:x` (rotation in the YZ-plane), `:y` (XZ-plane) or `:z` (XY-plane)
- `a::Real`: angle of rotation (in degrees); positive angle rotates anti-clockwise around the X and Z axes and clockwise around the Y axis
- `polar::Bool=true`: modify polar coordinates
- `cart::Bool=true`: modify Cartesian coordinates
- `spherical::Bool=true`: modify spherical coordinates

# Returns

- `DataFrame`: modified channel location data

# Notes

Polar coordinates are changed only by the rotation around the Z axis.

# See also

`locs_flip()`, `locs_swapxy()`, `locs_transform()`

# Examples

```julia
# 90° in the xy plane
locs = locs_rotate(locs; axis = :z, a = 90)
```
"""
function locs_rotate(
    locs::DataFrame;
    axis::Symbol,
    a::Real,
    polar::Bool = true,
    cart::Bool = true,
    spherical::Bool = true,
)::DataFrame
    _check_var(axis, [:x, :y, :z], "axis")
    f = (; x = _locs_rotx, y = _locs_roty, z = _locs_rotz)[axis]
    return f(locs; a, polar, cart, spherical)
end

"""
    locs_rotate!(locs; <keyword arguments>)

Rotate channel locations around an axis in-place.

# Arguments

- `locs::DataFrame`: channel location data; modified in-place
- `axis::Symbol`: axis: `:x` (rotation in the YZ-plane), `:y` (XZ-plane) or `:z` (XY-plane)
- `a::Real`: angle of rotation (in degrees); positive angle rotates anti-clockwise around the X and Z axes and clockwise around the Y axis
- `polar::Bool=true`: modify polar coordinates
- `cart::Bool=true`: modify Cartesian coordinates
- `spherical::Bool=true`: modify spherical coordinates

# Returns

- `Nothing`

# Notes

Polar coordinates are changed only by the rotation around the Z axis.

# See also

`locs_flip()`, `locs_swapxy()`, `locs_transform()`

# Examples

```julia
# 90° in the xy plane
locs_rotate!(locs; axis = :z, a = 90)
```
"""
function locs_rotate!(
    locs::DataFrame;
    axis::Symbol,
    a::Real,
    polar::Bool = true,
    cart::Bool = true,
    spherical::Bool = true,
)::Nothing
    locs[!, :] = locs_rotate(locs; axis, a, polar, cart, spherical)[!, :]

    return nothing
end

# see locs_rotate()
function _locs_rotx(
    locs::DataFrame;
    a::Real,
    polar::Bool = true,
    cart::Bool = true,
    spherical::Bool = true,
)::DataFrame
    locs_new = deepcopy(locs)

    if cart
        for idx = 1:DataFrames.nrow(locs)
            locs_new[idx, :loc_y] =
                locs[idx, :loc_y] * cosd(a) - locs[idx, :loc_z] * sind(a)
            locs_new[idx, :loc_z] =
                locs[idx, :loc_y] * sind(a) + locs[idx, :loc_z] * cosd(a)
        end
    end

    if spherical
        # rotate the Cartesian coordinates derived from the spherical ones (unrounded)
        r, t, p = _sph_transform(
            locs,
            (x, y, z) ->
                (x, (@. y * cosd(a) - z * sind(a)), (@. y * sind(a) + z * cosd(a))),
        )
        locs_new[!, :loc_radius_sph],
        locs_new[!, :loc_theta_sph],
        locs_new[!, :loc_phi_sph] = r, t, p
    end

    polar && _warn("For polar coordinates this is a lossy conversion and will be ignored.")

    _locs_remove_nans!(locs_new)

    return locs_new
end

# see locs_rotate()
function _locs_roty(
    locs::DataFrame;
    a::Real,
    polar::Bool = true,
    cart::Bool = true,
    spherical::Bool = true,
)::DataFrame
    locs_new = deepcopy(locs)

    if cart
        for idx = 1:DataFrames.nrow(locs)
            locs_new[idx, :loc_x] =
                locs[idx, :loc_x] * cosd(a) + locs[idx, :loc_z] * sind(a)
            locs_new[idx, :loc_z] =
                -locs[idx, :loc_x] * sind(a) + locs[idx, :loc_z] * cosd(a)
        end
    end

    if spherical
        # rotate the Cartesian coordinates derived from the spherical ones (unrounded)
        r, t, p = _sph_transform(
            locs,
            (x, y, z) ->
                ((@. x * cosd(a) + z * sind(a)), y, (@. -x * sind(a) + z * cosd(a))),
        )
        locs_new[!, :loc_radius_sph],
        locs_new[!, :loc_theta_sph],
        locs_new[!, :loc_phi_sph] = r, t, p
    end

    polar && _warn("For polar coordinates this is a lossy conversion and will be ignored.")

    _locs_remove_nans!(locs_new)

    return locs_new
end

# see locs_rotate()
function _locs_rotz(
    locs::DataFrame;
    a::Real,
    polar::Bool = true,
    cart::Bool = true,
    spherical::Bool = true,
)::DataFrame
    locs_new = deepcopy(locs)

    if cart
        for idx in eachindex(locs[!, :label])
            locs_new[idx, :loc_x] =
                locs[idx, :loc_x] * cosd(a) - locs[idx, :loc_y] * sind(a)
            locs_new[idx, :loc_y] =
                locs[idx, :loc_x] * sind(a) + locs[idx, :loc_y] * cosd(a)
        end
    end

    if spherical
        # rotation about z only changes the horizontal angle (exact, no conversion)
        locs_new[!, :loc_theta_sph] = _wrap180(locs[!, :loc_theta_sph] .+ a)
    end

    polar && (locs_new[!, :loc_theta] = mod.(locs[!, :loc_theta] .+ a, 360))

    _locs_remove_nans!(locs_new)

    return locs_new
end
