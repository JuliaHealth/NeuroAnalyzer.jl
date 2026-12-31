export locs_flip
export locs_flip!

"""
    locs_flip(locs; <keyword arguments>)

Flip channel locations along an axis.

# Arguments

- `locs::DataFrame`: channel location data
- `axis::Symbol`: axis: `:x`, `:y` or `:z`; e.g. `:x` changes the sign of x (left ↔ right)
- `polar::Bool=true`: modify polar coordinates
- `cart::Bool=true`: modify Cartesian coordinates
- `spherical::Bool=true`: modify spherical coordinates

# Returns

- `DataFrame`: modified channel location data

# Notes

Polar coordinates are not changed by flipping along the z axis.

# See also

`locs_rotate()`, `locs_swapxy()`

# Examples

```julia
locs = locs_flip(locs; axis = :x)
# keep the polar coordinates
locs = locs_flip(locs; axis = :y, polar = false)
```
"""
function locs_flip(
    locs::DataFrame;
    axis::Symbol,
    polar::Bool = true,
    cart::Bool = true,
    spherical::Bool = true,
)::DataFrame
    _check_var(axis, [:x, :y, :z], "axis")
    f = (; x = _locs_flipx, y = _locs_flipy, z = _locs_flipz)[axis]
    return f(locs; polar, cart, spherical)
end

"""
    locs_flip!(locs; <keyword arguments>)

Flip channel locations along an axis in-place.

# Arguments

- `locs::DataFrame`: channel location data; modified in-place
- `axis::Symbol`: axis: `:x`, `:y` or `:z`; e.g. `:x` changes the sign of x (left ↔ right)
- `polar::Bool=true`: modify polar coordinates
- `cart::Bool=true`: modify Cartesian coordinates
- `spherical::Bool=true`: modify spherical coordinates

# Returns

- `Nothing`

# Notes

Polar coordinates are not changed by flipping along the z axis.

# See also

`locs_rotate()`, `locs_swapxy()`

# Examples

```julia
locs_flip!(locs; axis = :x)
# keep the polar coordinates
locs_flip!(locs; axis = :y, polar = false)
```
"""
function locs_flip!(
    locs::DataFrame;
    axis::Symbol,
    polar::Bool = true,
    cart::Bool = true,
    spherical::Bool = true,
)::Nothing
    locs[!, :] = locs_flip(locs; axis, polar, cart, spherical)[!, :]

    return nothing
end

# see locs_flip()
function _locs_flipx(
    locs::DataFrame;
    polar::Bool = true,
    cart::Bool = true,
    spherical::Bool = true,
)::DataFrame
    locs_new = deepcopy(locs)

    cart && (locs_new[!, :loc_x] = -locs[!, :loc_x])

    if spherical
        # x → −x: θ → 180° − θ (exact, no conversion)
        locs_new[!, :loc_theta_sph] = _wrap180(180 .- locs[!, :loc_theta_sph])
    end

    if polar
        # mirror across the y axis: θ → 180° − θ
        locs_new[!, :loc_theta] = mod.(180 .- locs[!, :loc_theta], 360)
    end

    _locs_remove_nans!(locs_new)

    return locs_new
end

# see locs_flip()
function _locs_flipy(
    locs::DataFrame;
    polar::Bool = true,
    cart::Bool = true,
    spherical::Bool = true,
)::DataFrame
    locs_new = deepcopy(locs)

    if cart
        locs_new[!, :loc_y] = -locs_new[!, :loc_y]
    end

    if spherical
        # y → −y: θ → −θ (exact, no conversion)
        locs_new[!, :loc_theta_sph] = _wrap180(-locs[!, :loc_theta_sph])
    end

    if polar
        # mirror across the x axis: θ → −θ
        locs_new[!, :loc_theta] = mod.(-locs[!, :loc_theta], 360)
    end

    _locs_remove_nans!(locs_new)

    return locs_new
end

# see locs_flip()
function _locs_flipz(
    locs::DataFrame;
    polar::Bool = true,
    cart::Bool = true,
    spherical::Bool = true,
)::DataFrame
    locs_new = deepcopy(locs)

    if cart
        locs_new[!, :loc_z] = -locs[!, :loc_z]
    end

    if spherical
        # z → −z: elevation φ → −φ (exact, no conversion)
        locs_new[!, :loc_phi_sph] = -locs[!, :loc_phi_sph]
    end

    polar &&
        _warn("For polar coordinates this is a lossy conversion and will be ignored.")

    _locs_remove_nans!(locs_new)

    return locs_new
end
