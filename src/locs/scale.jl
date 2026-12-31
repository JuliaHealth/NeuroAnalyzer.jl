export locs_scale
export locs_scale!
export locs_normalize
export locs_normalize!

"""
    locs_scale(locs; <keyword arguments>)

Scale channel locations.

# Arguments

- `locs::DataFrame`
- `r::Real`: scaling factor
- `polar::Bool=true`: modify polar coordinates
- `cart::Bool=true`: modify Cartesian coordinates
- `spherical::Bool=true`: modify spherical coordinates

# Returns

- `DataFrame`

# See also

`locs_normalize()`, `locs_transform()`
"""
function locs_scale(
    locs::DataFrame;
    r::Real,
    polar::Bool = true,
    cart::Bool = true,
    spherical::Bool = true,
)::DataFrame
    locs_new = deepcopy(locs)

    polar && (locs_new[!, :loc_radius] .*= r)

    spherical && (locs_new[!, :loc_radius_sph] .*= r)

    if cart
        locs_tmp = deepcopy(locs)
        locs_convert!(locs_tmp; from = :cart, to = :sph)
        locs_tmp[!, :loc_radius_sph] .*= r
        locs_convert!(locs_tmp; from = :sph, to = :cart)
        locs_new[!, :loc_x], locs_new[!, :loc_y], locs_new[!, :loc_z] =
            locs_tmp[!, :loc_x],
            locs_tmp[!, :loc_y],
            locs_tmp[!, :loc_z]
    end

    _locs_remove_nans!(locs_new)

    return locs_new
end

"""
    locs_scale!(locs; <keyword arguments>)

Scale channel locations in-place.

# Arguments

- `locs::DataFrame`: modified in-place
- `r::Real`: scaling factor
- `polar::Bool=true`: modify polar coordinates
- `cart::Bool=true`: modify Cartesian coordinates
- `spherical::Bool=true`: modify spherical coordinates

# Returns

- `Nothing`

# See also

`locs_normalize()`, `locs_transform()`
"""
function locs_scale!(
    locs::DataFrame;
    r::Real,
    polar::Bool = true,
    cart::Bool = true,
    spherical::Bool = true,
)::Nothing
    locs[!, :] =
        locs_scale(locs; r = r, polar = polar, cart = cart, spherical = spherical)[!, :]

    return nothing
end

"""
    locs_normalize(locs; <keyword arguments>)

Normalize channel locations to fit the unit sphere.

Imported locations are kept in their original units; plots and topographic interpolation scale them to the unit sphere internally, so calling this function is not required for them. Note that normalized coordinates are not suitable for computations that need physical distances (e.g. `od2conc()`, `dipole_fit()`).

# Arguments

- `locs::DataFrame`
- `polar::Bool=true`: modify polar coordinates
- `cart::Bool=true`: modify Cartesian coordinates
- `spherical::Bool=true`: modify spherical coordinates

# Returns

- `DataFrame`

# See also

`locs_scale()`, `locs_center()`
"""
function locs_normalize(
    locs::DataFrame;
    polar::Bool = true,
    cart::Bool = true,
    spherical::Bool = true,
)::DataFrame
    locs_new = deepcopy(locs)

    if polar
        r1 = locs_new[!, :loc_radius]
        r2 = _normalize_minmax(locs_new[!, :loc_radius])
        r = maximum(r2) / maximum(r1)
        locs_new[!, :loc_radius] .*= r
    end

    if spherical
        r1 = locs_new[!, :loc_radius_sph]
        r2 = _normalize_minmax(r1)
        r = maximum(r2) / maximum(r1)
        locs_new[!, :loc_radius_sph] .*= r
    end

    if cart
        locs_tmp = deepcopy(locs)
        locs_convert!(locs_tmp; from = :cart, to = :sph)
        r1 = locs_tmp[!, :loc_radius_sph]
        r2 = _normalize_minmax(r1)
        r = maximum(r2) / maximum(r1)
        locs_tmp[!, :loc_radius_sph] .*= r
        locs_convert!(locs_tmp; from = :sph, to = :cart)
        locs_new[!, :loc_x], locs_new[!, :loc_y], locs_new[!, :loc_z] =
            locs_tmp[!, :loc_x],
            locs_tmp[!, :loc_y],
            locs_tmp[!, :loc_z]
    end

    _locs_remove_nans!(locs_new)

    return locs_new
end

"""
    locs_normalize!(locs; <keyword arguments>)

Normalize channel locations to fit the unit sphere in-place.

Imported locations are kept in their original units; plots and topographic interpolation scale them to the unit sphere internally, so calling this function is not required for them. Note that normalized coordinates are not suitable for computations that need physical distances (e.g. `od2conc()`, `dipole_fit()`).

# Arguments

- `locs::DataFrame`: modified in-place
- `polar::Bool=true`: modify polar coordinates
- `cart::Bool=true`: modify Cartesian coordinates
- `spherical::Bool=true`: modify spherical coordinates

# Returns

- `Nothing`

# See also

`locs_scale()`, `locs_center()`
"""
function locs_normalize!(
    locs::DataFrame;
    polar::Bool = true,
    cart::Bool = true,
    spherical::Bool = true,
)::Nothing
    locs[!, :] =
        locs_normalize(locs; polar = polar, cart = cart, spherical = spherical)[!, :]

    return nothing
end
