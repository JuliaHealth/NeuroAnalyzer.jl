export cart2pol
export cart2sph
export pol2cart
export pol2sph
export sph2cart
export sph2pol
export locs_cart2pol
export locs_cart2pol!
export locs_cart2sph
export locs_cart2sph!
export locs_pol2cart
export locs_pol2cart!
export locs_pol2sph
export locs_pol2sph!
export locs_sph2cart
export locs_sph2cart!
export locs_sph2pol
export locs_sph2pol!

"""
    cart2pol(x, y)

Convert Cartesian coordinates to polar.

# Arguments

- `x::Real`: x coordinate
- `y::Real`: y coordinate

# Returns

- `Float64`: planar radius, the distance from the origin to the point
- `Float64`: planar horizontal angle, the angle in the xy plane with respect to the x axis, in degrees

# See also

`pol2cart()`
"""
function cart2pol(x::Real, y::Real)::Tuple{Float64, Float64}
    radius = hypot(x, y)
    theta = atand(y, x)

    return radius, theta
end

"""
    cart2sph(x, y, z)

Convert Cartesian coordinates to spherical.

# Arguments

- `x::Real`: x coordinate
- `y::Real`: y coordinate
- `z::Real`: z coordinate

# Returns

- `Float64`: spherical radius, the distance from the origin to the point
- `Float64`: spherical horizontal angle, the angle in the xy plane with respect to the x axis, in degrees
- `Float64`: spherical azimuth angle, the angle with respect to the z axis (elevation), in degrees

# See also

`sph2cart()`
"""
function cart2sph(x::Real, y::Real, z::Real)::Tuple{Float64, Float64, Float64}
    # radius = sqrt(x^2 + y^2 + z^2)
    radius = hypot(x, y, z)
    # theta = tan^-1(x, y)
    theta = atand(y, x)
    # phi = cos^-1(z / sqrt(x^2 + y^2 + z^2))
    # phi = round(acosd(z / radius), digits=2)
    phi = radius == 0 ? 0.0 : asind(clamp(z / radius, -1, 1))

    return radius, theta, phi
end

"""
    pol2cart(radius, theta)

Convert polar coordinates to Cartesian.

# Arguments

- `radius::Real`: polar radius, the distance from the origin to the point
- `theta::Real`: polar angle, in degrees

# Returns

- `Float64`: x coordinate
- `Float64`: y coordinate

# See also

`cart2pol()`
"""
function pol2cart(radius::Real, theta::Real)::Tuple{Float64, Float64}
    x = radius * cosd(theta)
    y = radius * sind(theta)

    return x, y
end

"""
    pol2sph(radius, theta)

Convert polar coordinates to spherical.

# Arguments

- `radius::Real`: polar radius, the distance from the origin to the point
- `theta::Real`: polar angle, in degrees

# Returns

- `Float64`: spherical radius, the distance from the origin to the point
- `Float64`: spherical horizontal angle, the angle in the xy plane with respect to the x axis, in degrees
- `Float64`: spherical azimuth angle, the angle with respect to the z axis (elevation), in degrees

# See also

`sph2pol()`
"""
function pol2sph(radius::Real, theta::Real)::Tuple{Float64, Float64, Float64}
    return Float64(radius), Float64(theta), 0.0
end

"""
    sph2cart(radius, theta, phi)

Convert spherical coordinates to Cartesian.

# Arguments

- `radius::Real`: spherical radius, the distance from the origin to the point
- `theta::Real`: spherical horizontal angle, the angle in the xy plane with respect to the x axis, in degrees
- `phi::Real`: spherical azimuth angle, the angle with respect to the z axis (elevation), in degrees

# Returns

- `Float64`: x coordinate
- `Float64`: y coordinate
- `Float64`: z coordinate

# See also

`cart2sph()`
"""
function sph2cart(radius::Real, theta::Real, phi::Real)::Tuple{Float64, Float64, Float64}
    x = radius * sind(90 - phi) * cosd(theta)
    y = radius * sind(90 - phi) * sind(theta)
    z = radius * cosd(90 - phi)

    return x, y, z
end

"""
    sph2pol(radius, theta, phi)

Convert spherical coordinates to polar (2D layout of the electrodes).

Azimuthal equidistant projection: the polar radius is proportional to the angle from the vertex (z axis), `radius × (90 - phi) / 90`; points at the vertex have radius 0, points on the equator (`phi = 0`, e.g. Fpz, T7, Oz) the spherical radius, points below the equator a larger radius (outside the head outline).

# Arguments

- `radius::Real`: spherical radius, the distance from the origin to the point
- `theta::Real`: spherical horizontal angle, the angle in the xy plane with respect to the x axis, in degrees
- `phi::Real`: spherical azimuth angle, the angle with respect to the z axis (elevation), in degrees

# Returns

- `Real`: polar radius
- `Real`: polar horizontal angle, the angle in the xy plane with respect to the x axis, in degrees

# See also

`pol2sph()`
"""
function sph2pol(radius::Real, theta::Real, phi::Real)::Tuple{Float64, Float64}
    radius = radius * (90 - phi) / 90

    return radius, Float64(theta)
end

"""
    locs_pol2cart(locs)

Convert polar coordinates to Cartesian.

# Arguments

- `locs::DataFrame`: channel location data

# Returns

- `DataFrame`: modified channel location data

# See also

`locs_pol2sph()`, `locs_cart2pol()`
"""
function locs_pol2cart(locs::DataFrame)::DataFrame
    locs_new = deepcopy(locs)

    for idx in eachindex(locs[!, :label])
        r = locs_new[idx, :loc_radius]
        t = locs_new[idx, :loc_theta]
        x, y = pol2cart(r, t)
        locs_new[idx, :loc_x] = x
        locs_new[idx, :loc_y] = y
    end

    _locs_remove_nans!(locs_new)

    return locs_new
end

"""
    locs_pol2cart!(locs)

Convert polar coordinates to Cartesian in-place.

# Arguments

- `locs::DataFrame`: channel location data; modified in-place

# Returns

- `Nothing`

# See also

`locs_pol2sph()`, `locs_cart2pol()`
"""
function locs_pol2cart!(locs::DataFrame)::Nothing
    locs[!, :] = locs_pol2cart(locs)[!, :]

    return nothing
end

"""
    locs_pol2sph(locs)

Convert polar coordinates to spherical.

# Arguments

- `locs::DataFrame`: channel location data

# Returns

- `DataFrame`: modified channel location data

# See also

`locs_pol2cart()`, `locs_sph2pol()`
"""
function locs_pol2sph(locs::DataFrame)::DataFrame
    locs_new = deepcopy(locs)

    for idx in eachindex(locs[!, :label])
        r = locs_new[idx, :loc_radius]
        t = locs_new[idx, :loc_theta]
        r, t, p = pol2sph(r, t)
        locs_new[idx, :loc_radius_sph] = r
        locs_new[idx, :loc_theta_sph] = t
        locs_new[idx, :loc_phi_sph] = p
    end

    _locs_remove_nans!(locs_new)

    return locs_new
end

"""
    locs_pol2sph!(locs)

Convert polar coordinates to spherical in-place.

# Arguments

- `locs::DataFrame`: channel location data; modified in-place

# Returns

- `Nothing`

# See also

`locs_pol2cart()`, `locs_sph2pol()`
"""
function locs_pol2sph!(locs::DataFrame)::Nothing
    locs[!, :] = locs_pol2sph(locs)[!, :]

    return nothing
end

"""
    locs_sph2cart(locs)

Convert spherical coordinates to Cartesian.

# Arguments

- `locs::DataFrame`: channel location data

# Returns

- `DataFrame`: modified channel location data

# See also

`locs_sph2pol()`, `locs_cart2sph()`
"""
function locs_sph2cart(locs::DataFrame)::DataFrame
    locs_new = deepcopy(locs)

    for idx in eachindex(locs[!, :label])
        r = locs_new[idx, :loc_radius_sph]
        t = locs_new[idx, :loc_theta_sph]
        p = locs_new[idx, :loc_phi_sph]
        x, y, z = sph2cart(r, t, p)
        locs_new[idx, :loc_x] = x
        locs_new[idx, :loc_y] = y
        locs_new[idx, :loc_z] = z
    end

    # _locs_norm!(locs_new)
    _locs_remove_nans!(locs_new)

    return locs_new
end

"""
    locs_sph2cart!(locs)

Convert spherical coordinates to Cartesian in-place.

# Arguments

- `locs::DataFrame`: channel location data; modified in-place

# Returns

- `Nothing`

# See also

`locs_sph2pol()`, `locs_cart2sph()`
"""
function locs_sph2cart!(locs::DataFrame)::Nothing
    locs[!, :] = locs_sph2cart(locs)[!, :]

    return nothing
end

"""
    locs_sph2pol(locs)

Convert spherical coordinates to polar.

# Arguments

- `locs::DataFrame`: channel location data

# Returns

- `DataFrame`: modified channel location data

# See also

`locs_sph2cart()`, `locs_pol2sph()`
"""
function locs_sph2pol(locs::DataFrame)::DataFrame
    locs_new = deepcopy(locs)

    for idx in eachindex(locs[!, :label])
        r_sph = locs_new[idx, :loc_radius_sph]
        t_sph = locs_new[idx, :loc_theta_sph]
        p_sph = locs_new[idx, :loc_phi_sph]
        r_pol, t_pol = sph2pol(r_sph, t_sph, p_sph)
        locs_new[idx, :loc_radius] = r_pol
        locs_new[idx, :loc_theta] = t_pol
    end

    _locs_remove_nans!(locs_new)

    return locs_new
end

"""
    locs_sph2pol!(locs)

Convert spherical coordinates to polar in-place.

# Arguments

- `locs::DataFrame`: channel location data; modified in-place

# Returns

- `Nothing`

# See also

`locs_sph2cart()`, `locs_pol2sph()`
"""
function locs_sph2pol!(locs::DataFrame)::Nothing
    locs[!, :] = locs_sph2pol(locs)[!, :]

    return nothing
end

"""
    locs_cart2sph(locs)

Convert Cartesian coordinates to spherical.

# Arguments

- `locs::DataFrame`: channel location data

# Returns

- `DataFrame`: modified channel location data

# See also

`locs_cart2pol()`, `locs_sph2cart()`
"""
function locs_cart2sph(locs::DataFrame)::DataFrame
    locs_new = deepcopy(locs)

    for idx in eachindex(locs[!, :label])
        x = locs_new[idx, :loc_x]
        y = locs_new[idx, :loc_y]
        z = locs_new[idx, :loc_z]
        r, t, p = cart2sph(x, y, z)
        locs_new[idx, :loc_radius_sph] = r
        locs_new[idx, :loc_theta_sph] = t
        locs_new[idx, :loc_phi_sph] = p
    end

    _locs_remove_nans!(locs_new)

    return locs_new
end

"""
    locs_cart2sph!(locs)

Convert Cartesian coordinates to spherical in-place.

# Arguments

- `locs::DataFrame`: channel location data; modified in-place

# Returns

- `Nothing`

# See also

`locs_cart2pol()`, `locs_sph2cart()`
"""
function locs_cart2sph!(locs::DataFrame)::Nothing
    locs[!, :] = locs_cart2sph(locs)[!, :]

    return nothing
end

"""
    locs_cart2pol(locs)

Convert Cartesian coordinates to polar (2D layout of the electrodes): azimuthal equidistant projection of the positions (see `sph2pol()`); positions in the xy plane (z = 0) keep their distance from the origin.

# Arguments

- `locs::DataFrame`: channel location data

# Returns

- `DataFrame`: modified channel location data

# See also

`locs_cart2sph()`, `locs_sph2pol()`, `locs_pol2cart()`
"""
function locs_cart2pol(locs::DataFrame)::DataFrame
    locs_new = deepcopy(locs)

    for idx in eachindex(locs[!, :label])
        x = locs_new[idx, :loc_x]
        y = locs_new[idx, :loc_y]
        z = locs_new[idx, :loc_z]
        # azimuthal equidistant projection: polar radius from the angle from the vertex
        r, t = sph2pol(cart2sph(x, y, z)...)
        locs_new[idx, :loc_radius] = r
        locs_new[idx, :loc_theta] = t
    end

    _locs_remove_nans!(locs_new)

    return locs_new
end

"""
    locs_cart2pol!(locs)

Convert Cartesian coordinates to polar in-place (2D layout of the electrodes): azimuthal equidistant projection of the positions (see `sph2pol()`); positions in the xy plane (z = 0) keep their distance from the origin.

# Arguments

- `locs::DataFrame`: channel location data; modified in-place

# Returns

- `Nothing`

# See also

`locs_cart2sph()`, `locs_sph2pol()`, `locs_pol2cart()`
"""
function locs_cart2pol!(locs::DataFrame)::Nothing
    locs[!, :] = locs_cart2pol(locs)[!, :]

    return nothing
end
