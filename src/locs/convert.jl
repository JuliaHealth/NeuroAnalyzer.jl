export cart2pol
export cart2sph
export pol2cart
export pol2sph
export sph2cart
export sph2pol
export locs_convert
export locs_convert!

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

# conversions of locs_convert(); each one returns a new DataFrame
_locs_conversion(from::Symbol, to::Symbol)::Function = Dict(
    (:pol, :cart) => _locs_pol2cart,
    (:pol, :sph) => _locs_pol2sph,
    (:sph, :cart) => _locs_sph2cart,
    (:sph, :pol) => _locs_sph2pol,
    (:cart, :sph) => _locs_cart2sph,
    (:cart, :pol) => _locs_cart2pol,
)[(from, to)]

"""
    locs_convert(locs; <keyword arguments>)

Convert the coordinates of the channels: calculate one set of coordinates (or two sets) from another set.

# Arguments

- `locs::DataFrame`: channel location data
- `from::Symbol`: coordinates to convert:
    - `:cart`: Cartesian (`loc_x`, `loc_y`, `loc_z`)
    - `:sph`: spherical (`loc_radius_sph`, `loc_theta_sph`, `loc_phi_sph`)
    - `:pol`: polar (`loc_radius`, `loc_theta`), the 2D layout of the electrodes
- `to::Union{Symbol, Vector{Symbol}}`: coordinates to calculate, e.g. `:sph` or `[:sph, :pol]`

# Returns

- `DataFrame`: modified channel location data

# Notes

- Polar coordinates are the azimuthal equidistant projection of the positions (see `sph2pol()`); positions in the xy plane (z = 0) keep their distance from the origin.
- Polar coordinates do not contain the height of the electrodes: `:pol` → `:cart` does not change `loc_z`, `:pol` → `:sph` puts the electrodes in the xy plane.

# See also

`cart2sph()`, `cart2pol()`, `sph2cart()`, `sph2pol()`, `pol2cart()`, `pol2sph()`

# Examples

```julia
locs = locs_convert(locs; from = :cart, to = [:sph, :pol])
locs = locs_convert(locs; from = :sph, to = :cart)
```
"""
function locs_convert(
    locs::DataFrame;
    from::Symbol,
    to::Union{Symbol, Vector{Symbol}},
)::DataFrame
    # validate
    _check_var(from, [:cart, :sph, :pol], "from")
    to isa Symbol && (to = [to])
    isempty(to) && throw(ArgumentError("to must not be empty."))
    for k in to
        _check_var(k, [:cart, :sph, :pol], "to")
        k === from && throw(ArgumentError("from and to must be different."))
    end

    # `from` is not changed, so the order of `to` does not matter
    locs_new = locs
    for k in to
        locs_new = _locs_conversion(from, k)(locs_new)
    end

    return locs_new
end

"""
    locs_convert!(locs; <keyword arguments>)

Convert the coordinates of the channels in-place: calculate one set of coordinates (or two sets) from another set.

# Arguments

- `locs::DataFrame`: channel location data; modified in-place
- `from::Symbol`: coordinates to convert:
    - `:cart`: Cartesian (`loc_x`, `loc_y`, `loc_z`)
    - `:sph`: spherical (`loc_radius_sph`, `loc_theta_sph`, `loc_phi_sph`)
    - `:pol`: polar (`loc_radius`, `loc_theta`), the 2D layout of the electrodes
- `to::Union{Symbol, Vector{Symbol}}`: coordinates to calculate, e.g. `:sph` or `[:sph, :pol]`

# Returns

- `Nothing`

# Notes

- Polar coordinates are the azimuthal equidistant projection of the positions (see `sph2pol()`); positions in the xy plane (z = 0) keep their distance from the origin.
- Polar coordinates do not contain the height of the electrodes: `:pol` → `:cart` does not change `loc_z`, `:pol` → `:sph` puts the electrodes in the xy plane.

# See also

`cart2sph()`, `cart2pol()`, `sph2cart()`, `sph2pol()`, `pol2cart()`, `pol2sph()`

# Examples

```julia
locs_convert!(locs; from = :cart, to = [:sph, :pol])
locs_convert!(locs; from = :sph, to = :cart)
```
"""
function locs_convert!(
    locs::DataFrame;
    from::Symbol,
    to::Union{Symbol, Vector{Symbol}},
)::Nothing
    locs[!, :] = locs_convert(locs; from, to)[!, :]

    return nothing
end

# polar → Cartesian coordinates, see locs_convert()
function _locs_pol2cart(locs::DataFrame)::DataFrame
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

# polar → spherical coordinates, see locs_convert()
function _locs_pol2sph(locs::DataFrame)::DataFrame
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

# spherical → Cartesian coordinates, see locs_convert()
function _locs_sph2cart(locs::DataFrame)::DataFrame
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

# spherical → polar coordinates, see locs_convert()
function _locs_sph2pol(locs::DataFrame)::DataFrame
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

# Cartesian → spherical coordinates, see locs_convert()
function _locs_cart2sph(locs::DataFrame)::DataFrame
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

# Cartesian → polar coordinates, see locs_convert()
function _locs_cart2pol(locs::DataFrame)::DataFrame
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
