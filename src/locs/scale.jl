# multiply the radius of the locations by r, see edit(locs, :scale)
function _locs_scale(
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
        _locs_convert!(locs_tmp; from = :cart, to = :sph)
        locs_tmp[!, :loc_radius_sph] .*= r
        _locs_convert!(locs_tmp; from = :sph, to = :cart)
        locs_new[!, :loc_x], locs_new[!, :loc_y], locs_new[!, :loc_z] =
            locs_tmp[!, :loc_x],
            locs_tmp[!, :loc_y],
            locs_tmp[!, :loc_z]
    end

    _locs_remove_nans!(locs_new)

    return locs_new
end

# scale the locations to the unit sphere, see edit(locs, :normalize)
function _locs_normalize(
    locs::DataFrame;
    polar::Bool = true,
    cart::Bool = true,
    spherical::Bool = true,
)::DataFrame
    DataFrames.nrow(locs) > 0 || throw(ArgumentError("Locations DataFrame cannot be empty."))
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
        _locs_convert!(locs_tmp; from = :cart, to = :sph)
        r1 = locs_tmp[!, :loc_radius_sph]
        r2 = _normalize_minmax(r1)
        r = maximum(r2) / maximum(r1)
        locs_tmp[!, :loc_radius_sph] .*= r
        _locs_convert!(locs_tmp; from = :sph, to = :cart)
        locs_new[!, :loc_x], locs_new[!, :loc_y], locs_new[!, :loc_z] =
            locs_tmp[!, :loc_x],
            locs_tmp[!, :loc_y],
            locs_tmp[!, :loc_z]
    end

    _locs_remove_nans!(locs_new)

    return locs_new
end
