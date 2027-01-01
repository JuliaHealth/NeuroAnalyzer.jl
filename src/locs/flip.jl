# flip the locations along an axis, see edit(locs, :flip)
function _locs_flip(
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

# see _locs_flip()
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

# see _locs_flip()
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

# see _locs_flip()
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
