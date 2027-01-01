# swap the x and y axes: (x, y) → (−y, x), see edit(locs, :swapxy)
function _locs_swapxy(
    locs::DataFrame;
    polar::Bool = true,
    cart::Bool = true,
    spherical::Bool = true,
)::DataFrame
    locs_new = deepcopy(locs)

    if cart
        locs_new[!, :loc_x], locs_new[!, :loc_y] = locs[!, :loc_y], locs[!, :loc_x]
        locs_new[!, :loc_x] = -locs_new[!, :loc_x]
    end

    if spherical
        # a 90° rotation about z only changes the horizontal angle (exact, no conversion)
        locs_new[!, :loc_theta_sph] = _wrap180(locs[!, :loc_theta_sph] .+ 90)
    end

    polar && _locs_rotate!(
        locs_new;
        axis = :z,
        a = 90,
        polar = true,
        cart = false,
        spherical = false,
    )

    _locs_remove_nans!(locs_new)

    return locs_new
end
