# add x, y and z to the positions, see edit(locs, :shift)
function _locs_shift(locs::DataFrame; x::Real = 0, y::Real = 0, z::Real = 0)::DataFrame
    locs_new = deepcopy(locs)
    locs_new.loc_x .+= x
    locs_new.loc_y .+= y
    locs_new.loc_z .+= z
    _locs_convert!(locs_new; from = :cart, to = [:sph, :pol])

    return locs_new
end
