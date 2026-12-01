"""
    _mesh_normalize_xyz(srf)

Return the maximum absolute coordinate value across all x, y, z vertex positions of `srf`.

Used as a uniform scaling factor to normalize the mesh to a unit sphere.
"""
function _mesh_normalize_xyz(srf::NeuroAnalyzer.SURFACE)::Float64
    return maximum(abs, srf.vertices)
end

"""
    _mesh_normalize_xy(srf)

Return the maximum absolute coordinate value across x and y vertex positions of `srf`, ignoring z.

Used to normalize head meshes that should scale to the x-y plane.
"""
function _mesh_normalize_xy(srf::NeuroAnalyzer.SURFACE)::Float64
    return maximum(abs, @view(srf.vertices[:, 1:2]))
end
