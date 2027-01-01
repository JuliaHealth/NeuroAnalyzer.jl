# edit(), edit!() of all channel locations: a table (`locs`) or the locations of an object

# methods and their keyword arguments
const _EDIT_LOCS_ARGS = (
    flip = (:axis, :polar, :cart, :spherical),
    rotate = (:axis, :a, :polar, :cart, :spherical),
    swapxy = (:polar, :cart, :spherical),
    scale = (:r, :polar, :cart, :spherical),
    normalize = (:polar, :cart, :spherical),
    center = (:polar, :cart, :spherical),
    shift = (:x, :y, :z),
    convert = (:from, :to),
    generate = (),
)

# in-place versions of the helpers: _locs_flip!(locs; ...), etc.
for method in keys(_EDIT_LOCS_ARGS)
    f = Symbol(:_locs_, method)
    @eval function $(Symbol(f, :!))(locs::DataFrame; kwargs...)::Nothing
        locs[!, :] = $f(locs; kwargs...)[!, :]
        return nothing
    end
end

"""
    edit(locs, method; <keyword arguments>)
    edit(obj, :locs, method; <keyword arguments>)

Edit all channel locations: flip, rotate, swap axes, scale, normalize, center, shift, convert between coordinates or generate positions of the 10-10 system.

# Arguments

- `locs::DataFrame`: channel location data
- `obj::NeuroAnalyzer.NEURO`: input NEURO object; its locations (`obj.locs`) are edited and the call is added to the history
- `method::Symbol`: see below

# Methods (`method`)

- `:flip`: flip along an axis
    - `axis::Symbol`: `:x`, `:y` or `:z`; e.g. `:x` changes the sign of x (left ↔ right)
- `:rotate`: rotate around an axis
    - `axis::Symbol`: `:x` (rotation in the YZ-plane), `:y` (XZ-plane) or `:z` (XY-plane)
    - `a::Real`: angle (in degrees); a positive angle rotates anti-clockwise around the X and Z axes and clockwise around the Y axis
- `:swapxy`: swap the x and y axes: `(x, y) → (−y, x)`, i.e. a 90° rotation around the Z axis (the nose direction +X becomes +Y)
- `:scale`: multiply the distances from the origin by a factor
    - `r::Real`: scaling factor
- `:normalize`: scale to the unit sphere (the largest radius equal to 1)
- `:center`: move the vertex to `x = 0`, `y = 0`; the offset is the position of Cz (without Cz: x of Fz or Pz, y of C1 or C2)
- `:shift`: add a distance, in the units of the locations, to the Cartesian coordinates; the spherical and polar coordinates are calculated from them
    - `x::Real=0`, `y::Real=0`, `z::Real=0`: distance along each axis
- `:convert`: calculate one set of coordinates (or two sets) from another set
    - `from::Symbol`: coordinates to convert: `:cart` (Cartesian: `loc_x`, `loc_y`, `loc_z`), `:sph` (spherical: `loc_radius_sph`, `loc_theta_sph`, `loc_phi_sph`) or `:pol` (polar, the 2D layout of the electrodes: `loc_radius`, `loc_theta`)
    - `to::Union{Symbol, Vector{Symbol}}`: coordinates to calculate, e.g. `:sph` or `[:sph, :pol]`
- `:generate`: replace all positions with those of the 10-10 system (unit sphere) for the labels of the channels

`:flip`, `:rotate`, `:swapxy`, `:scale`, `:normalize` and `:center` also take:

- `polar::Bool=true`: modify polar coordinates
- `cart::Bool=true`: modify Cartesian coordinates
- `spherical::Bool=true`: modify spherical coordinates

# Returns

- `DataFrame`: modified channel location data, or
- `NeuroAnalyzer.NEURO`: output NEURO object

# Notes

- Polar coordinates are not changed by flipping along the Z axis and by rotating around the X and Y axes (a warning is shown); calculate them with `:convert`.
- Polar coordinates are the azimuthal equidistant projection of the positions (see `sph2pol()`); positions in the xy plane (z = 0) keep their distance from the origin. They do not contain the height of the electrodes: `:pol` → `:cart` does not change `loc_z`, `:pol` → `:sph` puts the electrodes in the xy plane.
- Imported locations are kept in their original units; plots and topographic interpolation scale them to the unit sphere internally, so `:normalize` is not required for them. Normalized coordinates are not suitable for computations that need physical distances (e.g. `od2conc()`, `dipole_fit()`).
- `:generate`: the labels are case-insensitive, only the first component of bipolar labels (e.g. `Fp1-Fz`) is used; channels with unknown labels are listed in a warning and their coordinates are set to 0.
- The coordinate system and the unit stored in the header of an object are used only as long as they match the locations, see `locs_coord()`.

# See also

`edit(obj, element)`, `locs_transform()`, `locs_coord()`, `load_locs()`, `add_locs()`, `cart2sph()`

# Examples

```julia
locs = edit(locs, :flip; axis = :x)
# keep the polar coordinates
locs = edit(locs, :flip; axis = :y, polar = false)
# 90° in the xy plane
locs = edit(locs, :rotate; axis = :z, a = 90)
locs = edit(locs, :convert; from = :cart, to = [:sph, :pol])
# locations of an object
eeg = edit(eeg, :locs, :scale; r = 1.2)
eeg = edit(eeg, :locs, :generate)
```
"""
function edit(locs::DataFrame, method::Symbol; kwargs...)::DataFrame
    _check_var(method, collect(keys(_EDIT_LOCS_ARGS)), "method")
    ok = _EDIT_LOCS_ARGS[method]
    for k in keys(kwargs)
        k in ok || throw(
            ArgumentError(
                "$k is not an argument of :$method" *
                (isempty(ok) ? "." : "; available: $(join(ok, ", "))."),
            ),
        )
    end
    f = (;
        flip = _locs_flip,
        rotate = _locs_rotate,
        swapxy = _locs_swapxy,
        scale = _locs_scale,
        normalize = _locs_normalize,
        center = _locs_center,
        shift = _locs_shift,
        convert = _locs_convert,
        generate = _locs_generate,
    )[method]
    return f(locs; kwargs...)
end

# see edit(locs, method)
function edit(obj::NA.NEURO, element::Symbol, method::Symbol; kwargs...)::NA.NEURO
    obj_new = deepcopy(obj)
    edit!(obj_new, element, method; kwargs...)
    return obj_new
end

"""
    edit!(locs, method; <keyword arguments>)
    edit!(obj, :locs, method; <keyword arguments>)

Edit all channel locations in-place: flip, rotate, swap axes, scale, normalize, center, shift, convert between coordinates or generate positions of the 10-10 system.

# Arguments

- `locs::DataFrame`: channel location data; modified in-place
- `obj::NeuroAnalyzer.NEURO`: input NEURO object; its locations (`obj.locs`) are edited in-place and the call is added to the history
- `method::Symbol`: see below

# Methods (`method`)

- `:flip`: flip along an axis
    - `axis::Symbol`: `:x`, `:y` or `:z`; e.g. `:x` changes the sign of x (left ↔ right)
- `:rotate`: rotate around an axis
    - `axis::Symbol`: `:x` (rotation in the YZ-plane), `:y` (XZ-plane) or `:z` (XY-plane)
    - `a::Real`: angle (in degrees); a positive angle rotates anti-clockwise around the X and Z axes and clockwise around the Y axis
- `:swapxy`: swap the x and y axes: `(x, y) → (−y, x)`, i.e. a 90° rotation around the Z axis (the nose direction +X becomes +Y)
- `:scale`: multiply the distances from the origin by a factor
    - `r::Real`: scaling factor
- `:normalize`: scale to the unit sphere (the largest radius equal to 1)
- `:center`: move the vertex to `x = 0`, `y = 0`; the offset is the position of Cz (without Cz: x of Fz or Pz, y of C1 or C2)
- `:shift`: add a distance, in the units of the locations, to the Cartesian coordinates; the spherical and polar coordinates are calculated from them
    - `x::Real=0`, `y::Real=0`, `z::Real=0`: distance along each axis
- `:convert`: calculate one set of coordinates (or two sets) from another set
    - `from::Symbol`: coordinates to convert: `:cart` (Cartesian: `loc_x`, `loc_y`, `loc_z`), `:sph` (spherical: `loc_radius_sph`, `loc_theta_sph`, `loc_phi_sph`) or `:pol` (polar, the 2D layout of the electrodes: `loc_radius`, `loc_theta`)
    - `to::Union{Symbol, Vector{Symbol}}`: coordinates to calculate, e.g. `:sph` or `[:sph, :pol]`
- `:generate`: replace all positions with those of the 10-10 system (unit sphere) for the labels of the channels

`:flip`, `:rotate`, `:swapxy`, `:scale`, `:normalize` and `:center` also take:

- `polar::Bool=true`: modify polar coordinates
- `cart::Bool=true`: modify Cartesian coordinates
- `spherical::Bool=true`: modify spherical coordinates

# Returns

- `Nothing`

# Notes

- Polar coordinates are not changed by flipping along the Z axis and by rotating around the X and Y axes (a warning is shown); calculate them with `:convert`.
- Polar coordinates are the azimuthal equidistant projection of the positions (see `sph2pol()`); positions in the xy plane (z = 0) keep their distance from the origin. They do not contain the height of the electrodes: `:pol` → `:cart` does not change `loc_z`, `:pol` → `:sph` puts the electrodes in the xy plane.
- Imported locations are kept in their original units; plots and topographic interpolation scale them to the unit sphere internally, so `:normalize` is not required for them. Normalized coordinates are not suitable for computations that need physical distances (e.g. `od2conc()`, `dipole_fit()`).
- `:generate`: the labels are case-insensitive, only the first component of bipolar labels (e.g. `Fp1-Fz`) is used; channels with unknown labels are listed in a warning and their coordinates are set to 0.
- The coordinate system and the unit stored in the header of an object are used only as long as they match the locations, see `locs_coord()`.

# See also

`edit(obj, element)`, `locs_transform()`, `locs_coord()`, `load_locs()`, `add_locs()`, `cart2sph()`

# Examples

```julia
edit!(locs, :flip; axis = :x)
# keep the polar coordinates
edit!(locs, :flip; axis = :y, polar = false)
# 90° in the xy plane
edit!(locs, :rotate; axis = :z, a = 90)
edit!(locs, :convert; from = :cart, to = [:sph, :pol])
# locations of an object
edit!(eeg, :locs, :scale; r = 1.2)
edit!(eeg, :locs, :generate)
```
"""
function edit!(locs::DataFrame, method::Symbol; kwargs...)::Nothing
    locs[!, :] = edit(locs, method; kwargs...)[!, :]
    return nothing
end

# see edit!(locs, method)
function edit!(obj::NA.NEURO, element::Symbol, method::Symbol; kwargs...)::Nothing
    element === :locs || throw(
        ArgumentError("Methods are available for :locs only, not for :$element."),
    )
    DataFrames.nrow(obj.locs) > 0 || throw(ArgumentError("OBJ has no channel locations."))
    obj.locs = edit(obj.locs, method; kwargs...)
    return _history!(obj, "edit", (; kwargs...); args = (element, method))
end
