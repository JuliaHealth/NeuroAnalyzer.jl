export head_frame
export surface_transform
export landmarks_transform
export locs_transform
export locs_transform!
export locs_head_frame
export locs_head_frame!

"""
    head_frame(nasion, lpa, rpa)

Return the transform from the coordinates of the anatomical landmarks to the head frame defined by them (Neuromag/MNE-Python head coordinates, BIDS `CapTrak`):

- x axis: from LPA through RPA
- y axis: orthogonal to the x axis, through the nasion
- z axis: orthogonal to the xy plane, upwards
- origin: the intersection of the x and y axes (the projection of the nasion on the LPA–RPA line)

Surfaces, landmarks and channel locations transformed with the matrices of their own landmarks (`surface_transform()`, `landmarks_transform()`, `locs_transform()`) are in a common frame, e.g. a template head (surface and landmarks of `fsaverage`, ICBM152 or Colin27) and a standard montage (positions and landmarks of an `.elc` file).

# Arguments

- `nasion::AbstractVector{<:Real}`: nasion (x, y, z), mm
- `lpa::AbstractVector{<:Real}`: left preauricular point (x, y, z), mm
- `rpa::AbstractVector{<:Real}`: right preauricular point (x, y, z), mm

# Returns

- `Matrix{Float64}`: 4×4 affine transform (mm → mm): `[x_head, y_head, z_head, 1] = T * [x, y, z, 1]`

# See also

`import_landmarks()`, `landmarks_frame()`, `landmarks_transform()`, `surface_transform()`, `coregister()`
"""
function head_frame(
    nasion::AbstractVector{<:Real},
    lpa::AbstractVector{<:Real},
    rpa::AbstractVector{<:Real},
)::Matrix{Float64}
    # validate
    all(p -> length(p) == 3 && all(isfinite, p), (nasion, lpa, rpa)) ||
        throw(ArgumentError("nasion, lpa and rpa must be finite vectors (x, y, z)."))
    n = Float64.(nasion)
    l = Float64.(lpa)
    r = Float64.(rpa)
    d = r .- l
    LinearAlgebra.norm(d) > 0 ||
        throw(ArgumentError("lpa and rpa must be different points."))
    ex = d ./ LinearAlgebra.norm(d)
    o = l .+ LinearAlgebra.dot(n .- l, ex) .* ex
    v = n .- o
    LinearAlgebra.norm(v) > 1e-6 * LinearAlgebra.norm(d) ||
        throw(ArgumentError("The nasion must not lie on the LPA–RPA line."))
    ey = v ./ LinearAlgebra.norm(v)
    ez = LinearAlgebra.cross(ex, ey)
    R = permutedims(hcat(ex, ey, ez))
    return [R -R * o; 0 0 0 1]
end

"""
    head_frame(lm)

Return the transform from the coordinates of the anatomical landmarks to the head frame defined by them, see `head_frame(nasion, lpa, rpa)`.

# Arguments

- `lm::DataFrame`: landmarks (`import_landmarks()`) with the labels `"nasion"`, `"lpa"` and `"rpa"`

# Returns

- `Matrix{Float64}`: 4×4 affine transform (mm → mm)

# See also

`import_landmarks()`, `landmarks_frame()`, `landmarks_transform()`, `surface_transform()`, `coregister()`

# Examples

```julia
lm = import_landmarks("fiducials.fif")
T = head_frame(lm)
srf = surface_transform(import_surf("lh.pial"; tkr = true), T)
```
"""
function head_frame(lm::DataFrame)::Matrix{Float64}
    all(c -> c in names(lm), ("label", "x", "y", "z")) ||
        throw(
            ArgumentError("lm must have the columns label, x, y, z (import_landmarks())."),
        )
    function p(l)
        i = findfirst(==(l), lowercase.(string.(lm.label)))
        isnothing(i) && throw(ArgumentError("lm has no \"$l\" landmark."))
        return [lm.x[i], lm.y[i], lm.z[i]]
    end
    return head_frame(p("nasion"), p("lpa"), p("rpa"))
end

# validate a 4×4 rigid or affine transform
function _check_transform(T::AbstractMatrix{<:Real})::Nothing
    (size(T) == (4, 4) && all(isfinite, T) && T[4, :] == [0, 0, 0, 1]) ||
        throw(ArgumentError("T must be a 4×4 affine transform (last row [0 0 0 1])."))
    LinearAlgebra.det(@view(T[1:3, 1:3])) > 0 ||
        throw(ArgumentError("T must preserve orientation (positive determinant)."))
    return nothing
end

# points (n × 3) transformed with a 4×4 affine
_apply_transform(T::AbstractMatrix{<:Real}, p::AbstractMatrix{<:Real})::Matrix{Float64} =
    p * permutedims(T[1:3, 1:3]) .+ permutedims(T[1:3, 4])

"""
    surface_transform(srf, T; <keyword arguments>)

Transform the vertices of a surface with a 4×4 affine transform, e.g. to the head frame of its landmarks (`head_frame()`). Per-vertex values are not changed (vector values, e.g. an electric field, are not rotated).

# Arguments

- `srf::NeuroAnalyzer.SURFACE`
- `T::AbstractMatrix{<:Real}`: 4×4 affine transform (mm → mm, positive determinant)
- `frame::Symbol=:head`: coordinate frame of the transformed surface (`:ras`, `:tkr`, `:mni`, `:head`, `:unknown`)

# Returns

- `NeuroAnalyzer.SURFACE`

# See also

`landmarks_transform()`, `head_frame()`

# Examples

```julia
lm = import_landmarks("fiducials.fif")
T = head_frame(lm)
srf = surface_transform(import_surf("lh.pial"; tkr = true), T)
```
"""
function surface_transform(
    srf::NA.SURFACE,
    T::AbstractMatrix{<:Real};
    frame::Symbol = :head,
)::NA.SURFACE
    _check_transform(T)
    frame in _MRI_FRAMES || throw(ArgumentError("frame must be one of $(_MRI_FRAMES)."))
    srf_new = NA.SURFACE(
        _apply_transform(T, srf.vertices),
        copy(srf.faces),
        deepcopy(srf.values),
        frame,
        deepcopy(srf.header),
        copy(srf.history),
    )
    push!(srf_new.history, "surface_transform(SURFACE, T; frame = :$frame)")
    return srf_new
end

"""
    landmarks_transform(lm, T; <keyword arguments>)

Transform anatomical landmarks (`import_landmarks()`) with a 4×4 affine transform, e.g. to the head frame defined by them (`head_frame()`).

# Arguments

- `lm::DataFrame`: landmarks
- `T::AbstractMatrix{<:Real}`: 4×4 affine transform (mm → mm, positive determinant)
- `frame::Symbol=:head`: coordinate frame of the transformed landmarks (`:ras`, `:tkr`, `:mni`, `:head`, `:unknown`)

# Returns

- `DataFrame`

# See also

`import_landmarks()`, `landmarks_frame()`, `head_frame()`

# Examples

```julia
lm = import_landmarks("fiducials.fif")
lm = landmarks_transform(lm, head_frame(lm))
```
"""
function landmarks_transform(
    lm::DataFrame,
    T::AbstractMatrix{<:Real};
    frame::Symbol = :head,
)::DataFrame
    _check_transform(T)
    frame in _MRI_FRAMES || throw(ArgumentError("frame must be one of $(_MRI_FRAMES)."))
    all(c -> c in names(lm), ("label", "x", "y", "z")) ||
        throw(
            ArgumentError("lm must have the columns label, x, y, z (import_landmarks())."),
        )
    lm_new = copy(lm)
    p = _apply_transform(T, Float64.(Matrix(lm[:, [:x, :y, :z]])))
    lm_new[!, :x] = p[:, 1]
    lm_new[!, :y] = p[:, 2]
    lm_new[!, :z] = p[:, 3]
    DataFrames.metadata!(lm_new, "frame", frame; style = :note)
    return lm_new
end

"""
    locs_transform(locs, T; <keyword arguments>)

Transform channel locations with a 4×4 affine transform (mm), e.g. to the head frame of the landmarks of the montage (`head_frame()`). The locations keep their unit; Cartesian, spherical and polar coordinates are updated. Channels without a position (all coordinates 0) are left unchanged.

# Arguments

- `locs::DataFrame`
- `T::AbstractMatrix{<:Real}`: 4×4 affine transform (mm → mm, positive determinant)
- `unit::Union{Nothing, String}=nothing`: unit of the locations: `"m"`, `"cm"` or `"mm"`; `nothing`: guessed from the size of the head (see `locs_coord()`)

# Returns

- `DataFrame`

# See also

`head_frame()`, `coregister()`, `locs_project()`, `locs_head_frame()`

# Examples

```julia
# 10 mm up
T = [1 0 0 0; 0 1 0 0; 0 0 1 10; 0 0 0 1]
locs = locs_transform(locs, T; unit = "mm")
```
"""
function locs_transform(
    locs::DataFrame,
    T::AbstractMatrix{<:Real};
    unit::Union{Nothing, String} = nothing,
)::DataFrame
    _check_transform(T)
    u = isnothing(unit) ? _locs_guess_unit(locs) : unit
    _check_var(u, ["m", "cm", "mm"], "unit")
    s = u == "m" ? 1000.0 : u == "cm" ? 10.0 : 1.0
    locs_new = deepcopy(locs)
    xyz = Float64.(Matrix(locs[:, [:loc_x, :loc_y, :loc_z]]))
    p = _apply_transform(T, s .* xyz) ./ s
    # channels without a position (0, 0, 0) are kept as they are
    p[[all(iszero, r) for r in eachrow(xyz)], :] .= 0
    locs_new[!, :loc_x] = p[:, 1]
    locs_new[!, :loc_y] = p[:, 2]
    locs_new[!, :loc_z] = p[:, 3]
    _locs_convert!(locs_new; from = :cart, to = [:sph, :pol])
    _locs_remove_nans!(locs_new)
    return locs_new
end

"""
    locs_transform!(locs, T; <keyword arguments>)

Transform channel locations in-place with a 4×4 affine transform (mm), e.g. to the head frame of the landmarks of the montage (`head_frame()`). The locations keep their unit; Cartesian, spherical and polar coordinates are updated. Channels without a position (all coordinates 0) are left unchanged.

# Arguments

- `locs::DataFrame`: modified in-place
- `T::AbstractMatrix{<:Real}`: 4×4 affine transform (mm → mm, positive determinant)
- `unit::Union{Nothing, String}=nothing`: unit of the locations: `"m"`, `"cm"` or `"mm"`; `nothing`: guessed from the size of the head (see `locs_coord()`)

# Returns

- `Nothing`

# See also

`head_frame()`, `coregister()`, `locs_project()`, `locs_head_frame()`

# Examples

```julia
# 10 mm up
T = [1 0 0 0; 0 1 0 0; 0 0 1 10; 0 0 0 1]
locs_transform!(locs, T; unit = "mm")
```
"""
function locs_transform!(
    locs::DataFrame,
    T::AbstractMatrix{<:Real};
    unit::Union{Nothing, String} = nothing,
)::Nothing
    locs[!, :] = locs_transform(locs, T; unit = unit)[!, :]
    return nothing
end

"""
    locs_transform(obj, T; <keyword arguments>)

Transform the channel locations of `obj` with a 4×4 affine transform (mm), e.g. to the head frame of the landmarks of the montage (`head_frame()`). The unit of the locations is kept (`locs_coord()`); the coordinate system is set to `system`.

# Arguments

- `obj::NeuroAnalyzer.NEURO`
- `T::AbstractMatrix{<:Real}`: 4×4 affine transform (mm → mm, positive determinant)
- `system::String="CapTrak"`: coordinate system of the transformed locations (BIDS name; `"CapTrak"`: head frame of `head_frame()`)

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`head_frame()`, `coregister()`, `locs_project()`, `locs_head_frame()`
"""
function locs_transform(
    obj::NA.NEURO,
    T::AbstractMatrix{<:Real};
    system::String = "CapTrak",
)::NA.NEURO
    obj_new = deepcopy(obj)
    locs_transform!(obj_new, T; system = system)
    return obj_new
end

"""
    locs_transform!(obj, T; <keyword arguments>)

Transform the channel locations of `obj` in-place with a 4×4 affine transform (mm), e.g. to the head frame of the landmarks of the montage (`head_frame()`). The unit of the locations is kept (`locs_coord()`); the coordinate system is set to `system`.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: modified in-place
- `T::AbstractMatrix{<:Real}`: 4×4 affine transform (mm → mm, positive determinant)
- `system::String="CapTrak"`: coordinate system of the transformed locations (BIDS name; `"CapTrak"`: head frame of `head_frame()`)

# Returns

- `Nothing`

# See also

`head_frame()`, `coregister()`, `locs_project()`, `locs_head_frame()`
"""
function locs_transform!(
    obj::NA.NEURO,
    T::AbstractMatrix{<:Real};
    system::String = "CapTrak",
)::Nothing
    DataFrames.nrow(obj.locs) > 0 || throw(ArgumentError("OBJ has no channel locations."))
    c = locs_coord(obj)
    isempty(c.unit) &&
        throw(
            ArgumentError(
                "The unit of the channel locations is unknown; set it with edit!(obj, :locs; unit = unit).",
            ),
        )
    locs_transform!(obj.locs, T; unit = c.unit)
    _set_locs_coord!(obj, system, c.unit)
    _history!(obj, "locs_transform!", (; T = T, system = system))
    return nothing
end

# transform of the locations of obj back to the head frame (mm), or the reason it is not
# possible: the center subtracted by import_fiff() (`:locs_origin`, m), only while the
# locations are the imported ones (coordinate system "" still valid, see locs_coord())
function _locs_head_frame_t(obj::NA.NEURO)::Union{Matrix{Float64}, String}
    DataFrames.nrow(obj.locs) > 0 || return "OBJ has no channel locations."
    rec = obj.header.recording
    o = get(rec, :locs_origin, Float64[])
    length(o) == 3 ||
        return "The head frame of the channel locations is unknown (no center stored by import_fiff())."
    sys_ok, _ = _locs_coord_valid(obj)
    (sys_ok && isempty(string(get(rec, :coord_system, "")))) ||
        return "The channel locations have changed since import_fiff() (coordinate system: \"$(locs_coord(obj).system)\")."
    isempty(locs_coord(obj).unit) &&
        return "The unit of the channel locations is unknown; set it with edit!(obj, :locs; unit = unit)."
    o = 1000 .* o
    return [1.0 0 0 o[1]; 0 1 0 o[2]; 0 0 1 o[3]; 0 0 0 1]
end

"""
    locs_head_frame(obj)

Return a copy of `obj` with the channel locations moved back to the head frame of the digitized anatomical landmarks (Neuromag/MNE-Python head coordinates, BIDS `CapTrak`, see `head_frame()`).

`import_fiff()` stores the positions of MEG sensors and EEG electrodes in the head frame, centered on the sphere fitted to the digitized head shape (as needed by topographic maps, interpolation, CSD, etc.); the center is stored in the header. `locs_head_frame()` adds it back, so the positions match the landmarks of the recording (`import_landmarks()`) and the surfaces in the same head frame (`surface_transform()`), e.g. for `plot(obj, :locs3d; frame = :head)` or BIDS (`CapTrak`). The unit is kept and the coordinate system is set to `"CapTrak"`.

It applies to the locations as imported by `import_fiff()`: an error is thrown if the center is not stored (other formats, MEG sensors in the device frame, e.g. empty-room recordings) or if most locations have been changed or transformed since the import (see `locs_coord()`).

# Arguments

- `obj::NeuroAnalyzer.NEURO`

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`head_frame()`, `locs_transform()`, `locs_coord()`
"""
function locs_head_frame(obj::NA.NEURO)::NA.NEURO
    obj_new = deepcopy(obj)
    locs_head_frame!(obj_new)
    return obj_new
end

"""
    locs_head_frame!(obj)

Move the channel locations of `obj` back to the head frame of the digitized anatomical landmarks (Neuromag/MNE-Python head coordinates, BIDS `CapTrak`, see `head_frame()`) in-place.

`import_fiff()` stores the positions of MEG sensors and EEG electrodes in the head frame, centered on the sphere fitted to the digitized head shape (as needed by topographic maps, interpolation, CSD, etc.); the center is stored in the header. `locs_head_frame()` adds it back, so the positions match the landmarks of the recording (`import_landmarks()`) and the surfaces in the same head frame (`surface_transform()`), e.g. for `plot(obj, :locs3d; frame = :head)` or BIDS (`CapTrak`). The unit is kept and the coordinate system is set to `"CapTrak"`.

It applies to the locations as imported by `import_fiff()`: an error is thrown if the center is not stored (other formats, MEG sensors in the device frame, e.g. empty-room recordings) or if most locations have been changed or transformed since the import (see `locs_coord()`).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: modified in-place

# Returns

- `Nothing`

# See also

`head_frame()`, `locs_transform()`, `locs_coord()`
"""
function locs_head_frame!(obj::NA.NEURO)::Nothing
    t = _locs_head_frame_t(obj)
    t isa String && throw(ArgumentError(t))
    locs_transform!(obj, t; system = "CapTrak")
    delete!(obj.header.recording, :locs_origin)
    return nothing
end
