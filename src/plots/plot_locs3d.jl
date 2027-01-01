export plot_locs3d

# fit of plot_locs3d() from the head frame (mm) to the unit sphere of the spherical head
# model, and template (ICBM152 scalp and cortex, landmarks of the standard 10-05 montage) in
# these coordinates; computed once
const _LOCS3D_FIT = Ref{Any}(nothing)
const _LOCS3D_TEMPLATE = Ref{Any}(nothing)
const _LOCS3D_LOCK = ReentrantLock()

"""
    _locs3d_fit()

Return the transform of `plot_locs3d()` from the head frame (mm, `head_frame()`) to the coordinates of the spherical head model (unit sphere) used for channel locations: `p_sphere = (p .- o) .* s`.

It is fitted with the standard 10-05 positions (`locs/standard_1005.elc`, in the head frame of its own landmarks): each axis is scaled and shifted so that T7 and T8 are at x = ±1, Oz and Fpz at y = ±1, the equator (Fpz, T7, Oz, T8) at z = 0 and Cz at z = 1. The head is not a sphere: the real positions of the electrodes above the equator are at a distance of 0.98–1.10 from the center (the scalp is outside the unit sphere mostly over the parietal and occipital areas), so the transform is then scaled down to put the 90th percentile of these distances on the unit sphere: electrodes drawn on the unit sphere lie on or slightly above the scalp.

# Returns

Named tuple:

- `o::Vector{Float64}`: center (mm)
- `s::Vector{Float64}`: scale of the x, y, z axes (1/mm)
"""
function _locs3d_fit()::@NamedTuple{o::Vector{Float64}, s::Vector{Float64}}
    return lock(_LOCS3D_LOCK) do
        isnothing(_LOCS3D_FIT[]) || return _LOCS3D_FIT[]
        _LOCS3D_FIT[] = _silent() do
            f_1005 = joinpath(NA._PATH, "locs", "standard_1005.elc")
            locs = locs_transform(
                import_locs(f_1005),
                head_frame(import_landmarks(f_1005));
                unit = "mm",
            )
            xyz = Matrix{Float64}(locs[:, [:loc_x, :loc_y, :loc_z]])
            p(l) = xyz[findfirst(==(l), locs.label), :]
            fpz, oz, t7, t8, cz = p("Fpz"), p("Oz"), p("T7"), p("T8"), p("Cz")
            z0 = (fpz[3] + oz[3] + t7[3] + t8[3]) / 4
            o = [(t7[1] + t8[1]) / 2, (fpz[2] + oz[2]) / 2, z0]
            s = [2 / (t8[1] - t7[1]), 2 / (fpz[2] - oz[2]), 1 / (cz[3] - z0)]
            # distance of the electrodes above the equator from the center after fitting
            q = (xyz .- o') .* s'
            r = [LinearAlgebra.norm(x) for x in eachrow(q) if x[3] >= 0]
            s ./= quantile(r, 0.9)
            return (; o, s)
        end
        return _LOCS3D_FIT[]
    end
end

# points (n × 3, head frame, mm) → unit sphere of plot_locs3d()
function _locs3d_sphere(p::AbstractMatrix{<:Real})::Matrix{Float64}
    f = _locs3d_fit()
    return (p .- f.o') .* f.s'
end

# landmarks (import_landmarks() labels, head frame, mm) → head labels of plot_locs3d()
function _locs3d_landmarks(lm::DataFrame)::Dict{String, Vector{Float64}}
    names = Dict("nasion" => "NAS", "inion" => "IN", "lpa" => "LPA", "rpa" => "RPA")
    out = Dict{String, Vector{Float64}}()
    for r in eachrow(lm)
        n = get(names, lowercase(string(r.label)), nothing)
        isnothing(n) && continue
        out[n] = vec(_locs3d_sphere([r.x r.y r.z]))
    end
    return out
end

"""
    _locs3d_template()

Return the template of `plot_locs3d()` in the coordinates of the spherical head model (unit sphere, `_locs3d_fit()`): the ICBM152 scalp (`:head`, `tess_head.mat`) and cortex (`:brain`, `tess_cortex_pial_low.mat`) of Brainstorm, transformed to the head frame of their landmarks (`head_frame()`), and the landmarks of the standard 10-05 montage (`:landmarks`: `"NAS"`, `"IN"`, `"LPA"`, `"RPA"`). Surfaces and landmarks get the same transform, so the cortex stays inside the scalp.

# Returns

Named tuple:

- `head::NeuroAnalyzer.SURFACE`
- `brain::NeuroAnalyzer.SURFACE`
- `landmarks::Dict{String, Vector{Float64}}`
"""
function _locs3d_template()::@NamedTuple{
    head::NA.SURFACE,
    brain::NA.SURFACE,
    landmarks::Dict{String, Vector{Float64}},
}
    return lock(_LOCS3D_LOCK) do
        isnothing(_LOCS3D_TEMPLATE[]) || return _LOCS3D_TEMPLATE[]
        # no import messages for the built-in template
        _LOCS3D_TEMPLATE[] = _silent() do
            d = joinpath(res_path, "icbm152")
            t_head = head_frame(import_landmarks(joinpath(d, "subjectimage_T1.mat")))
            head =
                surface_transform(import_bst_surf(joinpath(d, "tess_head.mat")), t_head)
            brain = surface_transform(
                import_bst_surf(joinpath(d, "tess_cortex_pial_low.mat")),
                t_head,
            )
            head.vertices .= _locs3d_sphere(head.vertices)
            brain.vertices .= _locs3d_sphere(brain.vertices)
            f_1005 = joinpath(NA._PATH, "locs", "standard_1005.elc")
            lm = import_landmarks(f_1005)
            lm = _locs3d_landmarks(landmarks_transform(lm, head_frame(lm)))
            return (; head, brain, landmarks = lm)
        end
        return _LOCS3D_TEMPLATE[]
    end
end

# external surface (and its landmarks) of plot_locs3d() → unit sphere: vertices and head
# labels (nothing: no landmarks)
function _locs3d_external(
    mesh::NA.SURFACE,
    landmarks::Union{Nothing, DataFrame},
)::Tuple{Matrix{Float64}, Union{Nothing, Dict{String, Vector{Float64}}}}
    if isnothing(landmarks)
        mesh.frame === :head || throw(
            ArgumentError(
                "mesh must be in the head frame (frame = :head, see surface_transform()), or landmarks must be given.",
            ),
        )
        return _locs3d_sphere(mesh.vertices), nothing
    end
    f_lm = landmarks_frame(landmarks)
    f_lm !== mesh.frame && f_lm !== :unknown && mesh.frame !== :unknown &&
        _warn(
            "landmarks (frame :$f_lm) and mesh (frame :$(mesh.frame)) are in different frames",
        )
    t = head_frame(landmarks)
    return _locs3d_sphere(_apply_transform(t, mesh.vertices)),
    _locs3d_landmarks(landmarks_transform(landmarks, t))
end

"""
    plot_locs3d(locs; <keyword arguments>)

3D interactive preview of channel locations with optional brain/head mesh visualization.

Keyboard shortcuts: `HOME` (initial view), `r` (right), `l` (left), `f` (front), `b` (back), `t` (top), `s` (save as PNG).

The meshes are the scalp and cortex of the ICBM152 template head (Brainstorm), or an external surface (`mesh`, with its `landmarks`), in the head frame of their landmarks (`head_frame()`), fitted to the spherical head model of the channel locations (Fpz, T7, Oz, T8 on the equator, Cz on top) with the standard 10-05 positions, and scaled to the median distance of the channels from the center.

# Arguments

- `locs::DataFrame`: channel location data
- `ch::Union{Int64, Vector{Int64}, AbstractUnitRange{Int64}}=1:DataFrames.nrow(locs)`: channel indices to plot, default is all channels
- `sch::Union{Int64, Vector{Int64}, AbstractUnitRange{Int64}}=0`: significant channel indices to highlight
- `slabels::Bool=true`: if `true`, plot sensor labels
- `head_labels::Bool=true`: if `true`, plot head labels
- `mono::Bool=false`: if `true`, use a monochrome palette
- `cart::Bool=false`: if `true`, use Cartesian coordinates, otherwise use spherical coordinates
- `cam::Tuple{Real, Real}=(20, 45)`: camera position as (XY plane angle, XZ plane angle) in degrees
- `mesh_type::Symbol=:disabled`: type of mesh to plot:
    - `:disabled`: no mesh
    - `:brain`: brain mesh (ICBM152 cortex)
    - `:head`: head mesh (ICBM152 scalp)
- `mesh_alpha::Float64=0.95`: mesh opacity (0.0-1.0, higher = more opaque)
- `mesh::Union{Nothing, NeuroAnalyzer.SURFACE}=nothing`: external surface to plot instead of the template meshes (`mesh_type` must be `:disabled`), e.g. the scalp or cortex of a subject (`import_surf()`, `import_bst_surf()`, `import_ft_surf()`, `import_stl()`); it is fitted to the channel locations as the template meshes, in the head frame of `landmarks`
- `landmarks::Union{Nothing, DataFrame}=nothing`: anatomical landmarks of `mesh` (`import_landmarks()`: nasion, LPA, RPA, in the coordinates of `mesh`); `nothing`: `mesh` must be in the head frame (`frame = :head`, e.g. `surface_transform(mesh, head_frame(landmarks))`); the head labels are drawn at the landmarks (with `mesh`), otherwise at the landmarks of the template
- `frame::Symbol=:sphere`: coordinates of the locations:
    - `:sphere`: spherical head model (any unit, scaled to the unit sphere; Fpz, T7, Oz, T8 on the equator, Cz on top), the meshes are fitted to the locations
    - `:head`: head frame of the anatomical landmarks (Cartesian, e.g. after `locs_transform()` with `head_frame()`, coordinate system `"CapTrak"`); locations and meshes get the same transform, so the locations are drawn at their real positions on the surface (`cart` is ignored)
- `unit::Union{Nothing, String}=nothing`: unit of the locations with `frame = :head`: `"m"`, `"cm"` or `"mm"`; `nothing`: guessed from the size of the head (see `locs_coord()`)
- `gui::Bool=true`: if `true`, keep window open and interactive

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true` (the figure is shown in the interactive window)

# See also

`plot_locs()`, `plot_locs_nirs()`, `plot_gridlocs()`
"""
function plot_locs3d(
    locs::DataFrame;
    ch::Union{Int64, Vector{Int64}, AbstractUnitRange{Int64}} = 1:DataFrames.nrow(locs),
    sch::Union{Int64, Vector{Int64}, AbstractUnitRange{Int64}} = 0,
    slabels::Bool = true,
    head_labels::Bool = true,
    mono::Bool = false,
    cart::Bool = false,
    cam::Tuple{Real, Real} = (20, 45),
    mesh_type::Symbol = :disabled,
    mesh_alpha::Float64 = 0.95,
    mesh::Union{Nothing, NA.SURFACE} = nothing,
    landmarks::Union{Nothing, DataFrame} = nothing,
    frame::Symbol = :sphere,
    unit::Union{Nothing, String} = nothing,
    gui::Bool = true,
)::Union{Nothing, GLMakie.Figure}
    # validate
    _check_var(frame, [:sphere, :head], "frame")
    # locations are stored in their original units: scale the montage to the unit sphere
    # (head frame: transformed as the meshes below)
    frame === :sphere && (locs = _locs_unit(locs))
    _check_var(mesh_type, [:disabled, :brain, :head], "mesh_type")
    _in(mesh_alpha, (0.0, 1.0), "mesh_alpha")
    isnothing(mesh) || mesh_type === :disabled ||
        throw(ArgumentError("Use either mesh_type or mesh (mesh_type = :disabled)."))
    # external surface: vertices and head labels on the unit sphere (labels at the landmarks
    # of the template without landmarks)
    ext_v, ext_lm = isnothing(mesh) ? (nothing, nothing) : _locs3d_external(mesh, landmarks)
    isnothing(mesh) && !isnothing(landmarks) &&
        (ext_lm = _locs3d_landmarks(landmarks_transform(landmarks, head_frame(landmarks))))

    # set color palette
    pal = _palette(:darktest; mono = mono)
    effective_alpha = mesh_type === :head ? 1.0 : mesh_alpha

    if frame === :head
        # head frame (unit of the locations → mm) → unit sphere, as the meshes
        u = isnothing(unit) ? _locs_guess_unit(locs) : unit
        _check_var(u, ["m", "cm", "mm"], "unit")
        sc = u == "m" ? 1000.0 : u == "cm" ? 10.0 : 1.0
        p = _locs3d_sphere(sc .* Matrix{Float64}(locs[:, [:loc_x, :loc_y, :loc_z]]))
        loc_x = p[:, 1]
        loc_y = p[:, 2]
        loc_z = p[:, 3]
    elseif cart
        loc_x = locs.loc_x
        loc_y = locs.loc_y
        loc_z = locs.loc_z
    else
        loc_x = zeros(DataFrames.nrow(locs))
        loc_y = zeros(DataFrames.nrow(locs))
        loc_z = zeros(DataFrames.nrow(locs))
        for idx in axes(locs, 1)
            loc_x[idx], loc_y[idx], loc_z[idx] = sph2cart(
                locs.loc_radius_sph[idx],
                locs.loc_theta_sph[idx],
                locs.loc_phi_sph[idx],
            )
        end
    end

    # the template head is fitted to the unit sphere: scaled to the median distance of the
    # channels from the center (e.g. montages with the ear electrodes at radius 1 and the
    # scalp electrodes at a smaller radius)
    # (head frame: the locations and the meshes are already in the same coordinates)
    rd = [sqrt(loc_x[i]^2 + loc_y[i]^2 + loc_z[i]^2) for i in ch]
    rd = Base.filter(x -> isfinite(x) && x > 0, rd)
    head_r = frame === :head || isempty(rd) ? 1.0 : median(rd)
    msh = nothing
    msh_faces = nothing
    if !isnothing(mesh)
        msh = ext_v .* head_r
        msh_faces = mesh.faces
    elseif mesh_type !== :disabled
        tmpl = getproperty(_locs3d_template(), mesh_type)
        msh = tmpl.vertices .* head_r
        msh_faces = tmpl.faces
    end

    if maximum(abs, loc_x) < 1.2 &&
       maximum(abs, loc_y) < 1.2 &&
       maximum(abs, loc_z) < 1.2
        x_lim = (-1.4, 1.4)
        y_lim = (-1.4, 1.4)
        z_lim = (-1.4, 1.4)
    else
        x_lim = (-1.6, 1.6)
        y_lim = (-1.6, 1.6)
        z_lim = (-1.6, 1.6)
    end

    plot_size   = (850, 850)
    marker_size = length(ch) > 64 ? 5 : length(ch) > 32 ? 7 : 10
    font_size   = 14

    # prepare plot
    GLMakie.activate!(; title = "plot_locs3d()")
    fig = GLMakie.Figure(; size = plot_size)

    # create axis with customizable properties
    ax = GLMakie.Axis3(
        fig[1, 1];
        viewmode = :free,
        clip = false,
        xlabel = "X",
        ylabel = "Y",
        zlabel = "Z",
        limits = (x_lim, y_lim, z_lim),
        title = "",
        aspect = (1, 1, 1),
        xticks = [-1, 0, 1],
        yticks = [-1, 0, 1],
        zticks = [-1, 0, 1],
        elevation = deg2rad(cam[1]),
        azimuth = deg2rad(cam[2]),
    )

    # draw mesh
    # (transparency: order-independent blending of a clearly semi-transparent mesh, so that
    # the channels inside it remain visible; it is drawn after the other plots, so the
    # anti-aliased edges of the labels blend with the background: white outlines. A nearly
    # opaque mesh is drawn before the markers and labels, with plain alpha blending; the
    # order of its own triangles does not show)
    isnothing(msh) || GLMakie.mesh!(
        msh,
        msh_faces;
        alpha = effective_alpha,
        transparency = effective_alpha < 0.9,
        color = :gray,
    )

    ch_n = length(ch)
    cmap = _trace_colors(ch_n; mono = mono)

    # markers of all channels (selected ones in color); color index = position in ch,
    # as in plot_locs()
    # (spheres, radius in the units of the axes: flat markers have anti-aliased edges that
    # blend with the background where a semi-transparent mesh is drawn behind them)
    marker_r = 0.003 * marker_size
    sch_set = Set(sch)
    for (i, idx) in enumerate(ch)
        if idx in sch_set
            GLMakie.meshscatter!(
                [GLMakie.Point3f(loc_x[idx], loc_y[idx], loc_z[idx])];
                markersize = marker_r,
                color      = mono ? :gray : cmap[i],
                colormap   = pal,
                colorrange = 1:ch_n,
            )
        else
            GLMakie.meshscatter!(
                [GLMakie.Point3f(loc_x[idx], loc_y[idx], loc_z[idx])];
                markersize = marker_r,
                color      = :gray,
            )
        end
    end

    # labels of the selected channels are drawn separately
    ch = setdiff(ch, sch)

    if slabels
        # (collect of an integer gives a 0-dimensional array; sch = 0: none)
        ch_vec  = ch isa Integer ? [ch] : collect(ch)
        sch_vec = sch isa Integer ? (sch == 0 ? Int64[] : [sch]) : collect(sch)
        GLMakie.text!(
            loc_x[ch_vec] .* 1.15,
            loc_y[ch_vec] .* 1.15,
            loc_z[ch_vec] .* 1.15;
            text     = locs[ch_vec, :label],
            fontsize = font_size,
            align    = (:center, :center),
        )
        if !isempty(sch_vec)
            GLMakie.text!(
                loc_x[sch_vec] .* 1.15,
                loc_y[sch_vec] .* 1.15,
                loc_z[sch_vec] .* 1.15;
                text     = locs[sch_vec, :label],
                fontsize = font_size,
                align    = (:center, :center),
            )
        end
    end

    head_labels && _draw_head_labels!(
        ax;
        font_size = font_size,
        scale = head_r,
        landmarks = something(ext_lm, _locs3d_template().landmarks),
    )

    # keyboard shortcuts: views and saving
    _view_keys!(fig, ax)

    gui && _show_maximized(fig)

    return gui ? nothing : fig
end

"""
    plot(obj, :locs3d; <keyword arguments>)

3D interactive preview of channel locations from a NEURO object.

Keyboard shortcuts: `HOME` (initial view), `r` (right), `l` (left), `f` (front), `b` (back), `t` (top), `s` (save as PNG).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `sch::Union{String, Vector{String}, Regex}=""`: significant channels to highlight
- `slabels::Bool=true`: if `true`, plot sensor labels
- `head_labels::Bool=false`: if `true`, plot head labels
- `cart::Bool=false`: if `true`, use Cartesian coordinates, otherwise use polar coordinates for XY plane and spherical coordinates for XZ and YZ planes
- `mono::Bool=false`: if `true`, use a monochrome palette
- `cam::Tuple{Real, Real}=(20, 45)`: camera position as (XY plane angle, XZ plane angle) in degrees
- `mesh_type::Symbol=:disabled`: type of mesh to plot:
    - `:disabled`: no mesh
    - `:brain`: brain mesh (ICBM152 cortex)
    - `:head`: head mesh (ICBM152 scalp)
- `mesh_alpha::Float64=0.95`: mesh opacity (0.0-1.0, higher = more opaque)
- `mesh::Union{Nothing, NeuroAnalyzer.SURFACE}=nothing`: external surface to plot instead of the template meshes (`mesh_type` must be `:disabled`), e.g. the scalp or cortex of a subject (`import_surf()`, `import_bst_surf()`, `import_ft_surf()`, `import_stl()`); it is fitted to the channel locations as the template meshes, in the head frame of `landmarks`
- `landmarks::Union{Nothing, DataFrame}=nothing`: anatomical landmarks of `mesh` (`import_landmarks()`: nasion, LPA, RPA, in the coordinates of `mesh`); `nothing`: `mesh` must be in the head frame (`frame = :head`, e.g. `surface_transform(mesh, head_frame(landmarks))`); the head labels are drawn at the landmarks (with `mesh`), otherwise at the landmarks of the template
- `frame::Symbol=:sphere`: coordinates of the locations: `:sphere` (spherical head model) or `:head` (head frame of the anatomical landmarks, in the unit of `locs_coord()`), see `plot_locs3d(locs)`; locations imported by `import_fiff()` are moved back to the head frame of the digitized landmarks automatically (see `locs_head_frame()`)
- `gui::Bool=true`: if `true`, keep window open and interactive

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true` (the figure is shown in the interactive window)

# See also

`plot_locs3d()`, `plot(obj, :locs)`, `plot_locs_nirs()`, `plot_gridlocs()`

# Examples

```julia
plot(eeg, :locs3d; ch = "eeg", mesh_type = :head, gui = false)
```
"""
function plot(obj::NA.NEURO, ::Val{:locs3d}; kwargs...)::Union{Nothing, GLMakie.Figure}
    return _plot_element_locs3d(obj; kwargs...)
end

function _plot_element_locs3d(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    sch::Union{String, Vector{String}, Regex} = "",
    slabels::Bool = true,
    head_labels::Bool = false,
    cart::Bool = false,
    mono::Bool = false,
    cam::Tuple{Real, Real} = (20, 45),
    mesh_type::Symbol = :disabled,
    mesh_alpha::Float64 = 0.95,
    mesh::Union{Nothing, NA.SURFACE} = nothing,
    landmarks::Union{Nothing, DataFrame} = nothing,
    frame::Symbol = :sphere,
    gui::Bool = true,
)::Union{Nothing, GLMakie.Figure}
    # validate
    # (currently EEG channels only)
    _check_chtype(obj, "eeg")
    _check_var(frame, [:sphere, :head], "frame")

    # resolve channel names to integer indices
    ch  = get_channel(obj; ch = ch)
    chs = intersect(obj.locs[!, :label], labels(obj)[ch])
    # head frame: the locations in their unit; otherwise scaled to the unit sphere (the whole
    # montage, before selecting the channels)
    unit = frame === :head ? locs_coord(obj).unit : nothing
    frame === :head && isempty(unit) &&
        throw(
            ArgumentError(
                "The unit of the channel locations is unknown; set it with edit!(obj, :locs; unit = unit).",
            ),
        )
    l_obj = obj.locs
    if frame === :head
        # positions imported by import_fiff() (centered on the head sphere): back to the head
        # frame of the landmarks, see locs_head_frame()
        t = _locs_head_frame_t(obj)
        t isa Matrix && (l_obj = locs_transform(l_obj, t; unit = unit))
    end
    locs = Base.filter(:label => in(chs), frame === :head ? l_obj : _locs_unit(l_obj))
    ch   = collect(1:DataFrames.nrow(locs))

    sch_resolved = if sch == ""
        Int64[]
    else
        sch_idx = get_channel(obj; ch = sch)
        sch_chs = intersect(locs[!, :label], labels(obj)[sch_idx])
        _find_bylabel(locs, sch_chs)
    end

    return plot_locs3d(
        locs;
        ch          = ch,
        sch         = sch_resolved,
        slabels     = slabels,
        head_labels = head_labels,
        mono        = mono,
        cart        = cart,
        cam         = cam,
        mesh_type   = mesh_type,
        mesh_alpha  = mesh_alpha,
        mesh        = mesh,
        landmarks   = landmarks,
        frame       = frame,
        unit        = unit,
        gui         = gui,
    )
end
