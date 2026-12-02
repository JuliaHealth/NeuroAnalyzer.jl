export plot_locs3d

# template of plot_locs3d() (ICBM152 scalp and cortex, landmarks of the standard 10-05
# montage), fitted to the unit sphere of the spherical head model; loaded once
const _LOCS3D_TEMPLATE = Ref{Any}(nothing)
const _LOCS3D_LOCK = ReentrantLock()

"""
    _locs3d_template()

Return the template of `plot_locs3d()` in the coordinates of the spherical head model (unit sphere) used for channel locations: the ICBM152 scalp (`:head`, `tess_head.mat`) and cortex (`:brain`, `tess_cortex_pial_low.mat`) of Brainstorm, and the landmarks of the standard 10-05 montage (`:landmarks`: `"NAS"`, `"IN"`, `"LPA"`, `"RPA"`).

The surfaces are transformed to the head frame of their landmarks (`head_frame()`), then fitted to the unit sphere with the standard 10-05 positions (`locs/standard_1005.elc`, in the head frame of its own landmarks): each axis is scaled and shifted so that T7 and T8 are at x = ±1, Oz and Fpz at y = ±1, the equator (Fpz, T7, Oz, T8) at z = 0 and Cz at z = 1. The head is not a sphere: the real positions of the electrodes above the equator are at a distance of 0.98–1.10 from the center (the scalp is outside the unit sphere mostly over the parietal and occipital areas), so everything is then scaled down to put the 90th percentile of these distances on the unit sphere: electrodes drawn on the unit sphere lie on or slightly above the scalp. Surfaces and landmarks get the same transform, so the cortex stays inside the scalp.

# Returns

Named tuple:

- `head::NeuroAnalyzer.SURFACE`
- `brain::NeuroAnalyzer.SURFACE`
- `landmarks::Dict{String, Vector{Float64}}`
"""
function _locs3d_template()::NamedTuple
    return lock(_LOCS3D_LOCK) do
        isnothing(_LOCS3D_TEMPLATE[]) || return _LOCS3D_TEMPLATE[]
        # no import messages for the built-in template
        _LOCS3D_TEMPLATE[] = _silent() do
            d = joinpath(res_path, "icbm152")
            t_head = head_frame(import_landmarks(joinpath(d, "subjectimage_T1.mat")))
            # standard 10-05 positions in the head frame (mm)
            f_1005 = joinpath(NeuroAnalyzer.PATH, "locs", "standard_1005.elc")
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
            fit(v) = (v .- o') .* s'
            head = surface_transform(import_bst_surf(joinpath(d, "tess_head.mat")), t_head)
            brain = surface_transform(import_bst_surf(joinpath(d, "tess_cortex_pial_low.mat")), t_head)
            head.vertices .= fit(head.vertices)
            brain.vertices .= fit(brain.vertices)
            lm = Dict(n => vec(fit(permutedims(p(l)))) for (n, l) in ("NAS" => "Nz", "IN" => "Iz", "LPA" => "LPA", "RPA" => "RPA"))
            return (; head, brain, landmarks = lm)
        end
        return _LOCS3D_TEMPLATE[]
    end
end

"""
    plot_locs3d(locs; <keyword arguments>)

3D interactive preview of channel locations with optional brain/head mesh visualization.

The meshes are the scalp and cortex of the ICBM152 template head (Brainstorm), fitted to the spherical head model of the channel locations (Fpz, T7, Oz, T8 on the equator, Cz on top) with the standard 10-05 positions, and scaled to the median distance of the channels from the center.

# Arguments

- `locs::DataFrame`: channel location data
- `ch::Union{Int64, Vector{Int64}, AbstractUnitRange{Int64}}=1:DataFrames.nrow(locs)`: channel indices to plot, default is all channels
- `sch::Union{Int64, Vector{Int64}, AbstractUnitRange{Int64}}=0`: significant channel indices to highlight
- `ch_labels::Bool=true`: if `true`, plot channel labels
- `head_labels::Bool=true`: if `true`, plot head labels
- `mono::Bool=false`: if `true`, use a monochrome palette
- `cart::Bool=false`: if `true`, use Cartesian coordinates, otherwise use spherical coordinates
- `cam::Tuple{Real, Real}=(20, 45)`: camera position as (XY plane angle, XZ plane angle) in degrees
- `mesh_type::Symbol=:disabled`: type of mesh to plot:
    - `:disabled`: no mesh
    - `:brain`: brain mesh (ICBM152 cortex)
    - `:head`: head mesh (ICBM152 scalp)
- `mesh_alpha::Float64=0.95`: mesh opacity (0.0-1.0, higher = more opaque)
- `gui::Bool=true`: if `true`, keep window open and interactive

# Returns

- `GLMakie.Figure`: the plotted figure
"""
function plot_locs3d(
    locs::DataFrame;
    ch::Union{Int64, Vector{Int64}, AbstractUnitRange{Int64}} = 1:DataFrames.nrow(locs),
    sch::Union{Int64, Vector{Int64}, AbstractUnitRange{Int64}} = 0,
    ch_labels::Bool = true,
    head_labels::Bool = true,
    mono::Bool = false,
    cart::Bool = false,
    cam::Tuple{Real, Real} = (20, 45),
    mesh_type::Symbol = :disabled,
    mesh_alpha::Float64 = 0.95,
    gui::Bool = true,
)::GLMakie.Figure
    # locations are stored in their original units: scale the montage to the unit sphere
    locs = _locs_unit(locs)
    # validate
    _check_var(mesh_type, [:disabled, :brain, :head], "mesh_type")
    _in(mesh_alpha, (0.0, 1.0), "mesh_alpha")

    # set color palette
    pal = _palette(:darktest; mono = mono)
    effective_alpha = mesh_type === :head ? 1.0 : mesh_alpha

    if cart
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
    rd = [sqrt(loc_x[i]^2 + loc_y[i]^2 + loc_z[i]^2) for i in ch]
    rd = Base.filter(x -> isfinite(x) && x > 0, rd)
    head_r = isempty(rd) ? 1.0 : median(rd)
    msh = nothing
    mesh_type !== :disabled &&
        (msh = getproperty(_locs3d_template(), mesh_type).vertices .* head_r)

    if maximum(abs.(locs.loc_x)) < 1.2 &&
       maximum(abs.(locs.loc_y)) < 1.2 &&
       maximum(abs.(locs.loc_z)) < 1.2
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
    mesh_type !== :disabled && GLMakie.mesh!(
        msh,
        getproperty(_locs3d_template(), mesh_type).faces;
        alpha = effective_alpha,
        color = :gray,
    )

    ch_n = length(ch)
    cmap = _trace_colors(ch_n; mono = mono)

    # markers of all channels (selected ones in color); color index = position in ch,
    # as in plot_locs()
    sch_set = Set(sch)
    for (i, idx) in enumerate(ch)
        if idx in sch_set
            GLMakie.scatter!(
                loc_x[idx], loc_y[idx], loc_z[idx];
                markersize  = marker_size,
                color       = mono ? :gray : cmap[i],
                colormap    = pal,
                colorrange  = 1:ch_n,
                strokewidth = 1,
                strokecolor = :black,
            )
        else
            GLMakie.scatter!(
                loc_x[idx], loc_y[idx], loc_z[idx];
                markersize  = marker_size,
                color       = :gray,
                strokewidth = 1,
                strokecolor = :black,
            )
        end
    end

    # labels of the selected channels are drawn separately
    ch = setdiff(ch, sch)

    if ch_labels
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

    head_labels && _draw_head_labels!(ax; font_size = font_size, scale = head_r)

    # keyboard shortcuts: views and saving
    _view_keys!(fig, ax)

    gui && _show_maximized(fig)

    return fig
end

"""
    plot_locs3d(obj; <keyword arguments>)

3D interactive preview of channel locations from a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `sch::Union{String, Vector{String}, Regex}`: significant channels to highlight
- `ch_labels::Bool=true`: if `true`, plot channel labels
- `head_labels::Bool=true`: if `true`, plot head labels
- `cart::Bool=false`: if `true`, use Cartesian coordinates, otherwise use polar coordinates for XY plane and spherical coordinates for XZ and YZ planes
- `cam::Tuple{Real, Real}=(20, 45)`: camera position as (XY plane angle, XZ plane angle) in degrees
- `mesh_type::Symbol=:disabled`: type of mesh to plot:
    - `:disabled`: no mesh
    - `:brain`: brain mesh (ICBM152 cortex)
    - `:head`: head mesh (ICBM152 scalp)
- `mesh_alpha::Float64=0.95`: mesh opacity (0.0-1.0, higher = more opaque)
- `gui::Bool=true`: if `true`, keep window open and interactive

# Returns

- `GLMakie.Figure`: the plotted figure
"""
function plot_locs3d(
    obj::NeuroAnalyzer.NEURO;
    ch::Union{String, Vector{String}, Regex},
    sch::Union{String, Vector{String}, Regex} = "",
    ch_labels::Bool = true,
    head_labels::Bool = false,
    cart::Bool = false,
    mono::Bool = false,
    cam::Tuple{Real, Real} = (20, 45),
    mesh_type::Symbol = :disabled,
    mesh_alpha::Float64 = 0.95,
    gui::Bool = true,
)::GLMakie.Figure
    # validate
    # (currently EEG channels only)
    _check_chtype(obj, "eeg")

    # resolve channel names to integer indices
    ch   = get_channel(obj; ch = ch)
    chs  = intersect(obj.locs[!, :label], labels(obj)[ch])
    locs = Base.filter(:label => in(chs), _locs_unit(obj.locs))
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
        ch_labels   = ch_labels,
        head_labels = head_labels,
        mono        = mono,
        cart        = cart,
        cam         = cam,
        mesh_type   = mesh_type,
        mesh_alpha  = mesh_alpha,
        gui         = gui,
    )
end
