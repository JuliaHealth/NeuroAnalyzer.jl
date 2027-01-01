"""
    plot(srf; <keyword arguments>)

Plot a triangulated surface (e.g. scalp, skull, brain), optionally colored by per-vertex values.

With `gui = true` the plot is shown in an interactive window: rotate (left mouse button), zoom (mouse wheel), pan (right mouse button) and keyboard shortcuts: `HOME` (initial view), `r` (right), `l` (left), `f` (front), `b` (back), `t` (top), `s` (save as PNG). Views assume RAS-oriented coordinates (x: right, y: anterior, z: superior).

# Arguments

- `srf::NeuroAnalyzer.SURFACE`: surface
- `values::Union{Nothing, Symbol}=nothing`: per-vertex values to color the surface (key of `srf.values`); `nothing`: uniform `color`; atlas labels (`surface_annot!()`) are shown in the colors of the regions
- `component::Int64=0`: component of multi-component values (e.g. a vector field); 0: magnitude (norm) of all components
- `color::Symbol=:gray`: surface color (if `values = nothing`)
- `cmap::Symbol=:viridis`: color map (if `values` is given)
- `clim::Union{Nothing, Tuple{Real, Real}}=nothing`: color limits; `nothing`: minimum and maximum of the values
- `nan_color::Symbol=:lightgray`: color of the vertices whose values are `NaN`
- `weights::Union{Nothing, AbstractVector{<:Real}}=nothing`: per-vertex weights (0–1) of the colors of `values`, blended with `nan_color` (0: `nan_color`), e.g. the coverage of the electrodes in `plot_topo3d()`; `nothing`: no blending
- `cb::Bool=true`: show colorbar (if `values` is given)
- `cb_title::String=""`: colorbar title
- `alpha::Float64=1.0`: opacity (0.0-1.0)
- `axes::Bool=false`: show axes (coordinates in mm)
- `cam::Tuple{Real, Real}=(20, 45)`: camera position as (elevation, azimuth) in degrees
- `title::String=""`: plot title
- `gui::Bool=true`: if `true`, keep window open and interactive
- `dipole::Union{Nothing, NeuroAnalyzer.DIPOLE}=nothing`: dipole (`dipole_fit()`) drawn with the surface: position (sphere) and moment (arrow, 12 mm for the largest moment); use `alpha < 1` to see dipoles inside the surface
- `t::Int64=1`: time point of `dipole` (column of the moments; row of the positions of a moving dipole); 0: all time points (moving dipole: all positions, colored by the goodness of fit)
- `trans::Union{Nothing, AbstractMatrix{<:Real}}=nothing`: 4×4 transform (mm) from the frame of `dipole` to the frame of the surface, e.g. the head → MRI transform of the coregistration (`coregister()`, `import_trans()`)
- `landmarks::Union{Nothing, DataFrame}=nothing`: anatomical landmarks of the surface (`import_landmarks()`, in the frame of the surface), instead of `trans`: the head frame of the dipole is the head frame of these landmarks (`inv(head_frame(landmarks))`); without `trans` and `landmarks`, the dipole must be in the frame of the surface

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true` (the figure is shown in the interactive window)

# See also

`plot(mri)`, `plot(mri; type = :volume)`, `import_surf()`, `surface_annot!()`, `stc_surface()`

# Examples

```julia
srf = import_surf("lh.pial")
plot(srf; color = :lightgray, gui = false)
```
"""
function plot(srf::NA.SURFACE; kwargs...)::Union{Nothing, GLMakie.Figure}
    return _plot_surface(srf; kwargs...)
end

function _plot_surface(
    srf::NA.SURFACE;
    values::Union{Nothing, Symbol} = nothing,
    component::Int64 = 0,
    color::Symbol = :gray,
    cmap::Symbol = :viridis,
    clim::Union{Nothing, Tuple{Real, Real}} = nothing,
    nan_color::Symbol = :lightgray,
    weights::Union{Nothing, AbstractVector{<:Real}} = nothing,
    cb::Bool = true,
    cb_title::String = "",
    alpha::Float64 = 1.0,
    axes::Bool = false,
    cam::Tuple{Real, Real} = (20, 45),
    title::String = "",
    gui::Bool = true,
    dipole::Union{Nothing, NA.DIPOLE} = nothing,
    t::Int64 = 1,
    trans::Union{Nothing, AbstractMatrix{<:Real}} = nothing,
    landmarks::Union{Nothing, DataFrame} = nothing,
)::Union{Nothing, GLMakie.Figure}
    # validate
    _in(alpha, (0.0, 1.0), "alpha")
    dp =
        isnothing(dipole) ? nothing :
        _dipole_points(dipole, t, srf.frame; trans = trans, landmarks = landmarks)
    isnothing(clim) || clim[1] < clim[2] ||
        throw(ArgumentError("clim[1] must be < clim[2]."))
    if !isnothing(weights)
        isnothing(values) && throw(ArgumentError("weights are used only with values."))
        length(weights) == size(srf.vertices, 1) ||
            throw(
                ArgumentError(
                    "weights must have $(size(srf.vertices, 1)) elements (one per vertex).",
                ),
            )
        all(w -> 0 <= w <= 1, weights) || throw(ArgumentError("weights must be in [0, 1]."))
    end
    vals = nothing
    if !isnothing(values)
        haskey(srf.values, values) || throw(
            ArgumentError(
                "values must be one of: $(join(":" .* string.(sort(collect(keys(srf.values)))), ", ")).",
            ),
        )
        x = srf.values[values]
        0 <= component <= size(x, 2) ||
            throw(ArgumentError("component must be in [0, $(size(x, 2))]."))
        vals = if component > 0
            x[:, component]
        elseif size(x, 2) == 1
            x[:, 1]
        else
            [LinearAlgebra.norm(r) for r in eachrow(x)]
        end
        # (NaN: vertices without a value, drawn in nan_color)
        fv = Base.filter(isfinite, vals)
        isempty(fv) && throw(ArgumentError("values :$values has no finite values."))
        isnothing(clim) && (clim = extrema(fv))
        clim[1] < clim[2] || (clim = (clim[1], clim[1] + 1))
    end

    # prepare plot
    fig, ax = _surface_axis("plot(): surface"; title, axes, cam)

    # atlas labels (surface_annot!()): regions in their colors, vertices without a region gray
    regions =
        isnothing(values) ? nothing :
        get(get(srf.header, :regions, Dict()), values, nothing)
    if isnothing(vals)
        GLMakie.mesh!(
            ax,
            srf.vertices,
            srf.faces;
            color = color,
            alpha = alpha,
            transparency = alpha < 1,
        )
    elseif !isnothing(regions)
        rc = [
            GLMakie.RGBAf(r / 255, g / 255, b / 255, alpha) for
            (r, g, b) in zip(regions.r, regions.g, regions.b)
        ]
        vc = [
            1 <= l <= length(rc) ? rc[Int(l)] : GLMakie.RGBAf(0.6, 0.6, 0.6, alpha) for
            l in vals
        ]
        GLMakie.mesh!(ax, srf.vertices, srf.faces; color = vc, transparency = alpha < 1)
    elseif !isnothing(weights)
        # colors of the values blended with nan_color by the weights
        cg = GLMakie.cgrad(cmap)
        nc = GLMakie.to_color(nan_color)
        vc = map(vals, weights) do v, w
            isfinite(v) || return GLMakie.RGBAf(nc.r, nc.g, nc.b, alpha)
            c = cg[clamp((v - clim[1]) / (clim[2] - clim[1]), 0, 1)]
            return GLMakie.RGBAf(
                w * c.r + (1 - w) * nc.r,
                w * c.g + (1 - w) * nc.g,
                w * c.b + (1 - w) * nc.b,
                alpha,
            )
        end
        GLMakie.mesh!(ax, srf.vertices, srf.faces; color = vc, transparency = alpha < 1)
        cb && _colorbar!(
            fig[1, 2];
            ax = ax,
            colormap = cmap,
            limits = clim,
            label = cb_title,
            labelsize = 16,
        )
    else
        m = GLMakie.mesh!(
            ax,
            srf.vertices,
            srf.faces;
            color = vals,
            colormap = cmap,
            colorrange = clim,
            nan_color = nan_color,
            alpha = alpha,
            transparency = alpha < 1,
        )
        cb && _colorbar!(fig[1, 2], m; ax = ax, label = cb_title, labelsize = 16)
    end

    # dipole: position and moment
    if !isnothing(dp)
        col = _dipole_colors(size(dp.pos, 1), dp.gof)
        arr = _dipole_arrows(dp.q, 12)
        pts = GLMakie.Point3f.(eachrow(dp.pos))
        GLMakie.meshscatter!(
            ax,
            pts;
            markersize = 1.5,
            color = col,
            colormap = :viridis,
            colorrange = (0, 1),
        )
        GLMakie.arrows3d!(
            ax,
            pts,
            GLMakie.Vec3f.(eachrow(arr));
            color = col,
            colormap = :viridis,
            colorrange = (0, 1),
            shaftradius = 0.4,
            tipradius = 1.2,
            tiplength = 3,
        )
    end

    _view_keys!(fig, ax)
    gui && _show_maximized(fig)

    return gui ? nothing : fig
end

# figure and 3D axis (mm) of the plots of surfaces; `wtitle`: title of the window
function _surface_axis(
    wtitle::String;
    title::String,
    axes::Bool,
    cam::Tuple{Real, Real},
)::Tuple{GLMakie.Figure, GLMakie.Axis3}
    GLMakie.activate!(; title = wtitle)
    fig = GLMakie.Figure(; size = (850, 850))
    ax = GLMakie.Axis3(
        fig[1, 1];
        viewmode = :free,
        clip = false,
        xlabel = "x [mm]",
        ylabel = "y [mm]",
        zlabel = "z [mm]",
        title = title,
        aspect = :data,
        elevation = deg2rad(cam[1]),
        azimuth = deg2rad(cam[2]),
    )
    axes || GLMakie.hidedecorations!(ax)
    axes || GLMakie.hidespines!(ax)
    return fig, ax
end

# keyboard shortcuts of the 3D plots: views (RAS-oriented coordinates) and saving;
# HOME: the initial view of the plot (camera at the time of the call), without zoom and translation
function _view_keys!(fig::GLMakie.Figure, ax::GLMakie.Axis3)::Nothing
    home = (rad2deg(ax.elevation[]), rad2deg(ax.azimuth[]))
    on(events(fig).keyboardbutton) do event
        if event.action == Keyboard.press
            new_pov = nothing
            event.key == Keyboard.home && (new_pov = home)
            event.key == Keyboard.r && (new_pov = (10, 10))
            event.key == Keyboard.l && (new_pov = (10, 190))
            event.key == Keyboard.f && (new_pov = (10, 100))
            event.key == Keyboard.b && (new_pov = (10, 280))
            event.key == Keyboard.t && (new_pov = (90, 270))
            # in a task: the window is still refreshed while the dialog is open
            event.key == Keyboard.s && @async try
                _save_figure(fig)
            catch err
                _warn("Image could not be saved: $(sprint(showerror, err))")
            end
            if !isnothing(new_pov)
                ax.elevation[] = deg2rad(new_pov[1])
                ax.azimuth[]   = deg2rad(new_pov[2])
            end
            # default view: also no zoom and no translation (viewmode = :free)
            if event.key == Keyboard.home
                ax.zoom_mult[]   = 1.0
                ax.axis_offset[] = GLMakie.Vec2d(0)
            end
        end
    end
    return nothing
end
