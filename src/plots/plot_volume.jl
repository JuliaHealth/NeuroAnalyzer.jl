# volume in 3D, see plot(mri)
function _plot_volume(
    mri::NA.MRI;
    mode::Symbol = :slices,
    volume::Int64 = 1,
    pos::AbstractVector{<:Real} = [0, 0, 0],
    mask::Union{Nothing, NA.MRI, AbstractArray{Bool, 3}} = nothing,
    labels::Bool = false,
    lut::Union{Nothing, AbstractDict} = nothing,
    select::Union{Nothing, AbstractVector{<:Integer}} = nothing,
    cmap::Symbol = :grays,
    clim::Union{Nothing, Tuple{Real, Real}} = nothing,
    alpha::Float64 = 1.0,
    cb::Bool = false,
    axes::Bool = true,
    cam::Tuple{Real, Real} = (20, 45),
    title::String = "",
    gui::Bool = true,
)::Union{Nothing, GLMakie.Figure}
    # validate
    _check_var(mode, [:slices, :mip, :volume], "mode")
    1 <= volume <= size(mri.data, 4) ||
        throw(ArgumentError("volume must be in [1, $(size(mri.data, 4))]."))
    length(pos) == 3 || throw(ArgumentError("pos must have 3 coordinates (x, y, z)."))
    _in(alpha, (0.0, 1.0), "alpha")
    isnothing(clim) || clim[1] < clim[2] ||
        throw(ArgumentError("clim[1] must be < clim[2]."))
    labels && mode === :mip &&
        throw(ArgumentError("labels cannot be shown with mode = :mip."))
    !labels && (!isnothing(lut) || !isnothing(select)) &&
        throw(ArgumentError("lut and select require labels = true."))

    # voxels inside the mask (orientation of the file)
    sz3 = size(mri.data)[1:3]
    inside = if isnothing(mask)
        nothing
    elseif mask isa NA.MRI
        size(mask.data)[1:3] == sz3 && isapprox(mask.affine, mri.affine; atol = 1e-3) ||
            throw(ArgumentError("mask must have the voxel grid (size and affine) of mri."))
        mask.data[:, :, :, 1] .> 0
    else
        size(mask) == sz3 ||
            throw(ArgumentError("mask must have the size of the volume $(sz3)."))
        BitArray(mask)
    end
    !isnothing(inside) && !any(inside) && throw(ArgumentError("mask contains no voxels."))

    # reorient the volume and the mask to the closest RAS orientation
    vox = mri.data[:, :, :, volume]
    tmp(d) = NA.MRI(
        reshape(Float32.(d), sz3..., 1), mri.affine, mri.frame, Dict{Symbol, Any}(),
        String[],
    )
    v, a = _mri_ras(tmp(vox), 1)
    m = isnothing(inside) ? nothing : _mri_ras(tmp(inside), 1)[1] .> 0
    # data and colors
    if labels
        lv = round.(Int64, v)
        all(lv .== v) ||
            throw(ArgumentError("labels = true requires integer voxel values."))
        isnothing(m) || (lv[.!m] .= 0)
        lbl = sort(setdiff(unique(lv), 0))
        isnothing(select) || (lbl = intersect(lbl, select))
        isempty(lbl) && throw(ArgumentError("no labels to show."))
        length(lbl) <= 255 || throw(ArgumentError("at most 255 labels can be shown."))
        # label → color index 2…K+1, everything else → 1 (transparent)
        idx = Dict(l => i + 1 for (i, l) in enumerate(lbl))
        vi = Float32[get(idx, l, 1) for l in lv]
        pal = GLMakie.to_colormap(:tab20)
        cols = [
            GLMakie.RGBAf(
                GLMakie.to_color(
                    haskey(something(lut, Dict()), l) ? lut[l] :
                    pal[mod1(i, length(pal))],
                ), alpha) for (i, l) in enumerate(lbl)
        ]
        colors = [GLMakie.RGBAf(0, 0, 0, 0); cols]
    else
        vals = isnothing(m) ? v : v[m]
        clim = isnothing(clim) ? extrema(vals) : clim
        clim[1] < clim[2] || (clim = (clim[1], clim[1] + 1))
    end

    # crop to the shown voxels (mask, selected labels) with a margin of 2 voxels
    shown = labels ? vi .> 1 : m
    if !isnothing(shown)
        ci = findall(shown)
        lo = max.(Tuple(minimum(ci)) .- 2, 1)
        hi = min.(Tuple(maximum(ci)) .+ 2, size(v))
        r = ntuple(d -> lo[d]:hi[d], 3)
        v = v[r...]
        isnothing(m) || (m = m[r...])
        labels && (vi = vi[r...])
        a = copy(a)
        a[1:3, 4] .+= a[1:3, 1:3] * collect(lo .- 1)
    end
    sz = size(v)
    # voxel centres (slices) and edges (volume rendering) in mm along the display axes
    ctr = [a[d, 4] .+ a[d, d] .* (0:(sz[d] - 1)) for d = 1:3]
    edg = [(ctr[d][1] - a[d, d] / 2, ctr[d][end] + a[d, d] / 2) for d = 1:3]

    # prepare plot
    GLMakie.activate!(; title = "plot(): MRI volume")
    dark = mode !== :slices
    fig = GLMakie.Figure(;
        size = mode === :slices ? (1200, 1100) : (900, 900),
        backgroundcolor = dark ? :black : :white,
    )
    ax = GLMakie.Axis3(
        fig[1, 1];
        viewmode = :free,
        clip = false,
        xlabel = "x [mm] (L → R)",
        ylabel = "y [mm] (P → A)",
        zlabel = "z [mm] (I → S)",
        title = title,
        aspect = :data,
        elevation = deg2rad(cam[1]),
        azimuth = deg2rad(cam[2]),
        titlecolor = dark ? :white : :black,
    )
    if axes && dark
        for d in (:x, :y, :z)
            for p in
                (:labelcolor, :ticklabelcolor, :spinecolor_1, :spinecolor_2, :spinecolor_3)
                hasproperty(ax, Symbol(d, p)) && setproperty!(ax, Symbol(d, p), :white)
            end
        end
    end
    axes || GLMakie.hidedecorations!(ax)
    axes || GLMakie.hidespines!(ax)

    p = nothing
    if mode === :slices
        # slice indices (1-based) of pos; outside the volume: centre
        si = round.(Int, (inv(a) * [Float64.(pos); 1])[1:3]) .+ 1
        if !all(1 .<= si .<= sz)
            _info("pos is outside the volume, the centre of the volume is used")
            si = (sz .+ 1) .÷ 2
        end
        if labels
            vd = vi
            kw = (
                colormap = GLMakie.cgrad(colors, length(colors); categorical = true),
                colorrange = (0.5, length(colors) + 0.5),
            )
        else
            vd = copy(v)
            isnothing(m) || (vd[.!m] .= NaN32)
            kw = (
                colormap = cmap,
                colorrange = clim,
                alpha = alpha,
                nan_color = :transparent,
            )
        end
        p = GLMakie.volumeslices!(
            ax,
            ctr...,
            vd;
            kw...,
            interpolate = false,
            bbox_visible = false,
        )
        # slice indices, shared by the 3D view, the 2D views and the sliders
        idx = [GLMakie.Observable(si[d]) for d = 1:3]
        on(i -> (p.yz_index[] = i), idx[1]; update = true)
        on(i -> (p.xz_index[] = i), idx[2]; update = true)
        on(i -> (p.xy_index[] = i), idx[3]; update = true)
        # move the slices to index i along axis d: via the slider (GUI) or directly
        sliders = Ref{Any}(nothing)
        function goto!(d::Int64, i::Int64)
            i = clamp(i, 1, sz[d])
            isnothing(sliders[]) ? (idx[d][] = i) : GLMakie.set_close_to!(sliders[][d], i)
            return nothing
        end
        # 2D views: lateral (sagittal), front (coronal), top (axial)
        lbl = ("x [mm] (L → R)", "y [mm] (P → A)", "z [mm] (I → S)")
        views = (
            (fig[1, 2], "lateral (sagittal)", 1, 2, 3),
            (fig[2, 1], "front (coronal)", 2, 1, 3),
            (fig[2, 2], "top (axial)", 3, 1, 2),
        )
        for (gp, vt, d, dx, dy) in views
            ax2 = GLMakie.Axis(
                gp;
                title = vt,
                xlabel = lbl[dx],
                ylabel = lbl[dy],
                aspect = DataAspect(),
                _AXIS_LOCK_KWARGS...,
            )
            _style_axis!(ax2)
            sl = GLMakie.lift(
                i -> d == 1 ? vd[i, :, :] : d == 2 ? vd[:, i, :] : vd[:, :, i], idx[d],
            )
            GLMakie.heatmap!(ax2, ctr[dx], ctr[dy], sl; kw...)
            GLMakie.vlines!(ax2, GLMakie.lift(i -> ctr[dx][i], idx[dx]);
                color = (:red, 0.6), linewidth = 1)
            GLMakie.hlines!(ax2, GLMakie.lift(i -> ctr[dy][i], idx[dy]);
                color = (:red, 0.6), linewidth = 1)
            # click or drag (left button held): move the crosshair (and the other slices)
            # to the mouse position
            function follow!()
                mp = GLMakie.mouseposition(ax2)
                goto!(dx, round(Int, (mp[1] - ctr[dx][1]) / a[dx, dx]) + 1)
                goto!(dy, round(Int, (mp[2] - ctr[dy][1]) / a[dy, dy]) + 1)
                return nothing
            end
            dragging = Ref(false)
            on(events(ax2).mousebutton; priority = 10) do event
                event.button == Mouse.left || return Consume(false)
                if event.action == Mouse.press && GLMakie.is_mouseinside(ax2.scene)
                    dragging[] = true
                    follow!()
                    return Consume(true)
                elseif event.action == Mouse.release && dragging[]
                    dragging[] = false
                    return Consume(true)
                end
                return Consume(false)
            end
            on(events(ax2).mouseposition; priority = 10) do _
                dragging[] || return Consume(false)
                follow!()
                return Consume(true)
            end
        end
        if gui
            sg = GLMakie.SliderGrid(
                fig[3, 1:2],
                (label = "x [mm]", range = 1:sz[1], startvalue = si[1],
                    format = i -> string(round(ctr[1][i]; digits = 1))),
                (label = "y [mm]", range = 1:sz[2], startvalue = si[2],
                    format = i -> string(round(ctr[2][i]; digits = 1))),
                (label = "z [mm]", range = 1:sz[3], startvalue = si[3],
                    format = i -> string(round(ctr[3][i]; digits = 1))),
            )
            for d = 1:3
                on(i -> (idx[d][] = i), sg.sliders[d].value)
            end
            sliders[] = sg.sliders
        end
    elseif labels
        p = GLMakie.volume!(
            ax, edg..., vi;
            algorithm = :indexedabsorption,
            colormap = colors,
            interpolate = false,
            absorption = 20 * alpha,
        )
    else
        vv = copy(v)
        isnothing(m) || (vv[.!m] .= clim[1])
        if mode === :mip
            p = GLMakie.volume!(
                ax, edg..., vv;
                algorithm = :mip,
                colormap = cmap,
                colorrange = clim,
            )
        else
            # density increases with the intensity: background (low intensities) is transparent
            cm = GLMakie.to_colormap(cmap)
            cm = [
                GLMakie.RGBAf(GLMakie.RGBf(c), alpha * (i - 1) / (length(cm) - 1))
                for (i, c) in enumerate(cm)
            ]
            p = GLMakie.volume!(
                ax, edg..., vv;
                algorithm = :absorption,
                colormap = cm,
                colorrange = clim,
                absorption = 12.0,
            )
        end
    end
    if cb && !labels
        # (slices: the cell spans both rows of the views)
        _colorbar!(
            mode === :slices ? fig[1:2, 3] : fig[1, 2];
            ax = ax,
            colormap = cmap,
            limits = clim,
            labelsize = 16,
            ticklabelcolor = dark ? :white : :black,
        )
    end

    _view_keys!(fig, ax)
    gui && _show_maximized(fig)

    return gui ? nothing : fig
end
