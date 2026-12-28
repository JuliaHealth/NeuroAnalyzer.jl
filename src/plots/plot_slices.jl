export plot_slices

"""
    plot_slices(mri; <keyword arguments>)

Plot three orthogonal slices (sagittal, coronal, axial) of an MRI volume through a point.

The volume is shown in the closest RAS orientation: the voxel axes are permuted and flipped (no resampling), so the left hemisphere is on the left (neurological convention) and anterior/superior are up or right. Axes are in mm along the closest RAS axes (approximate for oblique volumes).

# Arguments

- `mri::NeuroAnalyzer.MRI`: MRI volume(s)
- `pos::Union{Nothing, AbstractVector{<:Real}}=nothing`: point (x, y, z in mm, in the frame of the volume) the slices pass through; if it is outside the volume, the centre of the volume is used; `nothing`: the position of `dipole` (the first one with `t = 0`), otherwise `[0, 0, 0]`
- `volume::Int64=1`: volume to plot
- `cmap::Symbol=:grays`: color map
- `clim::Union{Nothing, Tuple{Real, Real}}=nothing`: intensity limits; `nothing`: minimum and maximum of the volume
- `crosshair::Bool=true`: mark `pos` in each slice
- `cb::Bool=false`: show colorbar
- `title::String=""`: plot title
- `dipole::Union{Nothing, NeuroAnalyzer.DIPOLE}=nothing`: dipole (`dipole_fit()`) drawn in the slices: position (dot) and moment projected onto the slice (arrow, 20 mm for the largest moment)
- `t::Int64=1`: time point of `dipole` (column of the moments; row of the positions of a moving dipole); 0: all time points (moving dipole: all positions, colored by the goodness of fit)
- `trans::Union{Nothing, AbstractMatrix{<:Real}}=nothing`: 4×4 transform (mm) from the frame of `dipole` to the frame of the volume, e.g. the head → MRI transform of the coregistration (`coregister()`, `import_trans()`)
- `landmarks::Union{Nothing, DataFrame}=nothing`: anatomical landmarks of the volume (`import_landmarks()`, in the frame of the volume), instead of `trans`: the head frame of the dipole is the head frame of these landmarks (`inv(head_frame(landmarks))`); without `trans` and `landmarks`, the dipole must be in the frame of the volume

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`plot_volume()`, `plot_surface()`, `import_nifti()`, `import_mgh()`

# Examples

```julia
mri = import_mgh("T1.mgz")
plot_slices(mri; pos = [0, 0, 20])
```
"""
function plot_slices(
    mri::NA.MRI;
    pos::Union{Nothing, AbstractVector{<:Real}} = nothing,
    volume::Int64 = 1,
    cmap::Symbol = :grays,
    clim::Union{Nothing, Tuple{Real, Real}} = nothing,
    crosshair::Bool = true,
    cb::Bool = false,
    title::String = "",
    dipole::Union{Nothing, NA.DIPOLE} = nothing,
    t::Int64 = 1,
    trans::Union{Nothing, AbstractMatrix{<:Real}} = nothing,
    landmarks::Union{Nothing, DataFrame} = nothing,
)::GLMakie.Figure
    # validate
    dp =
        isnothing(dipole) ? nothing :
        _dipole_points(dipole, t, mri.frame; trans = trans, landmarks = landmarks)
    if isnothing(pos)
        pos =
            isnothing(dp) ? [0, 0, 0] :
            dp.pos[length(dp.gof) == size(dp.pos, 1) ? argmax(dp.gof) : 1, :]
    end
    length(pos) == 3 || throw(ArgumentError("pos must have 3 coordinates (x, y, z)."))
    1 <= volume <= size(mri.data, 4) ||
        throw(ArgumentError("volume must be in [1, $(size(mri.data, 4))]."))
    isnothing(clim) || clim[1] < clim[2] ||
        throw(ArgumentError("clim[1] must be < clim[2]."))

    v, a = _mri_ras(mri, volume)
    sz = size(v)

    # slice indices (1-based) of pos; outside the volume: centre
    p = round.(Int, (inv(a) * [Float64.(pos); 1])[1:3]) .+ 1
    if !all(1 .<= p .<= sz)
        _info("pos is outside the volume, the centre of the volume is used")
        p = (sz .+ 1) .÷ 2
    end

    # mm along the display axes (diagonal of the reoriented affine)
    ax_mm = [a[d, 4] .+ a[d, d] .* (0:(sz[d] - 1)) for d = 1:3]
    clim = isnothing(clim) ? extrema(v) : clim
    clim[1] < clim[2] || (clim = (clim[1], clim[1] + 1))

    # prepare plot
    GLMakie.activate!(; title = "plot_slices()")
    fig = GLMakie.Figure(; size = (1200, 450))
    views = (
        ("sagittal", 2, 3, v[p[1], :, :], "y [mm] (P → A)", "z [mm] (I → S)"),
        ("coronal", 1, 3, v[:, p[2], :], "x [mm] (L → R)", "z [mm] (I → S)"),
        ("axial", 1, 2, v[:, :, p[3]], "x [mm] (L → R)", "y [mm] (P → A)"),
    )
    hm = nothing
    axs = GLMakie.Axis[]
    for (n, (vt, dx, dy, s, xl, yl)) in enumerate(views)
        ax = GLMakie.Axis(
            fig[1, n];
            title  = vt,
            xlabel = xl,
            ylabel = yl,
            aspect = DataAspect(),
            _AXIS_LOCK_KWARGS...,
        )
        push!(axs, ax)
        _style_axis!(ax)
        # the diagonal of the reoriented affine is positive: mm increase with the index
        x = ax_mm[dx]
        y = ax_mm[dy]
        hm = GLMakie.heatmap!(ax, x, y, s; colormap = cmap, colorrange = clim)
        if crosshair
            GLMakie.vlines!(ax, x[p[dx]]; color = (:red, 0.6), linewidth = 1)
            GLMakie.hlines!(ax, y[p[dy]]; color = (:red, 0.6), linewidth = 1)
        end
        # dipole: position and moment in the plane of the slice
        if !isnothing(dp)
            n_d = size(dp.pos, 1)
            col = _dipole_colors(n_d, dp.gof)
            arr = _dipole_arrows(dp.q, 20)
            GLMakie.arrows2d!(
                ax,
                GLMakie.Point2f.(dp.pos[:, dx], dp.pos[:, dy]),
                GLMakie.Vec2f.(arr[:, dx], arr[:, dy]);
                color = col,
                colormap = :viridis,
                colorrange = (0, 1),
                shaftwidth = 2,
                tipwidth = 8,
                tiplength = 8,
            )
            GLMakie.scatter!(
                ax,
                dp.pos[:, dx],
                dp.pos[:, dy];
                color = col,
                colormap = :viridis,
                colorrange = (0, 1),
                markersize = 10,
                strokewidth = 1,
                strokecolor = :white,
            )
        end
    end
    cb && _colorbar!(fig[1, 4], hm; ax = axs, labelsize = 16)
    title == "" || GLMakie.Label(fig[0, :], title; fontsize = 20)

    return fig
end

# voxel data of volume `vol` and the affine in the closest RAS orientation: voxel axes
# permuted and flipped (no resampling) so that the diagonal of the affine is positive
function _mri_ras(
    mri::NA.MRI,
    vol::Int64,
)::Tuple{Array{Float32, 3}, Matrix{Float64}}
    r = mri.affine[1:3, 1:3]
    # RAS axis closest to each voxel axis; each RAS axis used once
    ax = zeros(Int64, 3)
    w = abs.(r ./ sqrt.(sum(abs2, r; dims = 1)))
    for _ = 1:3
        i, j = Tuple(argmax(w))
        ax[j] = i
        w[i, :] .= -1
        w[:, j] .= -1
    end
    perm = invperm(ax)
    v = permutedims(mri.data[:, :, :, vol], perm)
    a = mri.affine[:, [perm; 4]]
    for d = 1:3
        if a[d, d] < 0
            v = reverse(v; dims = d)
            a[:, 4] .+= a[:, d] .* (size(v, d) - 1)
            a[:, d] .*= -1
        end
    end
    return v, a
end
