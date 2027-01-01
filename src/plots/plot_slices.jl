"""
    plot(mri; <keyword arguments>)

Plot an MRI volume: three orthogonal slices, or in 3D.

- `type = :slices`: sagittal, coronal and axial slices through a point, e.g. the position of a dipole
- `type = :volume`: 3D plot: slices, maximum intensity projection or volume rendering, optionally restricted to a mask (e.g. the brain) or showing a segmentation (label volume, e.g. FreeSurfer `aseg.mgz`). With `gui = true` the plot is shown in an interactive window: rotate (left mouse button), zoom (mouse wheel), pan (right mouse button), sliders to move the slices in the 3D and 2D views and a click in a 2D view (or a drag with the left button held) to move the crosshair to the mouse position (`mode = :slices`) and keyboard shortcuts: `HOME` (initial view), `r` (right), `l` (left), `f` (front), `b` (back), `t` (top), `s` (save as PNG)

The volume is shown in the closest RAS orientation: the voxel axes are permuted and flipped (no resampling), so the left hemisphere is on the left (neurological convention) and anterior/superior are up or right. Axes are in mm along the closest RAS axes (approximate for oblique volumes).

# Arguments

- `mri::NeuroAnalyzer.MRI`: MRI volume(s)
- `type::Symbol=:slices`: `:slices` or `:volume`

Slices (`type = :slices`):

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
- `gui::Bool=true`: if `true`, the plot is interactive: position and intensity under the mouse cursor

3D (`type = :volume`):

- `mode::Symbol=:slices`: plot type:
    - `:slices`: sagittal, coronal and axial slices through `pos`, in 3D and in three 2D views (lateral, front, top)
    - `:mip`: maximum intensity projection (brightest voxel along each line of sight)
    - `:volume`: volume rendering (semi-transparent; low intensities and voxels outside `mask` are transparent)
- `volume::Int64=1`: volume to plot
- `pos::AbstractVector{<:Real}=[0, 0, 0]`: point (x, y, z in mm, in the frame of the volume) the slices pass through (`mode = :slices`); if it is outside the volume, the centre of the volume is used
- `mask::Union{Nothing, NeuroAnalyzer.MRI, AbstractArray{Bool, 3}}=nothing`: show only the voxels inside the mask: an `MRI` on the same voxel grid (voxels > 0, e.g. `brainmask.mgz` or a binary NIfTI mask) or a Boolean array of the size of the volume
- `labels::Bool=false`: the volume is a segmentation: voxel values are integer labels (0: background), each label is shown in its own color (`mode = :slices` or `:volume`)
- `lut::Union{Nothing, AbstractDict}=nothing`: colors of the labels (label => color, e.g. `17 => :gold`); labels not in `lut` get colors of a categorical color map
- `select::Union{Nothing, AbstractVector{<:Integer}}=nothing`: labels to show; `nothing`: all labels except 0
- `cmap::Symbol=:grays`: color map (intensities)
- `clim::Union{Nothing, Tuple{Real, Real}}=nothing`: intensity limits; `nothing`: minimum and maximum of the (masked) volume
- `alpha::Float64=1.0`: opacity (0.0-1.0) of the slices; density of the volume rendering
- `cb::Bool=false`: show colorbar (intensities)
- `axes::Bool=true`: show axes (coordinates in mm)
- `cam::Tuple{Real, Real}=(20, 45)`: camera position as (elevation, azimuth) in degrees
- `title::String=""`: plot title
- `gui::Bool=true`: if `true`, keep window open and interactive

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` for `type = :volume` with `gui = true` (the figure is shown in the interactive window)

# See also

`plot(srf)`, `plot(dipole)`, `import_nifti()`, `import_mgh()`

# Examples

```julia
mri = import_mgh("T1.mgz")
plot(mri; pos = [0, 0, 20])
plot(mri; type = :volume, mode = :mip, gui = false)
```
"""
function plot(
    mri::NA.MRI;
    type::Symbol = :slices,
    kwargs...,
)::Union{Nothing, GLMakie.Figure}
    _check_var(type, [:slices, :volume], "type")
    return type === :slices ? _plot_slices(mri; kwargs...) : _plot_volume(mri; kwargs...)
end

# three orthogonal slices, see plot(mri)
function _plot_slices(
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
    gui::Bool = true,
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
    GLMakie.activate!(; title = "plot(): MRI slices")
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
    if gui
        for ax in axs
            _hover_readout!(ax, nothing, get(mri.header, :units, ""))
        end
    end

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
