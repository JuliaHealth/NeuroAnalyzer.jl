export plot_dipole2d

# positions (n × 3) and moments (3 × n) of time point t (0: all time points) and their goodness of fit
function _dipole_points(d::NeuroAnalyzer.DIPOLE, t::Int64)
    nt = size(d.q, 2)
    0 <= t <= nt || throw(ArgumentError("t must be in [0, $nt] (0: all time points)."))
    ts = t == 0 ? (1:nt) : (t:t)
    pos = permutedims(reduce(hcat, [_dipole_at(d, k)[1] for k in ts]))
    q = reduce(hcat, [_dipole_at(d, k)[2] for k in ts])
    gof = length(d.gof) == nt ? d.gof[ts] : fill(isempty(d.gof) ? NaN : d.gof[1], length(ts))
    return pos, q, gof
end

# positions and moments in the frame of an MRI or surfaces (head frame → MRI with head_mri)
function _dipole_to(d::NeuroAnalyzer.DIPOLE, pos::AbstractMatrix, q::AbstractMatrix, frame::Symbol, head_mri)
    d.frame === frame && return Matrix{Float64}(pos), Matrix{Float64}(q)
    (d.frame === :head && !isnothing(head_mri)) || throw(
        ArgumentError("The dipole (frame :$(d.frame)) and the anatomy (frame :$frame) are in different frames: head_mri (head → MRI transform) is needed."),
    )
    _check_transform(head_mri)
    return _apply_transform(head_mri, pos), head_mri[1:3, 1:3] * q
end

"""
    plot_dipole2d(d; <keyword arguments>)

Plot a dipole in 2D views: on a schematic head (top, side and rear views, the head outlines of `plot_locs()`) or on the MRI of the subject (sagittal, coronal and axial slices through the dipole).

The position is marked with a dot and the moment with a line (direction; length proportional to the amplitude, relative to the largest amplitude). On the schematic head, positions are normalized to the head sphere of the dipole (`(pos - sphere_center) / sphere_radius`: the fitted sphere of the electrodes of a spherical model, the sphere fitted to the inner skull of a BEM model). With `t = 0`, all time points of a dipole are shown (moving dipole: the trajectory), colored by the goodness of fit.

# Arguments

- `d::NeuroAnalyzer.DIPOLE`: dipole (`dipole_fit()`)
- `t::Int64=1`: time point to plot; `0`: all time points
- `mri::Union{Nothing, NeuroAnalyzer.MRI}=nothing`: MRI of the subject (e.g. `import_mgh(file_name; tkr = true)`); `nothing`: schematic head
- `head_mri::Union{Nothing, AbstractMatrix{<:Real}}=nothing`: 4×4 transform (mm) from the head frame (dipoles of `dipole_fit()` with a BEM model) to the frame of `mri` (`coregister()`, `import_trans()`)
- `qlength::Real=20`: length (mm) of the moment line of the largest amplitude on the MRI

# Returns

- `GLMakie.Figure`: the plotted figure
"""
function plot_dipole2d(
    d::NeuroAnalyzer.DIPOLE;
    t::Int64 = 1,
    mri::Union{Nothing, NeuroAnalyzer.MRI} = nothing,
    head_mri::Union{Nothing, AbstractMatrix{<:Real}} = nothing,
    qlength::Real = 20,
)::GLMakie.Figure
    pos, q, gof = _dipole_points(d, t)
    qmax = maximum(LinearAlgebra.norm.(eachcol(q)))
    qmax > 0 || (qmax = 1.0)
    multi = size(pos, 1) > 1
    color = multi && all(isfinite, gof) ? gof : fill(1.0, size(pos, 1))
    crange = multi && all(isfinite, gof) && maximum(gof) > minimum(gof) ? extrema(gof) : (0.0, 1.0)

    if !isnothing(mri)
        # MRI slices through the (first) dipole
        p, qm = _dipole_to(d, pos, q, mri.frame, head_mri)
        fig = plot_slices(mri; pos = p[1, :], crosshair = false)
        axs = filter(c -> c isa GLMakie.Axis, fig.content)
        # (horizontal, vertical) coordinates of the sagittal, coronal and axial views
        views = ((2, 3), (1, 3), (1, 2))
        for (ax, (h, v)) in zip(axs, views)
            GLMakie.scatter!(ax, p[:, h], p[:, v]; color = color, colormap = :plasma, colorrange = crange, markersize = 12, strokewidth = 1, strokecolor = :white)
            for k in axes(p, 1)
                e = p[k, :] .+ qlength .* qm[:, k] ./ qmax
                GLMakie.lines!(ax, [p[k, h], e[h]], [p[k, v], e[v]]; color = :red, linewidth = 3)
            end
        end
        return fig
    end

    # schematic head: normalized to the head sphere of the dipole
    P = (pos .- d.sphere_center') ./ d.sphere_radius
    Q = 0.5 .* q ./ qmax

    GLMakie.activate!(; title = "plot_dipole2d()")
    fig = GLMakie.Figure(; size = (1200, 400))
    # head outlines of plot_locs(): top view (nose up), side view from the right (nose on the
    # right), rear view (subject's right on the right)
    titles = ("Top view", "Side view", "Rear view")
    views = ((1, 2, :xy), (2, 3, :yz), (1, 3, :xz))
    for (n, (tt, (h, v, plane))) in enumerate(zip(titles, views))
        ax = GLMakie.Axis(fig[1, n]; aspect = DataAspect(), title = tt, _AXIS_LOCK_KWARGS...)
        hidedecorations!(ax)
        hidespines!(ax)
        GLMakie.xlims!(ax, -1.4, 1.4)
        GLMakie.ylims!(ax, -1.4, 1.4)
        _style_axis!(ax)
        _draw_head_outline!(ax; plane = plane, lw = 2)
        GLMakie.scatter!(ax, P[:, h], P[:, v]; color = color, colormap = :plasma, colorrange = crange, markersize = 15, strokewidth = 1, strokecolor = :black)
        for k in axes(P, 1)
            GLMakie.lines!(ax, [P[k, h], P[k, h] + Q[h, k]], [P[k, v], P[k, v] + Q[v, k]]; color = :red, linewidth = 2)
        end
    end
    return fig
end
