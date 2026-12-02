export plot_dipole3d

# ICBM152 T1 of Brainstorm in the head frame of its fiducials (mm); loaded once
const _ICBM152_T1 = Ref{Any}(nothing)

function _icbm152_t1()::NeuroAnalyzer.MRI
    return lock(_LOCS3D_LOCK) do
        isnothing(_ICBM152_T1[]) || return _ICBM152_T1[]
        _ICBM152_T1[] = _silent() do
            f = joinpath(res_path, "icbm152", "subjectimage_T1.mat")
            m = MAT.matread(f)
            vs = Float64.(vec(m["Voxsize"]))
            R = Float64.(m["SCS"]["R"])
            T = Float64.(vec(m["SCS"]["T"]))
            # voxel (0-based) → Brainstorm MRI (mm) → SCS (mm) → RAS orientation → head frame of
            # the fiducials (as the ICBM152 surfaces of plot_locs3d())
            vox_mri = [LinearAlgebra.diagm(vs) zeros(3); 0 0 0 1]
            mri_scs = [R T; 0 0 0 1]
            als_ras = [0.0 -1 0 0; 1 0 0 0; 0 0 1 0; 0 0 0 1]
            H = head_frame(import_landmarks(f))
            cube = Float32.(m["Cube"])
            NeuroAnalyzer.MRI(
                reshape(cube, size(cube)..., 1),
                H * als_ras * mri_scs * vox_mri,
                :head,
                Dict{Symbol, Any}(:file_name => f, :template => "ICBM152"),
                String[],
            )
        end
        return _ICBM152_T1[]
    end
end

"""
    plot_dipole3d(d; <keyword arguments>)

Plot a dipole in 3D: on three orthogonal MRI slices through the dipole (drawn on the walls of a box: sagittal on the left, coronal in front, axial on the floor) or inside the head model of the subject (e.g. the BEM surfaces, the cortical surface).

The position is marked with a dot and the moment with a line (direction; length proportional to the amplitude, relative to the largest amplitude); with `project = true`, dashed lines project the dipole onto the slices. With `t = 0`, all time points of a dipole are shown (moving dipole: the trajectory), colored by the goodness of fit; the slices pass through the first one.

The default MRI is the ICBM152 template (Brainstorm) in the head frame of its fiducials (x towards RPA, y towards the nasion, z upwards, mm). Dipoles in the head frame (`dipole_fit()` with a BEM model, mm) are placed at their coordinates; dipoles of a spherical model (unit sphere or the units of the channel locations) are normalized to the head sphere of the fit (`(pos - sphere_center) / sphere_radius`) and placed in the template with the fit of the unit sphere to the head of `plot_locs3d()`. The template approximates the anatomy of the subject: use the MRI of the subject (`mri`, with `head_mri`) for an anatomical interpretation.

# Arguments

- `d::NeuroAnalyzer.DIPOLE`: dipole (`dipole_fit()`)
- `t::Int64=1`: time point to plot; `0`: all time points
- `mri::Union{Nothing, NeuroAnalyzer.MRI}=nothing`: MRI of the subject (e.g. `import_mgh(file_name; tkr = true)`); `nothing`: ICBM152 template
- `surfaces::Vector{NeuroAnalyzer.SURFACE}=NeuroAnalyzer.SURFACE[]`: surfaces of the subject in one frame (e.g. `import_bem().surfaces`, cortical surfaces), drawn transparent instead of the MRI slices
- `head_mri::Union{Nothing, AbstractMatrix{<:Real}}=nothing`: 4×4 transform (mm) from the head frame (dipoles of `dipole_fit()` with a BEM model) to the frame of `mri` or `surfaces` (`coregister()`, `import_trans()`)
- `project::Bool=true`: MRI slices: dashed lines projecting the dipole onto the slices
- `alpha::Float64=0.15`: opacity of the surfaces
- `qlength::Real=20`: length (mm) of the moment line of the largest amplitude
- `cam::Tuple{Real, Real}=(25, -50)`: camera position as (elevation, azimuth) in degrees
- `gui::Bool=true`: if `true`, keep window open and interactive (keyboard shortcuts of `plot_surface()`)

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true` (the figure is shown in the interactive window)
"""
function plot_dipole3d(
    d::NeuroAnalyzer.DIPOLE;
    t::Int64 = 1,
    mri::Union{Nothing, NeuroAnalyzer.MRI} = nothing,
    surfaces::Vector{NeuroAnalyzer.SURFACE} = NeuroAnalyzer.SURFACE[],
    head_mri::Union{Nothing, AbstractMatrix{<:Real}} = nothing,
    project::Bool = true,
    alpha::Float64 = 0.15,
    qlength::Real = 20,
    cam::Tuple{Real, Real} = (25, -50),
    gui::Bool = true,
)::Union{Nothing, GLMakie.Figure}
    _in(alpha, (0.0, 1.0), "alpha")
    isnothing(mri) || isempty(surfaces) || throw(ArgumentError("Use mri or surfaces, not both."))
    pos, q, gof = _dipole_points(d, t)
    qmax = maximum(LinearAlgebra.norm.(eachcol(q)))
    qmax > 0 || (qmax = 1.0)
    multi = size(pos, 1) > 1
    color = multi && all(isfinite, gof) ? gof : fill(1.0, size(pos, 1))
    crange = multi && all(isfinite, gof) && maximum(gof) > minimum(gof) ? extrema(gof) : (0.0, 1.0)

    GLMakie.activate!(; title = "plot_dipole3d()")
    if !isempty(surfaces)
        allequal([s.frame for s in surfaces]) || throw(ArgumentError("surfaces must be in the same frame."))
        p, qm = _dipole_to(d, pos, q, surfaces[1].frame, head_mri)
        fig = GLMakie.Figure(; size = (850, 850))
        ax = GLMakie.Axis3(fig[1, 1]; aspect = :data, elevation = deg2rad(cam[1]), azimuth = deg2rad(cam[2]))
        GLMakie.hidedecorations!(ax)
        GLMakie.hidespines!(ax)
        for s in surfaces
            GLMakie.mesh!(ax, s.vertices, s.faces; color = (:gray, alpha), transparency = true)
        end
        GLMakie.scatter!(ax, p[:, 1], p[:, 2], p[:, 3]; color = color, colormap = :plasma, colorrange = crange, markersize = 15)
        for k in axes(p, 1)
            e = p[k, :] .+ qlength .* qm[:, k] ./ qmax
            GLMakie.lines!(ax, [p[k, 1], e[1]], [p[k, 2], e[2]], [p[k, 3], e[3]]; color = :red, linewidth = 4)
        end
        _view_keys!(fig, ax)
        gui && (_show_maximized(fig); return nothing)
        return fig
    end

    # dipole in the frame of the MRI
    if !isnothing(mri)
        p, qm = _dipole_to(d, pos, q, mri.frame, head_mri)
    elseif d.frame === :head
        mri = _icbm152_t1()
        p, qm = Matrix{Float64}(pos), Matrix{Float64}(q)
    elseif d.frame === :unknown
        # spherical model: head sphere of the fit → unit sphere → template head (plot_locs3d())
        mri = _icbm152_t1()
        f = _locs3d_fit()
        p = (pos .- d.sphere_center') ./ d.sphere_radius ./ f.s' .+ f.o'
        qm = q ./ f.s
    else
        throw(ArgumentError("The dipole is in the :$(d.frame) frame: give the MRI of the subject (mri)."))
    end

    # slices through the (first) dipole on the walls of the box of the volume
    v, a = _mri_ras(mri, 1)
    sz = size(v)
    ax_mm = [a[k, 4] .+ a[k, k] .* (0:(sz[k] - 1)) for k in 1:3]
    ix = clamp.(round.(Int, (inv(a) * [p[1, :]; 1])[1:3]) .+ 1, 1, collect(sz))
    lo = [first(x) for x in ax_mm]
    hi = [last(x) for x in ax_mm]
    vmax = Float64(quantile(vec(v), 0.995))
    clim = (Float64(minimum(v)), vmax > minimum(v) ? vmax : Float64(maximum(v)) + 1)
    x, y, z = ax_mm
    fig = Figure(; backgroundcolor = :black, size = (850, 850))
    ax = Axis3(
        fig[1, 1];
        aspect = :data,
        elevation = deg2rad(cam[1]),
        azimuth = deg2rad(cam[2]),
        limits = (lo[1], hi[1], lo[2], hi[2], lo[3], hi[3]),
    )
    hidedecorations!(ax)
    hidespines!(ax)
    kw = (colormap = :grays, colorrange = clim, shading = NoShading)
    # sagittal (x = left wall), coronal (y = front wall), axial (z = floor)
    GLMakie.surface!(ax, fill(lo[1], length(y), length(z)), [b for b in y, _ in z], [c for _ in y, c in z]; color = v[ix[1], :, :], kw...)
    GLMakie.surface!(ax, [b for b in x, _ in z], fill(hi[2], length(x), length(z)), [c for _ in x, c in z]; color = v[:, ix[2], :], kw...)
    GLMakie.surface!(ax, [b for b in x, _ in y], [c for _ in x, c in y], fill(lo[3], length(x), length(y)); color = v[:, :, ix[3]], kw...)
    GLMakie.scatter!(ax, p[:, 1], p[:, 2], p[:, 3]; color = color, colormap = :plasma, colorrange = crange, markersize = 18)
    for k in axes(p, 1)
        px, py, pz = p[k, :]
        e = p[k, :] .+ qlength .* qm[:, k] ./ qmax
        GLMakie.lines!(ax, [px, e[1]], [py, e[2]], [pz, e[3]]; color = :red, linewidth = 3)
        if project
            GLMakie.lines!(ax, [px, lo[1]], [py, py], [pz, pz]; linestyle = :dash, color = :red)
            GLMakie.lines!(ax, [px, px], [py, hi[2]], [pz, pz]; linestyle = :dash, color = :red)
            GLMakie.lines!(ax, [px, px], [py, py], [pz, lo[3]]; linestyle = :dash, color = :red)
            GLMakie.scatter!(ax, [lo[1], px, px], [py, hi[2], py], [pz, pz, lo[3]]; color = :red, markersize = 8)
        end
    end
    _view_keys!(fig, ax)
    gui && (_show_maximized(fig); return nothing)
    return fig
end
