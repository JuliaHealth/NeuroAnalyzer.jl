# ICBM152 template of plot(dipole) in the head frame of its landmarks (mm): MRI volume,
# cortex and scalp; loaded once
const _DIPOLE_TEMPLATE = Ref{Any}(nothing)
const _DIPOLE_LOCK = ReentrantLock()

function _dipole_template()::@NamedTuple{mri::NA.MRI, brain::NA.SURFACE, head::NA.SURFACE}
    return lock(_DIPOLE_LOCK) do
        isnothing(_DIPOLE_TEMPLATE[]) || return _DIPOLE_TEMPLATE[]
        # no import messages for the built-in template
        _DIPOLE_TEMPLATE[] = _silent() do
            d = joinpath(res_path, "icbm152")
            t_head = head_frame(import_landmarks(joinpath(d, "subjectimage_T1.mat")))
            mri = import_bst_mri(joinpath(d, "subjectimage_T1.mat"))
            mri.affine = t_head * mri.affine
            push!(mri.history, "head_frame()")
            brain = surface_transform(
                import_bst_surf(joinpath(d, "tess_cortex_pial_low.mat")),
                t_head,
            )
            head =
                surface_transform(import_bst_surf(joinpath(d, "tess_head.mat")), t_head)
            return (; mri, brain, head)
        end
        return _DIPOLE_TEMPLATE[]
    end
end

# positions (n × 3, mm) and moments (n × 3) of a dipole in `frame`, and the goodness of fit
# of each position:
# - t > 0: time point t (row t of the positions of a moving dipole)
# - t = 0: all time points (moving dipole: all positions; fixed dipole: its position with
#   the moment of the largest magnitude)
# - frames: the same frame; `trans` (4×4, dipole frame → `frame`); `landmarks` of the
#   anatomy (head frame of the dipole → `frame` of the landmarks)
function _dipole_points(
    d::NA.DIPOLE,
    t::Int64,
    frame::Symbol;
    trans::Union{Nothing, AbstractMatrix{<:Real}} = nothing,
    landmarks::Union{Nothing, DataFrame} = nothing,
)::@NamedTuple{pos::Matrix{Float64}, q::Matrix{Float64}, gof::Vector{Float64}}
    nt = size(d.q, 2)
    np = size(d.pos, 1)
    0 <= t <= nt || throw(ArgumentError("t must be in [0, $nt]."))
    (np == 1 || np == nt) ||
        throw(ArgumentError("The dipole has $np positions for $nt time points."))
    isnothing(trans) || isnothing(landmarks) ||
        throw(ArgumentError("Give trans or landmarks, not both."))

    # selected positions and moments
    if t > 0
        r = np == 1 ? (1:1) : (t:t)
        pos = d.pos[r, :]
        q = permutedims(d.q[:, t:t])
        gof = length(d.gof) == np ? d.gof[r] : Float64[]
    elseif np == 1
        k = argmax([LinearAlgebra.norm(c) for c in eachcol(d.q)])
        pos = d.pos
        q = permutedims(d.q[:, k:k])
        gof = length(d.gof) == 1 ? d.gof : Float64[]
    else
        pos = d.pos
        q = permutedims(d.q)
        gof = length(d.gof) == np ? d.gof : Float64[]
    end
    pos = Matrix{Float64}(pos)
    q = Matrix{Float64}(q)

    # transform to `frame`
    if !isnothing(trans)
        _check_transform(trans)
        pos = _apply_transform(trans, pos)
        q = q * trans[1:3, 1:3]'
    elseif !isnothing(landmarks)
        d.frame === :head || throw(
            ArgumentError(
                "landmarks need a dipole in the head frame (frame = :head, dipole_fit() with a BEM model); dipole frame: :$(d.frame).",
            ),
        )
        lf = landmarks_frame(landmarks)
        lf === :unknown || lf === frame || frame === :unknown ||
            _warn(
                "landmarks (frame :$lf) and the anatomy (frame :$frame) are in different frames",
            )
        T = inv(head_frame(landmarks))
        pos = _apply_transform(T, pos)
        q = q * T[1:3, 1:3]'
    elseif d.frame !== frame
        throw(
            ArgumentError(
                "The dipole (frame :$(d.frame)) and the anatomy (frame :$frame) are in different frames: give the transform (trans, e.g. import_trans()) or the landmarks of the anatomy (landmarks).",
            ),
        )
    end

    return (; pos, q, gof)
end

# dipole of the spherical head model (frame :unknown: positions in the sphere of the fit)
# mapped to the head frame of the template (mm) as the channel locations of plot_locs3d():
# sphere of the fit → unit sphere → head frame; dipoles in the head frame are kept
function _dipole_head(d::NA.DIPOLE)::NA.DIPOLE
    d.frame === :head && return d
    f = _locs3d_fit()
    r = d.sphere_radius > 0 ? d.sphere_radius : 1.0
    pos = ((d.pos .- d.sphere_center') ./ r) ./ f.s' .+ f.o'
    q = d.q ./ f.s
    c = vec(f.o)
    # sphere of the template (mm): the unit sphere in the head frame
    return NA.DIPOLE(pos, q, copy(d.gof), c, mean(1 ./ f.s), :head, deepcopy(d.header))
end

# arrow vectors (n × 3) of the moments: `len` mm for the largest moment
function _dipole_arrows(q::AbstractMatrix{<:Real}, len::Real)::Matrix{Float64}
    m = maximum([LinearAlgebra.norm(r) for r in eachrow(q)]; init = 0.0)
    m > 0 || return zeros(size(q))
    return q ./ m .* len
end

# colors of the dipoles: red, or the goodness of fit (several positions)
function _dipole_colors(n::Int64, gof::Vector{Float64})
    return n > 1 && length(gof) == n ? gof : fill(:red, n)
end

"""
    plot(d; <keyword arguments>)

Plot a dipole (position: dot, moment: arrow) in the ICBM152 template head (Brainstorm), in the head frame of its anatomical landmarks (`head_frame()`).

- dipoles fitted with a BEM model (`dipole_fit()` with a head model, `frame = :head`) are drawn at their positions in the head frame of the recording: the template approximates the anatomy of the subject (use `plot(mri; dipole = d)` and `plot(srf; dipole = d)` for the MRI and the surfaces of the subject)
- dipoles of the spherical head model (`dipole_fit()` with channel locations, `DIPOLE(pos, q)`: positions in the sphere of the fit, `sphere_center`, `sphere_radius`) are mapped from the sphere to the template head as the channel locations of `plot_locs3d()` (the sphere through the electrodes)

# Arguments

- `d::NeuroAnalyzer.DIPOLE`
- `t::Int64=1`: time point (column of the moments; row of the positions of a moving dipole); 0: all time points (moving dipole: all positions, colored by the goodness of fit)
- `type::Symbol=:surface`: `:surface` (cortex inside the semi-transparent scalp, 3D) or `:slices` (sagittal, coronal and axial slices of the template MRI through the dipole)
- `alpha::Float64=0.3`: opacity of the cortex (`type = :surface`); the scalp is drawn with `alpha / 3`, `0`: no scalp
- `cam::Tuple{Real, Real}=(20, 45)`: camera position as (elevation, azimuth) in degrees (`type = :surface`)
- `title::String=""`: plot title
- `gui::Bool=true`: if `true`, keep window open and interactive (`type = :surface`)

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true` and `type = :surface` (the figure is shown in the interactive window)

# See also

`dipole_fit()`, `plot(mri)`, `plot(srf)`
"""
function plot(d::NA.DIPOLE; kwargs...)::Union{Nothing, GLMakie.Figure}
    return _plot_dipole(d; kwargs...)
end

function _plot_dipole(
    d::NA.DIPOLE;
    t::Int64 = 1,
    type::Symbol = :surface,
    alpha::Float64 = 0.3,
    cam::Tuple{Real, Real} = (20, 45),
    title::String = "",
    gui::Bool = true,
)::Union{Nothing, GLMakie.Figure}
    # validate
    _check_var(type, [:surface, :slices], "type")
    _in(alpha, (0.0, 1.0), "alpha")
    d.frame in (:head, :unknown) || throw(
        ArgumentError(
            "The dipole is in the :$(d.frame) frame: use plot(mri; dipole = d) or plot(srf; dipole = d) with the MRI or surfaces in that frame.",
        ),
    )
    # positions in the head frame of the template
    dh = _dipole_head(d)
    tpl = _dipole_template()

    if type === :slices
        return _plot_slices(tpl.mri; dipole = dh, t = t, title = title, gui = gui)
    end

    fig = _plot_surface(
        tpl.brain;
        dipole = dh,
        t = t,
        alpha = alpha,
        cam = cam,
        title = title,
        gui = false,
    )
    if alpha > 0
        ax = first(c for c in fig.content if c isa GLMakie.Axis3)
        GLMakie.mesh!(
            ax,
            tpl.head.vertices,
            tpl.head.faces;
            color = :gray,
            alpha = alpha / 3,
            transparency = true,
        )
    end
    gui && _show_maximized(fig)

    return gui ? nothing : fig
end
