"""
    _draw_head_labels!(ax; <keyword arguments>)

Draw fiducial point labels (NAS, IN, LPA, RPA) onto a 2-D axis.

# Arguments

- `ax::GLMakie.Axis`: target axis
- `plane::Symbol`: which anatomical plane is displayed (`:xy`, `:xz`, or `:yz`); determines which coordinates of each fiducial point are used
- `font_size::Int64=8`: label font size in points
"""
function _draw_head_labels!(
    ax::GLMakie.Axis;
    plane::Symbol = :xy,
    font_size::Int64 = 8,
)::Nothing
    _check_var(plane, [:xy, :xz, :yz], "plane")
    fid_names = ["NAS", "IN", "LPA", "RPA"]
    # only the points visible in the view (otherwise NAS/IN or LPA/RPA would be drawn at the same position):
    # :xz is seen from behind (no nasion), :yz from the right (no left preauricular point)
    visible =
        plane === :xy ? fid_names :
        plane === :xz ? ["IN", "LPA", "RPA"] : ["NAS", "IN", "RPA"]
    # (eachindex of a NamedTuple gives its keys, not positions)
    for (idx, pt) in enumerate(values(NA._FIDUCIAL_POINTS))
        fid_names[idx] in visible || continue
        fid_loc_x, fid_loc_y = if plane === :xy
            pt[1], pt[2]
        elseif plane === :xz
            pt[1], pt[3]
        elseif plane === :yz
            pt[2], pt[3]
        end
        GLMakie.text!(
            ax,
            fid_loc_x, fid_loc_y;
            text     = fid_names[idx],
            fontsize = font_size,
            align    = (:center, :center),
        )
    end
    return nothing
end

# 3-D axis: labels at the landmarks of the head of plot_locs3d() (unit sphere), slightly
# outside the scalp
function _draw_head_labels!(
    ax::GLMakie.Axis3;
    font_size::Int64 = 8,
    scale::Real = 1.0,
    landmarks::AbstractDict = _locs3d_template().landmarks,
)::Nothing
    for name in ["NAS", "IN", "LPA", "RPA"]
        haskey(landmarks, name) || continue
        pt = landmarks[name] .* (1.08 * scale)
        GLMakie.text!(
            ax,
            pt[1], pt[2], pt[3];
            text     = name,
            fontsize = font_size,
            align    = (:center, :center),
        )
    end
    return nothing
end

"""
    _smooth_path(x, y; <keyword arguments>)

Interpolate a polyline with a Catmull-Rom spline (passes through every input point).

# Arguments

- `x::Vector{<:Real}`: x coordinates
- `y::Vector{<:Real}`: y coordinates
- `n::Int64=8`: number of interpolated points per segment

# Returns

- `Vector{Point2f}`
"""
function _smooth_path(x::Vector{<:Real}, y::Vector{<:Real}; n::Int64 = 8)
    # Catmull-Rom on a single coordinate vector
    function cr(v::Vector{Float32})
        w = [v[1]; v; v[end]]  # duplicate endpoints
        out = Float32[]
        for k = 1:(length(v) - 1)
            v0, v1, v2, v3 = w[k], w[k + 1], w[k + 2], w[k + 3]
            for t in range(0.0f0, 1.0f0; length = n + 1)[1:n]
                push!(
                    out,
                    0.5f0 * (
                        2.0f0 * v1 +
                        (v2 - v0) * t +
                        (2.0f0 * v0 - 5.0f0 * v1 + 4.0f0 * v2 - v3) * t^2 +
                        (3.0f0 * v1 - v0 - 3.0f0 * v2 + v3) * t^3
                    ),
                )
            end
        end
        push!(out, v[end])
        return out
    end
    return Point2f.(cr(Float32.(x)), cr(Float32.(y)))
end

"""
    _draw_head_outline!(ax; <keyword arguments>)

Draw a schematic head outline onto a 2-D axis.

The head is assumed to have unit radius centered at the origin. Set `ax.aspect = DataAspect()` on the axis, otherwise the head is drawn as an ellipse.

- `:xy` (top view, nose up): circle, nose and both ears
- `:xz` (coronal view from behind, subject's right on the right): upper head outline and both ears; the nose is not visible from behind
- `:yz` (sagittal view from the right, nose on the right): head circle, nose (bridge, tip and a short part of the underside) and the right ear (traced from a drawing); the nose extends to y ≈ 1.21, so the axis limits must include it

# Arguments

- `ax::GLMakie.Axis`: target axis
- `plane::Symbol=:xy`: `:xy`, `:xz` or `:yz`
- `lw::Real=1`: line width
- `color=:black`: line color
"""
function _draw_head_outline!(
    ax::GLMakie.Axis;
    plane::Symbol = :xy,
    lw::Real = 1,
    color = :black,
)::Nothing
    _check_var(plane, [:xy, :xz, :yz], "plane")
    kw = (linewidth = lw, color = color)

    # ear profile (top view and coronal view): right ear mirrors the left, so they cannot drift apart
    ear_x = [0.995, 1.03, 1.06, 1.1, 1.12, 1.1, 1.13, 1.09, 1.02, 0.98, 0.975]
    ear_y = [0.1, 0.15, 0.16, 0.14, 0.05, -0.1, -0.3, -0.37, -0.39, -0.33, -0.22]

    if plane === :xy
        # head circle
        θ = range(0, 2π; length = 181)
        GLMakie.lines!(ax, Point2f.(cos.(θ), sin.(θ)); kw...)
        # nose: one polyline so the tip gets a proper join
        GLMakie.lines!(ax, Point2f[(-0.2, 0.98), (0.0, 1.1), (0.2, 0.98)]; kw...)
        GLMakie.lines!(ax, _smooth_path(-ear_x, ear_y); kw...)
        GLMakie.lines!(ax, _smooth_path(ear_x, ear_y); kw...)
    elseif plane === :xz
        # upper part of the head, extended below the horizontal plane down to the ears
        θ = range(-0.6, π + 0.6; length = 181)
        GLMakie.lines!(ax, Point2f.(cos.(θ), sin.(θ)); kw...)
        # ears at the preauricular points, z ≈ -0.2
        GLMakie.lines!(ax, _smooth_path(-ear_x, ear_y); kw...)
        GLMakie.lines!(ax, _smooth_path(ear_x, ear_y); kw...)
    else
        # head circle from the nasion (z ≈ -0.19) over the top and down the back of the head, so that it
        # matches the electrode positions on the unit sphere
        θ = range(asin(-0.189), π + 0.6; length = 181)
        GLMakie.lines!(ax, Point2f.(cos.(θ), sin.(θ)); kw...)
        # nose and right ear traced from a drawing of a head profile (scaled to the head model)
        # bridge, rounded tip and a short part of the underside
        nose_y = [0.982, 1.012, 1.076, 1.15, 1.2, 1.208, 1.18, 1.12]
        nose_z = [-0.189, -0.262, -0.345, -0.444, -0.53, -0.565, -0.59, -0.615]
        GLMakie.lines!(ax, _smooth_path(nose_y, nose_z; n = 4); kw...)
        # right ear
        ear_y = [
            0.02,
            -0.043,
            -0.129,
            -0.192,
            -0.225,
            -0.235,
            -0.215,
            -0.17,
            -0.1,
            -0.02,
            0.039,
        ]
        ear_z = [
            -0.051,
            0.007,
            0.025,
            -0.029,
            -0.145,
            -0.291,
            -0.371,
            -0.455,
            -0.545,
            -0.6,
            -0.625,
        ]
        GLMakie.lines!(ax, _smooth_path(ear_y, ear_z; n = 4); kw...)
    end

    return nothing
end

"""
    _xlims(t)

Return `(floor(t[1], digits=2), ceil(t[end], digits=2))` as axis x-limits.
"""
_xlims(t::Union{AbstractVector, AbstractRange})::Tuple{Real, Real} =
    floor(t[1]; digits = 2), ceil(t[end]; digits = 2)

"""
    _ylims(s)

Return symmetric y-limits `(-m, m)` suitable for displaying signal `s`.

The magnitude `m` is derived from the signal's peak absolute value, rounded to a precision that scales with the signal's dynamic range.
"""
function _ylims(s::Union{AbstractVector, AbstractMatrix})::Tuple{Real, Real}
    peak = maximum(abs, s)

    n = peak > 100 ? 2 : peak >= 10 ? 1 : 0

    hi = ceil(Int64, round(maximum(s); digits = n))
    lo = floor(Int64, round(minimum(s); digits = n))

    # all-zero signal: provide a unit range
    hi == 0 && lo == 0 && return (-1.0, 1.0)

    # one bound is zero: make the range symmetric around zero
    lo == 0 && return (-abs(hi), abs(hi))
    hi == 0 && return (-abs(lo), abs(lo))

    # general case: use the larger absolute bound
    m = max(abs(hi), abs(lo))
    return (-m, m)
end

"""
    _ticks(t)

Return a vector of axis tick positions covering the range of `t`.

The step size is chosen based on the total range:
- ≤ 10: step 1
- ≤ 20: step 2
- ≤ 50: step 5
- > 50: step 10
"""
function _ticks(t::Union{AbstractVector, AbstractRange, Tuple{Real, Real}})::AbstractVector
    t1 = t isa Tuple ? t[1] : t[1]
    t2 = t isa Tuple ? t[2] : t[end]
    rng = t2 - t1
    step = rng > 50 ? 10 : rng > 20 ? 5 : rng > 10 ? 2 : 1
    return collect(t1:step:t2)
end

"""
    _cb_ticks(crange; n)

Return colorbar ticks: the minimum, the maximum and `n - 2` equally spaced values in between.

Labels use a fixed number of decimals chosen from the tick step, so that neighbouring labels differ (e.g. 0.23, 0.36, 0.49 for a range of 0.232–0.746); very small or very large values use 3 significant digits.

# Arguments

- `crange::Tuple{Real, Real}`: color range (minimum, maximum)
- `n::Int64=5`: number of ticks (≥ 2)

# Returns

- `Tuple{Vector{Float64}, Vector{String}}`: tick positions and labels
"""
function _cb_ticks(
    crange::Tuple{Real, Real};
    n::Int64 = 5,
)::Tuple{Vector{Float64}, Vector{String}}
    n < 2 && throw(ArgumentError("n must be ≥ 2."))
    lo, hi = Float64.(crange)
    # constant data: a single tick
    hi == lo && return ([lo], [_cb_label(lo, 3)])
    v = collect(range(lo, hi; length = n))
    step = (hi - lo) / (n - 1)
    m = max(abs(lo), abs(hi))
    lab = if m >= 1e5 || m < 1e-3
        [
            (r = round(x; sigdigits = 3) + 0.0;
                isinteger(r) && abs(r) < 1e15 ? string(round(Int64, r)) : string(r))
            for x in v
        ]
    else
        d = clamp(ceil(Int64, -log10(step)) + 1, 0, 6)
        [_cb_label(x, d) for x in v]
    end
    # the colorbar limits are compared in Float32: ticks placed exactly at the
    # limits may fall outside them and be dropped, so the end ticks are moved
    # inwards by a negligible amount (labels are not changed)
    v[1] += (hi - lo) * 1e-6
    v[end] -= (hi - lo) * 1e-6
    return (v, lab)
end

"""
    _cb_tickfun(; n)

Return a tick function for `GLMakie.Colorbar(...; ticks = _cb_tickfun())`: Makie calls it with the colorbar limits, so the ticks (see `_cb_ticks()`) always cover the actual color range, also when it is set automatically or changes.

# Arguments

- `n::Int64=5`: number of ticks (≥ 2)

# Returns

- `Function`: `(vmin, vmax) -> (positions, labels)`
"""
_cb_tickfun(; n::Int64 = 5)::Function = (vmin, vmax) -> _cb_ticks((vmin, vmax); n = n)

"""
    _colorbar!(pos, args...; ax, n, kwargs...)

Draw a colorbar with the conventions of all NeuroAnalyzer colorbars (use it for every colorbar):

- ticks at the minimum, the maximum and equally spaced values in between (`_cb_tickfun(; n)`), covering the actual color range
- as high as the plot area of the axis `ax` (the largest of several axes, e.g. MRI slices), also when the axis has a fixed aspect ratio (topographical maps, slices) and is smaller than its layout cell; centered vertically in its layout row (`tellheight = false`); 3D axes (`Axis3`): as high as the layout cell (the cell may span several rows)

# Arguments

- `pos`: layout position (e.g. `fig[1, 2]`)
- `args...`: plot object of the colors (e.g. a heatmap); none with `colormap` and `limits` in `kwargs`
- `ax`: axis (or vector of axes) of the plot
- `n::Int64=5`: number of ticks
- `kwargs...`: other attributes of `GLMakie.Colorbar` (e.g. `label`, `labelsize`, `width`); they override the defaults (e.g. `height` of a colorbar next to images of topographical maps)

# Returns

- `GLMakie.Colorbar`
"""
function _colorbar!(pos, args...; ax, n::Int64 = 5, kwargs...)
    axs = ax isa AbstractVector ? ax : [ax]
    # 3D axes fill their layout cell (no aspect gap; a height linked to their viewport would
    # feed back into the layout): the colorbar fills the cell as well
    h =
        all(a -> a isa GLMakie.Axis, axs) ?
        GLMakie.lift(
            (vps...) -> maximum(vp.widths[2] for vp in vps),
            [a.scene.viewport for a in axs]...,
        ) :
        GLMakie.Auto()
    return GLMakie.Colorbar(
        pos,
        args...;
        ticks = _cb_tickfun(; n = n),
        height = h,
        tellheight = false,
        kwargs...,
    )
end

# format x with exactly d decimals (no Printf dependency); -0.0 is shown as 0
function _cb_label(x::Real, d::Int64)::String
    d == 0 && return string(round(Int64, x))
    s = string(round(x; digits = d) + 0.0)
    occursin('e', s) && return string(round(x; sigdigits = 3) + 0.0)
    i, f = occursin('.', s) ? split(s, '.') : (s, "")
    return i * "." * rpad(f, d, '0')
end

"""
    _erpticks(t)

Return a tick vector suitable for ERP plots: 3 ticks from `floor(t[1])` to 0, then 8 more ticks from 0 to `ceil(t[end])`.

Accepts either a vector/range or a `Tuple{Real, Real}`.
"""
function _erpticks(
    t::Union{AbstractVector, AbstractRange, Tuple{Real, Real}},
)::AbstractVector
    t1 = t isa Tuple ? t[1] : t[1]
    t2 = t isa Tuple ? t[2] : t[end]
    return vcat(
        collect(range(floor(t1; digits = 2), 0; length = 3)),
        collect(range(0, ceil(t2; digits = 2); length = 9))[2:end],
    )
end

"""
    _set_defaults(xl, yl, tt, x, y, t)

Replace any `"default"` placeholder in `xl`, `yl`, `tt` with the corresponding fallback string (`x`, `y`, `t`).

# Returns

- `Tuple{String, String, String}`: `(xlabel, ylabel, title)`
"""
function _set_defaults(
    xl::String, yl::String, tt::String,
    x::String, y::String, t::String,
)::Tuple{String, String, String}
    xl == "default" && (xl = x)
    yl == "default" && (yl = y)
    tt == "default" && (tt = t)
    return xl, yl, tt
end

"""
    _bernstein(i, n; <keyword arguments>)

Return the values of the `i`-th Bernstein basis polynomial of degree `n` evaluated at `steps` evenly spaced points in [0, 1].

# Arguments

- `i::Int`: index of the basis polynomial
- `n::Int`: degree of the basis polynomial
- `steps::Int=50`: number of evaluation points

# Returns

- `Vector{Float64}`
"""
_bernstein(i::Int, n::Int; steps::Int = 50) =
    [binomial(n, i) * t^i * (1 - t)^(n - i) for t in LinRange(0, 1, steps)]

"""
    _bernstein_poly(px, py; <keyword arguments>)

Evaluate a Bézier curve defined by control points `(px[i], py[i])` at `steps` parameter values, using Bernstein polynomial basis functions.

# Arguments

- `px::AbstractVector`: x-coordinates of control points
- `py::AbstractVector`: y-coordinates of control points
- `steps::Int=50`: number of evaluation points

# Returns

- `Tuple{Vector{Float64}, Vector{Float64}}`: `(x_vals, y_vals)` along the curve

# Reference

Based on https://opensourc.es/blog/bezier-curve/
"""
function _bernstein_poly(
    px::AbstractVector,
    py::AbstractVector;
    steps::Int = 50,
)::Tuple{Vector{Float64}, Vector{Float64}}
    n = length(px) - 1
    length(px) == length(py) ||
        throw(ArgumentError("px and py must have the same length."))

    b = [_bernstein(i, n; steps = steps) for i = 0:n]
    x_vals = [sum(px[k] * b[k][t] for k = 1:(n + 1)) for t = 1:steps]
    y_vals = [sum(py[k] * b[k][t] for k = 1:(n + 1)) for t = 1:steps]
    return x_vals, y_vals
end

# position and moment of a dipole at time point t
function _dipole_at(
    d::NA.DIPOLE,
    t::Int64,
)::Tuple{Vector{Float64}, Vector{Float64}}
    1 <= t <= size(d.q, 2) || throw(ArgumentError("t must be in [1, $(size(d.q, 2))]."))
    pos = size(d.pos, 1) == 1 ? d.pos[1, :] : d.pos[t, :]
    return pos, d.q[:, t]
end

"""
    _log_flim(f, flim, frq)

For a logarithmic frequency axis (`frq = :log`) the lower frequency bound must be > 0: a bound ≤ 0 is replaced (with a warning) by the lowest positive frequency in `f`.
"""
function _log_flim(
    f::AbstractVector,
    flim::Tuple{Real, Real},
    frq::Symbol,
)::Tuple{Real, Real}
    (frq === :log && flim[1] <= 0) || return flim
    idx = findfirst(>(0), f)
    isnothing(idx) &&
        throw(ArgumentError("Logarithmic frequency axis requires positive frequencies."))
    _warn("Lower frequency bound truncated to $(f[idx]) Hz.")
    return (f[idx], flim[2])
end

"""
    _trace_colors(n; <keyword arguments>)

Colors of the traces of a multi-channel line plot (`plot_psd()`, `plot_phs()`, `plot()`).

# Arguments

- `n::Int64`: number of traces
- `mono::Bool`: monochrome palette
- `black::Bool`: all traces black (single channel, or only the mean ± 95% CI is drawn)
"""
function _trace_colors(n::Int64; mono::Bool, black::Bool = false)::Vector
    black && return fill(:black, n)
    # mono: grays from black to mid-gray (never white, which is invisible on the background)
    mono && return [GLMakie.RGBf(g, g, g) for g in range(0, _MONO_MAXGRAY; length = n)]
    return GLMakie.resample_cmap(:darktest, max(2, n))[1:n]
end

# monochrome palettes, used by all plots with `mono = true`:
# - continuous color scales (heatmaps, topographical maps, spectrograms): _MONO_CMAP
# - colors of overlaid traces (e.g. butterfly plots): _trace_colors(n; mono = true),
#   grays from black to _MONO_MAXGRAY
# (traces drawn in separate rows, e.g. signal plots, are black)
const _MONO_CMAP = :grays
const _MONO_MAXGRAY = 0.6

# line widths of the signal plots: signals (one row for each channel), markers
const _SIGNAL_LINEWIDTH = 0.75
const _MARKER_LINEWIDTH = 2
# color of the bad channels in the signal plots (a lighter gray is too pale for thin lines)
const _BAD_CH_COLOR = :gray70
# shading of the bad segments (signal, time bar) and of the rejected epochs
const _BAD_SEG_COLOR = (:red, 0.15)
const _BAD_SEG_BAR_COLOR = (:red, 0.4)
const _REJECTED_COLOR = (:black, 0.12)

# ------------------------------------------------------------------------------
# time axis of the signal plots (`time_axis`): seconds, hh:mm:ss or the time of day
# ------------------------------------------------------------------------------

# distances between the ticks (s)
const _TIME_STEPS = [
    0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 15, 30, 60, 120, 300,
    600, 900, 1800, 3600, 7200, 10800, 21600, 43200, 86400,
]

_time_axis_label(time_axis::Symbol)::String =
    time_axis === :s ? "Time [s]" :
    time_axis === :hms ? "Time [hh:mm:ss]" : "Time of day [hh:mm:ss]"

"""
    _time_parts(obj, time_axis)

Continuous parts of the signal: first and last time in the plot (s) and the number of seconds added to them in the labels of the time axis. The parts differ only for `:clock`: interruptions of the recording of a known length (`boundary` markers `"gap: … s"`) and epochs, each with its own onset.

A warning is given if there are discontinuities of an unknown length, e.g. segments cut out by `trim()`: the times after them are too early.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: plotted object
- `time_axis::Symbol`: `:s`, `:hms` or `:clock`

# Returns

- `Vector{NTuple{3, Float64}}`
"""
function _time_parts(obj::NA.NEURO, time_axis::Symbol)::Vector{NTuple{3, Float64}}
    _check_var(time_axis, [:s, :hms, :clock], "time_axis")
    time_axis === :clock || return [(-Inf, Inf, 0.0)]
    t0 = _recording_start(obj)
    isnothing(t0) && throw(
        ArgumentError(
            "The start time of the recording is not known (obj.header.recording[:recording_time]); use time_axis = :hms.",
        ),
    )
    tbl = _epochs_table(obj)
    allequal(tbl[!, :source]) || throw(
        ArgumentError(
            "The epochs are from several recordings, only the start time of one is known; use time_axis = :hms.",
        ),
    )
    onset = tbl[!, :onset]
    any(isfinite, onset) ||
        throw(ArgumentError("The onset of the signal is not known; use time_axis = :hms."))
    fs, ep_n = sr(obj), nepochs(obj)
    l = epoch_len(obj)

    # discontinuities inside the signal: position, length (NaN: unknown)
    cuts = Base.filter!(c -> 1 < c[1] < l * ep_n, _boundary_gaps(obj.markers, fs))
    # (the joints of epochs are not discontinuities: each epoch has its onset)
    ep_n > 1 && Base.filter!(c -> (c[1] - 1) % l != 0, cuts)
    any(isnan, values(cuts)) && _warn(
        "The signal has discontinuities of an unknown length (boundary markers): the time of day after them is too early.",
    )

    parts = NTuple{3, Float64}[]
    for ep = 1:ep_n
        isfinite(onset[ep]) || continue
        s1 = (ep - 1) * l + 1
        off = t0 + onset[ep] - (s1 - 1) / fs
        for s in sort!([s for s in keys(cuts) if s1 < s <= ep * l])
            isnan(cuts[s]) && continue
            push!(parts, ((s1 - 1) / fs, (s - 1) / fs, off))
            s1 = s
            off += cuts[s]
        end
        push!(parts, ((s1 - 1) / fs, ep * l / fs, off))
    end
    # parts that follow one another in the recording are joined
    out = parts[1:1]
    for p in parts[2:end]
        q = out[end]
        if abs(p[1] - q[2]) < 0.5 / fs && abs(p[3] - q[3]) < 0.5 / fs
            out[end] = (q[1], p[2], q[3])
        else
            push!(out, p)
        end
    end
    return out
end

# figure padding (left, right, bottom, top): space for the last label of the time axis (hh:mm:ss)
_signal_padding(time_axis::Symbol)::NTuple{4, Int64} =
    (10, time_axis === :s ? 20 : 45, 10, 10)

# time `v` × 10^-d s as hh:mm:ss, with `d` decimals
function _hms(v::Int64, d::Int64)::String
    s, f = divrem(v, 10^d)
    m, s = divrem(s, 60)
    h, m = divrem(m, 60)
    return join(lpad.((h, m, s), 2, '0'), ":") * (d == 0 ? "" : "." * lpad(f, d, '0'))
end

"""
    _time_ticks(parts, x1, x2; <keyword arguments>)

Ticks of a time axis from `x1` to `x2` (s), at round times (e.g. every 15 s).

# Arguments

- `parts::Vector{NTuple{3, Float64}}`: see `_time_parts()`
- `x1::Real`, `x2::Real`: limits of the axis
- `day::Bool`: time of day: begins again at 00:00:00 after 24 hours
- `n::Int64=10`: approximate largest number of ticks

# Returns

- `Tuple{Vector{Float64}, Vector{String}}`: positions, labels
"""
function _time_ticks(
    parts::Vector{NTuple{3, Float64}},
    x1::Real,
    x2::Real;
    day::Bool,
    n::Int64 = 10,
)::Tuple{Vector{Float64}, Vector{String}}
    k = findfirst(>=((x2 - x1) / n * (1 - 1e-9)), _TIME_STEPS)
    step = isnothing(k) ? _TIME_STEPS[end] : _TIME_STEPS[k]
    d = step >= 1 ? 0 : step >= 0.1 ? 1 : step >= 0.01 ? 2 : 3
    # shorter distances (between the parts): the labels would overlap
    d_min = 0.75 * (x2 - x1) / n
    pos, lab = Float64[], String[]
    for (a, b, off) in parts
        a, b = max(a, x1), min(b, x2)
        a <= b || continue
        for i in ceil(Int64, (a + off) / step - 1e-6):floor(Int64, (b + off) / step + 1e-6)
            x = clamp(i * step - off, x1, x2)
            isempty(pos) || x - pos[end] >= d_min || continue
            v = round(Int64, i * step * 10^d)
            push!(pos, x)
            push!(lab, _hms(day ? mod(v, 86400 * 10^d) : v, d))
        end
    end
    return pos, lab
end

# properties of the time axis of the signal plots; `bar`: time bar below the signal
function _time_axis_kwargs(
    parts::Vector{NTuple{3, Float64}},
    time_axis::Symbol;
    bar::Bool = false,
)::NamedTuple
    if time_axis === :s
        return bar ? (; xticks = LinearTicks(25)) : _TIME_AXIS_KWARGS
    end
    ticks(x1, x2) = _time_ticks(parts, x1, x2; day = time_axis === :clock)
    bar && return (; xticks = ticks)
    # (no minor ticks between parts with other times)
    return (;
        xticks = ticks,
        xminorticksvisible = length(parts) == 1,
        xminorticks = IntervalsBetween(5),
    )
end

# opacity of the shading of the other markers with a duration (signal, time bar)
const _MARKER_SEG_ALPHA = 0.15
const _MARKER_SEG_BAR_ALPHA = 0.3

"""
    _segment_rects(obj, sel, row, n)

Rectangles of the markers `sel` in the signal plots, from their start to their end, in seconds: over all `n` rows (marker of all channels) or over the rows of its channels. In epoched objects, a marker ends with its epoch, unless the next epoch is its continuation in the recording.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: plotted object
- `sel::AbstractVector{Bool}`: selected rows of `obj.markers`
- `row::Function`: row of the channel (number) in the plot; `nothing`: not plotted
- `n::Int64`: number of rows

# Returns

Named tuple:

- `rects::Vector{GLMakie.Rect2f}`: over the signals
- `idx::Vector{Int64}`: marker (row of `obj.markers`) of each of `rects`
- `spans::Vector{GLMakie.Rect2f}`: over the time bar (height: 0–1), one for each selected marker
"""
function _segment_rects(
    obj::NA.NEURO,
    sel::AbstractVector{Bool},
    row::Function,
    n::Int64,
)::@NamedTuple{
    rects::Vector{GLMakie.Rect2f}, idx::Vector{Int64}, spans::Vector{GLMakie.Rect2f},
}
    fs = sr(obj)
    m = obj.markers[sel, :]
    if nepochs(obj) > 1
        l = epoch_len(obj)
        m = _markers_cut(m, _epochs_cont(obj), l, fs)
    end
    lbl = labels(obj)
    rects = GLMakie.Rect2f[]
    idx = Int64[]
    spans = GLMakie.Rect2f[]
    for (i, k) in enumerate(findall(sel))
        x0 = Float32(m[i, :start])
        w = Float32(max(m[i, :length], 1 / fs))
        push!(spans, GLMakie.Rect2f(x0, 0, w, 1))
        if isempty(m[i, :channel])
            push!(rects, GLMakie.Rect2f(x0, 0.5, w, n))
            push!(idx, k)
        else
            c = Base.filter(!isnothing, [findfirst(==(l), lbl) for l in m[i, :channel]])
            for r in unique(Base.filter(!isnothing, map(row, c)))
                push!(rects, GLMakie.Rect2f(x0, r - 0.5, w, 1))
                push!(idx, k)
            end
        end
    end
    return (; rects, idx, spans)
end

# bad segments: markers of type "BAD"
_bad_segment_rects(obj::NA.NEURO, row::Function, n::Int64)::NamedTuple =
    _segment_rects(obj, obj.markers[!, :type] .== "BAD", row, n)

# other markers with a duration (longer than one sample: instantaneous events)
_marker_segments(obj::NA.NEURO)::BitVector =
    (obj.markers[!, :type] .!= "BAD") .& (obj.markers[!, :length] .* sr(obj) .> 1.5)

# shading of markers in the colors `col` of their lines; black is paler, so that it is not
# mistaken for a rejected epoch
_segment_colors(col::Vector{GLMakie.RGBAf}, alpha::Real)::Vector{GLMakie.RGBAf} = [
    GLMakie.RGBAf(c.r, c.g, c.b, iszero(c.r + c.g + c.b) ? alpha / 3 : alpha) for c in col
]

# continuous color scale `name`, or the monochrome color scale
_palette(name::Symbol; mono::Bool) = mono ? _MONO_CMAP : name

"""
    _ch_locs_inset!(fig, obj, ch, colors; <keyword arguments>)
    _ch_locs_inset!(fig, locs, clabels, colors; <keyword arguments>)

Add a head outline with the locations of the plotted channels (`plot_locs(; ps = :s)`), drawn in the colors of their traces, next to or inside the axis of `fig`. Nothing is drawn (with a warning) if locations of the channels are not available.

# Arguments

- `fig::GLMakie.Figure`: plot (axis at `fig[1, 1]`)
- `obj::NeuroAnalyzer.NEURO`: plotted object
- `ch::Union{Integer, AbstractVector{<:Integer}}`: plotted channel(s) (in the order of the traces)
- `locs::DataFrame`, `clabels::Vector{String}`: channel locations and labels of the plotted channels, instead of `obj` and `ch`
- `colors::AbstractVector`: trace colors
- `pos::Symbol=:outside`: inset position:
    - `:outside`: to the right of the axis (top-aligned)
    - `:rt`, `:lt`, `:rb`, `:lb`: inside the axis, in the right-top, left-top, right-bottom or left-bottom corner
"""
function _ch_locs_inset!(
    fig::GLMakie.Figure,
    obj::NA.NEURO,
    ch::Union{Integer, AbstractVector{<:Integer}},
    colors::AbstractVector;
    pos::Symbol = :outside,
)::Nothing
    return _ch_locs_inset!(fig, obj.locs, labels(obj)[[ch;]], colors; pos = pos)
end

function _ch_locs_inset!(
    fig::GLMakie.Figure,
    locs::DataFrame,
    clabels::Vector{String},
    colors::AbstractVector;
    pos::Symbol = :outside,
)::Nothing
    _check_var(pos, [:outside, :rt, :lt, :rb, :lb], "pos")
    loc_labels = lowercase.(String.(locs[!, :label]))
    loc_idx = [findfirst(==(lowercase(l)), loc_labels) for l in clabels]
    if isempty(loc_labels) || any(isnothing, loc_idx)
        _warn(
            "Locations of the plotted channels are not available: head inset is not drawn.",
        )
        return nothing
    end

    pl = plot_locs(
        locs;
        ch = Vector{Int64}(loc_idx),
        ch_colors = colors,
        ps = :s,
        slabels = false,
        head_labels = false,
        grid = false,
        gui = false,
    )
    _figure_inset!(fig, pl; pos = pos)

    return nothing
end

# figure `pl` rendered to an image, with the white background made transparent
function _figure_image(pl::GLMakie.Figure)::Matrix{GLMakie.RGBA{Float64}}
    img = GLMakie.colorbuffer(pl)
    # (colorbuffer gives 8-bit N0f8 colors, whose sums wrap around: convert to Float64 first)
    return map(img) do c
        r, g, b = Float64(GLMakie.red(c)), Float64(GLMakie.green(c)), Float64(GLMakie.blue(c))
        return GLMakie.RGBA(r, g, b, r + g + b > 2.97 ? 0.0 : 1.0)
    end
end

"""
    _figure_inset!(fig, pl; <keyword arguments>)

Draw figure `pl` (rendered to an image, white background made transparent) as an inset next to or inside the axis at `fig[1, 1]`.

# Arguments

- `fig::GLMakie.Figure`: main figure (axis at `fig[1, 1]`)
- `pl::GLMakie.Figure`: figure to draw as an inset
- `pos::Symbol=:outside`: inset position:
    - `:outside`: to the right of the axis (top-aligned)
    - `:rt`, `:lt`, `:rb`, `:lb`: inside the axis, in the right-top, left-top, right-bottom or left-bottom corner
- `width::Union{Nothing, Int64}=nothing`: inset width in pixels (aspect ratio is kept); `nothing`: the size of `pl`
"""
function _figure_inset!(
    fig::GLMakie.Figure,
    pl::GLMakie.Figure;
    pos::Symbol = :outside,
    width::Union{Nothing, Int64} = nothing,
)::Nothing
    _check_var(pos, [:outside, :rt, :lt, :rb, :lb], "pos")
    isnothing(width) || width > 0 || throw(ArgumentError("width must be > 0."))

    img = _figure_image(pl)
    w = isnothing(width) ? size(img, 2) : width
    h = round(Int64, w * size(img, 1) / size(img, 2))

    if pos === :outside
        # to the right of the plot, at the top of the side column (above the legend)
        side = _side_layout(fig)
        ax = GLMakie.Axis(
            side[1, 1];
            width = w,
            height = h,
            tellheight = false,
            valign = :top,
            aspect = DataAspect(),
            backgroundcolor = :transparent,
            _AXIS_LOCK_KWARGS...,
        )
        GLMakie.rowsize!(side, 1, GLMakie.Fixed(h))
        GLMakie.rowgap!(side, _SIDE_ROWGAP)
    else
        # in a corner of the plot area (same cell as the main axis, 10 px from its edges)
        ax = GLMakie.Axis(
            fig[1, 1];
            width = w,
            height = h,
            tellwidth = false,
            tellheight = false,
            halign = pos in (:rt, :rb) ? :right : :left,
            valign = pos in (:rt, :lt) ? :top : :bottom,
            alignmode = Outside(10),
            aspect = DataAspect(),
            backgroundcolor = :transparent,
            _AXIS_LOCK_KWARGS...,
        )
    end
    hidedecorations!(ax)
    hidespines!(ax)
    GLMakie.image!(ax, rotr90(img))

    # less room is left for the legend below an outside inset
    pos === :outside && _fit_side_legend!(fig)

    return nothing
end

# ------------------------------------------------------------------------------
# legend of multi-channel plots: outside the plot, on the right
# ------------------------------------------------------------------------------

# gap between the outside inset and the legend [px]
const _SIDE_ROWGAP = 10

# side column to the right of the main axis (fig[1, 2]): an outside inset (row 1) above
# the legend (row 2); an unused row takes no space
function _side_layout(fig::GLMakie.Figure)::GLMakie.GridLayout
    gl = [c for c in GLMakie.contents(fig[1, 2]) if c isa GLMakie.GridLayout]
    isempty(gl) || return gl[1]
    # tellheight = false: the side column (inset, legend) must not set the height of the
    # plot row, otherwise a small inset squashes the plot to its own height
    side = GLMakie.GridLayout(; tellheight = false, valign = :top)
    fig[1, 2] = side
    # until an inset is added, its row takes no space (the legend starts at the plot's top)
    GLMakie.rowsize!(side, 1, GLMakie.Fixed(0))
    GLMakie.rowgap!(side, 0)
    return side
end

"""
    _side_legend!(fig, ax)

Draw the legend of the labelled plots of `ax` outside the plot, on the right (below the head inset if it is drawn outside). The legend is drawn in 1 or 2 columns so that it is not higher than the plot; if it does not fit (too many channels), it is not drawn.
"""
function _side_legend!(fig::GLMakie.Figure, ax::GLMakie.Axis)::Nothing
    # drawing a long legend is slow: it is not created if its rows (20 px, the size of the patches)
    # are higher than the plot even in 2 columns
    n = length(GLMakie.Makie.get_labeled_plots(ax; merge = false, unique = false)[1])
    if 20 * cld(n, 2) > _main_axis(fig).scene.viewport[].widths[2]
        _info("Too many channels to fit the legend: legend is not drawn")
        return nothing
    end
    side = _side_layout(fig)
    GLMakie.Legend(
        side[2, 1],
        ax;
        tellheight = false,
        valign = :top,
        labelsize = 12,
        rowgap = 0,
    )
    _fit_side_legend!(fig)
    return nothing
end

# number of legend columns (1 or 2) so that the legend is not higher than the plot,
# minus the outside inset above it; the legend is removed if it does not fit
function _fit_side_legend!(fig::GLMakie.Figure)::Nothing
    legs = [c for c in fig.content if c isa GLMakie.Legend]
    isempty(legs) && return nothing
    leg = legs[1]
    h_av = Float64(_main_axis(fig).scene.viewport[].widths[2])
    side = _side_layout(fig)
    inset = [c for c in GLMakie.contents(side[1, 1]) if c isa GLMakie.Axis]
    isempty(inset) || (h_av -= inset[1].height[] + _SIDE_ROWGAP)
    for nb in (1, 2)
        leg.nbanks = nb
        leg.layoutobservables.autosize[][2] <= h_av && return nothing
    end
    delete!(leg)
    _info("Too many channels to fit the legend: legend is not drawn")
    return nothing
end

# main axis of a plot: the first axis created (an inset may share its layout cell)
_main_axis(fig::GLMakie.Figure)::GLMakie.Axis =
    first(c for c in fig.content if c isa GLMakie.Axis)

"""
    _plot_scale(s)

Common amplitude scale of a group of channels of the same type (rows of `s`) for the multi-channel signal plots (one row = the scale), the larger of:

- 6 × the median (over channels) of the robust standard deviation (1.4826 × MAD) of each channel: a typical channel spans about ±3 SD in its row,
- 1.2 × the median (over channels) of the range between the 1st and the 99th percentile of each channel: signals with frequent large one-sided peaks (e.g. movements in accelerometer recordings) fit in their rows (see `_plot_center()`).

For noise-like signals the first term is larger (for Gaussian noise the second is 5.6 SD). The scale is not affected by artifacts lasting < 1% of the signal, which may extend into the neighboring rows. Flat channels and non-finite values are ignored.

# Arguments

- `s::AbstractMatrix`: signal matrix, shape (channels, samples)

# Returns

- `Float64`
"""
function _plot_scale(s::AbstractMatrix)::Float64
    return _plot_scale(_tmap(i -> _plot_stats(@view(s[i, :])), size(s, 1)))
end

# 1st and 99th percentile and robust standard deviation of a channel; NaN: no finite values
function _plot_stats(r::AbstractVector; is_sd::Bool = true)::NTuple{3, Float64}
    x = Base.filter(isfinite, r)
    isempty(x) && return (NaN, NaN, NaN)
    # the order of x is changed, no copies are sorted
    p1, p99 = quantile!(x, 0.01), quantile!(x, 0.99)
    is_sd || return (p1, p99, NaN)
    m = median!(x)
    return (p1, p99, 1.4826 * median!(abs.(x .- m)))
end

# center of a channel (see _plot_center()) from its _plot_stats()
_plot_center(st::NTuple{3, Float64})::Float64 = isnan(st[1]) ? 0.0 : (st[1] + st[2]) / 2

# common scale of the channels from their _plot_stats()
function _plot_scale(st::AbstractVector)::Float64
    sd = Float64[x[3] for x in st if x[3] > 0]
    rng = Float64[x[2] - x[1] for x in st if x[2] - x[1] > 0]
    sc = max(isempty(sd) ? 0.0 : 6 * median(sd), isempty(rng) ? 0.0 : 1.2 * median(rng))
    return sc > 0 ? sc : 1.0
end

"""
    _plot_center(s)

Center of each channel (rows of `s`) in the multi-channel signal plots: the midpoint between its 1st and 99th percentile. For signals symmetric around the baseline (e.g. EEG) it is close to the median; signals with one-sided peaks (e.g. accelerometer) use the whole height of their rows. Not affected by artifacts lasting < 1% of the signal; non-finite values are ignored.

# Arguments

- `s::AbstractMatrix`: signal matrix, shape (channels, samples)

# Returns

- `Matrix{Float64}`: shape (channels, 1)
"""
function _plot_center(s::AbstractMatrix)::Matrix{Float64}
    st = _tmap(i -> _plot_stats(@view(s[i, :]); is_sd = false), size(s, 1))
    return reshape(Float64[_plot_center(x) for x in st], :, 1)
end

# channel types whose channels are unrelated signals of different amplitudes (e.g. NIRS
# auxiliary channels): each channel is scaled separately, without a common scale bar
const _PLOT_SCALE_EACH = ["nirs_aux"]

# readable names of channel types (row labels of butterfly plots)
const _CTYPE_LABELS = Dict(
    "nirs_int" => "Intensity", "nirs_ac" => "AC", "nirs_ph" => "Phase",
    "nirs_od" => "OD", "nirs_hbo" => "HbO",
    "nirs_hbr" => "HbR", "nirs_hbt" => "HbT", "nirs_h2o" => "H₂O",
    "nirs_lipid" => "Lipid", "nirs_bfi" => "BFi", "nirs_aux" => "AUX",
    "nirs_dmean" => "dMean", "nirs_dvar" => "dVar", "nirs_dskew" => "dSkew",
    "nirs_mua" => "μa", "nirs_musp" => "μs′",
)
function _ctype_label(t::AbstractString)::String
    haskey(_CTYPE_LABELS, t) && return _CTYPE_LABELS[t]
    if startswith(t, "nirs_hrf_")
        b = t[10:end]
        return "HRF " * get(_CTYPE_LABELS, "nirs_" * b, uppercase(b))
    end
    return uppercase(t)
end

# colors of the channel labels (`color_ch`), the same in every plot; darker than those of the
# categorical palette, which are too light for text; other types are black
const _CTYPE_COLORS = let
    blue, green, red = (0.0, 0.45, 0.7), (0.0, 0.45, 0.33), (0.8, 0.0, 0.0)
    violet, brown = (0.38, 0.27, 0.78), (0.5, 0.38, 0.0)
    orange, purple = (0.75, 0.3, 0.0), (0.65, 0.2, 0.5)
    Dict(
        k => GLMakie.RGBf(c...) for (c, types) in (
            blue => ("eeg", "seeg", "ecog", "ieeg", "csd", "nirs_int", "nirs_hbr", "accel"),
            green => ("meg", "grad", "nirs_hbt", "magfld"),
            violet => ("mag", "eda", "nirs_od", "nirs_hrf_dod"),
            brown => ("eog", "orient"),
            orange => ("ecg", "angvel"),
            purple => ("emg", "mep"),
            red => ("nirs_hbo",),
        ) for k in types
    )
end
_ctype_color(t::AbstractString)::GLMakie.RGBf =
    get(_CTYPE_COLORS, replace(t, "nirs_hrf_hb" => "nirs_hb"), GLMakie.RGBf(0, 0, 0))

# channel labels of the y-axis, in the colors of the channel types if `color` (an axis has one
# color for all tick labels: each label is a rich text)
_channel_labels(lbl::Vector{String}, types::Vector{String}; color::Bool)::Vector =
    color ? [GLMakie.rich(l; color = _ctype_color(t)) for (l, t) in zip(lbl, types)] : lbl

# scale and center the rows `g_idx` of `s` (channels of one type) in place, negating them for
# the reversed y-axis; return the common scale (`NaN` for types scaled channel by channel);
# `s2`: second signal of the same channels, drawn over `s` for comparison: scaled as `s`, so
# that the amplitudes can be compared, but centered on its own
function _plot_scale_group!(
    s::AbstractMatrix,
    g_idx::AbstractVector{Bool},
    ctype::String,
    k::Real;
    s2::Union{Nothing, AbstractMatrix} = nothing,
)::Float64
    idx = findall(g_idx)
    is_each = ctype in _PLOT_SCALE_EACH
    st = _tmap(i -> _plot_stats(@view(s[idx[i], :]); is_sd = !is_each), length(idx))
    c = Float64[_plot_center(x) for x in st]
    c2 = isnothing(s2) ? Float64[] : _plot_center(@view(s2[idx, :]))[:]
    if is_each
        # signals of different devices (e.g. slow drifts, pulse, spikes): each channel is
        # scaled by its own 1st–99th percentile range (the MAD-based scale of `_plot_scale`
        # makes slow or spiky signals look flat)
        d = Float64[(x[2] - x[1] > 0 ? 1.2 * (x[2] - x[1]) : 1.0) * k for x in st]
        _center_scale!(s, idx, c, d)
        isnothing(s2) || _center_scale!(s2, idx, c2, d)
        return NaN
    end
    sc = _plot_scale(st) * k
    d = fill(sc, length(idx))
    _center_scale!(s, idx, c, d)
    isnothing(s2) || _center_scale!(s2, idx, c2, d)

    return sc
end

# error unless the signals of both objects can be drawn over each other: the same channels,
# sampling rate, size and time points
function _check_plot_pair(obj1::NA.NEURO, obj2::NA.NEURO)::Nothing
    size(obj1) == size(obj2) ||
        throw(ArgumentError("Size of OBJ1 and OBJ2 must equal."))
    sr(obj1) == sr(obj2) ||
        throw(ArgumentError("Sampling rate of OBJ1 and OBJ2 must equal."))
    labels(obj1) == labels(obj2) ||
        throw(ArgumentError("Labels of OBJ1 and OBJ2 must equal."))
    obj1.header.recording[:channel_type] == obj2.header.recording[:channel_type] ||
        throw(ArgumentError("Channel types of OBJ1 and OBJ2 must equal."))
    obj1.header.recording[:unit] == obj2.header.recording[:unit] ||
        throw(ArgumentError("Channel units of OBJ1 and OBJ2 must equal."))
    # epochs around an event: the event must be at the same position
    isapprox(obj1.epoch_time[1], obj2.epoch_time[1]; atol = 0.5 / sr(obj1)) ||
        throw(ArgumentError("Epoch start times of OBJ1 and OBJ2 must equal."))
    return nothing
end

# rows `idx` of `s`: -(x - c) / d in place
function _center_scale!(
    s::AbstractMatrix,
    idx::Vector{Int64},
    c::Vector{Float64},
    d::Vector{Float64},
)::Nothing
    @inbounds for t in axes(s, 2), i in eachindex(idx)
        s[idx[i], t] = -(s[idx[i], t] - c[i]) / d[i]
    end
    return nothing
end

"""
    _log_freq_ticks(lo, hi)

Return ticks for a log-transformed frequency axis (e.g. of `GLMakie.Axis3`, which has no log scale): positions are `log10` of the frequencies, labels are the frequencies in Hz. Frequencies of the 1-2-5 sequence within `[lo, hi]` are used; if fewer than 3 of them fit, 1-9 multiples of powers of 10 are used.

# Arguments

- `lo::Real`: lowest frequency (> 0)
- `hi::Real`: highest frequency

# Returns

- `Tuple{Vector{Float64}, Vector{String}}`: tick positions (`log10` of frequency) and labels
"""
function _log_freq_ticks(lo::Real, hi::Real)::Tuple{Vector{Float64}, Vector{String}}
    lo > 0 || throw(ArgumentError("lo must be > 0."))
    hi >= lo || throw(ArgumentError("hi must be ≥ lo."))
    tol = 1e-9 * hi
    dec = floor(Int64, log10(lo)):ceil(Int64, log10(hi))
    pick(m) = [x * 10.0^d for d in dec for x in m if lo - tol <= x * 10.0^d <= hi + tol]
    v = pick((1, 2, 5))
    length(v) < 3 && (v = pick(1:9))
    # very narrow range: the limits only
    length(v) < 2 && (v = unique([Float64(lo), Float64(hi)]))
    lab = [
        (r = round(x; sigdigits = 3);
            isinteger(r) ? string(round(Int64, r)) : string(r)) for x in v
    ]
    return (log10.(v), lab)
end

# rows of the signal viewers with a scale bar and the amplitude of one row (signal units at
# gain 1) and its unit: the first channel of each channel type (`:normal`) or the row of each
# channel type (`:butterfly`); channels scaled separately (NaN) have no scale
function _scale_rows(
    type::Symbol,
    r::AbstractVector{<:Real},
    ctypes_uni_pos::AbstractVector{<:Integer},
    ctypes::AbstractVector,
    ctypes_uni::AbstractVector,
    cunits::AbstractVector,
)::Vector{Tuple{Int64, Float64, String}}
    out = Tuple{Int64, Float64, String}[]
    if type === :butterfly
        for idx in eachindex(ctypes_uni)
            isnan(r[idx]) && continue
            push!(
                out,
                (
                    idx,
                    Float64(r[idx]),
                    String(cunits[findfirst(==(ctypes_uni[idx]), ctypes)]),
                ),
            )
        end
    else
        idx2 = 1
        for idx1 in eachindex(ctypes_uni_pos)
            ctypes_uni_pos[idx1] == 1 || continue
            isnan(r[idx2]) || push!(out, (idx1, Float64(r[idx2]), String(cunits[idx1])))
            idx2 += 1
        end
    end
    return out
end

# scale values of the signal viewers: the amplitude of one row at the current gain (red), drawn
# in the figure scene directly below the channel label (y-tick label) of the rows with a scale
# bar; the positions follow the axis limits (scrolling) and the plot area, a value is hidden when
# its row is outside the y limits; n: maximum number of rows (length of the vectors of the text
# plot); returns the text plot and its listeners
function _scale_labels!(
    fig::GLMakie.Figure,
    ax::GLMakie.Axis,
    rows::Observable{Vector{Tuple{Int64, Float64, String}}},
    gain::Observable,
    n::Int64,
)
    pos = Observable(fill(GLMakie.Point2f(NaN, NaN), n))
    txt = Observable(fill("", n))
    fs = ax.yticklabelsize[]
    function _update(rws, g, vp, lim)
        p = fill(GLMakie.Point2f(NaN, NaN), n)
        t = fill("", n)
        y0, h = lim.origin[2], lim.widths[2]
        # right edge of the tick labels
        x =
            vp.origin[1] - ax.yticklabelpad[] -
            (ax.yticksvisible[] ? ax.yticksize[] * (1 - ax.ytickalign[]) : 0)
        for (k, (row, r, u)) in enumerate(rws)
            k > n && break
            t[k] = string(round(r / g; sigdigits = 3)) * " " * u
            y0 <= row <= y0 + h || continue
            fy = (row - y0) / h
            ax.yreversed[] && (fy = 1 - fy)
            # top of the value at the bottom of the label (label centered at its tick)
            p[k] = GLMakie.Point2f(x, vp.origin[2] + fy * vp.widths[2] - fs / 2)
        end
        txt[] = t
        pos[] = p
        return nothing
    end
    _update(rows[], gain[], ax.scene.viewport[], ax.finallimits[])
    listeners = onany(_update, rows, gain, ax.scene.viewport, ax.finallimits)
    plt = GLMakie.text!(
        fig.scene,
        pos;
        text = txt,
        color = :red,
        fontsize = round(0.7 * fs),
        align = (:right, :top),
        space = :pixel,
    )
    return plt, listeners
end

"""
    _top_axis!(ax; <keyword arguments>)

Top x-axis of a signal plot (epoch numbers, labels of the markers): a transparent axis without y decorations in the layout cell of `ax`, with the same x limits. The title of the plot is drawn above its tick labels.

# Arguments

- `ax::GLMakie.Axis`: axis of the plot
- `pos`: its position in the figure
- `xlim::Tuple{Real, Real}`: current x limits
- `title::String=""`: title of the plot
- `kwargs...`: ticks and other properties of the axis

# Returns

- `GLMakie.Axis`
"""
function _top_axis!(
    ax::GLMakie.Axis,
    pos;
    xlim::Tuple{Real, Real},
    title::String = "",
    kwargs...,
)::GLMakie.Axis
    ax_t = GLMakie.Axis(
        pos;
        xaxisposition = :top,
        title = title,
        backgroundcolor = :transparent,
        xticksvisible = false,
        xgridvisible = false,
        ygridvisible = false,
        xautolimitmargin = (0, 0),
        _AXIS_LOCK_KWARGS...,
    )
    GLMakie.hideydecorations!(ax_t)
    GLMakie.hidespines!(ax_t)
    _style_axis!(ax_t)
    for (k, v) in kwargs
        setproperty!(ax_t, k, v)
    end
    # same limits before linking (linking an axis without limits resets them to auto)
    GLMakie.xlims!(ax_t, xlim)
    GLMakie.linkxaxes!(ax, ax_t)
    # mouse events (e.g. epoch selection, channel info) are handled by ax
    foreach(
        k -> GLMakie.Makie.deregister_interaction!(ax_t, k),
        collect(keys(GLMakie.Makie.interactions(ax_t))),
    )
    return ax_t
end

# labels of the markers above the signal plots: font size, their largest number of characters
const _MARKER_LABEL_SIZE = 10
const _MARKER_LABEL_MAX = 20

# labels of the markers: "type / value"; if it is too long: only the value, shortened
function _marker_labels(type::AbstractVector, value::AbstractVector)::Vector{String}
    n = _MARKER_LABEL_MAX
    return map(type, value) do t, v
        s = "$t / $v"
        length(s) <= n && return s
        s = string(isempty(v) ? t : v)
        return length(s) <= n ? s : first(s, n - 1) * "…"
    end
end

# ticks of the top axis for the markers at `x`: in a plot of `l` seconds, a label that would
# be drawn over the previous one is left out (the axis is assumed to be about 1000 px wide)
function _marker_ticks(
    x::AbstractVector{<:Real},
    labels::Vector{String},
    l::Real,
)::Tuple{Vector{Float64}, Vector{String}}
    idx = Int64[]
    for i in sortperm(x)
        (isempty(idx) || (x[i] - x[idx[end]]) * 1000 / l >= _MARKER_LABEL_SIZE) &&
            push!(idx, i)
    end
    return (Float64.(x[idx]), labels[idx])
end

# positions of the numbers of `n_ep` epochs of `l` seconds above the plot, in a plot of `n` epochs:
# the centers of the epochs; a number that would be covered by the label of a marker (at `x`; closer
# than 16 px) is moved to the right or to the left, to the nearest free position in its epoch
function _epoch_number_pos(
    n_ep::Int64,
    l::Real,
    n::Int64,
    x::AbstractVector{<:Real},
)::Vector{Float64}
    d = 16 * n * l / 1000
    return map(1:n_ep) do i
        c = (i - 0.5) * l
        near = Base.filter(v -> abs(v - c) < l / 2 + d, x)
        for s = 0:(d / 4):(l / 2 - d / 2), p in (c + s, c - s)
            all(v -> abs(v - p) >= d - 1e-9, near) && return p
        end
        return c
    end
end

# height of the rotated labels (px); fixed, so that the plot does not change its size when it is
# scrolled
_marker_label_space(labels::Vector{String})::Float64 =
    isempty(labels) ? 0.0 : 0.5 * _MARKER_LABEL_SIZE * maximum(length, labels)

# properties of the top axis with the labels of the markers
_marker_axis_kwargs(ticks, space::Real)::NamedTuple = (;
    xticks = ticks,
    xticksvisible = true,
    xticksize = 3,
    xticklabelsize = _MARKER_LABEL_SIZE,
    xticklabelrotation = pi / 2,
    xticklabelspace = Float64(space),
)

"""
    _marker_colors!(d, type, value, by; mono=false)

Colors of the lines of markers in the signal plots. The colors of the values are kept in `d`, so that they do not change when markers are added or deleted.

# Arguments

- `d::Dict{String, GLMakie.RGBAf}`: colors of the values used so far
- `type::AbstractVector`, `value::AbstractVector`: types and values of the markers
- `by::Symbol`: `:value`: a color for each value (if there are more than 6 values: for the 6 most frequent ones, the others are black), `:type`: a color for each type (as in `plot_markers()`), `:none`: black
- `mono::Bool=false`: if `true`, black

# Returns

- `Vector{GLMakie.RGBAf}`
"""
function _marker_colors!(
    d::Dict{String, GLMakie.RGBAf},
    type::AbstractVector,
    value::AbstractVector,
    by::Symbol;
    mono::Bool = false,
)::Vector{GLMakie.RGBAf}
    _check_var(by, [:value, :type, :none], "marker_color")
    (mono || by === :none) && return fill(GLMakie.RGBAf(0, 0, 0, 1), length(value))
    by === :type && return [GLMakie.RGBAf(_marker_type_color(string(t))) for t in type]
    # 6 colors: the 7th of the palette (yellow) is too light for lines
    val = string.(value)
    u = setdiff(unique(val), keys(d))
    for v in sort(u; by = v -> (-count(==(v), val), _marker_row_key(v)))
        d[v] = GLMakie.RGBAf(
            length(d) < 6 ? _group_colors(6)[length(d) + 1] : GLMakie.RGBf(0, 0, 0),
        )
    end
    return [d[v] for v in val]
end

# ------------------------------------------------------------------------------
# saving figures: plot_save()
# ------------------------------------------------------------------------------

"""
    _figure_layout(fig_size, base_size; <keyword arguments>)

Calculate the layout size of a figure (in Makie units, i.e. pixels on the screen) and the size of one unit in the file (in points), so that the saved figure is `width` × `height` mm and its standard text (`base_size` units) has `font_size` points.

# Returns

Named tuple containing:

- `size::Tuple{Int64, Int64}`: layout size
- `pt::Float64`: points per unit
"""
function _figure_layout(
    fig_size::Tuple{Int64, Int64},
    base_size::Real;
    width::Union{Nothing, Real} = nothing,
    height::Union{Nothing, Real} = nothing,
    font_size::Union{Nothing, Real} = nothing,
)::@NamedTuple{size::Tuple{Int64, Int64}, pt::Float64}
    w, h = fig_size
    pt = isnothing(font_size) ? 1.0 : font_size / base_size
    isnothing(width) && isnothing(height) && return (size = fig_size, pt = pt)

    # size in the file, in points; the aspect ratio is kept if only one of them is given
    mm = 72 / 25.4
    w_pt = isnothing(width) ? height * mm * w / h : width * mm
    h_pt = isnothing(height) ? width * mm * h / w : height * mm
    isnothing(font_size) && (pt = min(w_pt / w, h_pt / h))
    new_size = max.(1, round.(Int64, (w_pt, h_pt) ./ pt))

    # exact width (or height) in spite of the rounding of the layout size
    pt = isnothing(width) ? h_pt / new_size[2] : w_pt / new_size[1]

    return (size = new_size, pt = pt)
end

# warn if the text, colorbars, etc. leave too little space for the plot itself
function _check_figure_layout(fig::GLMakie.Figure)::Nothing
    axes = filter(
        c -> c isa Union{GLMakie.Axis, GLMakie.Axis3, GLMakie.PolarAxis},
        fig.content,
    )
    any(ax -> minimum(GLMakie.widths(ax.scene.viewport[])) < 20, axes) &&
        _warn("The plot does not fit in this size; increase width or height, or decrease font_size.")
    return nothing
end

# figure with 3D axes or scenes
_is_3d(fig::GLMakie.Figure)::Bool =
    any(c -> c isa Union{GLMakie.Axis3, GLMakie.LScene}, fig.content)

# px: pixels of the file per unit; nothing: default of the backend
function _save_png(
    fig::GLMakie.Figure,
    file_name::String;
    px::Union{Nothing, Real} = nothing,
)::Nothing
    # explicit format: FileIO detects it from the (case-sensitive) extension
    f = FileIO.File{FileIO.format"PNG"}(file_name)
    isnothing(px) ? GLMakie.save(f, fig) : GLMakie.save(f, fig; px_per_unit = px)
    return nothing
end

# raster image embedded in a PDF or SVG file; pt: points per unit, px: pixels per unit
function _save_raster(fig::GLMakie.Figure, file_name::String; pt::Real, px::Real)::Nothing
    # Cairo writes sizes of PDF files in points, of SVG files in CSS pixels (1/96 inch)
    svg = lowercase(splitext(file_name)[2]) == ".svg"
    w, h = size(fig.scene) .* (svg ? pt * 96 / 72 : pt)
    png = tempname() * ".png"
    try
        _save_png(fig, png; px = px)
        img = Cairo.read_from_png(png)
        s = svg ? Cairo.CairoSVGSurface(file_name, w, h) : Cairo.CairoPDFSurface(file_name, w, h)
        cr = Cairo.CairoContext(s)
        Cairo.scale(cr, w / img.width, h / img.height)
        Cairo.set_source_surface(cr, img, 0, 0)
        Cairo.paint(cr)
        Cairo.finish(s)
    finally
        rm(png; force = true)
    end
    return nothing
end

"""
    _check_animation(file_name, fps)

Check the arguments of an animation: the type of the file (`.mp4`, `.mkv`, `.webm` or `.gif`) and the number of frames per second.
"""
function _check_animation(file_name::String, fps::Real)::Nothing
    fps > 0 || throw(ArgumentError("fps must be > 0."))
    lowercase(splitext(file_name)[2]) in (".mp4", ".mkv", ".webm", ".gif") ||
        throw(ArgumentError("file_name must end with .mp4, .mkv, .webm or .gif."))
    return nothing
end

"""
    _record_frames(frame, n, file_name, fps)

Save an animation of `n` figures of the same size: each figure is rendered to an image, no window is shown.

# Arguments

- `frame::Function`: `frame(i)` returns the figure of the frame `i`; its messages are shown only for the first frame
- `n::Int64`: number of frames
- `file_name::String`: name of the file (`.mp4`, `.mkv`, `.webm` or `.gif`)
- `fps::Real`: frames per second
"""
function _record_frames(frame::Function, n::Int64, file_name::String, fps::Real)::Nothing
    _check_animation(file_name, fps)
    progbar = Progress(n; dt = 1, barlen = 20, color = :white, enabled = _progress_bar())
    # Makie renders the frames and the recorded figure in the same (hidden) window, so all frames
    # are rendered first, to temporary files
    mktempdir() do d
        file(i) = joinpath(d, "$i.png")
        render(i) = FileIO.save(file(i), GLMakie.colorbuffer(frame(i); px_per_unit = 1))
        for i = 1:n
            i == 1 ? render(i) : _silent(() -> render(i))
            _progress_bar() && next!(progbar)
        end
        # videos have an even width and height: the last column or row is repeated if necessary
        even(k) = [1:k; fill(k, k % 2)]
        function image(i)
            x = permutedims(FileIO.load(file(i)))
            return x[even(size(x, 1)), even(size(x, 2))]
        end

        # figure filled with the image of the current frame, 1 pixel of the image = 1 pixel
        img = Observable(image(1))
        w, h = size(img[])
        fig = GLMakie.Figure(; size = (w, h), figure_padding = 0)
        ax = GLMakie.Axis(fig[1, 1])
        GLMakie.hidedecorations!(ax)
        GLMakie.hidespines!(ax)
        GLMakie.image!(ax, (0, w), (0, h), img; interpolate = false)
        GLMakie.limits!(ax, 0, w, h, 0) # y from the top
        GLMakie.record(fig, file_name, 1:n; framerate = fps, px_per_unit = 1) do i
            img[] = image(i)
            return nothing
        end
    end
    _info("Animation ($n frames) saved as $file_name")

    return nothing
end
