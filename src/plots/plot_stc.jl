"""
    plot(stc, srf; <keyword arguments>)

Plot a source estimate of a cortical source space on the full surfaces of the subject (e.g. `?h.white`, `?h.pial` or `?h.inflated`, `import_surf()`, `import_inflated()`), over time: the values are spread from the sources to the vertices of the surface by `stc_surface()` (smoothing over the surface, or the nearest source; computed once for all time points).

- `gui = true`: interactive window with a time slider, a play/pause button and the time course of the peak source (the source with the largest value over all time points; the vertical line marks the time shown); keys of `plot(srf)` (views, `s`: save as PNG), `←`/`→`: previous/next time point, `space`: play/pause
- `gui = false`: the figure at the time point `t` (first of `t`)
- `file_name`: animation over the time points `t` (all time points if `t` is one time point) saved as a video (`.mp4`, `.mkv`, `.webm`) or `.gif` file

# Arguments

- `stc::NeuroAnalyzer.SOURCEESTIMATE`: source estimate of a cortical source space (`apply_inverse()`, `import_stc()`)
- `srf::Union{NeuroAnalyzer.SURFACE, AbstractVector{NeuroAnalyzer.SURFACE}}`: surface of one hemisphere (its space: `header[:hemisphere]`, the file name `lh.*`/`rh.*`, or the only cortical space of `stc`), or one surface per cortical space of `stc` (e.g. `[lh, rh]`, drawn together)
- `t::Union{Int64, AbstractVector{<:Integer}}=1`: time point (index of `stc.time`) shown first, or the time points of the slider and of the animation (e.g. `1:2:length(stc.time)`)
- `smooth::Union{Int64, Symbol}=10`: number of smoothing steps (`stc_surface()`), `:nearest` (nearest source) or 0 (sources only)
- `component::Int64=0`: component of vector source estimates (1-3: x, y, z); 0: amplitude
- `cmap::Union{Nothing, Symbol}=nothing`: color map; `nothing`: `:hot` for positive values, `:bwr` for signed values (symmetric color limits)
- `clim::Union{Nothing, Tuple{Real, Real}}=nothing`: color limits; `nothing`: from the values at the sources (all time points)
- `cb::Bool=true`: show colorbar
- `cb_title::String=""`: colorbar title; default: the measure and units of `stc`
- `cam::Union{Nothing, Tuple{Real, Real}}=nothing`: camera position as (elevation, azimuth) in degrees; `nothing`: lateral view of the left (`(0, 180)`) or right (`(0, 0)`) hemisphere, top view (`(90, 270)`) of both
- `title::String=""`: plot title; default: the measure and the time point
- `timecourse::Bool=true`: show the time course of the peak source (source estimates with more than one time point)
- `gui::Bool=true`: if `true`, keep window open and interactive
- `file_name::String=""`: save an animation over `t` to this file (`.mp4`, `.mkv`, `.webm`, `.gif`); no window is shown
- `fps::Real=10`: frames (time points) per second of the animation and of the play button

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true` or `file_name`

# See also

`apply_inverse()`, `import_stc()`, `stc_surface()`, `plot(srf)`

# Examples

```julia
stc = import_stc("audvis-lh.stc", import_src("oct-6-src.fif"); units = "dSPM")
plot(stc, import_surf("lh.inflated"); smooth = 10, gui = false)
```
"""
function plot(
    stc::NA.SOURCEESTIMATE,
    srf::Union{NA.SURFACE, AbstractVector{NA.SURFACE}};
    kwargs...,
)::Union{Nothing, GLMakie.Figure}
    return _plot_stc(stc, srf; kwargs...)
end

function _plot_stc(
    stc::NA.SOURCEESTIMATE,
    srf::Union{NA.SURFACE, AbstractVector{NA.SURFACE}};
    t::Union{Int64, AbstractVector{<:Integer}} = 1,
    smooth::Union{Int64, Symbol} = 10,
    component::Int64 = 0,
    cmap::Union{Nothing, Symbol} = nothing,
    clim::Union{Nothing, Tuple{Real, Real}} = nothing,
    cb::Bool = true,
    cb_title::String = "",
    cam::Union{Nothing, Tuple{Real, Real}} = nothing,
    title::String = "",
    timecourse::Bool = true,
    gui::Bool = true,
    file_name::String = "",
    fps::Real = 10,
)::Union{Nothing, GLMakie.Figure}
    # validate
    nt = length(stc.time)
    ncomp = size(stc.data, 2)
    0 <= component <= ncomp || throw(ArgumentError("component must be in [0, $ncomp]."))
    tt = t isa Integer ? collect(1:nt) : collect(Int64, t)
    isempty(tt) && throw(ArgumentError("t must not be empty."))
    for i in tt
        _in(i, (1, nt), "t")
    end
    t0 = t isa Integer ? Int64(t) : tt[1]
    _in(t0, (1, nt), "t")
    fps > 0 || throw(ArgumentError("fps must be > 0."))
    isempty(file_name) || _check_animation(file_name, fps)
    isnothing(clim) || clim[1] < clim[2] ||
        throw(ArgumentError("clim[1] must be < clim[2]."))

    # vertices × sources of each surface (computed once)
    srfs = srf isa NA.SURFACE ? [srf] : collect(srf)
    cortical = findall(==(:surface), stc.src.kind)
    if srf isa NA.SURFACE
        mats = [_stc_surface_mat(stc, srf, nothing, smooth)]
    else
        length(srfs) == length(cortical) || throw(
            ArgumentError(
                "Give one surface per cortical space of stc ($(join(":" .* string.(stc.src.spaces[cortical]), ", "))); $(length(srfs)) given.",
            ),
        )
        mats = [
            _stc_surface_mat(stc, s, stc.src.spaces[k], smooth) for
            (s, k) in zip(srfs, cortical)
        ]
    end
    spaces = [stc.src.spaces[k] for (_, _, k) in mats]
    s_plot = length(srfs) == 1 ? srfs[1] : _silent(() -> merge_surfaces(srfs))

    # values of the sources (all time points), as plotted: signed or amplitude
    x = if component > 0
        stc.data[:, component, :]
    elseif ncomp == 1
        stc.data[:, 1, :]
    else
        dropdims(sqrt.(sum(abs2, stc.data; dims = 2)); dims = 2)
    end
    # values of the vertices at time point i (vector estimates: components spread, then amplitude)
    function vals_at(i::Int64)::Vector{Float64}
        v = reduce(vcat, [Matrix(m * stc.data[s, :, i]) for (m, s, _) in mats])
        return component > 0 ? v[:, component] :
               ncomp == 1 ? v[:, 1] : vec(sqrt.(sum(abs2, v; dims = 2)))
    end
    signed = minimum(x) < 0
    isnothing(cmap) && (cmap = signed ? :bwr : :hot)
    if isnothing(clim)
        mx = maximum(abs, x)
        mx > 0 || (mx = 1.0)
        clim = signed ? (-mx, mx) : (0.0, mx)
    end
    isempty(cb_title) && (cb_title = _stc_label(stc))
    label = _stc_label(stc; units = false)
    ms(i) = round(1000 * stc.time[i]; digits = 1)
    if isnothing(cam)
        cam = spaces == [:lh] ? (0, 180) : spaces == [:rh] ? (0, 0) : (90, 270)
    end

    # figure: surface colored by the values at the current time point
    ti = Observable(t0)
    col = lift(vals_at, ti)
    ttl = lift(i -> isempty(title) ? "$label at $(ms(i)) ms" : title, ti)
    GLMakie.activate!(; title = "plot(): source estimate")
    fig = GLMakie.Figure(; size = (850, 850))
    ax = GLMakie.Axis3(
        fig[1, 1];
        viewmode = :free,
        clip = false,
        title = ttl,
        aspect = :data,
        elevation = deg2rad(cam[1]),
        azimuth = deg2rad(cam[2]),
    )
    GLMakie.hidedecorations!(ax)
    GLMakie.hidespines!(ax)
    m = GLMakie.mesh!(
        ax,
        s_plot.vertices,
        s_plot.faces;
        color = col,
        colormap = cmap,
        colorrange = clim,
    )
    cb && _colorbar!(fig[1, 2], m; ax = ax, label = cb_title, labelsize = 16)

    # time course of the peak source
    if timecourse && nt > 1
        pk = argmax(vec(maximum(abs, x; dims = 2)))
        k = stc.src.space[pk]
        ax_tc = GLMakie.Axis(
            fig[2, 1:2];
            xlabel = "Time [ms]",
            ylabel = cb_title,
            title = "Peak source ($(stc.src.spaces[k]) vertex $(stc.src.vertices[pk]))",
            titlesize = 14,
        )
        GLMakie.lines!(ax_tc, 1000 .* stc.time, x[pk, :]; color = :black)
        GLMakie.vlines!(ax_tc, lift(i -> 1000 * stc.time[i], ti); color = :red)
        GLMakie.xlims!(ax_tc, 1000 * stc.time[1], 1000 * stc.time[end])
        GLMakie.rowsize!(fig.layout, 2, GLMakie.Relative(0.2))
    end

    # animation
    if !isempty(file_name)
        GLMakie.record(fig, file_name, tt; framerate = fps) do i
            return ti[] = i
        end
        _info("Animation ($(length(tt)) time points) saved as $file_name")
        return nothing
    end
    gui || return fig

    # interactive: time slider, play/pause, keys
    ctrl = fig[3, 1:2] = GLMakie.GridLayout()
    bt_play = GLMakie.Button(ctrl[1, 1]; label = "Play", width = 70)
    sl = GLMakie.Slider(ctrl[1, 2]; range = tt, startvalue = t0)
    GLMakie.Label(ctrl[1, 3], lift(i -> "$(ms(i)) ms", sl.value); width = 90)
    on(i -> (ti[] = i), sl.value)
    playing = Observable(false)
    step!(d) = GLMakie.set_close_to!(
        sl,
        tt[mod1(something(findfirst(==(sl.value[]), tt), 1) + d, length(tt))],
    )
    function toggle!()
        playing[] = !playing[]
        playing[] && @async while playing[] && events(fig).window_open[]
            step!(1)
            sleep(1 / fps)
        end
        bt_play.label = playing[] ? "Pause" : "Play"
        return nothing
    end
    on(_ -> toggle!(), bt_play.clicks)
    on(events(fig).keyboardbutton) do event
        if event.action in (Keyboard.press, Keyboard.repeat)
            event.key == Keyboard.right && step!(1)
            event.key == Keyboard.left && step!(-1)
            event.key == Keyboard.space && event.action == Keyboard.press && toggle!()
        end
    end
    on(open -> open || (playing[] = false), events(fig).window_open)
    _view_keys!(fig, ax)
    _show_maximized(fig)

    return nothing
end

# label of the values of a source estimate: measure (units)
function _stc_label(stc::NA.SOURCEESTIMATE; units::Bool = true)::String
    m = Dict(
        :current => "current",
        :amplitude => "amplitude",
        :dspm => "dSPM",
        :sloreta => "sLORETA",
        :eloreta => "eLORETA",
        :power => "power",
        :unknown => "source estimate",
    )[stc.measure]
    return units && !isempty(stc.units) ? "$m [$(stc.units)]" : m
end
