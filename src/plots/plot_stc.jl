export plot_stc

"""
    plot_stc(stc, srf; <keyword arguments>)

Plot a source estimate of a cortical source space on the full surfaces of the subject (e.g. `?h.white`, `?h.pial` or `?h.inflated`, `import_surf()`, `import_inflated()`): the values are spread from the sources to the vertices of the surface by `stc_surface()` (smoothing over the surface as MNE-Python, or the nearest source).

# Arguments

- `stc::NeuroAnalyzer.SOURCEESTIMATE`: source estimate of a cortical source space (`apply_inverse()`, `import_stc()`)
- `srf::Union{NeuroAnalyzer.SURFACE, AbstractVector{NeuroAnalyzer.SURFACE}}`: surface of one hemisphere (its space: `header[:hemisphere]`, the file name `lh.*`/`rh.*`, or the only cortical space of `stc`), or one surface per cortical space of `stc` (e.g. `[lh, rh]`, drawn together)
- `t::Int64=1`: time point (index of `stc.time`)
- `smooth::Union{Int64, Symbol}=10`: number of smoothing steps (`stc_surface()`), `:nearest` (nearest source) or 0 (sources only)
- `component::Int64=0`: component of vector source estimates (1-3: x, y, z); 0: amplitude
- `cmap::Union{Nothing, Symbol}=nothing`: color map; `nothing`: `:hot` for positive values, `:bwr` for signed values (symmetric color limits)
- `clim::Union{Nothing, Tuple{Real, Real}}=nothing`: color limits; `nothing`: from the values at the sources (all time points)
- `cb::Bool=true`: show colorbar
- `cb_title::String=""`: colorbar title; default: the measure and units of `stc`
- `cam::Union{Nothing, Tuple{Real, Real}}=nothing`: camera position as (elevation, azimuth) in degrees; `nothing`: lateral view of the left (`(0, 180)`) or right (`(0, 0)`) hemisphere, top view (`(90, 270)`) of both
- `title::String=""`: plot title; default: the measure and the time point
- `gui::Bool=true`: if `true`, keep window open and interactive

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true`
"""
function plot_stc(
    stc::NeuroAnalyzer.SOURCEESTIMATE,
    srf::Union{NeuroAnalyzer.SURFACE, AbstractVector{NeuroAnalyzer.SURFACE}};
    t::Int64 = 1,
    smooth::Union{Int64, Symbol} = 10,
    component::Int64 = 0,
    cmap::Union{Nothing, Symbol} = nothing,
    clim::Union{Nothing, Tuple{Real, Real}} = nothing,
    cb::Bool = true,
    cb_title::String = "",
    cam::Union{Nothing, Tuple{Real, Real}} = nothing,
    title::String = "",
    gui::Bool = true,
)::Union{Nothing, GLMakie.Figure}
    # validate
    ncomp = size(stc.data, 2)
    0 <= component <= ncomp || throw(ArgumentError("component must be in [0, $ncomp]."))

    # values on the surfaces
    srfs = srf isa NeuroAnalyzer.SURFACE ? [stc_surface(stc, srf; t = t, smooth = smooth)] :
        stc_surface(stc, srf; t = t, smooth = smooth)
    spaces = [s.header[:stc][:space] for s in srfs]
    s_plot = length(srfs) == 1 ? srfs[1] : _silent(() -> merge_surfaces(srfs))

    # values of the sources (all time points), as plotted: signed or amplitude
    x = if component > 0
        stc.data[:, component, :]
    elseif ncomp == 1
        stc.data[:, 1, :]
    else
        dropdims(sqrt.(sum(abs2, stc.data; dims = 2)); dims = 2)
    end
    signed = minimum(x) < 0
    isnothing(cmap) && (cmap = signed ? :bwr : :hot)
    if isnothing(clim)
        m = maximum(abs, x)
        m > 0 || (m = 1.0)
        clim = signed ? (-m, m) : (0.0, m)
    end
    isempty(cb_title) && (cb_title = _stc_label(stc))
    isempty(title) && (title = "$(_stc_label(stc; units = false)) at $(round(1000 * stc.time[t]; digits = 1)) ms")
    if isnothing(cam)
        cam = spaces == [:lh] ? (0, 180) : spaces == [:rh] ? (0, 0) : (90, 270)
    end

    fig = plot_surface(
        s_plot;
        values = :stc,
        component = component,
        cmap = cmap,
        clim = clim,
        cb = cb,
        cb_title = cb_title,
        cam = cam,
        title = title,
        gui = gui,
    )

    return fig
end

# label of the values of a source estimate: measure (units)
function _stc_label(stc::NeuroAnalyzer.SOURCEESTIMATE; units::Bool = true)::String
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
