export plot_erds
export plot_erds_topo

# reference lines of an ERD/ERS time course plot (time in milliseconds): 0 % and the event
# (t = 0), the baseline `bl` (seconds) shaded
function _erds_ref_lines!(
    ax::GLMakie.Axis,
    t_ms::AbstractVector;
    bl::Union{Nothing, Tuple{Real, Real}},
    zero_y::Bool = true,
)::Nothing
    if !isnothing(bl)
        GLMakie.vspan!(ax, 1000 * bl[1], 1000 * bl[2]; color = (:gray, 0.15))
    end
    zero_y && GLMakie.hlines!(ax, 0; color = :gray, linestyle = :dash, linewidth = 1)
    t_ms[1] <= 0 <= t_ms[end] &&
        GLMakie.vlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
    return nothing
end

"""
    plot_erds(t, e; <keyword arguments>)

Plot event-related desynchronization/synchronization (ERD/ERS) time courses (see `erds()`): one channel or several channels (butterfly plot, optionally with their average). Significant time points (`mask`) are drawn as thick segments; the baseline is shaded.

# Arguments

- `t::AbstractVector`: time points in seconds (the time axis is displayed in milliseconds)
- `e::AbstractVecOrMat`: ERD/ERS in %, a vector (one channel) or shape (channels, time points)
- `mask::Union{Nothing, AbstractVecOrMat{Bool}}=nothing`: significant points (the shape of `e`)
- `bl::Union{Nothing, Tuple{Real, Real}}=nothing`: baseline in seconds (shaded)
- `clabels::Vector{String}=string.(1:size(e, 1))`: channel labels
- `avg::Bool=false`: if `true`, draw the average of the channels
- `leg::Bool=true`: if `true`, draw a legend with channel labels
- `xlabel::String="default"`: x-axis label, default is Time [ms]
- `ylabel::String="default"`: y-axis label, default is ERD/ERS [%]
- `title::String="default"`: plot title, default is ERD/ERS
- `mono::Bool=false`: if `true`, use a monochrome palette

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`erds()`, `erds_tf()`, `plot_erds_topo()`
"""
function plot_erds(
    t::AbstractVector,
    e::AbstractVecOrMat;
    mask::Union{Nothing, AbstractVecOrMat{Bool}} = nothing,
    bl::Union{Nothing, Tuple{Real, Real}} = nothing,
    clabels::Vector{String} = string.(1:size(e, 1)),
    avg::Bool = false,
    leg::Bool = true,
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    mono::Bool = false,
)::GLMakie.Figure
    # validate
    size(e, ndims(e)) == length(t) || throw(
        ArgumentError(
            "Number of time points of e ($(size(e, ndims(e)))) and length of t ($(length(t))) must be equal.",
        ),
    )
    isnothing(mask) || size(mask) == size(e) ||
        throw(
            ArgumentError(
                "Size of mask $(size(mask)) and size of e $(size(e)) do not match.",
            ),
        )
    isnothing(bl) || bl[1] < bl[2] ||
        throw(ArgumentError("bl must contain two strictly ascending values."))

    xl, yl, tt = _set_defaults(xlabel, ylabel, title, "Time [ms]", "ERD/ERS [%]", "ERD/ERS")
    t_ms = collect(t) .* 1000

    if e isa AbstractVector
        fig = _plot_lines(
            t_ms, e;
            xaxis = :time, xlabel = xl, ylabel = yl, title = tt, wtitle = "plot_erds()",
        )
        colors = [:black]
        y = reshape(e, 1, :)
        m = isnothing(mask) ? nothing : reshape(mask, 1, :)
    else
        fig = _plot_lines(
            t_ms, e;
            clabels = clabels, xaxis = :time, xlabel = xl, ylabel = yl, title = tt,
            mono = mono, avg = avg, leg = leg, wtitle = "plot_erds()",
        )
        colors = _trace_colors(size(e, 1); mono = mono)
        y = e
        m = mask
    end
    ax = _main_axis(fig)
    _erds_ref_lines!(ax, t_ms; bl = bl)
    isnothing(m) || _mask_segments!(ax, t_ms, y, m; colors = colors)

    return fig
end

"""
    plot_erds(f, t, e; <keyword arguments>)

Plot an event-related desynchronization/synchronization (ERD/ERS) time-frequency map (see `erds_tf()`) of one channel: ERD (power decrease) in blue, ERS (power increase) in red. Significant regions (`mask`) are outlined.

# Arguments

- `f::AbstractVector`: frequencies in Hz
- `t::AbstractVector`: time points in seconds (the time axis is displayed in milliseconds)
- `e::AbstractMatrix`: ERD/ERS in %, shape (frequencies, time points)
- `mask::Union{Nothing, AbstractMatrix{Bool}}=nothing`: significant points (the shape of `e`)
- `bl::Union{Nothing, Tuple{Real, Real}}=nothing`: baseline in seconds (its limits are drawn as dotted lines)
- `flim::Tuple{Real, Real}=(f[1], f[end])`: frequency limits
- `frq::Symbol=:lin`: frequency scaling (`:lin` or `:log`)
- `crange::Union{Nothing, Tuple{Real, Real}}=nothing`: color range in %; `nothing`: symmetric, the largest absolute value
- `xlabel::String="default"`: x-axis label, default is Time [ms]
- `ylabel::String="default"`: y-axis label, default is Frequency [Hz]
- `title::String="default"`: plot title, default is ERD/ERS
- `cb::Bool=true`: if `true`, draw the color bar
- `cmap::Symbol=:bluesreds`: color map
- `mono::Bool=false`: if `true`, use a monochrome palette
- `smooth::Bool=false`: if `true`, apply Gaussian blur smoothing
- `ks::Int64=3`: smoothing kernel size

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`erds()`, `erds_tf()`, `plot_erds_topo()`
"""
function plot_erds(
    f::AbstractVector,
    t::AbstractVector,
    e::AbstractMatrix;
    mask::Union{Nothing, AbstractMatrix{Bool}} = nothing,
    bl::Union{Nothing, Tuple{Real, Real}} = nothing,
    flim::Tuple{Real, Real} = (f[1], f[end]),
    frq::Symbol = :lin,
    crange::Union{Nothing, Tuple{Real, Real}} = nothing,
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    cb::Bool = true,
    cmap::Symbol = :bluesreds,
    mono::Bool = false,
    smooth::Bool = false,
    ks::Int64 = 3,
)::GLMakie.Figure
    # validate
    size(e) == (length(f), length(t)) || throw(
        ArgumentError(
            "Size of e $(size(e)) must be (frequencies, time points) = ($(length(f)), $(length(t))).",
        ),
    )
    isnothing(bl) || bl[1] < bl[2] ||
        throw(ArgumentError("bl must contain two strictly ascending values."))
    isnothing(crange) || crange[1] < crange[2] ||
        throw(ArgumentError("crange[1] must be < crange[2]."))

    xl, yl, tt =
        _set_defaults(xlabel, ylabel, title, "Time [ms]", "Frequency [Hz]", "ERD/ERS")
    # symmetric color range of the displayed frequencies: 0 % in the middle of the color map
    if isnothing(crange)
        fi = findall(x -> flim[1] <= x <= flim[2], f)
        v = Base.filter(isfinite, vec(e[isempty(fi) ? eachindex(f) : fi, :]))
        vm = maximum(abs, v; init = 0.0)
        crange = vm > 0 ? (-vm, vm) : (-1.0, 1.0)
    end
    t_ms = collect(t) .* 1000

    fig = _plot_tfmap(
        t_ms, f, e;
        ylim = flim,
        yscale = frq,
        xlabel = xl,
        ylabel = yl,
        title = tt,
        cmap = cmap,
        mono = mono,
        crange = crange,
        smooth = smooth,
        ks = ks,
        cb = cb,
        cb_title = "ERD/ERS [%]",
        mask = mask,
        wtitle = "plot_erds()",
    )
    ax = _main_axis(fig)
    t_ms[1] <= 0 <= t_ms[end] &&
        GLMakie.vlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
    isnothing(bl) || GLMakie.vlines!(ax, 1000 .* [bl...]; color = :black,
        linestyle = :dot, linewidth = 1)

    return fig
end

"""
    plot_erds_topo(locs, t, e; <keyword arguments>)

Plot topographical maps of event-related desynchronization/synchronization (ERD/ERS, see `erds()`) in consecutive time windows: the mean ERD/ERS of each channel in each window. Channels significant at any point of a window (`mask`) are marked as large white circles.

# Arguments

- `locs::DataFrame`: locations of the channels (the rows of `e`)
- `t::AbstractVector`: time points in seconds
- `e::AbstractMatrix`: ERD/ERS in %, shape (channels, time points)
- `mask::Union{Nothing, AbstractMatrix{Bool}}=nothing`: significant points (the shape of `e`)
- `windows::Union{Nothing, Vector{<:Tuple{Real, Real}}}=nothing`: time windows in seconds; `nothing`: consecutive windows of `width` in `lim`
- `width::Union{Nothing, Real}=nothing`: width of the consecutive windows in seconds; `nothing`: 1/6 of `lim`
- `lim::Union{Nothing, Tuple{Real, Real}}=nothing`: range of the consecutive windows in seconds; `nothing`: from 0 s to the end of the epoch
- `crange::Union{Nothing, Tuple{Real, Real}}=nothing`: color range in %; `nothing`: symmetric, the largest absolute value
- `title::String="default"`: plot title
- `cmap::Symbol=:bluesreds`: color map
- `mono::Bool=false`: if `true`, use a monochrome palette

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`erds()`, `erds_tf()`, `plot_erds()`
"""
function plot_erds_topo(
    locs::DataFrame,
    t::AbstractVector,
    e::AbstractMatrix;
    mask::Union{Nothing, AbstractMatrix{Bool}} = nothing,
    windows::Union{Nothing, Vector{<:Tuple{Real, Real}}} = nothing,
    width::Union{Nothing, Real} = nothing,
    lim::Union{Nothing, Tuple{Real, Real}} = nothing,
    crange::Union{Nothing, Tuple{Real, Real}} = nothing,
    title::String = "default",
    cmap::Symbol = :bluesreds,
    mono::Bool = false,
)::GLMakie.Figure
    # validate
    size(e, 2) == length(t) || throw(
        ArgumentError(
            "Number of time points of e ($(size(e, 2))) and length of t ($(length(t))) must be equal.",
        ),
    )
    DataFrames.nrow(locs) == size(e, 1) || throw(
        ArgumentError(
            "Number of locations ($(DataFrames.nrow(locs))) and number of channels ($(size(e, 1))) must be equal.",
        ),
    )
    size(e, 1) >= 3 || throw(ArgumentError("At least 3 channels are needed."))
    isnothing(mask) || size(mask) == size(e) ||
        throw(
            ArgumentError(
                "Size of mask $(size(mask)) and size of e $(size(e)) do not match.",
            ),
        )
    isnothing(crange) || crange[1] < crange[2] ||
        throw(ArgumentError("crange[1] must be < crange[2]."))
    locs = _locs_unit(locs)

    windows, pts = _topo_windows(
        t; windows = windows, width = width, lim = lim, dlim = (max(0.0, t[1]), t[end]),
    )
    nw = length(windows)
    v = fill(NaN, size(e, 1), nw)
    sig = [Int64[] for _ = 1:nw]
    for c in axes(e, 1), w = 1:nw
        x = Base.filter(isfinite, @view e[c, pts[w]])
        isempty(x) || (v[c, w] = mean(x))
        !isnothing(mask) && any(@view mask[c, pts[w]]) && push!(sig[w], c)
    end
    if isnothing(crange)
        vm = maximum(abs, Base.filter(isfinite, v); init = 0.0)
        crange = vm > 0 ? (-vm, vm) : (-1.0, 1.0)
    end
    fmt(x) =
        isinteger(round(1000x; digits = 1)) ? string(round(Int64, 1000x)) :
        string(round(1000x; digits = 1))
    wl = ["$(fmt(a))–$(fmt(b)) ms" for (a, b) in windows]
    tt =
        title == "default" ?
        "ERD/ERS" * (isnothing(mask) ? "" : ", significant channels marked") : title

    return _plot_topo_series(
        [("ERD/ERS", v, crange, "[%]")],
        wl,
        locs;
        sig = sig,
        title = tt,
        cmap = cmap,
        mono = mono,
        wtitle = "plot_erds_topo()",
    )
end
