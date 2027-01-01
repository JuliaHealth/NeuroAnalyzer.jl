export plot_avg
export plot_avg_topo
export plot_avg_stack
export plot_gfp
export plot_avg_measures

"""
    plot_avg(t, s; <keyword arguments>)

Plot Event-Related Potential/Field (single channel).

# Arguments

- `t::Union{AbstractVector, AbstractRange}`: time values (in seconds; the time axis is displayed in milliseconds)
- `s::AbstractVector`: signal vector (ERP/ERF data)
- `rt::Union{Nothing, Real}=nothing`: response time (in milliseconds)
- `xlabel::String=""`: x-axis label
- `ylabel::String=""`: y-axis label
- `title::String=""`: plot title
- `yrev::Bool=false`: if `true`, reverse the y-axis
- `zl::Bool=true`: if `true`, draw vertical line at t = 0
- `mono::Bool=false`: if `true`, use a monochrome palette

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`plot_avg_stack()`, `plot_avg_topo()`, `plot_gfp()`, `average_epochs()`, `avg_peaks()`
"""
function plot_avg(
    t::Union{AbstractVector, AbstractRange},
    s::AbstractVector;
    rt::Union{Nothing, Real} = nothing,
    xlabel::String = "",
    ylabel::String = "",
    title::String = "",
    yrev::Bool = false,
    zl::Bool = true,
    mono::Bool = false,
)::GLMakie.Figure
    # validate
    length(t) == length(s) ||
        throw(ArgumentError("Time and signal vectors must have the same length."))
    all(isfinite, t) ||
        throw(ArgumentError("Time values must be finite."))
    all(isfinite, s) ||
        throw(ArgumentError("Signal values must be finite."))

    # time is displayed in milliseconds
    tms = t .* 1000

    # prepare plot
    GLMakie.activate!(; title = "plot_avg()")
    plot_size = (900, 450)
    fig = GLMakie.Figure(; size = plot_size)

    # create axis with customizable properties
    ax = GLMakie.Axis(
        fig[1, 1];
        xlabel = xlabel,
        ylabel = ylabel,
        title = title,
        _TIME_AXIS_KWARGS...,
        _VALUE_AXIS_KWARGS...,
        xautolimitmargin = (0, 0),
        yautolimitmargin = (0, 0),
        yreversed = yrev,
        _AXIS_LOCK_KWARGS...,
    )
    GLMakie.ylims!(ax, yrev ? reverse(_ylims(s) .* 1.5) : (_ylims(s) .* 1.5))
    _style_axis!(ax)

    # draw zero line if requested
    zl && GLMakie.vlines!(ax, 0; color = :gray, linestyle = :dash, linewidth = 2)

    # plot ERP signal
    GLMakie.lines!(ax, tms, s; color = :black, linewidth = 1)

    # plot response time if provided
    if !isnothing(rt) && t[1] <= rt / 1000 <= t[end]
        GLMakie.vlines!(
            ax,
            rt;
            linewidth = 1.5,
            color = :black,
        )
    end

    return fig
end

"""
    plot_avg(t, s; <keyword arguments>)

Plot multi-channel Event-Related Potential/Field with optional averaging and confidence intervals.

# Arguments

- `t::Union{AbstractVector, AbstractRange}`: time values (in seconds; the time axis is displayed in milliseconds)
- `s::AbstractMatrix`: signal data, shape (channels, samples)
- `rt::Union{Nothing, Real}=nothing`: response time (in milliseconds)
- `clabels::Vector{String}=string.(1:size(s, 1))`: channel labels (default: auto-generated)
- `xlabel::String=""`: x-axis label
- `ylabel::String=""`: y-axis label
- `title::String=""`: plot title
- `yrev::Bool=false`: if `true`, reverse the y-axis
- `avg::Bool=true`: if `true`, plot averaged ERP
- `ci95::Bool=false`: if `true`, plot mean and ±95% CI
- `leg::Bool=true`: if `true`, draw a legend with channel labels (outside the plot, on the right; not drawn if it does not fit: too many channels)
- `zl::Bool=true`: if `true`, draw vertical line at t = 0
- `mono::Bool=false`: if `true`, use a monochrome palette
- `bad::AbstractVector{Bool}=falses(size(s, 1))`: bad channels, drawn in light gray with a dashed line and labeled "(bad)"
- `exclude_bad::Bool=false`: if `true`, the bad channels are not used for the average and the 95% CI

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`plot_avg_stack()`, `plot_avg_topo()`, `plot_gfp()`, `average_epochs()`, `avg_peaks()`
"""
function plot_avg(
    t::Union{AbstractVector, AbstractRange},
    s::AbstractMatrix;
    rt::Union{Nothing, Real} = nothing,
    clabels::Vector{String} = string.(1:size(s, 1)),
    xlabel::String = "",
    ylabel::String = "",
    title::String = "",
    yrev::Bool = false,
    avg::Bool = true,
    ci95::Bool = false,
    leg::Bool = true,
    zl::Bool = true,
    mono::Bool = false,
    bad::AbstractVector{Bool} = falses(size(s, 1)),
    exclude_bad::Bool = false,
)::GLMakie.Figure
    # validate
    size(s, 2) == length(t) ||
        throw(ArgumentError("Signal matrix columns must match time vector length"))
    length(clabels) == size(s, 1) ||
        throw(ArgumentError("Number of channel labels must match number of channels"))
    length(bad) == size(s, 1) ||
        throw(ArgumentError("Length of bad must match number of channels"))
    # channels used for the average and the 95% CI
    s_avg = exclude_bad && any(bad) ? s[.!bad, :] : s
    size(s_avg, 1) > 0 || throw(ArgumentError("All channels are bad."))
    all(isfinite, s) ||
        throw(ArgumentError("Signal contains non-finite values"))

    # time is displayed in milliseconds
    tms = t .* 1000

    # select color palette
    pal = _palette(:darktest; mono = mono)

    # number of channels
    ch_n = size(s, 1)

    # prepare plot
    GLMakie.activate!(; title = "plot_avg()")
    plot_size = (900, 450)
    fig = GLMakie.Figure(; size = plot_size)

    # create axis with customizable properties
    ax = GLMakie.Axis(
        fig[1, 1];
        xlabel = xlabel,
        ylabel = ylabel,
        title = title,
        _TIME_AXIS_KWARGS...,
        _VALUE_AXIS_KWARGS...,
        yreversed = yrev,
        xautolimitmargin = (0, 0),
        yautolimitmargin = (0, 0),
        _AXIS_LOCK_KWARGS...,
    )
    GLMakie.ylims!(ax, yrev ? reverse(_ylims(s) .* 1.5) : (_ylims(s) .* 1.5))
    _style_axis!(ax)

    # draw zero line if requested
    zl && GLMakie.vlines!(ax, 0; color = :gray, linestyle = :dash, linewidth = 2)

    # plot ERPs
    if ci95
        avg = false
        leg = false

        # calculate mean and 95% CI
        msci95_data = NA._msci95(s_avg)
        s_m = msci95_data.sm
        s_u = msci95_data.ul
        s_l = msci95_data.ll

        # plot confidence interval
        GLMakie.Makie.band!(ax, tms, s_l, s_u; alpha = 0.25, color = :grey)

        # plot mean signal
        GLMakie.Makie.lines!(ax, tms, s_m; color = :black, linewidth = 2)
    else
        # plot individual channels
        cmap = _trace_colors(ch_n; mono = mono)
        for idx = 1:ch_n
            GLMakie.lines!(
                ax,
                tms,
                s[idx, :];
                color = bad[idx] ? :lightgray : cmap[idx],
                colormap = pal,
                linewidth = 1,
                linestyle = bad[idx] ? :dash : :solid,
                alpha = avg ? 0.25 : 1.0,
                label = bad[idx] ? clabels[idx] * " (bad)" : clabels[idx],
            )
        end
    end

    # plot averaged signal if requested
    avg && GLMakie.lines!(ax, tms, mean(s_avg; dims = 1)[:]; color = :black, linewidth = 2)

    # plot response time if provided
    if !isnothing(rt) && t[1] <= rt / 1000 <= t[end]
        GLMakie.vlines!(ax, rt; linewidth = 1.5, color = :black)
    end

    # add legend if requested (outside the plot; not drawn if it does not fit)
    leg && _side_legend!(fig, ax)

    return fig
end

"""
    plot_avg_topo(locs, t, s; <keyword arguments>)

Plot topographical maps of Event-Related Potentials/Fields.

# Arguments

- `locs::DataFrame`: channel locations with columns: `channel`, `labels`, `loc_radius`, `loc_theta`, `loc_x`, `loc_y`, ``loc_z`, `loc_radius_sph`, `loc_theta_sph`, `loc_phi_sph`
- `t::Vector{Float64}`: time points (in seconds; the time axis is displayed in milliseconds)
- `s::Matrix{Float64}`: ERP/ERF data, shape (channels, samples)
- `rt::Union{Nothing, Real}=nothing`: response time (in milliseconds)
- `clabels::Vector{String}=string.(1:size(s, 1))`: channel labels (default: auto-generated)
- `xlabel::String=""`: x-axis label
- `ylabel::String=""`: y-axis label
- `title::String=""`: plot title
- `yrev::Bool=false`: if `true`, reverse the y-axis
- `cart::Bool=false`: if `true`, use Cartesian coordinates, otherwise use polar coordinates for XY plane and spherical coordinates for XZ and YZ planes
- `head::Bool=true`: if `true`, draw head outline
- `zl::Bool=true`: if `true`, draw vertical line at t = 0
- `mono::Bool=false`: if `true`, use a monochrome palette
- `gui::Bool=true`: if `true`, keep window open and interactive
- `bad::AbstractVector{Bool}=falses(size(s, 1))`: bad channels (one value per row of `locs`), drawn in light gray and labeled "(bad)"

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true` (the figure is shown in the interactive window)

# See also

`plot_avg()`, `plot_avg_stack()`, `plot_gfp()`
"""
function plot_avg_topo(
    locs::DataFrame,
    t::Vector{Float64},
    s::Matrix{Float64};
    rt::Union{Nothing, Real} = nothing,
    clabels::Vector{String} = string.(1:size(s, 1)),
    title::String = "",
    xlabel::String = "",
    ylabel::String = "",
    yrev::Bool = false,
    cart::Bool = false,
    head::Bool = true,
    zl::Bool = true,
    mono::Bool = false,
    gui::Bool = true,
    bad::AbstractVector{Bool} = falses(size(s, 1)),
)::Union{Nothing, GLMakie.Figure}
    # validate
    size(s, 2) == length(t) ||
        throw(ArgumentError("Signal matrix columns must match time vector length"))
    all(isfinite, s) ||
        throw(ArgumentError("Signal contains non-finite values"))
    locs = _topo_grid_locs(locs, size(s, 1))
    length(bad) == size(s, 1) || throw(
        ArgumentError(
            "Length of bad ($(length(bad))) and number of channels ($(size(s, 1))) must be equal.",
        ),
    )

    # small plot: ERP with zero lines and response time
    function draw!(ax, idx)
        GLMakie.hlines!(ax, 0; color = :black, linewidth = 1)
        zl && GLMakie.vlines!(ax, 0; color = :gray, linestyle = :dash, linewidth = 1)
        _topo_grid_lines!(ax, t .* 1000, s[idx, :]; color = bad[idx] ? :lightgray : :black)
        !isnothing(rt) && t[1] <= rt / 1000 <= t[end] &&
            GLMakie.vlines!(ax, rt; linewidth = 1.5, color = :black)
        return nothing
    end

    clabels = Vector{String}(locs.label)
    return _topo_grid(
        locs,
        draw!;
        full = idx -> begin
            fig = plot_avg(
                t, s[idx, :];
                xlabel = xlabel,
                ylabel = ylabel,
                title = _topo_grid_title(clabels[idx], title),
                rt = rt,
                yrev = yrev,
            )
            _hover_readout!(fig, [clabels[idx]]; xunits = "ms")
            return fig
        end,
        labels = [
            bad[idx] ? clabels[idx] * " (bad)" : clabels[idx] for idx in eachindex(clabels)
        ],
        axis_kwargs = (; yreversed = yrev, yautolimitmargin = (0.1, 0.1)),
        title = title,
        cart = cart,
        head = head,
        gui = gui,
        wtitle = "plot_avg_topo()",
    )
end

"""
    plot_avg_stack(t, s; <keyword arguments>)

Plot stacked Event-Related Potentials/Fields.

# Arguments

- `t::AbstractVector`: time points (in seconds; the time axis is displayed in milliseconds)
- `s::AbstractMatrix`: ERP/ERF data, shape (epochs, samples)
- `rt::Union{Nothing, AbstractVector}=nothing`: response time (in milliseconds) for each epoch; if provided, the response time line will be plotted over the stacked epochs (outside the epoch time range: not plotted)
- `clabels::Vector{String}=string.(1:size(s, 1))`: channel labels (default: auto-generated)
- `xlabel::String=""`: x-axis label
- `ylabel::String=""`: y-axis label
- `title::String=""`: plot title
- `cb::Bool=true`: if `true`, show color bar
- `cb_title::String=""`: color bar title
- `smooth::Bool=false`: if `true`, apply Gaussian blur smoothing
- `ks::Int64=3`: smoothing kernel size; larger kernel means more smoothing
- `zl::Bool=true`: if `true`, draw vertical line at t = 0
- `cmap::Symbol=:darktest`: color map
- `mono::Bool=false`: if `true`, use a monochrome palette

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`plot_avg()`, `plot_avg_topo()`, `plot_gfp()`
"""
function plot_avg_stack(
    t::AbstractVector,
    s::AbstractMatrix;
    rt::Union{Nothing, AbstractVector} = nothing,
    clabels::Vector{String} = string.(1:size(s, 1)),
    xlabel::String = "",
    ylabel::String = "",
    title::String = "",
    cb::Bool = true,
    cb_title::String = "",
    smooth::Bool = false,
    ks::Int64 = 3,
    zl::Bool = true,
    cmap::Symbol = :darktest,
    mono::Bool = false,
)::GLMakie.Figure
    # validate
    length(t) == size(s, 2) ||
        throw(
            ArgumentError(
                "Number of s columns ($(size(s, 2))) must equal length of t ($(length(t))).",
            ),
        )
    if !isnothing(rt)
        length(rt) == size(s, 1) ||
            throw(
                ArgumentError(
                    "Length of the rt vector must equal number of ERP epochs ($(size(s, 1))).",
                ),
            )
    end

    # select color palette
    pal = _palette(cmap; mono = mono)

    # apply smoothing if requested
    if smooth
        s = imfilter(s, Kernel.gaussian(ks))
    end

    # prepare plot
    GLMakie.activate!(; title = "plot_avg()")
    plot_size = size(s, 1) <= 64 ? (900, 600) : (900, 900)
    fig = GLMakie.Figure(; size = plot_size)

    # create axis with customizable properties
    ax = GLMakie.Axis(
        fig[1, 1];
        xlabel = xlabel,
        ylabel = ylabel,
        title = title,
        _TIME_AXIS_KWARGS...,
        xautolimitmargin = (0, 0),
        yautolimitmargin = (0, 0),
        yticks = size(s, 1) <= 30 ? (1:size(s, 1), clabels) :
                 (1:5:size(s, 1), clabels[1:5:end]),
        yticklabelsize = size(s, 1) <= 64 ? 8 : 5,
        _AXIS_LOCK_KWARGS...,
    )
    _style_axis!(ax)

    # create heatmap of ERP data
    # heatmap!(x, y, z) expects z of shape (length(x), length(y)): row i of s at y = i
    # (time displayed in milliseconds)
    hm = GLMakie.heatmap!(ax, t .* 1000, axes(s, 1), permutedims(s); colormap = pal)

    # draw zero line if requested
    zl && GLMakie.vlines!(ax, 0; color = :white, linestyle = :dash, linewidth = 2)

    # plot response times if provided
    if !isnothing(rt)
        for (i, rt_val) in enumerate(rt)
            if t[1] <= rt_val / 1000 <= t[end]
                GLMakie.lines!(
                    ax,
                    [rt_val, rt_val],
                    [i - 0.5, i + 0.5];
                    linewidth = 3,
                    color = :black,
                )
            end
        end
    end

    # add colorbar if requested
    cb && _colorbar!(fig[1, 2], hm; ax = ax, label = cb_title, labelsize = 16)

    return fig
end

"""
    plot_gfp(t, g; <keyword arguments>)

Plot Global Field Power (GFP).

# Arguments

- `t::Union{AbstractVector, AbstractRange}`: time points (in seconds; the time axis is displayed in milliseconds)
- `g::AbstractVector`: GFP values
- `rt::Union{Nothing, Real}=nothing`: response time (in milliseconds)
- `xlabel::String=""`: x-axis label
- `ylabel::String=""`: y-axis label
- `title::String=""`: plot title
- `yrev::Bool=false`: if `true`, reverse the y-axis
- `zl::Bool=true`: if `true`, draw vertical line at t = 0
- `mono::Bool=false`: if `true`, use a monochrome palette

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`plot_avg()`, `plot_avg_stack()`, `plot_avg_topo()`, `avg_gfp()`
"""
function plot_gfp(
    t::Union{AbstractVector, AbstractRange},
    g::AbstractVector;
    rt::Union{Nothing, Real} = nothing,
    xlabel::String = "",
    ylabel::String = "",
    title::String = "",
    yrev::Bool = false,
    zl::Bool = true,
    mono::Bool = false,
)::GLMakie.Figure
    # validate
    length(t) == length(g) ||
        throw(ArgumentError("Time vector and GFP must have equal length."))
    all(isfinite, g) ||
        throw(ArgumentError("GFP contains non-finite values."))
    all(g .>= 0) ||
        throw(ArgumentError("GFP values must be non-negative."))

    # prepare plot
    GLMakie.activate!(; title = "plot_gfp()")
    plot_size = (900, 450)
    fig = GLMakie.Figure(; size = plot_size)

    # create axis with customizable properties
    ax = GLMakie.Axis(
        fig[1, 1];
        xlabel = xlabel,
        ylabel = ylabel,
        title = title,
        _TIME_AXIS_KWARGS...,
        _VALUE_AXIS_KWARGS...,
        xautolimitmargin = (0, 0),
        yautolimitmargin = (0, 0),
        _AXIS_LOCK_KWARGS...,
    )
    GLMakie.ylims!(ax, 0, maximum(g) * 1.15)
    _style_axis!(ax)

    # draw zero line if requested
    zl && GLMakie.vlines!(ax, 0; color = :gray, linestyle = :dash, linewidth = 2)

    # plot GFP as filled band with outline
    # (time displayed in milliseconds)
    GLMakie.band!(ax, t .* 1000, 0, g; color = :gray)
    GLMakie.lines!(ax, t .* 1000, g; color = :black, linewidth = 1)

    # plot response time if provided
    if !isnothing(rt) && t[1] <= rt / 1000 <= t[end]
        GLMakie.vlines!(ax, rt; linewidth = 1.5, color = :black)
    end

    return fig
end

"""
    plot_avg(obj; <keyword arguments>)

Plot the average of an averaged NEURO object: Event-Related Potential/Field (ERP/ERF), Motor Evoked Potential (MEP) or averaged NIRS response.

In the window of the plot (`gui = true`), the name, time and amplitude of the signal under the mouse cursor are shown: of the nearest line, or of the epoch or channel of a stacked plot. With `type = :topo`, a left click on a small plot opens it enlarged.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object: averaged epochs, see `average_epochs()`
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, bad channels are not used for the average, the 95% CI (`type = :normal`) and the GFP (`type = :gfp`); all selected channels are shown, bad channels are marked (default: the `exclude_bad_channels` preference, see `set_prefs()`)
- `tm::Union{Nothing, Int64, Vector{Int64}}=nothing`: time markers (in milliseconds) to plot as vertical lines
- `tm_topo::Bool=false`: if `true`, draw small topographical maps at the time markers `tm` above the plot, with lines pointing to these time points (only for `type = :normal` and `type = :gfp`); the maps are evenly spaced, show all channels of the type of the plotted channels that have locations (pairs of planar gradiometers: their root mean square; bad channels are marked; with `exclude_bad_channels` they are not interpolated) and share one symmetric color range (colorbar on the right)
- `xlabel::String="default"`: x-axis label
- `ylabel::String="default"`: y-axis label
- `title::String="default"`: plot title
- `cb::Bool=true`: if `true`, show color bar
- `cb_title::String="default"`: color bar title
- `peaks::Bool=true`: if `true`, draw peak markers
- `leg::Bool=true`: if `true`, draw a legend with channel labels (outside the plot, on the right; not drawn if it does not fit: too many channels)
- `type::Symbol=:normal`: plot type:
    - `:normal`: standard ERP plot
    - `:gfp`: plot Global Field Power
    - `:stack`: stacked epochs/channels
    - `:topo`: topographical plot; with SE or 95% CI: `plot_avg([obj]; type = :topo)`
- `yrev::Bool=false`: if `true`, reverse the y-axis
- `avg::Bool=true`: if `true`, plot averaged ERP
- `epochs::Bool=false`: if `true`, draw also the single epochs following the average, in the colors of the legend (one channel, `type = :normal`)
- `ci95::Bool=false`: if `true`, plot the mean and its 95% CI (over channels or epochs, see `ci_over`)
- `ci_over::Symbol=:channels`: with several channels, the 95% CI is calculated over:
    - `:channels`: the channels of the ERP (epoch 1)
    - `:epochs`: the epochs following the ERP (the single trials of `average_epochs()` or the subjects of `study_avg()`), each the mean of the channels (with `exclude_bad_channels` without the bad channels)

  with one channel, the CI is always calculated over the epochs
- `smooth::Bool=false`: if `true`, apply Gaussian blur smoothing
- `ks::Int64=3`: smoothing kernel size; larger kernel means more smoothing
- `rt::Union{Nothing, Real, AbstractVector}=nothing`: response time (in milliseconds): a single value is drawn as a vertical line (`:normal`, `:gfp`, `:topo`), a vector (one value per epoch) over the stacked epochs (`:stack`); values outside the epoch time range are not plotted
- `sort_epochs::Bool=false`:: sort epochs by rt vector
- `zl::Bool=true`: if `true`, draw vertical line at t = 0
- `cmap::Union{Nothing, Symbol}=nothing`: color map of the ERP image (`type = :stack`) and of the topographical maps (`tm_topo = true`); `nothing`: `:darktest` and `:bluesreds`
- `mono::Bool=false`: if `true`, use a monochrome palette
- `gui::Bool=true`: if `true`, the plot is interactive: time and amplitude under the mouse cursor; the figure is returned, except for `type = :topo` (the window is kept open)
- `ch_locs::Bool=false`: if `true`, draw a head outline with the locations of the plotted channels in the colors of their traces (black for a single channel) next to the plot (only for `type = :normal`)
- `ch_locs_pos::Symbol=:outside`: position of the channel locations inset:
    - `:outside`: to the right of the plot
    - `:rt`, `:lt`, `:rb`, `:lb`: inside the plot, in the right-top, left-top, right-bottom or left-bottom corner

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` for `type = :topo` with `gui = true` (the figure is shown in the interactive window)

# See also

`plot_avg_stack()`, `plot_avg_topo()`, `plot_gfp()`, `average_epochs()`, `avg_peaks()`

# Examples

```julia
erp = average_epochs(epoch(eeg; marker_value = "s70", offset = 0.2, ep_len = 1))
plot_avg(erp; ch = "Cz", gui = false)
# all channels, with the maps at the given times (ms)
plot_avg(erp; ch = "eeg", tm = [100, 200], tm_topo = true, gui = false)
# motor evoked potentials: all pulses and their average
mep = average_epochs(import_duomag("mep.ascii"))
plot_avg(mep; ch = "MEP", epochs = true)
```
"""
function plot_avg(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    tm::Union{Nothing, Int64, Vector{Int64}} = nothing,
    tm_topo::Bool = false,
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    cb::Bool = true,
    cb_title::String = "default",
    peaks::Bool = true,
    leg::Bool = true,
    type::Symbol = :normal,
    yrev::Bool = false,
    avg::Bool = true,
    epochs::Bool = false,
    ci95::Bool = false,
    ci_over::Symbol = :channels,
    smooth::Bool = false,
    ks::Int64 = 3,
    rt::Union{Nothing, Real, AbstractVector} = nothing,
    sort_epochs::Bool = false,
    zl::Bool = true,
    cmap::Union{Nothing, Symbol} = nothing,
    mono::Bool = false,
    ch_locs::Bool = false,
    ch_locs_pos::Symbol = :outside,
    gui::Bool = true,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::Union{Nothing, GLMakie.Figure}
    _check_var(ch_locs_pos, [:outside, :rt, :lt, :rb, :lb], "ch_locs_pos")

    # validate
    _check_datatype(obj, "avg")
    _check_var(type, [:normal, :topo, :stack, :gfp], "type")
    _check_var(ci_over, [:channels, :epochs], "ci_over")
    if tm_topo
        isnothing(tm) && throw(ArgumentError("tm must be specified for tm_topo."))
        type in (:normal, :gfp) ||
            throw(ArgumentError("tm_topo can only be used for type = :normal or :gfp."))
    end

    # all selected channels are shown (bad channels are marked); with exclude_bad_channels
    # the bad channels are not used for the average, the 95% CI and the GFP
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))
    # the CI over epochs needs ≥ 2 epochs after the ERP
    ci95 && type === :normal && (length(ch) == 1 || ci_over === :epochs) &&
        nepochs(obj) < 3 &&
        throw(
            ArgumentError("ci95 over epochs requires ≥ 2 epochs after the ERP (epoch 1)."),
        )
    if epochs
        length(ch) == 1 && type === :normal ||
            throw(ArgumentError("epochs requires one channel and type = :normal."))
        ci95 && throw(ArgumentError("epochs and ci95 cannot both be true."))
        nepochs(obj) > 1 ||
            throw(ArgumentError("OBJ contains only the average, no single epochs."))
    end
    bad = obj.header.recording[:bad_channel][ch]
    if length(ch) > 1
        length(unique(obj.header.recording[:channel_type][ch])) == 1 ||
            throw(ArgumentError("All channels must be of the same type."))
    end

    # for GFP plots, we need at least 2 channels
    if type === :gfp
        length(ch) > 1 || throw(ArgumentError("More than 1 channel must be selected."))
    end

    # get channel labels and units
    units = _ch_units(obj, labels(obj)[ch[1]])
    clabels = labels(obj)[ch]

    # labels of the channels in the plots
    ch_lbl = [b ? l * " (bad)" : l for (l, b) in zip(clabels, bad)]
    # names of the plotted lines or rows, shown under the mouse cursor
    hover = String[]

    # name of the response in the titles
    resp = get(
        Dict("meg" => "ERF", "mep" => "MEP", "nirs" => "Response"), _modality(obj),
        "ERP",
    )

    # extract data based on number of channels
    ep_n = nepochs(obj) - 1
    # number of averaged epochs in the titles (from the header if there are no single epochs)
    n_avg = ep_n > 0 ? ep_n : _known_nave(obj)
    n_avg = n_avg > 0 ? ", avgₑ: $n_avg" : ""
    if length(ch) == 1
        if type === :stack
            s = obj.data[ch[1], :, 2:end]' # transpose for stacked plot
        else
            s = obj.data[ch, :, 1][:] # single channel data
        end
    else
        s = obj.data[ch, :, 1] # multi-channel data
    end

    # get time vector
    t = obj.epoch_time

    if length(ch) == 1
        if type === :stack

            # prepare default labels/titles
            xl, yl, tt = _set_defaults(
                xlabel, ylabel, title,
                "Time [ms]", "Amplitude [$units]",
                "$resp amplitude, $(clabels[1])$(bad[1] ? " (bad)" : "")$n_avg",
            )
            cb_title = cb_title == "default" ? "Amplitude [$units]" : cb_title

            # handle sorting by response time if requested
            hover = ["epoch $i" for i = 1:ep_n]
            if sort_epochs && !isnothing(rt)
                rt_idx = sortperm(rt)
                hover = hover[rt_idx]
                rt = rt[rt_idx]
                s = s[rt_idx, :]
            end

            fig = plot_avg_stack(
                t,
                s;
                rt = rt,
                xlabel = xl,
                ylabel = yl,
                title = tt,
                cb_title = cb_title,
                smooth = smooth,
                ks = ks,
                zl = zl,
                cmap = something(cmap, :darktest),
                mono = mono,
            )

        elseif type === :normal

            # prepare default labels/titles
            xl, yl, tt = _set_defaults(
                xlabel,
                ylabel,
                title,
                "Time [ms]",
                "Amplitude [$units]",
                "$resp amplitude, $(clabels[1])$(bad[1] ? " (bad)" : "")$n_avg" *
                (ci95 ? ", 95% CI over epochs" : ""),
            )
            fig = if ci95
                # mean and 95% CI over the epochs following the ERP
                plot_avg(
                    t,
                    Matrix(obj.data[ch[1], :, 2:end]');
                    xlabel = xl,
                    ylabel = yl,
                    title = tt,
                    clabels = string.(1:ep_n),
                    rt = rt,
                    yrev = yrev,
                    avg = false,
                    ci95 = true,
                    leg = false,
                    zl = zl,
                    mono = mono,
                )
            elseif epochs
                # (epochs shifted if the baseline was subtracted from the average only: the
                # line of the average is epoch 1)
                s_ep = Matrix(obj.data[ch[1], :, 2:end]')
                s_ep .+= s' .- mean(s_ep; dims = 1)
                plot_avg(
                    t,
                    s_ep;
                    xlabel = xl,
                    ylabel = yl,
                    title = tt,
                    clabels = string.(1:ep_n),
                    rt = rt,
                    yrev = yrev,
                    avg = true,
                    leg = leg,
                    zl = zl,
                    mono = mono,
                )
            else
                plot_avg(
                    t,
                    s;
                    xlabel = xl,
                    ylabel = yl,
                    title = tt,
                    rt = rt,
                    yrev = yrev,
                    zl = zl,
                    mono = mono,
                )
            end
            hover = if ci95
                ["mean"]
            elseif epochs
                [["epoch $i" for i = 1:ep_n]; "average"]
            else
                clabels
            end
            ch_locs && _ch_locs_inset!(fig, obj, ch, [:black]; pos = ch_locs_pos)
        end

    elseif type === :normal

        # turn off peaks if not averaging
        avg == false && (peaks = false)
        xl, yl, tt = _set_defaults(
            xlabel,
            ylabel,
            title,
            "Time [ms]",
            "Amplitude [$units]",
            "$resp amplitude, $(length(ch)) channels$n_avg" *
            (ci95 ? ", 95% CI over $(ci_over)" : ""),
        )
        fig = if ci95 && ci_over === :epochs
            # each epoch following the ERP: the mean of the (good) channels
            ch_m = exclude_bad_channels && !all(bad) ? ch[.!bad] : ch
            S = dropdims(mean(obj.data[ch_m, :, 2:end]; dims = 1); dims = 1)
            plot_avg(
                t,
                Matrix(S');
                xlabel = xl,
                ylabel = yl,
                title = tt,
                clabels = string.(1:ep_n),
                rt = rt,
                yrev = yrev,
                avg = false,
                ci95 = true,
                leg = false,
                zl = zl,
                mono = mono,
            )
        else
            plot_avg(
                t,
                s;
                xlabel = xl,
                ylabel = yl,
                title = tt,
                clabels = clabels,
                rt = rt,
                yrev = yrev,
                avg = avg,
                ci95 = ci95,
                leg = leg,
                zl = zl,
                mono = mono,
                bad = bad,
                exclude_bad = exclude_bad_channels,
            )
        end
        hover = ci95 ? ["mean"] : avg ? [ch_lbl; "average"] : ch_lbl
        ch_locs && _ch_locs_inset!(
            fig, obj, ch, _trace_colors(length(ch); mono = mono, black = ci95);
            pos = ch_locs_pos,
        )

    elseif type === :stack
        cb_title == "default" && (cb_title = "Amplitude [$units]")
        xl, yl, tt = _set_defaults(
            xlabel,
            ylabel,
            title,
            "Time [ms]",
            "",
            "$resp amplitude, $(length(ch)) channels$n_avg",
        )
        fig = plot_avg_stack(
            t,
            s;
            rt = rt,
            xlabel = xl,
            ylabel = yl,
            title = tt,
            clabels = ch_lbl,
            cb = cb,
            cb_title = cb_title,
            smooth = smooth,
            ks = ks,
            zl = zl,
            cmap = something(cmap, :darktest),
            mono = mono,
        )
        hover = ch_lbl

    elseif type === :gfp
        g = avg_gfp(obj; ch = clabels, exclude_bad_channels = exclude_bad_channels)
        xl, yl, tt = _set_defaults(
            xlabel,
            ylabel,
            title,
            "Time [ms]",
            "GFP [$units]",
            "Global Field Power, $(length(ch)) channels$n_avg",
        )
        fig = plot_gfp(
            t,
            g;
            xlabel = xl,
            ylabel = yl,
            title = tt,
            rt = rt,
            zl = zl,
            mono = mono,
        )
        hover = ["GFP"]

    elseif type === :topo
        xl, yl, tt = _set_defaults(
            xlabel,
            ylabel,
            title,
            "Time [ms]",
            "Amplitude [$units]",
            "$resp amplitude$n_avg",
        )
        # locations in the order of the channels (rows of the data)
        locs = _plot_obj_locs(obj, ch)
        fig = plot_avg_topo(
            locs,
            t,
            s;
            xlabel = xl,
            ylabel = yl,
            title = tt,
            clabels = clabels,
            rt = rt,
            yrev = yrev,
            mono = mono,
            zl = zl,
            gui = gui,
            bad = in(Set(labels(obj)[ch][bad])).(locs[!, :label]),
        )
    end

    # add time markers if requested
    if !isnothing(tm)
        for (i, marker) in enumerate(tm)
            marker / 1000 >= t[1] && marker / 1000 <= t[end] ||
                throw(ArgumentError("Time marker $marker is out of epoch range"))
            marker_idx = vsearch(marker / 1000, t)
            GLMakie.vlines!(
                _main_axis(fig),
                t[marker_idx] * 1000;
                linewidth = 0.5,
                color = :black,
            )
        end
    end

    # add peak markers if requested
    if peaks
        if length(ch) == 1 && type === :normal
            pp = avg_peaks(obj)
            pos_time = t[pp[ch[1], 1]][1] * 1000
            pos_amp = obj.data[ch[1], pp[ch[1], 1], 1][1]
            neg_time = t[pp[ch[1], 2]][1] * 1000
            neg_amp = obj.data[ch[1], pp[ch[1], 2], 1][1]

            GLMakie.scatter!(
                _main_axis(fig),
                pos_time,
                pos_amp;
                marker = :xcross,
                color = mono ? :black : :red,
                markersize = 15,
            )
            GLMakie.scatter!(
                _main_axis(fig),
                neg_time,
                neg_amp;
                marker = :xcross,
                color = mono ? :black : :blue,
                markersize = 15,
            )

            _info(
                "Positive peak: $(round(pos_time, digits = 0)) ms, $(round(pos_amp, digits = 2)) $units",
            )
            _info(
                "Negative peak: $(round(neg_time, digits = 0)) ms, $(round(neg_amp, digits = 2)) $units",
            )

        elseif length(ch) > 1 && type === :normal

            # for multi-channel average
            mep_tmp = mean(obj.data[ch, :, 1]; dims = 1)[:, :, :]
            obj_tmp = keep_channel(obj; ch = clabels[1])
            obj_tmp.data = mep_tmp
            pp = avg_peaks(obj_tmp)

            pos_time = t[pp[1, 1]] * 1000
            pos_amp = mep_tmp[pp[1, 1]]
            neg_time = t[pp[1, 2]] * 1000
            neg_amp = mep_tmp[pp[1, 2]]

            GLMakie.scatter!(
                _main_axis(fig),
                pos_time,
                pos_amp;
                marker = :xcross,
                color = mono ? :black : :red,
                markersize = 15,
            )
            GLMakie.scatter!(
                _main_axis(fig),
                neg_time,
                neg_amp;
                marker = :xcross,
                color = mono ? :black : :blue,
                markersize = 15,
            )

            _info(
                "Positive peak: $(round(pos_time, digits = 0)) ms, $(round(pos_amp, digits = 2)) $units",
            )
            _info(
                "Negative peak: $(round(neg_time, digits = 0)) ms, $(round(neg_amp, digits = 2)) $units",
            )
        end
    end

    # topographical maps at the time markers, above the plot (drawn last: the plot moves
    # to the second layout row)
    tm_topo && _avg_topo_row!(
        fig, obj, ch, t, tm isa Int64 ? [tm] : tm;
        units = units, cmap = something(cmap, :bluesreds), mono = mono,
        exclude_bad_channels = exclude_bad_channels,
    )

    # time and amplitude under the mouse cursor
    gui && type !== :topo && _hover_readout!(fig, hover, units; xunits = "ms")

    return fig
end

"""
    plot_avg(objs; <keyword arguments>)

Plot several averages over each other, e.g. the bins or conditions of a recording, the ERPs of an ERPset (`import_erpset()`) or grand averages (`study_avg()`), with their standard errors or 95% confidence intervals: one channel, the mean of several channels, or all channels at their locations (`type = :topo`).

In the window of the plot (`gui = true`), the name, time and amplitude of the line under the mouse cursor are shown. With `type = :topo`, a left click on a small plot opens it enlarged.

# Arguments

- `objs::Vector{NeuroAnalyzer.NEURO}`: averaged objects (`average_epochs()`), at most 12, with the same sampling rate and epoch time; the channels are matched by their labels
- `ch::Union{String, Vector{String}, Regex}`: channel name(s): with `type = :normal`, several channels are averaged (region of interest)
- `type::Symbol=:normal`: plot type:
    - `:normal`: one plot
    - `:topo`: small plots of the channels at their locations (of the first object)
- `names::Vector{String}`: names of the averages in the legend; by default their conditions or bins. With `type = :topo` the legend has at most 4 rows and 3 columns; names too long for it are replaced by `cond. 1`, `cond. 2`, etc. (in the order of `objs`) and listed in a message
- `band::Symbol=:se`: band around the averages: `:se` (± standard error), `:ci95` (95% confidence interval, t distribution), `:sd` (± standard deviation) or `:none`; calculated over the single epochs (epochs 2 and later: the trials, or the subjects of a grand average), objects without them have no band
- `se::Union{Nothing, Vector{NeuroAnalyzer.NEURO}}=nothing`: standard errors of the averages, one object for each of `objs`, e.g. from `import_erpset(file; sem = true)`; for one channel or `type = :topo`
- `bl::Tuple{Real, Real}=(0, 0)`: baseline window in seconds; when not `(0, 0)` the mean of this window is subtracted from the averages and from each single epoch. Give the window used in `average_epochs()` with `blfirst = false`: there the baseline is subtracted from the average only, and the band would be too wide
- `ylim::Union{Symbol, Tuple{Real, Real}}=:common`: y-axis of the small plots (`type = :topo`): `:common` (the same for all channels), `:channel` (each channel scaled separately) or the given limits
- `xlabel::String="default"`: x-axis label
- `ylabel::String="default"`: y-axis label
- `title::String="default"`: plot title
- `yrev::Bool=false`: if `true`, reverse the y-axis (negative up)
- `zl::Bool=true`: if `true`, draw a vertical line at t = 0
- `leg::Bool=true`: if `true`, draw a legend: names of the averages and the numbers of averaged epochs
- `mono::Bool=false`: if `true`, use a monochrome palette
- `gui::Bool=true`: if `true`, the plot is interactive; the figure is returned, except for `type = :topo` (the window is kept open)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, the bad channels of an object are not used for the mean of several channels (default: the `exclude_bad_channels` preference, see `set_prefs()`); with `type = :topo` they are always drawn, in light gray

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` for `type = :topo` with `gui = true` (the figure is shown in the interactive window)

# Notes

The bands show how precisely each average was measured. The bands of two conditions of the same subjects say nothing about the significance of their difference, see `study_stats()`.

# See also

`average_epochs()`, `avg_diff()`, `import_erpset()`, `plot_study_avg()`, `avg_quality()`

# Examples

```julia
e = epoch(eeg; marker_value = ["s70", "s71"], offset = 0.2, ep_len = 1)
a = [average_epochs(e; condition = c, bl = (-0.2, 0)) for c in ["s70", "s71"]]
plot_avg(a; ch = "Pz", bl = (-0.2, 0))
# all channels
plot_avg(a; ch = "eeg", type = :topo, bl = (-0.2, 0), gui = false)
# bins of an ERPset with the standard errors calculated by ERPLAB
plot_avg(import_erpset("s1.erp"); se = import_erpset("s1.erp"; sem = true), ch = "Pz")
```
"""
function plot_avg(
    objs::Vector{NA.NEURO};
    ch::Union{String, Vector{String}, Regex},
    type::Symbol = :normal,
    names::Vector{String} = _avg_names(objs),
    band::Symbol = :se,
    se::Union{Nothing, Vector{NA.NEURO}} = nothing,
    bl::Tuple{Real, Real} = (0, 0),
    ylim::Union{Symbol, Tuple{Real, Real}} = :common,
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    yrev::Bool = false,
    zl::Bool = true,
    leg::Bool = true,
    mono::Bool = false,
    gui::Bool = true,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::Union{Nothing, GLMakie.Figure}
    # validate
    _check_var(type, [:normal, :topo], "type")
    _check_var(band, [:se, :ci95, :sd, :none], "band")
    isempty(objs) && throw(ArgumentError("No averages to plot."))
    _check_groups(length(objs), "averages")
    length(names) == length(objs) || throw(
        ArgumentError(
            "Number of names ($(length(names))) and of averages ($(length(objs))) must be equal.",
        ),
    )
    t = objs[1].epoch_time
    if !isnothing(se)
        length(se) == length(objs) || throw(
            ArgumentError(
                "Number of objects of se ($(length(se))) and of averages ($(length(objs))) must be equal.",
            ),
        )
        band === :sd && throw(ArgumentError("band = :sd is not used with se."))
    end
    all_objs = isnothing(se) ? objs : vcat(objs, se)
    for (k, o) in enumerate(all_objs)
        _check_datatype(o, "avg")
        length(o.epoch_time) == length(t) &&
        isapprox(o.epoch_time, t; atol = 0.5 / sr(objs[1])) ||
            throw(
                ArgumentError("The time axis of object $k differs from that of object 1."),
            )
    end
    bl != (0, 0) && _check_tuple(bl, (t[1], t[end]), "bl")

    # channels of the first object, and the same channels of the other ones
    chi = get_channel(objs[1]; ch = ch)
    isempty(chi) && throw(ArgumentError("No channels selected."))
    clabels = labels(objs[1])[chi]
    ix = map(all_objs) do o
        r = indexin(clabels, labels(o))
        any(isnothing, r) && throw(
            ArgumentError(
                "Channels not in all objects: $(join(clabels[isnothing.(r)], ", ")).",
            ),
        )
        return Int64.(r)
    end
    for k in (:channel_type, :unit)
        length(
            unique(
                reduce(vcat, [o.header.recording[k][i] for (o, i) in zip(all_objs, ix)]),
            ),
        ) ==
        1 || throw(ArgumentError("All channels must be of the same type and unit."))
    end
    !isnothing(se) && type === :normal && length(chi) > 1 &&
        throw(
            ArgumentError(
                "The standard error of the mean of several channels cannot be calculated from se: select one channel.",
            ),
        )
    bad = reduce(hcat, [o.header.recording[:bad_channel][i] for (o, i) in zip(objs, ix)])
    unit = _ch_units(objs[1], clabels[1])

    # averages of a channel (or of the mean of channels) with their bands
    differs = 0
    function wave(k, sel)
        o = objs[k]
        g = _avg_band(o, ix[k][sel], bl, band)
        differs += g.differs
        isnothing(se) && return g
        band === :none && return (; g..., ll = g.m, ul = g.m)
        h = se[k].data[ix[length(objs) + k][only(sel)], :, 1]
        band === :ci95 &&
            (h = h .* (g.n > 1 ? quantile(TDist(g.n - 1), 0.975) : NaN))
        return (; g..., ll = g.m .- h, ul = g.m .+ h)
    end
    band_str =
        band === :none ? "" :
        band === :ci95 ? " (95% CI)" : band === :sd ? " (± SD)" : " (± SE)"
    resp = get(
        Dict("meg" => "ERF", "mep" => "MEP", "nirs" => "Response"), _modality(objs[1]),
        "ERP",
    )
    # (as in the other plots of averages)
    ms = t .* 1000
    warn() =
        differs > 0 && _warn(
            "The average is not the mean of the single epochs; if the baseline was subtracted from the average only, give its window (bl).",
        )

    if type === :topo
        xl, yl, tt = _set_defaults(
            xlabel, ylabel, title, "Time [ms]", "Amplitude [$unit]",
            "$resp amplitude" * band_str,
        )
        G = [[wave(k, [i]) for k in eachindex(objs)] for i in eachindex(chi)]
        warn()
        return _plot_group_topo(
            _plot_obj_locs(objs[1], chi),
            ms,
            G;
            labels = names,
            band = band !== :none,
            bad = bad,
            full = i -> plot_avg(
                objs;
                ch = clabels[i], names, band, se, bl, xlabel, ylabel, yrev, zl, leg,
                mono,
            ),
            ylim = ylim,
            xlabel = xl,
            ylabel = yl,
            title = tt,
            yrev = yrev,
            zl = zl,
            leg = leg,
            mono = mono,
            gui = gui,
            wtitle = "plot_avg()",
        )
    end

    # channels of each object used for the mean
    sel = [
        exclude_bad_channels && length(chi) > 1 ? findall(.!@view(bad[:, k])) :
        collect(eachindex(chi)) for k in eachindex(objs)
    ]
    any(isempty, sel) && throw(ArgumentError("All channels are bad."))
    ga = [wave(k, sel[k]) for k in eachindex(objs)]
    warn()
    ch_str =
        length(chi) > 1 ? "mean of $(length(chi)) channels" :
        clabels[1] * (any(bad) ? " (bad)" : "")
    xl, yl, tt = _set_defaults(
        xlabel, ylabel, title, "Time [ms]", "Amplitude [$unit]",
        "$resp amplitude, $ch_str" * band_str,
    )
    GLMakie.activate!(; title = "plot_avg()")
    fig = GLMakie.Figure(; size = (900, 450))
    ax = _lines_axis(
        fig;
        xlabel = xl, ylabel = yl, title = tt, xaxis = :time, xscale = :lin,
        yreversed = yrev,
    )
    zl && GLMakie.vlines!(ax, 0; color = :gray, linestyle = :dash, linewidth = 2)
    GLMakie.hlines!(ax, 0; color = :gray, linewidth = 0.5)
    ys = _group_lines!(
        ax, ms, ga;
        labels = names,
        colors = _group_colors(length(objs); mono = mono),
        band = band !== :none,
    )
    # symmetric around 0, as in the plots of one average
    y = 1.08 * maximum(abs, ys; init = 0.0)
    y == 0 && (y = 1.0)
    GLMakie.xlims!(ax, ms[1], ms[end])
    GLMakie.ylims!(ax, (yrev ? (y, -y) : (-y, y))...)

    leg && _side_legend!(fig, ax)
    gui && _hover_readout!(ax; xunits = "ms")

    return fig
end

# default names of the averages in a legend: their conditions, if they are different
function _avg_names(objs::Vector{NA.NEURO})::Vector{String}
    c = [String(_epochs_table(o).condition[1]) for o in objs]
    return any(isempty, c) || !allunique(c) ? ["average $k" for k in eachindex(objs)] : c
end

# average (epoch 1) of the channels `ch` (their mean) without the baseline `bl`, its band over the
# single epochs (no single epochs: missing values), the number of averaged epochs `n` (0: not
# known) and `differs`: the average is not the mean of the single epochs
function _avg_band(
    obj::NA.NEURO, ch::Vector{Int64}, bl::Tuple{Real, Real}, band::Symbol,
)::NamedTuple
    # (epochs × samples)
    x = permutedims(dropdims(mean(@view(obj.data[ch, :, :]); dims = 1); dims = 1))
    if bl != (0, 0)
        idx = vsearch(bl[1], obj.epoch_time):vsearch(bl[2], obj.epoch_time)
        x = x .- mean(@view(x[:, idx]); dims = 2)
    end
    m = x[1, :]
    n = _known_nave(obj)
    ep_n = size(x, 1) - 1
    h = fill(NaN, length(m))
    differs = false
    if ep_n > 1 && band !== :none
        g = _ga_band(@view(x[2:end, :]), band)
        h = g.ul .- g.m
        differs = !isapprox(g.m, m; rtol = 1e-3)
    end
    return (; m, ll = m .- h, ul = m .+ h, n = ep_n > 0 ? ep_n : n, differs)
end

# small topographical maps at the time points `tm` (in milliseconds) in a row above the
# plot of `fig`, connected by lines with the time points on the time axis of the plot;
# channels: all channels of the type of the plotted channels `ch` that have locations
function _avg_topo_row!(
    fig::GLMakie.Figure,
    obj::NA.NEURO,
    ch::AbstractVector{<:Integer},
    t::AbstractVector,
    tm::Vector{Int64};
    units::String,
    cmap::Symbol,
    mono::Bool,
    exclude_bad_channels::Bool,
)::Nothing
    _has_locs(obj)
    ch_type = obj.header.recording[:channel_type][ch[1]]
    t_lbl = labels(obj)[obj.header.recording[:channel_type] .== ch_type]
    locs = Base.filter(:label => in(Set(t_lbl)), _locs_unit(obj.locs))
    # data rows of the location rows (matched by label)
    ch_idx = [findfirst(==(l), labels(obj)) for l in locs[!, :label]]
    bad_rows = findall(obj.header.recording[:bad_channel][ch_idx])
    ch_rows =
        exclude_bad_channels ? setdiff(1:length(ch_idx), bad_rows) :
        collect(1:length(ch_idx))
    length(ch_rows) >= 3 || throw(
        ArgumentError(
            "tm_topo requires ≥ 3 channels of type $ch_type with locations (not bad).",
        ),
    )

    # values at the time points (averaged epoch), one color range for all maps
    t_idx = [vsearch(m / 1000, t) for m in tm]
    v = obj.data[ch_idx, t_idx, 1]
    # planar gradiometers: root mean square of each pair
    if ch_type == "grad"
        locs, v, rows = _topo_grad_pairs(locs, v, trues(length(ch_idx)))
        bad_rows = findall(g -> any(in(bad_rows), g), rows)
        ch_rows = exclude_bad_channels ? setdiff(axes(v, 1), bad_rows) : collect(axes(v, 1))
        length(ch_rows) >= 3 ||
            throw(ArgumentError("tm_topo requires ≥ 3 pairs of gradiometers that are not bad."))
    end
    v_max = maximum(abs, v[ch_rows, :])
    v_max > 0 || (v_max = 1.0)
    crange = (-v_max, v_max)
    pal = _palette(cmap; mono = mono)

    # map size [px]; the figure is made higher by the row of maps
    w = 110
    fw, fh = fig.scene.viewport[].widths
    GLMakie.resize!(fig.scene, round(Int64, fw), round(Int64, fh + w + 30))

    # (bottom margin: room for the lines between the maps and the plot)
    top = GLMakie.GridLayout(fig[0, 1]; alignmode = Outside(0, 0, 20, 0))
    # the plot title is moved above the maps (the lines would cross it)
    ax = _main_axis(fig)
    r = 1
    if !isempty(ax.title[])
        GLMakie.Label(
            top[1, 1:(length(tm) + 1)], ax.title[];
            fontsize = ax.titlesize[], font = ax.titlefont[], tellwidth = false,
        )
        ax.title = ""
        r = 2
    end
    axs = GLMakie.Axis[]
    for (i, m) in enumerate(tm)
        pl = plot_topo(
            v[ch_rows, i];
            locs    = locs,
            ch      = ch_rows,
            bad     = bad_rows,
            cb      = false,
            ps      = :m,
            nmethod = :none,
            crange  = crange,
            cmap    = cmap,
            mono    = mono,
            slabels = false,
        )
        ax_t = GLMakie.Axis(
            top[r, i];
            height          = w,
            aspect          = DataAspect(),
            title           = "$m ms",
            titlesize       = 11,
            titlegap        = 2,
            titlefont       = :regular,
            backgroundcolor = :transparent,
            _AXIS_LOCK_KWARGS...,
        )
        hidedecorations!(ax_t)
        hidespines!(ax_t)
        GLMakie.image!(ax_t, rotr90(_figure_image(pl)))
        push!(axs, ax_t)
    end
    # (height: the head circle in the images of the maps)
    _colorbar!(
        top[r, length(tm) + 1];
        ax            = axs,
        n             = 3,
        colormap      = pal,
        limits        = crange,
        label         = "[$units]",
        labelsize     = 10,
        ticklabelsize = 9,
        height        = round(Int64, 0.8 * w),
        width         = 8,
    )

    # lines from the bottom of each map to its time point at the top of the plot
    for (i, ax_t) in enumerate(axs)
        # (the time axis of the plot is in milliseconds)
        tp = t[t_idx[i]] * 1000
        pts = GLMakie.lift(
            ax_t.scene.viewport,
            ax.scene.viewport,
            ax.finallimits,
        ) do vt, vm, lim
            x = vm.origin[1] + (tp - lim.origin[1]) / lim.widths[1] * vm.widths[1]
            return [
                Point2f(vt.origin[1] + vt.widths[1] / 2, vt.origin[2]),
                Point2f(x, vm.origin[2] + vm.widths[2]),
            ]
        end
        GLMakie.lines!(fig.scene, pts; space = :pixel, color = :black, linewidth = 0.75)
    end

    return nothing
end

"""
    plot_avg_measures(obj; <keyword arguments>)

Plot the measurement window and the measured points on the waveforms, to check the measures of `avg_measures()` before they are used: one small plot for each channel and epoch. The arguments of the measures (`t`, `peak`, `neighbors`, `frac_peak`, `frac_area`, `bl`) are those of `avg_measures()`.

A peak at the first or the last sample of the window (it may not be a peak: `edge` of `avg_measures()`) is drawn as an open circle and noted above the plot, as are the measures that were not found.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s), all of the same type
- `ep::Union{Nothing, Int64, AbstractVector{<:Integer}, Symbol}=nothing`: epoch number(s); `:all`: all epochs; `nothing`: the average for averaged objects, for other objects all epochs without those marked as rejected
- `t::Union{Real, Tuple{Real, Real}}=(obj.epoch_time[1], obj.epoch_time[end])`: time window or time point (the nearest sample) in seconds
- `peak::Symbol=:abs`: which peak to measure: `:abs`, `:pos` or `:neg`
- `neighbors::Int64=0`: if > 0, measure a local peak
- `frac_peak::Real=0.5`: fraction of the peak amplitude that defines the onset and offset
- `frac_area::Real=0.5`: fraction of the area that defines the fractional area latency
- `bl::Tuple{Real, Real}=(0, 0)`: baseline window in seconds; when not `(0, 0)` its mean is subtracted
- `measures::Union{Symbol, Vector{Symbol}}=[:peak, :t_onset, :t_offset, :t_area]`: drawn measures, names of the columns of `avg_measures()`:
    - `:peak` or `:t_peak`, `:min` or `:t_min`, `:max` or `:t_max`, `:ptp` (minimum and maximum), `:t_onset`, `:t_offset`, `:t_area`: points
    - `:mean`: dotted line
    - `:auc`, `:auc_pos`, `:auc_neg`, `:auc_abs`: the area is filled
- `xlabel::String="default"`: x-axis label; `"default"` uses "Time [ms]"
- `ylabel::String="default"`: y-axis label; `"default"` uses "Amplitude [units]"
- `title::String="default"`: plot title
- `ylink::Bool=true`: if `true`, all plots have the same y-axis
- `yrev::Bool=false`: if `true`, reverse the y-axis
- `leg::Bool=true`: if `true`, draw the legend
- `mono::Bool=false`: if `true`, use a monochrome palette
- `gui::Bool=true`: if `true`, the plot is interactive: time and amplitude of the measured point under the mouse cursor
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)

# Returns

- `GLMakie.Figure`: the plotted figure

# Notes

At most 100 plots are drawn: select channels and epochs.

# See also

`avg_measures()`, `plot_study_avg_measures()`, `plot_avg()`

# Examples

```julia
erp = average_epochs(epoch(eeg; marker_value = "s70", offset = 0.2, ep_len = 1); bl = (-0.2, 0))
# window and arguments of the measures of P300
w = (t = (0.25, 0.6), peak = :pos, neighbors = 5)
plot_avg_measures(erp; ch = ["Cz", "Pz"], w...)
avg_measures(erp; ch = ["Cz", "Pz"], w...)
# mean amplitude and area
plot_avg_measures(erp; ch = "Pz", w..., measures = [:mean, :auc])
```
"""
function plot_avg_measures(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    ep::Union{Nothing, Int64, AbstractVector{<:Integer}, Symbol} = nothing,
    t::Union{Real, Tuple{Real, Real}} = (obj.epoch_time[1], obj.epoch_time[end]),
    peak::Symbol = :abs,
    neighbors::Int64 = 0,
    frac_peak::Real = 0.5,
    frac_area::Real = 0.5,
    bl::Tuple{Real, Real} = (0, 0),
    measures::Union{Symbol, Vector{Symbol}} = [:peak, :t_onset, :t_offset, :t_area],
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    ylink::Bool = true,
    yrev::Bool = false,
    leg::Bool = true,
    mono::Bool = false,
    gui::Bool = true,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::GLMakie.Figure
    # validate
    w = _avg_window(obj.epoch_time, t; peak, neighbors, frac_peak, frac_area)
    bl != (0, 0) && _check_tuple(bl, (obj.epoch_time[1], obj.epoch_time[end]), "bl")
    bl_idx = vsearch(bl[1], obj.epoch_time):vsearch(bl[2], obj.epoch_time)
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))
    length(unique(obj.header.recording[:channel_type][ch])) == 1 ||
        throw(ArgumentError("All channels must be of the same type."))
    ep = _measured_epochs(obj, ep)

    # one plot per channel and epoch
    cond = _epochs_table(obj).condition
    bad = obj.header.recording[:bad_channel]
    X = Matrix{Float64}[]
    titles = String[]
    for e in ep, c in ch
        s = Float64.(obj.data[c, :, e])
        bl == (0, 0) || (s .-= mean(@view(s[bl_idx])))
        push!(X, permutedims(s))
        ep_str = _is_avg(obj) && e == 1 ? "" : ", epoch $e"
        push!(
            titles,
            labels(obj)[c] * (bad[c] ? " (bad)" : "") *
            (length(ep) > 1 || e > 1 ? ep_str : "") *
            (length(ep) > 1 && !isempty(cond[e]) ? ", $(cond[e])" : ""),
        )
    end

    units = _ch_units(obj, labels(obj)[ch[1]])
    xl, yl, tt = _set_defaults(
        xlabel, ylabel, title, "Time [ms]", "Amplitude [$units]", "",
    )
    GLMakie.activate!(; title = "plot_avg_measures()")
    return _plot_wave_measures(
        obj.epoch_time, X, w;
        titles, labels = ["signal"], measures = vcat(measures), units, ms = true,
        xlabel = xl, ylabel = yl, title = tt, ylink, yrev, leg, mono, gui,
    )
end
