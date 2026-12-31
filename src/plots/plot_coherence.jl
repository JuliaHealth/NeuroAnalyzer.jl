export plot_coherence

"""
    plot_coherence(coh, f; <keyword arguments>)

Plot single-channel coherence as a function of frequency.

# Arguments

- `coh::Vector{Float64}`: coherence values (must match length of `f`)
- `f::Vector{Float64}`: frequency values (Hz)
- `flim::Tuple{Real, Real}=(f[1], f[end])`: frequency limits for the plot
- `xlabel::String="Frequency [Hz]"`: x-axis label
- `ylabel::String="Coherence"`: y-axis label
- `title::String=""`: plot title
- `frq::Symbol=:lin`: frequency scaling (`:lin` for linear, `:log` for logarithmic)
- `mono::Bool=false`: if `true`, use a monochrome palette

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`coherence()`
"""
function plot_coherence(
    coh::Vector{Float64},
    f::Vector{Float64};
    flim::Tuple{Real, Real} = (f[1], f[end]),
    xlabel::String = "Frequency [Hz]",
    ylabel::String = "Coherence",
    title::String = "",
    frq::Symbol = :lin,
    mono::Bool = false,
)::GLMakie.Figure
    # validate
    length(coh) == length(f) ||
        throw(
            ArgumentError(
                "Length of coherence vector must equal length of frequencies vector.",
            ),
        )
    _check_var(frq, [:lin, :log], "frq")
    _check_tuple(flim, extrema(f), "flim")

    # set color palette
    pal = _palette(:darktest; mono = mono)

    # log scale: the lower frequency bound must be > 0
    flim = _log_flim(f, flim, frq)

    # prepare plot
    GLMakie.activate!(; title = "plot_coherence()")
    plot_size = (900, 450)
    fig = GLMakie.Figure(; size = plot_size)

    # create axis with customizable properties
    ax = GLMakie.Axis(
        fig[1, 1];
        xlabel = xlabel,
        ylabel = ylabel,
        title = title,
        _frq_axis_kwargs(frq)...,
        _VALUE_AXIS_KWARGS...,
        yticks = 0:0.1:1,
        xautolimitmargin = (0, 0),
        yautolimitmargin = (0, 0),
        _AXIS_LOCK_KWARGS...,
    )

    # set axis limits
    GLMakie.xlims!(ax, flim)
    GLMakie.ylims!(ax, -0.1, 1.1)
    _style_axis!(ax)

    # plot coherence
    GLMakie.lines!(
        ax,
        f,
        coh;
        linewidth = 2,
        color = :black,
    )

    # find and log min/max coherence
    max_coh = maxat(coh, f)
    min_coh = minat(coh, f)
    _info(
        "Minimum coherence $(round(coh[min_coh[2]], digits = 3)) at $(round(min_coh[1], digits = 2)) Hz",
    )
    _info(
        "Maximum coherence $(round(coh[max_coh[2]], digits = 3)) at $(round(max_coh[1], digits = 2)) Hz",
    )

    return fig
end

"""
    plot_coherence(coh, f; <keyword arguments>)

Plot multi-channel coherence as a function of frequency.

# Arguments

- `coh::Matrix{Float64}`: coherence matrix, shape (channels, frequencies)
- `f::Vector{Float64}`: frequency values (Hz)
- `clabels::Vector{String}=string.(1:size(coh, 1))`: channel pair labels
- `flim::Tuple{Real, Real}=(f[1], f[end])`: frequency limits for the plot
- `xlabel::String="Frequency [Hz]"`: x-axis label
- `ylabel::String=""`: y-axis label
- `title::String=""`: plot title
- `frq::Symbol=:lin`: frequency scaling (`:lin` for linear, `:log` for logarithmic)
- `avg::Bool=false`: if `true`, plot averaged coherence
- `ci95::Bool=false`: if `true`, plot mean and ±95% CI of averaged coherence
- `leg::Bool=true`: if `true`, draw a legend with channel labels (outside the plot, on the right; not drawn if it does not fit: too many channels)
- `mono::Bool=false`: if `true`, use a monochrome palette

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`coherence()`
"""
function plot_coherence(
    coh::Matrix{Float64},
    f::Vector{Float64};
    clabels::Vector{String} = string.(1:size(coh, 1)),
    flim::Tuple{Real, Real} = (f[1], f[end]),
    xlabel::String = "Frequency [Hz]",
    ylabel::String = "",
    title::String = "",
    frq::Symbol = :lin,
    avg::Bool = false,
    ci95::Bool = false,
    leg::Bool = true,
    mono::Bool = false,
)::GLMakie.Figure
    # validate
    size(coh, 2) == length(f) ||
        throw(
            ArgumentError(
                "Length of coherence vector must equal length of frequencies vector.",
            ),
        )
    _check_var(frq, [:lin, :log], "frq")
    _check_tuple(flim, extrema(f), "flim")

    length(clabels) == size(coh, 1) ||
        throw(ArgumentError("Length of clabels must equal the number of channels."))
    # log scale: the lower frequency bound must be > 0
    flim = _log_flim(f, flim, frq)

    # number of channels
    ch_n = size(coh, 1)

    # set color palette
    pal = _palette(:darktest; mono = mono)

    # prepare plot
    GLMakie.activate!(; title = "plot_coherence()")
    plot_size = (900, 450)
    fig = GLMakie.Figure(; size = plot_size)

    # create axis with customizable properties
    ax = GLMakie.Axis(
        fig[1, 1];
        xlabel = xlabel,
        ylabel = ylabel,
        title = title,
        _frq_axis_kwargs(frq)...,
        _VALUE_AXIS_KWARGS...,
        yticks = 0:0.1:1,
        xautolimitmargin = (0, 0),
        yautolimitmargin = (0, 0),
        _AXIS_LOCK_KWARGS...,
    )

    # set axis limits
    GLMakie.xlims!(ax, flim)
    GLMakie.ylims!(ax, -0.1, 1.1)
    _style_axis!(ax)

    if ci95

        # calculate mean and 95% CI
        msci95_data = NA._msci95(coh)
        coh_m = msci95_data.sm
        coh_u = msci95_data.ul
        coh_l = msci95_data.ll

        # plot confidence interval band
        GLMakie.band!(
            ax,
            f,
            coh_u,
            coh_l;
            alpha = 0.25,
            color = :grey,
            strokewidth = 0.5,
        )

        # plot mean coherence
        GLMakie.lines!(
            ax,
            f,
            coh_m;
            color = :black,
            linewidth = 2,
        )

    else

        # set color palette
        cmap = _trace_colors(ch_n; mono = mono)

        # plot each channel's coherence
        for idx = 1:ch_n
            GLMakie.lines!(
                ax,
                f,
                coh[idx, :];
                color = cmap[idx],
                linewidth = 2,
                label = clabels[idx],
            )
        end

        # plot averaged coherence if requested
        if avg
            coh_avg = mean(coh; dims = 1)[:]
            GLMakie.lines!(ax, f, coh_avg; linewidth = 4, color = :black)
        end

        # add legend if requested (outside the plot; not drawn if it does not fit)
        leg && _side_legend!(fig, ax)
    end

    return fig
end

"""
    plot_coherence(obj; <keyword arguments>)

Calculate (`coherence()`) and plot the coherence spectra of pairs of channels of a NEURO object (`ch1[i]` with `ch2[i]`), over the epochs.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object (≥ 2 epochs)
- `ch1::Union{String, Vector{String}, Regex}`: channel name(s), first channel of each pair
- `ch2::Union{String, Vector{String}, Regex}`: channel name(s), second channel of each pair
- `type::Symbol=:msc`: `:msc` (magnitude-squared coherence), `:coh` (magnitude of the coherence) or `:imcoh` (imaginary part of the coherence)
- `flim::Tuple{Real, Real}=(0, sr(obj) / 2)`: frequency limits
- `frq::Symbol=:lin`: frequency scaling (`:lin` or `:log`)
- `xlabel::String="Frequency [Hz]"`, `ylabel::String="default"`, `title::String="default"`: labels and title
- `avg::Bool=false`, `ci95::Bool=false`, `leg::Bool=true`, `mono::Bool=false`: see `plot_coherence(coh, f)` (several pairs)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used
- `gui::Bool=true`: if `true`, the plot is interactive: pair of channels, frequency and coherence under the mouse cursor
- other keyword arguments (e.g. `method`, `nt`, `wlen`) are passed to `coherence()`

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`coherence()`

# Examples

```julia
e = epoch(eeg; ep_len = 10)
plot_coherence(e; ch1 = ["F3", "C3"], ch2 = ["F4", "C4"], flim = (1, 40))
```
"""
function plot_coherence(
    obj::NA.NEURO;
    ch1::Union{String, Vector{String}, Regex},
    ch2::Union{String, Vector{String}, Regex},
    type::Symbol = :msc,
    flim::Tuple{Real, Real} = (0, sr(obj) / 2),
    frq::Symbol = :lin,
    xlabel::String = "Frequency [Hz]",
    ylabel::String = "default",
    title::String = "default",
    avg::Bool = false,
    ci95::Bool = false,
    leg::Bool = true,
    mono::Bool = false,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    gui::Bool = true,
    kwargs...,
)::GLMakie.Figure
    _check_var(type, [:msc, :coh, :imcoh], "type")
    c1, c2 = _ch_pairs(obj, ch1, obj, ch2, exclude_bad_channels)
    isempty(c1) && throw(ArgumentError("No channels selected."))
    l1, l2 = labels(obj)[c1], labels(obj)[c2]
    r = coherence(
        obj, obj;
        ch1 = l1, ch2 = l2, flim = flim,
        exclude_bad_channels = false,
        kwargs...,
    )
    c = type === :msc ? r.msc : type === :coh ? abs.(r.coh) : r.imcoh
    name = Dict(:msc => "Magnitude-squared coherence", :coh => "Coherence",
        :imcoh => "Imaginary coherence")[type]
    yl = _plot_obj_dflt(ylabel, name)
    tt = _plot_obj_dflt(title, name)
    pairs = l1 .* "–" .* l2
    if length(pairs) == 1
        fig = plot_coherence(
            c[1, :], r.f;
            frq = frq,
            xlabel = xlabel,
            ylabel = yl,
            title = _plot_obj_dflt(title, "$name, $(pairs[1])"),
            mono = mono,
        )
        gui && _hover_readout!(fig, pairs; xunits = "Hz")
        return fig
    end
    fig = plot_coherence(
        c, r.f;
        clabels = pairs,
        frq = frq,
        xlabel = xlabel,
        ylabel = yl,
        title = tt,
        avg = avg,
        ci95 = ci95,
        leg = leg,
        mono = mono,
    )

    gui && _hover_readout!(fig, _hover_names(pairs; avg = avg, ci95 = ci95); xunits = "Hz")

    return fig
end
