export plot_pac

"""
    plot_pac(bins, pacd; <keyword arguments>)

Plot phase-amplitude coupling (PAC), of values; the result of `pac()` is plotted with `plot(pac(obj; ch, flo, fhi))`: the distribution of the amplitude of the high-frequency band over the phase bins of the low-frequency band (bars and polar profile) and the preferred phase.

# Arguments

- `bins::AbstractVector`: centers of the phase bins in radians
- `pacd::AbstractVector`: mean amplitude in each phase bin, normalized to sum 1
- `pacv::Real`: PAC value
- `paca::Real`: preferred phase in radians
- `label::String="MI"`: name of the value (e.g. `"MVL"`)
- `title::String=""`: plot title
- `mono::Bool=false`: if `true`, use a monochrome palette

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`pac()`, `plot(connectivity)`
"""
function plot_pac(
    bins::AbstractVector,
    pacd::AbstractVector;
    pacv::Real,
    paca::Real,
    label::String = "MI",
    title::String = "",
    mono::Bool = false,
)::GLMakie.Figure
    # validate
    length(bins) >= 2 || throw(ArgumentError("bins must contain ≥ 2 phase bins."))
    length(pacd) == length(bins) || throw(
        ArgumentError(
            "Length of pacd ($(length(pacd))) and number of bins ($(length(bins))) must be equal.",
        ),
    )
    all(isfinite, pacd) || throw(ArgumentError("pacd must contain finite values."))

    GLMakie.activate!(; title = "plot_pac()")
    fig = GLMakie.Figure(; size = (1200, 600))
    !isempty(title) && GLMakie.Label(fig[0, 1:2], title; fontsize = 20)

    ax1 = _phase_axis(
        fig[1, 1];
        xlabel = "Phase of the low-frequency band [°]",
        ylabel = "Normalized amplitude",
        title = "Amplitude of the high-frequency band",
    )
    # the dashed line: the uniform distribution (no coupling)
    _phase_bars!(
        ax1,
        bins,
        pacd;
        color = mono ? :lightgrey : :lightblue,
        ref = 1 / length(bins),
    )

    ax2 = _polar_axis(
        fig[1, 2];
        title = "Preferred phase, $label = $(round(pacv; digits = 3))",
    )
    _polar_profile!(ax2, bins, pacd; color = :black)
    # uniform distribution
    _polar_profile!(
        ax2,
        bins,
        fill(1 / length(bins), length(bins));
        color = :grey,
        linewidth = 1,
    )
    GLMakie.lines!(
        ax2,
        [0, paca],
        [0, maximum(pacd)];
        color = mono ? :black : :red,
        linewidth = 2,
    )
    GLMakie.rlims!(ax2, 0, maximum(pacd) * 1.05)

    return fig
end

# phase bin and its amplitude under the mouse cursor in the bars of the plot of `pac()`
function _hover_pac!(
    fig::GLMakie.Figure,
    bins::AbstractVector,
    pacd::AbstractVector,
    label::String,
)::Nothing
    ax = _main_axis(fig)
    x = rad2deg.(bins)
    show! = _hover_marker!(ax, (x[1], pacd[1]); line = false)
    _on_hover(ax) do cx, _
        isnothing(cx) && return show!(nothing)
        i = argmin(abs.(x .- cx))
        pos = "$(round(x[i]; digits = 1))°"
        return show!((x[i], pacd[i]), _hover_text(label, pos, pacd[i], ""))
    end
    return nothing
end
