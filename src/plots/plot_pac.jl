export plot_pac

"""
    plot_pac(bins, pacd; <keyword arguments>)

Plot phase-amplitude coupling (PAC), as calculated by `pac()`: the distribution of the amplitude of the high-frequency band over the phase bins of the low-frequency band (bars and polar profile) and the preferred phase.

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

`pac()`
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

# phase bin and its amplitude under the mouse cursor in the bars of `plot_pac()`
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

"""
    plot_pac(obj; <keyword arguments>)

Calculate and plot phase-amplitude coupling (PAC, see `pac()`) of a channel (or of two channels: phase of `ch`, amplitude of `ch2`): the amplitude distribution over the phase bins and the PAC value averaged over the epochs, the preferred phase as the circular mean of the epochs.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name (low-frequency band, phase)
- `ch2::Union{Nothing, String, Vector{String}, Regex}=nothing`: channel name of the high-frequency band (amplitude); if `nothing`, `ch` (within-channel PAC)
- `ep::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) to average
- `flo::Tuple{Real, Real}`: low-frequency band (phase) in Hz
- `fhi::Tuple{Real, Real}`: high-frequency band (amplitude) in Hz
- `method::Symbol=:mi`: PAC measure: `:mi` (modulation index) or `:mvl` (normalized mean vector length)
- `nbins::Int64=18`: number of phase bins
- `order::Int64=4`: order of the Butterworth filters
- `title::String="default"`: plot title
- `mono::Bool=false`: if `true`, use a monochrome palette
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used
- `gui::Bool=true`: if `true`, the plot is interactive: phase bin and its normalized amplitude under the mouse cursor (bars)

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`pac()`

# Examples

```julia
plot_pac(eeg; ch = "Fz", flo = (4, 8), fhi = (30, 45))
```
"""
function plot_pac(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    ch2::Union{Nothing, String, Vector{String}, Regex} = nothing,
    ep::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    flo::Tuple{Real, Real},
    fhi::Tuple{Real, Real},
    method::Symbol = :mi,
    nbins::Int64 = 18,
    order::Int64 = 4,
    title::String = "default",
    mono::Bool = false,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    gui::Bool = true,
)::GLMakie.Figure
    _, l1 = _plot_obj_ch1(obj, ch; exclude_bad_channels = exclude_bad_channels, name = "ch")
    _, l2 =
        isnothing(ch2) ? (0, l1) :
        _plot_obj_ch1(obj, ch2; exclude_bad_channels = exclude_bad_channels, name = "ch2")
    ep = _ep(obj, ep)

    r = pac(
        obj, obj;
        ch1 = l1, ch2 = l2, ep1 = ep, ep2 = ep,
        flo = flo, fhi = fhi, method = method, nbins = nbins, order = order,
        exclude_bad_channels = false,
    )
    lbl = method === :mi ? "MI" : "MVL"
    chs = l1 == l2 ? "channel $l1" : "phase: $l1, amplitude: $l2"
    ep_n = size(r.pacv, 2)

    pacd = vec(mean(r.pacd[1, :, :]; dims = 2))
    fig = plot_pac(
        r.bins,
        pacd;
        pacv = mean(r.pacv),
        paca = DSP.angle(mean(cis.(r.paca))),
        label = lbl,
        title = _plot_obj_dflt(
            title,
            "PAC $(flo[1])-$(flo[2]) Hz × $(fhi[1])-$(fhi[2]) Hz, $chs" *
            (ep_n > 1 ? " (mean of $ep_n epochs)" : ""),
        ),
        mono = mono,
    )

    gui && _hover_pac!(fig, r.bins, pacd, l1 == l2 ? l1 : "$(l1)–$(l2)")

    return fig
end
