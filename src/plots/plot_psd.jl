export plot_psd
export plot_psd_3d
export plot_psd_topo

"""
    plot_psd(f, p; <keyword arguments>)

Plot the Power Spectral Density (PSD) with customizable visualization options.

# Arguments

- `f::Vector{Float64}`: vector of frequency values in Hz
- `p::Vector{Float64}`: vector of power spectral density values
- `flim::Tuple{Real, Real}=(f[1], f[end])`: frequency limits for the plots
- `xlabel::String=""`: x-axis label
- `ylabel::String=""`: y-axis label
- `title::String=""`: plot title
- `frq::Symbol=:lin`: frequency scaling (`:lin` for linear, `:log` for logarithmic)

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`plot_psd_3d()`, `plot_psd_topo()`, `psd()`
"""
function plot_psd(
    f::Vector{Float64},
    p::Vector{Float64};
    flim::Tuple{Real, Real} = (f[1], f[end]),
    xlabel::String = "",
    ylabel::String = "",
    title::String = "",
    frq::Symbol = :lin,
)::GLMakie.Figure
    # validate
    length(p) == length(f) || throw(
        ArgumentError("Length of powers vector must equal length of frequencies vector."),
    )
    _check_var(frq, [:lin, :log], "frq")
    _check_tuple(flim, extrema(f), "flim")

    return _plot_lines(
        f, p;
        xlim = flim,
        xaxis = :frq,
        xscale = frq,
        xlabel = xlabel,
        ylabel = ylabel,
        title = title,
        wtitle = "plot_psd()",
    )
end

"""
    plot_psd(f, p; <keyword arguments>)

Plot multi-channel Power Spectral Density (PSD) with customizable visualization options.

# Arguments

- `f::Vector{Float64}`: vector of frequency values in Hz
- `p::Matrix{Float64}`: matrix of power spectral density values, shape (channels, frequencies)
- `clabels::Vector{String}=string.(1:size(p, 1))`: channel labels
- `flim::Tuple{Real, Real}=(f[1], f[end])`: frequency limits for the plots
- `xlabel::String=""`: x-axis label
- `ylabel::String=""`: y-axis label
- `title::String=""`: plot title
- `mono::Bool=false`: if `true`, use a monochrome palette
- `frq::Symbol=:lin`: frequency scaling (`:lin` for linear, `:log` for logarithmic)
- `avg::Bool=false`: if `true`, plot averaged PSD across channels
- `ci95::Bool=false`: if `true`, plot mean and ±95% confidence interval of averaged PSDs
- `leg::Bool=true`: if `true`, draw a legend with channel labels (outside the plot, on the right; not drawn if it does not fit: too many channels)
- `bad::AbstractVector{Bool}=falses(size(p, 1))`: bad channels, drawn in light gray with a dashed line and labeled "(bad)"
- `exclude_bad::Bool=false`: if `true`, the bad channels are not used for the average and the 95% CI

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`plot_psd_3d()`, `plot_psd_topo()`, `psd()`
"""
function plot_psd(
    f::Vector{Float64},
    p::Matrix{Float64};
    clabels::Vector{String} = string.(1:size(p, 1)),
    flim::Tuple{Real, Real} = (f[1], f[end]),
    xlabel::String = "",
    ylabel::String = "",
    title::String = "",
    mono::Bool = false,
    frq::Symbol = :lin,
    avg::Bool = false,
    ci95::Bool = false,
    leg::Bool = true,
    bad::AbstractVector{Bool} = falses(size(p, 1)),
    exclude_bad::Bool = false,
)::GLMakie.Figure
    # validate
    size(p, 2) == length(f) || throw(
        ArgumentError("Length of powers vector must equal length of frequencies vector."),
    )
    _check_var(frq, [:lin, :log], "frq")
    _check_tuple(flim, extrema(f), "flim")

    return _plot_lines(
        f, p;
        clabels = clabels,
        xlim = flim,
        xaxis = :frq,
        xscale = frq,
        xlabel = xlabel,
        ylabel = ylabel,
        title = title,
        mono = mono,
        avg = avg,
        ci95 = ci95,
        leg = leg,
        bad = bad,
        exclude_bad = exclude_bad,
        wtitle = "plot_psd()",
    )
end

"""
    plot_psd_3d(f, p; <keyword arguments>)

Plot a 3D representation of multi-channel Power Spectral Density (PSD).

The figure shown in an interactive window responds to the keyboard shortcuts of the 3D plots: `HOME` (initial view), `r` (right), `l` (left), `f` (front), `b` (back), `t` (top), `s` (save as PNG).

# Arguments

- `f::Vector{Float64}`: vector of frequency values in Hz
- `p::Matrix{Float64}`: matrix of power values, shape (channels, frequencies)
- `clabels::Vector{String}=string.(1:size(p, 1))`: channel labels
- `db::Bool=true`: whether powers are normalized to dB
- `flim::Tuple{Real, Real}=(f[1], f[end])`: frequency limits
- `xlabel::String=""`: x-axis label
- `ylabel::String=""`: y-axis label
- `zlabel::String=""`: y-axis label
- `title::String=""`: plot title
- `cmap::Symbol=:darktest`: color map of the surface (`variant = :s`)
- `mono::Bool=false`: if `true`, use a monochrome palette
- `frq::Symbol=:lin`: frequency scaling (`:lin` for linear, `:log` for logarithmic; Makie 3D axes have no log scale, so log10-transformed frequencies are plotted with ticks labeled in Hz; a 0 Hz lower bound is truncated to the next frequency)
- `variant::Symbol=:w`: 3D visualization type:
    - `:w`: waterfall plot
    - `:s`: surface plot

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`plot_psd()`, `plot_psd_topo()`, `psd()`
"""
function plot_psd_3d(
    f::Vector{Float64},
    p::Matrix{Float64};
    clabels::Vector{String} = string.(1:size(p, 1)),
    db::Bool = true,
    flim::Tuple{Real, Real} = (f[1], f[end]),
    xlabel::String = "",
    ylabel::String = "",
    zlabel::String = "",
    title::String = "",
    cmap::Symbol = :darktest,
    mono::Bool = false,
    frq::Symbol = :lin,
    variant::Symbol = :w,
)::GLMakie.Figure
    # validate
    size(p, 2) == length(f) || throw(
        ArgumentError("Length of powers vector must equal length of frequencies vector."),
    )
    _check_var(frq, [:lin, :log], "frq")
    _check_tuple(flim, extrema(f), "flim")

    return _plot_3d(
        f, p;
        clabels = clabels,
        xlim = flim,
        xscale = frq,
        xlabel = xlabel,
        ylabel = ylabel,
        zlabel = zlabel,
        title = title,
        cmap = cmap,
        mono = mono,
        variant = variant,
        wtitle = "plot_psd_3d()",
    )
end

"""
    plot_psd_topo(locs, f, p; <keyword arguments>)

Plot a topographical map of Power Spectral Density (PSD) across channel locations.

On GLMakie, left-clicking a PSD opens a full plot of that channel in a new window, with the frequency and power under the mouse cursor shown.

# Arguments

- `locs::DataFrame`: channel location data
- `f::Vector{Float64}`: vector of frequency values in Hz
- `p::Matrix{Float64}`: matrix of power spectral density values, shape (channels, frequencies)
- `flim::Tuple{Real, Real}=(f[1], f[end])`: frequency limits for the plot
- `xlabel::String=""`: x-axis label (full plot opened on click)
- `ylabel::String=""`: y-axis label (full plot opened on click)
- `title::String=""`: plot title
- `frq::Symbol=:lin`: frequency scaling (`:lin` for linear, `:log` for logarithmic)
- `cart::Bool=false`: if `true`, use Cartesian coordinates, otherwise use polar coordinates
- `head::Bool=true`: if `true`, draw head outline
- `gui::Bool=true`: if `true`, keep window open and interactive

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true` (the figure is shown in the interactive window)

# See also

`plot_psd()`, `plot_psd_3d()`, `psd()`
"""
function plot_psd_topo(
    locs::DataFrame,
    f::Vector{Float64},
    p::Matrix{Float64};
    flim::Tuple{Real, Real} = (f[1], f[end]),
    title::String = "",
    xlabel::String = "",
    ylabel::String = "",
    frq::Symbol = :lin,
    cart::Bool = false,
    head::Bool = true,
    gui::Bool = true,
)::Union{Nothing, GLMakie.Figure}
    # validate
    size(p, 2) == length(f) || throw(
        ArgumentError("Length of powers vector must equal length of frequencies vector."),
    )
    _check_var(frq, [:lin, :log], "frq")
    _check_tuple(flim, extrema(f), "flim")
    locs = _topo_grid_locs(locs, size(p, 1))

    # log-scaled frequency axis: 0 Hz cannot be shown
    flim = _log_flim(f, flim, frq)
    f1 = vsearch(flim[1], f)
    f2 = vsearch(flim[2], f)

    return _topo_grid(
        locs,
        (ax, idx) -> _topo_grid_lines!(ax, f[f1:f2], p[idx, f1:f2]);
        full = idx -> begin
            fig = plot_psd(
                f[f1:f2], p[idx, f1:f2];
                xlabel = xlabel,
                ylabel = ylabel,
                title = _topo_grid_title(locs[idx, :label], title),
                flim = flim,
                frq = frq,
            )
            _hover_readout!(fig, [locs[idx, :label]]; xunits = "Hz")
            return fig
        end,
        axis_kwargs = (;
            xscale = frq === :lin ? identity : log10,
            yautolimitmargin = (0.1, 0.1),
        ),
        title = title,
        cart = cart,
        head = head,
        gui = gui,
        wtitle = "plot_psd_topo()",
    )
end
