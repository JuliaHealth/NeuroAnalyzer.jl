export plot_polar
export plot_phase
export plot_ispc
export plot_pli
export plot_itpc
export plot_itpc_spec
export plot_itpc_frq
export plot_itpc_topo

"""
    plot_polar(s; <keyword arguments>)

Create a polar plot from signal data with customizable styling.

# Arguments

- `s::Union{AbstractVector, AbstractMatrix}`: input data to plot; vector must contain 2 values: phases and lengths; matrix must contain 2 columns: phases and lengths
- `m::Tuple{Real, Real}=(0, 0)`: major value to plot
- `title::String=""`: plot title
- `mono::Bool=false`: if `true`, use a monochrome palette
- `ticks::Bool=true`: draw x- and y-axis ticks

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`plot_itpc()`
"""
function plot_polar(
    s::Union{AbstractVector, AbstractMatrix};
    m::Tuple{Real, Real} = (0, 0),
    title::String = "",
    mono::Bool = false,
    ticks::Bool = true,
)::GLMakie.Figure
    # validate
    size(s, 1) == 2 && (s = s')
    length(m) == 2 ||
        throw(ArgumentError("m must contain 2 values: phases and lengths."))
    ndims(s) > 1 && size(s, 2) != 2 &&
        throw(ArgumentError("signal must contain 2 columns: phases and lengths."))

    # prepare plot
    GLMakie.activate!(; title = "plot_polar()")
    fig = GLMakie.Figure(; size = (800, 800))

    # create axis with customizable properties
    ax = _polar_axis(fig[1, 1]; title = title, rticks = true)
    !ticks && hidespines!(ax)

    # phases: unit vectors (vector) or vectors of the given lengths (matrix)
    if ndims(s) == 1
        _polar_rays!(ax, s; linewidth = 2)
    else
        _polar_rays!(ax, s[:, 1]; r = s[:, 2], linewidth = 2)
    end

    if m != (0, 0)
        GLMakie.lines!(
            ax,
            [0, m[1]], [0, m[2]];
            linewidth = 2,
            color     = mono ? :darkgray : :red,
        )
    end

    return fig
end

"""
    plot_phase(ph, sf; <keyword arguments>)

Plot phase values from time-frequency analysis with customizable styling and units.

# Arguments

- `ph::Vector{Float64}`: vector of phase values (radians or degrees)
- `sf::Vector{Float64}`: vector of corresponding frequencies or time points
- `unit::Symbol=:rad`: phase unit specification (`:rad` radians or `:deg` degrees)
- `type::Symbol=:line`: plot type (`:line`: line plot, `:stem`: stem plot with markers)
- `xlabel::String="default"`: x-axis label
- `ylabel::String="default"`: y-axis label
- `title::String="default"`: plot title

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`phs()`, `spectrogram()`
"""
function plot_phase(
    ph::Vector{Float64},
    sf::Vector{Float64};
    unit::Symbol = :rad,
    type::Symbol = :line,
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
)::GLMakie.Figure
    # validate
    _check_var(unit, [:rad, :deg], "unit")
    _check_var(type, [:line, :stem], "type")
    length(ph) == length(sf) || throw(
        ArgumentError(
            "Length of phases ($(length(ph))) and frequencies ($(length(sf))) must be equal.",
        ),
    )

    # set default values
    xl, yl, tt = _set_defaults(
        xlabel, ylabel, title,
        "Frequency [Hz]",
        unit === :rad ? "Phase [rad]" : "Phase [°]",
        "",
    )

    # prepare plot
    GLMakie.activate!(; title = "plot_phase()")
    fig = GLMakie.Figure(; size = (900, 450))

    # create axis with customizable properties
    ax = GLMakie.Axis(
        fig[1, 1];
        xlabel = xl,
        ylabel = yl,
        title  = tt,
        _frq_axis_kwargs(:lin)...,
        _VALUE_AXIS_KWARGS...,
        xautolimitmargin = (0, 0),
        yautolimitmargin = (0.05, 0.05),
        _AXIS_LOCK_KWARGS...,
    )
    GLMakie.xlims!(ax, _xlims(sf))
    _style_axis!(ax)

    if type === :line
        GLMakie.lines!(sf, ph; linewidth = 1, color = :black)
    else
        GLMakie.stem!(sf, ph; markersize = 10, color = :black)
    end

    return fig
end

# signals, signal difference, phases, phase difference and their polar views of a phase coupling
# measure (ISPC, PLI); `value` / `angle`: the length / angle of the resultant vector
function _plot_phase_coupling(
    t::AbstractVector,
    s1::AbstractVector,
    s2::AbstractVector,
    sd::AbstractVector,
    phd::AbstractVector,
    s1ph::AbstractVector,
    s2ph::AbstractVector,
    value::Real,
    angle::Real,
    name::String,
    unit::String,
)::GLMakie.Figure
    # validate
    n = length(t)
    all(==(n), length.((s1, s2, sd, phd, s1ph, s2ph))) ||
        throw(ArgumentError("t, s1, s2, sd, phd, s1ph and s2ph must have the same length."))

    GLMakie.activate!(; title = "plot_$(lowercase(name))()")
    fig = GLMakie.Figure(; size = (1200, 900))
    yl = isempty(unit) ? "Amplitude" : "Amplitude [$unit]"
    function line_axis(pos, ylabel, title)
        ax = GLMakie.Axis(
            fig[pos...];
            xlabel = "Time [s]",
            ylabel = ylabel,
            title = title,
            _TIME_AXIS_KWARGS...,
            _VALUE_AXIS_LOW_KWARGS...,
            xautolimitmargin = (0, 0),
            yautolimitmargin = (0.05, 0.05),
            _AXIS_LOCK_KWARGS...,
        )
        _style_axis!(ax)
        return ax
    end
    ax1 = line_axis((1, 1), yl, "Signals")
    GLMakie.lines!(ax1, t, s1; color = :black)
    GLMakie.lines!(ax1, t, s2; color = :gray)
    ax2 = line_axis((1, 2), yl, "Signal difference")
    GLMakie.linkyaxes!(ax1, ax2)
    GLMakie.lines!(ax2, t, sd; color = :black, linewidth = 1)
    ax3 = line_axis((2, 1), "Phase [rad]", "Phases")
    GLMakie.lines!(ax3, t, s1ph; color = :black)
    GLMakie.lines!(ax3, t, s2ph; color = :gray)
    ax4 = line_axis((2, 2), "Phase [rad]", "Phase difference")
    GLMakie.linkyaxes!(ax3, ax4)
    GLMakie.lines!(ax4, t, phd; color = :black, linewidth = 1)

    # polar views: unit vectors at every phase
    ax5 = _polar_axis(fig[3, 1]; title = "Phases")
    _polar_rays!(ax5, s1ph; color = :black)
    _polar_rays!(ax5, s2ph; color = :gray)
    ax6 = _polar_axis(
        fig[3, 2];
        title = "Phase difference and $name = $(round(value; digits = 2))",
    )
    _polar_rays!(ax6, phd)
    GLMakie.lines!(ax6, [0, angle], [0, value]; color = :red, linewidth = 2)

    return fig
end

"""
    plot_ispc(t, s1, s2; <keyword arguments>)

Plot ISPC (Inter-Subject-Phase Clustering) of two signals, as calculated by `ispc()`.

# Arguments

- `t::AbstractVector`: time points
- `s1::AbstractVector`: signal 1
- `s2::AbstractVector`: signal 2
- `ispcv::Real`: ISPC value
- `ispca::Real`: ISPC angle
- `sd::AbstractVector`: signal difference (s2 - s1)
- `phd::AbstractVector`: phase difference (s2 - s1)
- `s1ph::AbstractVector`: signal 1 phases
- `s2ph::AbstractVector`: signal 2 phases
- `unit::String=""`: signal unit

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`ispc()`, `plot_pli()`
"""
function plot_ispc(
    t::AbstractVector,
    s1::AbstractVector,
    s2::AbstractVector;
    ispcv::Real,
    ispca::Real,
    sd::AbstractVector,
    phd::AbstractVector,
    s1ph::AbstractVector,
    s2ph::AbstractVector,
    unit::String = "",
)::GLMakie.Figure
    return _plot_phase_coupling(t, s1, s2, sd, phd, s1ph, s2ph, ispcv, ispca, "ISPC", unit)
end

"""
    plot_pli(t, s1, s2; <keyword arguments>)

Plot PLI (Phase Lag Index) of two signals, as calculated by `pli()`.

# Arguments

- `t::AbstractVector`: time points
- `s1::AbstractVector`: signal 1
- `s2::AbstractVector`: signal 2
- `pv::Real`: PLI value
- `sd::AbstractVector`: signal difference (s2 - s1)
- `phd::AbstractVector`: phase difference (s2 - s1)
- `s1ph::AbstractVector`: signal 1 phases
- `s2ph::AbstractVector`: signal 2 phases
- `unit::String=""`: signal unit

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`pli()`, `plot_ispc()`
"""
function plot_pli(
    t::AbstractVector,
    s1::AbstractVector,
    s2::AbstractVector;
    pv::Real,
    sd::AbstractVector,
    phd::AbstractVector,
    s1ph::AbstractVector,
    s2ph::AbstractVector,
    unit::String = "",
)::GLMakie.Figure
    return _plot_phase_coupling(t, s1, s2, sd, phd, s1ph, s2ph, pv, 0.0, "PLI", unit)
end

"""
    plot_itpc(itpcph; <keyword arguments>)

Plot ITPC (Inter-Trial-Phase Clustering) at a time point, as calculated by `itpc()`: the distribution of the phases across trials and their resultant vector.

# Arguments

- `itpcph::AbstractVector`: phases of the trials at the time point
- `itpcv::Real`: ITPC (or ITPCz / weighted ITPC) value
- `itpca::Real`: ITPC angle
- `label::String="ITPC"`: name of the value (e.g. `"ITPCz"`, `"wITPC"`)
- `title::String=""`: plot title

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`itpc()`, `itpc_spec()`, `plot_itpc_spec()`, `plot_itpc_topo()`, `plot_itpc_frq()`
"""
function plot_itpc(
    itpcph::AbstractVector;
    itpcv::Real,
    itpca::Real,
    label::String = "ITPC",
    title::String = "",
)::GLMakie.Figure
    isempty(itpcph) && throw(ArgumentError("itpcph must not be empty."))

    GLMakie.activate!(; title = "plot_itpc()")
    fig = GLMakie.Figure(; size = (1200, 600))
    !isempty(title) && GLMakie.Label(fig[0, 1:2], title; fontsize = 20)
    ax1 = GLMakie.Axis(
        fig[1, 1];
        xlabel = "Phase angle [rad]",
        ylabel = "Count/bin",
        title = "Phase angles across trials",
        _AXIS_LOCK_KWARGS...,
    )
    _style_axis!(ax1)
    GLMakie.hist!(ax1, itpcph; bins = 15, color = :grey)
    ax2 = _polar_axis(fig[1, 2]; title = "Phases, $label = $(round(itpcv; digits = 2))")
    _polar_rays!(ax2, itpcph)
    GLMakie.lines!(ax2, [0, itpca], [0, itpcv]; color = :red, linewidth = 2)

    return fig
end

"""
    plot_itpc_spec(t, f, itpcs; <keyword arguments>)

Plot the time-frequency map of ITPC (Inter-Trial-Phase Clustering), as calculated by `itpc_spec()`.

# Arguments

- `t::AbstractVector`: time points
- `f::AbstractVector`: frequencies
- `itpcs::AbstractMatrix`: ITPC (or ITPCz), frequencies × time points
- `flim::Tuple{Real, Real}=(f[1], f[end])`: frequency limits
- `frq::Symbol=:lin`: frequency axis scaling (`:lin` or `:log`)
- `xlabel::String="Time [s]"`: x-axis label
- `ylabel::String="Frequency [Hz]"`: y-axis label
- `title::String="ITPC spectrogram"`: plot title
- `cb_title::String="ITPC"`: color bar title
- `mono::Bool=false`: if `true`, use a monochrome palette

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`plot_itpc()`, `plot_itpc_topo()`, `plot_itpc_frq()`
"""
function plot_itpc_spec(
    t::AbstractVector,
    f::AbstractVector,
    itpcs::AbstractMatrix;
    flim::Tuple{Real, Real} = (f[1], f[end]),
    frq::Symbol = :lin,
    xlabel::String = "Time [s]",
    ylabel::String = "Frequency [Hz]",
    title::String = "ITPC spectrogram",
    cb_title::String = "ITPC",
    mono::Bool = false,
)::GLMakie.Figure
    return _plot_tfmap(
        t, f, itpcs;
        ylim = flim,
        yscale = frq,
        xlabel = xlabel,
        ylabel = ylabel,
        title = title,
        cb_title = cb_title,
        mono = mono,
        wtitle = "plot_itpc_spec()",
    )
end

"""
    plot_itpc_frq(t, s; <keyword arguments>)

Plot ITPC (Inter-Trial-Phase Clustering) over time at one frequency (a row of the `itpc_spec()` result).

# Arguments

- `t::AbstractVector`: time points
- `s::AbstractVector`: ITPC (or ITPCz) at the frequency
- `xlabel::String="Time [s]"`: x-axis label
- `ylabel::String="ITPC"`: y-axis label
- `title::String=""`: plot title

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`plot_itpc()`, `plot_itpc_spec()`, `plot_itpc_topo()`
"""
function plot_itpc_frq(
    t::AbstractVector,
    s::AbstractVector;
    xlabel::String = "Time [s]",
    ylabel::String = "ITPC",
    title::String = "",
)::GLMakie.Figure
    length(t) == length(s) ||
        throw(
            ArgumentError(
                "Lengths of t ($(length(t))) and s ($(length(s))) must be equal.",
            ),
        )

    # ITPC is in [0, 1]; ITPCz is not bounded
    return _plot_lines(
        t, s;
        xaxis = :time,
        ylim = maximum(s) <= 1 ? (0, 1) : nothing,
        xlabel = xlabel,
        ylabel = ylabel,
        title = title,
        wtitle = "plot_itpc_frq()",
    )
end

"""
    plot_itpc_topo(locs, t, s; <keyword arguments>)

Plot a topographical map of ITPC (Inter-Trial-Phase Clustering) over time: ITPC (or ITPCz) of each channel as a small plot at its location, e.g. at one frequency (rows of the `itpc_spec()` results of the channels). All channels share the y-axis range (0–1 for ITPC), so their values can be compared.

With `gui = true`, left-clicking a channel opens its full plot (`plot_itpc_frq()`) in a new window.

# Arguments

- `locs::DataFrame`: channel location data, one row per channel of `s`
- `t::AbstractVector`: time points
- `s::AbstractMatrix`: ITPC (or ITPCz), shape (channels, time points)
- `xlabel::String="Time [s]"`: x-axis label (full plot opened on click)
- `ylabel::String="ITPC"`: y-axis label (full plot opened on click)
- `title::String=""`: plot title
- `cart::Bool=false`: if `true`, use Cartesian coordinates, otherwise use polar coordinates
- `head::Bool=true`: if `true`, draw head outline
- `gui::Bool=true`: if `true`, keep window open and interactive

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true` (the figure is shown in the interactive window)

# See also

`plot_itpc()`, `plot_itpc_spec()`, `plot_itpc_frq()`
"""
function plot_itpc_topo(
    locs::DataFrame,
    t::AbstractVector,
    s::AbstractMatrix;
    xlabel::String = "Time [s]",
    ylabel::String = "ITPC",
    title::String = "",
    cart::Bool = false,
    head::Bool = true,
    gui::Bool = true,
)::Union{Nothing, GLMakie.Figure}
    # validate
    size(s, 2) == length(t) || throw(
        ArgumentError(
            "Number of time points of s ($(size(s, 2))) and length of t ($(length(t))) must be equal.",
        ),
    )
    locs = _topo_grid_locs(locs, size(s, 1))

    # common y-axis range: ITPC is in [0, 1], ITPCz is not bounded
    smax = maximum(s)
    yl = smax <= 1 ? (0.0, 1.0) : (0.0, Float64(smax))

    return _topo_grid(
        locs,
        (ax, idx) -> _topo_grid_lines!(ax, t, s[idx, :]; ylim = yl);
        full = idx -> begin
            fig = plot_itpc_frq(
                t, s[idx, :];
                xlabel = xlabel,
                ylabel = ylabel,
                title = _topo_grid_title(locs[idx, :label], title),
            )
            _hover_readout!(fig, [locs[idx, :label]]; xunits = "s")
            return fig
        end,
        title = title,
        cart = cart,
        head = head,
        gui = gui,
        wtitle = "plot_itpc_topo()",
    )
end

"""
    plot_itpc_topo(locs, t, f, s; <keyword arguments>)

Plot a topographical map of ITPC (Inter-Trial-Phase Clustering) time-frequency maps: the `itpc_spec()` result (ITPC or ITPCz) of each channel as a small map at its location. All channels share the color range (0–1 for ITPC), so their values can be compared.

With `gui = true`, left-clicking a channel opens its full map (`plot_itpc_spec()`) in a new window.

# Arguments

- `locs::DataFrame`: channel location data, one row per channel of `s`
- `t::AbstractVector`: time points
- `f::AbstractVector`: frequencies
- `s::AbstractArray{<:Real, 3}`: ITPC (or ITPCz), shape (frequencies, time points, channels), e.g. `cat((itpc_spec(obj; ch = c).itpcs for c in chs)...; dims = 3)`
- `flim::Tuple{Real, Real}=(f[1], f[end])`: frequency limits
- `frq::Symbol=:lin`: frequency axis scaling (`:lin` or `:log`)
- `xlabel::String="Time [s]"`: x-axis label (full map opened on click)
- `ylabel::String="Frequency [Hz]"`: y-axis label (full map opened on click)
- `title::String=""`: plot title
- `cb_title::String="ITPC"`: color bar title (full map opened on click)
- `cmap::Symbol=:darktest`: color map
- `mono::Bool=false`: if `true`, use a monochrome palette
- `cart::Bool=false`: if `true`, use Cartesian coordinates, otherwise use polar coordinates
- `head::Bool=true`: if `true`, draw head outline
- `gui::Bool=true`: if `true`, keep window open and interactive

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true` (the figure is shown in the interactive window)

# See also

`plot_itpc()`, `plot_itpc_spec()`, `plot_itpc_frq()`
"""
function plot_itpc_topo(
    locs::DataFrame,
    t::AbstractVector,
    f::AbstractVector,
    s::AbstractArray{<:Real, 3};
    flim::Tuple{Real, Real} = (f[1], f[end]),
    frq::Symbol = :lin,
    xlabel::String = "Time [s]",
    ylabel::String = "Frequency [Hz]",
    title::String = "",
    cb_title::String = "ITPC",
    cmap::Symbol = :darktest,
    mono::Bool = false,
    cart::Bool = false,
    head::Bool = true,
    gui::Bool = true,
)::Union{Nothing, GLMakie.Figure}
    # validate
    size(s, 1) == length(f) || throw(
        ArgumentError(
            "Number of frequencies of s ($(size(s, 1))) and length of f ($(length(f))) must be equal.",
        ),
    )
    size(s, 2) == length(t) || throw(
        ArgumentError(
            "Number of time points of s ($(size(s, 2))) and length of t ($(length(t))) must be equal.",
        ),
    )
    _check_var(frq, [:lin, :log], "frq")
    _check_tuple(flim, extrema(f), "flim")
    flim = _log_flim(f, flim, frq)
    locs = _topo_grid_locs(locs, size(s, 3))

    # frequency limits
    f1 = vsearch(flim[1], f)
    f2 = vsearch(flim[2], f)

    # common color range: ITPC is in [0, 1], ITPCz is not bounded
    smax = maximum(@view(s[f1:f2, :, :]))
    cr = smax <= 1 ? (0.0, 1.0) : (0.0, Float64(smax))
    pal = _palette(cmap; mono = mono)

    return _topo_grid(
        locs,
        (ax, idx) -> _topo_grid_map!(
            ax, t, f[f1:f2], s[f1:f2, :, idx];
            crange = cr,
            colormap = pal,
        );
        full = idx -> begin
            fig = plot_itpc_spec(
                t, f, s[:, :, idx];
                flim = flim,
                frq = frq,
                xlabel = xlabel,
                ylabel = ylabel,
                title = _topo_grid_title(locs[idx, :label], title),
                cb_title = cb_title,
                mono = mono,
            )
            _hover_readout!(fig; xunits = "s", yunits = "Hz")
            return fig
        end,
        axis_kwargs = (;
            yscale = frq === :log ? log10 : identity,
            yautolimitmargin = (0, 0),
        ),
        title = title,
        cart = cart,
        head = head,
        gui = gui,
        wtitle = "plot_itpc_topo()",
    )
end

"""
    plot_itpc(obj; <keyword arguments>)

Calculate and plot ITPC (Inter-Trial-Phase Clustering) of an epoched NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object (≥ 2 epochs)
- `ch::Union{String, Vector{String}, Regex}`: channel name(s); a single channel for `type = :polar`, `:spec` and `:frq`
- `type::Symbol=:polar`: plot type:
    - `:polar`: phases of the epochs at the time point `t` and their resultant vector (`itpc()`, `plot_itpc()`); phases of the signal (Hilbert transform)
    - `:spec`: time-frequency map (`itpc_spec()`, `plot_itpc_spec()`)
    - `:frq`: ITPC over time at the frequency `f` (`plot_itpc_frq()`)
    - `:topo`: topographical map of the channels (`plot_itpc_topo()`): ITPC over time at the frequency `f` or, if `f` is not given, time-frequency maps
- `t::Union{Nothing, Real}=nothing`: time point in seconds (`type = :polar`)
- `f::Union{Nothing, Real}=nothing`: frequency in Hz (`type = :frq` and `:topo`); phases of the Morlet wavelet convolution, as in `itpc_spec()`
- `flim::Tuple{Real, Real}=(0, sr(obj) / 2)`: frequency limits of the time-frequency maps
- `nfrq::Int64=_tlength(flim)`: number of frequencies of the time-frequency maps
- `frq::Symbol=:lin`: frequency scaling of the time-frequency maps (`:lin` or `:log`)
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=(3, 10)`: number of cycles of the Morlet wavelets (see `itpc_spec()`); at the frequency `f` the number of cycles of `f` in the time-frequency map with `flim` and `frq`
- `w::Union{Vector{<:Real}, Nothing}=nothing`: optional weights of the epochs (wITPC)
- `z::Bool=false`: if `true`, plot Rayleigh's ITPC z statistic (ITPCz) instead of ITPC
- `xlabel::String="default"`: x-axis label
- `ylabel::String="default"`: y-axis label
- `title::String="default"`: plot title
- `mono::Bool=false`: if `true`, use a monochrome palette
- `cart::Bool=false`: if `true`, use Cartesian coordinates of the channel locations (`type = :topo`)
- `head::Bool=true`: if `true`, draw head outline (`type = :topo`)
- `gui::Bool=true`: if `true`, the plot is interactive: frequency, time and ITPC under the mouse cursor (`type = :spec` and `:frq`); the figure is returned, except for `type = :topo` (the window is kept open)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` for `type = :topo` with `gui = true` (the figure is shown in the interactive window)

# See also

`itpc()`, `itpc_spec()`, `plot_itpc_spec()`, `plot_itpc_topo()`, `plot_itpc_frq()`

# Examples

```julia
e = epoch(eeg; marker_value = "s70", offset = 0.5, ep_len = 1.5)
plot_itpc(e; ch = "Cz", type = :polar, t = 0.1, f = 6, gui = false)
```
"""
function plot_itpc(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    type::Symbol = :polar,
    t::Union{Nothing, Real} = nothing,
    f::Union{Nothing, Real} = nothing,
    flim::Tuple{Real, Real} = (0, sr(obj) / 2),
    nfrq::Int64 = _tlength(flim),
    frq::Symbol = :lin,
    ncyc::Union{Int64, Tuple{Int64, Int64}} = (3, 10),
    w::Union{Vector{<:Real}, Nothing} = nothing,
    z::Bool = false,
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    mono::Bool = false,
    cart::Bool = false,
    head::Bool = true,
    gui::Bool = true,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::Union{Nothing, GLMakie.Figure}
    # validate
    _check_var(type, [:polar, :spec, :frq, :topo], "type")
    nepochs(obj) >= 2 || throw(ArgumentError("OBJ must contain ≥ 2 epochs."))
    ch = _plot_obj_ch(obj, ch; exclude_bad_channels = exclude_bad_channels)
    type === :topo || length(ch) == 1 ||
        throw(ArgumentError("For type = :$type ch must specify a single channel."))
    if type in (:frq, :topo) && !isnothing(f)
        0 < f <= sr(obj) / 2 || throw(ArgumentError("f must be in (0, $(sr(obj) / 2)] Hz."))
    end
    type === :frq && isnothing(f) &&
        throw(ArgumentError("For type = :frq f must be specified."))
    _check_ncyc(ncyc)
    # number of wavelet cycles at the frequency f (as in the time-frequency map)
    nc_f = isnothing(f) ? 0 : _itpc_ncyc(f, ncyc; flim = flim, frq = frq)

    lbl = z ? "ITPCz" : "ITPC"
    clabels = labels(obj)[ch]
    dflt(v, d) = v == "default" ? d : v
    xl = dflt(xlabel, "Time [s]")

    if type === :polar
        isnothing(t) && throw(ArgumentError("For type = :polar t must be specified."))
        r = itpc(obj; ch = clabels[1], t = t, w = w, exclude_bad_channels = false)
        return plot_itpc(
            r.itpcph[1, :];
            itpcv = z ? r.itpcz[1] : r.itpcv[1],
            itpca = r.itpca[1],
            label = lbl,
            title = dflt(title, "$lbl, channel $(clabels[1]), t = $t s"),
        )
    elseif type === :spec
        r = itpc_spec(
            obj;
            ch = clabels[1], flim = flim, nfrq = nfrq, frq = frq, ncyc = ncyc, w = w,
            exclude_bad_channels = false,
        )
        fig = plot_itpc_spec(
            obj.epoch_time, r.f, z ? r.itpczs : r.itpcs;
            frq = frq,
            xlabel = xl,
            ylabel = dflt(ylabel, "Frequency [Hz]"),
            title = dflt(title, "$lbl spectrogram, channel $(clabels[1])"),
            cb_title = lbl,
            mono = mono,
        )
        gui && _hover_readout!(fig; xunits = "s", yunits = "Hz")
        return fig
    elseif type === :frq
        r = _itpc_frq(obj, ch[1], f; w = w, ncyc = nc_f)
        fig = plot_itpc_frq(
            obj.epoch_time, z ? r.itpcz : r.itpcv;
            xlabel = xl,
            ylabel = dflt(ylabel, lbl),
            title = dflt(title, "$lbl at $f Hz, channel $(clabels[1])"),
        )
        gui && _hover_readout!(fig, [clabels[1]]; xunits = "s")
        return fig
    end

    # type = :topo
    locs = _plot_obj_locs(obj, ch)
    if isnothing(f)
        # time-frequency maps of the channels
        maps = [
            itpc_spec(
                obj;
                ch = c, flim = flim, nfrq = nfrq, frq = frq, ncyc = ncyc, w = w,
                exclude_bad_channels = false,
            ) for c in clabels
        ]
        return plot_itpc_topo(
            locs, obj.epoch_time, maps[1].f,
            cat((z ? m.itpczs : m.itpcs for m in maps)...; dims = 3);
            frq = frq,
            xlabel = xl,
            ylabel = dflt(ylabel, "Frequency [Hz]"),
            title = dflt(title, "$lbl spectrograms"),
            cb_title = lbl,
            mono = mono,
            cart = cart,
            head = head,
            gui = gui,
        )
    end
    # ITPC over time at the frequency f
    s = reduce(
        vcat,
        (r = _itpc_frq(obj, c, f; w = w, ncyc = nc_f); permutedims(z ? r.itpcz : r.itpcv)) for c in ch
    )
    return plot_itpc_topo(
        locs, obj.epoch_time, s;
        xlabel = xl,
        ylabel = dflt(ylabel, lbl),
        title = dflt(title, "$lbl at $f Hz"),
        cart = cart,
        head = head,
        gui = gui,
    )
end

# values under the mouse cursor in the axes of `_plot_phase_coupling()` (not in the polar ones)
function _hover_coupling!(fig::GLMakie.Figure, ch1::String, ch2::String)::Nothing
    for (ax, names) in zip(_axes(fig), repeat([[ch1, ch2], ["difference"]], 2))
        _hover_readout!(ax, names)
    end
    return nothing
end

# signals of two channels of one epoch and their phase synchronization (`ispc()` or `pli()`)
function _plot_obj_coupling(
    obj::NA.NEURO,
    ch1::String,
    ch2::String,
    ep::Int64,
    exclude_bad_channels::Bool,
    fun::Function,
)
    c1, l1 =
        _plot_obj_ch1(obj, ch1; exclude_bad_channels = exclude_bad_channels, name = "ch1")
    c2, l2 =
        _plot_obj_ch1(obj, ch2; exclude_bad_channels = exclude_bad_channels, name = "ch2")
    ep = _plot_obj_ep(obj, ep)
    r = fun(obj, obj; ch1 = l1, ch2 = l2, ep1 = ep, ep2 = ep, exclude_bad_channels = false)
    return (
        r = r,
        s1 = obj.data[c1, :, ep],
        s2 = obj.data[c2, :, ep],
        unit = _ch_units(obj, l1),
    )
end

"""
    plot_ispc(obj; <keyword arguments>)

Calculate (`ispc()`) and plot ISPC (Inter-Subject-Phase Clustering) of two channels of a NEURO object in one epoch.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch1::String`: first channel name
- `ch2::String`: second channel name
- `ep::Int64=1`: epoch number
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used
- `gui::Bool=true`: if `true`, the plot is interactive: time, amplitude and phase under the mouse cursor

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`ispc()`, `plot_pli()`

# Examples

```julia
plot_ispc(epoch(eeg; ep_len = 2); ch1 = "F3", ch2 = "F4")
```
"""
function plot_ispc(
    obj::NA.NEURO;
    ch1::String,
    ch2::String,
    ep::Int64 = 1,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    gui::Bool = true,
)::GLMakie.Figure
    d = _plot_obj_coupling(obj, ch1, ch2, ep, exclude_bad_channels, ispc)
    r = d.r
    fig = plot_ispc(
        obj.epoch_time, d.s1, d.s2;
        ispcv = r.ispcv[1],
        ispca = r.ispca[1],
        sd = r.sd[1, :, 1],
        phd = r.phd[1, :, 1],
        s1ph = r.s1ph[1, :, 1],
        s2ph = r.s2ph[1, :, 1],
        unit = d.unit,
    )

    gui && _hover_coupling!(fig, ch1, ch2)

    return fig
end

"""
    plot_pli(obj; <keyword arguments>)

Calculate (`pli()`) and plot PLI (Phase Lag Index) of two channels of a NEURO object in one epoch.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch1::String`: first channel name
- `ch2::String`: second channel name
- `ep::Int64=1`: epoch number
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used
- `gui::Bool=true`: if `true`, the plot is interactive: time, amplitude and phase under the mouse cursor

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`pli()`, `plot_ispc()`

# Examples

```julia
plot_pli(epoch(eeg; ep_len = 2); ch1 = "F3", ch2 = "F4")
```
"""
function plot_pli(
    obj::NA.NEURO;
    ch1::String,
    ch2::String,
    ep::Int64 = 1,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    gui::Bool = true,
)::GLMakie.Figure
    d = _plot_obj_coupling(obj, ch1, ch2, ep, exclude_bad_channels, pli)
    r = d.r
    fig = plot_pli(
        obj.epoch_time, d.s1, d.s2;
        pv = r.pv[1],
        sd = r.sd[1, :, 1],
        phd = r.phd[1, :, 1],
        s1ph = r.s1ph[1, :, 1],
        s2ph = r.s2ph[1, :, 1],
        unit = d.unit,
    )

    gui && _hover_coupling!(fig, ch1, ch2)

    return fig
end
