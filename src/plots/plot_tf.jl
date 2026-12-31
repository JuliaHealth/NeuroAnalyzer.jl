export plot_eros
export plot_erop
export plot_imf
export plot_fi
export plot_dwc
export plot_env

"""
    plot_eros(sp, sf, st; <keyword arguments>)

Plot an Event-Related Oscillations (ERO) spectrogram with customizable visualization options.

# Arguments

- `sp::AbstractArray`: ERO spectrogram power values, shape (frequency, time, powers)
- `sf::AbstractVector`: vector of frequency values in Hz
- `st::AbstractVector`: vector of time values in seconds (the time axis is displayed in milliseconds)
- `db::Bool=true`: whether to display power values in decibels
- `frq::Symbol=:lin`: frequency scaling (`:lin` for linear, `:log` for logarithmic)
- `flim::Tuple{Real, Real}=(sf[1], sf[end])`: frequency limits for the plot
- `tm::Union{Nothing, Int64, Vector{Int64}} = nothing`: time markers (in milliseconds) to be plot as vertical lines, useful for adding topoplots at these time points
- `xlabel::String="default"`: x-axis label
- `ylabel::String="default"`: y-axis label
- `title::String="default"`: plot title
- `cb::Bool=true`: if `true`, show colorbar
- `cmap::Symbol=:darktest`: color map
- `mono::Bool=false`: if `true`, use a monochrome palette
- `units::String="μV"`: power units
- `smooth::Bool=false`: if `true`, apply Gaussian blur smoothing
- `ks::Int64=3`: smoothing kernel size; larger kernel means more smoothing

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`eros()`, `plot_erop()`, `plot_spectrogram()`
"""
function plot_eros(
    sp::AbstractArray,
    sf::AbstractVector,
    st::AbstractVector;
    db::Bool = true,
    frq::Symbol = :lin,
    flim::Tuple{Real, Real} = (sf[1], sf[end]),
    tm::Union{Nothing, Int64, Vector{Int64}} = nothing,
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    cb::Bool = true,
    cmap::Symbol = :darktest,
    mono::Bool = false,
    units::String = "μV",
    smooth::Bool = false,
    ks::Int64 = 3,
)::GLMakie.Figure
    # validate
    size(sp, 1) == length(sf) || throw(
        ArgumentError(
            "Length of sf ($(length(sf))) and number of spectrogram rows ($(size(sp, 1))) must be equal.",
        ),
    )
    size(sp, 2) == length(st) || throw(
        ArgumentError(
            "Length of st ($(length(st))) and number of spectrogram columns ($(size(sp, 2))) must be equal.",
        ),
    )
    ndims(sp) == 3 || throw(ArgumentError("sp must have 3 dimensions."))
    size(sp, 3) <= 2 || throw(ArgumentError("sp must contain ≤ 2 epochs."))
    ks > 0 || throw(ArgumentError("ks must be ≥ 1."))
    _check_var(frq, [:lin, :log], "frq")
    _check_tuple(flim, extrema(sf), "flim")

    # set color palette
    pal = _palette(cmap; mono = mono)

    # colorbar title
    cb_title = db ? "[dB $units^2/Hz]" : "[$units^2/Hz]"

    # set frequency limits
    flim = _log_flim(sf, flim, frq)

    # apply Gaussian filter if requested
    if smooth
        sp = copy(sp)
        for idx in axes(sp, 3)
            sp[:, :, idx] = imfilter(@view(sp[:, :, idx]), Kernel.gaussian(ks))
        end
    end

    # time is displayed in milliseconds
    st_ms = st .* 1000

    # time markers in milliseconds (a new local variable — do not mutate the input)
    tm_ms = if !isnothing(tm)
        markers = tm isa Int64 ? [tm] : tm
        for val in markers
            val / 1000 >= st[1] || throw(
                ArgumentError(
                    "tm value ($val) is out of epoch time segment ($(st[1]):$(st[end])).",
                ),
            )
            val / 1000 <= st[end] || throw(
                ArgumentError(
                    "tm value ($val) is out of epoch time segment ($(st[1]):$(st[end])).",
                ),
            )
        end
        Float64.(markers)
    else
        Float64[]
    end

    # log frequency axis: only positive frequencies (heatmap cell edges must be > 0)
    fr = frq === :log ? findall(>(0), sf) : collect(eachindex(sf))
    # displayed frequencies (used for the color range)
    fr_c = Base.filter(i -> flim[1] <= sf[i] <= flim[2], fr)
    isempty(fr_c) && (fr_c = fr)

    function _draw_axis(fig, pos, xl, yl, tt)
        ax = GLMakie.Axis(
            fig[pos...];
            xlabel = xl,
            ylabel = yl,
            title  = tt,
            _TIME_AXIS_KWARGS...,
            _frq_axis_kwargs(frq; axis = :y)...,
            _AXIS_LOCK_KWARGS...,
        )
        GLMakie.ylims!(ax, flim)
        _style_axis!(ax)
        return ax
    end

    # time markers (in milliseconds)
    function _draw_markers!(fig, pos, tms)
        for tmx in tms
            GLMakie.vlines!(fig[pos...], [tmx]; color = :black, linewidth = 1)
        end
    end

    # robust color range (1st-99th percentile of the finite values within flim): single near-zero bins in dB (e.g. -300 dB) would otherwise
    # compress the whole map into a few colors
    function _crange(m)
        v = Base.filter(isfinite, vec(m))
        isempty(v) && return (0.0, 1.0)
        lo, hi = quantile(v, 0.01), quantile(v, 0.99)
        return lo < hi ? (lo, hi) : extrema(v)
    end

    if size(sp, 3) == 1

        # set default values
        xl, yl, tt = _set_defaults(
            xlabel, ylabel, title,
            "Time [ms]", "Frequency [Hz]", "Averaged spectrograms of epochs",
        )

        # prepare plot
        GLMakie.activate!(; title = "plot_eros()")
        fig = GLMakie.Figure(; size = (900, 450))

        # create axis with customizable properties
        ax = _draw_axis(fig, (1, 1), xl, yl, tt)
        hm = GLMakie.heatmap!(
            ax, st_ms, sf[fr], sp[fr, :, 1]';
            colormap = pal, colorrange = _crange(sp[fr_c, :, 1]),
        )
        cb && _colorbar!(
            fig[1, 2],
            hm;
            ax = ax,
            label = cb_title,
            labelsize = 16,
        )
        _draw_markers!(fig, (1, 1), tm_ms)

    else

        # set default values
        xl1, yl1, tt1 = _set_defaults(
            xlabel, ylabel, title,
            "Time [ms]", "Frequency [Hz]", "ERP spectrogram",
        )
        xl2, yl2, tt2 = _set_defaults(
            xlabel, ylabel, title,
            "Time [ms]", "Frequency [Hz]", "Averaged spectrograms of ERP epochs",
        )

        # prepare plot
        GLMakie.activate!(; title = "plot_eros()")
        fig = GLMakie.Figure(; size = (1200, 800))

        # create axis with customizable properties
        ax1 = _draw_axis(fig, (1, 1), xl1, yl1, tt1)
        hm1 = GLMakie.heatmap!(
            ax1, st_ms, sf[fr], sp[fr, :, 1]';
            colormap = pal, colorrange = _crange(sp[fr_c, :, 1]),
        )
        cb && _colorbar!(
            fig[1, 2],
            hm1;
            ax = ax1,
            label = cb_title,
            labelsize = 16,
        )
        GLMakie.vlines!(ax1, [0]; linestyle = :dash, linewidth = 0.5, color = :black)
        _draw_markers!(fig, (1, 1), tm_ms)

        # create axis with customizable properties
        ax2 = _draw_axis(fig, (2, 1), xl2, yl2, tt2)
        hm2 = GLMakie.heatmap!(
            ax2, st_ms, sf[fr], sp[fr, :, 2]';
            colormap = pal, colorrange = _crange(sp[fr_c, :, 2]),
        )
        cb && _colorbar!(
            fig[2, 2],
            hm2;
            ax = ax2,
            label = cb_title,
            labelsize = 16,
        )
        GLMakie.vlines!(ax2, [0]; linestyle = :dash, linewidth = 0.5, color = :black)
        _draw_markers!(fig, (2, 1), tm_ms)
    end

    return fig
end

"""
    plot_erop(sp, sf; <keyword arguments>)

Plot the power spectrum of Event-Related Oscillations (ERO) with customizable visualization.

# Arguments

- `sp::AbstractArray`: ERO power values, shape (frequency, powers)
- `sf::AbstractVector`: vector of frequency values in Hz
- `db::Bool=true`: whether to display power values in decibels
- `xlabel::String="default"`: x-axis label
- `ylabel::String="default"`: y-axis label
- `title::String="default"`: plot title
- `frq::Symbol=:lin`: frequency scaling (`:lin` for linear, `:log` for logarithmic)
- `flim::Tuple{Real, Real}=(sf[1], sf[end])`: frequency limits for the plot
- `units::String="μV"`: power units
- `mono::Bool=false`: if `true`, use a monochrome palette

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`erop()`, `plot_eros()`
"""
function plot_erop(
    sp::AbstractArray,
    sf::AbstractVector;
    db::Bool = true,
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    flim::Tuple{Real, Real} = (sf[1], sf[end]),
    frq::Symbol = :lin,
    units::String = "μV",
    mono::Bool = false,
)::GLMakie.Figure
    # validate
    _in(flim[2], (sf[1], sf[end]), "flim")
    size(sp, 1) == length(sf) || throw(
        ArgumentError(
            "Length of sf ($(length(sf))) and number of power rows ($(size(sp, 1))) must be equal.",
        ),
    )
    ndims(sp) == 2 || throw(ArgumentError("sp must have 2 dimensions."))
    size(sp, 2) <= 2 || throw(ArgumentError("sp must contain ≤ 2 epochs."))
    _check_var(frq, [:lin, :log], "frq")

    # set frequency limits
    if frq === :log && flim[1] == 0
        _warn("Lower frequency bound truncated to $(sf[2]) Hz")
        flim = (sf[2], flim[2])
    end

    # set y-axis label
    power_ylabel = db ? "Power [dB $units^2/Hz]" : "Power [$units^2/Hz]"

    function _make_power_axis(fig, pos, xl, yl, tt)
        ax = GLMakie.Axis(
            fig[pos...];
            xlabel = xl,
            ylabel = yl,
            title  = tt,
            _frq_axis_kwargs(frq)...,
            _VALUE_AXIS_KWARGS...,
            _AXIS_LOCK_KWARGS...,
        )
        GLMakie.xlims!(ax, flim)
        _style_axis!(ax)
        return ax
    end

    # prepare plot
    GLMakie.activate!(; title = "plot_erop()")

    if size(sp, 2) == 1

        # set default values
        xl, _, tt = _set_defaults(
            xlabel, ylabel, title,
            "Frequency [Hz]", power_ylabel, "Averaged power-spectra of epochs",
        )

        # prepare plot
        fig = GLMakie.Figure(; size = (900, 450))

        # create axis with customizable properties
        ax = _make_power_axis(fig, (1, 1), xl, power_ylabel, tt)
        GLMakie.lines!(ax, sf, sp[:, 1]; color = :black)

    else

        # set default values
        xl, _, tt1 = _set_defaults(
            xlabel, ylabel, title,
            "Frequency [Hz]", power_ylabel, "ERP power-spectrum",
        )
        _, _, tt2 = _set_defaults(
            xlabel, ylabel, title,
            "Frequency [Hz]", power_ylabel, "Averaged power-spectra of ERP epochs",
        )

        # prepare plot
        fig = GLMakie.Figure(; size = (1200, 800))

        # create axis with customizable properties
        ax1 = _make_power_axis(fig, (1, 1), xl, power_ylabel, tt1)
        GLMakie.lines!(ax1, sf, sp[:, 1]; color = :black)

        ax2 = _make_power_axis(fig, (2, 1), xl, power_ylabel, tt2)
        GLMakie.lines!(ax2, sf, sp[:, 2]; color = :black)
    end

    return fig
end

"""
    plot_imf(imf; <keyword arguments>)

Plot intrinsic mode functions (IMF), the residual, and the reconstructed signal from Empirical Mode Decomposition (EMD).

# Arguments

- `imf::Matrix{Float64}`: matrix where each row represents an IMF component from EMD
- `n::Int64=size(imf, 1) - 1`: number of IMF components to plot
- `t::AbstractVector`: time points corresponding to the signal values

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`emd()`, `plot_dwc()`
"""
function plot_imf(
    imf::Matrix{Float64};
    n::Int64 = size(imf, 1) - 1,
    t::AbstractVector,
)::GLMakie.Figure
    # validate
    n > 0 || throw(ArgumentError("n must be ≥ 1."))
    n + 1 <= size(imf, 1) || throw(ArgumentError("n must be ≤ $(size(imf, 1) - 1)."))
    size(imf, 2) == length(t) || throw(
        ArgumentError(
            "Length of t ($(length(t))) and number of imf columns ($(size(imf, 2))) must be equal.",
        ),
    )

    # the last row of imf is the residual; the reconstruction is the sum of all rows
    s_restored = sum(imf; dims = 1)[:]
    imf_plot   = vcat(imf, s_restored')

    # set y-axis limits
    ylim   = (floor(minimum(imf_plot); digits = 0), ceil(maximum(imf_plot); digits = 0))
    ylim   = _tuple_max(ylim)
    yticks = [ylim[1], 0, ylim[2]]

    # prepare plot
    GLMakie.activate!(; title = "plot_imf()")
    fig = GLMakie.Figure(; size = (1200, 800))
    nr  = ceil(Int64, (n + 1) / 2)

    idx  = 1
    cidx = 1
    for idx1 = 1:nr
        cidx = 1
        for idx2 = 1:2
            if idx <= n + 1
                label = idx == n + 1 ? "Residual" : "IMF: $idx"
                # create axis with customizable properties
                ax = GLMakie.Axis(
                    fig[idx1, idx2];
                    xlabel = "Time [s]",
                    ylabel = "",
                    title  = label,
                    _TIME_AXIS_KWARGS...,
                    yticks = yticks,
                    _AXIS_LOCK_KWARGS...,
                )
                GLMakie.ylims!(ax, ylim)
                _style_axis!(ax)
                GLMakie.lines!(ax, t, imf[idx, :]; color = :black)
                idx  += 1
                cidx += 1
            end
        end
    end

    # place the reconstructed signal spanning both columns
    row = cidx == 1 ? nr : nr + 1
    ax  = GLMakie.Axis(
    fig[row, 1:2];
    xlabel = "Time [s]",
    ylabel = "",
    title  = "Reconstructed signal",
    _TIME_AXIS_KWARGS...,
    yticks = yticks,
    _AXIS_LOCK_KWARGS...
)
    GLMakie.ylims!(ax, ylim)
    _style_axis!(ax)
    GLMakie.lines!(ax, t, s_restored; color = :black)

    return fig
end

"""
    plot_fi(fi, st; <keyword arguments>)

Plot instantaneous frequency over time from time-frequency analysis (e.g., Hilbert-Huang Transform).

# Arguments

- `fi::Vector{Float64}`: vector of instantaneous frequency values in Hz
- `st::Vector{Float64}`: vector of time points in seconds corresponding to frequency values
- `xlabel::String="default"`: x-axis label, default is Time [s]
- `ylabel::String="default"`: y-axis label, default is Power [μV^2/Hz]
- `title::String="default"`: plot title

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`frqinst()`
"""
function plot_fi(
    fi::Vector{Float64},
    st::Vector{Float64};
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
)::GLMakie.Figure
    # validate
    length(fi) == length(st) || throw(
        ArgumentError(
            "Length of frequencies ($(length(fi))) and time points ($(length(st))) must be equal.",
        ),
    )

    # set default values
    xl, yl, tt = _set_defaults(xlabel, ylabel, title, "Time [s]", "Frequency [Hz]", "")

    # prepare plot
    GLMakie.activate!(; title = "plot_fi()")
    fig = GLMakie.Figure(; size = (900, 450))

    # create axis with customizable properties
    ax = GLMakie.Axis(
        fig[1, 1];
        xlabel = xl,
        ylabel = yl,
        title  = tt,
        _TIME_AXIS_KWARGS...,
        _AXIS_LOCK_KWARGS...,
    )
    GLMakie.xlims!(ax, _xlims(st))
    _style_axis!(ax)

    GLMakie.lines!(st, fi; linewidth = 1, color = :black)

    return fig
end

"""
    plot_dwc(dc; <keyword arguments>)

Plot discrete wavelet decomposition (DWC) coefficients showing signal decomposition across different scales.

# Arguments

- `dc::Matrix{Float64}`: matrix where each row represents wavelet coefficients at a specific decomposition level
- `n::Int64=size(dc, 1) - 1`: number of decomposition levels to plot
- `t::AbstractVector`: time points corresponding to the signal values

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`dwd()`, `idwd()`, `plot_imf()`
"""
function plot_dwc(
    dc::Matrix{Float64};
    n::Int64 = size(dc, 1) - 1,
    t::AbstractVector,
)::GLMakie.Figure
    # validate
    n > 1 || throw(ArgumentError("n must be > 1."))
    n <= size(dc, 1) - 1 || throw(ArgumentError("n must be ≤ $(size(dc, 1) - 1)."))
    size(dc, 2) == length(t) || throw(
        ArgumentError(
            "Length of t ($(length(t))) and number of dc columns ($(size(dc, 2))) must be equal.",
        ),
    )

    # set y-axis limits
    ylim   = (floor(minimum(dc); digits = 0), ceil(maximum(dc); digits = 1))
    ylim   = _tuple_max(ylim)
    yticks = unique([ylim[1], 0, ylim[2]])

    # prepare plot
    GLMakie.activate!(; title = "plot_dwc()")
    fig = GLMakie.Figure(; size = (1200, 800))
    nr  = ceil(Int64, (n + 1) / 2)

    # dc[1, :] is the original signal; coefficients start at dc[2, :]
    idx  = 2
    cidx = 1
    for idx1 = 1:nr
        cidx = 1
        for idx2 = 1:2
            if idx < n + 2
                ax = GLMakie.Axis(
                    fig[idx1, idx2];
                    xlabel = "Time [s]",
                    ylabel = "",
                    title  = "Coefficient #$(idx - 1)",
                    _TIME_AXIS_KWARGS...,
                    yticks = yticks,
                    _AXIS_LOCK_KWARGS...,
                )
                GLMakie.ylims!(ax, ylim)
                _style_axis!(ax)
                GLMakie.lines!(ax, t, dc[idx, :]; color = :black)
                idx  += 1
                cidx += 1
            end
        end
    end

    # place the original signal spanning both columns
    row = cidx == 1 ? nr : nr + 1
    ax  = GLMakie.Axis(
    fig[row, 1:2];
    xlabel = "Time [s]",
    ylabel = "",
    title  = "Original signal",
    _TIME_AXIS_KWARGS...,
    yticks = yticks,
    _AXIS_LOCK_KWARGS...
)
    GLMakie.xlims!(ax, _xlims(t))
    GLMakie.ylims!(ax, ylim)
    _style_axis!(ax)
    GLMakie.lines!(ax, t, dc[1, :]; color = :black)

    return fig
end

"""
    plot_env(x, e; <keyword arguments>)

Plot an envelope (e.g. returned by `tenv()`, `henv()`, `penv()`, `senv()` or their `_mean` / `_median` variants), optionally with its 95% confidence interval.

# Arguments

- `x::AbstractVector`: time points (amplitude, Hilbert and spectrogram envelopes) or frequencies (power envelope)
- `e::AbstractVector`: envelope
- `el::Union{Nothing, AbstractVector}=nothing`: lower bound of the 95% CI
- `eu::Union{Nothing, AbstractVector}=nothing`: upper bound of the 95% CI
- `xlabel::String="Time [s]"`: x-axis label
- `ylabel::String="Amplitude"`: y-axis label
- `title::String=""`: plot title

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`henv()`, `tenv()`, `penv()`, `senv()`
"""
function plot_env(
    x::AbstractVector,
    e::AbstractVector;
    el::Union{Nothing, AbstractVector} = nothing,
    eu::Union{Nothing, AbstractVector} = nothing,
    xlabel::String = "Time [s]",
    ylabel::String = "Amplitude",
    title::String = "",
)::GLMakie.Figure
    # validate
    length(x) == length(e) ||
        throw(
            ArgumentError(
                "Lengths of x ($(length(x))) and e ($(length(e))) must be equal.",
            ),
        )
    isnothing(el) == isnothing(eu) ||
        throw(ArgumentError("Both el and eu must be provided."))
    if !isnothing(el)
        length(el) == length(eu) == length(e) ||
            throw(ArgumentError("el and eu must have the same length as e."))
    end

    # prepare plot
    GLMakie.activate!(; title = "plot_env()")
    fig = GLMakie.Figure(; size = (900, 450))
    ax = GLMakie.Axis(
        fig[1, 1];
        xlabel = xlabel,
        ylabel = ylabel,
        title = title,
        _TIME_AXIS_KWARGS...,
        xautolimitmargin = (0, 0),
        yautolimitmargin = (0.05, 0.05),
        _AXIS_LOCK_KWARGS...,
    )
    _style_axis!(ax)

    # 95% CI
    !isnothing(el) &&
        GLMakie.band!(ax, x, el, eu; alpha = 0.25, color = :grey, strokewidth = 0.5)
    GLMakie.lines!(ax, x, e; linewidth = 2, color = :black)

    return fig
end

"""
    plot_eros(obj; <keyword arguments>)

Calculate (`eros()`) and plot Event-Related Oscillations (ERO) spectrograms of a channel of an epoched NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::String`: channel name
- `db::Bool=true`: if `true`, powers in dB
- `frq::Symbol=:lin`: frequency scaling (`:lin` or `:log`)
- `flim::Union{Nothing, Tuple{Real, Real}}=nothing`: frequency limits of the plot (default: all frequencies)
- `tm::Union{Nothing, Int64, Vector{Int64}}=nothing`: time markers (in milliseconds)
- `xlabel::String="default"`, `ylabel::String="default"`, `title::String="default"`: labels and title
- `cb::Bool=true`, `cmap::Symbol=:darktest`, `mono::Bool=false`, `smooth::Bool=false`, `ks::Int64=3`: see `plot_eros(sp, sf, st)`
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used
- `gui::Bool=true`: if `true`, the plot is interactive: frequency, time and power under the mouse cursor
- other keyword arguments (e.g. `method`, `wlen`, `ncyc`) are passed to `eros()`

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`eros()`, `plot_erop()`, `plot_spectrogram()`

# Examples

```julia
erp = average_epochs(epoch(eeg; marker_value = "s70", offset = 0.2, ep_len = 1))
plot_eros(erp; ch = "Cz")
```
"""
function plot_eros(
    obj::NA.NEURO;
    ch::String,
    db::Bool = true,
    frq::Symbol = :lin,
    flim::Union{Nothing, Tuple{Real, Real}} = nothing,
    tm::Union{Nothing, Int64, Vector{Int64}} = nothing,
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    cb::Bool = true,
    cmap::Symbol = :darktest,
    mono::Bool = false,
    smooth::Bool = false,
    ks::Int64 = 3,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    gui::Bool = true,
    kwargs...,
)::GLMakie.Figure
    _, clabel = _plot_obj_ch1(obj, ch; exclude_bad_channels = exclude_bad_channels)
    r = eros(obj; ch = clabel, db = db, exclude_bad_channels = false, kwargs...)
    units = _ch_units(obj, clabel)
    fig = plot_eros(
        r.s, r.f, r.t;
        db = db,
        frq = frq,
        flim = isnothing(flim) ? (r.f[1], r.f[end]) : flim,
        tm = tm,
        xlabel = xlabel,
        ylabel = ylabel,
        title = title,
        cb = cb,
        cmap = cmap,
        mono = mono,
        units = units,
        smooth = smooth,
        ks = ks,
    )

    if gui
        for ax in _axes(fig)
            _hover_readout!(
                ax, nothing, db ? "dB $units^2/Hz" : "$units^2/Hz";
                xunits = "ms", yunits = "Hz",
            )
        end
    end

    return fig
end

"""
    plot_erop(obj; <keyword arguments>)

Calculate (`erop()`) and plot the Event-Related Oscillations (ERO) power spectrum of a channel of an epoched NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::String`: channel name
- `db::Bool=true`: if `true`, powers in dB
- `frq::Symbol=:lin`: frequency scaling (`:lin` or `:log`)
- `flim::Union{Nothing, Tuple{Real, Real}}=nothing`: frequency limits of the plot (default: all frequencies)
- `xlabel::String="default"`, `ylabel::String="default"`, `title::String="default"`: labels and title
- `mono::Bool=false`: if `true`, use a monochrome palette
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used
- `gui::Bool=true`: if `true`, the plot is interactive: frequency and power under the mouse cursor
- other keyword arguments (e.g. `method`, `wlen`, `nt`) are passed to `erop()`

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`erop()`, `plot_eros()`

# Examples

```julia
erp = average_epochs(epoch(eeg; marker_value = "s70", offset = 0.2, ep_len = 1))
plot_erop(erp; ch = "Cz")
```
"""
function plot_erop(
    obj::NA.NEURO;
    ch::String,
    db::Bool = true,
    frq::Symbol = :lin,
    flim::Union{Nothing, Tuple{Real, Real}} = nothing,
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    mono::Bool = false,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    gui::Bool = true,
    kwargs...,
)::GLMakie.Figure
    _, clabel = _plot_obj_ch1(obj, ch; exclude_bad_channels = exclude_bad_channels)
    r = erop(obj; ch = clabel, db = db, exclude_bad_channels = false, kwargs...)
    fig = plot_erop(
        r.p, r.f;
        db = db,
        xlabel = xlabel,
        ylabel = ylabel,
        title = title,
        flim = isnothing(flim) ? (r.f[1], r.f[end]) : flim,
        frq = frq,
        units = _ch_units(obj, clabel),
        mono = mono,
    )

    if gui
        for ax in _axes(fig)
            _hover_readout!(ax, [clabel]; xunits = "Hz")
        end
    end

    return fig
end

"""
    plot_imf(obj; <keyword arguments>)

Calculate (`emd()`) and plot the intrinsic mode functions (IMF) of a channel of a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::String`: channel name
- `ep::Int64=1`: epoch number
- `n::Union{Nothing, Int64}=nothing`: number of IMFs to plot (default: all)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used
- `gui::Bool=true`: if `true`, the plot is interactive: time and amplitude under the mouse cursor
- other keyword arguments (`epsilon`, `max_imf`) are passed to `emd()`

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`emd()`, `plot_dwc()`

# Examples

```julia
plot_imf(epoch(eeg; ep_len = 2); ch = "Fz", ep = 1)
```
"""
function plot_imf(
    obj::NA.NEURO;
    ch::String,
    ep::Int64 = 1,
    n::Union{Nothing, Int64} = nothing,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    gui::Bool = true,
    kwargs...,
)::GLMakie.Figure
    _, clabel = _plot_obj_ch1(obj, ch; exclude_bad_channels = exclude_bad_channels)
    ep = _plot_obj_ep(obj, ep)
    imf = emd(obj; ch = clabel, ep = ep, exclude_bad_channels = false, kwargs...)
    fig = plot_imf(imf; n = isnothing(n) ? size(imf, 1) - 1 : n, t = obj.epoch_time)

    if gui
        for ax in _axes(fig)
            _hover_readout!(ax, [clabel], _ch_units(obj, clabel))
        end
    end

    return fig
end

"""
    plot_fi(obj; <keyword arguments>)

Calculate (`frqinst()`) and plot the instantaneous frequency of a channel of a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::String`: channel name
- `ep::Int64=1`: epoch number
- `xlabel::String="default"`, `ylabel::String="default"`, `title::String="default"`: labels and title
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used
- `gui::Bool=true`: if `true`, the plot is interactive: time and frequency under the mouse cursor

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`frqinst()`
"""
function plot_fi(
    obj::NA.NEURO;
    ch::String,
    ep::Int64 = 1,
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    gui::Bool = true,
)::GLMakie.Figure
    _, clabel = _plot_obj_ch1(obj, ch; exclude_bad_channels = exclude_bad_channels)
    ep = _plot_obj_ep(obj, ep)
    fi = frqinst(obj; ch = clabel, exclude_bad_channels = false)
    fig = plot_fi(
        fi[1, :, ep],
        obj.epoch_time;
        xlabel = xlabel,
        ylabel = ylabel,
        title = title,
    )

    gui && _hover_readout!(fig, [clabel], "Hz"; xunits = "s")

    return fig
end

"""
    plot_dwc(obj; <keyword arguments>)

Calculate (`dwd()`) and plot the discrete wavelet decomposition coefficients of a channel of a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::String`: channel name
- `ep::Int64=1`: epoch number
- `type::Symbol=:sdwt`: transformation type (`:sdwt` or `:acdwt`, see `dwd()`)
- `n::Union{Nothing, Int64}=nothing`: number of decomposition levels to plot (default: all)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used
- `gui::Bool=true`: if `true`, the plot is interactive: time and amplitude under the mouse cursor
- other keyword arguments (`wt`, `l`) are passed to `dwd()`

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`dwd()`, `idwd()`, `plot_imf()`

# Examples

```julia
plot_dwc(epoch(eeg; ep_len = 2); ch = "Fz", ep = 1, l = 3)
```
"""
function plot_dwc(
    obj::NA.NEURO;
    ch::String,
    ep::Int64 = 1,
    type::Symbol = :sdwt,
    n::Union{Nothing, Int64} = nothing,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    gui::Bool = true,
    kwargs...,
)::GLMakie.Figure
    _, clabel = _plot_obj_ch1(obj, ch; exclude_bad_channels = exclude_bad_channels)
    ep = _plot_obj_ep(obj, ep)
    dc = dwd(obj; ch = clabel, type = type, kwargs...)
    fig = plot_dwc(
        dc[1, :, :, ep];
        n = isnothing(n) ? size(dc, 2) - 1 : n,
        t = obj.epoch_time,
    )

    if gui
        for ax in _axes(fig)
            _hover_readout!(ax, [clabel], _ch_units(obj, clabel))
        end
    end

    return fig
end

"""
    plot_env(obj; <keyword arguments>)

Calculate and plot an envelope of a channel of a NEURO object: of one epoch, or the mean over the epochs with its 95% CI.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::String`: channel name
- `type::Symbol=:amp`: envelope:
    - `:amp`: temporal (amplitude) envelope (`tenv()`)
    - `:pow`: power (spectrum) envelope (`penv()`), over frequency
    - `:spec`: spectral envelope (`senv()`)
    - `:hilbert`: Hilbert-transform amplitude envelope (`henv()`)
- `ep::Union{Nothing, Int64}=nothing`: epoch number; `nothing`: the mean over the epochs and its 95% CI (`tenv_mean()`, etc.; continuous object: its single epoch)
- `xlabel::String="default"`, `ylabel::String="default"`, `title::String="default"`: labels and title
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used
- `gui::Bool=true`: if `true`, the plot is interactive: time (or frequency) and value under the mouse cursor
- other keyword arguments (e.g. `d`, `method`) are passed to the envelope function

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`henv()`, `tenv()`, `penv()`, `senv()`

# Examples

```julia
plot_env(epoch(eeg; ep_len = 10); ch = "Fz", type = :amp)
```
"""
function plot_env(
    obj::NA.NEURO;
    ch::String,
    type::Symbol = :amp,
    ep::Union{Nothing, Int64} = nothing,
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    gui::Bool = true,
    kwargs...,
)::GLMakie.Figure
    _check_var(type, [:amp, :pow, :spec, :hilbert], "type")
    _, clabel = _plot_obj_ch1(obj, ch; exclude_bad_channels = exclude_bad_channels)
    nepochs(obj) == 1 && isnothing(ep) && (ep = 1)
    isnothing(ep) || (ep = _plot_obj_ep(obj, ep))

    fun, fun_mean, name = Dict(
        :amp => (tenv, tenv_mean, "Temporal envelope"),
        :pow => (penv, penv_mean, "Power envelope"),
        :spec => (senv, senv_mean, "Spectral envelope"),
        :hilbert => (henv, henv_mean, "Hilbert envelope"),
    )[type]
    units = _ch_units(obj, clabel)
    xl = _plot_obj_dflt(xlabel, type === :pow ? "Frequency [Hz]" : "Time [s]")
    yl = _plot_obj_dflt(
        ylabel,
        type === :pow ? "Power [$units^2/Hz]" :
        type === :spec ? "Frequency [Hz]" : "Amplitude [$units]",
    )

    if isnothing(ep)
        r = fun_mean(obj; ch = clabel, dims = 2, exclude_bad_channels = false, kwargs...)
        x = type === :pow ? r.f : r.t
        fig = plot_env(
            x, r.em[:, 1];
            el = r.el[:, 1],
            eu = r.eu[:, 1],
            xlabel = xl,
            ylabel = yl,
            title = _plot_obj_dflt(
                title,
                "$name, channel $clabel\n[mean ± 95% CI of $(nepochs(obj)) epochs]",
            ),
        )
        gui && _hover_readout!(fig, [clabel])
        return fig
    end
    r = fun(obj; ch = clabel, exclude_bad_channels = false, kwargs...)
    x = type === :pow ? r.f : r.t
    fig = plot_env(
        x, r.e[1, :, ep];
        xlabel = xl,
        ylabel = yl,
        title = _plot_obj_dflt(title, "$name, channel $clabel\n[epoch: $ep]"),
    )

    gui && _hover_readout!(fig, [clabel])

    return fig
end
