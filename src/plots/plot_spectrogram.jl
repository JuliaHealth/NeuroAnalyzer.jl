export plot_spectrogram
export plot_spectrogram_topo

"""
    plot_spectrogram(st, sf, sp; <keyword arguments>)

Plot a single-channel spectrogram (time vs. frequency).

# Arguments

- `st::Vector{Float64}`: vector of time values in seconds
- `sf::Vector{Float64}`: vector of frequency values in Hz
- `sp::Matrix{Float64}`: spectrogram power values
- `db::Bool=true`: whether to display power values in decibels
- `frq::Symbol=:lin`: frequency scaling (`:lin` for linear, `:log` for logarithmic)
- `flim::Tuple{Real, Real}=(sf[1], sf[end])`: frequency limits for the plot
- `xlabel::String=""`: x-axis label
- `ylabel::String=""`: y-axis label
- `title::String=""`: plot title
- `cmap::Symbol=:darktest`: color map
- `mono::Bool=false`: if `true`, use a monochrome palette
- `units::String=""`: power units
- `smooth::Bool=false`: if `true`, apply Gaussian blur smoothing
- `ks::Int64=3`: smoothing kernel size; larger kernel means more smoothing
- `cb::Bool=true`: if `true`, show color bar
- `cb_title::String=""`: colorbar title
- `threshold::Union{Nothing, Real, Tuple{Real, Real}}=nothing`: threshold for marking regions
    - if `Real`, use a single threshold value
    - if `Tuple{Real, Real}`, use a range for `:in` or `:bin` thresholding
- `threshold_type::Symbol=:neq`: rule for thresholding:
    - `:eq`: values equal to threshold
    - `:neq`: values not equal to threshold
    - `:geq`: values ≥ threshold
    - `:leq`: values ≤ threshold
    - `:g`: values > threshold
    - `:l`: values < threshold
    - `:in`: values in the threshold range (inclusive)
    - `:bin`: values in the threshold range (exclusive)
- `coi::Union{Nothing, Vector{Float64}}=nothing`: cone of influence in seconds for each frequency (e.g. `coi` returned by `cwtspectrogram()` or `wcoherence()`); if given, the values affected by edge effects are shaded

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`plot_spectrogram_topo()`, `spectrogram()`
"""
function plot_spectrogram(
    st::Vector{Float64},
    sf::Vector{Float64},
    sp::Matrix{Float64};
    db::Bool = true,
    frq::Symbol = :lin,
    flim::Tuple{Real, Real} = (sf[1], sf[end]),
    xlabel::String = "",
    ylabel::String = "",
    title::String = "",
    cmap::Symbol = :darktest,
    mono::Bool = false,
    units::String = "",
    smooth::Bool = false,
    ks::Int64 = 3,
    cb::Bool = true,
    cb_title::String = "",
    threshold::Union{Nothing, Real, Tuple{Real, Real}} = nothing,
    threshold_type::Symbol = :neq,
    coi::Union{Nothing, Vector{Float64}} = nothing,
)::GLMakie.Figure
    # validate
    size(sp, 2) == length(st) || throw(
        ArgumentError(
            "Size of powers ($(size(sp, 2))) and time vector ($(length(st))) do not match.",
        ),
    )
    size(sp, 1) == length(sf) || throw(
        ArgumentError(
            "Size of powers ($(size(sp, 1))) and frequencies vector ($(length(sf))) do not match.",
        ),
    )
    ks > 0 || throw(ArgumentError("ks must be ≥ 1."))
    _check_var(frq, [:lin, :log], "frq")
    _check_tuple(flim, extrema(sf), "flim")

    return _plot_tfmap(
        st, sf, sp;
        ylim = flim,
        yscale = frq,
        xlabel = xlabel,
        ylabel = ylabel,
        title = title,
        cmap = cmap,
        mono = mono,
        smooth = smooth,
        ks = ks,
        cb = cb,
        cb_title = cb_title,
        threshold = threshold,
        threshold_type = threshold_type,
        coi = coi,
        wtitle = "plot_spectrogram()",
    )
end

"""
    plot_spectrogram(sf, sp; <keyword arguments>)

Plot multiple-channel spectrogram.

# Arguments

- `sf::Vector{Float64}`: vector of frequency values in Hz
- `sp::Matrix{Float64}`: spectrogram power values
- `clabels::Vector{String}=string.(1:size(sp, 1))`: channel labels
- `db::Bool=true`: whether powers are normalized to dB
- `frq::Symbol=:lin`: frequency scaling (`:lin` for linear, `:log` for logarithmic)
- `flim::Tuple{Real, Real}=(sf[1], sf[end])`: frequency limits for the plot
- `xlabel::String=""`: x-axis label
- `ylabel::String=""`: y-axis label
- `title::String=""`: plot title
- `cmap::Symbol=:darktest`: color map
- `mono::Bool=false`: if `true`, use a monochrome palette
- `units::String=""`: power units
- `smooth::Bool=false`: if `true`, apply Gaussian blur smoothing
- `ks::Int64=3`: smoothing kernel size; larger kernel means more smoothing
- `cb::Bool=true`: if `true`, show color bar
- `cb_title::String=""`: colorbar title
- `threshold::Union{Nothing, Real, Tuple{Real, Real}}=nothing`: threshold for marking regions
    - if `Real`, use a single threshold value
    - if `Tuple{Real, Real}`, use a range for `:in` or `:bin` thresholding
- `threshold_type::Symbol=:neq`: rule for thresholding:
    - `:eq`: values equal to threshold
    - `:neq`: values not equal to threshold
    - `:geq`: values ≥ threshold
    - `:leq`: values ≤ threshold
    - `:g`: values > threshold
    - `:l`: values < threshold
    - `:in`: values in the threshold range (inclusive)
    - `:bin`: values in the threshold range (exclusive)

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`plot_spectrogram_topo()`, `spectrogram()`
"""
function plot_spectrogram(
    sf::Vector{Float64},
    sp::Matrix{Float64};
    clabels::Vector{String} = string.(1:size(sp, 1)),
    db::Bool = true,
    frq::Symbol = :lin,
    flim::Tuple{Real, Real} = (sf[1], sf[end]),
    xlabel::String = "",
    ylabel::String = "",
    title::String = "",
    cmap::Symbol = :darktest,
    mono::Bool = false,
    units::String = "",
    smooth::Bool = false,
    ks::Int64 = 3,
    cb::Bool = true,
    cb_title::String = "",
    threshold::Union{Nothing, Real, Tuple{Real, Real}} = nothing,
    threshold_type::Symbol = :neq,
)::GLMakie.Figure
    # validate
    size(sp, 1) == length(clabels) || throw(
        ArgumentError(
            "Size of powers ($(size(sp, 1))) and channels vector ($(length(clabels))) do not match.",
        ),
    )
    size(sp, 2) == length(sf) || throw(
        ArgumentError(
            "Size of powers ($(size(sp, 2))) and frequencies vector ($(length(sf))) do not match.",
        ),
    )
    ks > 0 || throw(ArgumentError("ks must be ≥ 1."))
    _check_var(frq, [:lin, :log], "frq")
    _check_tuple(flim, extrema(sf), "flim")

    # set color palette
    pal = _palette(cmap; mono = mono)

    # apply Gaussian filter if requested
    smooth && (sp = imfilter(sp, Kernel.gaussian(ks)))

    # prepare log-scaled frequencies axis
    flim = _log_flim(sf, flim, frq)
    # frequencies within the limits (0 Hz cannot be drawn on a log axis)
    fi = findall(x -> flim[1] <= x <= flim[2], sf)

    # channel labels
    ch = collect(eachindex(clabels)) .- 0.5
    ch_n = length(ch)
    sp = reverse(sp; dims = 1)

    # prepare plot
    GLMakie.activate!(; title = "plot_spectrogram()")
    plot_size = (1200, 800)
    fig = GLMakie.Figure(; size = plot_size)

    # create axis with customizable properties
    ax = GLMakie.Axis(
        fig[1, 1];
        xlabel = xlabel,
        ylabel = ylabel,
        title = title,
        _frq_axis_kwargs(frq)...,
        yticks = (0.5:1:ch_n, reverse(clabels)),
        yticksvisible = false,
        xautolimitmargin = (0, 0),
        yautolimitmargin = (0, 0),
        _AXIS_LOCK_KWARGS...,
    )
    GLMakie.xlims!(ax, flim)
    _style_axis!(ax)

    hm = GLMakie.heatmap!(ax, sf[fi], ch, sp[:, fi]'; colormap = pal)

    # draw thresholded region
    if !isnothing(threshold)
        _, bm = seg_extract(sp; threshold = threshold, threshold_type = threshold_type)
        reg = ones(size(sp)) .* minimum(sp)
        reg[bm] .= maximum(sp)
        GLMakie.contour!(
            ax,
            sf[fi],
            ch,
            reg[:, fi]';
            levels = 1,
            color = :black,
            linewidth = 2,
        )
    end

    # draw colorbar
    cb && _colorbar!(
        fig[1, 2],
        hm;
        ax = ax,
        label = cb_title,
        labelsize = 16,
    )

    return fig
end

"""
    plot_spectrogram_topo(locs, st, sf, sp; <keyword arguments>)

Plot a topographical map of spectrogram data across channel locations with customizable visualization.

With `gui = true`, left-clicking a spectrogram opens a full plot of that channel in a new window, with the frequency, time and power under the mouse cursor shown.

# Arguments

- `locs::DataFrame`: channel location data
- `st::Vector{Float64}`: time points in seconds corresponding to spectrogram columns
- `sf::Vector{Float64}`: frequency values in Hz corresponding to spectrogram rows
- `sp::Array{Float64, 3}`: spectrogram power values
- `db::Bool=true`: whether powers are normalized to dB
- `flim::Tuple{Real, Real}=(sf[1], sf[end])`: frequency limits for the plot
- `xlabel::String=""`: x-axis label
- `ylabel::String=""`: y-axis label
- `title::String=""`: plot title
- `units::String=""`: power units
- `cb::Bool=true`: if `true`, show color bar
- `cb_title::String=""`: colorbar title
- `smooth::Bool=false`: if `true`, apply Gaussian blur smoothing
- `ks::Int64=3`: smoothing kernel size; larger kernel means more smoothing
- `cmap::Symbol=:darktest`: color map
- `mono::Bool=false`: if `true`, use a monochrome palette
- `frq::Symbol=:lin`: frequency scaling (`:lin` for linear, `:log` for logarithmic)
- `cart::Bool=false`: if `true`, use Cartesian coordinates, otherwise use polar coordinates
- `head::Bool=true`: if `true`, draw head outline
- `gui::Bool=true`: if `true`, keep window open and interactive

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true` (the figure is shown in the interactive window)

# See also

`plot_spectrogram()`, `spectrogram()`
"""
function plot_spectrogram_topo(
    locs::DataFrame,
    st::Vector{Float64},
    sf::Vector{Float64},
    sp::Array{Float64, 3};
    db::Bool = true,
    flim::Tuple{Real, Real} = (sf[1], sf[end]),
    xlabel::String = "",
    ylabel::String = "",
    title::String = "",
    units::String = "",
    cb::Bool = true,
    cb_title::String = "",
    smooth::Bool = false,
    ks::Int64 = 3,
    cmap::Symbol = :darktest,
    mono::Bool = false,
    frq::Symbol = :lin,
    cart::Bool = false,
    head::Bool = true,
    gui::Bool = true,
)::Union{Nothing, GLMakie.Figure}
    # validate
    size(sp, 2) == length(st) || throw(
        ArgumentError(
            "Size of powers ($(size(sp, 2))) and time vector ($(length(st))) do not match.",
        ),
    )
    size(sp, 1) == length(sf) || throw(
        ArgumentError(
            "Size of powers ($(size(sp, 1))) and frequencies vector ($(length(sf))) do not match.",
        ),
    )
    ks > 0 || throw(ArgumentError("ks must be ≥ 1."))
    _check_var(frq, [:lin, :log], "frq")
    _check_tuple(flim, extrema(sf), "flim")
    locs = _topo_grid_locs(locs, size(sp, 3))

    # set color palette
    pal = _palette(cmap; mono = mono)

    # log-scaled frequency axis: 0 Hz cannot be shown
    flim = _log_flim(sf, flim, frq)
    f1 = vsearch(flim[1], sf)
    f2 = vsearch(flim[2], sf)

    # apply Gaussian filter if requested (once: the full plots get the smoothed maps)
    smooth && (sp = imfilter(sp, Kernel.gaussian(ks)))

    # common color range of all channels
    cr = _topo_grid_range(@view(sp[f1:f2, :, :]), :common)

    return _topo_grid(
        locs,
        (ax, idx) -> _topo_grid_map!(
            ax, st, sf[f1:f2], sp[f1:f2, :, idx];
            crange = cr,
            colormap = pal,
        );
        full = idx -> begin
            fig = plot_spectrogram(
                st, sf, sp[:, :, idx];
                db = db,
                frq = frq,
                flim = flim,
                xlabel = xlabel,
                ylabel = ylabel,
                title = _topo_grid_title(locs[idx, :label], title),
                cmap = cmap,
                mono = mono,
                units = units,
                cb = cb,
                cb_title = cb_title,
            )
            _hover_readout!(
                fig, nothing, _label_units(cb_title); xunits = "s", yunits = "Hz",
            )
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
        wtitle = "plot_spectrogram_topo()",
    )
end
