export plot
export plot_signal

"""
    plot(obj; <keyword arguments>)

Plot the signal of a NEURO object:

- continuous signal: with `gui = true` and `type = :normal`, a segment selected with two left clicks is marked as bad with `b` (for the channels selected with Ctrl + left click, or for all channels), bad segments overlapping it are unmarked with `u`, and it is deleted with `d`
- epoched signal: with `gui = true`, the epochs selected with a left click are marked as rejected with `b`, unmarked with `u` and deleted with `d`
- averaged signal: Event-Related Potential/Field (ERP/ERF), Motor Evoked Potential (MEP) or averaged NIRS response. With `gui = true`, the name, time and amplitude of the signal under the mouse cursor are shown: of the nearest line, or of the epoch or channel of a stacked plot; with `type = :topo`, a left click on a small plot opens it enlarged. Channels of several types are drawn as an epoched signal

Bad segments (markers of type `"BAD"`) are shaded in red, epochs marked as rejected (`epoch_reject!()`) in gray.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}="all"`: channel name or list of channel names
- `ep::Int64=1`: first epoch to display
- `seg::Tuple{Real, Real}=(0, 10)`: segment (from, to) in seconds to display, default is 10 seconds or less if single epoch is shorter
- `tm::Union{Nothing, Int64, Vector{Int64}}=nothing`: time markers (in milliseconds) for vertical lines (for averaged objects)
- `tm_topo::Bool=false`: if `true`, draw small topographical maps at the time markers `tm` above the plot, with lines pointing to these time points (for averaged objects, `type = :normal` and `type = :gfp`); the maps are evenly spaced, show all channels of the type of the plotted channels that have locations (pairs of planar gradiometers: their root mean square; bad channels are marked; with `exclude_bad_channels` they are not interpolated) and share one symmetric color range (colorbar on the right)
- `rt::Union{Nothing, Real, AbstractVector}=nothing`: response time (in milliseconds; for averaged objects): a single value is drawn as a vertical line (`:normal`, `:gfp`, `:topo`), a vector (one value per epoch) over the stacked epochs (`:stack`); values outside the epoch time range are not plotted
- `sort_epochs::Bool=false`: sort the stacked epochs by `rt` (for averaged objects, `type = :stack`, one channel)
- `xlabel::String="default"`: x-axis label
- `ylabel::String="default"`: y-axis label
- `title::String="default"`: plot title
- `markers::Bool=true`: draw markers if available, with their labels above the plot; markers with a duration are also shaded, over all channels or over the rows of their channels
- `marker_color::Symbol=:value`: colors of the marker lines and segments: `:value` (a color for each marker value; if there are more than 6 values, the less frequent ones are black), `:type` (for each marker type) or `:none` (black)
- `scale::Bool=true`: draw scales
- `time_axis::Symbol=:s`: labels of the time axis: `:s` (seconds from the start of the signal), `:hms` (the same as hh:mm:ss) or `:clock` (time of day, from the start time of the recording, `obj.header.recording[:recording_time]`, and the onsets of the signal and of its epochs, `obj.epochs.onset`; an error if the start time is not known) (continuous and epoched signals, not ERP, ERF and MEP)
- `group_ch::Bool=true`: group channels by type
- `color_ch::Bool=false`: if `true`, color the channel labels by channel type (EEG blue, MEG and gradiometers green, magnetometers violet, EOG brown, ECG orange, EMG purple; HbO red, HbR blue, HbT green; reference, trigger and other channels black); not used with `mono = true` (continuous and epoched signals, not ERP, ERF and MEP)
- `type::Symbol=:normal`: plot type:
    - `:normal`: standard multi-channel plot; for averaged objects: all channels overlaid
    - `:butterfly`: butterfly plot showing all channels overlaid
    - `:gfp`: Global Field Power (for averaged objects)
    - `:stack`: stacked epochs (one channel) or channels (for averaged objects)
    - `:topo`: small plots of the channels at their locations (for averaged objects); with SE or 95% CI: `plot([obj]; type = :topo)`
- `avg::Bool=true`: plot averaged channel in butterfly plot
- `ci95::Bool=false`: plot averaged channels and 95% CI in butterfly plot; for averaged objects: the mean and its 95% CI (over channels or epochs, see `ci_over`)
- `ci_over::Symbol=:channels`: for averaged objects with several channels, the 95% CI is calculated over:
    - `:channels`: the channels of the ERP (epoch 1)
    - `:epochs`: the epochs following the ERP (the single trials of `average_epochs()` or the subjects of `study_avg()`), each the mean of the channels (with `exclude_bad_channels` without the bad channels)

  with one channel, the CI is always calculated over the epochs
- `epochs::Bool=false`: if `true`, draw also the single epochs following the average, in the colors of the legend (for averaged objects, one channel, `type = :normal`)
- `n_channels::Int64=20`: number of visible channels
- `n_epochs::Int64=5`: number of visible epochs
- `ep_labels::Bool=true`: if `true`, draw epoch numbers above the plot (epoched data)
- `cb::Bool=true`: if `true`, show color bar (for averaged objects)
- `cb_title::String="default"`: color bar title (for averaged objects)
- `peaks::Union{Nothing, Bool}=nothing`: if `true`, mark the largest and the smallest value of the average (with several channels: of their mean) in the whole epoch and print their latencies; `nothing`: only for MEP; for the peaks in a time window, see `plot_avg_measures()` (for averaged objects)
- `leg::Bool=true`: if `true`, draw a legend with channel labels (outside the plot, on the right; not drawn if it does not fit: too many channels) (for averaged objects)
- `yrev::Bool=false`: if `true`, reverse the y-axis (for averaged objects)
- `smooth::Bool=false`: if `true`, smooth the image using Gaussian blur (for averaged objects)
- `ks::Int64=3`: kernel size of the Gaussian blur (larger kernel means more smoothing) (for averaged objects)
- `zl::Bool=true`: if `true`, draw a dashed line at t = 0 (for averaged objects)
- `cmap::Union{Nothing, Symbol}=nothing`: color map of the stacked plot (`type = :stack`) and of the topographical maps (`tm_topo = true`) (for averaged objects); `nothing`: `:darktest` and `:bluesreds`
- `mono::Bool=false`: if `true`, use a monochrome palette
- `res::Int64=1`: resampling factor (draw every `res`-nth sample)
- `snap::Bool=true`: snap to grid when placing markers
- `ch_locs::Bool=false`: if `true`, draw a head outline with the locations of the plotted channels in the colors of their traces next to the plot (for averaged objects, `type = :normal`)
- `ch_locs_pos::Symbol=:outside`: position of the inset: `:outside` (to the right of the plot) or `:rt`, `:lt`, `:rb`, `:lb` (inside the plot, in that corner)
- `gui::Bool=true`: if `true`, the plot is interactive
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, bad channels are not used for the averages, the 95% CIs and the GFP; all selected channels are shown (default: the `exclude_bad_channels` preference, see `set_prefs()`)

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true` (the figure is shown in the interactive window), except for averaged objects with `type` other than `:topo`

# See also

`plot(objs)`, `plot(obj1, obj2)`, `plot(obj, :locs)`, `plot(obj, :topo)`, `average_epochs()`, `avg_peaks()`, `plot_avg_measures()`

# Examples

```julia
plot(eeg; ch = "eeg", seg = (0, 20), gui = false)
plot(eeg; ch = "eeg", type = :butterfly, gui = false)
# averaged objects
erp = average_epochs(epoch(eeg; marker_value = "s70", offset = 0.2, ep_len = 1))
plot(erp; ch = "Cz", gui = false)
# all channels, with the maps at the given times (ms)
plot(erp; ch = "eeg", tm = [100, 200], tm_topo = true, gui = false)
# motor evoked potentials: all pulses and their average
mep = average_epochs(import_duomag("mep.ascii"))
plot(mep; ch = "MEP", epochs = true)
```
"""
function plot(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex} = "all",
    ep::Int64 = 1,
    seg::Tuple{Real, Real} = (0, 10),
    tm::Union{Nothing, Int64, Vector{Int64}} = nothing,
    tm_topo::Bool = false,
    rt::Union{Nothing, Real, AbstractVector} = nothing,
    sort_epochs::Bool = false,
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    markers::Bool = true,
    marker_color::Symbol = :value,
    scale::Bool = true,
    time_axis::Symbol = :s,
    group_ch::Bool = true,
    color_ch::Bool = false,
    type::Symbol = :normal,
    avg::Bool = true,
    ci95::Bool = false,
    ci_over::Symbol = :channels,
    epochs::Bool = false,
    n_channels::Int64 = 20,
    n_epochs::Int64 = 5,
    ep_labels::Bool = true,
    cb::Bool = true,
    cb_title::String = "default",
    peaks::Union{Nothing, Bool} = nothing,
    leg::Bool = true,
    yrev::Bool = false,
    smooth::Bool = false,
    ks::Int64 = 3,
    zl::Bool = true,
    cmap::Union{Nothing, Symbol} = nothing,
    mono::Bool = false,
    res::Int64 = 1,
    snap::Bool = true,
    ch_locs::Bool = false,
    ch_locs_pos::Symbol = :outside,
    gui::Bool = true,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::Union{Nothing, GLMakie.Figure}
    # validate and clamp n_channels/n_epochs to object dimensions
    n_channels > nchannels(obj) && (n_channels = nchannels(obj))
    n_epochs > nepochs(obj) && (n_epochs = nepochs(obj))

    # averages: the :normal multi-channel plot is the butterfly plot
    type_em = type === :butterfly ? :normal : type

    # dispatch to specialized plot functions based on datatype
    # (averages with channels of several types: all epochs, as other signals)
    ch_types = obj.header.recording[:channel_type][get_channel(obj; ch = ch)]
    if _is_avg(obj) && length(unique(ch_types)) == 1
        fig = _plot_avg(
            obj;
            ch = ch,
            tm = tm,
            tm_topo = tm_topo,
            rt = rt,
            sort_epochs = sort_epochs,
            xlabel = xlabel,
            ylabel = ylabel,
            title = title,
            type = type_em,
            avg = avg,
            ci95 = ci95,
            ci_over = ci_over,
            epochs = epochs,
            cb = cb,
            cb_title = cb_title,
            peaks = peaks,
            leg = leg,
            yrev = yrev,
            smooth = smooth,
            ks = ks,
            zl = zl,
            cmap = cmap,
            mono = mono,
            ch_locs = ch_locs,
            ch_locs_pos = ch_locs_pos,
            gui = gui,
            exclude_bad_channels = exclude_bad_channels,
        )
    else
        if nepochs(obj) == 1
            fig = _plot_cont(
                obj;
                ch = ch,
                seg = seg,
                xlabel = xlabel,
                ylabel = ylabel,
                title = title,
                markers = markers,
                marker_color = marker_color,
                scale = scale,
                time_axis = time_axis,
                group_ch = group_ch,
                color_ch = color_ch,
                type = type,
                avg = avg,
                ci95 = ci95,
                n_channels = n_channels,
                mono = mono,
                res = res,
                snap = snap,
                gui = gui,
                exclude_bad_channels = exclude_bad_channels,
            )
        else
            fig = _plot_ep(
                obj;
                ch = ch,
                ep = ep,
                xlabel = xlabel,
                ylabel = ylabel,
                title = title,
                markers = markers,
                marker_color = marker_color,
                scale = scale,
                time_axis = time_axis,
                group_ch = group_ch,
                color_ch = color_ch,
                type = type,
                avg = avg,
                ci95 = ci95,
                n_channels = n_channels,
                n_epochs = n_epochs,
                ep_labels = ep_labels,
                mono = mono,
                res = res,
                gui = gui,
                exclude_bad_channels = exclude_bad_channels,
            )
        end
    end

    return fig
end

"""
    plot(obj1, obj2; <keyword arguments>)

Plot two signals from NEURO objects for comparison (e.g. before and after processing), continuous or epoched, with any channel types. Both objects must have the same channels, units, sampling rate, number of epochs and epoch time; both signals of a channel are drawn with the same amplitude scale, computed from the first signal. Averaged objects and MEP are drawn as other signals: channels in rows, all epochs one after another.

# Arguments

- `obj1::NeuroAnalyzer.NEURO`: first NEURO object (drawn in blue)
- `obj2::NeuroAnalyzer.NEURO`: second NEURO object (drawn in black)
- `ch::Union{String, Vector{String}, Regex}="all"`: channel name or list of channel names
- `ep::Int64=1`: first epoch to display (epoched objects)
- `seg::Tuple{Real, Real}=(0, 10)`: segment (from, to) in seconds to display, default is 10 seconds or less if the signal is shorter (continuous objects)
- `xlabel::String="default"`: x-axis label
- `ylabel::String="default"`: y-axis label
- `title::String="default"`: plot title
- `scale::Bool=true`: draw scales
- `time_axis::Symbol=:s`: labels of the time axis: `:s` (seconds from the start of the signal), `:hms` (the same as hh:mm:ss) or `:clock` (time of day, from the start time of the recording, `obj.header.recording[:recording_time]`, and the onsets of the signal and of its epochs, `obj.epochs.onset`; an error if the start time is not known); the times of `obj1` are used
- `group_ch::Bool=true`: group channels by type
- `color_ch::Bool=false`: if `true`, color the channel labels by channel type (EEG blue, MEG and gradiometers green, magnetometers violet, EOG brown, ECG orange, EMG purple; HbO red, HbR blue, HbT green; reference, trigger and other channels black)
- `n_channels::Int64=20`: number of visible channels (at most the number of channels)
- `n_epochs::Int64=5`: number of visible epochs (epoched objects)
- `ep_labels::Bool=true`: if `true`, draw epoch numbers above the plot (epoched objects)
- `res::Int64=1`: resampling factor (draw every `res`-nth sample)
- `gui::Bool=true`: if `true`, keep window open and interactive

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true` (the figure is shown in the interactive window)

# See also

`plot(obj)`, `plot(objs)`

# Examples

```julia
# the signal before (black) and after (blue) filtering
flt = NeuroAnalyzer.filter(eeg; ch = "eeg", fprototype = :fir, ftype = :lp, cutoff = 20,
    bw = 5)
plot(flt, eeg; ch = "eeg", gui = false)
# epoched signals, epochs 3 and 4
plot(epoch(flt; ep_len = 2), epoch(eeg; ep_len = 2); ch = "eeg", ep = 3, n_epochs = 2,
    gui = false)
```
"""
function plot(
    obj1::NA.NEURO,
    obj2::NA.NEURO;
    ch::Union{String, Vector{String}, Regex} = "all",
    ep::Int64 = 1,
    seg::Tuple{Real, Real} = (0, 10),
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    scale::Bool = true,
    time_axis::Symbol = :s,
    group_ch::Bool = true,
    color_ch::Bool = false,
    n_channels::Int64 = 20,
    n_epochs::Int64 = 5,
    ep_labels::Bool = true,
    res::Int64 = 1,
    gui::Bool = true,
)::Union{Nothing, GLMakie.Figure}
    _check_plot_pair(obj1, obj2)

    if nepochs(obj1) == 1
        fig = _plot_cont(
            obj1,
            obj2;
            ch = ch,
            seg = seg,
            xlabel = xlabel,
            ylabel = ylabel,
            title = title,
            scale = scale,
            time_axis = time_axis,
            group_ch = group_ch,
            color_ch = color_ch,
            n_channels = n_channels,
            res = res,
            gui = gui,
        )
    else
        fig = _plot_ep(
            obj1,
            obj2;
            ch = ch,
            ep = ep,
            xlabel = xlabel,
            ylabel = ylabel,
            title = title,
            scale = scale,
            time_axis = time_axis,
            group_ch = group_ch,
            color_ch = color_ch,
            n_channels = n_channels,
            n_epochs = n_epochs,
            ep_labels = ep_labels,
            res = res,
            gui = gui,
        )
    end

    return fig
end

export plot

"""
    plot_signal(t, s; <keyword arguments>)

Plot a continuous signal with time and amplitude axes.

# Arguments

- `t::AbstractVector`: time points (must match length of `s`)
- `s::AbstractVector`: signal data
- `xlabel::String="Time [s]"`: x-axis label
- `ylabel::String="Amplitude"`: y-axis label
- `title::String=""`: plot title

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`plot()`
"""
function plot_signal(
    t::AbstractVector,
    s::AbstractVector;
    xlabel::String = "Time [s]",
    ylabel::String = "Amplitude",
    title::String = "",
)::GLMakie.Figure
    # validate
    length(t) == length(s) || throw(ArgumentError("Length of s must equal length of t."))

    # prepare plot
    GLMakie.activate!(; title = "plot()")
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
    _style_axis!(ax)

    # set axis limits
    if minimum(s) == 0
        GLMakie.ylims!(ax, 0, extrema(s)[2] * 1.1)
    else
        GLMakie.ylims!(ax, extrema(s) .* 1.1)
    end

    # plot the signal
    GLMakie.lines!(
        ax,
        t,
        s;
        color = :black,
    )

    return fig
end

# plots of the elements of a NEURO object: one documented method of plot() for each of them
const _OBJ_PLOTS = [:locs, :locs3d, :topo, :topo3d, :markers]

"""
    plot(obj, element; <keyword arguments>)

Plot an element of a NEURO object: channel locations, topographical maps or markers.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `element::Symbol`: plotted element; its keyword arguments are described in its own docstring:
    - `:locs`: channel locations on the head (also with connections or weights)
    - `:locs3d`: channel locations in 3D, also on a head or brain surface
    - `:topo`: topographical map of the signal at time point(s) or of given values
    - `:topo3d`: topographical map on a 3D head
    - `:markers`: markers (events) over time

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true` (the figure is shown in the interactive window), except for `:markers`

# See also

`plot(obj)`, `plot_locs()`, `plot_topo()`, `plot_topo_grid()`, `info()`, `edit()`

# Examples

```julia
plot(eeg, :locs; ch = "eeg", gui = false)
plot(eeg, :locs3d; ch = "eeg", mesh_type = :head)
plot(eeg, :topo; ch = "eeg", tpos = 1.5)
plot(eeg, :markers)
```
"""
function plot(
    obj::NA.NEURO, element::Symbol; kwargs...,
)::Union{Nothing, GLMakie.Figure}
    _check_var(element, _OBJ_PLOTS, "element")
    return plot(obj, Val(element); kwargs...)
end
