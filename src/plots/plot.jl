export plot
export plot_signal

"""
    plot(obj; <keyword arguments>)

Plot signal from a NEURO object.

Bad segments (markers of type `"BAD"`) are shaded in red, epochs marked as rejected in gray; both can be marked and unmarked in the interactive mode (keys `b` and `u`), see `plot_cont()` and `plot_ep()`.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}="all"`: channel name or list of channel names
- `ep::Int64=1`: first epoch to display
- `seg::Tuple{Real, Real}=(0, 10)`: segment (from, to) in seconds to display, default is 10 seconds or less if single epoch is shorter
- `tm::Union{Nothing, Int64, Vector{Int64}}=nothing`: time markers (in milliseconds) for vertical lines, useful for adding topoplots at these time points (for averaged objects)
- `rt::Union{Nothing, Real, AbstractVector}=nothing`: response time (in milliseconds; for averaged objects, see `plot_avg()`): a single value is drawn as a vertical line, a vector (one value per epoch) over the stacked epochs (`:stack`); values outside the epoch time range are not plotted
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
    - `:normal`: standard multi-channel plot
    - `:butterfly`: butterfly plot showing all channels overlaid
    - `:stack`: for averaged objects and MEP
    - `:topo`: for averaged objects
- `avg::Bool=true`: plot averaged channel in butterfly plot
- `ci95::Bool=false`: plot averaged channels and 95% CI in butterfly plot
- `n_channels::Int64=20`: number of visible channels
- `n_epochs::Int64=5`: number of visible epochs
- `ep_labels::Bool=true`: if `true`, draw epoch numbers above the plot (epoched data)
- `cb::Bool=true`: if `true`, show color bar (for averaged objects and MEP)
- `cb_title::String="default"`: color bar title (for averaged objects and MEP)
- `peaks::Bool=true`: if `true`, draw peak markers (for averaged objects and MEP)
- `leg::Bool=true`: if `true`, draw a legend with channel labels (outside the plot, on the right; not drawn if it does not fit: too many channels) (for averaged objects and MEP)
- `yrev::Bool=false`: if `true`, reverse the y-axis (for averaged objects and MEP)
- `smooth::Bool=false`: if `true`, smooth the image using Gaussian blur (for averaged objects and MEP)
- `ks::Int64=3`: kernel size of the Gaussian blur (larger kernel means more smoothing) (for averaged objects and MEP)
- `zl::Bool=true`: if `true`, draw a dashed line at t = 0 (for averaged objects and MEP)
- `mono::Bool=false`: if `true`, use a monochrome palette
- `res::Int64=1`: resampling factor (draw every `res`-nth sample)
- `snap::Bool=true`: snap to grid when placing markers
- `ch_locs::Bool=false`: if `true`, draw a head outline with the locations of the plotted channels in the colors of their traces next to the plot (for averaged objects, `type = :normal`)
- `ch_locs_pos::Symbol=:outside`: position of the inset: `:outside` (to the right of the plot) or `:rt`, `:lt`, `:rb`, `:lb` (inside the plot, in that corner)
- `gui::Bool=true`: if `true`, keep window open and interactive
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, bad channels are not used for the averages and 95% CIs of butterfly plots; all selected channels are shown (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true` (the figure is shown in the interactive window)

# See also

`plot_cont()`, `plot_ep()`

# Examples

```julia
plot(eeg; ch = "eeg", seg = (0, 20), gui = false)
plot(eeg; ch = "eeg", type = :butterfly, gui = false)
```
"""
function plot(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex} = "all",
    ep::Int64 = 1,
    seg::Tuple{Real, Real} = (0, 10),
    tm::Union{Nothing, Int64, Vector{Int64}} = nothing,
    rt::Union{Nothing, Real, AbstractVector} = nothing,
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
    n_channels::Int64 = 20,
    n_epochs::Int64 = 5,
    ep_labels::Bool = true,
    cb::Bool = true,
    cb_title::String = "default",
    peaks::Bool = true,
    leg::Bool = true,
    yrev::Bool = false,
    smooth::Bool = false,
    ks::Int64 = 3,
    zl::Bool = true,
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

    # averages and MEP: the :normal multi-channel plot is the butterfly plot
    type_em = type === :butterfly ? :normal : type

    # dispatch to specialized plot functions based on datatype
    # (averages with channels of several types: all epochs, as other signals)
    ch_types = obj.header.recording[:channel_type][get_channel(obj; ch = ch)]
    if _is_avg(obj) && length(unique(ch_types)) == 1
        fig = plot_avg(
            obj;
            ch = ch,
            tm = tm,
            rt = rt,
            xlabel = xlabel,
            ylabel = ylabel,
            title = title,
            type = type_em,
            avg = avg,
            ci95 = ci95,
            cb = cb,
            cb_title = cb_title,
            peaks = peaks,
            leg = leg,
            yrev = yrev,
            smooth = smooth,
            ks = ks,
            zl = zl,
            mono = mono,
            ch_locs = ch_locs,
            ch_locs_pos = ch_locs_pos,
            gui = gui,
        )
    elseif datatype(obj) == "mep"
        fig = plot_mep(
            obj;
            ch = ch,
            xlabel = xlabel,
            ylabel = ylabel,
            title = title,
            type = type_em,
            avg = avg,
            ci95 = ci95,
            cb = cb,
            cb_title = cb_title,
            peaks = :embed,
            leg = leg,
            yrev = yrev,
            smooth = smooth,
            ks = ks,
            zl = zl,
            mono = mono,
            gui = gui,
        )
    else
        if nepochs(obj) == 1
            fig = plot_cont(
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
            fig = plot_ep(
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

`plot_cont()`, `plot_ep()`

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
        fig = plot_cont(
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
        fig = plot_ep(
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

`plot()`, `plot_cont()`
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
