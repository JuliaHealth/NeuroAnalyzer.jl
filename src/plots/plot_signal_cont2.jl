export plot_cont

"""
    plot_cont(obj1, obj2; <keyword arguments>)

Plot two continuous signals overlaid for comparison (any channel types). Both objects must have the same channels, units, sampling rate and length; both signals of a channel are drawn with the same amplitude scale, computed from the first signal.

# Arguments

- `obj1::NeuroAnalyzer.NEURO`: input NEURO object, will be drawn in blue
- `obj2::NeuroAnalyzer.NEURO`: input NEURO object, will be drawn in black
- `ch::Union{String, Vector{String}, Regex}="all"`: channel name(s)
- `seg::Tuple{Real, Real}=(0, 10)`: time segment to display in seconds (from, to), default is 10 seconds or less if single epoch is shorter
- `xlabel::String="default"`: x-axis label
- `ylabel::String="default"`: y-axis label
- `title::String="default"`: plot title
- `scale::Bool=true`: if `true`, draw scale reference
- `time_axis::Symbol=:s`: labels of the time axis: `:s` (seconds from the start of the signal), `:hms` (the same as hh:mm:ss) or `:clock` (time of day, from the start time of the recording, `obj.header.recording[:recording_time]`, and the onsets of the signal and of its epochs, `obj.epochs.onset`; an error if the start time is not known); the times of `obj1` are used
- `group_ch::Bool=true`: if `true`, group channels by type (e.g. EEG, EOG, ECG)
- `color_ch::Bool=false`: if `true`, color the channel labels by channel type (EEG blue, MEG and gradiometers green, magnetometers violet, EOG brown, ECG orange, EMG purple; HbO red, HbR blue, HbT green; reference, trigger and other channels black)
- `n_channels::Int64=20`: maximum number of visible channels
- `res::Int64=1`: resampling factor (draw every `res`-nth sample)
- `gui::Bool=true`: if `true`, keep window open and interactive

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true` (the figure is shown in the interactive window)

# See also

`plot_ep()`, `plot()`
"""
function plot_cont(
    obj1::NA.NEURO,
    obj2::NA.NEURO;
    ch::Union{String, Vector{String}, Regex} = "all",
    seg::Tuple{Real, Real} = (0, 10),
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    scale::Bool = true,
    time_axis::Symbol = :s,
    group_ch::Bool = true,
    color_ch::Bool = false,
    n_channels::Int64 = 20,
    res::Int64 = 1,
    gui::Bool = true,
)::Union{Nothing, GLMakie.Figure}
    # validate
    res >= 1 || throw(ArgumentError("res must be ≥ 1."))
    res > 10 && _warn("At res > 10 plot will be inaccurate.")
    n_channels >= 1 || throw(ArgumentError("n_channels must be ≥ 1."))
    # at most all channels are shown at once
    n_channels = min(n_channels, nchannels(obj1))
    _check_plot_pair(obj1, obj2)
    nepochs(obj1) == 1 || throw(ArgumentError("Use plot_ep() for epoched objects."))

    # set maximum length to display
    if signal_len(obj1) <= seg[2] * sr(obj1)
        seg = (obj1.time_pts[1], obj1.time_pts[end])
    else
        _check_segment(obj1, seg)
    end

    # check channels and meta data
    ch = get_channel(obj1; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))
    ch_n = length(ch)
    if group_ch
        ch_order = _sort_channels(obj1.header.recording[:channel_type][ch])
    else
        ch_order = collect(1:ch_n)
    end
    clabels = labels(obj1)[ch][ch_order]
    ctypes  = obj1.header.recording[:channel_type][ch][ch_order]
    cunits  = obj1.header.recording[:unit][ch][ch_order]

    # order by ctypes
    # and markers for ax3
    ctypes_uni = unique(ctypes)
    ctypes_pos = zeros(Int64, length(ctypes_uni))
    for idx in eachindex(ctypes_uni)
        ctypes_pos[idx] = findfirst(isequal(ctypes_uni[idx]), ctypes)
    end
    ctypes_uni_pos = zeros(Int64, ch_n)
    ctypes_uni_pos[ctypes_pos] .= 1

    # get time points vector
    t = obj1.time_pts
    # get signal matrices
    s1 = obj1.data[ch, :, 1][ch_order, 1:res:end]
    s2 = obj2.data[ch, :, 1][ch_order, 1:res:end]

    # set defaults
    # labels of the time axis
    time_parts = _time_parts(obj1, time_axis)
    xl, yl, tt =
        _set_defaults(xlabel, ylabel, title, _time_axis_label(time_axis), "", "")

    # displayed segment
    seg_pos = Observable(Float64(seg[1]))
    seg_len = Float64(seg[2]) - Float64(seg[1])
    # start of the displayed segment, limited to the signal
    seg_clamp(x) = clamp(Float64(x), t[1], max(t[1], t[end] - seg_len))

    nch      = Observable(n_channels)
    ch1      = Observable(1)
    ch2_init = ch_n > nch[] ? ch1[] + nch[] - 1 : ch_n

    # common amplitude scale of each channel type (one row = r signal units), computed from the
    # first signal and the same for both signals, so that their amplitudes can be compared;
    # auxiliary channels are scaled separately (NaN: no scale bar)
    r = Observable(Float64[])
    for idx in eachindex(ctypes_uni)
        g_idx = ctypes .== ctypes_uni[idx]
        sc = _plot_scale_group!(s1, g_idx, ctypes_uni[idx], 1; s2 = s2)
        push!(r[], isnan(sc) ? NaN : round(sc; sigdigits = 3))
    end
    # vertical scaling of the traces (Alt + ↑ / ↓ in the GUI)
    gain = Observable(1.0)

    # prepare plot
    if gui
        plot_size = (1250, 700)
    else
        plot_size = (1200, 650)
    end
    GLMakie.activate!(; title = "plot()")

    # create axis with customizable properties
    fig = GLMakie.Figure(;
        size = plot_size,
        figure_padding = _signal_padding(time_axis), # L R B T
    )
    ax1 = GLMakie.Axis(
        fig[1, 1];
        # the time bar below (GUI) shows the x-axis label
        xlabel = gui ? "" : xl,
        ylabel = yl,
        title = tt,
        _time_axis_kwargs(time_parts, time_axis)...,
        yticks = (1:ch_n, _channel_labels(clabels, ctypes; color = color_ch)),
        xautolimitmargin = (0, 0),
        yautolimitmargin = (0, 0),
        _AXIS_LOCK_KWARGS...,
        yticklabelspace = let ml = max(maximum(length, clabels), scale ? 8 : 0)
            ml <= 5 ? 60.0 : ml >= 10 ? 100.0 : 80.0
        end,
    )
    GLMakie.xlims!(ax1, seg)
    if ch_n > nch[]
        GLMakie.ylims!(ax1, ch2_init + 0.5, ch2_init - nch[] + 0.5)
    else
        GLMakie.ylims!(ax1, ch_n + 0.5, 0.5)
    end
    _style_axis!(ax1)

    # draw channels
    for idx = 1:ch_n
        GLMakie.lines!(
            ax1,
            t[1:res:end],
            lift(g -> idx .+ g .* s1[idx, :], gain);
            linewidth = _SIGNAL_LINEWIDTH,
            alpha = 0.4,
            color = :blue,
        )
        GLMakie.lines!(
            ax1,
            t[1:res:end],
            lift(g -> idx .+ g .* s2[idx, :], gain);
            linewidth = _SIGNAL_LINEWIDTH,
            color = :black,
        )
    end

    # draw scale bars
    if scale
        # scale bar width as a fixed fraction of the displayed segment, so its
        # on-screen width does not depend on the segment length
        # (equals the former 0.01 s at the default 10 s segment)
        sb_w = seg_len / 1000
        idx2 = 1
        for idx1 = 1:ch_n
            if ctypes_uni_pos[idx1] == 1
                # no common scale (channels scaled separately)
                isnan(r[][idx2]) && (idx2 += 1; continue)
                s_rectangle = lift(seg_pos) do seg_pos
                    return Rect(seg_pos, (idx1 - 0.49), sb_w, 0.98)
                end
                GLMakie.poly!(
                    ax1, s_rectangle;
                    color = :red,
                    strokecolor = :red,
                    strokewidth = 2,
                )
                idx2 += 1
            end
        end
        # scale values below the channel labels, updated with the gain
        _scale_labels!(
            fig, ax1,
            lift(
                rr -> _scale_rows(:normal, rr, ctypes_uni_pos, ctypes, ctypes_uni, cunits),
                r,
            ),
            gain, length(ctypes_uni),
        )
    end

    if gui

        # time bar
        ax2 = GLMakie.Axis(
            fig[2, 1];
            xlabel = xl,
            ylabel = "",
            title = "",
            _time_axis_kwargs(time_parts, time_axis; bar = true)...,
            yticksvisible = false,
            xautolimitmargin = (0, 0),
            yautolimitmargin = (0, 0),
            backgroundcolor = :white,
            _AXIS_LOCK_KWARGS...,
        )
        GLMakie.xlims!(ax2, t[1], t[end])
        GLMakie.ylims!(ax2, 0, 1)
        hideydecorations!(ax2)
        hidexdecorations!(ax2; label = false, ticks = false, ticklabels = false)
        ax2.xticklabelsize = 12

        # time line marker
        # define a square: Rect(x, y, width, height)
        t_rectangle = lift(seg_pos) do v
            return Rect(v, 0, seg_len, 1)
        end
        GLMakie.poly!(
            ax2,
            t_rectangle;
            color = :darkgrey,
            strokecolor = :black,
            strokewidth = 2,
            alpha = 0.5,
        )

        # channel bar
        ax3 = GLMakie.Axis(
            fig[1, 2];
            xlabel = "",
            ylabel = "",
            title = "",
            yticks = 1:ch_n,
            xticksvisible = false,
            yticksvisible = false,
            yreversed = true,
            xautolimitmargin = (0, 0),
            yautolimitmargin = (0, 0),
            _AXIS_LOCK_KWARGS...,
        )
        ch_n > 1 && (GLMakie.ylims!(ax3, ch_n, 1))
        hidedecorations!(ax3)

        # mark channel types
        if group_ch
            for idx in eachindex(ctypes_pos)
                GLMakie.hlines!(ax3, ctypes_pos[idx]; linewidth = 5, color = :black)
            end
        end

        # channel marker
        # define a square: Rect(x, y, width, height)
        ch_rectangle = @lift(Rect(0, $ch1, 1, $nch - 1))
        GLMakie.poly!(
            ax3,
            ch_rectangle;
            color = :darkgrey,
            strokecolor = :black,
            strokewidth = 2,
            alpha = 0.25,
        )

        # mouse events
        on(events(fig).mousebutton) do event
            ax1_x = mouseposition(ax1)[1]
            ax1_y = mouseposition(ax1)[2]
            ax2_x = mouseposition(ax2)[1]
            ax2_y = mouseposition(ax2)[2]
            ax3_x = mouseposition(ax3)[1]
            ax3_y = mouseposition(ax3)[2]

            if event.action == Mouse.press
                if event.button == Mouse.left

                    # change time window
                    if t[1] <= ax2_x <= t[end] && ax2_y >= 0 && ax2_y <= 1
                        seg_pos[] = seg_clamp(round(ax2_x))
                        ax1.limits[] =
                            ((seg_pos[], seg_pos[] + seg_len), ax1.limits[][2])
                    end

                    # change channels window
                    if ch_n > n_channels
                        if ax3_x >= 0 && ax3_x <= 1 && ax3_y >= 0 &&
                           ax3_y <= ax3.limits[][2][2]
                            ch1[] = floor(Int64, ax3_y)
                            ch1[] > ch_n - nch[] + 1 && (ch1[] = ch_n - nch[] + 1)
                            ax1.limits[] =
                                (ax1.limits[][1], (ch1[] - 0.5, ch1[] + nch[] - 0.5))
                        end
                    end
                end
            end
        end

        # keyboard events
        on(events(fig).keyboardbutton) do event
            update_ax2 = false
            update_ax3 = false
            if event.action == Keyboard.press || event.action == Keyboard.repeat
                # Alt + ↑ / ↓: vertical scaling of the traces
                alt =
                    ispressed(fig, Keyboard.left_alt) || ispressed(fig, Keyboard.right_alt)
                alt && event.key == Keyboard.up && (gain[] *= 1.25)
                alt && event.key == Keyboard.down && (gain[] /= 1.25)
                if !alt && event.key == Keyboard.down
                    if ch1[] < ch_n - nch[] + 1
                        ch1[] += 1
                        update_ax3 = true
                    end
                end
                if !alt && event.key == Keyboard.up
                    if ch1[] > 1
                        ch1[] -= 1
                        update_ax3 = true
                    end
                end
                if ispressed(fig, Keyboard.page_down)
                    if ch_n > 1 && nch[] > 1
                        nch[] -= 1
                        update_ax3 = true
                    end
                end
                if ispressed(fig, Keyboard.page_up)
                    if ch_n > 1 && nch[] < ch_n && ch1[] + (nch[] - 1) < ch_n
                        nch[] += 1
                        update_ax3 = true
                    end
                end
                if event.key == Keyboard.home
                    seg_pos[] = t[1]
                    update_ax2 = true
                end
                if event.key == Keyboard._end
                    seg_pos[] = seg_clamp(t[end] - seg_len)
                    update_ax2 = true
                end
                if event.key == Keyboard.left
                    seg_pos[] = seg_clamp(seg_pos[] - 1)
                    update_ax2 = true
                end
                # together with the plain arrow (1 s): back by the segment length
                if ispressed(fig, Keyboard.left_shift & Keyboard.left)
                    seg_pos[] = seg_clamp(seg_pos[] - (seg_len - 1))
                    update_ax2 = true
                end
                if event.key == Keyboard.right
                    seg_pos[] = seg_clamp(seg_pos[] + 1)
                    update_ax2 = true
                end
                if ispressed(fig, Keyboard.left_shift & Keyboard.right)
                    seg_pos[] = seg_clamp(seg_pos[] + (seg_len - 1))
                    update_ax2 = true
                end

                update_ax2 &&
                    (ax1.limits[] = ((seg_pos[], seg_pos[] + seg_len), ax1.limits[][2]))
                update_ax3 &&
                    (ax1.limits[] = (ax1.limits[][1], (ch1[] - 0.5, ch1[] + nch[] - 0.5)))
            end
        end

        colsize!(fig.layout, 2, GLMakie.Fixed(20))
        rowsize!(fig.layout, 2, GLMakie.Fixed(20))

        _show_maximized(fig)
    end

    return gui ? nothing : fig
end
