export plot_ep

"""
    plot_ep(obj; <keyword arguments>)

Plot epoched signal with interactive editing.

Epochs marked as rejected (`obj.epochs.reject`, see `epoch_reject!()`) are shaded in gray, bad segments (markers of type `"BAD"`) in red: over all channels, or over the rows of their channels. In the interactive mode, the epochs selected with a left click are marked as rejected with `b`, unmarked with `u` and deleted with `d`.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}="all"`: channel name or list of channel names
- `ep::Int64=1`: first epoch to plot
- `xlabel::String="default"`: x-axis label, default is Time [s] (the epoch bar below the plot in the GUI is labeled Epochs)
- `ylabel::String="default"`: y-axis label, default is no label
- `title::String="default"`: plot title
- `mono::Bool=false`: if `true`, use a monochrome palette
- `markers::Bool=true`: draw markers if available, with their labels above the plot; markers with a duration are also shaded, over all channels or over the rows of their channels
- `marker_color::Symbol=:value`: colors of the marker lines and segments: `:value` (a color for each marker value; if there are more than 6 values, the less frequent ones are black), `:type` (for each marker type) or `:none` (black)
- `scale::Bool=true`: draw scale
- `time_axis::Symbol=:s`: labels of the time axis: `:s` (seconds from the start of the signal), `:hms` (the same as hh:mm:ss) or `:clock` (time of day, from the start time of the recording, `obj.header.recording[:recording_time]`, and the onsets of the signal and of its epochs, `obj.epochs.onset`; an error if the start time is not known)
- `group_ch::Bool=true`: group channels by type
- `color_ch::Bool=false`: if `true`, color the channel labels by channel type (EEG blue, MEG and gradiometers green, magnetometers violet, EOG brown, ECG orange, EMG purple; HbO red, HbR blue, HbT green; reference, trigger and other channels black); not used with `mono = true`
- `type::Symbol=:normal`: plot type:
    - `:normal`: standard multi-channel plot
    - `:butterfly`: butterfly plot showing all channels overlaid
- `avg::Bool=true`: plot averaged channel in butterfly plot
- `ci95::Bool=false`: plot averaged channels and 95% CI in butterfly plot
- `n_channels::Int64=20`: number of visible channels
- `n_epochs::Int64=5`: number of visible epochs
- `ep_labels::Bool=true`: if `true`, draw epoch numbers above the plot
- `res::Int64=1`: resampling factor (draw every `res`-nth sample)
- `gui::Bool=true`: if `true`, keep window open and interactive
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, bad channels are not used for the averages and 95% CIs of butterfly plots; all selected channels are shown (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true` (the figure is shown in the interactive window)

# See also

`plot_cont()`, `plot()`, `epoch_reject!()`, `delete_epoch!()`
"""
function plot_ep(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex} = "all",
    ep::Int64 = 1,
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    mono::Bool = false,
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
    res::Int64 = 1,
    gui::Bool = true,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::Union{Nothing, GLMakie.Figure}
    # validate
    res >= 1 || throw(ArgumentError("res must be ≥ 1."))
    res > 10 && _warn("At res > 10 plot will be inaccurate.")
    n_channels >= 1 || throw(ArgumentError("n_channels must be ≥ 1."))
    # at most all channels are shown at once
    n_channels = min(n_channels, nchannels(obj))
    _check_var(type, [:normal, :butterfly], "type")
    avg && ci95 && throw(ArgumentError("avg and ci95 cannot both be true."))
    !_has_markers(obj) && (markers = false)

    # set color palette
    pal = _palette(:darktest; mono = mono)

    _check_epochs(obj, ep)
    ep_len = epoch_duration(obj)
    ep_n = Observable(nepochs(obj))
    ep_n[] > 1 || throw(ArgumentError("Use plot_cont() for continuous object."))
    # displayed segment starts at epoch `ep`; the last valid position (in epochs) leaves
    # no empty space after the last epoch
    seg_pos_max() = Float64(max(ep_n[] - n_epochs, 0))
    seg_pos = Observable(clamp(Float64(ep - 1), 0.0, seg_pos_max()))
    seg = (seg_pos[] * ep_len, (seg_pos[] + n_epochs) * ep_len)
    epmarkers = @lift([(idx - 1) * ep_len for idx = 1:($ep_n)])
    ep_selected = Observable(zeros(Bool, ep_n[]))

    # check channels and meta data
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))
    ch_n = length(ch)
    if group_ch
        ch_order = _sort_channels(obj.header.recording[:channel_type][ch])
    else
        ch_order = collect(1:ch_n)
    end
    # object index of the channel shown in each row
    ch_idx  = ch[ch_order]
    clabels = labels(obj)[ch][ch_order]
    ctypes  = obj.header.recording[:channel_type][ch][ch_order]
    cunits  = obj.header.recording[:unit][ch][ch_order]

    # order by ctypes
    # and markers for ax3
    ctypes_uni = unique(ctypes)
    ctypes_pos = zeros(Int64, length(ctypes_uni))
    for idx in eachindex(ctypes_uni)
        ctypes_pos[idx] = findfirst(isequal(ctypes_uni[idx]), ctypes)
    end
    # ctypes_uni_pos contains a list of ticks where scale has to be drawn
    ctypes_uni_pos = zeros(Int64, ch_n)
    ctypes_uni_pos[ctypes_pos] .= 1

    # get time points vector (resampled per epoch, matching the signal matrix)
    t = reshape(obj.time_pts, :, ep_n[])[1:res:end, :][:]
    # get signal matrix
    s = obj.data[ch, :, :][ch_order, 1:res:end, :]
    s = reshape(s, :, size(s, 2) * size(s, 3), 1)
    s = dropdims(s; dims = 3)

    # labels of the time axis
    time_parts = _time_parts(obj, time_axis)
    xl, yl, tt =
        _set_defaults(xlabel, ylabel, title, _time_axis_label(time_axis), "", "")

    # list of bad channels
    bad_ch = Observable(obj.header.recording[:bad_channel])

    # displayed segment length
    seg_len = (seg[2] - seg[1])

    if type === :normal
        nch = Observable(n_channels)
        ch1 = Observable(1)
        ch2_init = ch_n > nch[] ? ch1[] + nch[] - 1 : ch_n
        clabels = labels(obj)[ch][ch_order]
    else
        ch_n = length(ctypes_uni)
        ch1 = Observable(1)
        ch2_init = length(ctypes_uni)
        nch = Observable(ch_n)
        clabels = _ctype_label.(ctypes_uni)
    end

    # common amplitude scale of each channel type (one row = r signal units), robust to artifacts;
    # each channel is centered (see _plot_center())
    r = Observable(Float64[])
    for idx in eachindex(ctypes_uni)
        g_idx = ctypes .== ctypes_uni[idx]
        # butterfly: all channels of the type share one row, ±6 SD fit in it; the y-axis is
        # reversed (first channel at the top): the values are negated, so that positive values
        # point up; auxiliary channels are scaled separately (NaN: no scale bar)
        sc = _plot_scale_group!(s, g_idx, ctypes_uni[idx], type === :butterfly ? 2 : 1)
        push!(r[], isnan(sc) ? NaN : round(sc; sigdigits = 3))
    end
    # baseline of each trace: its row (:normal) or the row of its channel type (:butterfly)
    y_base = if type === :normal
        collect(1.0:ch_n)
    else
        Float64[findfirst(==(c), ctypes_uni) for c in ctypes]
    end
    # vertical scaling of the traces (Alt + ↑ / ↓ in the GUI)
    gain = Observable(1.0)

    # signal is observable so that deleted epochs can be removed from the plot
    ep_cols = size(s, 2) ÷ ep_n[]
    s = Observable(s)
    # time points matching the (possibly shortened) signal
    _pts(v) = Point2.(view(t, 1:length(v)), v)

    # prepare plot
    if gui
        if type === :normal
            plot_size = (1250, 700)
        else
            plot_size = (1200, 700)
        end
    else
        plot_size = (1200, 650)
    end
    GLMakie.activate!(; title = "plot_ep()")
    fig = GLMakie.Figure(;
        size = plot_size,
        figure_padding = _signal_padding(time_axis), # L R B T
    )

    # create axis with customizable properties
    ax1 = GLMakie.Axis(
        fig[1, 1];
        xlabel = xl,
        ylabel = yl,
        # with epoch numbers or labels of the markers the title is drawn above them (by the top axis)
        title = ep_labels || markers ? "" : tt,
        _time_axis_kwargs(time_parts, time_axis)...,
        yticks = (
            1:ch_n,
            _channel_labels(
                clabels, type === :normal ? ctypes : ctypes_uni; color = color_ch && !mono,
            ),
        ),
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

    # epoch numbers above the plot: at the epoch centers, moved aside from the labels of the
    # markers; renumbered after epoch deletion
    if ep_labels
        ax_ep = _top_axis!(ax1, fig[1, 1]; xlim = seg, title = markers ? "" : tt)
        on(ep_n; update = true) do n
            x = markers ? obj.markers[!, :start] : Float64[]
            ax_ep.xticks = (_epoch_number_pos(n, ep_len, n_epochs, x), string.(1:n))
            return nothing
        end
    end

    # labels of the markers above the plot
    marker_space = 0.0
    ax_m = nothing
    if markers
        marker_space = _marker_label_space(
            _marker_labels(obj.markers[!, :type], obj.markers[!, :value]),
        )
        ax_m = _top_axis!(ax1, fig[1, 1]; xlim = seg, title = tt)
    end

    # shaded epochs `v`, each `l` wide and `h` high
    _ep_rects(v, l, h) = Rect2d[Rect2d((idx - 1) * l, 0, l, h) for idx in findall(v)]

    # rejected epochs and bad segments, updated after they are marked or deleted; the shading is
    # drawn first so that signal stays on top
    ep_rejected = Observable(Vector{Bool}(_epochs_table(obj)[!, :reject]))
    GLMakie.poly!(
        ax1, @lift(_ep_rects($ep_rejected, ep_len, ch_n + 1)); color = _REJECTED_COLOR,
    )
    # row of the channel `c` (or of its type)
    _row(c) =
        type === :normal ? findfirst(==(c), ch_idx) :
        findfirst(==(obj.header.recording[:channel_type][c]), ctypes_uni)
    bad_seg = Observable(_bad_segment_rects(obj, _row, ch_n))
    GLMakie.poly!(ax1, @lift($bad_seg.rects); color = _BAD_SEG_COLOR)

    # highlight selected epochs (mono: darker than the rejected epochs)
    ep_sel_color = mono ? (:black, 0.3) : (:orange, 0.25)
    GLMakie.poly!(
        ax1, @lift(_ep_rects($ep_selected, ep_len, ch_n + 1)); color = ep_sel_color,
    )

    # draw channels
    if type === :normal
        for idx = 1:ch_n
            line_color = @lift($bad_ch[ch_idx[idx]] ? _BAD_CH_COLOR : :black)
            y = @lift(_pts(y_base[idx] .+ $gain .* $s[idx, :]))
            GLMakie.lines!(ax1, y; linewidth = _SIGNAL_LINEWIDTH, color = line_color)
        end

    elseif type === :butterfly
        # rows (channels) of the channel type ctypes_uni[k] used for the average and 95% CI:
        # without the bad channels if exclude_bad_channels (all rows if all are bad)
        function _avg_rows(k)
            local rows = ctypes .== ctypes_uni[k]
            if exclude_bad_channels
                local rows_good = rows .& .!bad_ch[][ch_idx]
                any(rows_good) && (rows = rows_good)
            end
            return rows
        end
        if ci95
            for idx in eachindex(ctypes_uni)
                msci95_data =
                    @lift(NA._msci95($s[_avg_rows(idx), :]))
                GLMakie.band!(
                    ax1,
                    @lift(_pts(idx .+ $gain .* $msci95_data.ul)),
                    @lift(_pts(idx .+ $gain .* $msci95_data.ll));
                    alpha = 0.25,
                    color = :grey,
                    strokewidth = 0.5,
                )
                GLMakie.lines!(
                    ax1, @lift(_pts(idx .+ $gain .* $msci95_data.sm));
                    color = :black,
                    linewidth = 2,
                )
            end

        else
            !mono && (cmap = GLMakie.resample_cmap(pal, max(2, size(s[], 1))))
            for idx in axes(s[], 1)
                GLMakie.lines!(
                    ax1, @lift(_pts(y_base[idx] .+ $gain .* $s[idx, :]));
                    color = mono ? :black : cmap[idx],
                    colormap = pal,
                    linewidth = 0.5,
                    alpha = 1.0,
                )
            end
            if avg
                for idx in eachindex(ctypes_uni)
                    s_avg = @lift(
                        _pts(
                            idx .+
                            $gain .* mean($s[_avg_rows(idx), :]; dims = 1)[:],
                        ),
                    )
                    GLMakie.lines!(ax1, s_avg; linewidth = 2, color = :black)
                end
            end
        end
    end

    # draw epochs markers
    GLMakie.vlines!(
        ax1,
        epmarkers;
        linestyle = :dot,
        linewidth = 0.5,
        color = mono ? :black : :blue,
    )

    # draw scale bars
    if scale
        # scale bar width as a fixed fraction of the displayed segment, so its
        # on-screen width does not depend on the segment length
        # (equals the former 0.01 s for a 10 s segment)
        sb_w = seg_len / 1000
        # seg_pos is in epochs, ax1 x-axis is in seconds
        if type === :normal
            idx2 = 1
            for idx1 = 1:ch_n
                if ctypes_uni_pos[idx1] == 1
                    # no common scale (channels scaled separately)
                    isnan(r[][idx2]) && (idx2 += 1; continue)
                    s_rectangle = lift(seg_pos) do sp
                        return Rect(sp * ep_len, (idx1 - 0.49), sb_w, 0.98)
                    end
                    GLMakie.poly!(
                        ax1,
                        s_rectangle;
                        color = :red,
                        strokecolor = :red,
                        strokewidth = 2,
                    )
                    idx2 += 1
                end
            end
        elseif type === :butterfly
            for idx in eachindex(ctypes_uni)
                isnan(r[][idx]) && continue
                s_rectangle = lift(seg_pos) do sp
                    return Rect(sp * ep_len, (idx - 0.475), sb_w, 0.975)
                end
                GLMakie.poly!(
                    ax1,
                    s_rectangle;
                    color = :red,
                    strokecolor = :red,
                    strokewidth = 2,
                )
            end
        end
        # scale values below the channel labels, updated with the gain
        _scale_labels!(
            fig, ax1,
            lift(
                rr -> _scale_rows(type, rr, ctypes_uni_pos, ctypes, ctypes_uni, cunits),
                r,
            ),
            gain, length(ctypes_uni),
        )
    end

    # draw event markers
    if markers
        value_colors = Dict{String, GLMakie.RGBAf}()
        # drawn again after epoch deletion
        function draw_markers()
            m_type, m_value = obj.markers[!, :type], obj.markers[!, :value]
            x = obj.markers[!, :start]
            ticks = _marker_ticks(x, _marker_labels(m_type, m_value), n_epochs * ep_len)
            for (k, v) in pairs(_marker_axis_kwargs(ticks, marker_space))
                setproperty!(ax_m, k, v)
            end
            isempty(x) && return GLMakie.Makie.AbstractPlot[]
            col = _marker_colors!(value_colors, m_type, m_value, marker_color; mono)
            plots = GLMakie.Makie.AbstractPlot[GLMakie.vlines!(
                ax1, x;
                linestyle = :dash,
                linewidth = _MARKER_LINEWIDTH,
                color = col,
            )]
            # markers with a duration: shaded in the colors of their lines, behind the signals
            mrk_seg = _segment_rects(obj, _marker_segments(obj), _row, ch_n)
            if !isempty(mrk_seg.rects)
                p = GLMakie.poly!(
                    ax1, mrk_seg.rects;
                    color = _segment_colors(col[mrk_seg.idx], _MARKER_SEG_ALPHA),
                    strokewidth = 0,
                )
                GLMakie.translate!(p, 0, 0, -1)
                push!(plots, p)
            end
            return plots
        end
        markers_plots = draw_markers()
    end

    if gui
        println()

        # time/epoch bar
        ax2 = GLMakie.Axis(
            fig[2, 1];
            xlabel = "Epochs",
            ylabel = "",
            title = "",
            xticks = LinearTicks(25),
            yticksvisible = false,
            xautolimitmargin = (0, 0),
            yautolimitmargin = (0, 0),
            backgroundcolor = :white,
            _AXIS_LOCK_KWARGS...,
        )
        GLMakie.xlims!(ax2, 0, ep_n[])
        GLMakie.ylims!(ax2, 0, 1)
        hideydecorations!(ax2)
        hidexdecorations!(ax2; label = false, ticks = false, ticklabels = false)
        ax2.xticklabelsize = 12

        # rejected epochs, bad segments (in epochs) and selected epochs
        GLMakie.poly!(ax2, @lift(_ep_rects($ep_rejected, 1, 1)); color = _REJECTED_COLOR)
        bad_spans = lift(bad_seg) do b
            return Rect2d[
                Rect2d(x.origin[1] / ep_len, 0, x.widths[1] / ep_len, 1) for x in b.spans
            ]
        end
        GLMakie.poly!(ax2, bad_spans; color = _BAD_SEG_BAR_COLOR)
        GLMakie.poly!(ax2, @lift(_ep_rects($ep_selected, 1, 1)); color = ep_sel_color)

        # epoch markers
        GLMakie.vlines!(
            ax2, @lift(collect(1:($ep_n))); linestyle = :dash, linewidth = 1, color = :black,
        )

        # time line marker
        # define a square: Rect(x, y, width, height)
        t_rectangle = lift(seg_pos) do v
            return Rect(v, 0, n_epochs, 1)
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
        if type === :normal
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
                backgroundcolor = :white,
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
        end

        # mouse events
        on(events(fig).mousebutton) do event
            if event.action == Mouse.press
                ax1_x = mouseposition(ax1)[1]
                ax1_y = mouseposition(ax1)[2]
                ax2_x = mouseposition(ax2)[1]
                ax2_y = mouseposition(ax2)[2]
                if type === :normal
                    ax3_x = mouseposition(ax3)[1]
                    ax3_y = mouseposition(ax3)[2]
                end

                if event.button == Mouse.right

                    # mark/unmark channel as bad
                    if type === :normal
                        if ax1_x < 0
                            # the row is a display position: flip the flag of its channel
                            # once (bad_ch wraps the header vector itself)
                            row = round(Int64, ax1_y)
                            if 1 <= row <= ch_n
                                c = ch_idx[row]
                                bad_ch[][c] = !bad_ch[][c]
                                notify(bad_ch)
                            end
                        end
                    end

                elseif event.button == Mouse.left

                    # get channel info
                    if ax1_x < 0
                        println(
                            _channel_info(
                                obj,
                                _single_channel(obj, clabels[round(Int64, ax1_y)]),
                            ),
                        )
                    end

                    # select / deselect epochs
                    if is_mouseinside(ax1)
                        nep = ceil(Int64, ax1_x / ep_len)
                        if 1 <= nep <= ep_n[]
                            ep_selected[][nep] = !ep_selected[][nep]
                            notify(ep_selected)
                        end
                    end

                    # change displayed epoch window
                    if ax2_x >= 0 && ax2_x <= ax2.limits[][1][2] && ax2_y >= 0 && ax2_y <= 1
                        seg_pos[] =
                            clamp(Float64(round(Int64, ax2_x) - 1), 0.0, seg_pos_max())
                        seg = (seg_pos[] * ep_len, (seg_pos[] + n_epochs) * ep_len)
                        ax1.limits[] = (seg, ax1.limits[][2])
                    end

                    # change channels window
                    if type === :normal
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
                if type === :normal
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
                end
                # b / u: mark / unmark the selected epochs as rejected
                if event.key in (Keyboard.b, Keyboard.u) &&
                   event.action == Keyboard.press && any(ep_selected[])
                    _reject_epochs!(obj, findall(ep_selected[]), event.key == Keyboard.b)
                    ep_rejected[] = obj.epochs[!, :reject]
                    ep_selected[] = zeros(Bool, ep_n[])
                end
                # d: delete selected epochs
                if event.key == Keyboard.d && event.action == Keyboard.press &&
                   any(ep_selected[])
                    ep_del = findall(ep_selected[])
                    if length(ep_del) == ep_n[]
                        _warn("Cannot delete all epochs.")
                    else
                        delete_epoch!(obj; ep = ep_del)
                        ep_keep = setdiff(1:ep_n[], ep_del)
                        cols = reduce(
                            vcat,
                            [((e - 1) * ep_cols + 1):(e * ep_cols) for e in ep_keep],
                        )
                        ep_selected[] = zeros(Bool, length(ep_keep))
                        ep_rejected[] = obj.epochs[!, :reject]
                        bad_seg[] = _bad_segment_rects(obj, _row, ch_n)
                        if time_axis === :clock
                            parts = _time_parts(obj, time_axis)
                            for (k, v) in pairs(_time_axis_kwargs(parts, time_axis))
                                setproperty!(ax1, k, v)
                            end
                        end
                        ep_n[] = length(ep_keep)
                        s[] = s[][:, cols]
                        if markers
                            foreach(p -> delete!(ax1, p), markers_plots)
                            markers_plots = draw_markers()
                        end
                        GLMakie.xlims!(ax2, 0, ep_n[])
                        seg_pos[] = clamp(seg_pos[], 0.0, seg_pos_max())
                        update_ax2 = true
                    end
                end
                if event.key == Keyboard.home
                    seg_pos[] = 0.0
                    update_ax2 = true
                end
                if event.key == Keyboard._end
                    seg_pos[] = seg_pos_max()
                    update_ax2 = true
                end
                if event.key == Keyboard.left && seg_pos[] > 0
                    seg_pos[] -= 1.0
                    update_ax2 = true
                end
                if ispressed(fig, Keyboard.left_shift & Keyboard.left)
                    seg_pos[] =
                        clamp(seg_pos[] - (n_epochs - 1), 0.0, seg_pos_max())
                    update_ax2 = true
                end
                if event.key == Keyboard.right && seg_pos[] < seg_pos_max()
                    seg_pos[] += 1.0
                    update_ax2 = true
                end
                if ispressed(fig, Keyboard.left_shift & Keyboard.right)
                    seg_pos[] =
                        clamp(seg_pos[] + (n_epochs - 1), 0.0, seg_pos_max())
                    update_ax2 = true
                end
                if update_ax2
                    seg = (seg_pos[] * ep_len, (seg_pos[] + n_epochs) * ep_len)
                    ax1.limits[] = (seg, ax1.limits[][2])
                end
                if update_ax3
                    ax1.limits[] = (ax1.limits[][1], (ch1[] - 0.5, ch1[] + nch[] - 0.5))
                end
            end
        end

        type === :normal && colsize!(fig.layout, 2, GLMakie.Fixed(20))
        rowsize!(fig.layout, 2, GLMakie.Fixed(20))

        _show_maximized(fig)
    end

    return gui ? nothing : fig
end
