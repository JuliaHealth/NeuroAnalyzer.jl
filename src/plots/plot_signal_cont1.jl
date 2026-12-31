export plot_cont

"""
    plot_cont(obj; <keyword arguments>)

Plot continuous signal with interactive editing.

Bad segments (markers of type `"BAD"`) are shaded: over all channels, or over the rows of their channels. In the interactive mode (`type = :normal`), a segment selected with two left clicks is marked as bad with `b` (for the channels selected with Ctrl + left click, or for all channels), bad segments overlapping it are unmarked with `u`, and it is deleted with `d`.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}="all"`: channel name(s)
- `seg::Tuple{Real, Real}=(0, 10)`: time segment to display in seconds (from, to), default is 10 seconds or less if single epoch is shorter
- `xlabel::String="default"`: x-axis label
- `ylabel::String="default"`: y-axis label
- `title::String="default"`: plot title
- `mono::Bool=false`: if `true`, use a monochrome palette
- `markers::Bool=true`: if `true`, draw markers if available, with their labels above the plot (long labels are shortened); markers with a duration are also shaded, over all channels or over the rows of their channels
- `marker_color::Symbol=:value`: colors of the marker lines and segments: `:value` (a color for each marker value; if there are more than 6 values, the less frequent ones are black), `:type` (for each marker type) or `:none` (black)
- `scale::Bool=true`: if `true`, draw scale reference
- `time_axis::Symbol=:s`: labels of the time axis: `:s` (seconds from the start of the signal), `:hms` (the same as hh:mm:ss) or `:clock` (time of day, from the start time of the recording, `obj.header.recording[:recording_time]`, and the onsets of the signal and of its epochs, `obj.epochs.onset`; an error if the start time is not known)
- `group_ch::Bool=true`: if `true`, group channels by type (e.g. EEG, EOG, ECG)
- `color_ch::Bool=false`: if `true`, color the channel labels by channel type (EEG blue, MEG and gradiometers green, magnetometers violet, EOG brown, ECG orange, EMG purple; HbO red, HbR blue, HbT green; reference, trigger and other channels black); not used with `mono = true`
- `type::Symbol=:normal`: plot type:
    - `:normal`: standard multi-channel plot
    - `:butterfly`: butterfly plot showing all channels overlaid
- `avg::Bool=true`: if `true`, plot averaged channel in butterfly plot
- `ci95::Bool=false`: if `true`, plot mean and ±95% confidence interval of averaged channels in butterfly plot
- `n_channels::Int64=20`: maximum number of visible channels
- `res::Int64=1`: resampling factor (draw every `res`-nth sample)
- `snap::Bool=true`: if `true`, snap to grid when placing markers
- `gui::Bool=true`: if `true`, keep window open and interactive
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, bad channels are not used for the averages and 95% CIs of butterfly plots; all selected channels are shown (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true` (the figure is shown in the interactive window)

# See also

`plot_ep()`, `plot()`
"""
function plot_cont(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex} = "all",
    seg::Tuple{Real, Real} = (0, 10),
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
    res::Int64 = 1,
    snap::Bool = true,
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

    # set color palette
    pal = _palette(:darktest; mono = mono)

    # set maximum length to display
    if signal_len(obj) <= seg[2] * sr(obj)
        seg = (obj.time_pts[1], obj.time_pts[end])
    else
        _check_segment(obj, seg)
    end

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
    ch_idx = ch[ch_order]
    ctypes = obj.header.recording[:channel_type][ch][ch_order]
    cunits = obj.header.recording[:unit][ch][ch_order]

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

    # set defaults
    # labels of the time axis
    time_parts = _time_parts(obj, time_axis)
    xl, yl, tt =
        _set_defaults(xlabel, ylabel, title, _time_axis_label(time_axis), "", "")

    # list of bad channels
    bad_ch = Observable(obj.header.recording[:bad_channel])

    # displayed segment
    seg_pos = Observable(Float64(seg[1]))
    seg_len = Float64(seg[2]) - Float64(seg[1])

    if type === :normal
        nch = Observable(n_channels)
        ch1 = Observable(1)
        ch2_init = ch_n > nch[] ? ch1[] + nch[] - 1 : ch_n
        clabels = labels(obj)[ch][ch_order]
    else
        ch_n     = length(ctypes_uni)
        ch1      = Observable(1)
        ch2_init = length(ctypes_uni)
        nch      = Observable(ch_n)
        clabels  = _ctype_label.(ctypes_uni)
    end

    # signal-dependent data, recomputed after the signal is modified
    local t, s, y_off, r, markers_pos, markers_txt, markers_col
    value_colors = Dict{String, GLMakie.RGBAf}()
    markers_init = markers
    # vertical scaling of the traces (Alt + ↑ / ↓ in the GUI)
    gain = Observable(1.0)
    function _prepare_data!()
        # get time points vector
        t = obj.time_pts[1:res:end]
        # get signal matrix
        s = obj.data[ch, :, 1][ch_order, 1:res:end]

        # common amplitude scale of each channel type (one row = r signal units), robust to
        # artifacts; each channel is centered (see _plot_center())
        r = Float64[]
        for idx in eachindex(ctypes_uni)
            g_idx = ctypes .== ctypes_uni[idx]
            # butterfly: all channels of the type share one row, ±6 SD fit in it; the y-axis
            # is reversed (first channel at the top): the values are negated, so that positive
            # values point up; auxiliary channels are scaled separately (NaN: no scale bar)
            sc = _plot_scale_group!(s, g_idx, ctypes_uni[idx], type === :butterfly ? 2 : 1)
            push!(r, isnan(sc) ? NaN : round(sc; sigdigits = 3))
        end
        # baseline of each trace: its row (:normal) or the row of its channel type (:butterfly)
        y_off = if type === :normal
            collect(1.0:ch_n)
        else
            Float64[findfirst(==(c), ctypes_uni) for c in ctypes]
        end

        # prepare markers
        markers = markers_init && _has_markers(obj)
        if markers
            m_type, m_value = obj.markers[!, :type], obj.markers[!, :value]
            markers_pos = obj.markers[!, :start]
            markers_txt = _marker_labels(m_type, m_value)
            markers_col =
                _marker_colors!(value_colors, m_type, m_value, marker_color; mono)
        end
        return nothing
    end
    _prepare_data!()

    # prepare plot
    plot_size = if gui
        type === :normal ? (1250, 700) : (1200, 700)
    else
        (1200, 650)
    end
    GLMakie.activate!(; title = "plot_cont()")
    fig = GLMakie.Figure(; size = plot_size, figure_padding = _signal_padding(time_axis))

    # labels of the markers above the plot (markers may also be added in the GUI)
    top_labels = markers_init && (gui || markers)

    # create axis with customizable properties
    ax1 = GLMakie.Axis(
        fig[1, 1];
        # the time bar below (GUI) shows the x-axis label
        xlabel = gui ? "" : xl,
        ylabel = yl,
        # with the labels of the markers the title is drawn above them (by the top axis)
        title = top_labels ? "" : tt,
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
    ax_m = top_labels ? _top_axis!(ax1, fig[1, 1]; xlim = seg, title = tt) : nothing

    vmarker1 = Observable(NaN)
    vmarker2 = Observable(NaN)
    marker_range = Observable([NaN, NaN])
    # channels selected for a bad segment (object channel numbers; Ctrl + left click)
    sel_ch = Observable(Int64[])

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
            xzoomlock = true,
            yzoomlock = true,
            xpanlock = true,
            ypanlock = true,
            xrectzoom = false,
            yrectzoom = false,
        )
        hideydecorations!(ax2)
        hidexdecorations!(ax2; label = false, ticks = false, ticklabels = false)
        ax2.xticklabelsize = 12

        # channel bar (normal type only)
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
                xzoomlock = true,
                yzoomlock = true,
                xpanlock = true,
                ypanlock = true,
                xrectzoom = false,
                yrectzoom = false,
            )
            ch_n > 1 && GLMakie.ylims!(ax3, ch_n, 1)
            hidedecorations!(ax3)

            if group_ch
                for idx in eachindex(ctypes_pos)
                    GLMakie.hlines!(ax3, ctypes_pos[idx]; linewidth = 5, color = :black)
                end
            end

            ch_rectangle = @lift(Rect(0, $ch1, 1, $nch - 1))
            GLMakie.poly!(
                ax3, ch_rectangle;
                color       = :darkgrey,
                strokecolor = :black,
                strokewidth = 2,
                alpha       = 0.25,
            )
        end
    end

    # listeners of observables lifted by _draw!(), removed before redrawing
    draw_listeners = GLMakie.Makie.Observables.ObserverFunction[]
    # scale values (text plot in the figure scene, not removed by empty!(ax1))
    scale_txt = Ref{Any}(nothing)
    function _draw_lift(f, obs...)
        out = Observable(f(map(o -> o[], obs)...))
        append!(draw_listeners, onany((v...) -> (out[] = f(v...)), obs...))
        return out
    end

    # rows (channels) of the channel type ctypes_uni[k] used for the butterfly average and
    # 95% CI: without the bad channels if exclude_bad_channels (all rows if all are bad)
    function _avg_rows(k)
        local rows = ctypes .== ctypes_uni[k]
        if exclude_bad_channels
            local rows_good = rows .& .!bad_ch[][ch_idx]
            any(rows_good) && (rows = rows_good)
        end
        return rows
    end

    # row of the channel `c` (or of its type)
    _row(c) =
        type === :normal ? findfirst(==(c), ch_idx) :
        findfirst(==(obj.header.recording[:channel_type][c]), ctypes_uni)

    # draw signal-dependent elements; called again after the signal is modified
    function _draw!()
        foreach(off, draw_listeners)
        empty!(draw_listeners)
        # bad segments (markers of type "BAD"): shaded over all rows (marker of all channels)
        # or over the rows of their channels
        bad_rects, _, bad_spans = _bad_segment_rects(obj, _row, ch_n)
        isempty(bad_rects) ||
            GLMakie.poly!(ax1, bad_rects; color = _BAD_SEG_COLOR, strokewidth = 0)
        # other markers with a duration: shaded in the colors of their lines
        mrk_sel = markers ? _marker_segments(obj) : falses(size(obj.markers, 1))
        mrk_seg = _segment_rects(obj, mrk_sel, _row, ch_n)
        isempty(mrk_seg.rects) || GLMakie.poly!(
            ax1, mrk_seg.rects;
            color = _segment_colors(markers_col[mrk_seg.idx], _MARKER_SEG_ALPHA),
            strokewidth = 0,
        )
        # draw channels
        if type === :normal
            for idx = 1:ch_n
                line_color = _draw_lift(bad_ch, sel_ch) do b, sc
                    return ch_idx[idx] in sc ? :blue : (b[ch_idx[idx]] ? _BAD_CH_COLOR : :black)
                end
                y = _draw_lift(g -> y_off[idx] .+ g .* s[idx, :], gain)
                GLMakie.lines!(ax1, t, y; linewidth = _SIGNAL_LINEWIDTH, color = line_color)
            end

        elseif type === :butterfly
            if ci95
                for idx in eachindex(ctypes_uni)
                    msci95_data = NA._msci95(s[_avg_rows(idx), :])
                    s_m = _draw_lift(g -> idx .+ g .* msci95_data.sm, gain)
                    s_u = _draw_lift(g -> idx .+ g .* msci95_data.ul, gain)
                    s_l = _draw_lift(g -> idx .+ g .* msci95_data.ll, gain)
                    GLMakie.band!(
                        ax1, t, s_u, s_l;
                        alpha = 0.25,
                        color = :grey,
                        strokewidth = 0.5,
                    )
                    GLMakie.lines!(ax1, t, s_m; color = :black, linewidth = 2)
                end

            else
                !mono && (cmap = GLMakie.resample_cmap(pal, max(2, size(s, 1))))
                for idx in axes(s, 1)
                    GLMakie.lines!(
                        ax1, t, _draw_lift(g -> y_off[idx] .+ g .* s[idx, :], gain);
                        color = mono ? :black : cmap[idx],
                        colormap = pal,
                        linewidth = 0.5,
                        alpha = 1.0,
                    )
                end
                if avg
                    for idx in eachindex(ctypes_uni)
                        s_avg = mean(s[_avg_rows(idx), :]; dims = 1)[:]
                        y = _draw_lift(g -> idx .+ g .* s_avg, gain)
                        GLMakie.lines!(ax1, t, y; linewidth = 2, color = :black)
                    end
                end
            end
        end

        # draw scale bars
        if scale
            # scale bar width as a fixed fraction of the displayed segment, so its
            # on-screen width does not depend on the segment length
            # (equals the former 0.01 s at the default 10 s segment)
            sb_w = seg_len / 1000
            if type === :normal
                idx2 = 1
                for idx1 = 1:ch_n
                    if ctypes_uni_pos[idx1] == 1
                        # no common scale (channels scaled separately)
                        isnan(r[idx2]) && (idx2 += 1; continue)
                        s_rectangle = _draw_lift(seg_pos) do sp
                            return Rect(sp, (idx1 - 0.49), sb_w, 0.98)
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
                for idx = 1:ch_n
                    isnan(r[idx]) && continue
                    s_rectangle = _draw_lift(seg_pos) do sp
                        return Rect(sp, (idx - 0.475), sb_w, 0.975)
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
            sc_rows =
                Observable(_scale_rows(type, r, ctypes_uni_pos, ctypes, ctypes_uni, cunits))
            scale_txt[], sc_listeners =
                _scale_labels!(fig, ax1, sc_rows, gain, length(ctypes_uni))
            append!(draw_listeners, sc_listeners)
        end

        # draw event markers
        if markers
            GLMakie.vlines!(
                ax1,
                markers_pos;
                linestyle = :dash,
                linewidth = _MARKER_LINEWIDTH,
                color = markers_col,
            )
        end
        if !isnothing(ax_m)
            lbl = markers ? markers_txt : String[]
            ticks = _marker_ticks(markers ? markers_pos : Float64[], lbl, seg_len)
            for (k, v) in pairs(_marker_axis_kwargs(ticks, _marker_label_space(lbl)))
                setproperty!(ax_m, k, v)
            end
        end

        if gui
            GLMakie.xlims!(ax2, t[1], t[end])
            GLMakie.ylims!(ax2, 0, 1)
            isempty(bad_spans) ||
                GLMakie.poly!(ax2, bad_spans; color = _BAD_SEG_BAR_COLOR, strokewidth = 0)
            isempty(mrk_seg.spans) || GLMakie.poly!(
                ax2, mrk_seg.spans;
                color = _segment_colors(markers_col[mrk_sel], _MARKER_SEG_BAR_ALPHA),
                strokewidth = 0,
            )
            markers && GLMakie.vlines!(
                ax2,
                markers_pos;
                linestyle = :dash,
                linewidth = 1,
                color = markers_col,
            )

            t_rectangle = _draw_lift(seg_pos) do v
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

            GLMakie.vlines!(ax1, vmarker1; color = (:blue, 0.8), linewidth = 1)
            GLMakie.vlines!(ax1, vmarker2; color = (:blue, 0.8), linewidth = 1)
            GLMakie.band!(ax1, marker_range, 0.5, ch_n + 0.5; color = (:blue, 0.1))
        end
        return nothing
    end
    _draw!()

    # redraw after the signal or the markers were modified; the selection is cleared
    function _redraw!()
        vmarker1[] = NaN
        vmarker2[] = NaN
        marker_range[] = [NaN, NaN]
        sel_ch[] = Int64[]
        _prepare_data!()
        empty!(ax1)
        empty!(ax2)
        isnothing(scale_txt[]) || (delete!(fig.scene, scale_txt[]); scale_txt[] = nothing)
        _draw!()
        return nothing
    end

    # the time of day changes if a part of the signal is deleted
    function _update_time_axis!()
        local parts = _time_parts(obj, time_axis)
        for (ax, bar) in ((ax1, false), (ax2, true))
            for (k, v) in pairs(_time_axis_kwargs(parts, time_axis; bar = bar))
                setproperty!(ax, k, v)
            end
        end
        return nothing
    end

    if gui
        # mouse events
        on(events(fig).mousebutton) do event
            ax1_x = mouseposition(ax1)[1]
            ax1_y = mouseposition(ax1)[2]
            ax2_x = mouseposition(ax2)[1]
            ax2_y = mouseposition(ax2)[2]
            if type === :normal
                ax3_x = mouseposition(ax3)[1]
                ax3_y = mouseposition(ax3)[2]
            end

            if event.action == Mouse.press
                if event.button == Mouse.right
                    if type === :normal
                        # mark/unmark channel as bad
                        if ax1_x < ax1.limits[][1][1]
                            # the row is a display position: flip the flag of its channel
                            # once (bad_ch wraps the header vector itself)
                            row = round(Int64, ax1_y)
                            if 1 <= row <= ch_n
                                c = ch_idx[row]
                                bad_ch[][c] = !bad_ch[][c]
                                notify(bad_ch)
                            end
                        end
                        # clear markers
                        if ax1_x >= ax1.limits[][1][1] &&
                           ax1_x <= ax1.limits[][1][2] &&
                           ax1_y >= ax1.limits[][2][1] &&
                           ax1_y <= ax1.limits[][2][2]
                            vmarker1[] = NaN
                            vmarker2[] = NaN
                            marker_range[] = [NaN, NaN]
                            sel_ch[] = Int64[]
                            notify(vmarker1)
                            notify(vmarker2)
                            notify(marker_range)
                        end
                    end

                elseif event.button == Mouse.left
                    ctrl =
                        ispressed(fig, Keyboard.left_control) ||
                        ispressed(fig, Keyboard.right_control)
                    if type === :normal && ctrl
                        # Ctrl + left click on a channel (label or signal): select / deselect
                        # it for a bad segment
                        row = round(Int64, ax1_y)
                        if ax1_x <= ax1.limits[][1][2] && 1 <= row <= ch_n &&
                           ax1_y >= min(ax1.limits[][2]...) &&
                           ax1_y <= max(ax1.limits[][2]...)
                            c = ch_idx[row]
                            sel_ch[] =
                                c in sel_ch[] ? setdiff(sel_ch[], c) : vcat(sel_ch[], c)
                        end
                    elseif type === :normal
                        # get channel info
                        ax1_x < ax1.limits[][1][1] &&
                            println(
                                _channel_info(
                                    obj,
                                    _single_channel(obj, clabels[round(Int64, ax1_y)]),
                                ),
                            )

                        # place marker
                        if ax1_x >= ax1.limits[][1][1] &&
                           ax1_x <= ax1.limits[][1][2] &&
                           ax1_y >= ax1.limits[][2][1] &&
                           ax1_y <= ax1.limits[][2][2]
                            vmarker_pos = snap ? round(ax1_x; digits = 1) : ax1_x
                            if isnan(vmarker1[])
                                vmarker1[] = vmarker_pos
                            else
                                vmarker2[] = vmarker_pos
                            end
                            vmarker1[] > vmarker2[] &&
                                ((vmarker1[], vmarker2[]) = (vmarker2[], vmarker1[]))
                            vmarker1[] > t[end] && (vmarker1[] = t[end])
                            vmarker2[] > t[end] && (vmarker2[] = t[end])
                            marker_range[] = [vmarker1[], vmarker2[]]
                            notify(vmarker1)
                            notify(vmarker2)
                            notify(marker_range)
                        end
                    end

                    # change time window
                    if ax2_x >= 0 && ax2_y >= 0 && ax2_y <= 1
                        if ax2_x <= ax2.limits[][1][2] - seg_len
                            seg = (round(Int64, ax2_x), round(Int64, ax2_x) + seg_len)
                            ax1.limits[] = (seg, ax1.limits[][2])
                            seg_pos[] = round(Int64, ax2_x)
                        else
                            seg = (ceil(t[end]) - seg_len, ceil(t[end]))
                            ax1.limits[] = (seg, ax1.limits[][2])
                            seg_pos[] = seg[1]
                        end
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
                    sel_ok =
                        !isnan(vmarker1[]) && !isnan(vmarker2[]) &&
                        vmarker2[] > vmarker1[]
                    # d: delete the selected segment
                    if event.key == Keyboard.d && sel_ok
                        trim!(obj; seg = (marker_range[][1], marker_range[][2]))
                        # redraw modified signal in place
                        _redraw!()
                        time_axis === :clock && _update_time_axis!()
                        seg_pos[] > t[end] - seg_len &&
                            (seg_pos[] = max(t[1], t[end] - seg_len))
                        update_ax2 = true
                    end
                    # b: mark the selected segment as bad (selected channels or all channels)
                    if event.key == Keyboard.b && sel_ok
                        _mark_bad!(obj, vmarker1[], vmarker2[], labels(obj)[sort(sel_ch[])])
                        _redraw!()
                    end
                    # u: unmark the bad segments overlapping the selected segment
                    if event.key == Keyboard.u && sel_ok
                        _unmark_bad!(obj, vmarker1[], vmarker2[])
                        _redraw!()
                    end

                    event.key == Keyboard.s && (snap = !snap)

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

                if event.key == Keyboard.home
                    seg_pos[] = 0
                    update_ax2 = true
                end
                if event.key == Keyboard._end
                    seg_pos[] = ceil(Int64, t[end] - seg_len)
                    update_ax2 = true
                end
                if event.key == Keyboard.left && seg_pos[] > 0
                    seg_pos[] -= 1
                    update_ax2 = true
                end
                # together with the plain arrow (1 s): back by the segment length
                if ispressed(fig, Keyboard.left_shift & Keyboard.left)
                    seg_pos[] = max(seg_pos[] - (seg_len - 1), 0)
                    update_ax2 = true
                end
                if event.key == Keyboard.right && seg_pos[] < t[end] - seg_len
                    seg_pos[] += 1
                    update_ax2 = true
                end
                if ispressed(fig, Keyboard.left_shift & Keyboard.right) &&
                   seg_pos[] <= t[end] - seg_len - (seg_len - 1)
                    seg_pos[] += (seg_len - 1)
                    update_ax2 = true
                end

                update_ax2 &&
                    (ax1.limits[] = ((seg_pos[], seg_pos[] + seg_len), ax1.limits[][2]))
                update_ax3 &&
                    (ax1.limits[] = (ax1.limits[][1], (ch1[] - 0.5, ch1[] + nch[] - 0.5)))
            end
        end

        type === :normal && colsize!(fig.layout, 2, GLMakie.Fixed(20))
        rowsize!(fig.layout, 2, GLMakie.Fixed(20))

        _show_maximized(fig)
    end

    return gui ? nothing : fig
end

"""
    plot_cont(r; <keyword arguments>)

Plot a signal in real time, during its recording.

The channels are drawn as in the plot of a continuous signal: one row for each channel, common scale for the channels of the same type (updated automatically), last values on the right side. The segment of `l` seconds is filled from left to right, then the next one is shown. The markers of the recording are drawn too.

Keys: `Alt` + `↑` / `↓`: amplitude, `↑` / `↓`: scroll the channels, `Page Up` / `Page Down`: more or fewer channels.

Closing the window does not stop the recording. The window is not updated during a test: check the signal before it.

# Arguments

- `r::NeuroAnalyzer.RECORDER`: recording started with `recorder()`
- `ch::Union{String, Vector{String}, Regex}="all"`: label(s) or type of the channels
- `l::Real=10`: length of the displayed segment in seconds, at most $_REC_BUFFER
- `xlabel::String="default"`: x-axis label
- `ylabel::String="default"`: y-axis label
- `title::String="default"`: plot title
- `markers::Bool=true`: draw markers
- `marker_color::Symbol=:value`: colors of the marker lines: `:value` (a color for each marker value; if there are more than 6 values, the less frequent ones are black), `:type` (for each marker type) or `:none` (black)
- `scale::Bool=true`: draw scale reference
- `group_ch::Bool=true`: group channels by type
- `n_channels::Int64=20`: maximum number of visible channels
- `gui::Bool=true`: show the window until it is closed or 2 s after the end of the recording; `false`: return the plot of the last segment

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true`

# See also

`plot_ep()`, `plot()`
"""
function plot_cont(
    r::NA.RECORDER;
    ch::Union{String, Vector{String}, Regex} = "all",
    l::Real = 10,
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    markers::Bool = true,
    marker_color::Symbol = :value,
    scale::Bool = true,
    group_ch::Bool = true,
    n_channels::Int64 = 20,
    gui::Bool = true,
)::Union{Nothing, GLMakie.Figure}
    w = _rec_window(
        r;
        ch, l, xlabel, ylabel, title, markers, marker_color, scale, group_ch, n_channels,
    )
    gui || return w.fig
    _rec_show(r, w, "NeuroRecorder: plot_cont()")
    return nothing
end

# channels of a recording: labels, a type or "all"
function _live_channels(
    r::RECORDER,
    ch::Union{String, Vector{String}, Regex},
)::Vector{Int64}
    idx = if ch isa Regex
        findall(x -> occursin(ch, x), r.label)
    elseif ch == "all"
        collect(eachindex(r.label))
    elseif ch isa String && !(ch in r.label)
        findall(==(lowercase(ch)), r.type)
    else
        names = ch isa String ? [ch] : ch
        for x in names
            x in r.label || throw(ArgumentError("Channel \"$x\" does not exist."))
        end
        Int64[findfirst(==(x), r.label) for x in names]
    end
    isempty(idx) && throw(ArgumentError("No channels selected."))
    return idx
end

# lowest scale of a row: the noise of a flat signal is not magnified
const _LIVE_SCALE_MIN = Dict("eda" => 0.5, "accel" => 1.0)
# largest number of points drawn for a channel (about 2 per pixel)
const _LIVE_POINTS = 4000

# points of one row: samples `t`, `y`; if there are too many, the lowest and the highest value of each
# `step` samples, so that short peaks are not lost. A NaN point separates the rows
function _live_points!(
    pts::Vector{GLMakie.Point2f},
    t::AbstractVector{<:Real},
    y::AbstractVector{<:Real},
    step::Int64,
)::Nothing
    if step == 1
        for i in eachindex(t, y)
            push!(pts, GLMakie.Point2f(t[i], y[i]))
        end
    else
        for i0 = firstindex(y):step:lastindex(y)
            i1 = min(i0 + step - 1, lastindex(y))
            lo = hi = i0
            for i = i0:i1
                y[i] < y[lo] && (lo = i)
                y[i] > y[hi] && (hi = i)
            end
            a, b = minmax(lo, hi)
            push!(pts, GLMakie.Point2f(t[a], y[a]), GLMakie.Point2f(t[b], y[b]))
        end
    end
    push!(pts, GLMakie.Point2f(NaN, NaN))
    return nothing
end

# plot of a recording in the position `pos` of the figure; `refresh!()` draws the new samples
function _plot_live!(
    fig::GLMakie.Figure,
    pos,
    r::RECORDER;
    ch::Union{String, Vector{String}, Regex} = "all",
    l::Real = 10,
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    markers::Bool = true,
    marker_color::Symbol = :value,
    scale::Bool = true,
    group_ch::Bool = true,
    n_channels::Int64 = 20,
)::NamedTuple
    # validate
    l_max = size(r.buffer, 2) / r.fs
    0 < l <= l_max ||
        throw(ArgumentError("l must be > 0 and ≤ $(round(l_max; digits = 2))."))
    n_channels >= 1 || throw(ArgumentError("n_channels must be ≥ 1."))
    ch_idx = _live_channels(r, ch)
    group_ch && (ch_idx = ch_idx[_sort_channels(r.type[ch_idx])])
    ch_n = length(ch_idx)
    ctypes = r.type[ch_idx]
    cunits = r.unit[ch_idx]
    ctypes_uni = unique(ctypes)
    ctypes_uni_pos = zeros(Int64, ch_n)
    ctypes_uni_pos[[findfirst(==(c), ctypes) for c in ctypes_uni]] .= 1
    xl, yl, tt = _set_defaults(xlabel, ylabel, title, "Time [s]", "", "")

    # samples in the segment
    n_seg = max(2, round(Int64, l * r.fs))
    step = n_seg <= _LIVE_POINTS ? 1 : cld(2 * n_seg, _LIVE_POINTS)

    ax = GLMakie.Axis(
        pos;
        xlabel = xl,
        ylabel = yl,
        title = markers ? "" : tt,
        _TIME_AXIS_KWARGS...,
        yticks = (1:ch_n, r.label[ch_idx]),
        _AXIS_LOCK_KWARGS...,
        yticklabelspace = 100.0,
    )
    _style_axis!(ax)
    # last values: labels of an empty axis
    ax_v = GLMakie.Axis(
        pos;
        yaxisposition = :right,
        yticks = (1:ch_n, fill("", ch_n)),
        yticklabelspace = 90.0,
        yticklabelsize = 12,
        yticksvisible = false,
        xgridvisible = false,
        ygridvisible = false,
        backgroundcolor = :transparent,
        _AXIS_LOCK_KWARGS...,
    )
    GLMakie.hidexdecorations!(ax_v)
    GLMakie.hidespines!(ax_v)

    ch1 = Ref(1)
    nch = Ref(min(n_channels, ch_n))
    function show_channels!()
        for a in (ax, ax_v)
            # reversed: the first channel at the top
            GLMakie.ylims!(a, ch1[] + nch[] - 0.5, ch1[] - 0.5)
        end
        return nothing
    end
    show_channels!()
    GLMakie.xlims!(ax, 0, l)
    # labels of the markers above the plot
    ax_m = markers ? _top_axis!(ax, pos; xlim = (0, l), title = tt) : nothing

    # one line for all channels: only one plot has to be updated
    points = Observable(GLMakie.Point2f[])
    GLMakie.lines!(ax, points; color = :black, linewidth = _SIGNAL_LINEWIDTH)
    gain = Observable(1.0)
    # center of each channel, scale (one row) of each channel and of each type
    c = fill(NaN, ch_n)
    d = ones(ch_n)
    rows = Observable(Tuple{Int64, Float64, String}[])
    t_seg = Observable(0.0) # start of the segment
    if scale
        bars = GLMakie.@lift(
            [GLMakie.Rect2f($t_seg, x[1] - 0.49, l / 1000, 0.98) for x in $rows]
        )
        GLMakie.poly!(ax, bars; color = :red, strokecolor = :red, strokewidth = 2)
        _scale_labels!(fig, ax, rows, gain, length(ctypes_uni))
    end
    m_plt = Ref{Any}(nothing) # lines of the markers
    m_space = Ref(0.0) # height of their labels
    value_colors = Dict{String, GLMakie.RGBAf}()
    markers && _check_var(marker_color, [:value, :type, :none], "marker_color")

    # scale and center of the channels from the displayed samples; changed only if they no longer fit,
    # so that the traces do not move all the time
    function rescale!(x::AbstractMatrix, force::Bool)
        changed = false
        rs = Float64[]
        st = [_plot_stats(@view(x[i, :])) for i = 1:ch_n]
        for ct in ctypes_uni
            idx = findall(==(ct), ctypes)
            lo = get(_LIVE_SCALE_MIN, ct, 0.0)
            is_each = ct in _PLOT_SCALE_EACH
            for i in (is_each ? [[j] for j in idx] : [idx])
                sc = max(_plot_scale(st[i]), lo)
                if force || isnan(c[i[1]]) || sc > d[i[1]] || sc < d[i[1]] / 3
                    d[i] .= round(sc; sigdigits = 2)
                    changed = true
                end
            end
            push!(rs, is_each ? NaN : d[idx[1]])
        end
        for i = 1:ch_n
            m = _plot_center(st[i])
            (force || isnan(c[i]) || abs(m - c[i]) > d[i] / 5) && (c[i] = m)
        end
        changed &&
            (rows[] = _scale_rows(:normal, rs, ctypes_uni_pos, ctypes, ctypes_uni, cunits))
        return nothing
    end

    last = (
        n = Ref(-1),
        seg = Ref(-1),
        gain = Ref(NaN),
        scale = Ref(0.0),
        values = Ref(0.0),
        markers = Ref(-1),
    )
    function refresh!()
        n = @atomic r.n
        n > 0 || return nothing
        n == last.n[] && gain[] == last.gain[] && length(r.markers) == last.markers[] &&
            return nothing
        seg = (n - 1) ÷ n_seg
        i0 = seg * n_seg + 1
        # copy: the acquisition does not wait until the plot is ready
        x, ta, mrk = Base.@lock r.lock begin
            k = mod1.(i0:n, size(r.buffer, 2))
            r.buffer[ch_idx .+ 1, k], r.buffer[1, k],
            (length(r.markers) != last.markers[] || seg != last.seg[]) ?
            copy(r.markers) : nothing
        end
        t = ((i0:n) .- 1) ./ r.fs
        now = time()
        new_seg = seg != last.seg[]
        if new_seg
            t_seg[] = t[1]
            GLMakie.xlims!(ax, t[1], t[1] + n_seg / r.fs)
        end
        # the first samples of a segment do not show the amplitude of the signal yet
        if last.n[] < 0 || now - last.scale[] > 1 && (length(t) > r.fs || seg == 0)
            rescale!(x, last.n[] < 0)
            last.scale[] = now
        end
        pts = sizehint!(
            GLMakie.Point2f[],
            ch_n * (min(length(t), 2 * cld(length(t), step)) + 1),
        )
        for i = 1:ch_n
            # all channels are drawn also while some of them are not visible: they can be scrolled
            _live_points!(
                pts,
                t,
                [i - gain[] * (v - c[i]) / d[i] for v in @view(x[i, :])],
                step,
            )
        end
        points[] = pts
        if now - last.values[] > 0.25 || (@atomic r.phase) != _REC_RECORDING
            ax_v.yticks = (
                1:ch_n,
                [
                    rstrip(string(round(x[i, end]; sigdigits = 4)) * " " * cunits[i])
                    for i = 1:ch_n
                ],
            )
            last.values[] = now
        end
        if markers && !isnothing(mrk)
            idx = findall(m -> m.time >= ta[1] - 1 / r.fs && m.time <= ta[end] + 1, mrk)
            xm = [t[clamp(searchsortedfirst(ta, mrk[i].time), 1, length(t))] for i in idx]
            m_type, m_value = getfield.(mrk[idx], :type), getfield.(mrk[idx], :value)
            col = _marker_colors!(value_colors, m_type, m_value, marker_color)
            isnothing(m_plt[]) || (delete!(ax, m_plt[]); m_plt[] = nothing)
            isempty(idx) || (
                m_plt[] = GLMakie.vlines!(
                    ax, xm; linestyle = :dash, linewidth = _MARKER_LINEWIDTH,
                    color = col,
                )
            )
            lbl = _marker_labels(m_type, m_value)
            m_space[] = max(m_space[], _marker_label_space(lbl))
            ticks = _marker_ticks(xm, lbl, n_seg / r.fs)
            for (k, v) in pairs(_marker_axis_kwargs(ticks, m_space[]))
                setproperty!(ax_m, k, v)
            end
            last.markers[] = length(mrk)
        end
        last.n[] = n
        last.seg[] = seg
        last.gain[] = gain[]
        return nothing
    end

    GLMakie.on(GLMakie.events(fig).keyboardbutton) do e
        K = GLMakie.Keyboard
        e.action in (K.press, K.repeat) || return nothing
        alt = GLMakie.ispressed(fig, K.left_alt) || GLMakie.ispressed(fig, K.right_alt)
        if alt
            e.key == K.up && (gain[] *= 1.25)
            e.key == K.down && (gain[] /= 1.25)
            return nothing
        end
        if e.key == K.down
            ch1[] = min(ch1[] + 1, ch_n - nch[] + 1)
        elseif e.key == K.up
            ch1[] = max(ch1[] - 1, 1)
        elseif e.key == K.page_up
            nch[] = min(nch[] + 1, ch_n)
            ch1[] = min(ch1[], ch_n - nch[] + 1)
        elseif e.key == K.page_down
            nch[] = max(nch[] - 1, 1)
        else
            return nothing
        end
        show_channels!()
        return nothing
    end

    return (; ax, points, gain, refresh!)
end
