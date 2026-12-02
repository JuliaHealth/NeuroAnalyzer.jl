# TO DO:

# types by colors
# add marker start : end
# time format (SS:MS HH:MM:SS)
# change scaling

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
- `markers::Bool`: if `true`, draw markers if available
- `scale::Bool=true`: if `true`, draw scale reference
- `group_ch::Bool=true`: if `true`, group channels by type (e.g. EEG, EOG, ECG)
- `type::Symbol=:normal`: plot type:
    - `:normal`: standard multi-channel plot
    - `:butterfly`: butterfly plot showing all channels overlaid
- `avg::Bool=false`: if `true`, plot averaged channel in butterfly plot
- `ci95::Bool=false`: if `true`, plot mean and ±95% confidence interval of averaged channels in butterfly plot
- `n_channels::Int64=20`: maximum number of visible channels
- `res::Int64=1`: resampling factor (draw every `res`-nth sample)
- `snap::Bool=true`: if `true`, snap to grid when placing markers
- `gui::Bool=true`: if `true`, keep window open and interactive
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, bad channels are not used for the averages and 95% CIs of butterfly plots; all selected channels are shown (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true` (the figure is shown in the interactive window)
"""
function plot_cont(
    obj::NeuroAnalyzer.NEURO;
    ch::Union{String, Vector{String}, Regex} = "all",
    seg::Tuple{Real, Real} = (0, 10),
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    mono::Bool = false,
    markers::Bool = true,
    scale::Bool = true,
    group_ch::Bool = true,
    type::Symbol = :normal,
    avg::Bool = true,
    ci95::Bool = false,
    n_channels::Int64 = 20,
    res::Int64 = 1,
    snap::Bool = true,
    gui::Bool = true,
    exclude_bad_channels::Bool = NeuroAnalyzer.exclude_bad_channels,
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
    xl, yl, tt = _set_defaults(xlabel, ylabel, title, "Time [s]", "", "")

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
    local t, s, y_off, r, markers_pos, markers_id, markers_desc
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
            markers_pos  = obj.markers[!, :start]
            markers_id   = obj.markers[!, :type]
            markers_desc = obj.markers[!, :value]
        end
        return nothing
    end
    _prepare_data!()

    # y-axis labels colors
    if type === :normal
        ytc = [bad_ch[][c] ? :lightgray : :black for c in ch_idx]
    else
        ytc = repeat([:black], ch_n)
    end

    # prepare plot
    plot_size = if gui
        type === :normal ? (1250, 700) : (1200, 700)
    else
        (1200, 650)
    end
    GLMakie.activate!(; title = "plot_cont()")
    fig = GLMakie.Figure(; size = plot_size, figure_padding = (10, 20, 10, 10))

    # create axis with customizable properties
    ax1 = GLMakie.Axis(
        fig[1, 1];
        # the time bar below (GUI) shows the x-axis label
        xlabel = gui ? "" : xl,
        ylabel = yl,
        title = tt,
        _TIME_AXIS_KWARGS...,
        yticks = (1:ch_n, clabels),
        # TO DO: yticklabelcolor = ytc
        xautolimitmargin = (0, 0),
        yautolimitmargin = (0, 0),
        _AXIS_LOCK_KWARGS...,
        yticklabelspace = let ml = maximum(length, clabels)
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
            xticks = LinearTicks(25),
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

    # draw signal-dependent elements; called again after the signal is modified
    function _draw!()
        foreach(off, draw_listeners)
        empty!(draw_listeners)
        # bad segments (markers of type "BAD"): shaded over all rows (marker of all channels)
        # or over the rows of their channels
        bad_rects = GLMakie.Rect2f[]
        bad_spans = GLMakie.Rect2f[]
        clbl_all = labels(obj)
        for m in eachrow(obj.markers)
            m[:type] == "BAD" || continue
            x0 = Float32(m[:start])
            w = Float32(max(m[:length], 1 / sr(obj)))
            push!(bad_spans, GLMakie.Rect2f(x0, 0, w, 1))
            if isempty(m[:channel])
                push!(bad_rects, GLMakie.Rect2f(x0, 0.5, w, ch_n))
            else
                rows = Int64[]
                for l in m[:channel]
                    c = findfirst(==(l), clbl_all)
                    isnothing(c) && continue
                    row = if type === :normal
                        findfirst(==(c), ch_idx)
                    else
                        findfirst(==(obj.header.recording[:channel_type][c]), ctypes_uni)
                    end
                    isnothing(row) || push!(rows, row)
                end
                for row in unique(rows)
                    push!(bad_rects, GLMakie.Rect2f(x0, row - 0.5, w, 1))
                end
            end
        end
        isempty(bad_rects) ||
            GLMakie.poly!(ax1, bad_rects; color = (:red, 0.15), strokewidth = 0)
        # draw channels
        if type === :normal
            for idx = 1:ch_n
                line_color = _draw_lift(bad_ch, sel_ch) do b, sc
                    return ch_idx[idx] in sc ? :blue : (b[ch_idx[idx]] ? :lightgray : :black)
                end
                y = _draw_lift(g -> y_off[idx] .+ g .* s[idx, :], gain)
                GLMakie.lines!(ax1, t, y; linewidth = 1.5, color = line_color)
            end

        elseif type === :butterfly
            if ci95
                for idx in eachindex(ctypes_uni)
                    msci95_data = NeuroAnalyzer._msci95(s[_avg_rows(idx), :])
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
        # TO DO: place scale values on the left side, below channel label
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
                        l_pos = _draw_lift(seg_pos) do sp
                            return (sp + sb_w, idx1 + 0.49)
                        end
                        GLMakie.poly!(
                            ax1,
                            s_rectangle;
                            color = :red,
                            strokecolor = :red,
                            strokewidth = 2,
                        )
                        # amplitude of one row at the current gain
                        r_k = r[idx2]
                        GLMakie.text!(
                            ax1, l_pos;
                            markerspace = :pixel,
                            text        = _draw_lift(
                            g -> string(round(r_k / g; sigdigits = 3)) * " " * cunits[idx1],
                            gain
    ),
                            fontsize    = 10,
                            color       = :red,
                            align       = (:left, :bottom),
                            offset      = (5, 0),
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
                    l_pos = _draw_lift(seg_pos) do sp
                        return (sp, idx + 0.5)
                    end
                    GLMakie.poly!(
                        ax1,
                        s_rectangle;
                        color = :red,
                        strokecolor = :red,
                        strokewidth = 2,
                    )
                    u_k = cunits[ctypes .== ctypes_uni[idx]][1]
                    GLMakie.text!(
                        ax1, l_pos;
                        text        = _draw_lift(
                        g -> string(round(r[idx] / g; sigdigits = 3)) * " " * u_k,
                        gain
    ),
                        markerspace = :pixel,
                        fontsize    = 10,
                        color       = :red,
                        align       = (:left, :bottom),
                        offset      = (5, 0),
                    )
                end
            end
        end

        # draw event markers
        if markers
            GLMakie.vlines!(
                ax1,
                markers_pos;
                linestyle = :dash,
                linewidth = 1,
                color = :black,
            )
            for idx in eachindex(markers_pos)
                markers_ypos = _draw_lift(ch1, nch) do v1, v2
                    return (markers_pos[idx], v1 + (v2 - 1) + 0.5)
                end
                GLMakie.textlabel!(
                    ax1, markers_ypos;
                    text = "$(markers_id[idx]) / $(markers_desc[idx])",
                    text_align = (:left, :center),
                    fontsize = 8,
                    cornerradius = 0,
                    cornervertices = 2,
                    padding = 2,
                    strokewidth = 1,
                    offset = (0, 5),
                    text_rotation = pi / 2,
                )
            end
        end

        if gui
            GLMakie.xlims!(ax2, t[1], t[end])
            GLMakie.ylims!(ax2, 0, 1)
            isempty(bad_spans) ||
                GLMakie.poly!(ax2, bad_spans; color = (:red, 0.4), strokewidth = 0)
            markers && GLMakie.vlines!(
                ax2,
                markers_pos;
                linestyle = :dash,
                linewidth = 1,
                color = :black,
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
        _draw!()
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
                            channel_info(obj; ch = clabels[round(Int64, ax1_y)])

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
