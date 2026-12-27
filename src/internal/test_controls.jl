# controls of NeuroTester operated with the mouse and the keyboard (see test_controls!())

# colors: box and text of a normal, hovered, selected and disabled control (the marker of a scale: selected)
const _TEST_CONTROL_COLORS = (
    normal   = (GLMakie.RGBf(0.92, 0.92, 0.92), GLMakie.RGBf(0, 0, 0)),
    hovered  = (GLMakie.RGBf(0.82, 0.87, 0.95), GLMakie.RGBf(0, 0, 0)),
    selected = (GLMakie.RGBf(0.20, 0.42, 0.72), GLMakie.RGBf(1, 1, 1)),
    disabled = (GLMakie.RGBf(0.92, 0.92, 0.92), GLMakie.RGBf(0.65, 0.65, 0.65)),
)

# distance beyond the ends of a scale that can be clicked, pixels
const _TEST_SCALE_MARGIN = 10

# can the character be drawn? Makie throws an error if none of its fonts has it (e.g. emoji)
function _test_can_draw(p::GLMakie.AbstractPlot, c::Char)::Bool
    isprint(c) || return false
    try
        GLMakie.Makie.find_font_for_char(c, p.selected_font[])
        return true
    catch
        return false
    end
end

# box with a text in its center (hidden), above the stimuli
function _test_box!(
    w::TESTWINDOW,
    b::GLMakie.Rect2f,
    text::String,
    font_size::Real,
    font::Union{Nothing, String};
    kwargs...,
)::Vector{GLMakie.AbstractPlot}
    p = GLMakie.poly!(
        w.scene,
        b;
        color = _TEST_CONTROL_COLORS.normal[1],
        strokecolor = GLMakie.RGBf(0.4, 0.4, 0.4),
        strokewidth = 1,
        visible = false,
    )
    t = GLMakie.text!(
        w.scene,
        (b.origin .+ b.widths ./ 2)...;
        text = text,
        fontsize = font_size,
        font = something(_test_font(font, pwd(), "font of a control"), :regular),
        color = _TEST_CONTROL_COLORS.normal[2],
        align = (:center, :center),
        justification = :center,
        visible = false,
        kwargs...,
    )
    GLMakie.translate!(p, 0, 0, 1000)
    GLMakie.translate!(t, 0, 0, 1001)
    return GLMakie.AbstractPlot[p, t]
end

# create a button or a list of options (hidden); `boxes`: positions of the options
function _test_control!(
    w::TESTWINDOW,
    f::Function,
    type::Symbol,
    label::String,
    options::Vector{String},
    boxes::Vector{GLMakie.Rect2f},
    selected::Int64,
    enabled::Bool,
    font_size::Real,
    font::Union{Nothing, String},
)::TESTCONTROL
    _test_check_open(w)
    font_size > 0 || throw(ArgumentError("font_size must be > 0."))
    plots = GLMakie.AbstractPlot[]
    for (o, b) in zip(options, boxes)
        append!(plots, _test_box!(w, b, o, font_size, font))
    end
    c = TESTCONTROL(
        type, label, options, boxes, plots, selected, enabled, 0, f, NaN,
        (0.0, 0.0, 0.0), "", 0,
    )
    _test_control_color!(c)
    return c
end

# appearance of the control in its current state
function _test_control_color!(c::TESTCONTROL)::Nothing
    if c.type === :scale
        # without a value there is no marker
        color =
            c.enabled ? _TEST_CONTROL_COLORS.selected[1] : _TEST_CONTROL_COLORS.disabled[2]
        c.plots[2].color = GLMakie.RGBAf(color, isnan(c.value) ? 0 : 1)
        if !isnan(c.value)
            lo, hi, _ = c.range
            b = c.boxes[1]
            x =
                b.origin[1] + _TEST_SCALE_MARGIN +
                (c.value - lo) / (hi - lo) * (b.widths[1] - 2 * _TEST_SCALE_MARGIN)
            GLMakie.translate!(c.plots[2], x, 0, 1001)
        end
        return nothing
    elseif c.type === :input
        box, text = _TEST_CONTROL_COLORS[c.enabled ? :normal : :disabled]
        c.plots[1].color = box
        c.plots[2].color = text
        # the bar: the field receives the typed text
        c.plots[2].text = c.text * (c.selected == 1 && c.enabled ? "|" : "")
        return nothing
    end
    for i in eachindex(c.options)
        box, text =
            i == c.selected && c.enabled ? _TEST_CONTROL_COLORS.selected :
            !c.enabled ? _TEST_CONTROL_COLORS.disabled :
            i == c.hovered ? _TEST_CONTROL_COLORS.hovered : _TEST_CONTROL_COLORS.normal
        c.plots[2 * i - 1].color = box
        c.plots[2 * i].color = text
    end
    return nothing
end

# value of a scale: within its range, rounded to its step
function _test_scale_value(c::TESTCONTROL, v::Float64)::Float64
    lo, hi, step = c.range
    step > 0 && (v = lo + round((v - lo) / step) * step)
    # digits: without e.g. 0.30000000000000004; a scale is not read more exactly than 1/10000
    v = round(v; digits = step > 0 ? 10 : max(0, 4 - floor(Int64, log10(hi - lo))))
    return clamp(v, lo, hi)
end

# value at the position of the cursor
function _test_scale_at(c::TESTCONTROL, x::Float64)::Float64
    b = c.boxes[1]
    p = (x - b.origin[1] - _TEST_SCALE_MARGIN) / (b.widths[1] - 2 * _TEST_SCALE_MARGIN)
    return _test_scale_value(c, c.range[1] + clamp(p, 0, 1) * (c.range[2] - c.range[1]))
end

# response given with the control; "": none
function _test_control_value(c::TESTCONTROL)::String
    c.type === :choice && return c.selected == 0 ? "" : c.options[c.selected]
    c.type === :scale && return isnan(c.value) ? "" : string(c.value)
    return String(strip(c.text))
end

# remove the response
function _test_control_clear!(c::TESTCONTROL)::Nothing
    c.type === :choice && (c.selected = 0)
    c.value = NaN
    c.text = ""
    c.hovered = 0
    return _test_control_color!(c)
end

# option at the point; 0: none
function _test_control_at(c::TESTCONTROL, x::Float64, y::Float64)::Int64
    c.enabled || return 0
    for (i, b) in enumerate(c.boxes)
        all(b.origin .<= (x, y) .<= b.origin .+ b.widths) && return i
    end
    return 0
end

# highlight the option under the cursor
function _test_hover!(controls::Vector{TESTCONTROL}, x::Float64, y::Float64)::Nothing
    for c in controls
        c.type in (:button, :choice) || continue
        i = _test_control_at(c, x, y)
        i == c.hovered && continue
        c.hovered = i
        _test_control_color!(c)
    end
    return nothing
end

# show or hide the cursor; returns whether it was visible
function _test_cursor!(w::TESTWINDOW, show::Bool)::Bool
    w.screen.config.visible || return true
    G = GLMakie.GLFW
    win = GLMakie.to_native(w.screen)
    was = G.GetInputMode(win, G.CURSOR) == G.CURSOR_NORMAL
    was == show || G.SetInputMode(win, G.CURSOR, show ? G.CURSOR_NORMAL : G.CURSOR_HIDDEN)
    return was
end

# state of the controls on the screen
mutable struct _TestReact
    n_clicks::Int64                         # clicks already handled
    dragged::Union{Nothing, TESTCONTROL}    # scale: its marker follows the cursor
    ended::Union{Nothing, TESTCONTROL}      # control that ended the presentation
    time::Float64                           # time of its click or key
end
_TestReact() = _TestReact(0, nothing, nothing, NaN)

# end the presentation if the control is one of `ends`
function _test_end!(
    s::_TestReact,
    c::TESTCONTROL,
    ends::Vector{TESTCONTROL},
    t::Float64,
)::Nothing
    if any(b -> b === c, ends)
        s.ended, s.time, s.dragged = c, t, nothing
    end
    return nothing
end

# change the value of a scale
function _test_slide!(c::TESTCONTROL, v::Float64)::Nothing
    v == c.value && return nothing
    c.value = v
    _test_control_color!(c)
    c.f(v)
    return nothing
end

# text field that receives the typed characters; nothing: there is none
function _test_focus(controls::Vector{TESTCONTROL})::Union{Nothing, TESTCONTROL}
    i = findfirst(c -> c.type === :input && c.enabled && c.selected == 1, controls)
    return isnothing(i) ? nothing : controls[i]
end
function _test_focus!(controls::Vector{TESTCONTROL}, c::TESTCONTROL)::Nothing
    for x in controls
        x.type === :input && x.selected != (x === c) || continue
        x.selected = x === c
        _test_control_color!(x)
    end
    return nothing
end

# react to the mouse and the keyboard, called before each frame; `i`: refreshes since the onset;
# `f(x, y)`: called after a click outside the controls; `ends`: controls that end the presentation
function _test_react!(
    @nospecialize(f::Function),
    w::TESTWINDOW,
    controls::Vector{TESTCONTROL},
    ends::Vector{TESTCONTROL},
    s::_TestReact,
    i::Int64,
)::Nothing
    x, y = _test_mouse(w)
    _test_hover!(controls, x, y)
    if i == 0
        # what was clicked and typed before the controls appeared is ignored
        s.n_clicks = nrow(w.clicks)
        k = findfirst(c -> c.type === :input && c.enabled, controls)
        if !isnothing(k)
            isnothing(_test_focus(controls)) && _test_focus!(controls, controls[k])
            w.typed = Tuple{Char, Float64}[]
        end
    end
    while s.n_clicks < nrow(w.clicks) && isnothing(s.ended)
        s.n_clicks += 1
        k = s.n_clicks
        w.clicks.button[k]::String == "left" || continue
        cx, cy = w.clicks.x[k]::Float64, w.clicks.y[k]::Float64
        j = findfirst(c -> _test_control_at(c, cx, cy) > 0, controls)
        if isnothing(j)
            # not on a disabled control
            any(c -> any(b -> GLMakie.Point2f(cx, cy) in b, c.boxes), controls) || f(cx, cy)
            continue
        end
        c = controls[j]
        if c.type === :button
            w.clicks.control[k] = c.label
            c.f()
        elseif c.type === :choice
            o = _test_control_at(c, cx, cy)
            w.clicks.control[k] = "$(c.label): $(c.options[o])"
            if o != c.selected
                c.selected = o
                _test_control_color!(c)
                c.f(o)
            end
        elseif c.type === :scale
            v = _test_scale_at(c, cx)
            w.clicks.control[k] = "$(c.label): $v"
            _test_slide!(c, v)
            s.dragged = c
        else
            w.clicks.control[k] = c.label
            _test_focus!(controls, c)
            continue # ended by enter
        end
        _test_end!(s, c, ends, w.clicks.time[k]::Float64)
    end
    if !isnothing(s.dragged)
        if any(h -> h[1] == "mouse_left", w.held)
            _test_slide!(s.dragged, _test_scale_at(s.dragged, x))
        else
            s.dragged = nothing
        end
    end

    isnothing(w.typed) && return nothing
    c = _test_focus(controls)
    if !isnothing(c)
        old = c.text
        for (a, t) in w.typed
            isnothing(s.ended) || break
            if a == '\r'
                c.text == old || _test_control_color!(c)
                old = c.text
                c.f(c.text)
                _test_end!(s, c, ends, t)
            elseif a == '\b'
                c.text = chop(c.text)
            elseif length(c.text) < c.max_length && _test_can_draw(c.plots[2], a)
                c.text *= a
            end
        end
        c.text == old || _test_control_color!(c)
    end
    empty!(w.typed)
    return nothing
end
