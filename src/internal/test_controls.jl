# controls of NeuroTester operated with the mouse (see test_controls!())

# colors: box and text of a normal, hovered, selected and disabled control
const _TEST_CONTROL_COLORS = (
    normal   = (GLMakie.RGBf(0.92, 0.92, 0.92), GLMakie.RGBf(0, 0, 0)),
    hovered  = (GLMakie.RGBf(0.82, 0.87, 0.95), GLMakie.RGBf(0, 0, 0)),
    selected = (GLMakie.RGBf(0.20, 0.42, 0.72), GLMakie.RGBf(1, 1, 1)),
    disabled = (GLMakie.RGBf(0.92, 0.92, 0.92), GLMakie.RGBf(0.65, 0.65, 0.65)),
)

# create the plots of a control (hidden); `boxes`: positions of the options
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
)::TESTCONTROL
    _test_check_open(w)
    font_size > 0 || throw(ArgumentError("font_size must be > 0."))
    plots = GLMakie.AbstractPlot[]
    for (o, b) in zip(options, boxes)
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
            text = o,
            fontsize = font_size,
            color = _TEST_CONTROL_COLORS.normal[2],
            align = (:center, :center),
            justification = :center,
            visible = false,
        )
        # above the stimuli
        GLMakie.translate!(p, 0, 0, 1000)
        GLMakie.translate!(t, 0, 0, 1001)
        push!(plots, p, t)
    end
    c = TESTCONTROL(type, label, options, boxes, plots, selected, enabled, 0, f)
    _test_control_color!(c)
    return c
end

# colors of the boxes for the current state
function _test_control_color!(c::TESTCONTROL)::Nothing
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
