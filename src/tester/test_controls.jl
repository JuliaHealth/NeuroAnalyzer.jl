export test_click
export test_button!
export test_choice!
export test_scale!
export test_input!
export test_enable!
export test_select!
export test_controls!

"""
    test_click(w; <keyword arguments>)

First click of the mouse in a period of time. For the mouse as a response key (without the position) use the names `"mouse_left"`, `"mouse_right"` and `"mouse_middle"` in `test_response()`, `test_show!()` and in experiment files.

# Arguments

- `w::NeuroAnalyzer.TESTWINDOW`: open the window with `cursor = true` to show the cursor
- `button::String="left"`: `"left"`, `"right"` or `"middle"`; `"any"`: any button
- `area::Union{Nothing, NTuple{4, Real}}=nothing`: only clicks in a rectangle: `(x, y, width, height)`, `x` and `y`: its center, in pixels from the center of the window
- `from::Real=0`: start of the period (e.g. the onset returned by `test_show!()`), seconds from the opening of the window
- `to::Real=Inf`: end of the period

# Returns

- `r::Union{Nothing, @NamedTuple{button::String, x::Float64, y::Float64, rt::Float64}}`: button, position in pixels from the center of the window, and time from `from` in seconds; `nothing` if there was no click

# See also

`test_response()`, `test_responses()`

# Examples

```julia
t = test_show!(w, target; duration = 3, end_keys = ["mouse_left"])
r = test_click(w; from = t)
```
"""
function test_click(
    w::NA.TESTWINDOW;
    button::String = "left",
    area::Union{Nothing, NTuple{4, Real}} = nothing,
    from::Real = 0,
    to::Real = Inf,
)::Union{Nothing, @NamedTuple{button::String, x::Float64, y::Float64, rt::Float64}}
    button in ("left", "right", "middle", "any") ||
        throw(ArgumentError("button must be left, right, middle or any."))
    isnothing(area) ||
        all(area[3:4] .> 0) ||
        throw(ArgumentError("width and height of the area must be > 0."))
    for r in eachrow(w.clicks)
        from <= r.time < to || continue
        button == "any" || r.button == button || continue
        isnothing(area) ||
            abs(r.x - area[1]) <= area[3] / 2 && abs(r.y - area[2]) <= area[4] / 2 ||
            continue
        return (button = r.button, x = r.x, y = r.y, rt = r.time - from)
    end
    return nothing
end

"""
    test_button!(w, label; <keyword arguments>)
    test_button!(f, w, label; <keyword arguments>)

Create a button, hidden, to be shown with `test_controls!()`.

# Arguments

- `f::Function`: function called when the button is clicked, `f()`; it is called between two frames, so it should be fast
- `w::NeuroAnalyzer.TESTWINDOW`
- `label::String`: text of the button, also its name in the log
- `position::NTuple{2, Real}=(0, 0)`: center of the button in pixels from the center of the window
- `size::NTuple{2, Real}=(160, 40)`: width and height in pixels
- `font_size::Real=20`: size of the text in pixels
- `font::Union{Nothing, String}=nothing`: name of a font installed in the system or a font file; `nothing`: the default font
- `enabled::Bool=true`: see `test_enable!()`

# Returns

- `c::NeuroAnalyzer.TESTCONTROL`

# See also

`test_choice!()`, `test_input!()`, `test_scale!()`, `test_controls!()`

# Examples

```julia
w = test_window()
b = test_button!(w, "Next"; position = (0, -200)) do c
    println("clicked")
end
test_controls!(w, b; end_buttons = b)
```
"""
function test_button!(
    f::Function,
    w::NA.TESTWINDOW,
    label::String;
    position::NTuple{2, Real} = (0, 0),
    size::NTuple{2, Real} = (160, 40),
    font_size::Real = 20,
    font::Union{Nothing, String} = nothing,
    enabled::Bool = true,
)::NA.TESTCONTROL
    all(size .> 0) || throw(ArgumentError("size must be > 0."))
    box = GLMakie.Rect2f(position .- size ./ 2, size)
    return _test_control!(w, f, :button, label, [label], [box], 0, enabled, font_size, font)
end

test_button!(
    w::NA.TESTWINDOW,
    label::String;
    kwargs...,
)::NA.TESTCONTROL = test_button!(Returns(nothing), w, label; kwargs...)

"""
    test_choice!(w, options; <keyword arguments>)
    test_choice!(f, w, options; <keyword arguments>)

Create a list of options, one of which is selected (e.g. a setting or a rating scale), hidden, to be shown with `test_controls!()`. The number of the selected option is in the field `selected`.

# Arguments

- `f::Function`: function called when another option is selected, `f(i)`, where `i` is its number; it is called between two frames, so it should be fast
- `w::NeuroAnalyzer.TESTWINDOW`
- `options::Vector{String}`: texts of the options
- `label::String="choice"`: name in the log
- `selected::Int64=1`: number of the option selected at the start; 0: none
- `position::NTuple{2, Real}=(0, 0)`: center of the whole list in pixels from the center of the window
- `size::NTuple{2, Real}=(100, 40)`: width and height of one option in pixels
- `columns::Int64=length(options)`: number of options in a row; 1: vertical list
- `gap::Real=4`: distance between the options in pixels
- `font_size::Real=20`: size of the text in pixels
- `font::Union{Nothing, String}=nothing`: name of a font installed in the system or a font file; `nothing`: the default font
- `enabled::Bool=true`: see `test_enable!()`

# Returns

- `c::NeuroAnalyzer.TESTCONTROL`

# See also

`test_button!()`, `test_input!()`, `test_scale!()`, `test_controls!()`

# Examples

```julia
w = test_window()
sex = test_choice!(w, ["female", "male", "other"]; position = (0, 100))
ok = test_button!(w, "OK"; position = (0, -100))
test_controls!(w, [sex, ok]; end_buttons = ok)
sex.value
```
"""
function test_choice!(
    f::Function,
    w::NA.TESTWINDOW,
    options::Vector{String};
    label::String = "choice",
    selected::Int64 = 1,
    position::NTuple{2, Real} = (0, 0),
    size::NTuple{2, Real} = (100, 40),
    columns::Int64 = length(options),
    gap::Real = 4,
    font_size::Real = 20,
    font::Union{Nothing, String} = nothing,
    enabled::Bool = true,
)::NA.TESTCONTROL
    n = length(options)
    n >= 2 || throw(ArgumentError("At least 2 options are required."))
    0 <= selected <= n || throw(ArgumentError("selected must be 0 to $n."))
    1 <= columns <= n || throw(ArgumentError("columns must be 1 to $n."))
    all(size .> 0) || throw(ArgumentError("size must be > 0."))
    gap >= 0 || throw(ArgumentError("gap must be ≥ 0."))
    step = size .+ gap
    whole = (columns, cld(n, columns)) .* step .- gap
    # rows from the top
    x0, y0 = position[1] - whole[1] / 2, position[2] + whole[2] / 2 - size[2]
    boxes = map(1:n) do i
        row, col = divrem(i - 1, columns)
        return GLMakie.Rect2f((x0 + col * step[1], y0 - row * step[2]), size)
    end
    return _test_control!(
        w, f, :choice, label, copy(options), boxes, selected, enabled, font_size, font,
    )
end

test_choice!(
    w::NA.TESTWINDOW,
    options::Vector{String};
    kwargs...,
)::NA.TESTCONTROL = test_choice!(Returns(nothing), w, options; kwargs...)

"""
    test_scale!(w; <keyword arguments>)
    test_scale!(f, w; <keyword arguments>)

Create a rating scale operated with the mouse, e.g. a visual analogue scale (VAS), hidden, to be shown with `test_controls!()`. Its marker appears at the first click (so that its initial position does not influence the rating) and can be moved by dragging. The value is in the field `value` (`NaN`: none).

For a scale with separate options (e.g. a Likert scale) use `test_choice!()`.

# Arguments

- `f::Function`: function called when the value is changed, `f(value)`; it is called between two frames, so it should be fast
- `w::NeuroAnalyzer.TESTWINDOW`
- `label::String="scale"`: name in the log
- `range::NTuple{2, Real}=(0, 100)`: values of the left and right end
- `step::Real=0`: the value is rounded to a multiple of `step` from the left end; 0: not rounded
- `labels::Vector{String}=String[]`: texts below the scale, at equal distances from its left to its right end (at least 2)
- `value::Union{Nothing, Real}=nothing`: value at the start; `nothing`: none
- `position::NTuple{2, Real}=(0, 0)`: center of the line in pixels from the center of the window
- `size::NTuple{2, Real}=(600, 40)`: length of the line and height of the marker in pixels
- `font_size::Real=20`: size of the texts in pixels
- `font::Union{Nothing, String}=nothing`: name of a font installed in the system or a font file; `nothing`: the default font
- `color::Union{String, Symbol, GLMakie.Colorant}=:white`: color of the line and texts
- `enabled::Bool=true`: see `test_enable!()`

# Returns

- `c::NeuroAnalyzer.TESTCONTROL`

# See also

`test_button!()`, `test_choice!()`, `test_input!()`, `test_controls!()`

# Examples

```julia
pain = test_scale!(w; label = "pain", labels = ["no pain", "worst pain"])
ok = test_button!(w, "OK"; position = (0, -150))
test_controls!(w, pain, ok; end_buttons = ok)
pain.value
```
"""
function test_scale!(
    f::Function,
    w::NA.TESTWINDOW;
    label::String = "scale",
    range::NTuple{2, Real} = (0, 100),
    step::Real = 0,
    labels::Vector{String} = String[],
    value::Union{Nothing, Real} = nothing,
    position::NTuple{2, Real} = (0, 0),
    size::NTuple{2, Real} = (600, 40),
    font_size::Real = 20,
    font::Union{Nothing, String} = nothing,
    color::Union{String, Symbol, GLMakie.Colorant} = :white,
    enabled::Bool = true,
)::NA.TESTCONTROL
    _test_check_open(w)
    all(isfinite, range) && range[1] < range[2] ||
        throw(ArgumentError("range must be (lowest, highest)."))
    0 <= step <= range[2] - range[1] ||
        throw(ArgumentError("step must be 0 to $(range[2] - range[1])."))
    length(labels) == 1 && throw(ArgumentError("At least 2 labels are required."))
    isnothing(value) || range[1] <= value <= range[2] ||
        throw(ArgumentError("value must be $(range[1]) to $(range[2])."))
    all(size .> 0) || throw(ArgumentError("size must be > 0."))
    font_size > 0 || throw(ArgumentError("font_size must be > 0."))

    x0, y0 = position .- size ./ 2
    x1, y1 = position .+ size ./ 2
    y = position[2]
    line = GLMakie.linesegments!(
        w.scene,
        GLMakie.Point2f[(x0, y), (x1, y), (x0, y0), (x0, y1), (x1, y0), (x1, y1)];
        color = color,
        linewidth = 2,
        visible = false,
    )
    # moved to the value
    d = max(2, size[2] / 10)
    marker = GLMakie.poly!(
        w.scene,
        GLMakie.Rect2f(-d, y0, 2 * d, size[2]);
        color = GLMakie.RGBAf(0, 0, 0, 0),
        visible = false,
    )
    texts = map(enumerate(labels)) do (i, l)
        return GLMakie.text!(
            w.scene,
            x0 + (i - 1) / (length(labels) - 1) * size[1],
            y0 - font_size / 2;
            text = l,
            fontsize = font_size,
            font = something(_test_font(font, pwd(), "test_scale!()"), :regular),
            color = color,
            align = (:center, :top),
            justification = :center,
            visible = false,
        )
    end
    plots = GLMakie.AbstractPlot[line, marker, texts...]
    foreach(p -> GLMakie.translate!(p, 0, 0, 1000), plots)
    m = _TEST_SCALE_MARGIN
    c = TESTCONTROL(
        :scale, label, copy(labels),
        [GLMakie.Rect2f(x0 - m, y0, size[1] + 2 * m, size[2])],
        plots, 0, enabled, 0, f, NaN, Float64.((range..., step)), "", 0,
    )
    isnothing(value) || (c.value = _test_scale_value(c, Float64(value)))
    _test_control_color!(c)
    return c
end

test_scale!(w::NA.TESTWINDOW; kwargs...)::NA.TESTCONTROL =
    test_scale!(Returns(nothing), w; kwargs...)

"""
    test_input!(w; <keyword arguments>)
    test_input!(f, w; <keyword arguments>)

Create a text field, hidden, to be shown with `test_controls!()`. The participant types the text on the keyboard (`BACKSPACE` deletes the last character), in the layout set in the system. The text is in the field `text`.

If there are more fields on the screen, the first one receives the typed text, until another one is clicked.

# Arguments

- `f::Function`: function called when `ENTER` is pressed, `f(text)`; it is called between two frames, so it should be fast
- `w::NeuroAnalyzer.TESTWINDOW`
- `label::String="input"`: name in the log
- `text::String=""`: text at the start
- `characters::String=""`: characters other than those of the English keyboard that will probably be typed, e.g. `"ąćęłńóśźż"`; they are drawn in advance. Others can be typed too, but the first use of each of them delays the picture by about 35 ms (2 frames at 60 Hz). Characters that the font does not have are ignored
- `max_length::Int64=100`: largest number of characters
- `position::NTuple{2, Real}=(0, 0)`: center of the field in pixels from the center of the window
- `size::NTuple{2, Real}=(600, 50)`: width and height in pixels; longer texts are divided into lines between words, so a field for long texts should be higher
- `font_size::Real=24`: size of the text in pixels
- `font::Union{Nothing, String}=nothing`: name of a font installed in the system or a font file; `nothing`: the default font
- `enabled::Bool=true`: see `test_enable!()`

# Returns

- `c::NeuroAnalyzer.TESTCONTROL`

# See also

`test_button!()`, `test_choice!()`, `test_scale!()`, `test_controls!()`

# Examples

```julia
recall = test_input!(w; label = "recall")
# until ENTER is pressed
test_controls!(w, recall; end_buttons = recall)
recall.text
```
"""
function test_input!(
    f::Function,
    w::NA.TESTWINDOW;
    label::String = "input",
    text::String = "",
    characters::String = "",
    max_length::Int64 = 100,
    position::NTuple{2, Real} = (0, 0),
    size::NTuple{2, Real} = (600, 50),
    font_size::Real = 24,
    font::Union{Nothing, String} = nothing,
    enabled::Bool = true,
)::NA.TESTCONTROL
    _test_check_open(w)
    max_length >= 1 || throw(ArgumentError("max_length must be ≥ 1."))
    length(text) <= max_length ||
        throw(ArgumentError("text must have at most $max_length characters."))
    all(size .> 0) || throw(ArgumentError("size must be > 0."))
    font_size > 0 || throw(ArgumentError("font_size must be > 0."))
    box = GLMakie.Rect2f(position .- size ./ 2, size)
    plots = _test_box!(
        w, box, "", font_size, font;
        word_wrap_width = max(size[1] - font_size, font_size),
    )
    for a in text * characters
        _test_can_draw(plots[2], a) ||
            throw(ArgumentError("The character $(repr(a)) cannot be drawn."))
    end
    if characters != ""
        # the first drawing of a character takes about 35 ms; the picture is not shown
        plots[2].text = characters
        plots[2].visible = true
        _test_render(w)
        plots[2].visible = false
    end
    c = TESTCONTROL(
        :input, label, String[], [box], plots, 0, enabled, 0, f, NaN, (0.0, 0.0, 0.0),
        text,
        max_length,
    )
    _test_control_color!(c)
    return c
end

test_input!(w::NA.TESTWINDOW; kwargs...)::NA.TESTCONTROL =
    test_input!(Returns(nothing), w; kwargs...)

"""
    test_enable!(c, enabled)

Enable or disable a control. A disabled control is grayed out and does not react to the mouse; a list of options, a scale and a text field keep their values.

# Arguments

- `c::NeuroAnalyzer.TESTCONTROL`
- `enabled::Bool`

# Returns

- `Nothing`

# See also

`test_select!()`, `test_controls!()`
"""
function test_enable!(c::NA.TESTCONTROL, enabled::Bool)::Nothing
    c.enabled = enabled
    c.hovered = 0
    return _test_control_color!(c)
end

"""
    test_select!(c, value)

Set the value of a control: select an option of a list created with `test_choice!()`, move the marker of a scale (`test_scale!()`) or replace the text of a text field (`test_input!()`). The function of the control is not called.

# Arguments

- `c::NeuroAnalyzer.TESTCONTROL`
- `value::Union{Real, String}`: number of the option (0: none), value of the scale (`NaN`: none) or text

# Returns

- `Nothing`

# See also

`test_enable!()`, `test_controls!()`
"""
function test_select!(c::NA.TESTCONTROL, value::Union{Real, String})::Nothing
    c.type === :button && throw(ArgumentError("A button has no value."))
    (value isa String) == (c.type === :input) ||
        throw(ArgumentError("value must be a $(c.type === :input ? "text" : "number")."))
    if c.type === :choice
        isinteger(value) && 0 <= value <= length(c.options) ||
            throw(ArgumentError("value must be 0 to $(length(c.options))."))
        c.selected = Int64(value)
    elseif c.type === :scale
        isnan(value) || c.range[1] <= value <= c.range[2] ||
            throw(ArgumentError("value must be $(c.range[1]) to $(c.range[2])."))
        c.value = isnan(value) ? NaN : _test_scale_value(c, Float64(value))
    else
        length(value) <= c.max_length ||
            throw(ArgumentError("value must have at most $(c.max_length) characters."))
        c.text = value
    end
    return _test_control_color!(c)
end

"""
    test_controls!(w, items...; <keyword arguments>)
    test_controls!(f, w, items...; <keyword arguments>)

Show controls and react to the mouse and the keyboard until one of the controls `end_buttons` is used or the time is over. The cursor is visible during this time. Controls react to the left button of the mouse when it is pressed. Sounds can be played by the functions of the controls (`test_play!()`).

# Arguments

- `f::Function`: function called after a click outside the controls, `f(x, y)`, with the position in pixels from the center of the window
- `w::NeuroAnalyzer.TESTWINDOW`
- `items`: controls created with `test_button!()`, `test_choice!()`, `test_scale!()` and `test_input!()`, and Makie plots in `w.scene` to be shown with them (below them)
- `end_buttons::Union{NeuroAnalyzer.TESTCONTROL, Vector{NeuroAnalyzer.TESTCONTROL}}`: controls that end the presentation (their functions are called first): buttons, also lists of options and scales (ended by the first click) and text fields (ended by `ENTER`)
- `duration::Real=Inf`: longest duration in seconds; required without `end_buttons`
- `label::String="controls"`: name of the event in the log

# Returns

- `c::Union{Nothing, NeuroAnalyzer.TESTCONTROL}`: control of `end_buttons` that was used; `nothing`: the time was over

All clicks are in `w.clicks`; the column `control` has the label of the clicked control, for a list of options with the selected option, e.g. `"language: EN"`, for a scale with the value at the clicked position (before the marker was dragged).

# See also

`test_button!()`, `test_choice!()`, `test_input!()`, `test_scale!()`, `test_enable!()`, `test_select!()`

# Examples

```julia
w = test_window() do w
    tone = test_sound!(w; frequency = 1000, duration = 0.5)
    volume = test_choice!(w, ["0.2", "0.5", "1.0"]; label = "volume", position = (0, 100))
    play = test_button!(w, "Play") do
        test_play!(w, tone; volume = parse(Float64, volume.options[volume.selected]))
    end
    close = test_button!(w, "Close"; position = (0, -100))
    test_controls!(w, volume, play, close; end_buttons = close)
end
w.clicks
```
"""
function test_controls!(
    f::Function,
    w::NA.TESTWINDOW,
    items::Union{NA.TESTCONTROL, GLMakie.AbstractPlot}...;
    end_buttons::Union{TESTCONTROL, Vector{TESTCONTROL}} = TESTCONTROL[],
    duration::Real = Inf,
    label::String = "controls",
)::Union{Nothing, NA.TESTCONTROL}
    _test_check_open(w)
    controls = TESTCONTROL[c for c in items if c isa TESTCONTROL]
    isempty(controls) && throw(ArgumentError("At least one control is required."))
    ends = end_buttons isa TESTCONTROL ? [end_buttons] : end_buttons
    all(c -> any(x -> x === c, controls), ends) ||
        throw(ArgumentError("end_buttons must be among the shown controls."))
    duration == Inf &&
        isempty(ends) &&
        throw(ArgumentError("Either end_buttons or duration must be given."))
    n = duration == Inf ? typemax(Int64) : test_frames(w, duration)
    plots = GLMakie.AbstractPlot[p for p in items if p isa GLMakie.AbstractPlot]
    foreach(c -> append!(plots, c.plots), controls)

    state = _TestReact()
    react!(i) = _test_react!(f, w, controls, ends, state, i)
    is_over(onset) = !isnothing(state.ended)
    had_cursor = _test_cursor!(w, true)
    try
        _test_show!(react!, w, plots, n, label, is_over)
    finally
        # the window is closed after ESC
        isnothing(w.screen) || _test_cursor!(w, had_cursor)
        w.typed = nothing
        for c in controls
            c.hovered = 0
            isnothing(w.screen) || _test_control_color!(c)
        end
    end
    return state.ended
end

test_controls!(
    w::NA.TESTWINDOW,
    items::Union{NA.TESTCONTROL, GLMakie.AbstractPlot}...;
    kwargs...,
)::Union{Nothing, NA.TESTCONTROL} =
    test_controls!((x, y) -> nothing, w, items...; kwargs...)
