export test_click
export test_button!
export test_choice!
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

# Example

```julia
t = test_show!(w, target; duration = 3, end_keys = ["mouse_left"])
r = test_click(w; from = t)
```
"""
function test_click(
    w::NeuroAnalyzer.TESTWINDOW;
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
- `enabled::Bool=true`: see `test_enable!()`

# Returns

- `c::NeuroAnalyzer.TESTCONTROL`
"""
function test_button!(
    f::Function,
    w::NeuroAnalyzer.TESTWINDOW,
    label::String;
    position::NTuple{2, Real} = (0, 0),
    size::NTuple{2, Real} = (160, 40),
    font_size::Real = 20,
    enabled::Bool = true,
)::NeuroAnalyzer.TESTCONTROL
    all(size .> 0) || throw(ArgumentError("size must be > 0."))
    box = GLMakie.Rect2f(position .- size ./ 2, size)
    return _test_control!(w, f, :button, label, [label], [box], 0, enabled, font_size)
end

test_button!(
    w::NeuroAnalyzer.TESTWINDOW,
    label::String;
    kwargs...,
)::NeuroAnalyzer.TESTCONTROL = test_button!(Returns(nothing), w, label; kwargs...)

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
- `enabled::Bool=true`: see `test_enable!()`

# Returns

- `c::NeuroAnalyzer.TESTCONTROL`
"""
function test_choice!(
    f::Function,
    w::NeuroAnalyzer.TESTWINDOW,
    options::Vector{String};
    label::String = "choice",
    selected::Int64 = 1,
    position::NTuple{2, Real} = (0, 0),
    size::NTuple{2, Real} = (100, 40),
    columns::Int64 = length(options),
    gap::Real = 4,
    font_size::Real = 20,
    enabled::Bool = true,
)::NeuroAnalyzer.TESTCONTROL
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
        w, f, :choice, label, copy(options), boxes, selected, enabled, font_size,
    )
end

test_choice!(
    w::NeuroAnalyzer.TESTWINDOW,
    options::Vector{String};
    kwargs...,
)::NeuroAnalyzer.TESTCONTROL = test_choice!(Returns(nothing), w, options; kwargs...)

"""
    test_enable!(c, enabled)

Enable or disable a control. A disabled control is grayed out and does not react to the mouse; a list of options keeps its selection.

# Arguments

- `c::NeuroAnalyzer.TESTCONTROL`
- `enabled::Bool`

# Returns

- `Nothing`
"""
function test_enable!(c::NeuroAnalyzer.TESTCONTROL, enabled::Bool)::Nothing
    c.enabled = enabled
    c.hovered = 0
    return _test_control_color!(c)
end

"""
    test_select!(c, i)

Select an option of a list created with `test_choice!()`. The function of the list is not called.

# Arguments

- `c::NeuroAnalyzer.TESTCONTROL`
- `i::Int64`: number of the option; 0: none

# Returns

- `Nothing`
"""
function test_select!(c::NeuroAnalyzer.TESTCONTROL, i::Int64)::Nothing
    c.type === :choice || throw(ArgumentError("The control must be a list of options."))
    0 <= i <= length(c.options) ||
        throw(ArgumentError("i must be 0 to $(length(c.options))."))
    c.selected = i
    return _test_control_color!(c)
end

"""
    test_controls!(w, items...; <keyword arguments>)
    test_controls!(f, w, items...; <keyword arguments>)

Show controls and react to the mouse until one of the buttons `end_buttons` is clicked or the time is over. The cursor is visible during this time. Controls react to the left button of the mouse when it is pressed. Sounds can be played by the functions of the controls (`test_play!()`).

# Arguments

- `f::Function`: function called after a click outside the controls, `f(x, y)`, with the position in pixels from the center of the window
- `w::NeuroAnalyzer.TESTWINDOW`
- `items`: controls created with `test_button!()` and `test_choice!()`, and Makie plots in `w.scene` to be shown with them (below them)
- `end_buttons::Union{NeuroAnalyzer.TESTCONTROL, Vector{NeuroAnalyzer.TESTCONTROL}}`: buttons that end the presentation (their functions are called first)
- `duration::Real=Inf`: longest duration in seconds; required without `end_buttons`
- `label::String="controls"`: name of the event in the log

# Returns

- `c::Union{Nothing, NeuroAnalyzer.TESTCONTROL}`: clicked button of `end_buttons`; `nothing`: the time was over

All clicks are in `w.clicks`; the column `control` has the label of the clicked control, for a list of options with the selected option, e.g. `"language: EN"`.

# Example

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
    w::NeuroAnalyzer.TESTWINDOW,
    items::Union{NeuroAnalyzer.TESTCONTROL, GLMakie.AbstractPlot}...;
    end_buttons::Union{TESTCONTROL, Vector{TESTCONTROL}} = TESTCONTROL[],
    duration::Real = Inf,
    label::String = "controls",
)::Union{Nothing, NeuroAnalyzer.TESTCONTROL}
    _test_check_open(w)
    controls = TESTCONTROL[c for c in items if c isa TESTCONTROL]
    isempty(controls) && throw(ArgumentError("At least one control is required."))
    ends = end_buttons isa TESTCONTROL ? [end_buttons] : end_buttons
    all(c -> c.type === :button && any(x -> x === c, controls), ends) ||
        throw(ArgumentError("end_buttons must be buttons among the shown controls."))
    duration == Inf &&
        isempty(ends) &&
        throw(ArgumentError("Either end_buttons or duration must be given."))
    n = duration == Inf ? typemax(Int64) : test_frames(w, duration)
    plots = GLMakie.AbstractPlot[p for p in items if p isa GLMakie.AbstractPlot]
    foreach(c -> append!(plots, c.plots), controls)

    pressed = Ref{Union{Nothing, TESTCONTROL}}(nothing)
    done = Ref(false)
    n_seen = 0
    # called before each frame: `i` refreshes since the onset
    function react!(i)
        _test_hover!(controls, _test_mouse(w)...)
        # clicks made before the controls appeared are ignored
        i == 0 && (n_seen = nrow(w.clicks))
        while n_seen < nrow(w.clicks) && !done[]
            n_seen += 1
            w.clicks.button[n_seen] == "left" || continue
            x, y = w.clicks.x[n_seen], w.clicks.y[n_seen]
            k = findfirst(c -> _test_control_at(c, x, y) > 0, controls)
            if isnothing(k)
                # not on a disabled control
                any(c -> any(b -> GLMakie.Point2f(x, y) in b, c.boxes), controls) || f(x, y)
                continue
            end
            c = controls[k]
            if c.type === :button
                w.clicks.control[n_seen] = c.label
                c.f()
                if any(b -> b === c, ends)
                    pressed[] = c
                    done[] = true
                end
            else
                j = _test_control_at(c, x, y)
                w.clicks.control[n_seen] = "$(c.label): $(c.options[j])"
                if j != c.selected
                    test_select!(c, j)
                    c.f(j)
                end
            end
        end
        return nothing
    end

    had_cursor = _test_cursor!(w, true)
    try
        _test_show!(react!, w, plots, n, label, String[], TESTSOUND[], done)
    finally
        # the window is closed after ESC
        isnothing(w.screen) || _test_cursor!(w, had_cursor)
        for c in controls
            c.hovered = 0
            isnothing(w.screen) || _test_control_color!(c)
        end
    end
    return pressed[]
end

test_controls!(
    w::NeuroAnalyzer.TESTWINDOW,
    items::Union{NeuroAnalyzer.TESTCONTROL, GLMakie.AbstractPlot}...;
    kwargs...,
)::Union{Nothing, NeuroAnalyzer.TESTCONTROL} =
    test_controls!((x, y) -> nothing, w, items...; kwargs...)
