export test_stimulus!

"""
    test_stimulus!(w, type; <keyword arguments>)

Add a stimulus to the test window, hidden, to be shown with `test_show!()`. For Julia scripts: these are the same stimuli as in experiment files (see `test_load()`), e.g. gratings, Gabor patches, checkerboards, noise and fixation marks, which are not available as Makie plots.

# Arguments

- `w::NeuroAnalyzer.TESTWINDOW`
- `type::String`: type of the stimulus: `"text"`, `"image"`, `"rectangle"`, `"circle"`, `"polygon"`, `"line"`, `"fixation"`, `"grating"`, `"gabor"`, `"checkerboard"` or `"noise"`
- keyword arguments: fields of the stimulus, described in `test_load()`; sizes and positions are in pixels (spatial frequency: cycles per pixel); `flicker` and `reversal` are not available, see the example

# Returns

- `p::GLMakie.AbstractPlot`

# Example

```julia
w = test_window() do w
    gabor = test_stimulus!(w, "gabor"; size = 300, spatial_frequency = 0.02, angle = 45)
    # the two pictures of a pattern reversal
    a = test_stimulus!(w, "checkerboard"; size = 800, check = 40, colors = ["white", "black"])
    b = test_stimulus!(w, "checkerboard"; size = 800, check = 40, colors = ["black", "white"])
    test_prepare!(w)
    test_show!(w, gabor; duration = 1)
    # 2 reversals per second for 10 s
    n = test_frames(w, 0.5)
    test_show!(w, a, b; duration = 10) do i
        a.visible = iseven(fld(i, n))
        b.visible = isodd(fld(i, n))
    end
end
```
"""
function test_stimulus!(
    w::NeuroAnalyzer.TESTWINDOW,
    type::String;
    kwargs...,
)::GLMakie.AbstractPlot
    _test_check_open(w)
    # values as in a file
    plain(v) =
        v isa Union{Tuple, AbstractVector} ? Any[plain(x) for x in v] :
        v isa Symbol ? string(v) : v
    d = Dict{String, Any}(string(k) => plain(v) for (k, v) in kwargs)
    for k in ("flicker", "reversal")
        haskey(d, k) && throw(
            ArgumentError(
                "$k is not available here: change the visibility of the stimuli in the function given to test_show!().",
            ),
        )
    end
    type == "sound" && throw(ArgumentError("Sounds are created with test_sound!()."))
    type in _TEST_ANSWERS &&
        throw(ArgumentError("This stimulus is created with test_$(type)!()."))
    d["type"] = type
    f = _test_stimulus(d, Dict{String, Any}(), pwd(), type)
    images = Dict{String, Any}()
    type == "image" && (images[f["file"]] = FileIO.load(f["file"]))
    s = _TestStimulus(f, nothing)
    _test_plot!(w, s, images, _test_units("px", 1.0, nothing))
    return s.plot
end
