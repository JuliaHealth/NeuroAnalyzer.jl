export test_stimulus!

"""
    test_stimulus!(w, type; rng, <keyword arguments>)

Add a stimulus to the test window, hidden, to be shown with `test_show!()`. For Julia scripts: these are the same stimuli as in experiment files (see `test_load()`), e.g. gratings, checkerboards, noise, random dots, movies and fixation marks, which are not available as Makie plots. Stimuli that change in time (`flicker`, `reversal`, `drift`, `rate`, `motion`, random dots, movies) are animated by `test_show!()`, from the beginning in each presentation.

# Arguments

- `w::NeuroAnalyzer.TESTWINDOW`
- `type::String`: type of the stimulus: `"text"`, `"image"`, `"rectangle"`, `"circle"`, `"polygon"`, `"line"`, `"fixation"`, `"grating"`, `"gabor"`, `"checkerboard"`, `"noise"`, `"dots"` or `"movie"`
- `rng::AbstractRNG=Random.default_rng()`: random number generator, for random dots and dynamic noise without `seed`
- keyword arguments: fields of the stimulus, described in `test_load()`; sizes and positions are in pixels (spatial frequency: cycles per pixel)

# Returns

- `p::GLMakie.AbstractPlot`

# See also

`test_show!()`, `test_prepare!()`, `test_window()`

# Examples

```julia
w = test_window() do w
    gabor = test_stimulus!(w, "gabor"; size = 300, spatial_frequency = 0.02, angle = 45)
    # 2 reversals per second
    board = test_stimulus!(w, "checkerboard"; size = 800, check = 40, reversal = 2)
    # half of the dots move to the right
    dots = test_stimulus!(w, "dots"; size = 400, number = 200, speed = 100, coherence = 0.5)
    trial = function (w)
        test_show!(w, gabor; duration = 1)
        test_show!(w, board; duration = 10)
        test_show!(w, dots; duration = 1)
    end
    test_prepare!(trial, w)
    trial(w)
end
```
"""
function test_stimulus!(
    w::NA.TESTWINDOW,
    type::String;
    rng::Random.AbstractRNG = Random.default_rng(),
    kwargs...,
)::GLMakie.AbstractPlot
    _test_check_open(w)
    # values as in a file
    plain(v) =
        v isa Union{Tuple, AbstractVector} ? Any[plain(x) for x in v] :
        v isa NamedTuple || v isa AbstractDict ?
        Dict{String, Any}(string(k) => plain(x) for (k, x) in pairs(v)) :
        v isa Symbol ? string(v) : v
    d = Dict{String, Any}(string(k) => plain(v) for (k, v) in kwargs)
    type == "sound" && throw(ArgumentError("Sounds are created with test_sound!()."))
    type in _TEST_ANSWERS &&
        throw(ArgumentError("This stimulus is created with test_$(type)!()."))
    d["type"] = type
    f = _test_stimulus(d, Dict{String, Any}(), pwd(), type)
    images = Dict{String, Any}()
    type == "image" && (images[f["file"]] = FileIO.load(f["file"]))
    type == "movie" && (images[f["file"]] = _test_movie_load(f["file"]))
    s = _TestStimulus(f, nothing)
    _test_plot!(w, s, images, _test_units("px", 1.0, nothing))
    _test_is_animated(s) && (w.animated[s.plot] = (s, rng))
    return s.plot
end
