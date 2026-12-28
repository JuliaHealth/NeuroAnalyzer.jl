export test_gamma

"""
    test_gamma(v, l)

Calculate the gamma of a monitor from luminances measured with a photometer, for the gamma correction of the stimuli (`gamma` in `settings.toml`, see `test_run()`, or in `test_window()`).

The luminance of a monitor is not proportional to the values of the colors: `L = l_min + (l_max - l_min) * v^gamma`, with `gamma` close to 2.2 on most monitors. The curve is fitted to the measurements by least squares.

# Arguments

- `v::AbstractVector{<:Real}`: levels of gray (or of one color), 0 to 1, at least 4 different ones
- `l::AbstractVector{<:Real}`: measured luminances, e.g. in cd/m²

# Returns

Named tuple:

- `gamma::Float64`: exponent
- `l_min::Float64`: fitted luminance of black
- `l_max::Float64`: fitted luminance of white
- `max_error::Float64`: largest difference between the measured and the fitted luminance, as a fraction of `l_max - l_min`; if it is larger than about 0.02, the monitor does not follow a power function (e.g. because of its picture mode) and the correction is not exact

# Notes

- Measure in the conditions of the experiment: warmed-up monitor, dark room, the same brightness, contrast and picture mode. Turn off the night light, HDR, automatic brightness and contrast.
- Check the correction: repeat the measurement with `test_window(; gamma = ...)`; the new gamma should be close to 1.
- For separate corrections of the three colors, measure red, green and blue patches one after another and use `gamma = [red, green, blue]`.

# See also

`test_window()`

# Examples

```julia
using GLMakie
v = range(0, 1; length = 9)
# show the patches; SPACE: next one
test_window() do w
    patch = poly!(w.scene, Rect(-200, -200, 400, 400); color = :black, visible = false)
    for i in v
        patch.color = RGBf(i, i, i)
        test_show!(w, patch; duration = Inf, end_keys = ["space"])
    end
end
# measured luminances
l = [0.2, 1.4, 5.9, 14.1, 26.3, 42.8, 63.8, 89.4, 120.2]
test_gamma(v, l).gamma
```
"""
function test_gamma(
    v::AbstractVector{<:Real},
    l::AbstractVector{<:Real},
)::@NamedTuple{gamma::Float64, l_min::Float64, l_max::Float64, max_error::Float64}
    length(v) == length(l) || throw(ArgumentError("v and l must have the same length."))
    all(x -> 0 <= x <= 1, v) || throw(ArgumentError("v must be in [0, 1]."))
    length(unique(v)) >= 4 ||
        throw(ArgumentError("At least 4 different levels are required."))
    all(x -> isfinite(x) && x >= 0, l) || throw(ArgumentError("l must be ≥ 0."))
    cov(v, l) > 0 || throw(ArgumentError("The luminance does not increase with the level."))

    v, l = Float64.(v), Float64.(l)
    # for a given gamma the luminances of black and white are found by linear regression
    fit = function (g)
        x = v .^ g
        b = cov(x, l) / var(x)
        a = mean(l) - b * mean(x)
        # luminance of black is not negative
        a < 0 && ((a, b) = (0.0, sum(x .* l) / sum(abs2, x)))
        return a, b
    end
    cost = function (g)
        a, b = fit(g)
        return sum(abs2, l .- a .- b .* v .^ g)
    end
    g = Optim.minimizer(Optim.optimize(cost, 0.2, 10.0))
    a, b = fit(g)
    return (
        gamma     = g,
        l_min     = a,
        l_max     = a + b,
        max_error = maximum(abs, l .- a .- b .* v .^ g) / b,
    )
end
