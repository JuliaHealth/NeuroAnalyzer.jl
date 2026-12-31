export smooth
export smooth!

# methods of smooth() and their arguments (besides `ch` and `method`)
const _SMOOTH_ARGS = (
    mavg = (:k, :t, :ww),
    mmed = (:k, :t, :ww),
    sg = (:order, :window),
    poly = (:order, :window),
)

"""
    smooth(obj; <keyword arguments>)

Smooth selected channels of a NEURO object: each sample is replaced by a value calculated from the samples around it.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `method::Symbol`: each sample is replaced by:
    - `:mavg`: the (weighted) mean of the samples around it (moving average)
    - `:mmed`: the (weighted) median of the samples around it (moving median)
    - `:sg`: the value of a polynomial fitted to the samples around it (Savitzky-Golay filter); preserves the heights and widths of peaks better than the moving average
    - `:poly`: the value of a polynomial fitted to its window; the windows do not overlap and their junctions are smoothed

Arguments of `:mavg` and `:mmed`:

- `k::Int64=8`: half-window length; full window is `N = 2k + 1` samples; for a desired normalized cutoff `F = f/fs` of the (unweighted) moving average, `N ≈ sqrt(0.196202 + F^2) / F`, i.e. `k = round(Int, (N - 1) / 2)`; must satisfy `1 ≤ k < epoch_len(obj)`
- `t::Real=0`: threshold multiplier (≥ 0): only the samples outside `mean ± t × SD` of the signal are replaced; `t = 0` filters all samples
- `ww::AbstractVector=ones(2k+1)`: weighting window of length `2k + 1`; for `:mmed` the weights must be ≥ 0

Arguments of `:sg`:

- `order::Int64=6`: polynomial degree; must satisfy `2 ≤ order < window`
- `window::Int64=11`: window length in samples; must be odd and satisfy `1 ≤ window ≤ epoch_len(obj)`

Arguments of `:poly`:

- `order::Int64=8`: polynomial degree; must be ≥ 2 and < `window`
- `window::Int64=10`: window length in samples; must satisfy `1 ≤ window ≤ epoch_len(obj)`

# Returns

- `NeuroAnalyzer.NEURO`: new object with smoothed channels

# See also

`denoise()`, `filter()`, `tconv()`

# Examples

```julia
eeg = smooth(eeg; ch = "eeg", method = :mavg, k = 4)
# replace outliers only
eeg = smooth(eeg; ch = "eeg", method = :mmed, t = 3)
eeg = smooth(eeg; ch = "eeg", method = :sg, order = 4, window = 15)
```
"""
function smooth(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    method::Symbol,
    kwargs...,
)::NA.NEURO
    obj_new = deepcopy(obj)
    smooth!(obj_new; ch, method, kwargs...)

    return obj_new
end

"""
    smooth!(obj; <keyword arguments>)

Smooth selected channels of a NEURO object in-place: each sample is replaced by a value calculated from the samples around it.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `method::Symbol`: each sample is replaced by:
    - `:mavg`: the (weighted) mean of the samples around it (moving average)
    - `:mmed`: the (weighted) median of the samples around it (moving median)
    - `:sg`: the value of a polynomial fitted to the samples around it (Savitzky-Golay filter); preserves the heights and widths of peaks better than the moving average
    - `:poly`: the value of a polynomial fitted to its window; the windows do not overlap and their junctions are smoothed

Arguments of `:mavg` and `:mmed`:

- `k::Int64=8`: half-window length; full window is `N = 2k + 1` samples; for a desired normalized cutoff `F = f/fs` of the (unweighted) moving average, `N ≈ sqrt(0.196202 + F^2) / F`, i.e. `k = round(Int, (N - 1) / 2)`; must satisfy `1 ≤ k < epoch_len(obj)`
- `t::Real=0`: threshold multiplier (≥ 0): only the samples outside `mean ± t × SD` of the signal are replaced; `t = 0` filters all samples
- `ww::AbstractVector=ones(2k+1)`: weighting window of length `2k + 1`; for `:mmed` the weights must be ≥ 0

Arguments of `:sg`:

- `order::Int64=6`: polynomial degree; must satisfy `2 ≤ order < window`
- `window::Int64=11`: window length in samples; must be odd and satisfy `1 ≤ window ≤ epoch_len(obj)`

Arguments of `:poly`:

- `order::Int64=8`: polynomial degree; must be ≥ 2 and < `window`
- `window::Int64=10`: window length in samples; must satisfy `1 ≤ window ≤ epoch_len(obj)`

# Returns

- `Nothing`

# See also

`denoise()`, `filter()`, `tconv()`

# Examples

```julia
smooth!(eeg; ch = "eeg", method = :mavg, k = 4)
# replace outliers only
smooth!(eeg; ch = "eeg", method = :mmed, t = 3)
smooth!(eeg; ch = "eeg", method = :sg, order = 4, window = 15)
```
"""
function smooth!(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    method::Symbol,
    kwargs...,
)::Nothing
    _check_method_args("smooth", _SMOOTH_ARGS, method, kwargs)
    method === :mavg && return _filter_mavg!(obj; ch, kwargs...)
    method === :mmed && return _filter_mmed!(obj; ch, kwargs...)
    method === :sg && return _filter_sg!(obj; ch, kwargs...)
    return _filter_poly!(obj; ch, kwargs...)
end
