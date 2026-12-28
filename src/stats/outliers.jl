export outlier_detect
export grubbs

"""
    outlier_detect(x; <keyword arguments>)

Detect outliers in a vector using a selected method.

# Arguments

- `x::AbstractVector`: input vector; must contain at least 7 elements when using `method = :g`
- `method::Symbol=:iqr`: detection method:
    - `:iqr`: interquartile range (flags values outside `Q1 − 1.5×IQR` and `Q3 + 1.5×IQR`)
    - `:z`: Z-score (flags values with `|z| > 3`)
    - `:g`: iterative Grubbs test applied to both tails

# Returns

- `Vector{Bool}`: boolean mask; `true` at each index identified as an outlier

# Notes

- The `:g` method iteratively removes the most extreme value while `length(x_tmp) > 6` (Grubbs requires at least 7 observations), checking both the maximum and minimum tails separately.
- Outlier indices are tracked relative to the **original** vector, so deletion from the working copy does not affect index mapping.

# See also

`grubbs()`

# Examples

```julia
x = [randn(50); 20]
x[.!outlier_detect(x; method = :iqr)]
```
"""
function outlier_detect(x::AbstractVector; method::Symbol = :iqr)::Vector{Bool}
    # validate
    length(x) > 0 || throw(ArgumentError("x must not be empty."))
    _check_var(method, [:iqr, :z, :g], "method")

    o = zeros(Bool, length(x))

    if method === :iqr

        # compute iqr once
        q1, q3 = quantile(x, (0.25, 0.75))
        iqr_val = q3 - q1
        lo = q1 - 1.5 * iqr_val
        hi = q3 + 1.5 * iqr_val
        o .= (x .< lo) .| (x .> hi)

    elseif method === :z
        # constant data: no outliers
        if length(x) >= 2 && std(x) > 0
            o .= abs.(zscore(x)) .> 3
        end

    elseif method === :g

        # iterative Grubbs test, both tails
        !(length(x) > 6) && throw(ArgumentError("method = :g requires length(x) > 6."))

        # upper-tail pass: repeatedly test whether the current maximum is an outlier
        # working copy; deletions track removals
        x_tmp = collect(Float64, x)
        # original indices of the remaining values
        idx = collect(eachindex(x))
        for _ = (length(x_tmp)):-1:7
            m_idx_local = argmax(x_tmp)
            if grubbs(x_tmp; t = 1)
                o[idx[m_idx_local]] = true
                deleteat!(idx, m_idx_local)
                deleteat!(x_tmp, m_idx_local)
            else
                # Grubbs is non-significant; no further removals needed
                break
            end
        end

        # lower-tail pass: reset working copy and repeat for the minimum
        x_tmp = collect(Float64, x)
        idx = collect(eachindex(x))
        for _ = (length(x_tmp)):-1:7
            m_idx_local = argmin(x_tmp)
            if grubbs(x_tmp; t = -1)
                o[idx[m_idx_local]] = true
                deleteat!(idx, m_idx_local)
                deleteat!(x_tmp, m_idx_local)
            else
                break
            end
        end
    end

    return o
end

"""
    grubbs(x; <keyword arguments>)

Perform the Grubbs test for a single outlier.

Tests whether the most extreme value in `x` (maximum, minimum, or both) is a statistically significant outlier at confidence level `alpha`.

The test statistic is:

- Two-tailed: `G = max|xᵢ − x̄| / s`
- Upper one-tailed: `G = (max(x) − x̄) / s`
- Lower one-tailed: `G = (x̄ − min(x)) / s`

The critical value is derived from the t-distribution with `df = n − 2`.

# Arguments

- `x::AbstractVector`: input vector; must contain at least 7 elements
- `alpha::Float64=0.05`: significance level; must be in `(0, 1)`
- `t::Int64=0`: test type:
    - `0`: two-tailed (tests both extremes)
    - `1`: upper one-tailed (tests maximum)
    - `-1`: lower one-tailed (tests minimum)

# Returns

- `Bool`: `true` if an outlier is detected; `false` otherwise

# See also

`outlier_detect()`

# References

1. Grubbs FE. Procedures for detecting outlying observations in samples. Technometrics. 1969;11(1):1–21.
"""
function grubbs(x::AbstractVector; alpha::Float64 = 0.05, t::Int64 = 0)::Bool
    # validate
    length(x) >= 7 || throw(ArgumentError("x must contain at least 7 elements."))
    alpha > 0.0 || throw(ArgumentError("alpha must be > 0."))
    alpha < 1.0 || throw(ArgumentError("alpha must be < 1."))
    t in (-1, 0, 1) || throw(ArgumentError("t must be -1, 0, or 1."))

    n = length(x)
    df = n - 2
    m = mean(x)
    s = std(x)

    two_tailed, g = if t == 0
        true, maximum(abs.(x .- m)) / s
    elseif t == 1
        false, (maximum(x) - m) / s
    elseif t == -1
        false, (m - minimum(x)) / s
    end

    # significance level for the t-distribution lookup
    p = two_tailed ? alpha / (2 * n) : alpha / n
    t_crit = quantile(TDist(df), 1 - p)
    threshold = (n - 1) / sqrt(n) * sqrt(t_crit^2 / (df + t_crit^2))

    return g >= threshold
end
