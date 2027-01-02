export cl2z
export cimd

"""
    cl2z(cl; <keyword arguments>)

Calculate Z-score of confidence level.

# Arguments

- `cl::Float64`: confidence level; must be in `(0, 1)`
- `twotailed::Bool=true`: if `true`, returns the Z-score for a two-tailed interval, i.e. `z` such that `P(−z ≤ X ≤ z) = cl`; if `false`, returns the Z-score for a one-tailed interval, i.e. `z` such that `P(X ≤ z) = cl`

# Returns

- `Float64`: corresponding Z-score

# See also

`cimd()`
"""
function cl2z(cl::Float64; twotailed::Bool = true)::Float64
    # validate
    _bin(cl, (0.0, 1.0), "cl")

    d = Distributions.Normal(0, 1)

    return twotailed ? quantile(d, 1 - (1 - cl) / 2) : quantile(d, cl)
end

# order-statistic confidence interval for the median of n sorted values:
# ranks n/2 − z√n/2 (rounded down) and 1 + n/2 + z√n/2 (rounded up)
function _cimd_sorted(x_sorted::AbstractVector, cl::Float64)::Tuple{Float64, Float64}
    n = length(x_sorted)
    q = 0.5
    hw = cl2z(cl) * sqrt(n * q * (1 - q))
    j = clamp(floor(Int64, n * q - hw), 1, n)
    k = clamp(ceil(Int64, 1 + n * q + hw), 1, n)
    return (Float64(x_sorted[j]), Float64(x_sorted[k]))
end

"""
    cimd(x; <keyword arguments>)

Calculate the confidence interval for the median of a 1-D vector.

Uses the order-statistic (binomial, normal approximation) method: the bounds are the sorted values of rank `⌊n/2 − z√n/2⌋` and `⌈1 + n/2 + z√n/2⌉`, clamped to `[1, n]`.

# Arguments

- `x::AbstractVector`: data vector; must not be empty
- `cl::Float64=0.95`: confidence level; must be in `(0, 1)`

# Returns

- `Tuple{Float64, Float64}`: `(lower_bound, upper_bound)`

# See also

`bootstrap_ci()`, `cl2z()`
"""
function cimd(x::AbstractVector; cl::Float64 = 0.95)::Tuple{Float64, Float64}
    # validate
    _bin(cl, (0.0, 1.0), "cl")
    isempty(x) && throw(ArgumentError("x must not be empty."))

    return _cimd_sorted(sort(x), cl)
end

"""
    cimd(x; <keyword arguments>)

Calculate the confidence interval for the median of a multi-dimensional array.

Medians are taken along the first dimension; the order-statistic CI method (see the vector method) is applied to all resulting medians.

# Arguments

- `x::AbstractArray`: data array; medians are taken along `dims=1`; must yield at least 2 medians
- `cl::Float64=0.95`: confidence level; must be in `(0, 1)`

# Returns

- `Tuple{Float64, Float64}`: `(lower_bound, upper_bound)`

# See also

`bootstrap_ci()`, `cl2z()`
"""
function cimd(x::AbstractArray; cl::Float64 = 0.95)::Tuple{Float64, Float64}
    # validate
    _bin(cl, (0.0, 1.0), "cl")
    md = vec(median(x; dims = 1))
    length(md) >= 2 || throw(ArgumentError("x must have at least 2 columns."))

    return _cimd_sorted(sort(md), cl)
end
