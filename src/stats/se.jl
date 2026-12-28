# sem() is StatsBase.sem() (std(x) / √n), re-exported
export sem
export semd
export sep
export sen
export sem_diff
export sep_diff
export sen_diff
export ses
export sek

"""
    semd(x)

Calculate the standard error of the median.

Approximated as `1.253 × std(x) / √n` (valid for large normal samples).

# Arguments

- `x::AbstractVector`: input vector; must contain at least 2 elements

# Returns

- `Float64`: standard error of the median

# See also

`sen()`, `sep()`
"""
function semd(x::AbstractVector)::Float64
    # validate
    length(x) >= 2 || throw(ArgumentError("x must contain at least 2 elements."))

    return 1.253 * std(x) / sqrt(length(x))
end

"""
    sep(p, n)

Calculate the standard error of a proportion.

Computed as `√(p(1 − p) / n)`.

# Arguments

- `p::Float64`: proportion; must be in `[0, 1]`
- `n::Int64`: number of observations; must be ≥ 1

# Returns

- `Float64`: standard error of the proportion

# See also

`sen()`, `semd()`
"""
function sep(p::Float64, n::Int64)::Float64
    # validate
    _in(p, (0.0, 1.0), "p")
    n >= 1 || throw(ArgumentError("n must be ≥ 1."))

    return sqrt((p * (1 - p)) / n)
end

"""
    sen(n)

Calculate the standard error of a count (`√n`).

# Arguments

- `n::Int64`: number of observations; must be ≥ 1

# Returns

- `Float64`: √n.

# See also

`sep()`, `semd()`
"""
function sen(n::Int64)::Float64
    # validate
    n >= 1 || throw(ArgumentError("n must be ≥ 1."))

    return sqrt(n)
end

"""
    sem_diff(x, y)

Calculate the standard error of the difference between two means (pooled variance, as in the Student's t-test):

`sₚ × √(1/n1 + 1/n2)`, where `sₚ² = ((n1 − 1)·var(x) + (n2 − 1)·var(y)) / (n1 + n2 − 2)`.

For equal-length vectors this equals `√(SEM(x)² + SEM(y)²)`.

# Arguments

- `x::AbstractVector`: first sample; must contain at least 2 elements
- `y::AbstractVector`: second sample; must contain at least 2 elements

# Returns

- `Float64`: standard error of the mean difference

# See also

`sen_diff()`, `sep_diff()`
"""
function sem_diff(x::AbstractVector, y::AbstractVector)::Float64
    # validate
    length(x) >= 2 || throw(ArgumentError("x must contain at least 2 elements."))
    length(y) >= 2 || throw(ArgumentError("y must contain at least 2 elements."))

    n1 = length(x)
    n2 = length(y)
    sp2 = ((n1 - 1) * var(x) + (n2 - 1) * var(y)) / (n1 + n2 - 2)

    return sqrt(sp2 * (1 / n1 + 1 / n2))
end

"""
    sep_diff(p1, p2, n1, n2)

Calculate the standard error of the difference between two proportions.

Computed as `√(p1(1−p1)/n1 + p2(1−p2)/n2)`.

# Arguments

- `p1::Float64`: proportion of group 1; must be in `[0, 1]`
- `p2::Float64`: proportion of group 2; must be in `[0, 1]`
- `n1::Int64`: group 1 sample size; must be ≥ 1
- `n2::Int64`: group 2 sample size; must be ≥ 1

# Returns

- `Float64`: standard error of the difference in proportions

# See also

`sem_diff()`, `sen_diff()`
"""
function sep_diff(
    p1::Float64,
    p2::Float64,
    n1::Int64,
    n2::Int64,
)::Float64
    # validate
    _in(p1, (0.0, 1.0), "p1")
    _in(p2, (0.0, 1.0), "p2")
    n1 >= 1 || throw(ArgumentError("n1 must be ≥ 1."))
    n2 >= 1 || throw(ArgumentError("n2 must be ≥ 1."))

    return sqrt(p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2)
end

"""
    sen_diff(n1, n2)

Calculate the standard error of the difference between two counts.

Computed as `√(n1 + n2)`.

# Arguments

- `n1::Int64`: group 1 count; must be ≥ 1
- `n2::Int64`: group 2 count; must be ≥ 1

# Returns

- `Float64`: `√(n1 + n2)`

# See also

`sem_diff()`, `sep_diff()`
"""
function sen_diff(n1::Int64, n2::Int64)::Float64
    # validate
    n1 >= 1 || throw(ArgumentError("n1 must be ≥ 1."))
    n2 >= 1 || throw(ArgumentError("n2 must be ≥ 1."))

    return sqrt(n1 + n2)
end

"""
    ses(x)

Calculate the standard error of skewness.

Computed as `√(6n(n−1) / ((n−2)(n+1)(n+3)))`.

Requires `n ≥ 3` so that the denominator is non-zero.

# Arguments

- `x::AbstractVector`: input vector; must contain at least 3 elements

# Returns

- `Float64`: standard error of skewness

# See also

`sek()`
"""
function ses(x::AbstractVector)::Float64
    # validate
    n = length(x)
    n >= 3 || throw(ArgumentError("x must contain at least 3 elements."))

    return sqrt((6 * n * (n - 1)) / ((n - 2) * (n + 1) * (n + 3)))
end

"""
    ses(n)

Calculate the standard error of skewness for a sample of size `n`.

# Arguments

- `n::Int64`: sample size; must be ≥ 3

# Returns

- `Float64`: standard error of skewness

# See also

`sek()`
"""
function ses(n::Int64)::Float64
    # validate
    n >= 3 || throw(ArgumentError("n must be ≥ 3."))

    return sqrt((6 * n * (n - 1)) / ((n - 2) * (n + 1) * (n + 3)))
end

"""
    sek(x)

Calculate the standard error of kurtosis.

Computed as `2 × (n−1) × √(6n / ((n−2)(n−3)(n+3)(n+5)))`.

Requires `n ≥ 4` so that the `(n−3)` term in the denominator is non-zero.

# Arguments

- `x::AbstractVector`: input vector; must contain at least 4 elements.

# Returns

- `Float64`: standard error of kurtosis

# See also

`ses()`
"""
function sek(x::AbstractVector)::Float64
    # validate
    n = length(x)
    n >= 4 || throw(ArgumentError("x must contain at least 4 elements."))

    return 2 * (n - 1) * sqrt((6 * n) / ((n - 2) * (n - 3) * (n + 3) * (n + 5)))
end

"""
    sek(n)

Calculate the standard error of kurtosis for a sample of size `n`.

Computed as `2 × (n−1) × √(6n / ((n−2)(n−3)(n+3)(n+5)))`.

# Arguments

- `n::Int64`: sample size; must be ≥ 4

# Returns

- `Float64`: standard error of kurtosis

# See also

`ses()`
"""
function sek(n::Int64)::Float64
    # validate
    n >= 4 || throw(ArgumentError("n must be ≥ 4."))

    return 2 * (n - 1) * sqrt((6 * n) / ((n - 2) * (n - 3) * (n + 3) * (n + 5)))
end
