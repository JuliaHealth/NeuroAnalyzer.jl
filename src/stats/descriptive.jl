export varp
export varc
export stdp
export stdc
export rng
export mrng
export moe
export arf

"""
    varp(p, n)

Calculate the variance of a proportion.

Computed as `p × (1 − p) / n` (the variance of a binomial proportion estimator).

# Arguments

- `p::Float64`: proportion; must be in `[0, 1]`
- `n::Int64`: number of observations; must be ≥ 1

# Returns

- `Float64`: variance of the proportion

# See also

`stdp()`
"""
function varp(p::Float64, n::Int64)::Float64
    # validate
    _in(p, (0.0, 1.0), "p")
    n >= 1 || throw(ArgumentError("n must be ≥ 1."))

    return (p * (1 - p)) / n
end

"""
    stdp(p, n)

Calculate the standard deviation of a proportion.

Computed as `√(p × (1 − p) / n)`.

# Arguments

- `p::Float64`: proportion; must be in `[0, 1]`
- `n::Int64`: number of observations; must be ≥ 1

# Returns

- `Float64`: standard deviation of the proportion

# See also

`varp()`
"""
function stdp(p::Float64, n::Int64)::Float64
    return sqrt(varp(p, n))
end

"""
    varc(g, x)

Calculate the variance of categorical data using group labels and counts.

# Arguments

- `g::Vector{Int64}`: group labels (e.g. `[0, 1, 2, 3]`)
- `x::Vector{Int64}`: number of subjects per group (e.g. `[2, 8, 27, 45]`); must be the same length as `g`, non-empty, and sum to > 1

# Returns

- `Float64`: variance of the categorical variable

# Notes

Formula: `(Σ(g² × x) − (Σ(g × x))² / Σx) / (Σx − 1)`

# See also

`stdc()`
"""
function varc(g::Vector{Int64}, x::Vector{Int64})::Float64
    # validate
    length(g) > 0 || throw(ArgumentError("g must not be empty."))
    length(g) == length(x) || throw(ArgumentError("g and x must have the same length."))
    n = sum(x)
    n > 1 || throw(ArgumentError("sum(x) must be > 1 (at least two observations needed)."))

    σ2 = (sum(g .^ 2 .* x) - sum(g .* x)^2 / n) / (n - 1)

    return σ2
end

"""
    stdc(g, x)

Calculate the standard deviation of categorical data.

# Arguments

- `g::Vector{Int64}`: group labels (e.g. `[0, 1, 2, 3]`)
- `x::Vector{Int64}`: number of subjects per group; same length as `g`

# Returns

- `Float64`: standard deviation of the categorical variable

# See also

`varc()`
"""
function stdc(g::Vector{Int64}, x::Vector{Int64})::Float64
    return sqrt(varc(g, x))
end

"""
    rng(x)

Calculate the range of an array (maximum − minimum).

# Arguments

- `x::AbstractArray`: input array; must not be empty

# Returns

- `Float64`: range of `x`

# See also

`mrng()`
"""
function rng(x::AbstractArray)::Float64
    length(x) > 0 || throw(ArgumentError("x must not be empty."))

    return Float64(maximum(x) - minimum(x))
end

"""
    mrng(x)

Calculate the midrange of an array: `(maximum(x) + minimum(x)) / 2`.

# Arguments

- `x::AbstractArray`: input array; must not be empty

# Returns

- `Float64`: midrange of `x`

# See also

`rng()`
"""
function mrng(x::AbstractArray)::Float64
    # validate
    length(x) > 0 || throw(ArgumentError("x must not be empty."))

    return Float64((maximum(x) + minimum(x)) / 2)
end

"""
    moe(n)

Calculate the margin of error for a given sample size.

Computed as `1 / √n`: the conservative (`p = 0.5`) 95% margin of error of a proportion, `1.96 × √(0.25 / n) ≈ 1 / √n`.

# Arguments

- `n::Int64`: sample size; must be ≥ 1

# Returns

- `Float64`: margin of error

# See also

`cim()`
"""
function moe(n::Int64)::Float64
    # validate
    n >= 1 || throw(ArgumentError("n must be ≥ 1."))

    return 1 / sqrt(n)
end

"""
    moe(x)

Calculate the margin of error for a data array based on its sample size.

Computed as `1 / √length(x)`.

# Arguments

- `x::AbstractArray`: input array; must not be empty

# Returns

- `Float64`: margin of error

# See also

`cim()`
"""
function moe(x::AbstractArray)::Float64
    # validate
    length(x) > 0 || throw(ArgumentError("x must not be empty."))

    return 1 / sqrt(length(x))
end

"""
    arf(df, var)

Calculate absolute and relative frequencies for a categorical variable.

# Arguments

- `df::DataFrame`: input DataFrame
- `var::Union{Symbol, String}`: column name; must be present in `df` and contain at least 2 distinct values

# Returns

- `Matrix{Float64}`: a `(3 × (k + 1))` matrix where `k = length(unique(x))`:
    - row 1: absolute frequencies per category, total in last column
    - row 2: relative frequencies as proportions, total = 1.0
    - row 3: relative frequencies as percentages, total = 100.0
"""
function arf(df::DataFrame, var::Union{Symbol, String})::Matrix{Float64}
    x = df[!, var]
    uvals = unique(x)
    k = length(uvals)
    k >= 2 || throw(ArgumentError("var must contain at least 2 distinct values."))

    n = length(x)
    m = zeros(3, k + 1)

    for (idx, val) in enumerate(uvals)
        abs_freq = count(==(val), x)
        m[1, idx] = abs_freq
        m[2, idx] = abs_freq / n
        m[3, idx] = 100 * abs_freq / n
    end

    # totals column
    m[1, end] = n
    m[2, end] = 1.0
    m[3, end] = 100.0

    return m
end
