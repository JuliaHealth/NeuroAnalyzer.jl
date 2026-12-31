
# ------------------------------------------------------------------------------
# descriptive statistics shared by summary_stats() and info(obj, :stats)
# ------------------------------------------------------------------------------

const _DESCRIPTIVES = (:mean, :sd, :min, :Q1, :median, :Q3, :max, :skewness, :kurtosis)

# (exact values; rounding is done only when a table is printed); `x` is sorted in place; NaN if
# `x` is empty or contains NaN; excess kurtosis (0: normal distribution)
function _descriptives!(x::Vector{Float64})::NamedTuple{_DESCRIPTIVES, NTuple{9, Float64}}
    (isempty(x) || any(isnan, x)) &&
        return NamedTuple{_DESCRIPTIVES}(ntuple(_ -> NaN, 9))
    m = mean(x)
    # not defined for a single value or, the shape of the distribution, for a constant
    sd = length(x) > 1 ? std(x; mean = m) : NaN
    sk, ku = sd > 0 ? (skewness(x, m), kurtosis(x, m)) : (NaN, NaN)
    sort!(x)
    q1, me, q3 = quantile(x, (0.25, 0.5, 0.75); sorted = true)
    return NamedTuple{_DESCRIPTIVES}((m, sd, x[1], q1, me, q3, x[end], sk, ku))
end

# statistics of a sample without missing values; `n_total`: number of its values with them
function _summary_stats(x_clean::Vector{Float64}, n_total::Int64)
    n = length(x_clean)
    d = _descriptives!(copy(x_clean))
    # standard error and 95% confidence interval (t distribution) of the mean
    se = d.sd / sqrt(n)
    h = n > 1 ? quantile(TDist(n - 1), 0.975) * se : NaN
    return (;
        n, missing = n_total - n, d.mean, d.sd, se, ci_l = d.mean - h, ci_u = d.mean + h,
        d.min, d.Q1, d.median, d.Q3, d.max, d.skewness, d.kurtosis,
    )
end

# ------------------------------------------------------------------------------
# internal helpers shared by the matrix and varargs methods
# ------------------------------------------------------------------------------

"""Build the shared summary DataFrame, calling `get_data(idx)` per group."""
function _build_summary_df(get_data::Function, g::Vector{String})::DataFrame
    st = map(eachindex(g)) do idx
        x_clean, n_total = get_data(idx)
        isempty(x_clean) &&
            throw(ArgumentError("Group $(g[idx]) has no non-missing observations."))
        return _summary_stats(x_clean, n_total)
    end
    return DataFrames.insertcols!(DataFrame(st), 1, :group => g)
end

"""Print the summary table: statistics (rows) of each group (columns)."""
function _print_summary_table(g::Vector{String}, df::DataFrame, d::Int64)
    k = names(df)[2:end]
    l = replace(k, "ci_l" => "95% CI: lower", "ci_u" => "95% CI: upper")
    return make_table(;
        digits = d,
        header = Matrix{String}(reshape(["group"; g], 1, :)),
        data = Any[l permutedims(Matrix{Any}(df[!, k]))],
    )
end

export summary_stats

"""
    summary_stats(x; <keyword arguments>)

Return summary statistics for a single vector, printing a formatted table.

# Arguments

- `x::AbstractVector`: input data; may contain `Missing` or `NaN` values (removed before computation)
- `g::String=""`: optional group label shown in the table header
- `d::Int64=4`: number of decimal places shown in the table (returned values are not rounded)

# Returns

Named tuple:

- `n::Int64`: number of observations (without missing values)
- `missing::Int64`: number of missing / NaN values
- `mean::Float64`: mean
- `sd::Float64`: standard deviation
- `se::Float64`: standard error of the mean
- `ci_l::Float64`, `ci_u::Float64`: 95% confidence interval of the mean (t distribution)
- `min::Float64`: minimum
- `Q1::Float64`: first quartile (25th percentile)
- `median::Float64`: median
- `Q3::Float64`: third quartile (75th percentile)
- `max::Float64`: maximum
- `skewness::Float64`: skewness (0: symmetric distribution)
- `kurtosis::Float64`: excess kurtosis (0: normal distribution)

The mean with its SD describes a sample with an approximately normal distribution; if the skewness or the kurtosis is large, report the median and the quartiles.

# See also

`info()`

# Examples

```julia
summary_stats(randn(50); g = "A")
```
"""
function summary_stats(
    x::AbstractVector;
    g::String = "",
    d::Int64 = 4,
)::@NamedTuple{
    n::Int64,
    missing::Int64,
    mean::Float64,
    sd::Float64,
    se::Float64,
    ci_l::Float64,
    ci_u::Float64,
    min::Float64,
    Q1::Float64,
    median::Float64,
    Q3::Float64,
    max::Float64,
    skewness::Float64,
    kurtosis::Float64,
}
    # remove NaNs
    x_clean = rmna(x)
    # validate
    length(x_clean) > 0 || throw(ArgumentError("No non-missing observations remain in x."))

    st = _summary_stats(x_clean, length(x))
    _print_summary_table([g], DataFrames.insertcols!(DataFrame([st]), 1, :group => g), d)

    return st
end

"""
    summary_stats(x; <keyword arguments>)

Return summary statistics for each column of a matrix, printing a formatted table.

# Arguments

- `x::AbstractMatrix`: data matrix; each column is treated as one group. may contain `Missing` or `NaN` values
- `g::Vector{String}`: group labels; length must equal `size(x, 2)`
- `d::Int64=3`: number of decimal places shown in the table (returned values are not rounded)

# Returns

- `DataFrame`: one row per group with the columns `:group` and `:n`, `:missing`, `:mean`, `:sd`, `:se`, `:ci_l`, `:ci_u`, `:min`, `:Q1`, `:median`, `:Q3`, `:max`, `:skewness`, `:kurtosis` (see `summary_stats(x)`)

# See also

`info()`

# Examples

```julia
summary_stats(randn(50, 2); g = ["A", "B"])
```
"""
function summary_stats(
    x::AbstractMatrix;
    g::Vector{String},
    d::Int64 = 3,
)::DataFrame
    # validate
    length(g) == size(x, 2) || throw(
        ArgumentError("length(g) ($(length(g))) must equal size(x, 2) ($(size(x, 2)))."),
    )

    df = _build_summary_df(g) do idx
        return rmna(x[:, idx]), length(x[:, idx])
    end

    _print_summary_table(g, df, d)

    return df
end

"""
    summary_stats(x1, x2, xs...; <keyword arguments>)

Return summary statistics for two or more data vectors (groups), printing a formatted table. The groups may have different sizes.

# Arguments

- `x1, x2, xs...::AbstractArray`: two or more data vectors (passed as positional arguments); may contain `Missing` or `NaN` values
- `g::Vector{String}`: group labels; length must equal the number of vectors
- `d::Int64=3`: number of decimal places shown in the table (returned values are not rounded)

# Returns

- `DataFrame`: one row per group with the columns `:group` and `:n`, `:missing`, `:mean`, `:sd`, `:se`, `:ci_l`, `:ci_u`, `:min`, `:Q1`, `:median`, `:Q3`, `:max`, `:skewness`, `:kurtosis` (see `summary_stats(x)`)

# See also

`info()`

# Examples

```julia
summary_stats(randn(50), randn(40); g = ["A", "B"])
```
"""
function summary_stats(
    x1::AbstractArray,
    x2::AbstractArray,
    xs::AbstractArray...;
    g::Vector{String},
    d::Int64 = 3,
)::DataFrame
    x = (x1, x2, xs...)
    # validate
    length(g) == length(x) || throw(
        ArgumentError(
            "length(g) ($(length(g))) must equal the number of arrays ($(length(x))).",
        ),
    )

    df = _build_summary_df(g) do idx
        return rmna(vec(x[idx])), length(x[idx])
    end

    _print_summary_table(g, df, d)

    return df
end
