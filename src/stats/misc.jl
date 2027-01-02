export distance
export cmp_stat
export rmna

"""
    distance(p1, p2)

Calculate the Euclidean distance between two points (2-D, 3-D, …).

# Arguments

- `p1::NTuple{N, Real}`: first point, e.g. `(x₁, y₁)`
- `p2::NTuple{N, Real}`: second point; same number of coordinates as `p1`

# Returns

- `Float64`: Euclidean distance `√(Σ(p2ᵢ − p1ᵢ)²)`

# See also

`l2()`
"""
function distance(p1::NTuple{N, Real}, p2::NTuple{N, Real})::Float64 where {N}
    return sqrt(sum(abs2, p2 .- p1))
end

"""
    cmp_stat(stat_dist, v; <keyword arguments>)

Calculate the proportion of elements in a statistic distribution that are greater or lesser than a given value.

# Arguments

- `stat_dist::AbstractVector`: distribution of statistic values; must not be empty
- `v::Real`: reference statistic value
- `type::Symbol=:g`: Comparison direction:
    - `:g`: proportion of elements > `v`
    - `:l`: proportion of elements < `v`

# Returns

- `Float64`: proportion of elements satisfying the condition

# See also

`mass_perm()`

# Examples

```julia
# proportion of a null distribution above the observed value
p = cmp_stat(randn(1000), 1.96; type = :g)
```
"""
function cmp_stat(stat_dist::AbstractVector, v::Real; type::Symbol = :g)::Float64
    # validate
    _check_var(type, [:g, :l], "type")
    length(stat_dist) > 0 || throw(ArgumentError("stat_dist must not be empty."))

    if type === :g
        return count(>(v), stat_dist) / length(stat_dist)
    elseif type === :l
        return count(<(v), stat_dist) / length(stat_dist)
    end
end

"""
    rmna(x)

Return a copy of `x` with all `NaN` and `Missing` values removed.

# Arguments

- `x::AbstractVector`: input vector; may contain `Float64`, `Missing`, or `NaN`

# Returns

- `Vector{Float64}`: filtered vector converted to `Float64`

# Examples

```julia
rmna([1, NaN, 3])
```
"""
function rmna(x::AbstractVector)::Vector{Float64}
    # filter missing first (type-level), then NaN (value-level)
    x_clean = collect(skipmissing(x))

    return Float64.(Base.filter(!isnan, x_clean))
end
