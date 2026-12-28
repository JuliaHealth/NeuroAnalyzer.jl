export distance
export count_thresh
export cmp_stat
export permute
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
    count_thresh(x; <keyword arguments>)

Threshold a matrix and count the number of elements satisfying the condition.

# Arguments

- `x::AbstractMatrix`: input matrix
- `t::Real`: threshold value
- `t_type::Symbol=:g`: thresholding rule:
    - `:eq`:  `x == t`
    - `:geq`: `x ≥ t`
    - `:leq`: `x ≤ t`
    - `:g`:   `x > t`
    - `:l`:   `x < t`

# Returns

Named tuple:

- `x_t::Matrix{Bool}`: boolean mask; `true` where the condition holds
- `n::Int64`: number of elements satisfying the condition

# Examples

```julia
c = count_thresh(rand(10, 10); t = 0.5, t_type = :geq)
c.n
```
"""
function count_thresh(
    x::AbstractMatrix;
    t::Real,
    t_type::Symbol = :g,
)::@NamedTuple{x_t::Matrix{Bool}, n::Int64}
    # validate
    _check_var(t_type, [:eq, :geq, :leq, :g, :l], "t_type")

    x_t = if t_type === :eq
        x .== t
    elseif t_type === :g
        x .> t
    elseif t_type === :geq
        x .>= t
    elseif t_type === :l
        x .< t
    elseif t_type === :leq
        x .<= t
    end

    return (x_t = Matrix{Bool}(x_t), n = count(x_t))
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

`permute()`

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
    permute(s, n; <keyword arguments>)

Generate `n` cyclic permutations of a signal vector.

Each permutation randomly selects a split point and rotates the vector (moves the tail before the head).

# Arguments

- `s::AbstractVector`: input signal vector; must contain at least 2 elements
- `n::Int64`: number of permutations; must be ≥ 1
- `rng::AbstractRNG=Random.default_rng()`: random number generator (e.g. `Random.Xoshiro(1)` for reproducible results)

# Returns

- `Matrix{Float64}`: matrix, shape (n, length(s))

# See also

`perm_cmp()`, `cluster_perm()`

# Examples

```julia
p = permute(randn(100), 10)
```
"""
function permute(
    s::AbstractVector,
    n::Int64;
    rng::AbstractRNG = Random.default_rng(),
)::Matrix{Float64}
    # validate
    n >= 1 || throw(ArgumentError("n must be ≥ 1."))
    length(s) >= 2 || throw(ArgumentError("s must contain at least 2 elements."))

    # pre-allocate output
    s_new = zeros(n, length(s))
    for idx = 1:n
        x = rand(rng, 2:length(s))
        @views s_new[idx, 1:(end - x + 1)] .= s[x:end]
        @views s_new[idx, (end - x + 2):end] .= s[1:(x - 1)]
    end

    return s_new
end

"""
    permute(s, n; <keyword arguments>)

Generate `n` cyclic permutations of each row of a 2- or 3-D array.

Each permutation randomly selects a split point along the second axis and rotates that row cyclically.

# Arguments

- `s::AbstractArray`: input array; must be 2- or 3-dimensional, with at least 2 elements along the second axis
- `n::Int64`: number of permutations; must be ≥ 1
- `rng::AbstractRNG=Random.default_rng()`: random number generator (e.g. `Random.Xoshiro(1)` for reproducible results)

# Returns

- `Array{Float64, 3}`: shape (n × size(s,1) × size(s,2)) for 2-D input
- `Array{Float64, 4}`: shape (n × size(s,1) × size(s,2) × size(s,3)) for 3-D input

# See also

`perm_cmp()`, `cluster_perm()`
"""
function permute(
    s::AbstractArray,
    n::Int64;
    rng::AbstractRNG = Random.default_rng(),
)::Union{Array{Float64, 3}, Array{Float64, 4}}
    # validate
    n >= 1 || throw(ArgumentError("n must be ≥ 1."))
    2 <= ndims(s) <= 3 ||
        throw(ArgumentError("permute() only supports 2- and 3-dimensional arrays."))
    size(s, 2) >= 2 || throw(ArgumentError("Second dimension of s must be ≥ 2."))

    ncols = size(s, 2)
    # all split points are drawn first: the result does not depend on the number of threads
    split_points = rand(rng, 2:ncols, n, size(s, 1), size(s, 3))

    if ndims(s) == 2
        nrows = size(s, 1)
        s_new = zeros(n, nrows, ncols)

        # Thread over permutations (outer loop): each idx1 writes to a unique
        # s_new[idx1, :, :] slice → zero contention between threads
        @inbounds Threads.@threads for idx in CartesianIndices((n, nrows))
            idx1, idx2 = idx[1], idx[2]
            x = split_points[idx1, idx2, 1]
            s_new[idx1, idx2, 1:(ncols - x + 1)] .= @view s[idx2, x:end]
            s_new[idx1, idx2, (ncols - x + 2):end] .= @view s[idx2, 1:(x - 1)]
        end

    elseif ndims(s) == 3
        nrows = size(s, 1)
        ep_n = size(s, 3)
        s_new = zeros(n, nrows, ncols, ep_n)

        # Thread over permutations: each idx1 writes to s_new[idx1, :, :, :]
        # the two inner loops are sequential (short; threading would add overhead)
        @inbounds Threads.@threads for idx in CartesianIndices((n, ep_n))
            idx1, ep_idx = idx[1], idx[2]
            for idx2 = 1:nrows
                x = split_points[idx1, idx2, ep_idx]
                s_new[idx1, idx2, 1:(ncols - x + 1), ep_idx] .= @view s[idx2, x:end, ep_idx]
                s_new[idx1, idx2, (ncols - x + 2):end, ep_idx] .=
                    @view s[idx2, 1:(x - 1), ep_idx]
            end
        end
    end

    return s_new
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
