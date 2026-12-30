export bootstrap_ci
export bootstrap_stat

# `n1` bootstrap means (rows) of the columns of `s`: averages of `n2` columns drawn with
# replacement, as a matrix product of `s` and the number of times each column was drawn
function _bootstrap_means(
    s::AbstractMatrix,
    n1::Int64,
    n2::Int64;
    rng::AbstractRNG = Random.default_rng(),
)::Matrix{Float64}
    if all(isfinite, s)
        w = zeros(size(s, 2), n1)
        for i = 1:n1, j in rand(rng, axes(s, 2), n2)
            w[j, i] += 1.0
        end
        return permutedims(Matrix{Float64}(s) * w) ./ n2
    end
    # missing values: only the columns that were drawn are used
    m = zeros(n1, size(s, 1))
    for i = 1:n1
        m[i, :] = mean(@view(s[:, rand(rng, axes(s, 2), n2)]); dims = 2)
    end
    return m
end

"""
    bootstrap_ci(s; <keyword arguments>)

Calculate a bootstrap confidence interval for a signal matrix.

Algorithm:
1. Stage 1 (`n1` iterations): randomly draw `n2` epochs (with replacement), average them → produces `n1` bootstrap mean traces.
2. Stage 2: for each time point, sort the `n1` bootstrap means and take the `cl/2` and `1 − cl/2` quantiles as the lower and upper CI bounds.

# Arguments

- `s::AbstractMatrix`: signal matrix, shape (samples, epochs)
- `n1::Int64=3000`: number of bootstrap resamples (outer loop); must be ≥ 1
- `n2::Int64=size(s, 2)`: number of epochs drawn per resample (inner loop); must be ≥ 1. The default (the number of epochs in `s`) gives the sampling distribution of the mean of the observed epochs; larger values make the confidence interval too narrow (by a factor of √(n2 / epochs))
- `cl::Float64=0.95`: confidence level; must be in `(0, 1)`
- `rng::AbstractRNG=Random.default_rng()`: random number generator of the bootstrap (e.g. `Random.Xoshiro(1)` for reproducible results)

# Returns

Named tuple:

- `gm::Vector{Float64}`: bootstrap grand mean (averaged across all `n1` resamples)
- `ll::Vector{Float64}`: lower CI bound at each time point
- `ul::Vector{Float64}`: upper CI bound at each time point

# See also

`bootstrap_stat()`

# Examples

```julia
e = epoch(eeg; ep_len = 1)
# samples × epochs of one channel
s = permutedims(trtm(e; ch = "Fz"))
b = bootstrap_ci(s; cl = 0.95)
plot_ci(b.gm, b.ll, b.ul, e.epoch_time)
```
"""
function bootstrap_ci(
    s::AbstractMatrix;
    n1::Int64 = 3000,
    n2::Int64 = size(s, 2),
    cl::Float64 = 0.95,
    rng::AbstractRNG = Random.default_rng(),
)::@NamedTuple{
    gm::Vector{Float64},
    ll::Vector{Float64},
    ul::Vector{Float64},
}
    # validate
    _bin(cl, (0.0, 1.0), "cl")
    n1 > 0 || throw(ArgumentError("n1 must be > 0."))
    n2 > 0 || throw(ArgumentError("n2 must be > 0."))

    # stage 1: build n1 bootstrap mean traces of shape (n1 × time points)
    s_boot = _bootstrap_means(s, n1, n2; rng = rng)

    # stage 2: derive CI bounds from the empirical quantiles of the bootstrap distribution
    ci_l = (1.0 - cl) / 2
    gm = vec(mean(s_boot; dims = 1))
    ll = zeros(size(s_boot, 2))
    ul = zeros(size(s_boot, 2))
    Threads.@threads for tp in axes(s_boot, 2)
        ll[tp], ul[tp] = quantile!(@view(s_boot[:, tp]), (ci_l, 1.0 - ci_l))
    end

    return (; gm, ll, ul)
end

"""
    bootstrap_stat(s; <keyword arguments>)

Calculate a scalar statistic of a signal matrix using bootstrapping.

At each of the `n1` iterations, `n2` epochs are drawn at random (with replacement), averaged into a single trace, and the expression `f` is evaluated on that trace. The result is a distribution of the statistic across bootstrap resamples.

`f` is a function of the trace (e.g. `f = x -> abs(maximum(x))`) or a string holding a Julia expression in which the trace is the variable `obj` (e.g. `f = "abs(maximum(obj))"`).

# Arguments

- `s::AbstractMatrix`: signal matrix, shape (samples, epochs)
- `n1::Int64=3000`: number of bootstrap resamples; must be ≥ 1
- `n2::Int64=size(s, 2)`: number of epochs drawn per resample; must be ≥ 1. The default (the number of epochs in `s`) gives the sampling distribution of the mean of the observed epochs; larger values make the confidence interval too narrow (by a factor of √(n2 / epochs))
- `f::Union{Function, String}`: statistic evaluated on each bootstrap mean trace: a function, or a Julia expression using `obj` as the current trace vector
- `rng::AbstractRNG=Random.default_rng()`: random number generator of the bootstrap (e.g. `Random.Xoshiro(1)` for reproducible results)

# Returns

- `AbstractVector`: bootstrap distribution of the statistic; length `n1`

# See also

`bootstrap_ci()`

# Examples

```julia
e = epoch(eeg; ep_len = 1)
s = permutedims(trtm(e; ch = "Fz"))
b = bootstrap_stat(s; f = "maximum(abs.(obj))")
```
"""
function bootstrap_stat(
    s::AbstractMatrix;
    n1::Int64 = 3000,
    n2::Int64 = size(s, 2),
    f::Union{Function, String},
    rng::AbstractRNG = Random.default_rng(),
)::AbstractVector
    # validate
    n1 > 0 || throw(ArgumentError("n1 must be > 0."))
    n2 > 0 || throw(ArgumentError("n2 must be > 0."))

    # a string expression is compiled once into a function of `obj`
    fn = if f isa String
        ex = try
            Meta.parse(f)
        catch err
            throw(ArgumentError("Cannot parse expression `f`: $err"))
        end
        eval(:(obj -> $ex))
    else
        f
    end
    apply_f(x) = Base.invokelatest(fn, x)

    # dry run on the first epoch to infer the output type and validate f
    s_boot_tmp = try
        apply_f(s[:, 1])
    catch err
        throw(ArgumentError("Formula dry-run failed. Check expression `f`. Error: $err"))
    end
    result = Vector{typeof(s_boot_tmp)}(undef, n1)

    # initialize progress bar
    progbar = Progress(n1; dt = 1, barlen = 20, color = :white, enabled = _progress_bar())

    # evaluate the statistic on the means of n2 epochs drawn with replacement
    s_boot = permutedims(_bootstrap_means(s, n1, n2; rng = rng))
    for idx1 = 1:n1
        result[idx1] = apply_f(s_boot[:, idx1])
        _progress_bar() && next!(progbar)
    end
    _progress_bar() && finish!(progbar)

    return result
end
