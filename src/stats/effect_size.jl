export effect_size

"""
    effect_size(x, y; <keyword arguments>)

Standardized mean difference (Cohen's d or Hedges' g) at every point (e.g. channel × time point) of the data, with its confidence interval. Observations (subjects, epochs) are along the first dimension; `NaN` values are left out of their point (paired data: the pair).

- `effect_size(x)`: one sample: (mean − `mu`) / SD
- `effect_size(x, y)`: independent samples: difference of the means / pooled SD; unequal variances (`equal_var = false`): / square root of the mean of the two variances
- `effect_size(x, y; paired = true)`: paired samples: mean / SD of the differences (d of the differences, d_z)

# Arguments

- `x::AbstractArray{<:Real}`: observations × points (e.g. subjects × channels × time points), or a vector of observations
- `y::Union{Nothing, AbstractArray{<:Real}}=nothing`: second sample
- `type::Symbol=:g`: effect size: `:d` (Cohen's d) or `:g` (Hedges' g: d corrected for its bias in small samples)
- `paired::Bool=false`: if `true`, paired samples
- `equal_var::Bool=true`: if `false`, independent samples with unequal variances (see `mass_ttest()`)
- `mu::Real=0`: reference mean (one sample and paired samples)
- `cl::Float64=0.95`: confidence level; must be in `(0, 1)`

# Returns

Named tuple:

- `es::Array{Float64}`: effect size, shape: the dimensions of `x` without the first
- `lo::Array{Float64}`, `hi::Array{Float64}`: limits of the confidence interval
- `type::Symbol`, `cl::Float64`

# Notes

The confidence intervals are exact for normally distributed data: they are calculated from the noncentral t distribution (unequal variances: approximate, with the degrees of freedom of Welch's t-test). They are intervals of single points, not corrected for the number of points (for simultaneous intervals use e.g. `cl = 1 - 0.05 / number of points`).

d_z of paired data depends on the correlation of the two conditions: it must not be compared with d of independent groups (Lakens 2013).

# See also

`mass_ttest()`, `mass_anova()`, `study_stats()`, `study_values()`

# Examples

```julia
# subjects × channels × time points
x = randn(12, 19, 50) .+ 0.5
y = randn(12, 19, 50)
e = effect_size(x, y; paired = true)
e.es[3, 10], e.lo[3, 10], e.hi[3, 10]
```

# References

1. Hedges LV. Distribution theory for Glass's estimator of effect size and related estimators. J Educ Stat. 1981;6(2):107-128.
2. Lakens D. Calculating and reporting effect sizes to facilitate cumulative science: a practical primer for t-tests and ANOVAs. Front Psychol. 2013;4:863.
"""
function effect_size(
    x::AbstractArray{<:Real},
    y::Union{Nothing, AbstractArray{<:Real}} = nothing;
    type::Symbol = :g,
    paired::Bool = false,
    equal_var::Bool = true,
    mu::Real = 0,
    cl::Float64 = 0.95,
)::NamedTuple
    _check_var(type, [:d, :g], "type")
    _bin(cl, (0.0, 1.0), "cl")
    sz = size(x)[2:end]
    isnothing(y) || size(y)[2:end] == sz ||
        throw(ArgumentError("x and y must have the same dimensions (except observations)."))
    paired && isnothing(y) && throw(ArgumentError("paired requires two samples."))
    equal_var || !isnothing(y) && !paired ||
        throw(ArgumentError("equal_var is used with independent samples."))
    if isnothing(y) || paired
        D = _mt_mat(x)
        if paired
            size(x, 1) == size(y, 1) || throw(
                ArgumentError("Paired samples must have the same number of observations."),
            )
            D = D .- _mt_mat(y)
        end
        t, df = _mt_t1(D, mu)
        scale = @. 1 / sqrt(df + 1)
    else
        mu == 0 || throw(ArgumentError("mu is not used with independent samples."))
        A, B = _mt_mat(x), _mt_mat(y)
        t, df = _mt_t2(A, B; equal_var)
        ns = M -> vec(count(!isnan, M; dims = 1))
        scale =
            equal_var ? sqrt.(1 ./ ns(A) .+ 1 ./ ns(B)) : _mt_welch_scale(A, B)
    end
    return _es_result(type, cl, sz, _es_d(t, df, scale, type, cl)...)
end

"""
    effect_size(r; <keyword arguments>)

Effect sizes with confidence intervals of the result of a test, at every point (e.g. channel × time point): standardized mean difference (Cohen's d, Hedges' g), partial η² or the (partial) correlation coefficient.

# Arguments

- `r::NamedTuple`: result of `study_stats()` (also one of `study_contrasts().stats`) or `study_avg_stats()`, of `mass_anova_rm()`, or one effect of `mass_anova(x; between, within, covariates)` or `mass_anova_mixed()`, e.g. `a.group_x_stimulus`
- `type::Symbol=:auto`: effect size:
    - `:g`: Hedges' g: d corrected for its bias in small samples (default of effects tested with the t statistic)
    - `:d`: Cohen's d: difference of the means divided by the standard deviation: between subjects: the (pooled) SD within the groups, for Welch's t-test the square root of the mean of the two variances; within subjects: the SD of the differences (d_z); interactions: the difference of the differences, also divided by their SD; with covariates: adjusted means and the residual SD. Positive: the first level > the second (as the t statistic)
    - `:eta2`: partial η²: the proportion of the variance explained by the effect, of the variance not explained by the other effects (default of effects tested with the F statistic; not for Welch's t-test)
    - `:r`: (partial) correlation coefficient (default of effects of covariates with 1 degree of freedom)
- `cl::Float64=0.95`: confidence level; must be in `(0, 1)`

# Returns

Named tuple:

- `es::Array{Float64}`: effect size, shape as the statistic (`study_avg_stats()`: a number)
- `lo::Array{Float64}`, `hi::Array{Float64}`: limits of the confidence interval
- `type::Symbol`, `cl::Float64`

# Notes

The confidence intervals of d and g are calculated from the noncentral t distribution, of partial η² from the noncentral F distribution (Steiger 2004), of r with Fisher's Z transformation. They are intervals of single points, not corrected for the number of points. The lower limit of partial η² is 0 if the effect is not significant at (1 − `cl`) / 2; the interval that corresponds to the F-test at α = 0.05 is that with `cl = 0.9`. For within-subject effects with more than 2 levels they assume sphericity.

Linear mixed models (`mass_lmm()`, `study_stats(...; model = :lmm)`) have no generally accepted standardized effect size: use their estimates in the units of the data (`est`, `se`).

Partial η² overestimates the effect in small samples: without any effect its mean is df1 / (df1 + df2).

The effect size at a significant point, or the mean in a significant cluster, is overestimated, because the points were selected by the test (circular analysis, Kriegeskorte et al. 2009). For an estimate without this bias, use channels and time windows chosen before the analysis (`ch`, `windows` of `study_stats()`).

# See also

`study_stats()`, `study_avg_stats()`, `mass_anova()`, `plot_study_stats()`

# Examples

```julia
# mean amplitudes at Cz in a time window
st = study_stats(study, :avg; factor = :condition, ch = "Cz", windows = [(0.3, 0.5)],
    correction = :none)
e = effect_size(st)
e.es[], e.lo[], e.hi[]
# map of Hedges' g
st = study_stats(study, :avg; factor = :condition)
plot_study_stats(st; value = :g)
# partial η²
a = mass_anova(randn(12, 2, 3, 50); within = (stimulus = 2, attention = 3))
effect_size(a.stimulus_x_attention).es
```

# References

1. Steiger JH. Beyond the F test: effect size confidence intervals and tests of close fit in the analysis of variance and contrast analysis. Psychol Methods. 2004;9(2):164-182.
2. Lakens D. Calculating and reporting effect sizes to facilitate cumulative science: a practical primer for t-tests and ANOVAs. Front Psychol. 2013;4:863.
3. Kriegeskorte N, Simmons WK, Bellgowan PSF, Baker CI. Circular analysis in systems neuroscience: the dangers of double dipping. Nat Neurosci. 2009;12(5):535-540.
"""
function effect_size(r::NamedTuple; type::Symbol = :auto, cl::Float64 = 0.95)::NamedTuple
    _bin(cl, (0.0, 1.0), "cl")
    q = _es_stat(r)
    type = _es_type(q, type)
    e = _es_result(type, cl, q.sz, _es_calc(q, type, cl)...)
    # one test
    return haskey(r, :estimates) ? merge(e, (es = e.es[], lo = e.lo[], hi = e.hi[])) : e
end

# names of the effect sizes (plots)
const _ES_NAMES = Dict(:d => "Cohen's d", :g => "Hedges' g", :eta2 => "partial η²")

# effect size of every point without the confidence interval
function _es_points(r::NamedTuple, type::Symbol)::Array{Float64}
    q = _es_stat(r)
    return reshape(_es_calc(q, _es_type(q, type), nothing)[1], q.sz)
end

_es_result(type::Symbol, cl::Float64, sz::Tuple, es, lo, hi) =
    (; es = reshape(es, sz), lo = reshape(lo, sz), hi = reshape(hi, sz), type, cl)

# statistics of a result at every point (vectors): `f`: F, `t`: signed t, `df1`, `df2`: degrees of
# freedom (without the sphericity correction), `scale`: d = t × scale, `r`: correlation (empty: not
# available); `sz`: shape of the points
function _es_stat(r::NamedTuple)::NamedTuple
    none = Float64[]
    haskey(r, :icc) && throw(
        ArgumentError(
            "Standardized effect sizes of linear mixed models are not available: see est and se (the effect in the units of the data).",
        ),
    )
    if haskey(r, :stat) && haskey(r, :d_scale)
        # study_stats()
        s = vec(r.stat)
        t = _study_stats_t(r)
        return (; sz = size(r.stat), f = t ? s .^ 2 : s, t = t ? s : none,
            df1 = vec(r.df1), df2 = vec(r.df2), scale = vec(r.d_scale), r = vec(r.r),
            welch = r.test === :ttest_welch)
    elseif haskey(r, :estimates) && haskey(r, :stat)
        # study_avg_stats()
        n, k = r.estimates.n, length(r.levels)
        t = k == 2
        w = r.test in (:ttest_paired, :anova_rm)
        df2 = w ? (k - 1) * (n[1] - 1) : sum(n) - k
        return (; sz = (), f = [t ? r.stat^2 : r.stat], t = t ? [r.stat] : none,
            df1 = [k - 1.0], df2 = [Float64(df2)],
            scale = t ? [sqrt(w ? 1 / n[1] : 1 / n[1] + 1 / n[2])] : none, r = none)
    elseif all(k -> haskey(r, k), (:f, :df1, :df2))
        # mass_anova(), mass_anova_rm(), one effect
        ep = haskey(r, :eps) ? vec(r.eps) : ones(length(r.f))
        return (; sz = size(r.f), f = Float64.(vec(r.f)), t = none, df1 = vec(r.df1) ./ ep,
            df2 = vec(r.df2) ./ ep, scale = none, r = haskey(r, :r) ? vec(r.r) : none)
    end
    return throw(
        ArgumentError(
            "r must be a result of study_stats(), study_avg_stats() or mass_anova_rm(), or one effect of mass_anova() or mass_anova_mixed().",
        ),
    )
end

# type of the effect size (`:auto`: the default), available for the statistics `q`
function _es_type(q::NamedTuple, type::Symbol)::Symbol
    # unequal variances: no common variance that the effect explains
    av = get(q, :welch, false) ? Symbol[] : [:eta2]
    isempty(q.r) || pushfirst!(av, :r)
    isempty(q.scale) || prepend!(av, [:g, :d])
    type === :auto && return av[1]
    _check_var(type, [:g, :d, :eta2, :r], "type")
    type in av ||
        throw(ArgumentError("Effect size of this test: $(join(repr.(av), ", "))."))
    return type
end

# effect size and the limits of its confidence interval (`cl = nothing`: without them)
function _es_calc(q::NamedTuple, type::Symbol, cl::Union{Nothing, Float64})
    (; f, df1, df2) = q
    type in (:d, :g) && return _es_d(q.t, df2, q.scale, type, cl)
    if type === :r
        es = q.r
        isnothing(cl) && return es, Float64[], Float64[]
        z = cl2z(cl)
        h = [d > 1 ? z / sqrt(d - 1) : NaN for d in df2]
        return es, tanh.(atanh.(es) .- h), tanh.(atanh.(es) .+ h)
    end
    es = @. f * df1 / (f * df1 + df2)
    isnothing(cl) && return es, Float64[], Float64[]
    # noncentrality → proportion of the variance
    lim(p) = _mt_map(f, df1, df2) do x, a, b
        l = _ncp_f(x, a, b, p)
        return l / (l + a + b + 1)
    end
    return es, lim((1 + cl) / 2), lim((1 - cl) / 2)
end

function _es_d(
    t::AbstractVector, df::AbstractVector, scale::AbstractVector, type::Symbol,
    cl::Union{Nothing, Float64},
)
    # Hedges' correction of the bias: the mean of the noncentral t distribution is the noncentrality
    # parameter / correction
    k =
        type === :d ? scale :
        scale ./ _mt_map(d -> d > 1 ? mean(Distributions.NoncentralT(d, 1)) : NaN, df)
    isnothing(cl) && return t .* k, Float64[], Float64[]
    lim(p) = _mt_map((x, d) -> _ncp_t(x, d, p), t, df) .* k
    return t .* k, lim((1 + cl) / 2), lim((1 - cl) / 2)
end

# noncentrality parameter of the t distribution with P(T ≤ t) = `p` (decreases with the parameter)
function _ncp_t(t::Float64, df::Float64, p::Float64)::Float64
    (isfinite(t) && df > 0) || return NaN
    fn = l -> cdf(Distributions.NoncentralT(df, l), t)
    h = 3 * sqrt(1 + t^2 / (2 * df))
    a, b = t - h, t + h
    while fn(a) < p
        a -= h
    end
    while fn(b) > p
        b += h
    end
    return _bisect(fn, a, b, p)
end

# the same for the F distribution; 0 if P(F ≤ f) < `p` without an effect
function _ncp_f(f::Float64, df1::Float64, df2::Float64, p::Float64)::Float64
    (isfinite(f) && df1 > 0 && df2 > 0) || return NaN
    cdf(Distributions.FDist(df1, df2), f) <= p && return 0.0
    fn = l -> cdf(Distributions.NoncentralF(df1, df2, l), f)
    b = df1 * f + 10
    while fn(b) > p
        b *= 2
    end
    return _bisect(fn, 0.0, b, p)
end

# `x` in (`a`, `b`) with `fn(x) = p`, `fn` decreases
function _bisect(fn, a::Float64, b::Float64, p::Float64)::Float64
    while b - a > 1e-9 * max(1.0, abs(a), abs(b))
        c = (a + b) / 2
        fn(c) > p ? (a = c) : (b = c)
    end
    return (a + b) / 2
end
