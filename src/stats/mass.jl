export p_adjust
export mass_ttest
export mass_anova
export mass_anova_rm
export mass_anova_mixed

"""
    p_adjust(p; <keyword arguments>)

Adjust p-values for multiple comparisons. `NaN` values are ignored (and kept).

# Arguments

- `p::AbstractArray{<:Real}`: p-values (any shape, e.g. channels × time points)
- `method::Symbol=:fdr`: method:
    - `:bonferroni`: Bonferroni (family-wise error rate)
    - `:holm`: Holm step-down (family-wise error rate, more powerful than Bonferroni)
    - `:fdr`: Benjamini-Hochberg (false discovery rate, independent or positively dependent tests)
    - `:by`: Benjamini-Yekutieli (false discovery rate, any dependence)
    - `:bky`: two-stage Benjamini-Krieger-Yekutieli (false discovery rate, independent tests): the number of true null hypotheses is estimated in the first stage, so it is more powerful than `:fdr` if many tests are significant

# Returns

- `Array{Float64}`: adjusted p-values (same shape as `p`), at most 1: the smallest level at which the test is significant

# Notes

With `:bky`, if most of the tests are significant, the adjusted p-value may be smaller than the p-value, i.e. a test with p > 0.05 may be significant at the false discovery rate of 0.05. If few tests are significant, `:bky` is slightly more conservative than `:fdr`.

# See also

`mass_anova()`, `mass_anova_rm()`, `mass_anova_mixed()`, `mass_ttest()`, `mass_perm()`

# Examples

```julia
r = mass_ttest(x, y)
p_fdr = p_adjust(r.p; method = :fdr)
```

# References

1. Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. Journal of the Royal Statistical Society: Series B, 57(1), 289-300.
2. Benjamini, Y., & Yekutieli, D. (2001). The control of the false discovery rate in multiple testing under dependency. The Annals of Statistics, 29(4), 1165-1188.
3. Benjamini, Y., Krieger, A. M., & Yekutieli, D. (2006). Adaptive linear step-up procedures that control the false discovery rate. Biometrika, 93(3), 491-507.
"""
function p_adjust(p::AbstractArray{<:Real}; method::Symbol = :fdr)::Array{Float64}
    _check_var(method, [:bonferroni, :holm, :fdr, :by, :bky], "method")
    out = fill(NaN, size(p))
    idx = findall(!isnan, p)
    m = length(idx)
    m == 0 && return out
    v = Float64[p[i] for i in idx]
    all(x -> 0 <= x <= 1, v) || throw(ArgumentError("p-values must be in [0, 1]."))
    adj = similar(v)
    if method === :bonferroni
        adj .= min.(1.0, v .* m)
    elseif method === :holm
        o = sortperm(v)
        running = 0.0
        for k = 1:m
            running = max(running, (m - k + 1) * v[o[k]])
            adj[o[k]] = min(1.0, running)
        end
    elseif method === :bky
        # two stages at the level q' = q / (1 + q): r tests are rejected by
        # Benjamini-Hochberg at q', then Benjamini-Hochberg at q' * m / (m - r)
        o = sortperm(v)
        # a: Benjamini-Hochberg adjusted p-values, ascending
        a = v[o] .* m ./ (1:m)
        for k = (m - 1):-1:1
            a[k] = min(a[k], a[k + 1])
        end
        # with r rejections in the first stage (q' ≥ a[r]), test k is rejected if
        # a[k] ≤ q' * m / (m - r); g[r]: the largest a[k] rejected at q' = a[r]
        g = [r == m ? Inf : a[r] * m / (m - r) for r = 1:m]
        for k = 1:m
            # the smallest q' at which test k is rejected
            r = searchsortedfirst(g, a[k])
            q = min(a[r], a[k] * (m - r + 1) / m)
            adj[o[k]] = q < 0.5 ? q / (1 - q) : 1.0
        end
    else
        # Benjamini-Hochberg; Benjamini-Yekutieli: multiplied by the harmonic sum
        c = method === :by ? sum(1 / k for k = 1:m) : 1.0
        o = sortperm(v)
        running = 1.0
        for k = m:-1:1
            running = min(running, v[o[k]] * m * c / k)
            adj[o[k]] = min(1.0, running)
        end
    end
    for (k, i) in enumerate(idx)
        out[i] = adj[k]
    end
    return out
end

"""
    mass_ttest(x, y; <keyword arguments>)

Mass-univariate t-test: a t-test at every point (e.g. channel × time point) of the data. Observations (subjects, epochs) are along the first dimension; the other dimensions are tested point by point. `NaN` values (e.g. bad channels) are left out of the test of their point (for the paired test: the pair).

- `mass_ttest(x)`: one-sample t-test (`mean(x) = mu`)
- `mass_ttest(x, y)`: independent two-sample t-test (Student, `equal_var = true`, or Welch)
- `mass_ttest(x, y; paired = true)`: paired t-test (one-sample test of `x - y`)

The p-values are not corrected for multiple comparisons: see `p_adjust()` and `mass_perm()`.

# Arguments

- `x::AbstractArray{<:Real}`: observations × points (e.g. subjects × channels × time points)
- `y::Union{Nothing, AbstractArray{<:Real}}=nothing`: second sample (the same shape, except the number of observations of an independent sample)
- `paired::Bool=false`: if `true`, paired t-test
- `mu::Real=0`: mean under the null hypothesis (one-sample and paired tests)
- `equal_var::Bool=true`: if `false`, Welch's t-test (independent samples)
- `tail::Symbol=:both`: alternative hypothesis: `:both` (two-tailed), `:right` (`x > y`), `:left` (`x < y`)

# Returns

Named tuple:

- `t::Array{Float64}`: t statistics, shape: the dimensions of `x` without the first
- `df::Array{Float64}`: degrees of freedom
- `p::Array{Float64}`: p-values (uncorrected)

# See also

`mass_anova()`, `mass_anova_rm()`, `mass_anova_mixed()`, `p_adjust()`, `effect_size()`, `mass_perm()`

# Examples

```julia
# subjects × channels × time points
x = randn(12, 19, 50)
y = randn(12, 19, 50)
t = mass_ttest(x, y; paired = true)
p = p_adjust(t.p; method = :fdr)
```
"""
function mass_ttest(
    x::AbstractArray{<:Real},
    y::Union{Nothing, AbstractArray{<:Real}} = nothing;
    paired::Bool = false,
    mu::Real = 0,
    equal_var::Bool = true,
    tail::Symbol = :both,
)::@NamedTuple{t::Array{Float64}, df::Array{Float64}, p::Array{Float64}}
    _check_var(tail, [:both, :right, :left], "tail")
    sz = size(x)[2:end]
    if isnothing(y)
        t, df = _mt_t1(_mt_mat(x), mu)
    else
        size(y)[2:end] == sz ||
            throw(
                ArgumentError("x and y must have the same dimensions (except the first)."),
            )
        if paired
            size(y, 1) == size(x, 1) ||
                throw(
                    ArgumentError(
                        "Paired samples must have the same number of observations.",
                    ),
                )
            t, df = _mt_t1(_mt_mat(x) .- _mt_mat(y), mu)
        else
            mu == 0 ||
                throw(ArgumentError("mu is used only by one-sample and paired tests."))
            t, df = _mt_t2(_mt_mat(x), _mt_mat(y); equal_var = equal_var)
        end
    end
    p = _mt_tp(t, df, tail)
    return (t = reshape(t, sz), df = reshape(df, sz), p = reshape(p, sz))
end

"""
    mass_anova(x1, x2, xs...)

Mass-univariate one-way ANOVA (between groups): an F-test at every point (e.g. channel × time point) of the data. Several factors: see `mass_anova(x; between, within)`. Observations (subjects) are along the first dimension; the other dimensions are tested point by point. `NaN` values are left out of the test of their point.

# Arguments

- `x1::AbstractArray{<:Real}`, `x2::AbstractArray{<:Real}`, `xs::AbstractArray{<:Real}...`: groups: observations × points (the same dimensions, except the number of observations)

# Returns

Named tuple:

- `f::Array{Float64}`: F statistics, shape: the dimensions of `x1` without the first
- `df1::Array{Float64}`, `df2::Array{Float64}`: degrees of freedom
- `p::Array{Float64}`: p-values (uncorrected)

# See also

`mass_anova_rm()`, `mass_anova_mixed()`, `mass_ttest()`, `p_adjust()`, `effect_size()`, `mass_perm()`

# Examples

```julia
# 3 groups: subjects × points
a = mass_anova(randn(12, 50), randn(10, 50), randn(11, 50))
```
"""
function mass_anova(
    x1::AbstractArray{<:Real}, x2::AbstractArray{<:Real}, xs::AbstractArray{<:Real}...,
)::@NamedTuple{
    f::Array{Float64},
    df1::Array{Float64},
    df2::Array{Float64},
    p::Array{Float64},
}
    g = (x1, x2, xs...)
    sz = size(x1)[2:end]
    all(size(x)[2:end] == sz for x in g) ||
        throw(ArgumentError("Groups must have the same dimensions (except the first)."))
    f, df1, df2 = _mt_f1([_mt_mat(x) for x in g])
    p = _mt_fp(f, df1, df2)
    return (f = reshape(f, sz), df1 = reshape(df1, sz), df2 = reshape(df2, sz),
        p = reshape(p, sz))
end

"""
    mass_anova_rm(x; <keyword arguments>)

Mass-univariate one-way repeated-measures ANOVA (within subjects): an F-test of the conditions at every point (e.g. channel × time point) of the data. Subjects with `NaN` in any condition are left out of the test of that point.

The F-test assumes sphericity (equal variances of the differences of all pairs of conditions). With more than 2 conditions the degrees of freedom are corrected by default (Greenhouse-Geisser, `sphericity = :gg`): multiplied by ε (1: sphericity, 1 / (k − 1): the largest violation), estimated at every point. Permutation test that does not assume sphericity: `mass_perm(x; within = (condition = k,))`.

# Arguments

- `x::AbstractArray{<:Real}`: subjects × conditions × points (e.g. subjects × conditions × channels × time points)
- `sphericity::Symbol=:gg`: correction of the degrees of freedom for violations of sphericity: `:gg` (Greenhouse-Geisser), `:hf` (Huynh-Feldt with the correction of Lecoutre 1991, as R car and afex; at most 1; less conservative) or `:none`

# Returns

Named tuple:

- `f::Array{Float64}`: F statistics, shape: the dimensions of `x` without the first two
- `df1::Array{Float64}`, `df2::Array{Float64}`: degrees of freedom (corrected: multiplied by `eps`)
- `p::Array{Float64}`: p-values (uncorrected for multiple comparisons)
- `eps::Array{Float64}`: sphericity correction ε (1 with `sphericity = :none` or 2 conditions)

# See also

`mass_anova()`, `mass_anova_mixed()`, `mass_ttest()`, `p_adjust()`, `effect_size()`, `mass_perm()`

# Examples

```julia
# subjects × conditions × points
a = mass_anova_rm(randn(12, 3, 50))
```

# References

1. Greenhouse SW, Geisser S. On methods in the analysis of profile data. Psychometrika. 1959;24(2):95-112.
2. Huynh H, Feldt LS. Estimation of the Box correction for degrees of freedom from sample data in randomized block and split-plot designs. Journal of Educational Statistics. 1976;1(1):69-82.
3. Lecoutre B. A correction for the ε̃ approximate test in repeated measures designs with two or more independent groups. Journal of Educational Statistics. 1991;16(4):371-372.
"""
function mass_anova_rm(
    x::AbstractArray{<:Real}; sphericity::Symbol = :gg,
)::@NamedTuple{
    f::Array{Float64},
    df1::Array{Float64},
    df2::Array{Float64},
    p::Array{Float64},
    eps::Array{Float64},
}
    _check_var(sphericity, [:gg, :hf, :none], "sphericity")
    ndims(x) >= 2 ||
        throw(ArgumentError("x must have at least 2 dimensions (subjects × conditions)."))
    size(x, 2) >= 2 || throw(ArgumentError("x must have at least 2 conditions."))
    sz = size(x)[3:end]
    X = reshape(collect(Float64, x), size(x, 1), size(x, 2), :)
    f, df1, df2 = _mt_frm(X)
    ep = _mt_eps([X], sphericity)
    df1 .*= ep
    df2 .*= ep
    p = _mt_fp(f, df1, df2)
    return (f = reshape(f, sz), df1 = reshape(df1, sz), df2 = reshape(df2, sz),
        p = reshape(p, sz), eps = reshape(ep, sz))
end

"""
    mass_anova_mixed(x1, x2, xs...; <keyword arguments>)

Mass-univariate mixed ANOVA (split-plot design): groups of subjects (between-subject factor) measured at several levels of a within-subject factor (e.g. study visits or conditions); F-tests of the two main effects and of their interaction at every point (e.g. channel × time point) of the data. Subjects with `NaN` at any level of a point are left out of the test of that point.

- between: the groups differ (one-way ANOVA of the means of the subjects over the levels)
- within: the levels differ (unweighted means of the groups, Type III sums of squares, as SPSS GLM and afex; with groups of equal size the same as Type I)
- interaction: the differences between the levels are not the same in all groups (e.g. the change from the first to the last visit differs between the groups)

The F-tests of the within-subject effects (within, interaction) assume sphericity of the pooled within-group covariance of the levels; with more than 2 levels their degrees of freedom are corrected by default (Greenhouse-Geisser, `sphericity = :gg`; see `mass_anova_rm()`). With 2 groups and 2 levels the interaction is the same as an independent t-test of the differences of the levels (F = t²), see `mass_ttest()`.

# Arguments

- `x1::AbstractArray{<:Real}`, `x2::AbstractArray{<:Real}`, `xs::AbstractArray{<:Real}...`: groups: subjects × levels × points (e.g. subjects × visits × channels × time points); the same dimensions, except the number of subjects
- `sphericity::Symbol=:gg`: correction of the degrees of freedom of the within-subject effects: `:gg` (Greenhouse-Geisser), `:hf` (Huynh-Feldt, Lecoutre 1991, as R car and afex) or `:none`

# Returns

Named tuple, for each effect (`between`, `within`, `interaction`) a named tuple:

- `f::Array{Float64}`: F statistics, shape: the dimensions of `x1` without the first two
- `df1::Array{Float64}`, `df2::Array{Float64}`: degrees of freedom (corrected: multiplied by `eps`)
- `p::Array{Float64}`: p-values (uncorrected for multiple comparisons)
- `eps::Array{Float64}`: sphericity correction ε (the same for `within` and `interaction`; 1 for `between`, with `sphericity = :none` or 2 levels)

# See also

`mass_anova()`, `mass_anova_rm()`, `mass_ttest()`, `p_adjust()`, `effect_size()`, `mass_perm()`

# Examples

```julia
# 2 groups: subjects × visits × points
a = mass_anova_mixed(randn(12, 3, 50), randn(10, 3, 50))
a.interaction.p
```

# References

1. Maxwell SE, Delaney HD, Kelley K. Designing Experiments and Analyzing Data: A Model Comparison Perspective. 3rd ed. Routledge; 2018.
"""
function mass_anova_mixed(
    x1::AbstractArray{<:Real}, x2::AbstractArray{<:Real}, xs::AbstractArray{<:Real}...;
    sphericity::Symbol = :gg,
)::NamedTuple
    _check_var(sphericity, [:gg, :hf, :none], "sphericity")
    G = _mt_mix_groups((x1, x2, xs...))
    sz = size(x1)[3:end]
    epw = _mt_eps(G, sphericity)
    res = map((:between, :within, :interaction)) do e
        f, df1, df2 = _mt_fmix(G, e, false)
        ep = e === :between ? ones(length(f)) : epw
        df1 .*= ep
        df2 .*= ep
        p = _mt_fp(f, df1, df2)
        return (f = reshape(f, sz), df1 = reshape(df1, sz), df2 = reshape(df2, sz),
            p = reshape(p, sz), eps = reshape(ep, sz))
    end
    return (between = res[1], within = res[2], interaction = res[3])
end

# groups of a mixed design as subjects × levels × points arrays
function _mt_mix_groups(xs)::Vector{Array{Float64, 3}}
    all(x -> ndims(x) >= 2, xs) ||
        throw(ArgumentError("Groups must have at least 2 dimensions (subjects × levels)."))
    sz = size(xs[1])[2:end]
    all(size(x)[2:end] == sz for x in xs) ||
        throw(ArgumentError("Groups must have the same dimensions (except the first)."))
    sz[1] >= 2 ||
        throw(ArgumentError("At least 2 levels of the within-subject factor are needed."))
    return [reshape(collect(Float64, x), size(x, 1), size(x, 2), :) for x in xs]
end

# degrees of freedom of an effect of a mixed design: a groups, k levels, N subjects
function _mt_mix_df(effect::Symbol, a::Int, k::Int, N::Int)
    d2 = effect === :between ? N - a : (k - 1) * (N - a)
    d1 =
        effect === :between ? a - 1 :
        effect === :within ? k - 1 : (a - 1) * (k - 1)
    return d1, d2
end

# F statistic (or, if `signed` and the effect has 1 degree of freedom, the signed t
# statistic: positive if the first group > the second, the first level > the second, or the
# difference first − second level is larger in the first group) of an effect of a mixed
# design, for every column of complete groups (subjects × levels × points, no NaN)
function _mt_fmix_core(G::Vector{<:AbstractArray{Float64, 3}}, effect::Symbol, signed::Bool)
    a = length(G)
    k = size(G[1], 2)
    np = size(G[1], 3)
    ns = [size(Y, 1) for Y in G]
    N = sum(ns)
    d1, d2 = _mt_mix_df(effect, a, k, N)
    (any(==(0), ns) || d2 <= 0) && return fill(NaN, np), d1, d2
    # means of the subjects over the levels
    msub = [mean(Y; dims = 2) for Y in G]
    if effect === :between
        mg = [mean(m; dims = 1) for m in msub]
        gm = sum(ns[g] .* mg[g] for g = 1:a) ./ N
        ss1 = vec(sum(ns[g] .* (mg[g] .- gm) .^ 2 for g = 1:a))
        sse = vec(sum(sum((msub[g] .- mg[g]) .^ 2; dims = 1) for g = 1:a))
        con = a == 2 ? vec(mg[1] .- mg[2]) : nothing
    else
        # deviations of the subjects from their means and their means in each group
        D = [G[g] .- msub[g] for g = 1:a]
        db = [mean(D[g]; dims = 1) for g = 1:a]
        sse = vec(sum(sum((D[g] .- db[g]) .^ 2; dims = (1, 2)) for g = 1:a))
        if effect === :within
            # unweighted mean of the groups (Type III)
            u = sum(db) ./ a
            ss1 = vec(sum(u .^ 2; dims = 2)) .* (a^2 / sum(1 ./ ns))
            con = k == 2 ? u[1, 1, :] .- u[1, 2, :] : nothing
        else
            w = sum(ns[g] .* db[g] for g = 1:a) ./ N
            ss1 = vec(sum(sum(ns[g] .* (db[g] .- w) .^ 2; dims = 2) for g = 1:a))
            con =
                a == 2 && k == 2 ?
                (db[1][1, 1, :] .- db[1][1, 2, :]) .- (db[2][1, 1, :] .- db[2][1, 2, :]) :
                nothing
        end
    end
    f = @. ifelse(sse > 0, (ss1 / d1) / (sse / d2), NaN)
    signed && d1 == 1 && (f = @. copysign(sqrt(f), con))
    return f, d1, d2
end

# statistic and degrees of freedom of an effect of a mixed design at every point; subjects
# with NaN at any level of a point are left out of the test of that point
function _mt_fmix(G::Vector{<:AbstractArray{Float64, 3}}, effect::Symbol, signed::Bool)
    np = size(G[1], 3)
    if !any(Y -> any(isnan, Y), G)
        f, d1, d2 = _mt_fmix_core(G, effect, signed)
        return f, fill(Float64(d1), np), fill(Float64(d2), np)
    end
    f = fill(NaN, np)
    df1 = fill(NaN, np)
    df2 = fill(NaN, np)
    Threads.@threads for j = 1:np
        f[j], df1[j], df2[j] = _mt_fmix_na(G, j, effect, signed)
    end
    return f, df1, df2
end

# orthonormal contrasts of k levels (k × (k − 1), Helmert)
function _mt_contrasts(k::Int)::Matrix{Float64}
    C = zeros(k, k - 1)
    for j = 1:(k - 1)
        C[1:j, j] .= 1
        C[j + 1, j] = -j
        C[:, j] ./= sqrt(j + j^2)
    end
    return C
end

# sphericity correction ε at every point of groups of subjects × levels × points (one
# group: repeated-measures ANOVA), from the pooled within-group covariance of the levels;
# subjects with NaN at any level of a point are left out of that point
function _mt_eps(G::Vector{<:AbstractArray{Float64, 3}}, method::Symbol)::Vector{Float64}
    k = size(G[1], 2)
    np = size(G[1], 3)
    ep = ones(np)
    (method === :none || k <= 2) && return ep
    d = k - 1
    C = _mt_contrasts(k)
    S = zeros(d, d)
    @inbounds for j = 1:np
        fill!(S, 0.0)
        N = 0
        a = 0
        for Y in G
            ok = [!any(isnan, @view Y[s, :, j]) for s in axes(Y, 1)]
            n = count(ok)
            n == 0 && continue
            Z = Y[ok, :, j] * C
            Z .-= mean(Z; dims = 1)
            S .+= Z' * Z
            N += n
            a += 1
        end
        df = N - a
        if df <= 0
            ep[j] = NaN
            continue
        end
        tr1 = sum(S[i, i] for i = 1:d) / df
        tr2 = sum(abs2, S) / df^2
        tr2 > 0 || continue
        e = tr1^2 / (d * tr2)
        if method === :hf
            den = d * (df - d * e)
            e = den > 0 ? min(1.0, ((df + 1) * d * e - 2) / den) : 1.0
        end
        ep[j] = e
    end
    return ep
end

# observations × points matrix
_mt_mat(x::AbstractArray{<:Real})::Matrix{Float64} =
    reshape(collect(Float64, x), size(x, 1), :)

# statistics and degrees of freedom at one point with missing values (NaN) or unequal variances
# (separate functions: called from threads)
function _mt_t1_na(x::AbstractVector{Float64}, mu::Real)::Tuple{Float64, Float64}
    v = Base.filter(!isnan, x)
    k = length(v)
    k < 2 && return NaN, NaN
    s = std(v)
    s > 0 || return NaN, NaN
    return (mean(v) - mu) / (s / sqrt(k)), k - 1
end

function _mt_t2_na(
    x::AbstractVector{Float64},
    y::AbstractVector{Float64},
    equal_var::Bool,
)::Tuple{Float64, Float64}
    a, b = Base.filter(!isnan, x), Base.filter(!isnan, y)
    n1, n2 = length(a), length(b)
    (n1 < 2 || n2 < 2) && return NaN, NaN
    v1, v2 = var(a), var(b)
    if equal_var
        sp = ((n1 - 1) * v1 + (n2 - 1) * v2) / (n1 + n2 - 2)
        se = sqrt(sp * (1 / n1 + 1 / n2))
        d = n1 + n2 - 2.0
    else
        se = sqrt(v1 / n1 + v2 / n2)
        # Welch–Satterthwaite
        d =
            (v1 / n1 + v2 / n2)^2 /
            ((v1 / n1)^2 / (n1 - 1) + (v2 / n2)^2 / (n2 - 1))
    end
    se > 0 || return NaN, NaN
    return (mean(a) - mean(b)) / se, d
end

function _mt_f1_na(xs::AbstractVector)::Tuple{Float64, Float64, Float64}
    vs = [Base.filter(!isnan, x) for x in xs]
    vs = [v for v in vs if !isempty(v)]
    k = length(vs)
    n = sum(length, vs; init = 0)
    (k < 2 || n <= k) && return NaN, NaN, NaN
    gm = sum(sum, vs) / n
    ssb = sum(length(v) * (mean(v) - gm)^2 for v in vs)
    ssw = sum(sum((v .- mean(v)) .^ 2) for v in vs)
    ssw > 0 || return NaN, NaN, NaN
    return (ssb / (k - 1)) / (ssw / (n - k)), k - 1, n - k
end

function _mt_fmix_na(
    G::Vector{<:AbstractArray{Float64, 3}},
    j::Int64,
    effect::Symbol,
    signed::Bool,
)::Tuple{Float64, Float64, Float64}
    H = map(G) do Y
        # subjects without missing values
        ok = [!any(isnan, @view Y[s, :, j]) for s in axes(Y, 1)]
        return Y[ok, :, j:j]
    end
    v, d1, d2 = _mt_fmix_core(H, effect, signed)
    return isnan(v[1]) ? (NaN, NaN, NaN) : (v[1], d1, d2)
end

# one-sample t statistic and degrees of freedom of every column
function _mt_t1(M::AbstractMatrix{Float64}, mu::Real)
    n, np = size(M)
    t = fill(NaN, np)
    df = fill(NaN, np)
    if !any(isnan, M)
        n < 2 && return t, df
        m = vec(mean(M; dims = 1))
        s = vec(std(M; dims = 1))
        @. t = ifelse(s > 0, (m - mu) / (s / sqrt(n)), NaN)
        df .= n - 1
        return t, df
    end
    # missing values
    Threads.@threads for j = 1:np
        t[j], df[j] = _mt_t1_na(@view(M[:, j]), mu)
    end
    return t, df
end

# two-sample t statistic and degrees of freedom of every column
function _mt_t2(
    A::AbstractMatrix{Float64},
    B::AbstractMatrix{Float64};
    equal_var::Bool = true,
)
    np = size(A, 2)
    t = fill(NaN, np)
    df = fill(NaN, np)
    if !any(isnan, A) && !any(isnan, B) && equal_var
        n1, n2 = size(A, 1), size(B, 1)
        (n1 < 2 || n2 < 2) && return t, df
        m1 = vec(mean(A; dims = 1))
        m2 = vec(mean(B; dims = 1))
        v1 = vec(var(A; dims = 1))
        v2 = vec(var(B; dims = 1))
        se = @. sqrt(((n1 - 1) * v1 + (n2 - 1) * v2) / (n1 + n2 - 2) * (1 / n1 + 1 / n2))
        @. t = ifelse(se > 0, (m1 - m2) / se, NaN)
        df .= n1 + n2 - 2
        return t, df
    end
    # missing values or unequal variances
    Threads.@threads for j = 1:np
        t[j], df[j] = _mt_t2_na(@view(A[:, j]), @view(B[:, j]), equal_var)
    end
    return t, df
end

# z value with the same p-value as the t value with `df` degrees of freedom (approximation of
# Wallace 1959, error < 0.06 for |t| < 5; increases with t)
_mt_tz(t::Float64, df::Float64)::Float64 =
    copysign((8 * df + 1) / (8 * df + 3) * sqrt(df * log1p(t^2 / df)), t)

# unequal variances: factor of Welch's t statistic of every column that gives Cohen's d, the
# difference of the means / square root of the mean of the two variances
function _mt_welch_scale(A::AbstractMatrix{Float64}, B::AbstractMatrix{Float64})
    return map(axes(A, 2)) do j
        a, b = Base.filter(!isnan, @view A[:, j]), Base.filter(!isnan, @view B[:, j])
        (length(a) < 2 || length(b) < 2) && return NaN
        v1, v2 = var(a), var(b)
        return v1 + v2 > 0 ?
               sqrt((v1 / length(a) + v2 / length(b)) / ((v1 + v2) / 2)) : NaN
    end
end

# one-way ANOVA F statistic and degrees of freedom of every column
function _mt_f1(G::Vector{Matrix{Float64}})
    np = size(G[1], 2)
    k = length(G)
    f = fill(NaN, np)
    df1 = fill(NaN, np)
    df2 = fill(NaN, np)
    if !any(M -> any(isnan, M), G)
        ns = [size(M, 1) for M in G]
        N = sum(ns)
        N > k || return f, df1, df2
        ms = [vec(mean(M; dims = 1)) for M in G]
        gm = sum(ns[i] .* ms[i] for i = 1:k) ./ N
        ssb = sum(ns[i] .* (ms[i] .- gm) .^ 2 for i = 1:k)
        ssw = sum(vec(sum((G[i] .- ms[i]') .^ 2; dims = 1)) for i = 1:k)
        @. f = ifelse(ssw > 0, (ssb / (k - 1)) / (ssw / (N - k)), NaN)
        df1 .= k - 1
        df2 .= N - k
        return f, df1, df2
    end
    # missing values
    Threads.@threads for j = 1:np
        f[j], df1[j], df2[j] = _mt_f1_na([@view(M[:, j]) for M in G])
    end
    return f, df1, df2
end

# repeated-measures ANOVA F statistic and degrees of freedom of every column of a
# subjects × conditions × points array
function _mt_frm(X::AbstractArray{Float64, 3})
    n, k, np = size(X)
    f = fill(NaN, np)
    df1 = fill(NaN, np)
    df2 = fill(NaN, np)
    # subjects without missing values (`ok`), at one point
    function one(Y::AbstractMatrix, ok::AbstractVector{Bool}, cs::Vector{Float64})
        nn = count(ok)
        nn < 2 && return NaN, NaN, NaN
        gm = 0.0
        @inbounds for c = 1:k, s = 1:n
            ok[s] && (gm += Y[s, c])
        end
        gm /= nn * k
        sss = sst = 0.0
        fill!(cs, 0.0)
        @inbounds for s = 1:n
            ok[s] || continue
            r = 0.0
            for c = 1:k
                v = Y[s, c] - gm
                r += v
                cs[c] += v
                sst += v^2
            end
            sss += r^2 / k
        end
        ssc = sum(abs2, cs) / nn
        sse = sst - ssc - sss
        d1, d2 = k - 1.0, (k - 1.0) * (nn - 1)
        sse > 0 || return NaN, d1, d2
        return (ssc / d1) / (sse / d2), d1, d2
    end
    Threads.@threads for r in _sample_blocks(np, 1; min_len = 256)
        ok = trues(n)
        cs = zeros(k)
        @inbounds for j in r
            Y = @view X[:, :, j]
            for s = 1:n
                ok[s] = !any(isnan, @view Y[s, :])
            end
            f[j], df1[j], df2[j] = one(Y, ok, cs)
        end
    end
    return f, df1, df2
end

# map() of vectors of numbers, in parallel for many points
function _mt_map(fn, xs::AbstractVector...)::Vector{Float64}
    out = zeros(length(xs[1]))
    Threads.@threads for r in _sample_blocks(length(out), 1; min_len = 1024)
        for i in r
            out[i] = fn(map(x -> x[i], xs)...)
        end
    end
    return out
end

# p-values of t statistics
function _mt_tp(t::AbstractVector, df::AbstractVector, tail::Symbol)::Vector{Float64}
    return _mt_map(t, df) do x, d
        (isnan(x) || isnan(d)) && return NaN
        dist = Distributions.TDist(d)
        return tail === :both ? 2 * ccdf(dist, abs(x)) :
               tail === :right ? ccdf(dist, x) : cdf(dist, x)
    end
end

# p-values of F statistics
function _mt_fp(
    f::AbstractVector,
    df1::AbstractVector,
    df2::AbstractVector,
)::Vector{Float64}
    return _mt_map(f, df1, df2) do x, d1, d2
        (isnan(x) || isnan(d1) || isnan(d2)) && return NaN
        return ccdf(Distributions.FDist(d1, d2), x)
    end
end
