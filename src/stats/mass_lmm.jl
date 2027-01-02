export mass_lmm

# Linear mixed model with a random intercept of the subjects at every point: y = Xβ + b(subject) + e,
# var(b) = λσ², var(e) = σ². The data projected on the complement of the fixed effects and rotated
# to the eigenvectors of the covariance of the random intercepts are independent, with the variances
# σ²(1 + λd) (Kang et al. 2008), so the REML estimate is the minimum of a function of one variable

"""
    mass_lmm(x; <keyword arguments>)

Mass-univariate linear mixed model: several observations of each subject (e.g. study visits), with a random intercept of the subjects, at every point (e.g. channel × time point) of the data. Unlike `mass_anova()` with within-subject factors:

- subjects with missing observations (e.g. visits) are used: the observations of one subject may have any number and any combination of the levels
- factors and covariates may change between the observations of a subject (e.g. symptom severity at each visit, treatment of a crossover study)

The variances are estimated by restricted maximum likelihood (REML), the effects are tested with unweighted means of the cells (Type III tests) and the degrees of freedom of Satterthwaite (as R lmerTest). Complete data give the same results as the repeated-measures ANOVA without the sphericity correction, if the estimated variance of the subjects is not 0.

# Arguments

- `x::AbstractArray{<:Real}`: observations × points, e.g. recordings × channels × time points; observations with `NaN` are left out of the test of their point
- `subject::AbstractVector`: subject of each observation
- `factors::NamedTuple=(;)`: factors: the level of each observation, e.g. `(group = ["p", "p", "c", "c"], visit = [1, 2, 1, 2])`; there must be observations in all combinations of the levels
- `covariates::NamedTuple=(;)`: covariates: the value of each observation, e.g. `(severity = [23, 12, 35, 28],)`
- `weights::NamedTuple=(;)`: contrasts of factors: a weight of each level (in the order of the data; their sum must be 0), e.g. `(visit = [-1, 0, 1],)` (linear trend over 3 visits) or `(group = [1, -0.5, -0.5],)` (the first group against the mean of the other ones): all effects with this factor are those of the contrast, with 1 degree of freedom for this factor. The weights are scaled, so that the sum of the positive ones is 1: the estimated effect is the difference between two weighted means of the levels

# Returns

Named tuple, for each effect a named tuple (names of the effects as in `mass_anova()`: the main effects, the interactions, e.g. `group_x_visit`, the covariates and their interactions with factors, e.g. `group_x_severity`; `intercept`: the mean of the data, without the effects of the factors and with the covariates at their mean, is not 0):

- `f::Array{Float64}`: F statistics, shape: the dimensions of the points
- `df1::Array{Float64}`, `df2::Array{Float64}`: degrees of freedom
- `p::Array{Float64}`: p-values (uncorrected for multiple comparisons)
- `icc::Array{Float64}`: intraclass correlation: the proportion of the variance between the subjects, of the variance not explained by the factors and covariates
- effects with 1 degree of freedom also `est::Array{Float64}`, `se::Array{Float64}`: estimate and its standard error: difference of the means (the first level − the second level, in the order of the data; interactions: difference of the differences; with `weights`: the contrast), slope of the covariate or mean

# Notes

A random intercept assumes that all observations of one subject are equally correlated. With more than 2 observations of a subject this is the same assumption as sphericity (see `mass_anova_rm()`): if e.g. visits close in time are more similar than distant ones, the tests of the effects that change within the subjects are too liberal. The permutation tests of `mass_perm(x; subject)` do not assume it.

The effect of a covariate that changes within the subjects combines its relation with the data between the subjects and within the subjects, which may be different. To separate them, use two covariates: the mean of the covariate of each subject, and the difference from this mean.

Missing observations must not depend on the missing value itself (e.g. visits missing because of a deterioration that was not measured before); they may depend on the group and on the other observations of the subject.

# See also

`mass_perm()`, `mass_anova()`, `mass_anova_rm()`, `study_stats()`, `p_adjust()`

# Examples

```julia
# 2 groups × 3 visits, some visits are missing: recordings × channels × time points
subject = [1, 1, 1, 2, 2, 3, 3, 3, 4, 4, 5, 5, 5, 6, 6, 6]
group = [s <= 3 ? "p" : "c" for s in subject]
visit = [1, 2, 3, 1, 3, 1, 2, 3, 1, 2, 1, 2, 3, 1, 2, 3]
x = randn(16, 19, 50)
m = mass_lmm(x; subject = subject, factors = (group = group, visit = visit))
m.group_x_visit.p
# symptom severity at each visit
m = mass_lmm(x; subject = subject, covariates = (severity = rand(10:30, 16),))
m.severity.est, m.severity.p
# linear trend over the visits
m = mass_lmm(x; subject = subject, factors = (visit = visit,), weights = (visit = [-1, 0, 1],))
m.visit.p
```

# References

1. Kang HM, Zaitlen NA, Wade CM, Kirby A, Heckerman D, Daly MJ, Eskin E. Efficient control of population structure in model organism association mapping. Genetics. 2008;178(3):1709-1723.
2. Kuznetsova A, Brockhoff PB, Christensen RHB. lmerTest package: tests in linear mixed effects models. J Stat Softw. 2017;82(13):1-26.
"""
function mass_lmm(
    x::AbstractArray{<:Real};
    subject::AbstractVector,
    factors::NamedTuple = (;),
    covariates::NamedTuple = (;),
    weights::NamedTuple = (;),
)::NamedTuple
    des, sub = _ml_design(x, subject, factors, covariates; weights)
    sz = size(x)[2:end]
    fs = des.bn
    effs = [
        fs[[(i >> (k - 1)) & 1 == 1 for k in eachindex(fs)]] for i = 0:(2 ^ length(fs) - 1)
    ]
    sort!(effs; by = e -> (length(e), indexin(e, fs)))
    effs = [effs; [[e; c] for c in des.cn for e in effs]]
    res = map(effs) do e
        m = _ml_model(x, des, sub, e)
        r = _ml_test(m)
        f = (f = reshape(r.f, sz), df1 = reshape(r.df1, sz), df2 = reshape(r.df2, sz),
            p = reshape(_mt_fp(r.f, r.df1, r.df2), sz), icc = reshape(r.icc, sz))
        return m.h == 1 ? merge(f, (est = reshape(r.est, sz), se = reshape(r.se, sz))) : f
    end
    nms = [isempty(e) ? :intercept : Symbol(join(e, "_x_")) for e in effs]
    return NamedTuple{Tuple(nms)}(Tuple(res))
end

# design (see _mf_design()) and the number of the subject of each observation
function _ml_design(
    x::AbstractArray, subject::AbstractVector, factors::NamedTuple, covariates::NamedTuple;
    weights::NamedTuple = (;),
)
    length(subject) == size(x, 1) || throw(
        ArgumentError(
            "subject must have one value for each of $(size(x, 1)) observations.",
        ),
    )
    allunique(subject) && throw(
        ArgumentError(
            "subject: every subject has one observation (see mass_anova()).",
        ),
    )
    :intercept in (keys(factors)..., keys(covariates)...) &&
        throw(ArgumentError("intercept is not a name of a factor or covariate."))
    des = _mf_design(x, factors, (;), covariates; weights, unit = "observations")
    return des, Int64.(indexin(subject, unique(subject)))
end

# factors and covariate of the effect; empty: intercept
function _ml_effect(des::NamedTuple, effect::Union{Symbol, Vector{Symbol}})::Vector{Symbol}
    (effect == Symbol[] || effect === :intercept) && return Symbol[]
    effect === :interaction && isempty(des.bn) && isempty(des.cn) && return Symbol[]
    return _mf_effect(des, effect)
end

# fixed effects `X` (observations × parameters; the last `h` ones: the tested effect), prepared for
# the fit of many data
struct _MLBasis
    X::Matrix{Float64}
    # products and sums over the observations of each subject (parameters × subjects)
    XX::Matrix{Float64}
    SX::Matrix{Float64}
    # subject of each observation, numbers of observations of the subjects
    sub::Vector{Int64}
    ns::Vector{Int64}
    # orthonormal basis of X, eigenvectors (observations × eigenvalues > 0) and eigenvalues
    Q::Matrix{Float64}
    A::Matrix{Float64}
    d::Vector{Float64}
    # values of λ, 1 / (1 + λd) and ∑ log(1 + λd)
    lam::Vector{Float64}
    W::Matrix{Float64}
    ld::Vector{Float64}
    h::Int64
    # estimate of the contrast: a × the last parameter
    a::Float64
    # residual degrees of freedom (observations − parameters; 0: no test)
    df::Int64
end

function _MLBasis(X::Matrix{Float64}, sub::Vector{Int64}, h::Int64, a::Float64)
    n, p = size(X)
    s = Int64.(indexin(sub, unique(sub)))
    ns = [count(==(i), s) for i = 1:maximum(s; init = 0)]
    SX = zeros(p, length(ns))
    for i = 1:n
        SX[:, s[i]] .+= @view X[i, :]
    end
    F = qr(X)
    Qf = F.Q * Matrix{Float64}(I, n, n)
    Q, N = Qf[:, 1:p], Qf[:, (p + 1):end]
    # N'Z: sums of the rows of each subject
    M = zeros(n - p, length(ns))
    for i = 1:n
        M[:, s[i]] .+= @view N[i, :]
    end
    sv = svd(M)
    k = findall(v -> v^2 > 1e-10 * maximum(ns; init = 1), sv.S)
    d = sv.S[k] .^ 2
    lam = [0.0; exp10.(range(-3, 6; length = 28))]
    W = [1 / (1 + l * v) for v in d, l in lam]
    ld = [sum(log1p(l * v) for v in d; init = 0.0) for l in lam]
    return _MLBasis(
        X, X' * X, SX, s, ns, Q, N * sv.U[:, k], d, lam, W, ld, h, a, n - p,
    )
end

# data and models of the effect `e`: `Y`: observations × points (missing: 0), `pid`: number of the
# model of each point, `D`: models: observations `ok`, `full`: all fixed effects, `red`: without the
# tested effect, `h`: degrees of freedom of the effect, `dc`: denominator degrees of freedom of complete
# data
function _ml_model(
    x::AbstractArray{<:Real}, des::NamedTuple, sub::Vector{Int64}, e::Vector{Symbol},
)::NamedTuple
    Y = reshape(collect(Float64, x), size(x, 1), :)
    L, l, cv, sep = _mf_hypothesis(des, e)
    h = size(L, 2)
    none = _MLBasis(zeros(0, 0), Int64[], h, 0.0)
    function basis(ok)
        X, K, k = _mf_matrix(des, ok, L, l, cv, sep)
        n, p = size(X)
        (n > p && rank(X; rtol = 1e-8) == p) || return (; ok, full = none, red = none)
        s = sub[ok]
        # parameters: the tested contrasts are the last ones
        X = X / [nullspace(K')'; K']
        a = h == 1 ? dot(K, k) / sum(abs2, K) : 0.0
        return (;
            ok,
            full = _MLBasis(X, s, h, a),
            red = _MLBasis(X[:, 1:(p - h)], s, 0, 0.0),
        )
    end
    all_ok = trues(size(Y, 1))
    D = [basis(all_ok)]
    found = Dict{BitVector, Int64}(all_ok => 1)
    pid = zeros(Int64, size(Y, 2))
    for j in axes(Y, 2)
        ok = .!isnan.(@view Y[:, j])
        pid[j] = get!(found, ok) do
            push!(D, basis(ok))
            return length(D)
        end
        all(ok) || (Y[.!ok, j] .= 0)
    end
    # effect between the subjects: it can not be separated from the subjects
    dc = 0
    if D[1].full.df > 0
        X = D[1].full.X
        Z = Float64.(sub .== (1:maximum(sub))')
        r = rank([X Z]; rtol = 1e-8)
        between = rank([X[:, 1:(end - h)] Z]; rtol = 1e-8) == r
        dc = between ? r - size(X, 2) : size(X, 1) - r
    end
    return (; Y, pid, D, h, dc, nsub = maximum(sub), sub)
end

# buffers of _ml_fit!()
_ml_buffers(p::Int64, r::Int64, m::Int64) =
    (w2 = zeros(r), R = zeros(p, p), z = zeros(p), sy = zeros(m))

# REML fit of the data `y` (observations of the model `B`): `lam` (λ), `s2` (σ²), `F` (statistic of the
# tested effect, `signed`: t); `s0`: sum of squares with the eigenvalue 0. The buffers contain: `w2`:
# squares of the rotated data, `R`: Cholesky factor of X'V⁻¹X σ², `z`: R'⁻¹X'V⁻¹yσ²
function _ml_fit!(b::NamedTuple, B::_MLBasis, y::AbstractVector{Float64}, signed::Bool)
    (; w2, R, z, sy) = b
    n, p = size(B.X)
    none = (lam = NaN, s2 = NaN, s0 = NaN, F = NaN)
    B.df > 0 || return none
    r = length(B.d)
    ss = 0.0
    @inbounds @simd for i = 1:n
        ss += y[i]^2
    end
    rss = ss
    @inbounds for k = 1:p
        v = 0.0
        @simd for i = 1:n
            v += B.Q[i, k] * y[i]
        end
        rss -= v^2
    end
    rss > 1e-14 * ss || return none
    s0 = rss
    @inbounds for k = 1:r
        v = 0.0
        @simd for i = 1:n
            v += B.A[i, k] * y[i]
        end
        w2[k] = v^2
        s0 -= v^2
    end
    s0 = max(s0, 0.0)
    lam = _ml_lambda(B, w2, s0)
    s2 = s0
    @inbounds for k = 1:r
        s2 += w2[k] / (1 + lam * B.d[k])
    end
    s2 /= B.df
    s2 > 1e-14 * ss / n || return none
    # X'V⁻¹X and X'V⁻¹y (× σ²)
    fill!(sy, 0.0)
    @inbounds for i = 1:n
        sy[B.sub[i]] += y[i]
    end
    @inbounds for k = 1:p
        v = 0.0
        @simd for i = 1:n
            v += B.X[i, k] * y[i]
        end
        z[k] = v
        for i = 1:k
            R[i, k] = B.XX[i, k]
        end
    end
    if lam > 0
        @inbounds for s in eachindex(B.ns)
            c = lam / (1 + lam * B.ns[s])
            for k = 1:p
                v = c * B.SX[k, s]
                z[k] -= v * sy[s]
                @simd for i = 1:k
                    R[i, k] -= v * B.SX[i, s]
                end
            end
        end
    end
    # Cholesky factor, solution of R'z = X'V⁻¹y
    @inbounds for k = 1:p
        for i = 1:k
            v = R[i, k]
            @simd for q = 1:(i - 1)
                v -= R[q, i] * R[q, k]
            end
            if i < k
                R[i, k] = v / R[i, i]
            else
                v > 0 || return none
                R[k, k] = sqrt(v)
            end
        end
        v = z[k]
        @simd for q = 1:(k - 1)
            v -= R[q, k] * z[q]
        end
        z[k] = v / R[k, k]
    end
    B.h == 0 && return (; lam, s2, s0, F = NaN)
    signed && return (; lam, s2, s0, F = z[p] / sqrt(s2) * sign(B.a))
    F = 0.0
    @inbounds for k = (p - B.h + 1):p
        F += z[k]^2
    end
    return (; lam, s2, s0, F = F / (B.h * s2))
end

# REML estimate of λ: the smallest of the deviances at the values `B.lam`, then the zero of the
# derivative between its neighbours
function _ml_lambda(B::_MLBasis, w2::Vector{Float64}, s0::Float64)::Float64
    r = length(B.d)
    r > 0 || return 0.0
    best, g = Inf, 1
    @inbounds for k in eachindex(B.lam)
        v = s0
        @simd for i = 1:r
            v += w2[i] * B.W[i, k]
        end
        dev = B.df * log(v) + B.ld[k]
        # (equal deviances: the smaller λ)
        dev < best - 1e-10 && ((best, g) = (dev, k))
    end
    # derivative of the deviance
    function fn(l)
        a = c = 0.0
        v = s0
        @inbounds @simd for i = 1:r
            u = 1 / (1 + l * B.d[i])
            a += B.d[i] * u
            v += w2[i] * u
            c += w2[i] * B.d[i] * u^2
        end
        return a - B.df * c / v
    end
    lo, hi = B.lam[max(1, g - 1)], B.lam[min(end, g + 1)]
    flo, fhi = fn(lo), fn(hi)
    g == 1 && flo >= 0 && return 0.0
    (flo < 0 && fhi > 0) || return B.lam[g]
    # regula falsi (Illinois)
    side = 0
    l = lo
    for _ = 1:100
        l = (lo * fhi - hi * flo) / (fhi - flo)
        f = fn(l)
        hi - lo > 1e-10 * hi || break
        if f > 0
            abs(hi - l) <= 1e-10 * hi && break
            hi, fhi = l, f
            side == 1 && (flo /= 2)
            side = 1
        elseif f < 0
            abs(l - lo) <= 1e-10 * hi && break
            lo, flo = l, f
            side == -1 && (fhi /= 2)
            side = -1
        else
            break
        end
    end
    return l
end

# F statistic (`t`: signed t statistic of an effect with 1 degree of freedom), degrees of freedom
# (Satterthwaite), estimate with its standard error and intraclass correlation of every point
function _ml_test(m::NamedTuple)::NamedTuple
    np = length(m.pid)
    f, t, df1, df2, est, se, icc = (fill(NaN, np) for _ = 1:7)
    Threads.@threads for js in _sample_blocks(np, 1; min_len = 1)
        for j in js
            q = m.D[m.pid[j]]
            B = q.full
            B.df > 0 || continue
            b = _ml_buffers(size(B.X, 2), length(B.d), length(B.ns))
            r = _ml_fit!(b, B, m.Y[q.ok, j], false)
            isnan(r.F) && continue
            f[j], df1[j] = r.F, m.h
            icc[j] = r.lam / (1 + r.lam)
            C, df2[j] = _ml_satterthwaite(B, b, r)
            m.h == 1 || continue
            est[j] = B.a * b.z[end] / b.R[end, end]
            se[j] = abs(B.a) * sqrt(C[1, 1])
            t[j] = est[j] / se[j]
        end
    end
    return (; f, t, df1, df2, est, se, icc)
end

# covariance matrix of the tested parameters and the denominator degrees of freedom of their test
# (Satterthwaite; several parameters: as lmerTest), from the fit `r` with the buffers `b`
function _ml_satterthwaite(B::_MLBasis, b::NamedTuple, r::NamedTuple)
    n, p = size(B.X)
    h = B.h
    (; lam, s2, s0) = r
    Ri = inv(UpperTriangular(b.R))
    k = (p - h + 1):p
    C = s2 .* (Ri * Ri')
    lam == 0 && return C[k, k], Float64(B.df)
    # covariance of the estimates of σ² and λσ²: 2 × inverse of the second derivatives of the
    # deviance
    m0 = B.df - length(B.d)
    H = [-m0 / s2^2+2 * s0 / s2^3 0.0; 0.0 0.0]
    E = [m0/s2^2 0.0; 0.0 0.0]
    for (d, w) in zip(B.d, b.w2)
        v = s2 * (1 + lam * d)
        D = [1.0 d; d d^2]
        H .+= (2 * w / v^3 - 1 / v^2) .* D
        E .+= D ./ v^2
    end
    # (not a minimum, e.g. λ at the limit of the search: expected instead of observed information)
    isposdef(Symmetric(H)) || (H = E)
    isposdef(Symmetric(H)) || return C[k, k], Float64(B.df)
    A = 2 .* inv(H)
    # derivatives of the covariance matrix: V⁻¹X, its sums over the observations of the subjects
    VX = copy(B.X)
    for i = 1:n
        s = B.sub[i]
        VX[i, :] .-= lam / (1 + lam * B.ns[s]) .* @view(B.SX[:, s])
    end
    VX ./= s2
    SV = zeros(length(B.ns), p)
    for i = 1:n
        SV[B.sub[i], :] .+= @view VX[i, :]
    end
    G1, G2 = VX * C[:, k], SV * C[:, k]
    G1, G2 = G1' * G1, G2' * G2
    ev = eigen(Symmetric(C[k, k]))
    nu = map(1:h) do i
        u = ev.vectors[:, i]
        g = [dot(u, G1, u), dot(u, G2, u)]
        return 2 * ev.values[i]^2 / dot(g, A, g)
    end
    df =
        h == 1 || maximum(nu) - minimum(nu) < 1e-8 * maximum(nu) ? mean(nu) :
        minimum(nu) <= 2 ? 2.0 : (s = sum(v / (v - 2) for v in nu); 2 * s / (s - h))
    return C[k, k], df
end

# function `f!(s, perm)`, which writes the statistic (F, `signed`: t) of permuted data at each point to
# `s`; `perm`: sign (±1) of each subject, multiplied by the residuals of all its observations in the
# model without the tested effect (Freedman & Lane 1983): the correlations of the observations of a
# subject are not changed
function _ml_perm(m::NamedTuple, signed::Bool)
    E = copy(m.Y)
    for j in axes(E, 2)
        q = m.D[m.pid[j]]
        q.full.df > 0 || continue
        B = q.red
        size(B.X, 2) > 0 || continue
        b = _ml_buffers(size(B.X, 2), length(B.d), length(B.ns))
        y = E[q.ok, j]
        r = _ml_fit!(b, B, y, false)
        # (no residual variance: the model without the effect explains all data)
        E[q.ok, j] = isnan(r.lam) ? zero(y) : y .- B.X * (UpperTriangular(b.R) \ b.z)
    end
    idx = [findall(q.ok) for q in m.D]
    return (s::AbstractVector{Float64}, perm::Vector{Float64}) -> begin
        bs = [
            _ml_buffers(size(q.full.X, 2), length(q.full.d), length(q.full.ns))
            for q in m.D
        ]
        ys = [zeros(length(i)) for i in idx]
        @inbounds for j in eachindex(s)
            k = m.pid[j]
            y = ys[k]
            for (i, o) in enumerate(idx[k])
                y[i] = perm[m.sub[o]] * E[o, j]
            end
            s[j] = _ml_fit!(bs[k], m.D[k].full, y, signed).F
        end
        return nothing
    end
end
