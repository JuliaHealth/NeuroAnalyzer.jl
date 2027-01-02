# Factorial designs and regression: any number of between- and within-subject factors and covariates.
# Every effect is a product of a between-subject part (contrasts of the groups, i.e. of the cells of
# the between-subject factors, or of the slopes of a covariate) and of a within-subject part
# (contrasts of the cells of the within-subject factors): the data of each subject are projected on
# the within-subject part, and the between-subject part is tested in the full linear model of the
# groups and covariates (unweighted means: Type III sums of squares)

"""
    mass_anova(x; <keyword arguments>)

Mass-univariate factorial ANOVA, ANCOVA and regression: any number of between-subject factors (e.g. group, sex), within-subject factors (e.g. stimulus, attention, study visit) and continuous covariates (e.g. age, symptom severity); tests of all main effects and interactions at every point (e.g. channel × time point) of the data. Subjects with `NaN` in any cell of a point are left out of the test of that point.

The effects are tested with the unweighted means of the cells (Type III sums of squares, as SPSS GLM and afex). The F-tests of the effects with within-subject factors assume sphericity; the degrees of freedom of the effects with more than 1 within-subject degree of freedom are corrected by default (Greenhouse-Geisser, see `mass_anova_rm()`).

Covariates:

- without factors: (multiple) linear regression; the test of one covariate without others is the test of its Pearson correlation with the data
- effects of factors: adjusted for the covariates (ANCOVA), which are centered at their mean: the means are compared at the mean of the covariates
- effect of a covariate: its slope, the same in all groups, adjusted for the factors and other covariates
- covariate × within-subject factors (e.g. `stimulus_x_age`): the slopes differ between the levels, i.e. the difference between the levels is related to the covariate
- covariate × between-subject factors (e.g. `group_x_age`): the slopes differ between the groups; tested in a model with separate slopes of this covariate in all groups. ANCOVA assumes equal slopes

# Arguments

- `x::AbstractArray{<:Real}`: subjects × levels of each within-subject factor × points, e.g. subjects × stimuli × attention × channels × time points; without within-subject factors: subjects × points
- `between::NamedTuple=(;)`: between-subject factors: the level of each subject, e.g. `(group = ["p", "p", "c", "c"], sex = ["f", "m", "f", "m"])`; there must be subjects in all combinations of the levels
- `within::NamedTuple=(;)`: within-subject factors: their numbers of levels, in the order of the dimensions of `x`, e.g. `(stimulus = 2, attention = 3)`
- `covariates::NamedTuple=(;)`: covariates: the value of each subject, e.g. `(age = [23, 41, 35, 28],)`
- `weights::NamedTuple=(;)`: contrasts of factors: a weight of each level (in the order of the data, for within-subject factors of the dimension; their sum must be 0), e.g. `(visit = [-1, 0, 1],)` (linear trend over 3 visits) or `(group = [1, -0.5, -0.5],)` (the first group against the mean of the other ones): all effects with this factor are those of the contrast, with 1 degree of freedom for this factor. The weights are scaled, so that the sum of the positive ones is 1: the estimated effect is the difference between two weighted means of the levels
- `sphericity::Symbol=:gg`: correction of the degrees of freedom of the within-subject effects: `:gg` (Greenhouse-Geisser), `:hf` (Huynh-Feldt, Lecoutre 1991, as R car and afex) or `:none`

# Returns

Named tuple, for each effect (the main effects are named as the factors and covariates, the interactions by their names joined by `_x_`, in the order of `between`, `within` and `covariates`, e.g. `group_x_stimulus`; interactions of two covariates are not tested) a named tuple:

- `f::Array{Float64}`: F statistics, shape: the dimensions of the points
- `df1::Array{Float64}`, `df2::Array{Float64}`: degrees of freedom (corrected: multiplied by `eps`)
- `p::Array{Float64}`: p-values (uncorrected for multiple comparisons)
- `eps::Array{Float64}`: sphericity correction ε (1: no correction)
- effects of covariates with 1 degree of freedom (without factors with more than 2 levels) also:
    - `slope::Array{Float64}`: regression slope: change of the data per unit of the covariate (interactions: the difference of the slopes, the first level − the second level)
    - `r::Array{Float64}`: partial correlation coefficient (one covariate without factors: Pearson correlation), with the sign of the slope

# See also

`mass_anova_rm()`, `mass_anova_mixed()`, `mass_ttest()`, `p_adjust()`, `effect_size()`, `mass_perm()`, `study_stats()`

# Examples

```julia
# 2 stimuli × 3 levels of attention (within subjects), 50 points
a = mass_anova(randn(12, 2, 3, 50); within = (stimulus = 2, attention = 3))
a.stimulus_x_attention.p
# groups × sex (between subjects) × 2 visits (within subjects)
a = mass_anova(randn(12, 2, 50);
    between = (group = repeat(["p", "c"]; inner = 6), sex = repeat(["f", "m"]; outer = 6)),
    within = (visit = 2,))
a.group_x_visit.f
# correlation with age
age = [21, 34, 28, 45, 52, 39, 24, 61, 33, 47, 29, 55]
a = mass_anova(randn(12, 50); covariates = (age = age,))
a.age.r, a.age.p
# ANCOVA: groups adjusted for age; equality of the slopes
a = mass_anova(randn(12, 50);
    between = (group = repeat(["p", "c"]; inner = 6),), covariates = (age = age,))
a.group.p, a.group_x_age.p
# linear trend over 3 visits, its difference between the groups
a = mass_anova(randn(12, 3, 50);
    between = (group = repeat(["p", "c"]; inner = 6),), within = (visit = 3,),
    weights = (visit = [-1, 0, 1],))
a.visit.p, a.group_x_visit.p
```

# References

1. Maxwell SE, Delaney HD, Kelley K. Designing Experiments and Analyzing Data: A Model Comparison Perspective. 3rd ed. Routledge; 2018.
"""
function mass_anova(
    x::AbstractArray{<:Real};
    between::NamedTuple = (;),
    within::NamedTuple = (;),
    covariates::NamedTuple = (;),
    weights::NamedTuple = (;),
    sphericity::Symbol = :gg,
)::NamedTuple
    _check_var(sphericity, [:gg, :hf, :none], "sphericity")
    des = _mf_design(x, between, within, covariates; weights)
    sz = size(x)[(2 + length(within)):end]
    fs = [des.bn; des.wn]
    effs = [
        fs[[(i >> (k - 1)) & 1 == 1 for k in eachindex(fs)]] for i = 0:(2 ^ length(fs) - 1)
    ]
    sort!(effs; by = e -> (length(e), indexin(e, fs)))
    effs = [effs[2:end]; [[e; c] for c in des.cn for e in effs]]
    res = map(effs) do e
        m = _mf_model(x, des, e)
        f = zeros(length(m.pid))
        _mf_stat(m, false; res = false)(f, nothing)
        df1, df2 = _mf_df(m)
        ep = _mf_eps(m, sphericity)
        df1 .*= ep
        df2 .*= ep
        p = _mt_fp(f, df1, df2)
        r = (f = reshape(f, sz), df1 = reshape(df1, sz), df2 = reshape(df2, sz),
            p = reshape(p, sz), eps = reshape(ep, sz))
        e[end] in des.cn && m.db * m.dw == 1 || return r
        slope, pr = _mf_slope(m)
        return merge(r, (slope = reshape(slope, sz), r = reshape(pr, sz)))
    end
    return NamedTuple{Tuple(Symbol(join(e, "_x_")) for e in effs)}(Tuple(res))
end

# design of a factorial ANOVA: names and numbers of levels of the between- (`bn`, `bk`) and
# within-subject factors (`wn`, `wk`), group (cell of the between-subject factors, the first
# factor changes fastest) of each subject (`g`), number of groups (`ng`), names of the covariates
# (`cn`), their standardized values (`C`: subjects × covariates) and standard deviations (`cs`);
# contrasts of the levels of each factor in the effects that include it (`bL`, `wL`: orthonormal, of
# the hypothesis; `bl`, `wl`: of the estimate; see _mf_contrasts());
# `unit`: rows of the data ("observations": linear mixed model, also without factors)
function _mf_design(
    x::AbstractArray, between::NamedTuple, within::NamedTuple,
    covariates::NamedTuple = (;);
    weights::NamedTuple = (;),
    unit::String = "subjects",
)::NamedTuple
    bn, wn = collect(Symbol, keys(between)), collect(Symbol, keys(within))
    cn = collect(Symbol, keys(covariates))
    unit == "subjects" && isempty(bn) && isempty(wn) && isempty(cn) &&
        throw(
            ArgumentError(
                "Factors or covariates must be given: between (e.g. (group = [\"p\", \"c\", ...],)), within (e.g. (condition = 2,)) and/or covariates (e.g. (age = [23, 41, ...],)).",
            ),
        )
    allunique([bn; wn; cn]) || throw(
        ArgumentError(
            "A factor must not be both a between- and a within-subject factor (or a covariate).",
        ),
    )
    n = size(x, 1)
    g = ones(Int64, n)
    bk = Int64[]
    for (f, v) in pairs(between)
        v isa AbstractVector && length(v) == n || throw(
            ArgumentError("Factor $f must be a vector of the levels of $n $unit."),
        )
        lv = unique(v)
        length(lv) >= 2 || throw(ArgumentError("Factor $f must have at least 2 levels."))
        g .+= (Int64.(indexin(v, lv)) .- 1) .* prod(bk; init = 1)
        push!(bk, length(lv))
    end
    ng = prod(bk; init = 1)
    length(unique(g)) == ng || throw(
        ArgumentError(
            "There must be $unit in all combinations of the levels of $(join(bn, ", ")).",
        ),
    )
    all(k -> k isa Integer && k >= 2, values(within)) || throw(
        ArgumentError("within: the number of levels (≥ 2) of each factor."),
    )
    wk = collect(Int64, values(within))
    size(x)[2:min(end, 1 + length(wk))] == Tuple(wk) || throw(
        ArgumentError(
            "x must have the dimensions subjects × $(join(["$f ($k)" for (f, k) in zip(wn, wk)], " × ")) × points.",
        ),
    )
    # covariates
    C, cs = zeros(n, length(cn)), ones(length(cn))
    for (i, (f, v)) in enumerate(pairs(covariates))
        v isa AbstractVector{<:Real} && length(v) == n && all(isfinite, v) || throw(
            ArgumentError("Covariate $f must be a vector of the values of $n $unit."),
        )
        cs[i] = n > 1 ? std(Float64.(v)) : 0.0
        cs[i] > 1e-10 * maximum(abs, v; init = 0.0) ||
            throw(ArgumentError("Covariate $f must not be constant."))
        C[:, i] = (v .- mean(v)) ./ cs[i]
    end
    if !isempty(cn)
        M = [Float64.(g .== (1:ng)') C]
        n > size(M, 2) && rank(M; rtol = 1e-8) < size(M, 2) &&
            throw(
                ArgumentError(
                    "The effects of the covariates ($(join(cn, ", "))) can not be separated from each other or from the groups.",
                ),
            )
    end
    issubset(keys(weights), [bn; wn]) || throw(
        ArgumentError(
            "weights must be given for factors ($(join(repr.([bn; wn]), ", "))).",
        ),
    )
    bc = [_mf_contrasts(k, get(weights, f, nothing), f) for (f, k) in zip(bn, bk)]
    wc = [_mf_contrasts(k, get(weights, f, nothing), f) for (f, k) in zip(wn, wk)]
    return (;
        bn, bk, wn, wk, g, ng, cn, C, cs,
        bL = Matrix{Float64}[c[1] for c in bc], bl = Matrix{Float64}[c[2] for c in bc],
        wL = Matrix{Float64}[c[1] for c in wc], wl = Matrix{Float64}[c[2] for c in wc],
    )
end

# contrasts of the `k` levels of the factor `f`: orthonormal contrasts of all levels and the contrast
# of the estimate (the first level − the second level), or, with weights, their contrast
function _mf_contrasts(k::Int64, w, f::Symbol)::Tuple{Matrix{Float64}, Matrix{Float64}}
    isnothing(w) && return _mt_contrasts(k), _mf_first2(k)
    v = reshape(_mf_weights(w, k, f), :, 1)
    return v ./ norm(v), v
end

# valid weights of the `k` levels of the factor `f`, the sum of the positive ones: 1
function _mf_weights(w, k::Int64, f::Symbol)::Vector{Float64}
    w isa AbstractVector{<:Real} && length(w) == k && all(isfinite, w) || throw(
        ArgumentError(
            "The weights of $f must be a vector with a number for each of $k levels.",
        ),
    )
    s = sum(x -> max(x, 0.0), w; init = 0.0)
    s > 0 && abs(sum(w)) <= 1e-8 * s || throw(
        ArgumentError("The weights of $f must have the sum 0 and must not be all 0."),
    )
    # (without rounding errors of the sum, e.g. of 1/3)
    v = w ./ s
    return v .- (v .!= 0) .* (sum(v) / count(!=(0), v))
end

# factors and covariate of the effect (`:interaction`: of all factors; without factors: the
# covariate) in the order of the design
function _mf_effect(des::NamedTuple, effect::Union{Symbol, Vector{Symbol}})::Vector{Symbol}
    fs = [des.bn; des.wn]
    if effect === :interaction && !(:interaction in [fs; des.cn])
        isempty(fs) || return fs
        length(des.cn) == 1 && return des.cn
        throw(
            ArgumentError("effect must be one of the covariates ($(join(des.cn, ", ")))."),
        )
    end
    append!(fs, des.cn)
    e = effect isa Symbol ? [effect] : effect
    !isempty(e) && allunique(e) && issubset(e, fs) || throw(
        ArgumentError(
            "effect must be a factor or covariate ($(join(repr.(fs), ", "))), a vector of them (their interaction) or :interaction (of all factors).",
        ),
    )
    count(in(des.cn), e) <= 1 ||
        throw(ArgumentError("Interactions of covariates are not tested."))
    return Base.filter(in(e), fs)
end

# Kronecker product of matrices of the factors, the first factor changes fastest
_mf_kron(M::Vector{Matrix{Float64}})::Matrix{Float64} =
    foldl((a, b) -> kron(b, a), M; init = ones(1, 1))

# data and hypothesis of the effect `e` (factors and covariate):
# - `Z`: data projected on the within-subject part of the effect: subjects × cells of its
#   within-subject factors (means over the other factors, without the lower-order effects) × points;
#   subjects with missing values at the point: 0
# - `pid`: design of each point (number in `D`), see `_mf_basis()`
# - `db`, `dw`: degrees of freedom of the between- and within-subject part, `df`: residual degrees of
#   freedom of the complete data (between subjects; 0: no test)
# - `c`: contrast of the cells (1 degree of freedom: the first level − the second level, or that of
#   the weights)
# - `rows`: permutations of subjects (effects with between-subject factors or covariates) or sign flips
function _mf_model(x::AbstractArray{<:Real}, des::NamedTuple, e::Vector{Symbol})::NamedTuple
    n = size(x, 1)
    X = reshape(collect(Float64, x), n, prod(des.wk; init = 1), :)
    np = size(X, 3)
    inw = in.(des.wn, Ref(e))
    # within-subject part
    Q = _mf_kron([
        i ? L * L' : fill(1 / size(L, 1), size(L, 1), 1)
        for (i, L) in zip(inw, des.wL)
    ])
    Y = reshape(permutedims(X, (1, 3, 2)), n * np, :) * Q
    Z = permutedims(reshape(Y, n, np, :), (1, 3, 2))
    # between-subject part
    L, l, cv, sep = _mf_hypothesis(des, e)
    basis = ok -> _mf_basis(des, ok, L, l, cv, sep)
    full = basis(trues(n))
    D = [full]
    found = Dict{BitVector, Int64}(trues(n) => 1)
    pid = zeros(Int64, np)
    # missing values: NaN in all cells of the subject
    for j = 1:np
        ok = .!isnan.(@view Z[:, 1, j])
        pid[j] = get!(found, ok) do
            push!(D, basis(ok))
            return length(D)
        end
        all(ok) || (Z[.!ok, :, j] .= 0)
    end
    return (;
        Z, pid, D, df = full.df, db = size(L, 2),
        dw = prod(size.(des.wL[inw], 2); init = 1),
        c = vec(_mf_kron(des.wl[inw])), rows = sep || !isnothing(cv),
    )
end

# between-subject part of the effect `e`: hypothesis (`L`: contrasts of the groups), contrast of the
# groups with 1 degree of freedom (`l`: the first level − the second level, mean over the other
# factors), number of the covariate (`cv`), `sep`: the effect has between-subject factors
function _mf_hypothesis(des::NamedTuple, e::Vector{Symbol})
    inb = in.(des.bn, Ref(e))
    L = _mf_kron([i ? M : ones(k, 1) for (i, M, k) in zip(inb, des.bL, des.bk)])
    l = _mf_kron([i ? M : fill(1 / k, k, 1) for (i, M, k) in zip(inb, des.bl, des.bk)])
    return L, vec(l), findfirst(in(e), des.cn), any(inb)
end

_mf_first2(k::Int64)::Matrix{Float64} = reshape([1.0; -1.0; zeros(k - 2)], :, 1)

# model matrix of the subjects `ok`: groups and covariates (see _mf_basis()), contrasts of its
# parameters: `K`: the tested effect, `k`: the contrast `l`
function _mf_matrix(
    des::NamedTuple, ok::BitVector, L::Matrix{Float64}, l::Vector{Float64},
    cv::Union{Nothing, Int64}, sep::Bool,
)
    h, nc, ng = size(L, 2), length(des.cn), des.ng
    G = Float64.(des.g[ok] .== (1:ng)')
    C = des.C[ok, :]
    C .-= mean(C; dims = 1)
    if isnothing(cv)
        X = [G C]
        K, k = [L; zeros(nc, h)], [l; zeros(nc)]
    elseif !sep
        X = [G C]
        k = Float64.((1:(ng + nc)) .== ng + cv)
        K = reshape(k, :, 1)
    else
        X = [G G .* C[:, cv] C[:, 1:end .!= cv]]
        K, k = [zeros(ng, h); L; zeros(nc - 1, h)], [zeros(ng); l; zeros(nc - 1)]
    end
    isnothing(cv) || (k = k ./ des.cs[cv])
    return X, K, k
end

# linear model of the subjects `ok`: means of the groups and slopes of the covariates (`sep`: the
# tested covariate `cv` has separate slopes in the groups):
# - `U`: orthonormal basis of the model, subjects × parameters (0: not `ok`); the first `h` columns:
#   the tested effect (`L`: contrasts of the groups or of their slopes), the others: the model without
#   this effect
# - `a`: with `h` = 1: the estimate of the contrast `l` is `a` × the first coefficient
# - `df`: residual degrees of freedom (0: no test)
function _mf_basis(
    des::NamedTuple, ok::BitVector, L::Matrix{Float64}, l::Vector{Float64},
    cv::Union{Nothing, Int64}, sep::Bool,
)
    n, h = count(ok), size(L, 2)
    nc = length(des.cn)
    ng = des.ng
    p = ng + nc + (!isnothing(cv) && sep ? ng - 1 : 0)
    U = zeros(length(ok), p)
    none = (; ok, U, h, a = 0.0, df = 0)
    n > p || return none
    X, K, k = _mf_matrix(des, ok, L, l, cv, sep)
    rank(X; rtol = 1e-8) == p || return none
    # the part of the model space that belongs to the effect and its complement
    XX = Symmetric(X' * X)
    Uh = Matrix(qr(X * (XX \ K)).Q)[:, 1:h]
    U0 = svd(X - Uh * (Uh' * X)).U[:, 1:(p - h)]
    U[ok, :] = [Uh U0]
    a = h == 1 ? dot(Uh[:, 1], X * (XX \ k)) : 0.0
    return (; ok, U, h, a, df = n - p)
end

# degrees of freedom of every point
function _mf_df(m::NamedTuple)::Tuple{Vector{Float64}, Vector{Float64}}
    d = [m.D[i].df for i in m.pid]
    return ifelse.(d .> 0, Float64(m.db * m.dw), NaN),
    ifelse.(d .> 0, Float64.(d .* m.dw), NaN)
end

# Cohen's d of the effects of factors with 1 degree of freedom is the t statistic × this value
_mf_scale(m::NamedTuple)::Vector{Float64} =
    [m.D[i].df > 0 ? abs(m.D[i].a) : NaN for i in m.pid]

# sphericity correction ε of every point, from the residual covariance (pooled over the groups) of
# the within-subject part of the effect
function _mf_eps(m::NamedTuple, method::Symbol)::Vector{Float64}
    np = length(m.pid)
    ep = [m.D[i].df > 0 ? 1.0 : NaN for i in m.pid]
    (method === :none || m.dw == 1) && return ep
    d = m.dw
    for (q, des) in enumerate(m.D)
        des.df > 0 || continue
        for j in findall(==(q), m.pid)
            Y = @view m.Z[:, :, j]
            S = (Y' * Y .- (Y' * des.U) * (des.U' * Y)) ./ des.df
            tr2 = sum(abs2, S)
            tr2 > 0 || continue
            e = tr(S)^2 / (d * tr2)
            if method === :hf
                den = d * (des.df - d * e)
                e = den > 0 ? min(1.0, ((des.df + 1) * d * e - 2) / den) : 1.0
            end
            ep[j] = e
        end
    end
    return ep
end

# slope of the covariate and partial correlation at every point (effects with 1 degree of freedom)
function _mf_slope(m::NamedTuple)::Tuple{Vector{Float64}, Vector{Float64}}
    b, r = fill(NaN, length(m.pid)), fill(NaN, length(m.pid))
    for (j, q) in enumerate(m.pid)
        (; U, a, df) = m.D[q]
        df > 0 || continue
        y = m.Z[:, :, j] * m.c
        v = U' * y
        b[j] = a * v[1]
        # sum of squares of the model without the effect
        ss = sum(abs2, y) - sum(abs2, @view v[2:end])
        ss > 1e-14 * sum(abs2, y) && (r[j] = clamp(sign(a) * v[1] / sqrt(ss), -1, 1))
    end
    return b, r
end

# function `f!(s, perm)`, which writes the F statistic (`signed`: effects with 1 degree of freedom,
# the signed t statistic) at each point to `s`; `perm`: `nothing`, order of the subjects or sign
# (±1) of the data of each subject. The statistic depends only on the coefficients of the basis of the
# model, as the total sum of squares is the same for all permutations. `res`: the data without the
# other effects (residuals of the model without the tested effect, Freedman & Lane 1983), for the
# permutations
function _mf_stat(m::NamedTuple, signed::Bool; res::Bool)
    Z = m.Z
    n, nc, np = size(Z)
    if res
        Z = copy(Z)
        for (q, des) in enumerate(m.D)
            des.df > 0 || continue
            js = findall(==(q), m.pid)
            Y = reshape(Z[:, :, js], n, :)
            U0 = des.U[:, (des.h + 1):end]
            Z[:, :, js] = Y .- U0 * (U0' * Y)
        end
    end
    return _MFStat(Z, vec(sum(abs2, Z; dims = (1, 2))), m.pid, m.D, m.c, m.db * m.dw, m.dw,
        signed)
end

struct _MFStat{T}
    Z::Array{Float64, 3}
    ss::Vector{Float64}
    pid::Vector{Int64}
    D::Vector{T}
    c::Vector{Float64}
    d1::Int64
    dw::Int64
    signed::Bool
end

# instead of the data, the rows of the basis are permuted (the subjects without missing values are
# assigned to these rows in the new order)
_mf_permute(d::NamedTuple, ::Nothing)::Matrix{Float64} = d.U
_mf_permute(d::NamedTuple, perm::Vector{Float64})::Matrix{Float64} = d.U .* perm
function _mf_permute(d::NamedTuple, perm::Vector{Int64})::Matrix{Float64}
    U = zeros(size(d.U))
    U[Base.filter(i -> d.ok[i], perm), :] = d.U[d.ok, :]
    return U
end

function (q::_MFStat)(
    s::AbstractVector{Float64},
    perm::Union{Nothing, Vector{Int64}, Vector{Float64}},
)::Nothing
    n, nc, np = size(q.Z)
    Z = q.Z
    V = [_mf_permute(d, perm) for d in q.D]
    @inbounds for j = 1:np
        U = V[q.pid[j]]
        h, a, df = q.D[q.pid[j]].h, q.D[q.pid[j]].a, q.D[q.pid[j]].df
        if df <= 0
            s[j] = NaN
            continue
        end
        sse, ss1, con = q.ss[j], 0.0, 0.0
        for k in axes(U, 2), c = 1:nc
            v = 0.0
            @simd for i = 1:n
                v += U[i, k] * Z[i, c, j]
            end
            sse -= v^2
            k <= h && (ss1 += v^2)
            k == 1 && (con += q.c[c] * v)
        end
        if sse > 1e-14 * q.ss[j]
            f = ss1 / q.d1 / (sse / (q.dw * df))
            s[j] = q.signed ? copysign(sqrt(f), con * a) : f
        else
            s[j] = NaN
        end
    end
    return nothing
end

# subjects with the same number have the same levels of the between-subject factors and the same
# values of the covariates: interchanging them does not change the statistic. With missing values all
# numbers are different, as the subjects are then assigned to the rows of the basis by their order
function _mf_rows(des::NamedTuple, m::NamedTuple)::Vector{Int64}
    n = size(m.Z, 1)
    all(d -> all(d.ok), m.D) || return collect(1:n)
    r = [(des.g[i], des.C[i, :]) for i = 1:n]
    return Int64.(indexin(r, unique(r)))
end

# random permutation for the effect: order of the subjects or, for the effects of within-subject
# factors only, sign flips of the differences of the levels of each subject (all levels together:
# unlike shuffling the levels, this does not assume sphericity)
_mf_randperm(rng::AbstractRNG, m::NamedTuple)::Union{Vector{Int64}, Vector{Float64}} =
    m.rows ? randperm(rng, size(m.Z, 1)) : rand(rng, (-1.0, 1.0), size(m.Z, 1))
