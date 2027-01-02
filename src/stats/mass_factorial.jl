# Factorial designs: any number of between- and within-subject factors. Every effect is a product of
# a between-subject part (contrasts of the groups, i.e. of the cells of the between-subject
# factors) and of a within-subject part (contrasts of the cells of the within-subject factors):
# the data of each subject are projected on the within-subject part, and the between-subject part is
# tested in the full model of the groups (unweighted means: Type III sums of squares)

"""
    mass_anova(x; <keyword arguments>)

Mass-univariate factorial ANOVA: any number of between-subject factors (e.g. group, sex) and within-subject factors (e.g. stimulus, attention, study visit); F-tests of all main effects and interactions at every point (e.g. channel × time point) of the data. Subjects with `NaN` in any cell of a point are left out of the test of that point.

The effects are tested with the unweighted means of the cells (Type III sums of squares, as SPSS GLM and afex). The F-tests of the effects with within-subject factors assume sphericity; the degrees of freedom of the effects with more than 1 within-subject degree of freedom are corrected by default (Greenhouse-Geisser, see `mass_anova_rm()`).

# Arguments

- `x::AbstractArray{<:Real}`: subjects × levels of each within-subject factor × points, e.g. subjects × stimuli × attention × channels × time points; without within-subject factors: subjects × points
- `between::NamedTuple=(;)`: between-subject factors: the level of each subject, e.g. `(group = ["p", "p", "c", "c"], sex = ["f", "m", "f", "m"])`; there must be subjects in all combinations of the levels
- `within::NamedTuple=(;)`: within-subject factors: their numbers of levels, in the order of the dimensions of `x`, e.g. `(stimulus = 2, attention = 3)`
- `sphericity::Symbol=:gg`: correction of the degrees of freedom of the within-subject effects: `:gg` (Greenhouse-Geisser), `:hf` (Huynh-Feldt, Lecoutre 1991, as R car and afex) or `:none`

# Returns

Named tuple, for each effect (the main effects are named as the factors, the interactions by the factors joined by `_x_`, in the order of `between` and `within`, e.g. `group_x_stimulus`) a named tuple:

- `f::Array{Float64}`: F statistics, shape: the dimensions of the points
- `df1::Array{Float64}`, `df2::Array{Float64}`: degrees of freedom (corrected: multiplied by `eps`)
- `p::Array{Float64}`: p-values (uncorrected for multiple comparisons)
- `eps::Array{Float64}`: sphericity correction ε (1: no correction)

# See also

`mass_anova_rm()`, `mass_anova_mixed()`, `mass_ttest()`, `p_adjust()`, `mass_perm()`, `study_stats()`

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
```

# References

1. Maxwell SE, Delaney HD, Kelley K. Designing Experiments and Analyzing Data: A Model Comparison Perspective. 3rd ed. Routledge; 2018.
"""
function mass_anova(
    x::AbstractArray{<:Real};
    between::NamedTuple = (;),
    within::NamedTuple = (;),
    sphericity::Symbol = :gg,
)::NamedTuple
    _check_var(sphericity, [:gg, :hf, :none], "sphericity")
    des = _mf_design(x, between, within)
    sz = size(x)[(2 + length(within)):end]
    fs = [des.bn; des.wn]
    effs = [
        fs[[(i >> (k - 1)) & 1 == 1 for k in eachindex(fs)]] for i = 1:(2 ^ length(fs) - 1)
    ]
    sort!(effs; by = e -> (length(e), indexin(e, fs)))
    res = map(effs) do e
        m = _mf_model(x, des, e)
        f = zeros(length(m.pid))
        _mf_stat(m, false; res = false)(f, nothing)
        df1, df2 = _mf_df(m)
        ep = _mf_eps(m, sphericity)
        df1 .*= ep
        df2 .*= ep
        p = _mt_fp(f, df1, df2)
        return (f = reshape(f, sz), df1 = reshape(df1, sz), df2 = reshape(df2, sz),
            p = reshape(p, sz), eps = reshape(ep, sz))
    end
    return NamedTuple{Tuple(Symbol(join(e, "_x_")) for e in effs)}(Tuple(res))
end

# design of a factorial ANOVA: names and numbers of levels of the between- (`bn`, `bk`) and
# within-subject factors (`wn`, `wk`), group (cell of the between-subject factors, the first
# factor changes fastest) of each subject (`g`), number of groups (`ng`)
function _mf_design(x::AbstractArray, between::NamedTuple, within::NamedTuple)::NamedTuple
    bn, wn = collect(Symbol, keys(between)), collect(Symbol, keys(within))
    isempty(bn) && isempty(wn) &&
        throw(
            ArgumentError(
                "Factors must be given: between (e.g. (group = [\"p\", \"c\", ...],)) and/or within (e.g. (condition = 2,)).",
            ),
        )
    isempty(intersect(bn, wn)) || throw(
        ArgumentError("A factor must not be both a between- and a within-subject factor."),
    )
    n = size(x, 1)
    g = ones(Int64, n)
    bk = Int64[]
    for (f, v) in pairs(between)
        v isa AbstractVector && length(v) == n || throw(
            ArgumentError("Factor $f must be a vector of the levels of $n subjects."),
        )
        lv = unique(v)
        length(lv) >= 2 || throw(ArgumentError("Factor $f must have at least 2 levels."))
        g .+= (Int64.(indexin(v, lv)) .- 1) .* prod(bk; init = 1)
        push!(bk, length(lv))
    end
    ng = prod(bk; init = 1)
    length(unique(g)) == ng || throw(
        ArgumentError(
            "There must be subjects in all combinations of the levels of $(join(bn, ", ")).",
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
    return (; bn, bk, wn, wk, g, ng)
end

# factors of the effect (`:interaction`: of all factors) in the order of the design
function _mf_effect(des::NamedTuple, effect::Union{Symbol, Vector{Symbol}})::Vector{Symbol}
    fs = [des.bn; des.wn]
    effect === :interaction && !(:interaction in fs) && return fs
    e = effect isa Symbol ? [effect] : effect
    !isempty(e) && allunique(e) && issubset(e, fs) || throw(
        ArgumentError(
            "effect must be a factor ($(join(repr.(fs), ", "))), a vector of factors (their interaction) or :interaction (of all factors).",
        ),
    )
    return Base.filter(in(e), fs)
end

# Kronecker product of matrices of the factors, the first factor changes fastest
_mf_kron(M::Vector{Matrix{Float64}})::Matrix{Float64} =
    foldl((a, b) -> kron(b, a), M; init = ones(1, 1))

# data and hypothesis of the effect `e` (factors):
# - `Z`: data projected on the within-subject part of the effect: cells of its within-subject factors
#   (means over the other factors, without the lower-order effects) × subjects × points
# - `g`: group of each subject
# - `pid`: design of each point (number in `D`): the subjects without missing values (`ok`), their
#   groups (`g`), numbers of subjects of the groups (`ng`), matrix of the sum of squares of the
#   hypothesis for the means of the groups (`A`), residual degrees of freedom (`df`; 0: no test)
# - `db`, `dw`: degrees of freedom of the between- and within-subject part
# - `l`, `c`: contrasts of the groups and of the cells (1 degree of freedom: sign of t)
# - `rows`: permutations of subjects (effects with between-subject factors) or sign flips
function _mf_model(x::AbstractArray{<:Real}, des::NamedTuple, e::Vector{Symbol})::NamedTuple
    n = size(x, 1)
    X = reshape(collect(Float64, x), n, prod(des.wk; init = 1), :)
    np = size(X, 3)
    inb, inw = in.(des.bn, Ref(e)), in.(des.wn, Ref(e))
    # within-subject part
    Q = _mf_kron([
        i ? _mt_contrasts(k) * _mt_contrasts(k)' : fill(1 / k, k, 1)
        for (i, k) in zip(inw, des.wk)
    ])
    Y = reshape(permutedims(X, (1, 3, 2)), n * np, :) * Q
    Z = permutedims(reshape(Y, n, np, :), (3, 1, 2))
    # between-subject part
    L = _mf_kron([i ? _mt_contrasts(k) : ones(k, 1) for (i, k) in zip(inb, des.bk)])
    wk = des.wk[inw]
    D = NamedTuple[]
    found = Dict{BitVector, Int64}()
    pid = zeros(Int64, np)
    # missing values: NaN in all cells of the subject
    O = .!isnan.(@view Z[1, :, :])
    for j = 1:np
        ok = O[:, j]
        pid[j] = get!(found, ok) do
            g = des.g[ok]
            ng = [count(==(k), g) for k = 1:(des.ng)]
            df = all(>(0), ng) ? length(g) - des.ng : 0
            A = df > 0 ? L * inv(Symmetric(L' * (L ./ ng))) * L' : zeros(des.ng, des.ng)
            push!(D, (; ok, g, ng, A, df))
            return length(D)
        end
    end
    return (;
        Z, g = des.g, pid, D = [d for d in D], db = size(L, 2),
        dw = prod(wk .- 1; init = 1),
        l = L[:, 1],
        c = vec(_mf_kron([reshape([1.0; -1.0; zeros(k - 2)], :, 1) for k in wk])),
        rows = any(inb),
    )
end

# degrees of freedom of every point
function _mf_df(m::NamedTuple)::Tuple{Vector{Float64}, Vector{Float64}}
    d = [m.D[i].df for i in m.pid]
    return ifelse.(d .> 0, Float64(m.db * m.dw), NaN),
    ifelse.(d .> 0, Float64.(d .* m.dw), NaN)
end

# sphericity correction ε of every point, from the residual covariance (pooled over the groups) of
# the within-subject part of the effect
function _mf_eps(m::NamedTuple, method::Symbol)::Vector{Float64}
    np = length(m.pid)
    ep = [m.D[i].df > 0 ? 1.0 : NaN for i in m.pid]
    (method === :none || m.dw == 1) && return ep
    nc, d = size(m.Z, 1), m.dw
    Threads.@threads for r in _sample_blocks(np, 1; min_len = 64)
        for j in r
            des = m.D[m.pid[j]]
            des.df > 0 || continue
            R = m.Z[:, des.ok, j]
            for k in eachindex(des.ng)
                s = des.g .== k
                R[:, s] .-= mean(R[:, s]; dims = 2)
            end
            tr1 = sum(abs2, R) / des.df
            tr2 = 0.0
            for a = 1:nc, b = 1:nc
                v = 0.0
                for i in axes(R, 2)
                    v += R[a, i] * R[b, i]
                end
                tr2 += (v / des.df)^2
            end
            tr2 > 0 || continue
            e = tr1^2 / (d * tr2)
            if method === :hf
                den = d * (des.df - d * e)
                e = den > 0 ? min(1.0, ((des.df + 1) * d * e - 2) / den) : 1.0
            end
            ep[j] = e
        end
    end
    return ep
end

# function `f!(s, perm)`, which writes the F statistic (`signed`: effects with 1 degree of freedom,
# the signed t statistic) at each point to `s`; `perm`: `nothing`, order of the subjects or sign
# (±1) of the data of each subject. The statistic depends only on the means of the groups, as the total
# sum of squares is the same for all permutations. `res`: the data without the other effects
# (residuals of the model without the tested effect, Freedman & Lane 1983), for the permutations
function _mf_stat(m::NamedTuple, signed::Bool; res::Bool)
    Z = m.Z
    nc, n, np = size(Z)
    ng = length(m.D[1].ng)
    if res
        Z = copy(Z)
        for (p, des) in enumerate(m.D)
            des.df > 0 || continue
            # projection on the model without the tested effect: subjects × subjects
            G = Float64.(des.g .== (1:ng)')
            H = G * (Diagonal(1 ./ des.ng) - des.A ./ (des.ng * des.ng')) * G'
            js = findall(==(p), m.pid)
            Y = Z[:, des.ok, js]
            n1 = count(des.ok)
            R = reshape(permutedims(Y, (2, 1, 3)), n1, :)
            R = R .- H * R
            Z[:, des.ok, js] = permutedims(reshape(R, n1, nc, length(js)), (2, 1, 3))
        end
    end
    ss = [sum(abs2, @view(Z[:, m.D[m.pid[j]].ok, j])) for j = 1:np]
    return _MFStat(Z, ss, m.pid, [(d.ok, d.g, d.ng, d.A, d.df) for d in m.D], m.l, m.c,
        m.db * m.dw, m.dw, signed)
end

struct _MFStat
    Z::Array{Float64, 3}
    ss::Vector{Float64}
    pid::Vector{Int64}
    D::Vector{Tuple{BitVector, Vector{Int64}, Vector{Int64}, Matrix{Float64}, Int64}}
    l::Vector{Float64}
    c::Vector{Float64}
    d1::Int64
    dw::Int64
    signed::Bool
end

function (q::_MFStat)(
    s::AbstractVector{Float64},
    perm::Union{Nothing, Vector{Int64}, Vector{Float64}},
)::Nothing
    nc, n, np = size(q.Z)
    G = length(q.l)
    row = perm isa Vector{Int64} ? perm : collect(1:n)
    sgn = perm isa Vector{Float64} ? perm : ones(n)
    M = zeros(nc, G)
    @inbounds for j = 1:np
        ok, g, ng, A, df = q.D[q.pid[j]]
        if df <= 0
            s[j] = NaN
            continue
        end
        fill!(M, 0.0)
        # the subjects without missing values are assigned to the groups in the new order
        k = 0
        for i in row
            ok[i] || continue
            k += 1
            h = g[k]
            for c = 1:nc
                M[c, h] += sgn[i] * q.Z[c, i, j]
            end
        end
        sse = q.ss[j]
        for h = 1:G, c = 1:nc
            sse -= M[c, h]^2 / ng[h]
            M[c, h] /= ng[h]
        end
        ss1 = 0.0
        for h = 1:G, k = 1:G
            v = 0.0
            for c = 1:nc
                v += M[c, h] * M[c, k]
            end
            ss1 += A[k, h] * v
        end
        if sse > 1e-14 * q.ss[j]
            f = max(ss1, 0.0) / q.d1 / (sse / (q.dw * df))
            if q.signed
                con = 0.0
                for h = 1:G, c = 1:nc
                    con += q.l[h] * q.c[c] * M[c, h]
                end
                s[j] = copysign(sqrt(f), con)
            else
                s[j] = f
            end
        else
            s[j] = NaN
        end
    end
    return nothing
end

# random permutation for the effect: order of the subjects or, for the effects of within-subject
# factors only, sign flips of the differences of the levels of each subject (all levels together:
# unlike shuffling the levels, this does not assume sphericity)
_mf_randperm(rng::AbstractRNG, m::NamedTuple)::Union{Vector{Int64}, Vector{Float64}} =
    m.rows ? randperm(rng, size(m.Z, 2)) : rand(rng, (-1.0, 1.0), size(m.Z, 2))
