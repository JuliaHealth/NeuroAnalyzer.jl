export study_stats
export cluster_summary

"""
    study_stats(study, kind; <keyword arguments>)

Group statistics of a study measure (see `study_measure!()`): a test at every point (channel × time point, channel × frequency, channel × frequency × time point or, for functional connectivity, channel pair), corrected for multiple comparisons. The recordings of one subject are averaged first (see `study_averages()`), so each subject is one observation; bad channels (`NaN`) are left out of the test of their points.

Factors:

- a design column, e.g. `:group` (between subjects): independent t-test (2 levels) or one-way ANOVA (more levels), for one condition
- `:condition` (within subjects): paired t-test (2 conditions) or repeated-measures ANOVA (more conditions)
- `:session` (within subjects): paired t-test (2 sessions) or repeated-measures ANOVA (more sessions), for one condition; recordings are not averaged over sessions
- a between-subject and a within-subject factor, e.g. `[:group, :session]` (groups × study visits) or `[:group, :condition]`: mixed ANOVA (see `mass_anova_mixed()`), one `effect`: the main effect of either factor or their interaction (e.g. the change over the visits differs between the groups); effects with 1 degree of freedom (2 groups, 2 levels, or the interaction of 2 groups × 2 levels) are tested with the signed t statistic (`t² = F`), so `tail` can be used. Only subjects with data of all levels of the within-subject factor are used.

Follow-up comparisons of a mixed design use the single factors: `factor = :session` with `group` (the visits within one group), `factor = :group` with `condition` and `levels` (the groups at one condition), or `factor = :group` with `session` (the groups at one visit).

# Arguments

- `study::NeuroAnalyzer.STUDY`
- `kind::Symbol`: measure (`:avg`, `:psd`, `:tf`, `:itpc`, `:erds` or the name of an `:fc` or `:cor` measure, e.g. `:wpli`)
- `factor::Union{Symbol, Vector{Symbol}}=:group`: factor, or the two factors of a mixed design (see above)
- `effect::Union{Nothing, Symbol}=nothing`: effect of a mixed design: one of its factors (main effect) or `:interaction` (default)
- `levels::Union{Nothing, Vector{String}, Vector{Vector{String}}}=nothing`: levels to compare (e.g. two of three groups, conditions or sessions), in this order; `nothing`: all levels; mixed design: two vectors, the levels of each factor (in the order of `factor`; an empty vector: all levels)
- `condition::Union{Nothing, String}=nothing`: condition (between-subject factors and `:session`); may be omitted if the measure has one condition
- `group::Union{Nothing, String}=nothing`: subjects of one group (within-subject factors, not mixed designs); `nothing`: all subjects
- `session::Union{Nothing, String}=nothing`: recordings of one session (e.g. a study visit; not with the factor `:session`); `nothing`: all sessions (the recordings of a subject are averaged)
- `correction::Symbol=:cluster`: correction for multiple comparisons: `:cluster` (cluster-based permutation test), `:max` (max-statistic permutation test: tmax, Fmax), `:tfce` (threshold-free cluster enhancement, permutation test; for these three see `mass_perm()`), `:fdr`, `:by`, `:bky`, `:holm`, `:bonferroni` (see `p_adjust()`) or `:none`
- `alpha::Real=0.05`: significance level
- `db::Bool=true`: for `:psd` and `:tf`, test the power of each subject in dB
- `tail::Symbol=:both`: alternative hypothesis of t-tests: `:both`, `:right` (first level > second level; interaction of a mixed design: the difference first − second level of the within-subject factor is larger in the first group), `:left`
- `sphericity::Symbol=:gg`: correction of the degrees of freedom of the F-tests of within-subject factors with more than 2 levels (repeated-measures ANOVA, within-subject effects of a mixed design) for violations of sphericity: `:gg` (Greenhouse-Geisser), `:hf` (Huynh-Feldt) or `:none` (see `mass_anova_rm()`); not used by `:cluster`, `:max` and `:tfce` (the permutation tests do not assume sphericity)
- `nperm::Int64=1000`: number of permutations (`:cluster`, `:max`, `:tfce`)
- `cluster_alpha::Real=0.05`: cluster-forming threshold (`:cluster`)
- `tfce_e::Real=0.5`, `tfce_h::Real=2`: exponents of the extent and of the height (`:tfce`)
- `ch_adj::Union{Nothing, AbstractMatrix{Bool}}=nothing`: channel adjacency (`:cluster`, `:tfce`; see `channel_adjacency()`); `nothing`: channels are not adjacent; for `:fc` and `:cor`: adjacency of the channel pairs (of the channels for `:acor`, `:acov`), `nothing`: pairs sharing a channel are adjacent (`pair_adjacency()`; a cluster is a connected set of connections: network-based statistic, Zalesky et al. 2010)
- `rng::AbstractRNG=Random.default_rng()`: random number generator (`:cluster`, `:max`, `:tfce`)

# Returns

Named tuple:

- `kind::Symbol`, `factor::Union{Symbol, Vector{Symbol}}`, `levels::Union{Vector{String}, Vector{Vector{String}}}`: compared levels (mixed design: the levels of each factor)
- `effect::Symbol`: the tested effect (one factor: the factor)
- `measure::Symbol`: the measure (`kind`, or the name of an `:fc` or `:cor` measure)
- `test::Symbol`: `:ttest`, `:ttest_paired`, `:anova`, `:anova_rm`, `:anova_mixed` or `:ttest_mixed` (an effect of a mixed design with 1 degree of freedom)
- `n::Vector{Int64}`: number of subjects of each level (between-subject factors; mixed design: of each group) or of subjects with data of all levels (within-subject factors; the others are left out)
- `stat::Array{Float64}`: t or F statistic at every point, shape (channel, time or frequency) or (channel, frequency, time) for `:tf`, `:itpc` and `:erds`
- `p::Array{Float64}`: point-wise p-values (uncorrected)
- `p_adj::Array{Float64}`: corrected p-values: adjusted p-values, or for `:cluster` the p-value of the cluster of the point (`NaN` outside clusters)
- `mask::BitArray`: significant points (`p_adj < alpha`)
- `clusters::DataFrame`: clusters (`:cluster`; see `mass_perm()`), otherwise empty
- `cluster_id::Array{Int64}`: cluster of every point (`:cluster`; 0: none)
- `null::Vector{Float64}`: null distribution of the largest cluster mass (`:cluster`), the largest statistic (`:max`) or the largest TFCE score (`:tfce`; see `mass_perm()`), otherwise empty
- `threshold::Float64`: cluster-forming threshold (`:cluster`) or critical value (`:max`) of the statistic or critical value of the TFCE score (`:tfce`), see `mass_perm()`; otherwise `NaN`
- `tfce::Array{Float64}`: TFCE score of every point (`:tfce`), otherwise empty
- `labels::Vector{String}`, `t::Vector{Float64}`, `f::Vector{Float64}`: channels, time points, frequencies
- `correction::Symbol`, `db::Bool`
- `sphericity::Symbol`: the used sphericity correction (`:none` for `:cluster`, `:max` and `:tfce`), `eps::Array{Float64}`: its ε at every point (1: no correction)
- for `:fc` and `:cor`: `fun::Symbol`, `channels::Vector{String}`, `pairs::Matrix{Int64}`, `layout::Symbol` (see `study_measure!()`); `labels` are the labels of the pairs, `stat` etc. have the shape (pair, 1), (pair, frequency) or (pair, frequency, time point); see `fc_matrix()`

# See also

`study_averages()`, `study_avg()`, `study_values()`, `study_measure!()`, `cluster_summary()`, `mass_perm()`

# Examples

```julia
# groups
st = study_stats(study, :avg; factor = :group, condition = "target")
# conditions (within subjects)
st = study_stats(study, :avg; factor = :condition, levels = ["target", "standard"])
cluster_summary(st)
plot_study_stats(st)
# significant points and the critical t value
st = study_stats(study, :avg; factor = :condition, correction = :max)
st.threshold
```

# References

1. Zalesky, A., Fornito, A., & Bullmore, E. T. (2010). Network-based statistic: identifying differences in brain networks. NeuroImage, 53(4), 1197-1207.
"""
function study_stats(
    study::NA.STUDY,
    kind::Symbol;
    factor::Union{Symbol, Vector{Symbol}} = :group,
    effect::Union{Nothing, Symbol} = nothing,
    levels::Union{Nothing, Vector{String}, Vector{Vector{String}}} = nothing,
    condition::Union{Nothing, String} = nothing,
    group::Union{Nothing, String} = nothing,
    session::Union{Nothing, String} = nothing,
    correction::Symbol = :cluster,
    alpha::Real = 0.05,
    db::Bool = true,
    tail::Symbol = :both,
    sphericity::Symbol = :gg,
    nperm::Int64 = 1000,
    cluster_alpha::Real = 0.05,
    tfce_e::Real = 0.5,
    tfce_h::Real = 2,
    ch_adj::Union{Nothing, AbstractMatrix{Bool}} = nothing,
    rng::AbstractRNG = Random.default_rng(),
)::NamedTuple
    # validate
    _check_var(
        correction,
        [:cluster, :max, :tfce, :fdr, :by, :bky, :holm, :bonferroni, :none],
        "correction",
    )
    _check_var(tail, [:both, :right, :left], "tail")
    _check_var(sphericity, [:gg, :hf, :none], "sphericity")
    0 < alpha < 1 || throw(ArgumentError("alpha must be in (0, 1)."))
    measure = _study_kind(kind)
    m = _study_measure(study, measure)
    kind = m.kind
    # FC: connections sharing a channel are adjacent (network-based statistic)
    # (measures of single channels: channel adjacency as for the other measures)
    kind in _STUDY_PAIR_KINDS && m.layout !== :chan && correction in (:cluster, :tfce) &&
        isnothing(ch_adj) &&
        (ch_adj = pair_adjacency(m.pairs))
    d, idx = _study_measure_rows(study, m)
    if !isnothing(session)
        :session in (factor isa Symbol ? [factor] : factor) &&
            throw(ArgumentError("session is not used with factor :session (see levels)."))
        ks = d.session .== session
        any(ks) || throw(ArgumentError("No recordings of session $(repr(session))."))
        d, idx = d[ks, :], idx[ks]
    end
    X = collect(selectdim(m.data, 1, idx))
    db = db && kind in (:psd, :tf)
    db && (X = map(x -> x > 0 ? 10 * log10(x) : NaN, X))
    rest = size(X)[3:end]
    mixed = factor isa Vector{Symbol}
    if mixed
        # mixed design: one between-subject and one within-subject factor
        length(factor) == 2 && count(in((:condition, :session)), factor) == 1 || throw(
            ArgumentError(
                "factor must be a between-subject factor (a design column, e.g. :group) and a within-subject factor (:condition or :session), e.g. [:group, :session].",
            ),
        )
        wf = factor[findfirst(in((:condition, :session)), factor)]
        bf = factor[findfirst(!in((:condition, :session)), factor)]
        bf === :subject && throw(ArgumentError("factor must not be :subject."))
        bf in propertynames(d) || throw(ArgumentError("Design table has no column $bf."))
        isnothing(group) ||
            throw(ArgumentError("group is not used with a mixed design (see levels)."))
        eff = something(effect, :interaction)
        eff in (bf, wf, :interaction) || throw(
            ArgumentError("effect must be :$bf, :$wf or :interaction."),
        )
        meff = eff === bf ? :between : eff === wf ? :within : :interaction
        levels isa Vector{String} && throw(
            ArgumentError(
                "levels of a mixed design: a vector of 2 vectors (levels of $(factor[1]) and $(factor[2]); empty: all levels).",
            ),
        )
        if !isnothing(levels)
            length(levels) == 2 || throw(
                ArgumentError(
                    "levels of a mixed design: a vector of 2 vectors (levels of $(factor[1]) and $(factor[2]); empty: all levels).",
                ),
            )
            blev, wlev = factor[1] === bf ? (levels[1], levels[2]) : (levels[2], levels[1])
        else
            blev, wlev = String[], String[]
        end
        within = true
    else
        isnothing(effect) || effect === factor ||
            throw(
                ArgumentError(
                    "effect is used with a mixed design (factor = [:group, :session]).",
                ),
            )
        levels isa Vector{Vector{String}} &&
            throw(ArgumentError("levels must be a vector of levels of $factor."))
        within = factor in (:condition, :session)
        factor === :subject && throw(ArgumentError("factor must not be :subject."))
        within || factor in propertynames(d) ||
            throw(ArgumentError("Design table has no column $factor."))
        if !within && !isnothing(group)
            throw(
                ArgumentError(
                    "group selects subjects of within-subject factors; use levels for $factor.",
                ),
            )
        end
    end

    # one condition: between-subject factors and sessions
    function _one_condition()
        if isnothing(condition)
            length(m.conditions) == 1 || throw(
                ArgumentError(
                    "condition must be given (conditions: $(join(repr.(m.conditions), ", "))).",
                ),
            )
            return 1
        end
        return only(_study_conditions(m, condition))
    end

    if mixed
        # between-subject level of every subject
        bcol = string.(d[!, bf])
        subj = unique(d.subject)
        for s in subj
            length(unique(bcol[d.subject .== s])) == 1 || throw(
                ArgumentError(
                    "Subject $s has several levels of $bf (a within-subject factor?).",
                ),
            )
        end
        sg = [bcol[findfirst(==(s), d.subject)] for s in subj]
        blv = isempty(blev) ? unique(sg) : blev
        for l in blv
            l in sg || throw(ArgumentError("Level $(repr(l)) not found in $bf."))
        end
        if wf === :condition
            isnothing(condition) || throw(
                ArgumentError(
                    "condition is not used with factor :condition (see levels).",
                ),
            )
            lv = isempty(wlev) ? m.conditions : wlev
            ci = _study_conditions(m, lv)
            # subjects (in the order of subj) × conditions × points
            Y = cat(
                [
                    reshape(
                        _study_subject_avg(selectdim(X, 2, c), d,
                            trues(DataFrames.nrow(d)), false),
                        :, 1, rest...) for c in ci
                ]...; dims = 2)
        else
            c = _one_condition()
            lv = isempty(wlev) ? unique(d.session) : wlev
            for l in lv
                l in d.session ||
                    throw(ArgumentError("Level $(repr(l)) not found in session."))
            end
            Y = fill(NaN, length(subj), length(lv), rest...)
            for (k, s) in enumerate(subj), (l, ses) in enumerate(lv)
                r = findfirst(i -> d.subject[i] == s && d.session[i] == ses,
                    1:DataFrames.nrow(d))
                isnothing(r) && continue
                selectdim(selectdim(Y, 1, k), 1, l) .= selectdim(selectdim(X, 1, r), 1, c)
            end
        end
        # subjects of the compared levels of the between-subject factor
        keep = sg .∈ Ref(blv)
        Y = Y[keep, ntuple(_ -> Colon(), ndims(Y) - 1)...]
        sg = sg[keep]
        length(blv) >= 2 || throw(
            ArgumentError(
                "At least 2 levels of $bf are needed (levels: $(join(repr.(blv), ", "))).",
            ),
        )
    elseif factor === :condition
        !isnothing(condition) &&
            throw(
                ArgumentError(
                    "condition is not used with factor = :condition (see levels).",
                ),
            )
        lv = isnothing(levels) ? m.conditions : levels
        ci = _study_conditions(m, lv)
        sel = isnothing(group) ? trues(DataFrames.nrow(d)) : d.group .== group
        any(sel) || throw(ArgumentError("No recordings of group $(repr(group))."))
        # subjects × conditions × points
        Y = cat(
            [
                reshape(_study_subject_avg(selectdim(X, 2, c), d, sel, false),
                    :, 1, rest...) for c in ci
            ]...; dims = 2)
        n = [size(Y, 1)]
    elseif factor === :session
        c = _one_condition()
        sel = isnothing(group) ? trues(DataFrames.nrow(d)) : d.group .== group
        any(sel) || throw(ArgumentError("No recordings of group $(repr(group))."))
        lv = isnothing(levels) ? unique(d.session[sel]) : levels
        subj = unique(d.subject[sel])
        Y = fill(NaN, length(subj), length(lv), rest...)
        for (k, s) in enumerate(subj), (l, ses) in enumerate(lv)
            r = findfirst(i -> sel[i] && d.subject[i] == s && d.session[i] == ses,
                1:DataFrames.nrow(d))
            isnothing(r) && continue
            selectdim(selectdim(Y, 1, k), 1, l) .= selectdim(selectdim(X, 1, r), 1, c)
        end
        n = [length(subj)]
    else
        c = _one_condition()
        col = string.(d[!, factor])
        lv = isnothing(levels) ? unique(col) : levels
        for l in lv
            l in col || throw(ArgumentError("Level $(repr(l)) not found in $factor."))
        end
        # a subject must belong to one level
        for s in unique(d.subject)
            length(unique(col[d.subject .== s])) == 1 || throw(
                ArgumentError(
                    "Subject $s has several levels of $factor (a within-subject factor?).",
                ),
            )
        end
        G = [_study_subject_avg(selectdim(X, 2, c), d, col .== l, false) for l in lv]
        n = [size(g, 1) for g in G]
    end
    length(lv) >= 2 || throw(
        ArgumentError("At least 2 levels are needed (levels: $(join(repr.(lv), ", ")))."),
    )
    if mixed
        # subjects with data of all levels of the within-subject factor
        ok = [
            all(l -> !all(isnan, selectdim(selectdim(Y, 1, k), 1, l)), axes(Y, 2))
            for k in axes(Y, 1)
        ]
        nd = count(.!ok)
        nd > 0 && _info("$nd subject(s) without data of all levels of $wf left out.")
        G = [Y[ok .& (sg .== l), ntuple(_ -> Colon(), ndims(Y) - 1)...] for l in blv]
        n = [size(g, 1) for g in G]
        all(>=(1), n) && sum(n) > length(n) || throw(
            ArgumentError(
                "Not enough subjects with data of all levels of $wf (subjects per level of $bf: $(join(n, ", "))).",
            ),
        )
    elseif within
        # subjects with data of all levels
        ok = [
            all(l -> !all(isnan, selectdim(selectdim(Y, 1, k), 1, l)), axes(Y, 2))
            for k in axes(Y, 1)
        ]
        nd = count(.!ok)
        nd > 0 && _info("$nd subject(s) without data of all levels left out.")
        Y = Y[ok, ntuple(_ -> Colon(), ndims(Y) - 1)...]
        n = [size(Y, 1)]
        n[1] >= 2 || throw(
            ArgumentError("Fewer than 2 subjects have data of all levels of $factor."),
        )
    else
        all(>=(1), n) && sum(n) > length(n) ||
            throw(
                ArgumentError(
                    "Not enough subjects (subjects per level: $(join(n, ", "))).",
                ),
            )
    end
    test = if mixed
        _mt_mix_df(meff, length(blv), length(lv), sum(n))[1] == 1 ? :ttest_mixed :
        :anova_mixed
    else
        within ? (length(lv) == 2 ? :ttest_paired : :anova_rm) :
        (length(lv) == 2 ? :ttest : :anova)
    end
    test in (:anova, :anova_rm, :anova_mixed) && tail !== :both &&
        throw(ArgumentError("F-tests are right-tailed: tail must be :both."))

    if correction in (:cluster, :max, :tfce)
        kw = (;
            method = correction, nperm, cluster_alpha, alpha, tfce_e, tfce_h, rng,
            ch_adj = correction === :max ? nothing : ch_adj,
        )
        r = if test === :ttest
            mass_perm(G[1], G[2]; tail, kw...)
        elseif test === :ttest_paired
            mass_perm(
                selectdim(Y, 2, 1), selectdim(Y, 2, 2); paired = true, tail, kw...,
            )
        elseif test === :anova
            mass_perm(G...; test = :anova, kw...)
        elseif mixed
            mass_perm(G...; test = :anova_mixed, effect = meff, tail, kw...)
        else
            mass_perm(Y; test = :anova_rm, kw...)
        end
        stat, p, p_adj, mask = r.stat, r.p, r.p_adj, r.mask
        clusters, cluster_id = r.clusters, r.cluster_id
        null, threshold, tfce = r.null, r.threshold, r.tfce
        ep = ones(size(stat))
    else
        r = if mixed
            sm, _, d2 = _mt_fmix(_mt_mix_groups(G), meff, test === :ttest_mixed)
            rmx =
                test === :ttest_mixed ? nothing :
                mass_anova_mixed(G...; sphericity = sphericity)[meff]
            pm = isnothing(rmx) ? reshape(_mt_tp(sm, d2, tail), rest) : rmx.p
            (t = reshape(sm, rest), f = reshape(sm, rest), p = pm,
                eps = isnothing(rmx) ? ones(rest) : rmx.eps)
        elseif test === :ttest
            mass_ttest(G[1], G[2]; tail = tail)
        elseif test === :ttest_paired
            mass_ttest(selectdim(Y, 2, 1), selectdim(Y, 2, 2); paired = true, tail = tail)
        elseif test === :anova
            mass_anova(G...)
        else
            mass_anova_rm(Y; sphericity = sphericity)
        end
        stat = test in (:ttest, :ttest_paired) ? r.t : r.f
        p = r.p
        ep = haskey(r, :eps) ? r.eps : ones(size(stat))
        p_adj = correction === :none ? copy(p) : p_adjust(p; method = correction)
        mask = .!isnan.(p_adj) .& (p_adj .< alpha)
        clusters = DataFrame(:id => Int64[], :sign => Int64[], :mass => Float64[],
            :size => Int64[], :p => Float64[])
        cluster_id = zeros(Int64, size(stat))
        null, threshold = Float64[], NaN
        tfce = zeros(ntuple(_ -> 0, ndims(stat)))
    end

    r = (
        kind = kind,
        measure = measure,
        factor = factor,
        effect = mixed ? eff : factor,
        levels = mixed ?
                 (
            factor[1] === bf ? [string.(blv), string.(lv)] :
            [string.(lv), string.(blv)]
        ) : string.(lv),
        test = test,
        n = n,
        stat = stat,
        p = p,
        p_adj = p_adj,
        mask = mask,
        clusters = clusters,
        cluster_id = cluster_id,
        null = null,
        threshold = threshold,
        tfce = tfce,
        labels = m.labels,
        t = m.t,
        f = m.f,
        correction = correction,
        sphericity = correction in (:cluster, :max, :tfce) ? :none : sphericity,
        eps = ep,
        db = db,
    )
    kind in _STUDY_PAIR_KINDS && (
        r = merge(
            r,
            (fun = m.fun, channels = m.channels, pairs = m.pairs, layout = m.layout),
        )
    )
    return r
end

"""
    cluster_summary(st)

Table of the clusters of a cluster-based permutation test of a study measure (`study_stats()` with `correction = :cluster`): their mass, size, p-value, extent in time and/or frequency, channels and peak.

# Arguments

- `st::NamedTuple`: result of `study_stats()` with `correction = :cluster`

# Returns

- `DataFrame`: one row per cluster (in the order of `st.clusters`, sorted by p-value):
    - `id`, `sign` (+1, -1), `mass`, `size` (number of points), `p`: as in `st.clusters`
    - `significant`: the cluster is significant (its points are in `st.mask`)
    - `t_start`, `t_end`: extent in seconds (`:avg`, `:tf`, `:itpc`, `:erds`, `:fc`, `:cor` with time points)
    - `f_start`, `f_end`: extent in Hz (`:psd`, `:tf`, `:itpc`, `:erds`, `:fc` with frequencies)
    - `n_channels`, `channels`: channels of the cluster (labels joined by ", "); for `:fc` and `:cor`: the channel pairs (connections)
    - `peak`: statistic of largest magnitude in the cluster, `peak_channel` (for `:fc` and `:cor`: the pair) and `peak_t` (with time points) and/or `peak_f` (with frequencies): its point

# See also

`study_stats()`, `plot_study_clusters()`
"""
function cluster_summary(st::NamedTuple)::DataFrame
    all(
        k -> haskey(st, k),
        (:kind, :clusters, :cluster_id, :stat, :mask, :labels, :correction),
    ) ||
        throw(ArgumentError("st must be a result of study_stats()."))
    st.correction === :cluster ||
        throw(
            ArgumentError(
                "st must be a result of study_stats() with correction = :cluster.",
            ),
        )
    has_t =
        st.kind in (:avg, :tf, :itpc, :erds) ||
        (st.kind in _STUDY_PAIR_KINDS && !isempty(st.t))
    has_f =
        st.kind in (:psd, :tf, :itpc, :erds) ||
        (st.kind in _STUDY_PAIR_KINDS && !isempty(st.f))
    df = DataFrame(
        :id => Int64[], :sign => Int64[], :mass => Float64[], :size => Int64[],
        :p => Float64[], :significant => Bool[],
    )
    has_t && (df.t_start = Float64[]; df.t_end = Float64[])
    has_f && (df.f_start = Float64[]; df.f_end = Float64[])
    df.n_channels = Int64[]
    df.channels = String[]
    df.peak = Float64[]
    df.peak_channel = String[]
    has_t && (df.peak_t = Float64[])
    has_f && (df.peak_f = Float64[])
    for c in eachrow(st.clusters)
        pts = findall(==(c.id), st.cluster_id)
        isempty(pts) && continue
        chs = sort(unique(p[1] for p in pts))
        pk = pts[argmax([abs(st.stat[p]) for p in pts])]
        r = Dict{Symbol, Any}(
            :id => c.id, :sign => c.sign, :mass => c.mass, :size => c.size, :p => c.p,
            :significant => any(st.mask[p] for p in pts),
            :n_channels => length(chs), :channels => join(st.labels[chs], ", "),
            :peak => st.stat[pk], :peak_channel => st.labels[pk[1]],
        )
        # time: last dimension; frequency: second dimension
        if has_t
            ti = [p[ndims(st.stat)] for p in pts]
            r[:t_start], r[:t_end] = st.t[minimum(ti)], st.t[maximum(ti)]
            r[:peak_t] = st.t[pk[ndims(st.stat)]]
        end
        if has_f
            fi = [p[2] for p in pts]
            r[:f_start], r[:f_end] = st.f[minimum(fi)], st.f[maximum(fi)]
            r[:peak_f] = st.f[pk[2]]
        end
        push!(df, r)
    end
    return df
end
