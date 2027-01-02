export study_stats
export study_contrasts
export cluster_summary

"""
    study_stats(study, kind; <keyword arguments>)

Group statistics of a study measure (see `study_measure!()`): a test at every point (channel × time point, channel × frequency, channel × frequency × time point or, for functional connectivity, channel pair), corrected for multiple comparisons. The recordings of one subject are averaged first (see `study_averages()`), so each subject is one observation; bad channels (`NaN`) are left out of the test of their points.

Factors:

- a design column, e.g. `:group` (between subjects): independent t-test (2 levels; `equal_var = false`: Welch's t-test for groups with unequal variances) or one-way ANOVA (more levels), for one condition
- `:condition` (within subjects): paired t-test (2 conditions) or repeated-measures ANOVA (more conditions)
- `:session` (within subjects): paired t-test (2 sessions) or repeated-measures ANOVA (more sessions), for one condition; recordings are not averaged over sessions
- a between-subject and a within-subject factor, e.g. `[:group, :session]` (groups × study visits) or `[:group, :condition]`: mixed ANOVA (see `mass_anova_mixed()`), one `effect`: the main effect of either factor or their interaction (e.g. the change over the visits differs between the groups); effects with 1 degree of freedom (2 groups, 2 levels, or the interaction of 2 groups × 2 levels) are tested with the signed t statistic (`t² = F`), so `tail` can be used. Only subjects with data of all levels of the within-subject factor are used.
- several between- and/or within-subject factors, e.g. `[:stimulus, :attention]`, `[:group, :sex]` or `[:group, :session, :condition]`: factorial ANOVA (see `mass_anova(x; between, within)`), one `effect`: a main effect or the interaction of any of the factors; effects with 1 degree of freedom (only factors with 2 levels) are tested with the signed t statistic. Only subjects with data of all combinations of the levels of the within-subject factors are used.

Contrasts of the levels (`weights`): a question about more than 2 levels, tested with 1 degree of freedom, e.g. a linear trend over 3 visits: `factor = :session, weights = (session = [-1, 0, 1],)`, or one condition against the mean of two others: `weights = (condition = [1, -0.5, -0.5],)`. A planned contrast is more powerful than the F-test of all differences and has a direction (signed t statistic). In a design with several factors the effects of this factor are those of its contrast, e.g. with `factor = [:group, :session]` the interaction: the trend differs between the groups. Choose the weights before the analysis. Several contrasts in one call: `study_contrasts()`.

The conditions may be combinations of several factors, e.g. `"face_att"`, `"face_unatt"`, `"house_att"`, `"house_unatt"`: `cond_design` is the table of their levels; its columns are used as within-subject factors. Conditions with the same levels of the tested factors are averaged.

The more points are tested, the lower is the power of the corrected tests. Limit the tests to the channels, times and frequencies of interest (`ch`, `tlim`, `flim`), or test mean values in windows (`windows`, `bands`), e.g. channels × 3 time windows instead of channels × 500 time points, or data downsampled to consecutive windows of 20 ms (`windows = 0.02`). Choose them before the analysis, not after looking at the differences.

Follow-up comparisons: `at` tests an effect at one level of other factors (simple effects), e.g. `factor = :session, at = (group = "p",)` (the visits within one group); all pairwise comparisons in one call: `study_contrasts()`.

Covariates: numeric columns of the design table (e.g. age, symptom severity), see `mass_anova(x; between, within, covariates)`:

- without `factor`: regression: the relation of the data and the covariate, e.g. `covariates = :age` (one covariate: the test of the Pearson correlation); several covariates: `effect` is the tested one, adjusted for the others (partial correlation)
- with factors: ANCOVA: the factors are tested as above, adjusted for the covariates (at their mean), e.g. `factor = :group, covariates = :age`
- `effect` may also be a covariate (e.g. `:age`: its slope, the same in all groups) or a vector of factors and one covariate: `[:group, :age]`: the slopes differ between the groups (ANCOVA assumes that they do not), `[:condition, :severity]`: the difference between the conditions is related to the severity

Each subject has one value: a covariate that differs between the recordings of a subject is averaged (to use the value of each recording: `model = :lmm`, see below; to test the relation of the changes, add the change of the covariate to the design table). Subjects without a value are left out.

Linear mixed model (`model = :lmm`, see `mass_lmm()`): for studies with several recordings of each subject (e.g. visits), if some of them are missing, or if the covariates or factors change between them. Every recording is one observation, recordings are not averaged:

- subjects with missing visits are used (the tests above use only subjects with data of all levels)
- covariates have one value for each recording, e.g. the symptom severity at each visit: `covariates = :severity`; only recordings without a value are left out
- design columns may change between the recordings of a subject, e.g. the treatment of a crossover study
- the factors and effects are given as above, e.g. `factor = [:group, :session]`, `effect = :interaction`. The conditions of one recording are averaged, or, if the tested effect includes a factor of the conditions, their difference is tested: this factor must have 2 levels (see `levels`) or `weights`
- at least some subjects must have 2 recordings

# Arguments

- `study::NeuroAnalyzer.STUDY`
- `kind::Symbol`: measure (`:avg`, `:psd`, `:tf`, `:itpc`, `:erds` or the name of an `:fc` or `:cor` measure, e.g. `:wpli`)
- `factor::Union{Nothing, Symbol, Vector{Symbol}}=nothing`: factor, or the factors of a mixed or factorial design (see above): design columns, `:session`, `:condition` or the columns of `cond_design`; `nothing`: `:group`, with `covariates`: no factor
- `covariates::Union{Nothing, Symbol, Vector{Symbol}}=nothing`: covariate(s) (see above): numeric columns of the design table
- `model::Symbol=:anova`: `:anova` (t-tests, ANOVA, ANCOVA, regression: one observation per subject and level) or `:lmm` (linear mixed model: one observation per recording, see above)
- `effect::Union{Nothing, Symbol, Vector{Symbol}}=nothing`: effect of a mixed or factorial design: one of its factors (main effect), a vector of factors (their interaction) or `:interaction` (of all factors, default); also a covariate or its interaction with factors (see above)
- `levels::Union{Nothing, Vector{String}, Vector{Vector{String}}}=nothing`: levels to compare (e.g. two of three groups, conditions or sessions), in this order; `nothing`: all levels; mixed or factorial design: a vector for each factor, its levels (in the order of `factor`; an empty vector: all levels)
- `weights::NamedTuple=(;)`: contrasts of factors: a weight of each level (in the order of `levels`, give them both; their sum must be 0), see above; scaled, so that the sum of the positive weights is 1
- `condition::Union{Nothing, String}=nothing`: condition (between-subject factors and `:session`); may be omitted if the measure has one condition
- `cond_design::Union{Nothing, DataFrame}=nothing`: factors of the conditions: the column `condition` (names of the conditions; the other conditions are not used) and one column for each factor, e.g. `DataFrame(condition = ["fa", "fu", "ha", "hu"], stimulus = ["face", "face", "house", "house"], attention = ["att", "unatt", "att", "unatt"])`; not used with `condition`. If none of its factors is tested, the conditions are averaged
- `at::NamedTuple=(;)`: one level of each of the factors that are not tested, e.g. `(group = "p", attention = "att")`: design columns, `session`, `condition` or columns of `cond_design`
- `group::Union{Nothing, String}=nothing`: subjects of one group (one within-subject factor; otherwise see `at`); `nothing`: all subjects
- `session::Union{Nothing, String}=nothing`: recordings of one session (e.g. a study visit; not with the factor `:session`); `nothing`: all sessions (the recordings of a subject are averaged)
- `ch::Union{Nothing, String, Vector{String}}=nothing`: tested channel(s), for `:fc` and `:cor` channel pair(s) (labels of the measure); `nothing`: all
- `tlim::Union{Nothing, Tuple{Real, Real}}=nothing`: tested time range in seconds (for `:xcor`, `:xcov`, `:acor`, `:acov`: lags); `nothing`: all time points
- `flim::Union{Nothing, Tuple{Real, Real}}=nothing`: tested frequency range in Hz; `nothing`: all frequencies
- `windows::Union{Nothing, Real, Vector{<:Tuple{Real, Real}}}=nothing`: test the means in time windows instead of time points: vector of windows in seconds (start ≤ t < end), e.g. `[(0.1, 0.2), (0.3, 0.5)]`, or the width of consecutive windows in `tlim` (the last one may be shorter)
- `bands::Union{Nothing, Real, Vector{<:Tuple{Real, Real}}}=nothing`: test the means in frequency bands in Hz instead of frequencies, as `windows` (a width: consecutive bands in `flim`); the power is averaged in dB (`db = true`)
- `correction::Symbol=:cluster`: correction for multiple comparisons: `:cluster` (cluster-based permutation test; consecutive windows or bands are adjacent), `:max` (max-statistic permutation test: tmax, Fmax), `:tfce` (threshold-free cluster enhancement, permutation test; for these three see `mass_perm()`), `:fdr`, `:by`, `:bky`, `:holm`, `:bonferroni` (see `p_adjust()`) or `:none`
- `alpha::Real=0.05`: significance level
- `db::Bool=true`: for `:psd` and `:tf`, test the power of each subject in dB
- `tail::Symbol=:both`: alternative hypothesis of t-tests: `:both`, `:right` (first level > second level; interaction of a mixed design: the difference first − second level of the within-subject factor is larger in the first group), `:left`
- `equal_var::Bool=true`: if `false`, Welch's t-test: two groups (one between-subject factor with 2 levels, without covariates) with unequal variances, with all corrections (permutation tests: see the notes of `mass_perm()`); recommended for groups of different sizes
- `sphericity::Symbol=:gg`: correction of the degrees of freedom of the F-tests of within-subject factors with more than 2 levels (repeated-measures ANOVA, within-subject effects of a mixed design) for violations of sphericity: `:gg` (Greenhouse-Geisser), `:hf` (Huynh-Feldt) or `:none` (see `mass_anova_rm()`); not used by `:cluster`, `:max` and `:tfce` (the permutation tests do not assume sphericity, see `mass_perm()`)
- `nperm::Int64=1000`: number of random permutations (`:cluster`, `:max`, `:tfce`); if the data have at most `nperm + 1` different permutations (few subjects), all of them are used (exact test, see `mass_perm()`)
- `cluster_alpha::Real=0.05`: cluster-forming threshold (`:cluster`)
- `tfce_e::Real=0.5`, `tfce_h::Real=2`: exponents of the extent and of the height (`:tfce`)
- `ch_adj::Union{Nothing, AbstractMatrix{Bool}}=nothing`: channel adjacency (`:cluster`, `:tfce`; see `channel_adjacency()`) of the tested channels or of all channels of the measure; `nothing`: channels are not adjacent; for `:fc` and `:cor`: adjacency of the channel pairs (of the channels for `:acor`, `:acov`), `nothing`: pairs sharing a channel are adjacent (`pair_adjacency()`; a cluster is a connected set of connections: network-based statistic, Zalesky et al. 2010)
- `rng::AbstractRNG=Random.default_rng()`: random number generator (`:cluster`, `:max`, `:tfce`)

# Returns

Named tuple:

- `kind::Symbol`, `factor::Union{Symbol, Vector{Symbol}}`, `levels::Union{Vector{String}, Vector{Vector{String}}}`: compared levels (mixed and factorial designs: the levels of each factor)
- `effect::Union{Symbol, Vector{Symbol}}`: the tested effect (one factor: the factor; factorial design: interactions of some of the factors as a vector)
- `at::NamedTuple`: levels of the other factors (see above)
- `weights::NamedTuple`: the (scaled) weights of the contrasts
- `covariates::Vector{Symbol}`
- `r::Array{Float64}`, `slope::Array{Float64}`: effects of covariates with 1 degree of freedom: partial correlation coefficient (one covariate without factors: Pearson correlation) and regression slope (units of the data per unit of the covariate; interactions: difference of the slopes) at every point, otherwise empty
- `measure::Symbol`: the measure (`kind`, or the name of an `:fc` or `:cor` measure)
- `test::Symbol`: `:ttest`, `:ttest_welch`, `:ttest_paired`, `:anova`, `:anova_rm`, `:anova_mixed` or `:ttest_mixed` (an effect of a mixed design with 1 degree of freedom), `:anova_factorial` or `:ttest_factorial`; with covariates: `:regression` (no factors; t statistic), `:ttest_ancova` or `:anova_ancova`; `:ttest_contrast`: an effect with `weights`; `model = :lmm`: `:ttest_lmm` or `:anova_lmm`
- `n::Vector{Int64}`: number of subjects of each level (between-subject factors; mixed design: of each group; factorial design: of each combination of the levels of the between-subject factors, the first factor changes fastest) or of subjects with data of all levels (within-subject factors; the others are left out); `model = :lmm`: number of recordings in each combination of the levels of the factors, except those of the conditions
- `stat::Array{Float64}`: t or F statistic at every point, shape (channel, time or frequency) or (channel, frequency, time) for `:tf`, `:itpc` and `:erds`
- `p::Array{Float64}`: point-wise p-values (uncorrected)
- `df1::Array{Float64}`, `df2::Array{Float64}`: degrees of freedom at every point (without the sphericity correction)
- `d_scale::Array{Float64}`: Cohen's d at every point is `stat .* d_scale` (t statistics except covariates, otherwise empty); see `effect_size()`
- `p_adj::Array{Float64}`: corrected p-values: adjusted p-values, or for `:cluster` the p-value of the cluster of the point (`NaN` outside clusters)
- `mask::BitArray`: significant points (`p_adj < alpha`)
- `clusters::DataFrame`: clusters (`:cluster`; see `mass_perm()`), otherwise empty
- `cluster_id::Array{Int64}`: cluster of every point (`:cluster`; 0: none)
- `null::Vector{Float64}`: null distribution of the largest cluster mass (`:cluster`), the largest statistic (`:max`) or the largest TFCE score (`:tfce`; see `mass_perm()`), otherwise empty
- `threshold::Float64`: cluster-forming threshold (`:cluster`) or critical value (`:max`) of the statistic or critical value of the TFCE score (`:tfce`), see `mass_perm()` (Welch's t-test: of z values instead of t values); otherwise `NaN`
- `tfce::Array{Float64}`: TFCE score of every point (`:tfce`), otherwise empty
- `exact::Bool`: all permutations were used (`:cluster`, `:max`, `:tfce`)
- `labels::Vector{String}`, `t::Vector{Float64}`, `f::Vector{Float64}`: tested channels, time points, frequencies (with `windows` or `bands`: means of their points)
- `windows::Vector{Tuple{Float64, Float64}}`, `bands::Vector{Tuple{Float64, Float64}}`: limits of the time windows and frequency bands; empty: not used
- `correction::Symbol`, `db::Bool`
- `sphericity::Symbol`: the used sphericity correction (`:none` for `:cluster`, `:max` and `:tfce`), `eps::Array{Float64}`: its ε at every point (1: no correction)
- for `:fc` and `:cor`: `fun::Symbol`, `channels::Vector{String}`, `pairs::Matrix{Int64}`, `layout::Symbol` (see `study_measure!()`); `labels` are the labels of the pairs, `stat` etc. have the shape (pair, 1), (pair, frequency) or (pair, frequency, time point); see `fc_matrix()`
- for `model = :lmm`: `n_subjects::Int64`: number of subjects, `est::Array{Float64}`, `se::Array{Float64}`: estimated effect (difference of the means, or slope) and its standard error at every point (effects with 1 degree of freedom, otherwise empty), `icc::Array{Float64}`: intraclass correlation (see `mass_lmm()`)

# See also

`study_contrasts()`, `effect_size()`, `study_averages()`, `study_avg()`, `study_values()`, `study_measure!()`, `cluster_summary()`, `mass_perm()`, `mass_lmm()`

# Examples

```julia
# groups
st = study_stats(study, :avg; factor = :group, condition = "target")
# groups with unequal variances
st = study_stats(study, :avg; factor = :group, condition = "target", equal_var = false)
# conditions (within subjects)
st = study_stats(study, :avg; factor = :condition, levels = ["target", "standard"])
cluster_summary(st)
plot_study_stats(st)
# significant points and the critical t value
st = study_stats(study, :avg; factor = :condition, correction = :max)
st.threshold
# mean amplitudes in two time windows
st = study_stats(study, :avg; factor = :condition, windows = [(0.1, 0.2), (0.3, 0.5)],
    correction = :max)
# 0-600 ms, downsampled to 20 ms, three channels
st = study_stats(study, :avg; factor = :condition, ch = ["Fz", "Cz", "Pz"],
    tlim = (0, 0.6), windows = 0.02)
# 2 stimuli × 2 levels of attention (4 conditions)
cd = DataFrame(condition = ["fa", "fu", "ha", "hu"],
    stimulus = ["face", "face", "house", "house"],
    attention = ["att", "unatt", "att", "unatt"])
st = study_stats(study, :avg; factor = [:stimulus, :attention], cond_design = cd)
# main effect of the stimulus, its interaction with the group
st = study_stats(study, :avg; factor = [:group, :stimulus, :attention], cond_design = cd,
    effect = :stimulus)
st = study_stats(study, :avg; factor = [:group, :stimulus, :attention], cond_design = cd,
    effect = [:group, :stimulus])
# simple effect: the stimuli without attention
st = study_stats(study, :avg; factor = :stimulus, cond_design = cd,
    at = (attention = "unatt",))
# correlation with age in one group; map of the correlation coefficients
st = study_stats(study, :avg; covariates = :age, condition = "target", at = (group = "p",))
plot_study_stats(st; value = :r)
# groups adjusted for age, equality of the slopes
st = study_stats(study, :avg; factor = :group, covariates = :age, condition = "target")
st = study_stats(study, :avg; factor = :group, covariates = :age, condition = "target",
    effect = [:group, :age])
# linear trend over 3 visits, its difference between the groups
st = study_stats(study, :avg; factor = :session, condition = "target",
    levels = ["1", "2", "3"], weights = (session = [-1, 0, 1],))
st = study_stats(study, :avg; factor = [:group, :session], condition = "target",
    levels = [String[], ["1", "2", "3"]], weights = (session = [-1, 0, 1],))
# linear mixed model: groups × visits, also subjects with missing visits
st = study_stats(study, :avg; factor = [:group, :session], condition = "target",
    model = :lmm)
# symptom severity at each visit
st = study_stats(study, :avg; covariates = :severity, condition = "target", model = :lmm)
```

# References

1. Zalesky, A., Fornito, A., & Bullmore, E. T. (2010). Network-based statistic: identifying differences in brain networks. NeuroImage, 53(4), 1197-1207.
"""
function study_stats(
    study::NA.STUDY,
    kind::Symbol;
    factor::Union{Nothing, Symbol, Vector{Symbol}} = nothing,
    covariates::Union{Nothing, Symbol, Vector{Symbol}} = nothing,
    model::Symbol = :anova,
    effect::Union{Nothing, Symbol, Vector{Symbol}} = nothing,
    levels::Union{Nothing, Vector{String}, Vector{Vector{String}}} = nothing,
    weights::NamedTuple = (;),
    condition::Union{Nothing, String} = nothing,
    cond_design::Union{Nothing, DataFrame} = nothing,
    at::NamedTuple = (;),
    group::Union{Nothing, String} = nothing,
    session::Union{Nothing, String} = nothing,
    ch::Union{Nothing, String, Vector{String}} = nothing,
    tlim::Union{Nothing, Tuple{Real, Real}} = nothing,
    flim::Union{Nothing, Tuple{Real, Real}} = nothing,
    windows::Union{Nothing, Real, Vector{<:Tuple{Real, Real}}} = nothing,
    bands::Union{Nothing, Real, Vector{<:Tuple{Real, Real}}} = nothing,
    correction::Symbol = :cluster,
    alpha::Real = 0.05,
    db::Bool = true,
    tail::Symbol = :both,
    equal_var::Bool = true,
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
    _check_var(model, [:anova, :lmm], "model")
    0 < alpha < 1 || throw(ArgumentError("alpha must be in (0, 1)."))
    welch_err = ArgumentError(
        "equal_var = false (Welch's t-test) requires one between-subject factor with 2 levels, without covariates; more groups: study_contrasts().",
    )
    covs =
        isnothing(covariates) ? Symbol[] : covariates isa Symbol ? [covariates] : covariates
    factor = something(factor, isempty(covs) ? :group : Symbol[])
    measure = _study_kind(kind)
    m = _study_measure(study, measure)
    kind = m.kind
    d, idx = _study_measure_rows(study, m)
    if !isnothing(session)
        :session in (factor isa Symbol ? [factor] : factor) &&
            throw(ArgumentError("session is not used with factor :session (see levels)."))
        ks = d.session .== session
        any(ks) || throw(ArgumentError("No recordings of session $(repr(session))."))
        d, idx = d[ks, :], idx[ks]
    end
    # factors of the conditions and levels of the factors that are not tested
    fs = factor isa Symbol ? [factor] : factor
    isempty(fs) && isempty(covs) && throw(ArgumentError("factor must not be empty."))
    allunique([fs; covs]) ||
        throw(ArgumentError("The factors and covariates must be different."))
    cond_design = _study_cond_design(m, d, cond_design)
    d, idx, cond_design, condition = _study_at(d, idx, cond_design, condition, at, fs)
    X = collect(selectdim(m.data, 1, idx))
    db = db && kind in (:psd, :tf)
    db && (X = map(x -> x > 0 ? 10 * log10(x) : NaN, X))
    # tested channels, time points and frequencies
    nch = length(m.labels)
    m, X, chi, lims = _study_select(m, X; ch, tlim, flim, windows, bands)
    if correction === :max
        ch_adj = nothing
    elseif !isnothing(ch_adj) && size(ch_adj) == (nch, nch)
        ch_adj = ch_adj[chi, chi]
    elseif isnothing(ch_adj) && kind in _STUDY_PAIR_KINDS && m.layout !== :chan &&
           correction in (:cluster, :tfce)
        # FC: connections sharing a channel are adjacent (network-based statistic)
        # (measures of single channels: channel adjacency as for the other measures)
        ch_adj = pair_adjacency(m.pairs)
    end
    # factors of the conditions that are tested
    cf =
        isnothing(cond_design) ? Symbol[] :
        Base.filter(f -> f !== :condition && f in propertynames(cond_design), fs)
    isw = f -> f in (:condition, :session) || f in cf
    nw = count(isw, fs)
    factor isa Vector{Symbol} && length(fs) == 1 &&
        throw(
            ArgumentError("One factor must be a symbol, e.g. factor = $(repr(fs[1]))."),
        )
    if model === :lmm
        equal_var || throw(welch_err)
        factor isa Symbol && levels isa Vector{String} && (levels = [levels])
        return _study_stats_lmm(
            m, X, d, fs, cf, cond_design;
            covs, measure, lims, effect, levels, weights, condition, group, correction,
            alpha, db, tail, at,
            perm = (; nperm, cluster_alpha, tfce_e, tfce_h, ch_adj, rng),
        )
    end
    if !isempty(covs) || !isempty(weights) ||
       (factor isa Vector{Symbol} && !(length(fs) == 2 && nw == 1))
        equal_var || throw(welch_err)
        # one factor: a vector of its levels
        factor isa Symbol && levels isa Vector{String} && (levels = [levels])
        return _study_stats_factorial(
            m, X, d, fs, cf, cond_design;
            covs, measure, lims, effect, levels, weights, condition, group, correction,
            alpha, db, tail,
            sphericity, at,
            perm = (; nperm, cluster_alpha, tfce_e, tfce_h, ch_adj, rng),
        )
    end
    # one factor or mixed design: the levels of the factor of the conditions are the conditions
    tested = factor
    if !isnothing(cond_design)
        isnothing(condition) ||
            throw(ArgumentError("condition is not used with cond_design (see at)."))
        :condition in fs &&
            throw(ArgumentError("factor :condition is not used with cond_design."))
        X, cl = _study_cond_average(m, X, cond_design, cf,
            [String[] for _ in cf])
        m = merge(m, (conditions = isempty(cf) ? ["all"] : cl[1],))
        rn = f -> f in cf ? :condition : f
        factor = factor isa Symbol ? rn(factor) : rn.(factor)
        effect isa Symbol && (effect = rn(effect))
        effect isa Vector{Symbol} && (effect = rn.(effect))
    end
    rest = size(X)[3:end]
    mixed = factor isa Vector{Symbol}
    if effect isa Vector{Symbol}
        effect =
            length(effect) == 1 ? effect[1] :
            mixed && length(effect) == 2 && issetequal(effect, factor) ? :interaction :
            throw(ArgumentError("effect must be factors of the design (factor)."))
    end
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
        (length(lv) == 2 ? (equal_var ? :ttest : :ttest_welch) : :anova)
    end
    equal_var || test === :ttest_welch || throw(welch_err)
    test === :ttest_welch && minimum(n) < 2 &&
        throw(
            ArgumentError(
                "Welch's t-test requires at least 2 subjects of each level (subjects per level: $(join(n, ", "))).",
            ),
        )
    test in (:anova, :anova_rm, :anova_mixed) && tail !== :both &&
        throw(ArgumentError("F-tests are right-tailed: tail must be :both."))

    if correction in (:cluster, :max, :tfce)
        kw = (;
            method = correction, nperm, cluster_alpha, alpha, tfce_e, tfce_h, rng,
            ch_adj = correction === :max ? nothing : ch_adj,
        )
        r = if test in (:ttest, :ttest_welch)
            mass_perm(G[1], G[2]; equal_var, tail, kw...)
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
        null, threshold, tfce, exact = r.null, r.threshold, r.tfce, r.exact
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
        elseif test in (:ttest, :ttest_welch)
            mass_ttest(G[1], G[2]; equal_var, tail)
        elseif test === :ttest_paired
            mass_ttest(selectdim(Y, 2, 1), selectdim(Y, 2, 2); paired = true, tail = tail)
        elseif test === :anova
            mass_anova(G...)
        else
            mass_anova_rm(Y; sphericity = sphericity)
        end
        stat = test in (:ttest, :ttest_welch, :ttest_paired) ? r.t : r.f
        p = r.p
        ep = haskey(r, :eps) ? r.eps : ones(size(stat))
        p_adj = correction === :none ? copy(p) : p_adjust(p; method = correction)
        mask = .!isnan.(p_adj) .& (p_adj .< alpha)
        clusters = DataFrame(:id => Int64[], :sign => Int64[], :mass => Float64[],
            :size => Int64[], :p => Float64[])
        cluster_id = zeros(Int64, size(stat))
        null, threshold, exact = Float64[], NaN, false
        tfce = zeros(ntuple(_ -> 0, ndims(stat)))
    end

    # degrees of freedom, Cohen's d
    df1, df2, d_scale = if mixed
        _study_dof(
            cat(G...; dims = 1), (g = reduce(vcat, fill.(eachindex(n), n)),),
            (w = length(lv),),
            meff === :between ? [:g] : meff === :within ? [:w] : [:g, :w],
        )
    elseif test === :ttest_welch
        A, B = _mt_mat(G[1]), _mt_mat(G[2])
        ones(rest), reshape(_mt_t2(A, B; equal_var)[2], rest),
        reshape(_mt_welch_scale(A, B), rest)
    elseif within
        _study_dof(Y, (;), (w = length(lv),), [:w])
    else
        _study_dof(
            cat(G...; dims = 1), (g = reduce(vcat, fill.(eachindex(n), n)),), (;), [:g],
        )
    end

    r = (
        kind = kind,
        measure = measure,
        factor = tested,
        effect = !mixed ? tested :
                 eff === :interaction ? eff : tested[findfirst(==(eff), factor)],
        at = at,
        weights = (;),
        covariates = covs,
        r = zeros(ntuple(_ -> 0, ndims(stat))),
        slope = zeros(ntuple(_ -> 0, ndims(stat))),
        levels = mixed ?
                 (
            factor[1] === bf ? [string.(blv), string.(lv)] :
            [string.(lv), string.(blv)]
        ) : string.(lv),
        test = test,
        n = n,
        stat = stat,
        p = p,
        df1 = df1,
        df2 = df2,
        d_scale = d_scale,
        p_adj = p_adj,
        mask = mask,
        clusters = clusters,
        cluster_id = cluster_id,
        null = null,
        threshold = threshold,
        tfce = tfce,
        exact = exact,
        labels = m.labels,
        t = m.t,
        f = m.f,
        correction = correction,
        sphericity = correction in (:cluster, :max, :tfce) ? :none : sphericity,
        eps = ep,
        db = db,
        lims...,
    )
    kind in _STUDY_PAIR_KINDS && (
        r = merge(
            r,
            (fun = m.fun, channels = m.channels, pairs = m.pairs, layout = m.layout),
        )
    )
    return r
end

# the measure has time points, frequencies (the last dimension: time points)
_study_has_t(m)::Bool =
    m.kind in (:avg, :tf, :itpc, :erds) || (m.kind in _STUDY_PAIR_KINDS && !isempty(m.t))
_study_has_f(m)::Bool =
    m.kind in (:psd, :tf, :itpc, :erds) || (m.kind in _STUDY_PAIR_KINDS && !isempty(m.f))

# tested points of the measure `m` and its values `X` (recordings × conditions × channels × points):
# selected channels (`chi`), time points and frequencies, or means (without NaN) in time windows
# and frequency bands (their limits: `lims`)
function _study_select(
    m, X::AbstractArray;
    ch::Union{Nothing, String, Vector{String}},
    tlim::Union{Nothing, Tuple{Real, Real}},
    flim::Union{Nothing, Tuple{Real, Real}},
    windows::Union{Nothing, Real, Vector{<:Tuple{Real, Real}}},
    bands::Union{Nothing, Real, Vector{<:Tuple{Real, Real}}},
)
    hast, hasf = _study_has_t(m), _study_has_f(m)
    hast || isnothing(tlim) && isnothing(windows) ||
        throw(
            ArgumentError("tlim and windows are not used: the measure has no time points."),
        )
    hasf || isnothing(flim) && isnothing(bands) ||
        throw(
            ArgumentError("flim and bands are not used: the measure has no frequencies."),
        )
    # channels
    chi = collect(eachindex(m.labels))
    if !isnothing(ch)
        chs = ch isa String ? [ch] : ch
        !isempty(chs) && allunique(chs) ||
            throw(ArgumentError("ch must be one or more different channels."))
        i = indexin(chs, m.labels)
        any(isnothing, i) && throw(
            ArgumentError("Not in the measure: $(join(chs[isnothing.(i)], ", "))."),
        )
        chi = Int64.(i)
        X = collect(selectdim(X, 3, chi))
        m = merge(m, (labels = m.labels[chi], unit = m.unit[chi]))
        haskey(m, :pairs) && (m = merge(m, (pairs = m.pairs[chi, :],)))
    end
    # points along the dimension `dm` (local names differ from those of the enclosing function: a
    # closure shares its variables)
    function points(X, dm, x, lim, win, nl, nw)
        none = Tuple{Float64, Float64}[]
        if isnothing(win)
            isnothing(lim) && return X, x, none
            lim[1] <= lim[2] || throw(ArgumentError("$nl[1] must be ≤ $nl[2]."))
            p = findall(v -> lim[1] <= v <= lim[2], x)
            isempty(p) && throw(ArgumentError("$nl contains no points of the measure."))
            return collect(selectdim(X, dm, p)), x[p], none
        end
        win isa Vector && !isnothing(lim) &&
            throw(ArgumentError("$nl is not used with a vector of $nw."))
        lm, pts =
            win isa Vector ? _topo_windows(x; windows = win) :
            _topo_windows(x; width = win, lim)
        Y = map(pts) do p
            V = selectdim(X, dm, p)
            ok = .!isnan.(V)
            return sum(ifelse.(ok, V, 0.0); dims = dm) ./ sum(ok; dims = dm)
        end
        return cat(Y...; dims = dm), [mean(x[p]) for p in pts], lm
    end
    w = b = Tuple{Float64, Float64}[]
    if hast
        X, t, w = points(X, ndims(X), m.t, tlim, windows, "tlim", "windows")
        m = merge(m, (t = t,))
    end
    if hasf
        X, f, b = points(X, 4, m.f, flim, bands, "flim", "bands")
        m = merge(m, (f = f,))
    end
    return m, X, chi, (windows = w, bands = b)
end

# result of study_stats() at all channels and points of the measure `m`, for plots and
# study_values(): `stat`, `mask`, `cluster_id`; points that were not tested: NaN, `false` and 0
function _study_stats_grid(st::NamedTuple, m)::NamedTuple
    err = ArgumentError("stats and the measure have different channels or points.")
    # for each point of the measure, its number in the result (0: not tested)
    function index(x, y, w)
        w = something(w, Tuple{Float64, Float64}[])
        if isempty(w)
            allunique(y) && issubset(y, x) || throw(err)
            return something.(indexin(x, y), 0)
        end
        # (local names differ from those of the enclosing function: a closure shares its variables)
        num = zeros(Int64, length(x))
        for (k, p) in enumerate(_topo_windows(x; windows = w)[2])
            num[p] .= k
        end
        return num
    end
    ix = [index(m.labels, st.labels, nothing)]
    _study_has_f(m) && push!(ix, index(m.f, st.f, get(st, :bands, nothing)))
    _study_has_t(m) && push!(ix, index(m.t, st.t, get(st, :windows, nothing)))
    length(ix) == 1 && push!(ix, [1])
    length(ix) == ndims(st.mask) &&
    size(st.mask) == (
        length(st.labels), (_study_has_f(m) ? (length(st.f),) : ())...,
        (_study_has_t(m) ? (length(st.t),) : ())...,
        (_study_has_f(m) || _study_has_t(m) ? () : (1,))...,
    ) || throw(err)
    grid(V, none) = [all(>(0), i) ? V[i...] : none for i in Iterators.product(ix...)]
    return merge(
        st,
        (
            stat = grid(st.stat, NaN), mask = BitArray(grid(st.mask, false)),
            cluster_id = grid(st.cluster_id, 0), labels = m.labels, t = m.t, f = m.f,
        ),
    )
end

# validated table of the factors of the conditions (levels as strings)
_study_cond_design(m, d::DataFrame, ::Nothing) = nothing
function _study_cond_design(m, d::DataFrame, cond_design::DataFrame)::DataFrame
    nms = propertynames(cond_design)
    :condition in nms && length(nms) >= 2 && DataFrames.nrow(cond_design) >= 1 || throw(
        ArgumentError(
            "cond_design must have the column condition and at least one column with the levels of a factor.",
        ),
    )
    for f in nms
        (f in propertynames(d) || f === :interaction) && throw(
            ArgumentError("cond_design: $f is a column of the design table (or reserved)."),
        )
        any(ismissing, cond_design[!, f]) &&
            throw(ArgumentError("cond_design: missing values in the column $f."))
    end
    cd = DataFrame([f => string.(cond_design[!, f]) for f in nms])
    allunique(cd.condition) ||
        throw(ArgumentError("cond_design must have one row for each condition."))
    _study_conditions(m, cd.condition)
    return cd
end

# recordings, conditions of `cond_design` and condition at one level of the factors `at`
function _study_at(
    d::DataFrame, idx::Vector{Int64}, cond_design::Union{Nothing, DataFrame},
    condition::Union{Nothing, String}, at::NamedTuple, factors::Vector{Symbol},
)
    for (f, v) in pairs(at)
        f in factors && throw(ArgumentError("at: $f is the tested factor."))
        l = string(v)
        if f === :condition
            isnothing(condition) || throw(ArgumentError("condition is given twice."))
            condition = l
        elseif !isnothing(cond_design) && f in propertynames(cond_design)
            k = cond_design[!, f] .== l
            any(k) || throw(ArgumentError("at: level $(repr(l)) not found in $f."))
            cond_design = cond_design[k, :]
        elseif f in propertynames(d)
            k = string.(d[!, f]) .== l
            any(k) || throw(ArgumentError("at: level $(repr(l)) not found in $f."))
            d, idx = d[k, :], idx[k]
        else
            throw(ArgumentError("at: no factor $f."))
        end
    end
    return d, idx, cond_design, condition
end

# averages of the conditions with the same levels of the factors `cf` of `cond_design`:
# recordings × combinations of the levels (the first factor changes fastest) × points, and the
# levels of each factor (`levels`: the used ones, empty: all)
function _study_cond_average(
    m, X::AbstractArray, cond_design::DataFrame, cf::Vector{Symbol},
    levels::Vector{Vector{String}},
)
    lv = [isempty(l) ? unique(cond_design[!, f]) : l for (f, l) in zip(cf, levels)]
    for (f, l) in zip(cf, lv), v in l
        v in cond_design[!, f] ||
            throw(ArgumentError("Level $(repr(v)) not found in $f."))
    end
    cells = map(vec(collect(Iterators.product(lv...)))) do c
        k = trues(DataFrames.nrow(cond_design))
        for (f, v) in zip(cf, c)
            k .&= cond_design[!, f] .== v
        end
        any(k) || throw(
            ArgumentError(
                "cond_design: no condition with $(join(["$f = $v" for (f, v) in zip(cf, c)], ", ")).",
            ),
        )
        return mean(
            selectdim(X, 2, _study_conditions(m, cond_design.condition[k]));
            dims = 2,
        )
    end
    return cat(cells...; dims = 2), lv
end

# study_stats() of a factorial design (`X`: recordings × conditions × points of the recordings
# `d`; `cf`: tested factors of `cond_design`; `covs`: covariates; `perm`: arguments of mass_perm())
function _study_stats_factorial(
    m, X::AbstractArray, d::DataFrame, fs::Vector{Symbol}, cf::Vector{Symbol},
    cond_design::Union{Nothing, DataFrame};
    covs::Vector{Symbol}, measure::Symbol, lims::NamedTuple, effect, levels,
    weights::NamedTuple, condition,
    group,
    correction::Symbol,
    alpha::Real,
    db::Bool, tail::Symbol,
    sphericity::Symbol, at::NamedTuple, perm::NamedTuple,
)::NamedTuple
    kind = m.kind
    rest = size(X)[3:end]
    isnothing(group) || throw(
        ArgumentError(
            "group is not used with a factorial design, covariates or weights (see levels and at).",
        ),
    )
    lv = _study_levels(levels, fs)
    lvf = f -> lv[findfirst(==(f), fs)]
    wf = Base.filter(f -> f in (:condition, :session) || f in cf, fs)
    bf = Base.filter(!in(wf), fs)
    for f in bf
        f === :subject && throw(ArgumentError("factor must not be :subject."))
        f in propertynames(d) || throw(ArgumentError("Design table has no column $f."))
    end

    # cells of the conditions: recordings × cells × points
    X, cw = _study_cond_cells!(lv, m, X, cond_design, cf, fs, condition)

    # subjects × (sessions) × cells of the conditions × points
    subj = unique(d.subject)
    dw = Symbol[]
    if :session in fs
        l = isempty(lvf(:session)) ? unique(d.session) : lvf(:session)
        for v in l
            v in d.session || throw(ArgumentError("Level $(repr(v)) not found in session."))
        end
        lv[findfirst(==(:session), fs)] = l
        Y = fill(NaN, length(subj), length(l), size(X)[2:end]...)
        for (k, s) in enumerate(subj), (i, ses) in enumerate(l)
            r = findfirst((d.subject .== s) .& (d.session .== ses))
            isnothing(r) && continue
            selectdim(selectdim(Y, 1, k), 1, i) .= selectdim(X, 1, r)
        end
        push!(dw, :session)
    else
        Y = _study_subject_avg(X, d, trues(DataFrames.nrow(d)), false)
    end
    append!(dw, cw)
    # one dimension for each within-subject factor, in the order of the factors
    wk = [length(lvf(f)) for f in dw]
    Y = reshape(Y, length(subj), wk..., rest...)
    Y = permutedims(
        Y,
        [1; 1 .+ [findfirst(==(f), dw) for f in wf]; (1 + length(dw)) .+ (1:length(rest))],
    )

    # levels of the between-subject factors of every subject
    B = zeros(Int64, length(subj), length(bf))
    for (i, f) in enumerate(bf)
        col = string.(d[!, f])
        sl = map(subj) do s
            v = unique(col[d.subject .== s])
            length(v) == 1 || throw(
                ArgumentError(
                    "Subject $s has several levels of $f (a within-subject factor?).",
                ),
            )
            return v[1]
        end
        l = isempty(lvf(f)) ? unique(sl) : lvf(f)
        for v in l
            v in sl || throw(ArgumentError("Level $(repr(v)) not found in $f."))
        end
        lv[findfirst(==(f), fs)] = l
        B[:, i] = something.(indexin(sl, l), 0)
    end
    _study_check_levels(fs, lv)
    # subjects of the used levels, with data of all cells
    keep = [all(>(0), @view B[k, :]) for k in axes(B, 1)]
    # covariates of every subject (NaN: no value)
    C = _study_covariates(d, subj, covs)
    okc = [all(isfinite, @view C[k, :]) for k in axes(C, 1)]
    nd = count(keep .& .!okc)
    nd > 0 && _info("$nd subject(s) without a value of $(join(covs, ", ")) left out.")
    keep .&= okc
    nc = prod([length(lvf(f)) for f in wf]; init = 1)
    V = reshape(Y, length(subj), nc, :)
    ok = [all(c -> !all(isnan, @view V[k, c, :]), 1:nc) for k in axes(V, 1)]
    nd = count(keep .& .!ok)
    nd > 0 && _info(
        "$nd subject(s) without data$(isempty(wf) ? "" : " of all levels of $(join(wf, ", "))") left out.",
    )
    sel = findall(keep .& ok)
    # the levels in the order of `levels`: the first subject has the first levels
    sel = sel[sortperm([B[k, :] for k in sel])]
    Y = Y[sel, ntuple(_ -> Colon(), ndims(Y) - 1)...]
    B = B[sel, :]
    C = C[sel, :]
    bk = [length(lvf(f)) for f in bf]
    n =
        isempty(bf) ? [length(sel)] :
        [
            count(k -> B[k, :] == collect(c), axes(B, 1))
            for c in vec(collect(Iterators.product(Base.OneTo.(bk)...)))
        ]
    all(>=(1), n) && sum(n) > length(n) || throw(
        ArgumentError(
            "Not enough subjects" *
            (
                isempty(bf) ? "." :
                " (subjects in the combinations of the levels of $(join(bf, ", ")): $(join(n, ", ")))."
            ),
        ),
    )

    # test
    between = NamedTuple{Tuple(bf)}(Tuple(B[:, i] for i in eachindex(bf)))
    within = NamedTuple{Tuple(wf)}(Tuple(length(lvf(f)) for f in wf))
    covariates = NamedTuple{Tuple(covs)}(Tuple(C[:, i] for i in eachindex(covs)))
    weights = _study_weights(weights, fs, lv)
    des = _mf_design(Y, between, within, covariates; weights)
    eff = _mf_effect(des, something(effect, :interaction))
    t1 = all(f -> f in covs || haskey(weights, f) || length(lvf(f)) == 2, eff)
    !t1 && tail !== :both &&
        throw(ArgumentError("F-tests are right-tailed: tail must be :both."))
    permuted = correction in (:cluster, :max, :tfce)
    fm = _mf_model(Y, des, eff)
    fm.df > 0 || throw(
        ArgumentError(
            "Not enough subjects ($(length(sel)))$(isempty(covs) ? "" : " for the covariates, or a covariate is constant in a group").",
        ),
    )
    df1, df2 = _mf_df(fm)
    r = if permuted
        mass_perm(
            Y; test = :anova_factorial, between, within, covariates, weights,
            effect = eff,
            tail,
            method = correction, alpha, perm...,
            ch_adj = correction === :max ? nothing : perm.ch_adj,
        )
    else
        s = zeros(length(fm.pid))
        _mf_stat(fm, t1; res = false)(s, nothing)
        ep = _mf_eps(fm, sphericity)
        p = t1 ? _mt_tp(s, df2, tail) : _mt_fp(s, df1 .* ep, df2 .* ep)
        p_adj = correction === :none ? copy(p) : p_adjust(p; method = correction)
        (
            stat = reshape(s, rest), p = reshape(p, rest), p_adj = reshape(p_adj, rest),
            mask = BitArray(reshape(.!isnan.(p_adj) .& (p_adj .< alpha), rest)),
            clusters = DataFrame(:id => Int64[], :sign => Int64[], :mass => Float64[],
                :size => Int64[], :p => Float64[]),
            cluster_id = zeros(Int64, rest), null = Float64[], threshold = NaN,
            tfce = zeros(ntuple(_ -> 0, length(rest))), exact = false,
            eps = reshape(ep, rest),
        )
    end

    # Cohen's d; slope and correlation of the covariate
    d_scale =
        t1 && !any(in(covs), eff) ? reshape(_mf_scale(fm), rest) :
        zeros(ntuple(_ -> 0, length(rest)))
    slope, pr =
        t1 && any(in(covs), eff) ? reshape.(_mf_slope(fm), Ref(rest)) :
        (zeros(ntuple(_ -> 0, length(rest))), zeros(ntuple(_ -> 0, length(rest))))

    eff =
        length(eff) == 1 ? eff[1] :
        length(eff) == length(fs) && !any(in(covs), eff) ? :interaction :
        Base.filter(in(eff), [fs; covs])
    slv = [string.(l) for l in lv]
    con = any(in(keys(weights)), eff isa Symbol ? (eff === :interaction ? fs : [eff]) : eff)
    res = (
        kind = kind, measure = measure, factor = length(fs) == 1 ? fs[1] : fs,
        effect = eff, at = at, weights = weights, covariates = covs, r = pr,
        slope = slope,
        levels = length(fs) == 1 ? slv[1] : slv,
        test = isempty(covs) ?
               (t1 ? (con ? :ttest_contrast : :ttest_factorial) : :anova_factorial) :
               isempty(fs) ? :regression : t1 ? :ttest_ancova : :anova_ancova,
        n = n, stat = r.stat, p = r.p, df1 = reshape(df1, rest),
        df2 = reshape(df2, rest),
        d_scale = d_scale,
        p_adj = r.p_adj, mask = r.mask,
        clusters = r.clusters, cluster_id = r.cluster_id, null = r.null,
        threshold = r.threshold, tfce = r.tfce, exact = r.exact, labels = m.labels,
        t = m.t, f = m.f,
        correction = correction, sphericity = permuted ? :none : sphericity,
        eps = permuted ? ones(rest) : r.eps, db = db, lims...,
    )
    kind in _STUDY_PAIR_KINDS && (
        res = merge(
            res,
            (fun = m.fun, channels = m.channels, pairs = m.pairs, layout = m.layout),
        )
    )
    return res
end

# levels of each factor of a factorial design (empty: all levels)
function _study_levels(levels, fs::Vector{Symbol})::Vector{Vector{String}}
    isnothing(levels) && return [String[] for _ in fs]
    levels isa Vector{Vector{String}} && length(levels) == length(fs) ||
        throw(
            ArgumentError(
                "levels of a factorial design: a vector of $(length(fs)) vectors (levels of $(join(fs, ", ")); empty: all levels).",
            ),
        )
    return copy(levels)
end

# valid (scaled) weights of the levels `lv` of the factors `fs`
function _study_weights(
    weights::NamedTuple, fs::Vector{Symbol}, lv::Vector{Vector{String}},
)::NamedTuple
    issubset(keys(weights), fs) ||
        throw(ArgumentError("weights must be given for the factors ($(join(fs, ", ")))."))
    return NamedTuple(
        f => _mf_weights(w, length(lv[findfirst(==(f), fs)]), f) for
        (f, w) in pairs(weights)
    )
end

function _study_check_levels(fs::Vector{Symbol}, lv::Vector{Vector{String}})::Nothing
    for (f, l) in zip(fs, lv)
        allunique(l) || throw(ArgumentError("The levels of $f must be different."))
        length(l) >= 2 || throw(
            ArgumentError(
                "At least 2 levels of $f are needed (levels: $(join(repr.(l), ", "))).",
            ),
        )
    end
    return nothing
end

# cells of the tested factors of the conditions: recordings × cells × points, and these factors;
# their levels are written to `lv` (levels of the factors `fs`)
function _study_cond_cells!(
    lv::Vector{Vector{String}}, m, X::AbstractArray,
    cond_design::Union{Nothing, DataFrame},
    cf::Vector{Symbol}, fs::Vector{Symbol}, condition::Union{Nothing, String},
)
    lvf = f -> lv[findfirst(==(f), fs)]
    rest = ntuple(_ -> Colon(), ndims(X) - 2)
    if !isnothing(cond_design)
        isnothing(condition) ||
            throw(ArgumentError("condition is not used with cond_design (see at)."))
        :condition in fs &&
            throw(ArgumentError("factor :condition is not used with cond_design."))
        X, cl =
            _study_cond_average(m, X, cond_design, cf, Vector{String}[lvf(f) for f in cf])
        for (f, l) in zip(cf, cl)
            lv[findfirst(==(f), fs)] = l
        end
        return X, cf
    elseif :condition in fs
        isnothing(condition) || throw(
            ArgumentError("condition is not used with factor :condition (see levels)."),
        )
        l = isempty(lvf(:condition)) ? m.conditions : lvf(:condition)
        lv[findfirst(==(:condition), fs)] = l
        return X[:, _study_conditions(m, l), rest...], [:condition]
    end
    isnothing(condition) && length(m.conditions) > 1 &&
        throw(
            ArgumentError(
                "condition must be given (conditions: $(join(repr.(m.conditions), ", "))).",
            ),
        )
    ci = isnothing(condition) ? [1] : _study_conditions(m, condition)
    return X[:, ci, rest...], Symbol[]
end

# study_stats() with a linear mixed model (arguments as of _study_stats_factorial()): each recording
# is one observation: the mean of its conditions, or their difference if they are in the effect
function _study_stats_lmm(
    m, X::AbstractArray, d::DataFrame, fs::Vector{Symbol}, cf::Vector{Symbol},
    cond_design::Union{Nothing, DataFrame};
    covs::Vector{Symbol}, measure::Symbol, lims::NamedTuple, effect, levels,
    weights::NamedTuple, condition,
    group,
    correction::Symbol,
    alpha::Real,
    db::Bool, tail::Symbol, at::NamedTuple, perm::NamedTuple,
)::NamedTuple
    kind = m.kind
    rest = size(X)[3:end]
    none = zeros(ntuple(_ -> 0, length(rest)))
    lv = _study_levels(levels, fs)
    X, cw = _study_cond_cells!(lv, m, X, cond_design, cf, fs, condition)
    rf = Base.filter(!in(cw), fs)
    eff = _mf_effect((bn = fs, wn = Symbol[], cn = covs), something(effect, :interaction))

    # level of each factor of every recording (0: not used)
    keep = trues(DataFrames.nrow(d))
    if !isnothing(group)
        :group in fs && throw(ArgumentError("group is a factor (see levels)."))
        keep .&= d.group .== group
        any(keep) || throw(ArgumentError("No recordings of group $(repr(group))."))
    end
    B = zeros(Int64, DataFrames.nrow(d), length(rf))
    for (i, f) in enumerate(rf)
        f === :subject && throw(ArgumentError("factor must not be :subject."))
        f in propertynames(d) || throw(ArgumentError("Design table has no column $f."))
        col = string.(d[!, f])
        k = findfirst(==(f), fs)
        isempty(lv[k]) && (lv[k] = unique(col[keep]))
        for v in lv[k]
            v in col || throw(ArgumentError("Level $(repr(v)) not found in $f."))
        end
        B[:, i] = something.(indexin(col, lv[k]), 0)
    end
    _study_check_levels(fs, lv)
    ec = Base.filter(in(cw), eff)
    nl = f -> length(lv[findfirst(==(f), fs)])
    weights = _study_weights(weights, fs, lv)
    for f in ec
        nl(f) == 2 || haskey(weights, f) ||
            throw(
                ArgumentError(
                    "model = :lmm: the tested factor of the conditions ($f) must have 2 levels (see levels) or weights.",
                ),
            )
    end
    t1 = all(f -> f in covs || haskey(weights, f) || nl(f) == 2, eff)
    !t1 && tail !== :both &&
        throw(ArgumentError("F-tests are right-tailed: tail must be :both."))

    # mean or difference of the conditions of every recording
    w = vec(
        _mf_kron([
            f in ec ? _mf_contrasts(nl(f), get(weights, f, nothing), f)[2] :
            fill(1 / nl(f), nl(f), 1) for f in cw
        ]),
    )
    Y = reshape(
        sum(reshape(w, 1, :) .* reshape(X, size(X, 1), length(w), :); dims = 2),
        size(X, 1), :,
    )
    keep .&= [all(>(0), @view B[k, :]) for k in axes(B, 1)]
    # covariates of every recording
    C = _study_covariates(d, covs)
    okc = [all(isfinite, @view C[k, :]) for k in axes(C, 1)]
    nd = count(keep .& .!okc)
    nd > 0 && _info("$nd recording(s) without a value of $(join(covs, ", ")) left out.")
    keep .&= okc
    ok = [!all(isnan, @view Y[k, :]) for k in axes(Y, 1)]
    nd = count(keep .& .!ok)
    nd > 0 && _info("$nd recording(s) without data left out.")
    sel = findall(keep .& ok)
    # the levels in the order of `levels`: the first recording has the first levels
    sel = sel[sortperm([B[k, :] for k in sel])]
    subject = string.(d.subject[sel])
    isempty(sel) && throw(ArgumentError("No recordings."))
    allunique(subject) && throw(
        ArgumentError(
            "model = :lmm requires several recordings of the subjects; one recording of each subject: model = :anova.",
        ),
    )
    Y = reshape(Y[sel, :], length(sel), rest...)
    B, C = B[sel, :], C[sel, :]
    n =
        isempty(rf) ? [length(sel)] :
        [
            count(k -> B[k, :] == collect(c), axes(B, 1))
            for c in vec(collect(Iterators.product(Base.OneTo.(nl.(rf))...)))
        ]
    all(>=(1), n) || throw(
        ArgumentError(
            "No recordings in some combinations of the levels of $(join(rf, ", ")) (recordings: $(join(n, ", "))).",
        ),
    )

    # test
    factors = NamedTuple{Tuple(rf)}(Tuple(B[:, i] for i in eachindex(rf)))
    covariates = NamedTuple{Tuple(covs)}(Tuple(C[:, i] for i in eachindex(covs)))
    er = Base.filter(!in(ec), eff)
    rw = NamedTuple(f => v for (f, v) in pairs(weights) if f in rf)
    des, sub = _ml_design(Y, subject, factors, covariates; weights = rw)
    lm = _ml_model(Y, des, sub, er)
    lm.dc > 0 || throw(
        ArgumentError(
            "Not enough recordings ($(length(sel))) or subjects ($(lm.nsub)) for the model.",
        ),
    )
    lt = _ml_test(lm)
    r = if correction in (:cluster, :max, :tfce)
        mass_perm(
            Y; test = :lmm, subject, factors, covariates, weights = rw,
            effect = isempty(er) ? :intercept : er, tail, method = correction, alpha,
            perm..., ch_adj = correction === :max ? nothing : perm.ch_adj,
        )
    else
        p = t1 ? _mt_tp(lt.t, lt.df2, tail) : _mt_fp(lt.f, lt.df1, lt.df2)
        p_adj = correction === :none ? copy(p) : p_adjust(p; method = correction)
        (
            stat = reshape(t1 ? lt.t : lt.f, rest), p = reshape(p, rest),
            p_adj = reshape(p_adj, rest),
            mask = BitArray(reshape(.!isnan.(p_adj) .& (p_adj .< alpha), rest)),
            clusters = DataFrame(:id => Int64[], :sign => Int64[], :mass => Float64[],
                :size => Int64[], :p => Float64[]),
            cluster_id = zeros(Int64, rest), null = Float64[], threshold = NaN,
            tfce = none, exact = false,
        )
    end

    est, se = t1 ? (reshape(lt.est, rest), reshape(lt.se, rest)) : (none, none)
    cov = any(in(covs), eff)
    slv = [string.(l) for l in lv]
    res = (
        kind = kind, measure = measure, factor = length(fs) == 1 ? fs[1] : fs,
        effect = length(eff) == 1 ? eff[1] :
                 length(eff) == length(fs) && !cov ? :interaction : eff,
        at = at, weights = weights, covariates = covs, r = none,
        slope = cov ? est : none,
        levels = length(fs) == 1 ? slv[1] : slv, test = t1 ? :ttest_lmm : :anova_lmm,
        n = n, stat = r.stat, p = r.p, df1 = reshape(lt.df1, rest),
        df2 = reshape(lt.df2, rest), d_scale = none,
        p_adj = r.p_adj, mask = r.mask,
        clusters = r.clusters, cluster_id = r.cluster_id, null = r.null,
        threshold = r.threshold, tfce = r.tfce, exact = r.exact, labels = m.labels,
        t = m.t, f = m.f,
        correction = correction, sphericity = :none, eps = ones(rest), db = db, lims...,
        n_subjects = lm.nsub, est = est, se = se, icc = reshape(lt.icc, rest),
    )
    kind in _STUDY_PAIR_KINDS && (
        res = merge(
            res,
            (fun = m.fun, channels = m.channels, pairs = m.pairs, layout = m.layout),
        )
    )
    return res
end

# degrees of freedom at every point of the effect `e` of a design (see mass_anova()) and the factor
# of its t statistic that gives Cohen's d (more than 1 degree of freedom: empty)
function _study_dof(
    x::AbstractArray, between::NamedTuple, within::NamedTuple, e::Vector{Symbol},
)
    m = _mf_model(x, _mf_design(x, between, within), e)
    sz = size(x)[(2 + length(within)):end]
    df1, df2 = _mf_df(m)
    return reshape(df1, sz), reshape(df2, sz),
    m.db * m.dw == 1 ? reshape(_mf_scale(m), sz) : zeros(ntuple(_ -> 0, length(sz)))
end

# values of the covariates of the subjects `subj`: subjects × covariates; the mean of the recordings
# `d` of the subject, `NaN`: a missing value
function _study_covariates(d::DataFrame, subj::AbstractVector, covs::Vector{Symbol})
    C = zeros(length(subj), length(covs))
    for (i, c) in enumerate(covs)
        _study_check_covariate(d, c)
        v = [_study_subject_value(d[d.subject .== s, c]) for s in subj]
        C[:, i] = [ismissing(x) || !isfinite(x) ? NaN : Float64(x) for x in v]
        any(s -> !allequal(d[d.subject .== s, c]), subj) &&
            _info("$c differs between the recordings of a subject: averaged.")
    end
    return C
end

# values of the covariates of the recordings `d`: recordings × covariates, `NaN`: a missing value
function _study_covariates(d::DataFrame, covs::Vector{Symbol})
    C = zeros(DataFrames.nrow(d), length(covs))
    for (i, c) in enumerate(covs)
        _study_check_covariate(d, c)
        C[:, i] = [ismissing(x) || !isfinite(x) ? NaN : Float64(x) for x in d[!, c]]
    end
    return C
end

function _study_check_covariate(d::DataFrame, c::Symbol)::Nothing
    c in (:subject, :session, :group, :file, :include) &&
        throw(ArgumentError("covariates: $c is not a covariate."))
    c in propertynames(d) || throw(ArgumentError("Design table has no column $c."))
    eltype(d[!, c]) <: Union{Missing, Real} ||
        throw(ArgumentError("Covariate $c must be numeric."))
    return nothing
end

"""
    study_contrasts(study, kind; <keyword arguments>)

Follow-up contrasts of a mixed or factorial design (see `study_stats()`) in one call: t-tests of all pairs of levels of one factor, or of other contrasts of its levels (e.g. a linear trend over the visits), separately at each combination of the levels of other factors (simple effects), e.g. the visits within each group, or the groups at each visit; corrected for the number of contrasts.

The contrasts use only the data of the compared levels (paired or independent t-tests; levels with the weight 0 are not used), so they do not assume equal variances of the differences of the other levels. Groups with unequal variances: `equal_var = false` (Welch's t-tests).

# Arguments

- `study::NeuroAnalyzer.STUDY`
- `kind::Symbol`: measure, as in `study_stats()`
- `factor::Symbol`: factor whose levels are compared: a design column, `:session`, `:condition` or a column of `cond_design`
- `by::Union{Nothing, Symbol, Vector{Symbol}}=nothing`: factor(s): the levels are compared at each combination of their levels
- `levels::Union{Nothing, Vector{String}}=nothing`: compared levels of `factor`; `nothing`: all levels
- `contrasts::Union{Symbol, Vector{<:Pair{String, <:AbstractVector{<:Real}}}}=:pairs`: tested contrasts:
    - `:pairs`: all pairs of levels
    - `:others`: each level against the mean of the other ones
    - `:trend`: linear trend over the levels (in the order of `levels`, equally spaced; positive: the values increase)
    - names and weights of the levels (in the order of `levels`; the sum of the weights must be 0), e.g. `["trend" => [-1, 0, 1], "1 vs later" => [1, -0.5, -0.5]]`; unequally spaced levels (e.g. visits after 0, 1 and 6 months): `["trend" => [0, 1, 6] .- 7 / 3]`
- `adjust::Bool=true`: if `true`, correct also for the number of contrasts: the p-values of all contrasts are corrected together (`:fdr`, `:by`, `:bky`, `:holm`, `:bonferroni`) or the corrected p-values of each contrast are multiplied by their number (Bonferroni; `:cluster`, `:max`, `:tfce`); if `false`, each contrast is corrected only for its points
- `correction::Symbol=:cluster`: correction for multiple comparisons, as in `study_stats()`; the permutation tests of many contrasts need more permutations (`nperm`): the smallest p-value is the number of contrasts divided by `nperm + 1`
- `alpha::Real=0.05`: significance level
- `cond_design::Union{Nothing, DataFrame}=nothing`: factors of the conditions, as in `study_stats()`
- `at::NamedTuple=(;)`: one level of each of the other factors, as in `study_stats()`
- `kwargs...`: other arguments of `study_stats()`, e.g. `condition`, `session`, `covariates` (the contrasts are adjusted for them), `equal_var` (Welch's t-tests of groups), `model` (`:lmm`: also subjects with missing visits, e.g. the visits within each group), `ch`, `tlim`, `windows`, `tail`, `nperm`, `ch_adj`, `rng`

# Returns

Named tuple:

- `contrasts::DataFrame`: one row per contrast: `id`, one column for each factor of `by` (its level), `level1`, `level2`, `test`, `n1`, `n2` (numbers of subjects; `model = :lmm`: of recordings; contrasts other than `:pairs`: `contrast` (its name) instead of `level1` and `level2`, `n` instead of `n1` and `n2`), `p` (the smallest corrected p-value), `n_points` (number of significant points), `peak` (statistic of the largest magnitude; positive: `level1` > `level2`, or larger values of the levels with positive weights), `peak_channel` (for `:fc` and `:cor`: the pair)
- `stats::Vector{NamedTuple}`: results of `study_stats()` for each contrast, e.g. for `plot_study_stats()` and `cluster_summary()`; `p_adj`, `mask`, the p-values of the clusters and (`:max`, `:tfce`) `threshold` are corrected for the number of contrasts

# See also

`study_stats()`, `cluster_summary()`, `plot_study_stats()`, `p_adjust()`

# Examples

```julia
# the visits within each group
c = study_contrasts(study, :avg; factor = :session, by = :group, condition = "target")
c.contrasts
plot_study_stats(c.stats[1])
# the groups at each visit
c = study_contrasts(study, :avg; factor = :group, by = :session, condition = "target",
    correction = :fdr)
# linear trend over the visits within each group
c = study_contrasts(study, :avg; factor = :session, by = :group, condition = "target",
    levels = ["1", "2", "3"], contrasts = :trend)
# planned contrasts
c = study_contrasts(study, :avg; factor = :condition, levels = ["target", "novel", "standard"],
    contrasts = ["target vs others" => [1, -0.5, -0.5], "novel vs standard" => [0, 1, -1]])
```
"""
function study_contrasts(
    study::NA.STUDY,
    kind::Symbol;
    factor::Symbol,
    by::Union{Nothing, Symbol, Vector{Symbol}} = nothing,
    levels::Union{Nothing, Vector{String}} = nothing,
    contrasts::Union{Symbol, Vector{<:Pair{String, <:AbstractVector{<:Real}}}} = :pairs,
    adjust::Bool = true,
    correction::Symbol = :cluster,
    alpha::Real = 0.05,
    cond_design::Union{Nothing, DataFrame} = nothing,
    at::NamedTuple = (;),
    kwargs...,
)::@NamedTuple{contrasts::DataFrame, stats::Vector{NamedTuple}}
    0 < alpha < 1 || throw(ArgumentError("alpha must be in (0, 1)."))
    for k in (:effect, :group, :weights)
        haskey(kwargs, k) &&
            throw(
                ArgumentError(
                    "$k is not used by study_contrasts() (see by, at and contrasts).",
                ),
            )
    end
    by = isnothing(by) ? Symbol[] : by isa Symbol ? [by] : by
    allunique([factor; by]) || throw(ArgumentError("factor and by must be different."))
    m = _study_measure(study, _study_kind(kind))
    d, idx = _study_measure_rows(study, m)
    d, _, cd, _ = _study_at(
        d, idx, _study_cond_design(m, d, cond_design), nothing, at, [factor; by],
    )
    lvf =
        f ->
            !isnothing(cd) && f in propertynames(cd) ? unique(cd[!, f]) :
            f === :condition ? m.conditions :
            f in propertynames(d) ? unique(string.(d[!, f])) :
            throw(ArgumentError("No factor $f in the design table or in cond_design."))
    lv = something(levels, lvf(factor))
    length(lv) >= 2 && allunique(lv) ||
        throw(ArgumentError("At least 2 different levels of $factor are needed."))
    cons = _study_contrast_weights(contrasts, factor, lv)
    cells = vec(collect(Iterators.product(lvf.(by)...)))
    nc = length(cons) * length(cells)
    permuted = correction in (:cluster, :max, :tfce)
    k = adjust && permuted ? nc : 1

    st = NamedTuple[]
    for c in cells, (name, w) in cons
        # only the levels with weights; two levels: a t-test of their difference
        i = findall(!=(0), w)
        two = length(i) == 2
        two && sort!(i; by = j -> -w[j])
        s = study_stats(
            study, kind; factor, levels = lv[i],
            weights = two ? (;) : NamedTuple{(factor,)}((w[i],)), correction,
            alpha = alpha / k, cond_design,
            at = merge(at, NamedTuple{Tuple(by)}(c)), kwargs...,
        )
        push!(st, contrasts === :pairs ? s : merge(s, (contrast = name,)))
    end
    if k > 1
        st = map(st) do s
            cl = copy(s.clusters)
            cl.p = min.(1.0, cl.p .* k)
            return merge(s, (p_adj = min.(1.0, s.p_adj .* k), clusters = cl))
        end
        np = length(st[1].null) + 1
        k / np < alpha || _warn(
            (
                st[1].exact ?
                "The data have only $np different permutations (too few subjects)" :
                "nperm = $(np - 1) is too small"
            ) *
            " for $nc contrasts and alpha = $alpha: no contrast can be significant.",
        )
    elseif adjust && correction !== :none
        q = p_adjust(stack([s.p for s in st]); method = correction)
        st = map(enumerate(st)) do (i, s)
            p_adj = collect(selectdim(q, ndims(q), i))
            return merge(s, (p_adj = p_adj, mask = .!isnan.(p_adj) .& (p_adj .< alpha)))
        end
    end

    df = DataFrame(:id => collect(1:nc))
    for (i, f) in enumerate(by)
        df[!, f] = [c[i] for c in cells for _ in cons]
    end
    if contrasts === :pairs
        df.level1 = [s.levels[1] for s in st]
        df.level2 = [s.levels[2] for s in st]
        df.test = [s.test for s in st]
        df.n1 = [s.n[1] for s in st]
        df.n2 = [s.n[end] for s in st]
    else
        df.contrast = [s.contrast for s in st]
        df.test = [s.test for s in st]
        df.n = [sum(s.n) for s in st]
    end
    df.p = [minimum(Base.filter(!isnan, vec(s.p_adj)); init = 1.0) for s in st]
    df.n_points = [count(s.mask) for s in st]
    pk = [argmax(map(x -> isnan(x) ? -1.0 : abs(x), s.stat)) for s in st]
    df.peak = [s.stat[i] for (s, i) in zip(st, pk)]
    df.peak_channel = [s.labels[i[1]] for (s, i) in zip(st, pk)]
    return (contrasts = df, stats = Vector{NamedTuple}(st))
end

# names and (scaled) weights of the contrasts of the levels `lv` of the factor `f`
function _study_contrast_weights(
    contrasts::Union{Symbol, Vector{<:Pair}}, f::Symbol, lv::Vector{String},
)::Vector{Pair{String, Vector{Float64}}}
    k = length(lv)
    if contrasts isa Symbol
        _check_var(contrasts, [:pairs, :others, :trend], "contrasts")
        contrasts =
            contrasts === :pairs ?
            [
                "$(lv[i]) vs $(lv[j])" => Float64.((1:k) .== i) .- ((1:k) .== j)
                for i = 1:k for j = (i + 1):k
            ] :
            contrasts === :others ?
            [
                "$(lv[i]) vs others" => [j == i ? 1.0 : -1 / (k - 1) for j = 1:k] for
                i = 1:k
            ] :
            ["trend: $(join(lv, ", "))" => (1:k) .- (k + 1) / 2]
    end
    !isempty(contrasts) && allunique(first.(contrasts)) ||
        throw(ArgumentError("The contrasts must have different names."))
    return [String(n) => _mf_weights(w, k, f) for (n, w) in contrasts]
end

"""
    cluster_summary(st; <keyword arguments>)

Table of the effects found by a test of a study measure (`study_stats()`): their p-value, extent in time and/or frequency, channels and peak:

- cluster-based permutation test (`correction = :cluster`): the clusters, also those that are not significant
- other corrections (`:max`, `:tfce`, `:fdr`, ...): the regions of adjacent significant points (with the same sign of the t statistic)

# Arguments

- `st::NamedTuple`: result of `study_stats()` (also one of `study_contrasts().stats`)
- `ch_adj::Union{Nothing, AbstractMatrix{Bool}}=nothing`: regions: channel adjacency (channels × channels of `st`, see `channel_adjacency()`): significant points of adjacent channels belong to one region; `nothing`: one row per channel and time range (for `:fc` and `:cor`: pairs sharing a channel are adjacent); `trues(n, n)` (`n` channels): one row per time range, all its channels together. Not used with `correction = :cluster` (the adjacency of the test)

# Returns

- `DataFrame`: one row per cluster (in the order of `st.clusters`) or region, sorted by p-value:
    - `id`, `sign` (+1, -1), `mass` (sum of the statistic), `size` (number of points)
    - `p`: p-value of the cluster; regions: the smallest corrected p-value of their points (`st.p_adj`)
    - `significant`: the cluster is significant (its points are in `st.mask`); regions: always `true`
    - `t_start`, `t_end`: extent in seconds (`:avg`, `:tf`, `:itpc`, `:erds`, `:fc`, `:cor` with time points; time windows: their limits)
    - `f_start`, `f_end`: extent in Hz (`:psd`, `:tf`, `:itpc`, `:erds`, `:fc` with frequencies; frequency bands: their limits)
    - `n_channels`, `channels`: channels of the cluster (labels joined by ", "); for `:fc` and `:cor`: the channel pairs (connections)
    - `peak`: statistic of largest magnitude in the cluster, `peak_channel` (for `:fc` and `:cor`: the pair) and `peak_t` (with time points) and/or `peak_f` (with frequencies): its point

# Notes

The extent of a cluster, and of the regions of `:tfce`, is a description, not a test of where or when the effect starts (see `mass_perm()`). With `:max`, `:holm` and `:bonferroni` each point is significant by itself; with `:fdr`, `:by` and `:bky` a part of the points (at most about `alpha`) is expected to be false, so single isolated points should not be interpreted.

# See also

`study_stats()`, `plot_study_clusters()`, `plot_study_stats()`, `effect_size()`

# Examples

```julia
st = study_stats(study, :avg; factor = :condition, correction = :max)
# time ranges of each channel
cluster_summary(st)
# regions of neighbouring channels
cluster_summary(st; ch_adj = channel_adjacency(obj; ch = "eeg"))
```
"""
function cluster_summary(
    st::NamedTuple; ch_adj::Union{Nothing, AbstractMatrix{Bool}} = nothing,
)::DataFrame
    all(
        k -> haskey(st, k),
        (:kind, :clusters, :cluster_id, :stat, :mask, :labels, :correction),
    ) ||
        throw(ArgumentError("st must be a result of study_stats()."))
    if st.correction === :cluster
        isnothing(ch_adj) || throw(
            ArgumentError(
                "ch_adj is not used with correction = :cluster (see study_stats()).",
            ),
        )
        clusters, cluster_id = st.clusters, st.cluster_id
    else
        clusters, cluster_id = _study_regions(st, ch_adj)
    end
    has_t, has_f = _study_has_t(st), _study_has_f(st)
    # limits of the time windows and frequency bands
    tw = isempty(get(st, :windows, [])) ? [(x, x) for x in st.t] : st.windows
    fw = isempty(get(st, :bands, [])) ? [(x, x) for x in st.f] : st.bands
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
    for c in eachrow(clusters)
        pts = findall(==(c.id), cluster_id)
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
            r[:t_start], r[:t_end] = extrema(Iterators.flatten(tw[ti]))
            r[:peak_t] = st.t[pk[ndims(st.stat)]]
        end
        if has_f
            fi = [p[2] for p in pts]
            r[:f_start], r[:f_end] = extrema(Iterators.flatten(fw[fi]))
            r[:peak_f] = st.f[pk[2]]
        end
        push!(df, r)
    end
    return df
end

# regions of adjacent significant points (with the same sign) of a result of study_stats(), as
# clusters: table (sorted by the smallest p-value) and number of the region of each point
function _study_regions(st::NamedTuple, ch_adj::Union{Nothing, AbstractMatrix{Bool}})
    sz = size(st.stat)
    if isnothing(ch_adj) && st.kind in _STUDY_PAIR_KINDS && st.layout !== :chan
        ch_adj = pair_adjacency(st.pairs)
    end
    isnothing(ch_adj) || size(ch_adj) == (sz[1], sz[1]) ||
        throw(
            ArgumentError(
                "ch_adj must be a $(sz[1]) × $(sz[1]) matrix (channels × channels).",
            ),
        )
    nbr =
        isnothing(ch_adj) ? nothing :
        [Base.filter(!=(c), findall(@view ch_adj[c, :])) for c in axes(ch_adj, 1)]
    r = _cp_clusters(
        vec(ifelse.(st.mask, st.stat, 0.0)), sz, 0.0, !_study_stats_t(st), :both, nbr,
    )
    k = length(r.mass)
    p = fill(Inf, k)
    for (i, v) in zip(r.id, st.p_adj)
        i > 0 && (p[i] = min(p[i], v))
    end
    ord = sortperm(collect(zip(p, -abs.(r.mass))))
    num = invperm(ord)
    df = DataFrame(:id => collect(1:k), :sign => r.sign[ord], :mass => r.mass[ord],
        :size => _cp_sizes(r.id, k)[ord], :p => p[ord])
    return df, reshape([i > 0 ? num[i] : 0 for i in r.id], sz)
end
