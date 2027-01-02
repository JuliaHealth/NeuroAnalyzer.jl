export mass_perm
export channel_adjacency

"""
    mass_perm(xs...; <keyword arguments>)

Permutation test of data with observations (subjects, epochs) along the first dimension, e.g. subjects × channels × time points, corrected for multiple comparisons. It controls the family-wise error rate over all points without assuming independent tests or a normal distribution:

1. A test statistic (t or F, see `mass_ttest()`, `mass_anova()`, `mass_anova_rm()`) is calculated at every point.
2. The data are permuted `nperm` times (sign flips for one-sample and paired tests, shuffled group labels for independent samples, shuffled conditions within subjects for repeated measures; mixed designs: see below). The largest value over all points of each permutation forms the null distribution.
3. The corrected p-value is the proportion of permutations with a value at least as large as the observed one (the observed data are counted as one of the permutations).

If the data have at most `nperm + 1` different permutations (small studies), all of them are used instead of random ones (exact test): the p-values do not depend on the random number generator.

Methods:

- `:cluster`: cluster-based test (Maris & Oostenveld 2007): points whose statistic exceeds the cluster-forming threshold (the critical value at `cluster_alpha`) are grouped into clusters of adjacent points (separately for positive and negative t values); the clusters are tested: the largest cluster mass (sum of the statistic over the points of the cluster) of each permutation. The most powerful method for effects extended over many points
- `:max`: max-statistic test (tmax, Fmax; Blair & Karniski 1993, Groppe et al. 2011): the points are tested: the largest statistic of each permutation. Each significant point is a result by itself (strong control of the family-wise error rate), so the test shows where and when the effect occurs; more powerful for strong effects at few points, less for weak extended effects
- `:tfce`: threshold-free cluster enhancement (Smith & Nichols 2009): the statistic of every point is replaced by its TFCE score, which is large for points that are strong or belong to an extended effect: `∫ e(h)^E · h^H dh` over all thresholds `h` from 0 to the statistic of the point (`e(h)`: number of points of the cluster of the point at the threshold `h`), and the points are tested as with `:max`. No cluster-forming threshold has to be chosen, and the test is powerful for both kinds of effects. The integral is calculated exactly (not in steps of `h`); F statistics are replaced by their square roots (the scale of t)

The F statistics, the cluster-forming threshold and the point-wise p-values (`p`) of within-subject effects are not corrected for violations of sphericity (see `mass_anova_rm()`); the corrected p-values (`p_adj`) do not need it if the permutations do not assume sphericity: `:anova_factorial`, effects with 2 levels and effects with between-subject factors. Shuffling more than 2 levels within subjects (`:anova_rm`, `effect = :within` of `:anova_mixed`) assumes that the levels are exchangeable, which includes sphericity: otherwise the test is too liberal; use `:anova_factorial` with one factor, e.g. `within = (visit = 3,)`.

Shuffling the group labels assumes that the groups have the same distribution under the null hypothesis, also the same variance. If the variances differ, Student's t-test is too liberal if the smaller group has the larger variance, and too conservative if it has the smaller one. `equal_var = false` uses Welch's t statistic, which is divided by the standard error of groups with different variances: the permutation test is then approximately correct, and exact for groups with the same distribution (Chung & Romano 2013). The degrees of freedom of Welch's t differ between the points and the permutations, so the values compared by the test (the largest statistic, the cluster mass, the TFCE score) are calculated from the t values converted to z values with the same p-value. With equal variances the power is the same for groups of equal size and lower for small groups of different sizes.

Adjacency (`:cluster`, `:tfce`): if the points have one dimension (e.g. time points), neighbouring points are adjacent. If they have more dimensions, the first one is channels: channels are adjacent as given by `ch_adj` (see `channel_adjacency()`; default: none, each channel forms its own clusters); in the other dimensions (time points, frequencies) neighbouring points are adjacent.

Tests:

- `:ttest` with one array: one-sample t-test (`mean = mu`)
- `:ttest` with two arrays: independent t-test (Student, or Welch: `equal_var = false`), or paired t-test (`paired = true`)
- `:anova` with two or more arrays: one-way ANOVA between groups
- `:anova_rm` with one array subjects × conditions × points: repeated-measures ANOVA
- `:anova_mixed` with two or more arrays (groups) subjects × levels × points: mixed ANOVA (between-subject groups × within-subject levels, e.g. visits; see `mass_anova_mixed()`), one `effect`:
    - `:between`: subjects are shuffled between the groups
    - `:within`: levels are shuffled within each subject
    - `:interaction`: subjects (with all their levels) are shuffled between the groups; under the null hypothesis (the differences between the levels are the same in all groups) the subjects are exchangeable between the groups
  Effects with 1 degree of freedom (2 groups, 2 levels, or the interaction of 2 groups × 2 levels) are tested with the signed t statistic (`t² = F`; positive: the first group > the second, the first level > the second, or the difference first − second level is larger in the first group), so that `tail` and clusters of both signs can be used. The main effects are tested in the presence of the other effects: with a significant interaction, interpret them with care.
- `:anova_factorial` with one array subjects × levels of each within-subject factor × points and the factors `between` and/or `within` and/or `covariates`: factorial ANOVA, ANCOVA or regression (see `mass_anova(x; between, within, covariates)`), one `effect`: a main effect, an interaction or a covariate:
    - effects with between-subject factors or a covariate: subjects (with all their levels of the within-subject factors) are shuffled; with several between-subject factors or covariates, the residuals of the model without the tested effect (Freedman & Lane 1983), so that the other effects do not change the test
    - effects of within-subject factors only: the differences between the levels of each subject (averaged over the other within-subject factors; for interactions, without the effects of lower order) are multiplied by a random sign, the same for all levels; this does not assume sphericity, but that the distribution of the differences is symmetric: with few subjects, very skewed data and unequal variances of the levels the test is too liberal
  Effects with 1 degree of freedom (only factors with 2 levels) are tested with the signed t statistic, as for `:anova_mixed` (main effect: the first level > the second; levels of the between-subject factors in the order of their first subject; covariates: positive for a positive slope, interactions with a covariate: if the slope is larger in the first level).
- `:lmm` with one array observations × points, `subject` and the `factors` and/or `covariates` of each observation: linear mixed model with a random intercept of the subjects (see `mass_lmm()`): subjects with missing observations (e.g. visits) are used, factors and covariates may change within the subjects; one `effect`: a main effect, an interaction, a covariate or `:intercept` (the mean is not 0). The residuals of the model without the tested effect are multiplied by a random sign, the same for all observations of a subject (Freedman & Lane 1983): their correlations are not changed, so the test does not assume that all observations of a subject are equally correlated. The test is approximate (with fewer than about 10 subjects and unequal variances, check borderline results). Effects with 1 degree of freedom are tested with the signed t statistic, as for `:anova_factorial`

# Arguments

- `xs::AbstractArray{<:Real}...`: data: observations × points
- `method::Symbol=:cluster`: method: `:cluster`, `:max` or `:tfce` (see above)
- `test::Symbol=:auto`: test (see above); `:auto`: `:ttest` for one or two arrays, `:anova` for more, `:lmm` with `subject`, `:anova_factorial` with `between`, `within` or `covariates`
- `effect::Union{Symbol, Vector{Symbol}}=:interaction`: effect of `:anova_mixed`: `:between`, `:within` or `:interaction`; of `:anova_factorial`: a factor (main effect), a covariate, a vector of factors (their interaction, e.g. `[:group, :stimulus]`; also with one covariate: `[:group, :age]`) or `:interaction` (of all factors; without factors: the covariate); of `:lmm`: as of `:anova_factorial`, or `:intercept`
- `between::NamedTuple=(;)`, `within::NamedTuple=(;)`: factors of `:anova_factorial`: the level of each subject and the numbers of levels, e.g. `between = (group = ["p", "p", "c", "c"],)`, `within = (stimulus = 2, attention = 3)`; see `mass_anova()`
- `covariates::NamedTuple=(;)`: covariates of `:anova_factorial`: the value of each subject, e.g. `(age = [23, 41, 35, 28],)`; of `:lmm`: the value of each observation; the effects of the factors are adjusted for them
- `subject::Union{Nothing, AbstractVector}=nothing`: subject of each observation (`:lmm`)
- `factors::NamedTuple=(;)`: factors of `:lmm`: the level of each observation, e.g. `(group = ["p", "p", "c", "c"], visit = [1, 2, 1, 2])`
- `paired::Bool=false`: paired t-test (`:ttest` with two arrays)
- `equal_var::Bool=true`: if `false`, Welch's t-test (`:ttest` with two independent arrays)
- `mu::Real=0`: mean under the null hypothesis (one-sample t-test)
- `tail::Symbol=:both`: alternative hypothesis of t-tests: `:both`, `:right` (positive t values), `:left` (negative t values); F-tests are right-tailed
- `nperm::Int64=1000`: number of random permutations; the smallest possible p-value is `1 / (nperm + 1)`. Fewer are used if all different permutations can be used (see above)
- `cluster_alpha::Real=0.05`: cluster-forming threshold (`:cluster`; point-wise p-value; two-tailed t-tests: `cluster_alpha / 2` in each tail)
- `alpha::Real=0.05`: significance level of the clusters or points
- `ch_adj::Union{Nothing, AbstractMatrix{Bool}}=nothing`: channel adjacency (`:cluster`, `:tfce`; channels × channels) of the first dimension of the points
- `tfce_e::Real=0.5`, `tfce_h::Real=2`: exponents of the extent (E) and of the height (H) of `:tfce`; the default values are those of Smith & Nichols (2009)
- `rng::AbstractRNG=Random.default_rng()`: random number generator (e.g. `Random.Xoshiro(1)` for reproducible results); not used by exact tests

# Returns

Named tuple:

- `stat::Array{Float64}`: t or F statistic at every point
- `p::Array{Float64}`: point-wise p-values (uncorrected)
- `p_adj::Array{Float64}`: corrected p-values: of every point (`:max`, `:tfce`) or of the cluster of the point (`:cluster`; `NaN` outside clusters)
- `mask::BitArray`: significant points (`p_adj < alpha`)
- `threshold::Float64`: cluster-forming threshold (`:cluster`) or critical value (the points with a larger value are significant; `Inf`: too few permutations for `alpha`) of the statistic (`:max`) or of the TFCE score (`:tfce`); t-tests: of its magnitude, in the direction of `tail`; Welch's t-test: of the z value with the same p-value as the t value
- `null::Vector{Float64}`: null distribution of the largest cluster mass (`:cluster`) of the largest statistic (`:max`; t-tests: of the largest magnitude, `tail = :left`: of the largest `-t`) or of the largest magnitude of the TFCE score (`:tfce`); one value for each permutation, without the observed data
- `exact::Bool`: `true`: all permutations were used
- `clusters::DataFrame`: one row per cluster (sorted by p-value): `id`, `sign` (+1, -1), `mass` (sum of the statistic, Welch's t-test: of the z values), `size` (number of points), `p` (`:cluster`), otherwise empty
- `cluster_id::Array{Int64}`: cluster of every point (`:cluster`; 0: none)
- `tfce::Array{Float64}`: TFCE score of every point (`:tfce`; negative for negative t values, 0 for t values in the direction opposite to `tail`), otherwise empty

# Notes

A significant cluster indicates that the conditions or groups differ; its extent in channels and time is a description, not a test of where or when the effect starts (Sassenhagen & Draschkow 2019). The scores of `:tfce` also use the neighbouring points: the borders of the significant regions are less exact than those of `:max`.

The more points are tested, the higher is the critical value of `:max`: limit the data to the channels and the time window of interest, chosen before the analysis.

The number of different permutations `M` is limited by the number of observations; the smallest possible p-value is `1 / M`, so with few subjects no result can be significant. `M` is:

- sign flips of `n` subjects (one-sample and paired tests, within-subject effects of `:anova_factorial`, all effects of `:lmm`): `2^(n - 1)`, e.g. 128 for 8 pairs (flipping all signs gives the same two-tailed or F-test); with `tail = :right` or `:left`: `2^n`
- shuffled groups: the number of different assignments of the subjects to the groups, e.g. 70 for 4 and 4, 924 for 6 and 6 subjects; `:anova_factorial`: to the combinations of the levels of the between-subject factors and of the values of the covariates (`n!` if they are all different, or with missing values)
- shuffled levels (`:anova_rm`, `effect = :within` of `:anova_mixed`), `k` levels: `(k!)^(n - 1)`

With groups of equal size, interchanging the groups gives the same two-tailed result: its smallest p-value is `2 / M`.

# See also

`mass_anova()`, `mass_anova_rm()`, `mass_anova_mixed()`, `mass_lmm()`, `mass_ttest()`, `p_adjust()`, `study_stats()`, `channel_adjacency()`, `pair_adjacency()`

# Examples

```julia
# observations × channels × time points
x = randn(12, 19, 50)
y = randn(12, 19, 50)
c = mass_perm(x, y; paired = true, nperm = 500,
    ch_adj = channel_adjacency(eeg; ch = get_channel(eeg; type = "eeg")[1:19]))
# every point
m = mass_perm(x, y; method = :max, paired = true)
m.threshold
# independent groups with different sizes and variances
w = mass_perm(x, 2 .* randn(20, 19, 50); method = :max, equal_var = false)
t = mass_perm(x, y; method = :tfce, paired = true)
# stimulus × attention interaction: subjects × stimuli × attention × channels × time points
z = randn(12, 2, 3, 19, 50)
f = mass_perm(z; method = :max, within = (stimulus = 2, attention = 3),
    effect = [:stimulus, :attention])
# correlation with age; groups adjusted for age (ANCOVA)
age = [21, 34, 28, 45, 52, 39, 24, 61, 33, 47, 29, 55]
r = mass_perm(x; method = :max, covariates = (age = age,))
a = mass_perm(x; method = :max, between = (group = repeat(["p", "c"]; inner = 6),),
    covariates = (age = age,), effect = :group)
# linear mixed model: recordings of 6 subjects at 1-3 visits
subject = [1, 1, 1, 2, 2, 3, 3, 3, 4, 5, 5, 6, 6, 6]
visit = [1, 2, 3, 1, 3, 1, 2, 3, 2, 1, 2, 1, 2, 3]
v = mass_perm(randn(14, 19, 50); method = :max, subject = subject, factors = (visit = visit,))
```

# References

- Blair RC, Karniski W. An alternative method for significance testing of waveform difference potentials. Psychophysiology. 1993;30(5):518-524.
- Chen X, Weeda WD, Nichols TE, Goeman JJ. eTFCE: exact threshold-free cluster enhancement via fast cluster retrieval. arXiv:2603.03004. 2026.
- Chung E, Romano JP. Exact and asymptotically robust permutation tests. Ann Stat. 2013;41(2):484-507.
- Freedman D, Lane D. A nonstochastic interpretation of reported significance levels. J Bus Econ Stat. 1983;1(4):292-298.
- Groppe DM, Urbach TP, Kutas M. Mass univariate analysis of event-related brain potentials/fields I: a critical tutorial review. Psychophysiology. 2011;48(12):1711-1725.
- Maris E, Oostenveld R. Nonparametric statistical testing of EEG- and MEG-data. J Neurosci Methods. 2007;164(1):177-190.
- Sassenhagen J, Draschkow D. Cluster-based permutation tests of MEG/EEG data do not establish significance of effect latency or location. Psychophysiology. 2019;56(6):e13335.
- Smith SM, Nichols TE. Threshold-free cluster enhancement: addressing problems of smoothing, threshold dependence and localisation in cluster inference. NeuroImage. 2009;44(1):83-98.
"""
function mass_perm(
    xs::AbstractArray{<:Real}...;
    method::Symbol = :cluster,
    test::Symbol = :auto,
    effect::Union{Symbol, Vector{Symbol}} = :interaction,
    between::NamedTuple = (;),
    within::NamedTuple = (;),
    covariates::NamedTuple = (;),
    subject::Union{Nothing, AbstractVector} = nothing,
    factors::NamedTuple = (;),
    paired::Bool = false,
    equal_var::Bool = true,
    mu::Real = 0,
    tail::Symbol = :both,
    nperm::Int64 = 1000,
    cluster_alpha::Real = 0.05,
    alpha::Real = 0.05,
    tfce_e::Real = 0.5,
    tfce_h::Real = 2,
    ch_adj::Union{Nothing, AbstractMatrix{Bool}} = nothing,
    rng::AbstractRNG = Random.default_rng(),
)::NamedTuple
    # validate
    isempty(xs) && throw(ArgumentError("No data."))
    _check_var(method, [:cluster, :max, :tfce], "method")
    method !== :max || isnothing(ch_adj) ||
        throw(ArgumentError("ch_adj is not used with method = :max."))
    tfce_e > 0 || throw(ArgumentError("tfce_e must be > 0."))
    tfce_h > 0 || throw(ArgumentError("tfce_h must be > 0."))
    _check_var(
        test, [:auto, :ttest, :anova, :anova_rm, :anova_mixed, :anova_factorial, :lmm],
        "test",
    )
    test === :auto && !isnothing(subject) && (test = :lmm)
    test === :lmm || isnothing(subject) && isempty(factors) ||
        throw(
            ArgumentError(
                "subject and factors are used together, with test = :lmm (factorial ANOVA: between, within).",
            ),
        )
    designed = !(isempty(between) && isempty(within) && isempty(covariates))
    test === :auto && designed && (test = :anova_factorial)
    if test === :lmm
        length(xs) == 1 && !isnothing(subject) || throw(
            ArgumentError(
                "Linear mixed model requires one array (observations × points) and subject.",
            ),
        )
        isempty(between) && isempty(within) && !paired || throw(
            ArgumentError(
                "between, within and paired are not used with test = :lmm (see factors).",
            ),
        )
    elseif test === :anova_factorial
        length(xs) == 1 || throw(
            ArgumentError(
                "Factorial ANOVA requires one array (subjects × levels of each within-subject factor × points).",
            ),
        )
        paired && throw(ArgumentError("paired is not used with a factorial ANOVA."))
    else
        designed && throw(
            ArgumentError(
                "between, within and covariates are used with test = :anova_factorial.",
            ),
        )
        effect isa Symbol ||
            throw(ArgumentError("effect must be :between, :within or :interaction."))
        _check_var(effect, [:between, :within, :interaction], "effect")
    end
    _check_var(tail, [:both, :right, :left], "tail")
    nperm >= 1 || throw(ArgumentError("nperm must be ≥ 1."))
    0 < cluster_alpha < 1 || throw(ArgumentError("cluster_alpha must be in (0, 1)."))
    0 < alpha < 1 || throw(ArgumentError("alpha must be in (0, 1)."))
    test === :auto && (test = length(xs) <= 2 ? :ttest : :anova)
    if test === :ttest
        length(xs) <= 2 || throw(ArgumentError("t-test requires one or two arrays."))
        equal_var || length(xs) == 2 && !paired && minimum(size.(xs, 1)) >= 2 ||
            throw(
                ArgumentError(
                    "equal_var = false (Welch's t-test) requires two independent samples with at least 2 observations.",
                ),
            )
    elseif test === :anova
        length(xs) >= 2 || throw(ArgumentError("ANOVA requires at least two arrays."))
    elseif test === :anova_mixed
        length(xs) >= 2 ||
            throw(ArgumentError("Mixed ANOVA requires at least two arrays (groups)."))
        all(x -> ndims(x) >= 2 && size(x, 2) >= 2, xs) ||
            throw(
                ArgumentError(
                    "Mixed ANOVA requires subjects × levels × points arrays with at least 2 levels.",
                ),
            )
        all(x -> size(x, 2) == size(xs[1], 2), xs) ||
            throw(ArgumentError("Groups must have the same number of levels."))
    elseif test === :anova_rm
        length(xs) == 1 ||
            throw(
                ArgumentError(
                    "Repeated-measures ANOVA requires one array (subjects × conditions × points).",
                ),
            )
        ndims(xs[1]) >= 2 && size(xs[1], 2) >= 2 ||
            throw(ArgumentError("Repeated-measures ANOVA requires at least 2 conditions."))
    end
    equal_var || test === :ttest ||
        throw(
            ArgumentError(
                "equal_var = false (Welch's t-test) is used with test = :ttest, not with $(repr(test)).",
            ),
        )
    # mixed and factorial designs: degrees of freedom of the effect; 1 degree of freedom: signed t
    if test === :anova_mixed
        mix_d1, mix_d2 = _mt_mix_df(
            effect, length(xs), size(xs[1], 2), sum(size(x, 1) for x in xs),
        )
        mix_d2 > 0 || throw(ArgumentError("Not enough observations."))
    elseif test === :anova_factorial
        des = _mf_design(xs[1], between, within, covariates)
        fm = _mf_model(xs[1], des, _mf_effect(des, effect))
        mix_d1, mix_d2 = fm.db * fm.dw, fm.dw * fm.df
        mix_d2 > 0 || throw(
            ArgumentError(
                "Not enough observations$(isempty(covariates) ? "" : " (or a covariate is constant in a group)").",
            ),
        )
    elseif test === :lmm
        des, sub = _ml_design(xs[1], subject, factors, covariates)
        lm = _ml_model(xs[1], des, sub, _ml_effect(des, effect))
        mix_d1, mix_d2 = lm.h, lm.dc
        mix_d2 > 0 || throw(ArgumentError("Not enough observations or subjects."))
    end
    factorial = test in (:anova_mixed, :anova_factorial, :lmm)
    ftest = test !== :ttest && !(factorial && mix_d1 == 1)
    ftest && tail !== :both &&
        throw(ArgumentError("F-tests are right-tailed: tail must be :both."))
    rmx = test in (:anova_rm, :anova_mixed)
    sz =
        test === :anova_factorial ? size(xs[1])[(2 + length(within)):end] :
        rmx ? size(xs[1])[3:end] : size(xs[1])[2:end]
    for x in xs
        test === :anova_factorial && break
        (rmx ? size(x)[3:end] : size(x)[2:end]) == sz ||
            throw(
                ArgumentError("Data must have the same dimensions (except observations)."),
            )
    end
    if !isnothing(ch_adj)
        length(sz) >= 2 || throw(
            ArgumentError(
                "ch_adj requires points with at least 2 dimensions (channels × ...).",
            ),
        )
        size(ch_adj) == (sz[1], sz[1]) ||
            throw(
                ArgumentError(
                    "ch_adj must be a $(sz[1]) × $(sz[1]) matrix (channels × channels).",
                ),
            )
    end

    # data and statistic of a permutation; `permf`: random permutation, `allf`: all different
    # permutations except the observed data (nothing: more than `nperm`). The same change of all
    # subjects (`same`: does not change the result) is used once
    same = ftest || tail === :both
    if test === :ttest && (length(xs) == 1 || paired)
        D = length(xs) == 1 ? _mt_mat(xs[1]) .- mu : _mt_mat(xs[1]) .- _mt_mat(xs[2])
        paired && size(xs[1], 1) != size(xs[2], 1) &&
            throw(
                ArgumentError("Paired samples must have the same number of observations."),
            )
        n = size(D, 1)
        statf = perm -> _mt_t1(isnothing(perm) ? D : D .* perm, 0)
        permf = () -> rand(rng, (-1.0, 1.0), n)
        allf = () -> _mp_all_signs(n, same, nperm)
    elseif test === :ttest
        A, B = _mt_mat(xs[1]), _mt_mat(xs[2])
        n1 = size(A, 1)
        AB = vcat(A, B)
        statf =
            perm ->
                isnothing(perm) ? _mt_t2(A, B; equal_var) :
                _mt_t2(AB[perm[1:n1], :], AB[perm[(n1 + 1):end], :])
        permf = () -> randperm(rng, size(AB, 1))
        allf = () -> _mp_all_orders([fill(1, n1); fill(2, size(B, 1))], nperm)
    elseif test === :anova
        G = [_mt_mat(x) for x in xs]
        ns = cumsum([0; [size(M, 1) for M in G]])
        GG = vcat(G...)
        statf =
            perm ->
                isnothing(perm) ? _mt_f1(G)[1:2] :
                _mt_f1([GG[perm[(ns[i] + 1):ns[i + 1]], :] for i in eachindex(G)])[1:2]
        permf = () -> randperm(rng, size(GG, 1))
        allf = () -> _mp_all_orders(_mp_labels(ns), nperm)
    elseif test === :anova_mixed
        G = _mt_mix_groups(xs)
        ns = cumsum([0; [size(Y, 1) for Y in G]])
        GG = cat(G...; dims = 1)
        nk = size(GG, 2)
        signed = !ftest
        statf =
            perm -> begin
                isnothing(perm) && return _mt_fmix(G, effect, signed)[1:2]
                if effect === :within
                    Y = similar(GG)
                    for s in axes(GG, 1)
                        Y[s, :, :] = GG[s, perm[s], :]
                    end
                    H = [Y[(ns[i] + 1):ns[i + 1], :, :] for i in eachindex(G)]
                else
                    H = [GG[perm[(ns[i] + 1):ns[i + 1]], :, :] for i in eachindex(G)]
                end
                # signed t: degrees of freedom (2nd value) as for the t-tests
                r = _mt_fmix(H, effect, signed)
                return signed ? (r[1], r[3]) : r[1:2]
            end
        permf =
            effect === :within ? () -> [randperm(rng, nk) for _ in axes(GG, 1)] :
            () -> randperm(rng, size(GG, 1))
        allf =
            effect === :within ? () -> _mp_all_within(size(GG, 1), nk, same, nperm) :
            () -> _mp_all_orders(_mp_labels(ns), nperm)
    elseif test === :anova_factorial
        permf = () -> _mf_randperm(rng, fm)
        allf =
            fm.rows ? () -> _mp_all_orders(_mf_rows(des, fm), nperm) :
            () -> _mp_all_signs(size(fm.Z, 1), same, nperm)
    elseif test === :lmm
        permf = () -> rand(rng, (-1.0, 1.0), lm.nsub)
        allf = () -> _mp_all_signs(lm.nsub, same, nperm)
    else
        X = reshape(collect(Float64, xs[1]), size(xs[1], 1), size(xs[1], 2), :)
        n, k = size(X, 1), size(X, 2)
        statf = perm -> begin
            isnothing(perm) && return _mt_frm(X)[1:2]
            Y = similar(X)
            for s = 1:n
                Y[s, :, :] = X[s, perm[s], :]
            end
            _mt_frm(Y)[1:2]
        end
        permf = () -> [randperm(rng, k) for _ = 1:n]
        allf = () -> _mp_all_within(n, k, true, nperm)
    end

    # observed statistic and cluster-forming threshold (degrees of freedom of the
    # complete data)
    if factorial
        if test === :anova_mixed
            st, df1, df2 = _mt_fmix(G, effect, !ftest)
        elseif test === :lmm
            lt = _ml_test(lm)
            st, df1, df2 = ftest ? lt.f : lt.t, lt.df1, lt.df2
        else
            st = zeros(length(fm.pid))
            _mf_stat(fm, !ftest; res = false)(st, nothing)
            df1, df2 = _mf_df(fm)
        end
        thr =
            ftest ? quantile(Distributions.FDist(mix_d1, mix_d2), 1 - cluster_alpha) :
            quantile(
                Distributions.TDist(mix_d2),
                1 - (tail === :both ? cluster_alpha / 2 : cluster_alpha),
            )
        p = ftest ? _mt_fp(st, df1, df2) : _mt_tp(st, df2, tail)
    elseif ftest
        st = statf(nothing)[1]
        d1 = test === :anova ? length(xs) - 1 : size(xs[1], 2) - 1
        d2 =
            test === :anova ? sum(size(x, 1) for x in xs) - length(xs) :
            (size(xs[1], 2) - 1) * (size(xs[1], 1) - 1)
        d2 > 0 || throw(ArgumentError("Not enough observations."))
        thr = quantile(Distributions.FDist(d1, d2), 1 - cluster_alpha)
        p =
            test === :anova ? vec(mass_anova(xs...).p) :
            vec(mass_anova_rm(xs[1]; sphericity = :none).p)
    else
        st, df = statf(nothing)
        d =
            length(xs) == 1 || paired ? size(xs[1], 1) - 1 :
            size(xs[1], 1) + size(xs[2], 1) - 2
        d > 0 || throw(ArgumentError("Not enough observations."))
        thr = quantile(
            Distributions.TDist(d),
            1 - (tail === :both ? cluster_alpha / 2 : cluster_alpha),
        )
        p = _mt_tp(st, df, tail)
    end

    # values compared with the permutations: the statistic, Welch's t-test: as z
    sc = equal_var ? st : _mt_tz.(st, df)
    if !equal_var
        ca = tail === :both ? cluster_alpha / 2 : cluster_alpha
        thr = quantile(Distributions.Normal(), 1 - ca)
    end

    # neighbors of each channel, without the channel itself
    nbr =
        isnothing(ch_adj) ? nothing :
        [Base.filter(!=(c), findall(@view ch_adj[c, :])) for c in axes(ch_adj, 1)]

    # null distribution of the largest cluster mass, statistic or TFCE score: all permutations or
    # random ones (drawn in advance, so that the result does not depend on the number of threads)
    perms = allf()
    exact = !isnothing(perms)
    exact || (perms = [permf() for _ = 1:nperm])
    np = length(perms)
    1 / (np + 1) < alpha || _warn(
        exact ?
        "The data have only $(np + 1) different permutations (too few observations): no result can be significant at alpha = $alpha." :
        "nperm = $nperm is too small for alpha = $alpha: no result can be significant.",
    )
    null = zeros(np)
    # statistics from the sums of the permuted data; with missing values: from the permuted data
    fast! = if test === :ttest && (length(xs) == 1 || paired)
        any(isnan, D) ? nothing : _cp_perm_sign(D)
    elseif test === :ttest && !equal_var
        # also with missing values
        _cp_perm_welch(AB, n1)
    elseif test === :ttest
        any(isnan, AB) ? nothing :
        _cp_perm_groups(reshape(AB, size(AB, 1), 1, :), [n1, size(B, 1)], true)
    elseif test === :anova
        any(isnan, GG) ? nothing :
        _cp_perm_groups(reshape(GG, size(GG, 1), 1, :), diff(ns), false)
    elseif test === :anova_mixed
        any(isnan, GG) ? nothing :
        effect === :between ? _cp_perm_groups(mean(GG; dims = 2), diff(ns), signed) :
        effect === :within ? _cp_perm_within(GG, diff(ns), signed) :
        _cp_perm_groups(
            GG .- mean(GG; dims = 2),
            diff(ns),
            signed;
            d1 = mix_d1,
            d2 = mix_d2,
        )
    elseif test === :anova_factorial
        # also with missing values
        _mf_stat(fm, !ftest; res = true)
    elseif test === :lmm
        _ml_perm(lm, !ftest)
    else
        any(isnan, X) ? nothing : _cp_perm_within(X, [n], false)
    end
    Threads.@threads for r in _sample_blocks(np, 1; min_len = 1)
        local s = similar(st)
        local id = zeros(Int64, length(st))
        local stack = Int64[]
        local e = method === :tfce ? similar(st) : Float64[]
        local buf = method === :tfce ? _tfce_buffers(length(st)) : nothing
        for i in r
            isnothing(fast!) ? (s = statf(perms[i])[1]) : fast!(s, perms[i])
            if method === :max
                null[i] = _mp_max(s, tail)
            elseif method === :tfce
                _tfce!(e, s, sz, ftest, tail, nbr, tfce_e, tfce_h, buf)
                null[i] = _mp_max(e, :both)
            else
                local c = _cp_clusters(s, sz, thr, ftest, tail, nbr; id = id, stack = stack)
                null[i] = isempty(c.mass) ? 0.0 : maximum(abs, c.mass)
            end
        end
    end

    score = zeros(ntuple(_ -> 0, length(sz)))
    if method in (:max, :tfce)
        # p-value of every point
        if method === :tfce
            score = zeros(sz)
            _tfce!(
                vec(score), sc, sz, ftest, tail, nbr, tfce_e, tfce_h,
                _tfce_buffers(length(st)),
            )
        end
        v =
            method === :tfce ? vec(abs.(score)) :
            ftest || tail === :right ? sc : tail === :left ? -sc : abs.(sc)
        p_adj = _mp_p(v, null)
        thr = _mp_crit(null, alpha)
        id = zeros(Int64, length(st))
        clusters = DataFrame(
            :id => Int64[], :sign => Int64[], :mass => Float64[], :size => Int64[],
            :p => Float64[],
        )
    else
        # p-values of the clusters
        obs = _cp_clusters(sc, sz, thr, ftest, tail, nbr)
        id = obs.id
        nc = length(obs.mass)
        cp = _mp_p(abs.(obs.mass), null)
        p_adj = [k > 0 ? cp[k] : NaN for k in id]
        clusters = DataFrame(
            :id   => collect(1:nc),
            :sign => obs.sign,
            :mass => obs.mass,
            :size => _cp_sizes(id, nc),
            :p    => cp,
        )
        sort!(clusters, [:p, DataFrames.order(:mass; by = abs, rev = true)])
    end

    return (
        stat = reshape(st, sz),
        p = reshape(p, sz),
        p_adj = reshape(p_adj, sz),
        mask = BitArray(reshape(.!isnan.(p_adj) .& (p_adj .< alpha), sz)),
        threshold = thr,
        null = null,
        clusters = clusters,
        cluster_id = reshape(id, sz),
        tfce = score,
        exact = exact,
    )
end

# largest statistic of the points in the direction of `tail` (`:both`: largest magnitude; F: not
# negative); points without a statistic (NaN) are left out, 0 if there are no other points
function _mp_max(s::Vector{Float64}, tail::Symbol)::Float64
    m = -Inf
    @inbounds for x in s
        v = tail === :both ? abs(x) : tail === :right ? x : -x
        v > m && (m = v)
    end
    return isfinite(m) ? m : 0.0
end

# p-values of the observed values `v`: proportion of the permutations with a value at least as large
# (up to rounding errors), the observed data are one of the permutations
function _mp_p(v::Vector{Float64}, null::Vector{Float64})::Vector{Float64}
    d = sort(null)
    n = length(d)
    return map(v) do x
        isnan(x) && return NaN
        return (1 + n - searchsortedfirst(d, x - 1e-10 * max(1, abs(x))) + 1) / (n + 1)
    end
end

# critical value: larger values have p-values (see _mp_p()) below `alpha`; Inf: not possible
function _mp_crit(null::Vector{Float64}, alpha::Real)::Float64
    n = length(null)
    # largest number of permutations with values at least as large
    k = findlast(i -> (1 + i) / (n + 1) < alpha, 0:n)
    isnothing(k) && return Inf
    return partialsort(null, k; rev = true)
end

# All different permutations, except that of the observed data, or `nothing` if there are more than
# `nmax`

# signs of `n` observations; `same`: the sign of the last one is not changed, as changing all signs
# gives the same result
function _mp_all_signs(n::Int64, same::Bool, nmax::Int64)
    m = n - same
    big(2)^m - 1 <= nmax || return nothing
    return [[isodd(b >> (i - 1)) ? -1.0 : 1.0 for i = 1:n] for b = 1:(2 ^ m - 1)]
end

# orders of the observations with different assignments to the groups `g` (group of each
# observation): the observation `perm[i]` takes the place of the observation `i`
function _mp_all_orders(g::Vector{Int64}, nmax::Int64)
    nk = [count(==(k), g) for k in unique(g)]
    factorial(big(length(g))) ÷ prod(factorial.(big.(nk))) - 1 <= nmax || return nothing
    place = [findall(==(k), g) for k = 1:maximum(g)]
    out = Vector{Int64}[]
    v = sort(g)
    while true
        if v != g
            perm = zeros(Int64, length(g))
            for (k, p) in enumerate(place)
                perm[p] = findall(==(k), v)
            end
            push!(out, perm)
        end
        _mp_next!(v) || return out
    end
end

# orders of `k` levels within each of `n` subjects; `same`: the order of the last subject is not
# changed, as the same order in all subjects gives the same result
function _mp_all_within(n::Int64, k::Int64, same::Bool, nmax::Int64)
    m = n - same
    factorial(big(k))^m - 1 <= nmax || return nothing
    P = [collect(1:k)]
    v = collect(1:k)
    while _mp_next!(v)
        push!(P, copy(v))
    end
    f = length(P)
    return [[P[i + 1] for i in digits(b; base = f, pad = n)] for b = 1:(f ^ m - 1)]
end

# the next order of the values of `v` (lexicographic, equal values are not interchanged); `false`:
# `v` was the last one
function _mp_next!(v::Vector{Int64})::Bool
    i = findlast(j -> v[j] < v[j + 1], 1:(length(v) - 1))
    isnothing(i) && return false
    j = findlast(>(v[i]), v)
    v[i], v[j] = v[j], v[i]
    reverse!(v, i + 1)
    return true
end

# group of each observation; `ns`: number of the last observation of each group (the first value: 0)
_mp_labels(ns::Vector{Int64})::Vector{Int64} =
    reduce(vcat, [fill(i, n) for (i, n) in enumerate(diff(ns))])

# number of points of the clusters 1:n
function _cp_sizes(id::Vector{Int64}, n::Int64)::Vector{Int64}
    k = zeros(Int64, n)
    for i in id
        i > 0 && (k[i] += 1)
    end
    return k
end

# Permutation statistics: the statistic of permuted data depends only on the sums of the permuted
# groups (conditions), as the total sum of squares is the same for all permutations. The functions
# below prepare the data and return `f!(s, perm)`, which writes the statistic at each point to `s`.
# Residual sums of squares that are 0 (up to rounding errors) give NaN

# one-sample t-test, sign flips `perm` (±1) of the observations `D` (observations × points)
function _cp_perm_sign(D::Matrix{Float64})
    n = size(D, 1)
    ss = vec(sum(abs2, D; dims = 1))
    return (s::Vector{Float64}, perm::Vector{Float64}) -> begin
        @inbounds for j in axes(D, 2)
            m = 0.0
            @simd for i = 1:n
                m += perm[i] * D[i, j]
            end
            m /= n
            r = ss[j] - n * m^2
            s[j] = r > 1e-14 * ss[j] ? m / sqrt(r / (n - 1) / n) : NaN
        end
        return nothing
    end
end

# comparison of groups (`ng` observations) of permuted observations, `Z`: observations ×
# conditions × points (one condition: t-test of independent samples, one-way ANOVA; many
# conditions: group × condition interaction, `Z` without the means of subjects). `signed`: signed
# square root of F (two groups, up to two conditions)
function _cp_perm_groups(
    Z::AbstractArray{Float64, 3},
    ng::Vector{Int64},
    signed::Bool;
    d1::Int64 = length(ng) - 1,
    d2::Int64 = sum(ng) - length(ng),
)
    N, nk, np = size(Z)
    Z = Z .- mean(Z; dims = 1)
    ss = vec(sum(abs2, Z; dims = (1, 2)))
    g = reduce(vcat, [fill(i, n) for (i, n) in enumerate(ng)])
    return (s::Vector{Float64}, perm::Vector{Int64}) -> begin
        gp = similar(g)
        gp[perm] = g
        S = zeros(length(ng), nk)
        @inbounds for j = 1:np
            fill!(S, 0.0)
            for c = 1:nk, i = 1:N
                S[gp[i], c] += Z[i, c, j]
            end
            ss1 = 0.0
            for c = 1:nk, i in eachindex(ng)
                S[i, c] /= ng[i]
                ss1 += ng[i] * S[i, c]^2
            end
            sse = ss[j] - ss1
            if sse > 1e-14 * ss[j]
                f = (ss1 / d1) / (sse / d2)
                con =
                    nk == 1 ? S[1, 1] - S[2, 1] : (S[1, 1] - S[1, 2]) - (S[2, 1] - S[2, 2])
                s[j] = signed ? copysign(sqrt(f), con) : f
            else
                s[j] = NaN
            end
        end
        return nothing
    end
end

# Welch's t-test of two groups of permuted observations `X` (observations × points, `n1`
# observations of the first group), the t values as z; missing values (NaN) are left out of their point
function _cp_perm_welch(X::Matrix{Float64}, n1::Int64)
    N, np = size(X)
    ok = .!isnan.(X)
    nj = vec(sum(ok; dims = 1))
    # without the mean of the point, missing values: 0
    Z = ifelse.(ok, X, 0.0)
    Z .= ifelse.(ok, Z .- sum(Z; dims = 1) ./ reshape(nj, 1, :), 0.0)
    ss = vec(sum(abs2, Z; dims = 1))
    full = all(ok)
    K = full ? zeros(0, 0) : Float64.(ok)
    return (s::Vector{Float64}, perm::Vector{Int64}) -> begin
        # 1: observations of the first group
        w = zeros(N)
        w[@view perm[1:n1]] .= 1
        @inbounds for j = 1:np
            a = q = 0.0
            @simd for i = 1:N
                z = w[i] * Z[i, j]
                a += z
                q += z * Z[i, j]
            end
            k1 = Float64(n1)
            if !full
                k1 = 0.0
                @simd for i = 1:N
                    k1 += w[i] * K[i, j]
                end
            end
            k2 = nj[j] - k1
            s[j] = NaN
            (k1 >= 2 && k2 >= 2) || continue
            # the sum of all observations is 0; sums of squares within the groups
            e1 = max(0.0, q - a^2 / k1)
            e2 = max(0.0, ss[j] - q - a^2 / k2)
            e1 + e2 > 1e-14 * ss[j] || continue
            # squared standard errors of the means, degrees of freedom (Welch–Satterthwaite)
            u1, u2 = e1 / (k1 - 1) / k1, e2 / (k2 - 1) / k2
            df = (u1 + u2)^2 / (u1^2 / (k1 - 1) + u2^2 / (k2 - 1))
            s[j] = _mt_tz(a * (1 / k1 + 1 / k2) / sqrt(u1 + u2), df)
        end
        return nothing
    end
end

# effect of conditions, permuted within each subject: `X`: subjects × conditions × points, `ng`:
# number of subjects in each group (one group: repeated-measures ANOVA)
function _cp_perm_within(X::Array{Float64, 3}, ng::Vector{Int64}, signed::Bool)
    N, nk, np = size(X)
    a = length(ng)
    d1, d2 = _mt_mix_df(:within, a, nk, N)
    Z = X .- mean(X; dims = 2)
    ss = vec(sum(abs2, Z; dims = (1, 2)))
    g = reduce(vcat, [fill(i, n) for (i, n) in enumerate(ng)])
    w = a^2 / sum(1 ./ ng)
    return (s::Vector{Float64}, perm::Vector{Vector{Int64}}) -> begin
        S = zeros(a, nk)
        src = [perm[i][c] for i = 1:N, c = 1:nk]
        @inbounds for j = 1:np
            fill!(S, 0.0)
            for c = 1:nk, i = 1:N
                S[g[i], c] += Z[i, src[i, c], j]
            end
            sse = ss[j]
            ss1 = 0.0
            u1 = u2 = 0.0
            for c = 1:nk
                u = 0.0
                for i = 1:a
                    m = S[i, c] / ng[i]
                    sse -= ng[i] * m^2
                    u += m
                end
                u /= a
                ss1 += u^2
                c == 1 && (u1 = u)
                c == 2 && (u2 = u)
            end
            ss1 *= w
            if sse > 1e-14 * ss[j]
                f = (ss1 / d1) / (sse / d2)
                s[j] = signed ? copysign(sqrt(f), u1 - u2) : f
            else
                s[j] = NaN
            end
        end
        return nothing
    end
end

# clusters of points (dimensions `sz`) with the statistic above the threshold: number of the
# cluster of each point (0: none), sign and mass (sum of the statistic) of the clusters.
# 1 dimension: neighbors along it; more dimensions: the first one are channels, connected as given
# by `nbr` (neighbors of each channel; nothing: not connected), neighbors along the other ones.
# `id` and `stack`: buffers
function _cp_clusters(
    st::AbstractVector{Float64},
    sz::Tuple,
    thr::Real,
    ftest::Bool,
    tail::Symbol,
    nbr::Union{Nothing, Vector{Vector{Int64}}};
    id::Vector{Int64} = zeros(Int64, length(st)),
    stack::Vector{Int64} = Int64[],
)
    fill!(id, 0)
    sgn = Int64[]
    signs = ftest ? [1] : tail === :both ? [1, -1] : tail === :right ? [1] : [-1]
    dims = collect(Int64, sz)
    for s in signs
        n = _cp_label!(id, st, s, Float64(thr), dims, nbr, stack, length(sgn))
        append!(sgn, fill(s, n))
    end
    mass = zeros(length(sgn))
    @inbounds for i in eachindex(st)
        id[i] > 0 && (mass[id[i]] += st[i])
    end
    return (id = id, sign = sgn, mass = mass)
end

# label the connected points with `s * st > thr` (flood fill); clusters are numbered from
# `n0 + 1`; returns the number of clusters
function _cp_label!(
    id::Vector{Int64},
    st::AbstractVector{Float64},
    s::Int64,
    thr::Float64,
    dims::Vector{Int64},
    nbr::Union{Nothing, Vector{Vector{Int64}}},
    stack::Vector{Int64},
    n0::Int64,
)::Int64
    n = n0
    nb = Int64[]
    @inbounds for i in eachindex(st)
        (id[i] == 0 && s * st[i] > thr) || continue
        n += 1
        id[i] = n
        push!(stack, i)
        while !isempty(stack)
            j = pop!(stack)
            _cp_neighbors!(nb, j, dims, nbr)
            for k in nb
                if id[k] == 0 && s * st[k] > thr
                    id[k] = n
                    push!(stack, k)
                end
            end
        end
    end
    return n - n0
end

# numbers of the points adjacent to the point `j` (written to `nb`): neighbors along the grid (not
# along the channels) and the same point of the neighboring channels
function _cp_neighbors!(
    nb::Vector{Int64},
    j::Int64,
    dims::Vector{Int64},
    nbr::Union{Nothing, Vector{Vector{Int64}}},
)::Nothing
    empty!(nb)
    nd = length(dims)
    d0 = nd >= 2 ? 2 : 1
    step = d0 == 2 ? dims[1] : 1
    @inbounds for d = d0:nd
        c = (j - 1) ÷ step % dims[d] + 1
        c > 1 && push!(nb, j - step)
        c < dims[d] && push!(nb, j + step)
        step *= dims[d]
    end
    if !isnothing(nbr)
        c = (j - 1) % dims[1] + 1
        @inbounds for ch in nbr[c]
            push!(nb, j + ch - c)
        end
    end
    return nothing
end

# buffers of _tfce!() for `n` points: order of the points, root (disjoint sets), size and lowest
# point of the clusters, next lower point at which the cluster changes, extent
_tfce_buffers(n::Int64) = (;
    ord = Int64[], root = zeros(Int64, n), size = zeros(Int64, n),
    low = zeros(Int64, n),
    next = zeros(Int64, n), ext = zeros(Int64, n), nb = Int64[],
)

# TFCE scores `out` of the statistic `st` (arguments as in _cp_clusters()): integral of
# e(h)^E * h^H over the thresholds h from 0 to the statistic of the point, F: to its square root.
# The points are added to the clusters from the highest to the lowest one. The extent of a cluster
# changes only when a point is added to it, so the integral is the sum of the integrals between
# these heights, calculated from the lowest to the highest point
function _tfce!(
    out::AbstractVector{Float64},
    st::AbstractVector{Float64},
    sz::Tuple,
    ftest::Bool,
    tail::Symbol,
    nbr::Union{Nothing, Vector{Vector{Int64}}},
    E::Real,
    H::Real,
    b::NamedTuple,
)::Nothing
    dims = collect(Int64, sz)
    map!(x -> isnan(x) ? NaN : 0.0, out, st)
    signs = ftest || tail === :right ? (1,) : tail === :left ? (-1,) : (1, -1)
    h1 = Float64(H + 1)
    height(i, s) = ftest ? sqrt(st[i]) : s * st[i]
    function find(i)
        @inbounds while b.root[i] != i
            b.root[i] = b.root[b.root[i]]
            i = b.root[i]
        end
        return i
    end
    @inbounds for s in signs
        empty!(b.ord)
        for i in eachindex(st)
            s * st[i] > 0 && push!(b.ord, i)
        end
        sort!(b.ord; by = i -> s * st[i], rev = true)
        fill!(b.root, 0)
        for i in b.ord
            b.root[i] = i
            b.size[i] = 1
            b.low[i] = i
            b.next[i] = 0
            r = i
            _cp_neighbors!(b.nb, i, dims, nbr)
            for k in b.nb
                b.root[k] == 0 && continue
                q = find(k)
                q == r && continue
                # the cluster of the neighbor ends here
                b.next[b.low[q]] = i
                b.size[q] > b.size[r] && ((q, r) = (r, q))
                b.root[q] = r
                b.size[r] += b.size[q]
                b.low[r] = i
            end
            b.ext[i] = b.size[r]
        end
        for i in Iterators.reverse(b.ord)
            j = b.next[i]
            lo, below = j == 0 ? (0.0, 0.0) : (height(j, s)^h1, abs(out[j]))
            out[i] = s * (below + b.ext[i]^Float64(E) * (height(i, s)^h1 - lo) / h1)
        end
    end
    return nothing
end

"""
    channel_adjacency(obj; <keyword arguments>)

Channel adjacency for `mass_perm()` (`method = :cluster` and `:tfce`): channels are adjacent if the distance of their locations (on the unit sphere) is at most `dist`.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object with channel locations
- `ch::Union{String, Vector{String}, Regex}`: channel name(s), in the order of the data
- `dist::Union{Nothing, Real}=nothing`: largest distance of adjacent channels (unit sphere); default: 1.5 × the median distance of the channels to their nearest channel

# Returns

- `BitMatrix`: channels × channels (`true`: adjacent)

# See also

`mass_perm()`

# Examples

```julia
a = channel_adjacency(eeg; ch = "eeg")
```
"""
function channel_adjacency(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    dist::Union{Nothing, Real} = nothing,
)::BitMatrix
    _has_locs(obj)
    chi =
        ch isa Vector{String} ? [findfirst(==(c), labels(obj)) for c in ch] :
        _get_ch(obj, ch, false)
    any(isnothing, chi) &&
        throw(ArgumentError("Channels not found: $(join(ch[isnothing.(chi)], ", "))."))
    lbl = labels(obj)[chi]
    locs = _locs_unit(obj.locs)
    li = [findfirst(==(l), locs.label) for l in lbl]
    any(isnothing, li) &&
        throw(
            ArgumentError(
                "Channels without locations: $(join(lbl[isnothing.(li)], ", ")).",
            ),
        )
    xyz = hcat(locs.loc_x[li], locs.loc_y[li], locs.loc_z[li])
    n = length(li)
    d = [sqrt(sum((xyz[i, :] .- xyz[j, :]) .^ 2)) for i = 1:n, j = 1:n]
    if isnothing(dist)
        n > 1 || return trues(1, 1)
        dist = 1.5 * median([minimum(d[i, j] for j = 1:n if j != i) for i = 1:n])
    end
    dist > 0 || throw(ArgumentError("dist must be > 0."))
    return BitMatrix(d .<= dist)
end
