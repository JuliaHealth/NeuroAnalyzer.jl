export study_avg_measures
export study_avg_stats

"""
    study_avg_measures(study; <keyword arguments>)

Table of the amplitude and latency measures of the averaged responses (ERP, ERF) of a study: one row per subject, condition and channel, with the design columns and covariates, e.g. for statistics in other software (long format) or for `DataFrames.unstack()`. The measures are those of `avg_measures()`. Requires the `:avg` measure (see `study_measure!()`; the baseline is subtracted there).

The averages of the recordings of one subject are averaged first (unless `sessions = true`) and the result is measured. Channels marked as bad in a subject have no row.

# Arguments

- `study::NeuroAnalyzer.STUDY`
- `ch::Union{Nothing, String, Vector{String}}=nothing`: channel(s); `nothing`: all channels of the measure
- `roi::Bool=false`: if `true`, the mean of the channels (region of interest, without the bad channels of the subject) is measured instead of each channel
- `t::Union{Nothing, Real, Tuple{Real, Real}}=nothing`: time window or time point (the nearest sample) in seconds; `nothing`: the whole epoch
- `peak::Symbol=:abs`, `neighbors::Int64=0`, `frac_peak::Real=0.5`, `frac_area::Real=0.5`: peak, local peak and fractional latencies, see `avg_measures()`
- `condition::Union{Nothing, String, Vector{String}}=nothing`: condition(s); `nothing`: all conditions of the measure
- `sessions::Bool=false`: if `true`, one row per recording (session) instead of per subject
- `jackknife::Bool=false`: if `true`, the values are calculated from the leave-one-out grand averages, see Notes

# Returns

- `DataFrame`:
    - `subject`, `session` (`sessions = true`), `group`, `condition`
    - `n_epochs`: number of epochs of the subject
    - `channel`, `unit`: channel (`roi = true`: the channels) and its unit
    - `mean`, `min`, `max`, `t_min`, `t_max`, `ptp`, `peak`, `t_peak`, `edge`, `t_onset`, `t_offset`, `auc`, `auc_pos`, `auc_neg`, `auc_abs`, `t_area`: measures, see `avg_measures()`
    - covariates of the design table (`sessions = false`: the mean of a numeric covariate over the sessions of a subject; other covariates that differ between the sessions: `missing`)

# Notes

Latencies, particularly onsets, are difficult to measure in noisy averages of single subjects (when the jackknife helps: see `study_avg_stats()`). With `jackknife = true` they are measured in grand averages: for each subject `i` of a group (`group` column) of `n` subjects, the grand average of the other subjects is measured (`Jᵢ`), and the value of the subject is `n · mean(J) - (n - 1) · Jᵢ` (Smulders 2010). These values can be used in t-tests and ANOVAs without any correction of the statistic: the correction for the small variance of the leave-one-out averages (`t / (n - 1)`, `F / (n - 1)²`; Miller et al. 1998, Ulrich & Miller 2001) is already in them. For a mean amplitude they are the same as the values of the subjects. A single value is not the latency of that subject (it may even be outside the window), so the values must not be used to describe or exclude subjects. If a measure is not found (`NaN`) in one of the averages, it is `NaN` for all subjects of the group.

# See also

`study_avg_stats()`, `study_avg_quality()`, `study_avg_reliability()`, `plot(study, :avg_measures)`, `study_measure!()`, `study_values()`, `avg_measures()`

# Examples

```julia
study_measure!(study, :avg; ch = "eeg", bl = (-0.2, 0))
# P300 of each subject and condition
m = study_avg_measures(study; ch = ["Cz", "Pz"], t = (0.25, 0.6), peak = :pos)
```

# References

1. Miller J, Patterson T, Ulrich R. Jackknife-based method for measuring LRP onset latency differences. Psychophysiology. 1998;35(1):99-115.
2. Ulrich R, Miller J. Using the jackknife-based scoring method for measuring LRP onset effects in factorial designs. Psychophysiology. 2001;38(5):816-827.
3. Smulders FTY. Simplifying jackknifing of ERPs and getting more out of it: retrieving estimates of participants' latencies. Psychophysiology. 2010;47(2):387-392.
"""
function study_avg_measures(
    study::NA.STUDY;
    ch::Union{Nothing, String, Vector{String}} = nothing,
    roi::Bool = false,
    t::Union{Nothing, Real, Tuple{Real, Real}} = nothing,
    peak::Symbol = :abs,
    neighbors::Int64 = 0,
    frac_peak::Real = 0.5,
    frac_area::Real = 0.5,
    condition::Union{Nothing, String, Vector{String}} = nothing,
    sessions::Bool = false,
    jackknife::Bool = false,
)::DataFrame
    # validate
    m = _study_measure(study, :avg)
    d, idx = _study_measure_rows(study, m)
    chs, chi = _study_avg_ch(m, ch, roi)
    ci = _study_conditions(m, condition)
    w = _avg_window(
        m.t, something(t, (m.t[1], m.t[end])); peak, neighbors, frac_peak, frac_area,
    )
    sessions && jackknife &&
        throw(ArgumentError("jackknife is not used with sessions."))

    # rows of the design table of each subject (or recording) and their design columns
    subj = unique(d.subject)
    rows =
        sessions ? [[r] for r = 1:DataFrames.nrow(d)] :
        [findall(==(s), d.subject) for s in subj]
    cov = setdiff(propertynames(d), [:subject, :session, :group, :file, :include])
    cols = sessions ? [:subject, :session, :group] : [:subject, :group]
    des = [
        Dict{Symbol, Any}(
            col => _study_subject_value(d[rr, col]) for col in vcat(cols, cov)
        )
        for rr in rows
    ]
    # subjects whose leave-one-out averages are calculated together
    grp = jackknife ? [x[:group] for x in des] : fill("", length(rows))

    names_ch = roi ? [join(chs, ", ")] : chs
    units = roi ? m.unit[chi[1:1]] : m.unit[chi]
    df = DataFrame()
    for c in ci
        # subject × channel × time
        Y = _study_avg_waves(m, d, idx, c, chi; roi, sessions)
        r = Matrix{Union{Nothing, NamedTuple}}(nothing, length(rows), size(Y, 2))
        for k in axes(Y, 2), g in unique(grp)
            # (bad channels, conditions without epochs)
            s = findall(
                i -> isequal(grp[i], g) && !any(isnan, @view(Y[i, k, :])),
                axes(Y, 1),
            )
            isempty(s) && continue
            r[s, k] = _subject_wave_measures(Y[s, k, :], w; jackknife)
        end
        for i in eachindex(rows), k in axes(Y, 2)
            isnothing(r[i, k]) && continue
            x = copy(des[i])
            x[:condition] = m.conditions[c]
            x[:n_epochs] = sum(m.n_epochs[idx[rows[i]], c])
            x[:channel] = names_ch[k]
            x[:unit] = units[k]
            merge!(x, Dict{Symbol, Any}(Base.pairs(r[i, k])))
            push!(df, x; cols = :union, promote = true)
        end
    end
    DataFrames.nrow(df) == 0 && throw(ArgumentError("No data of the selected channels."))
    DataFrames.select!(
        df, vcat(cols, [:condition, :n_epochs, :channel, :unit], _AVG_MEASURES..., cov),
    )

    return df
end

"""
    study_avg_stats(study; <keyword arguments>)

Test a measure of the averaged responses (ERP, ERF) of a study, e.g. the onset latency or the mean amplitude in a time window, between the levels of a factor. The measure is taken from the average of each subject or, with `jackknife = true`, from leave-one-out grand averages (Miller et al. 1998), for latencies in noisy averages. Requires the `:avg` measure (see `study_measure!()`; the baseline is subtracted there).

Factors:

- `:condition` or `:session` (within subjects): paired t-test (2 levels) or repeated-measures ANOVA (more levels) of the subjects with data of all levels
- a design column, e.g. `:group` (between subjects): independent t-test (2 levels) or one-way ANOVA (more levels), for one condition

The averages of the recordings of one subject are averaged first (unless `factor = :session`).

# Arguments

- `study::NeuroAnalyzer.STUDY`
- `measure::Symbol`: the tested measure: `:mean`, `:min`, `:max`, `:ptp`, `:peak`, `:auc`, `:auc_pos`, `:auc_neg`, `:auc_abs` (amplitudes and areas), `:t_min`, `:t_max`, `:t_peak`, `:t_onset`, `:t_offset`, `:t_area` (latencies), see `avg_measures()`
- `ch::Union{String, Vector{String}}`: channel, or channels averaged as a region of interest
- `t::Union{Nothing, Real, Tuple{Real, Real}}=nothing`: time window or time point (the nearest sample) in seconds; `nothing`: the whole epoch
- `peak::Symbol=:abs`, `neighbors::Int64=0`, `frac_peak::Real=0.5`, `frac_area::Real=0.5`: peak, local peak and fractional latencies, see `avg_measures()`
- `factor::Symbol=:condition`: factor (see above)
- `levels::Union{Nothing, Vector{String}}=nothing`: levels to compare, in this order; `nothing`: all levels
- `condition::Union{Nothing, String}=nothing`: condition (between-subject factors and `:session`); may be omitted if the measure has one condition
- `group::Union{Nothing, String}=nothing`: subjects of one group (within-subject factors); `nothing`: all subjects
- `jackknife::Bool=false`: if `true`, use the leave-one-out grand averages (see Notes); if `false`, the measures of the averages of the subjects
- `tail::Symbol=:both`: alternative hypothesis of t-tests: `:both`, `:right` (first level > second level), `:left`
- `sphericity::Symbol=:gg`: correction of the degrees of freedom of the repeated-measures ANOVA: `:gg` (Greenhouse-Geisser), `:hf` (Huynh-Feldt) or `:none` (see `mass_anova_rm()`)

# Returns

Named tuple:

- `measure::Symbol`, `factor::Symbol`, `levels::Vector{String}`, `jackknife::Bool`
- `test::Symbol`: `:ttest_paired`, `:anova_rm`, `:ttest` or `:anova`
- `estimates::DataFrame`: one row per level: `level`, `n` (number of subjects), `value` (the measure of the grand average), `mean` (mean of the values of the subjects) and `se` (its standard error)
- `diff::Float64`: difference of the means, first − second level (`NaN` for more than 2 levels)
- `diff_se::Float64`, `diff_ci::Tuple{Float64, Float64}`: its standard error and two-sided 95% confidence interval
- `stat::Float64`: t or F statistic
- `df::Vector{Float64}`: degrees of freedom (one for t-tests, two for F-tests, with the sphericity correction)
- `p::Float64`: p-value
- `values::DataFrame`: the tested values: `subject`, `level`, `value` (with `jackknife = true` calculated from the leave-one-out averages, see Notes)

# Notes

Jackknife: for each subject the measure of the grand average of all other subjects is calculated (`Jᵢ`), for within-subject factors separately for each level, for between-subject factors within each level. The leave-one-out averages are much less noisy than the averages of the subjects, but their values vary `n - 1` times less, so the test uses the values `n · mean(J) - (n - 1) · Jᵢ` (Smulders 2010); the statistics are those of Miller et al. (1998) and Ulrich & Miller (2001), `t / (n - 1)` and `F / (n - 1)²`, where `t` and `F` are calculated from `Jᵢ`. The test requires that the measure is found in all leave-one-out averages. For the mean amplitude and the area (`:auc`) the results are the same with and without jackknife.

When to use the jackknife: in simulated studies (12 and 24 subjects, a component of 5 μV shifted by 30 ms) it found differences of onset and peak latencies more often than the measures of single subjects only if the noise in the averages of the subjects was about as large as the component; in clean averages it found them less often. In noisy averages the onset latency gave up to 11% false positives instead of 5%: low-pass filter the data and interpret p-values close to 0.05 with caution. The fractional area latency (`:t_area`) was the most sensitive latency, with and without jackknife, with about 5% false positives; the window should contain the whole component.

With `jackknife = false` subjects without the measure (e.g. no local peak) are left out.

For other designs use the table of `study_avg_measures(; jackknife = true)` in other software.

# See also

`study_avg_measures()`, `effect_size()`, `plot(study, :avg_measures)`, `study_stats()`, `study_measure!()`, `plot(study, :avg)`

# Examples

```julia
# onset (50% of the peak) of P300 in two conditions
r = study_avg_stats(study; measure = :t_onset, ch = "Pz", t = (0.2, 0.6), peak = :pos,
    levels = ["target", "standard"], jackknife = true)
r.diff, r.p
```

# References

1. Miller J, Patterson T, Ulrich R. Jackknife-based method for measuring LRP onset latency differences. Psychophysiology. 1998;35(1):99-115.
2. Ulrich R, Miller J. Using the jackknife-based scoring method for measuring LRP onset effects in factorial designs. Psychophysiology. 2001;38(5):816-827.
3. Smulders FTY. Simplifying jackknifing of ERPs and getting more out of it: retrieving estimates of participants' latencies. Psychophysiology. 2010;47(2):387-392.
"""
function study_avg_stats(
    study::NA.STUDY;
    measure::Symbol,
    ch::Union{String, Vector{String}},
    t::Union{Nothing, Real, Tuple{Real, Real}} = nothing,
    peak::Symbol = :abs,
    neighbors::Int64 = 0,
    frac_peak::Real = 0.5,
    frac_area::Real = 0.5,
    factor::Symbol = :condition,
    levels::Union{Nothing, Vector{String}} = nothing,
    condition::Union{Nothing, String} = nothing,
    group::Union{Nothing, String} = nothing,
    jackknife::Bool = false,
    tail::Symbol = :both,
    sphericity::Symbol = :gg,
)::NamedTuple
    # validate
    _check_var(measure, collect(setdiff(_AVG_MEASURES, (:edge,))), "measure")
    _check_var(tail, [:both, :right, :left], "tail")
    _check_var(sphericity, [:gg, :hf, :none], "sphericity")
    m = _study_measure(study, :avg)
    d, idx = _study_measure_rows(study, m)
    _, chi = _study_avg_ch(m, ch, true)
    w = _avg_window(
        m.t, something(t, (m.t[1], m.t[end])); peak, neighbors, frac_peak, frac_area,
    )
    within = factor in (:condition, :session)

    # averages of the subjects (subject × time) and subject IDs of each level
    lv, S, subj = _study_level_avgs(m, d, idx, chi; factor, levels, condition, group)
    length(lv) >= 2 && allunique(lv) || throw(
        ArgumentError("At least 2 levels are needed (levels: $(join(repr.(lv), ", ")))."),
    )
    length(lv) > 2 && tail !== :both &&
        throw(ArgumentError("F-tests are right-tailed: tail must be :both."))
    if within
        # subjects with data of all levels
        common = intersect(subj...)
        n_out = length(union(subj...)) - length(common)
        n_out > 0 && _info("$n_out subject(s) without data of all levels left out.")
        S = [x[Int64.(indexin(common, s)), :] for (x, s) in zip(S, subj)]
        subj = fill(common, length(lv))
    else
        length(union(subj...)) == sum(length, subj) || throw(
            ArgumentError(
                "Some subjects have several levels of $factor (a within-subject factor?).",
            ),
        )
    end
    all(>=(2), length.(subj)) || throw(
        ArgumentError(
            "At least 2 subjects per level are needed (subjects: $(join(length.(subj), ", "))).",
        ),
    )

    # values of the subjects
    V = [Float64[x[measure] for x in _subject_wave_measures(s, w; jackknife)] for s in S]
    if jackknife
        for (l, v) in zip(lv, V)
            any(isnan, v) && throw(
                ArgumentError(
                    "Measure :$measure was not found in all leave-one-out averages of level $(repr(l)): change the window (t) or the arguments of the measure.",
                ),
            )
        end
    else
        ok = [.!isnan.(v) for v in V]
        within && (ok = fill(reduce(.&, ok), length(lv)))
        n_out = within ? count(!, ok[1]) : sum(count.(!, ok))
        n_out > 0 && _warn("$n_out subject(s) without measure :$measure left out.")
        S = [x[k, :] for (x, k) in zip(S, ok)]
        V = [v[k] for (v, k) in zip(V, ok)]
        subj = [s[k] for (s, k) in zip(subj, ok)]
        all(>=(2), length.(V)) || throw(
            ArgumentError(
                "Measure :$measure was found in fewer than 2 subjects per level (subjects: $(join(length.(V), ", "))).",
            ),
        )
    end

    # test
    n = length.(V)
    dif, dif_se, ep = NaN, NaN, 1.0
    if length(lv) == 2
        r = mass_ttest(V[1], V[2]; paired = within, tail = tail)
        test = within ? :ttest_paired : :ttest
        stat, df, p = only(r.t), [only(r.df)], only(r.p)
        dif = mean(V[1]) - mean(V[2])
        dif_se = if within
            std(V[1] .- V[2]) / sqrt(n[1])
        else
            sp = ((n[1] - 1) * var(V[1]) + (n[2] - 1) * var(V[2])) / (sum(n) - 2)
            sqrt(sp * (1 / n[1] + 1 / n[2]))
        end
        h = quantile(TDist(df[1]), 0.975) * dif_se
    else
        r = within ? mass_anova_rm(reduce(hcat, V); sphericity) : mass_anova(V...)
        test = within ? :anova_rm : :anova
        stat, df, p = only(r.f), [only(r.df1), only(r.df2)], only(r.p)
        h = NaN
    end

    return (
        measure = measure,
        factor = factor,
        levels = string.(lv),
        jackknife = jackknife,
        test = test,
        estimates = DataFrame(
            :level => string.(lv),
            :n     => n,
            :value => [_wave_measures(vec(mean(s; dims = 1)), w)[measure] for s in S],
            :mean  => mean.(V),
            :se    => std.(V) ./ sqrt.(n),
        ),
        diff = dif,
        diff_se = dif_se,
        diff_ci = (dif - h, dif + h),
        stat = stat,
        df = df,
        p = p,
        values = DataFrame(
            :subject => reduce(vcat, subj),
            :level   => reduce(vcat, [fill(string(l), k) for (l, k) in zip(lv, n)]),
            :value   => reduce(vcat, V),
        ),
    )
end

# selected channels of the :avg measure and their numbers; `roi`: they will be averaged
function _study_avg_ch(
    m, ch::Union{Nothing, String, Vector{String}}, roi::Bool,
)::Tuple{Vector{String}, Vector{Int64}}
    chs = isnothing(ch) ? m.labels : ch isa String ? [ch] : ch
    isempty(chs) && throw(ArgumentError("No channels selected."))
    chi = indexin(chs, m.labels)
    any(isnothing, chi) && throw(
        ArgumentError(
            "Channels not in measure :avg: $(join(chs[isnothing.(chi)], ", ")).",
        ),
    )
    roi && length(unique(m.unit[Int64.(chi)])) > 1 &&
        throw(ArgumentError("All channels must have the same unit."))
    return chs, Int64.(chi)
end

# averages of the subjects (or recordings) in the condition `c`, shape (subject, channel, time)
function _study_avg_waves(
    m, d::DataFrame, idx::Vector{Int64}, c::Int64, chi::Vector{Int64};
    roi::Bool, sessions::Bool,
)::Array{Float64, 3}
    X = selectdim(selectdim(m.data, 1, idx), 2, c)
    Y = _study_subject_avg(X, d, trues(DataFrames.nrow(d)), sessions)[:, chi, :]
    return roi ? _roi_mean(Y) : Y
end

# mean of the channels (dimension 2) without the bad ones (NaN)
function _roi_mean(Y::AbstractArray{<:Real, 3})::Array{Float64, 3}
    mu = _nanstats(permutedims(Y, (2, 1, 3)))[1]
    return reshape(mu, size(Y, 1), 1, size(Y, 3))
end

# measures (_wave_measures()) of the waveforms of the subjects `Y` (subject × time) in the window
# `w`; `jackknife`: of the leave-one-out averages, converted to values of the subjects (Smulders
# 2010; `edge`: of the leave-one-out average)
function _subject_wave_measures(
    Y::AbstractMatrix, w::NamedTuple; jackknife::Bool,
)::Vector{NamedTuple}
    n = size(Y, 1)
    jackknife || return [_wave_measures(Y[i, :], w) for i = 1:n]
    n >= 2 || throw(ArgumentError("jackknife requires at least 2 subjects."))
    total = vec(sum(Y; dims = 1))
    J = [_wave_measures((total .- @view(Y[i, :])) ./ (n - 1), w) for i = 1:n]
    mu = NamedTuple(k => mean(x[k] for x in J) for k in _AVG_MEASURES if k !== :edge)
    return [
        NamedTuple(
            k => k === :edge ? x[k] : n * mu[k] - (n - 1) * x[k] for k in _AVG_MEASURES
        ) for x in J
    ]
end
