export study_avg_quality
export study_avg_reliability

# Call `f(i, c, X, bad)` for every subject `i` (or recording, `sessions`) and condition `c` with
# single epochs; `X[k]`: epochs of the channel `k` without the baseline, one matrix (time × epoch)
# per recording, multiplied by the weight of the recording, so that the sum of their means is the
# average of the subject (as in study_avg_measures(): the averages of the recordings are averaged
# first, then the channels, `roi`); empty for bad channels. The recordings are loaded one subject
# after another. `init(t)` is called with the epoch time points before the first subject.
function _study_single_epochs(
    f::Function, init::Function, study::NA.STUDY, d::DataFrame, rows::Vector{Vector{Int64}};
    ch::Union{String, Vector{String}, Regex}, roi::Bool,
    condition::Union{Nothing, String, Vector{String}}, bl::Tuple{Real, Real},
)::NamedTuple
    paths = [_study_path(study, x) for x in d.file]
    missing_files = Base.filter(!isfile, paths)
    isempty(missing_files) ||
        throw(ArgumentError("Files not found: $(join(missing_files, ", "))."))

    ref = nothing
    ref_file = ""
    unit = String[]
    conds = String[]
    p = Progress(
        length(paths); dt = 1, barlen = 20, color = :white, enabled = _progress_bar(),
    )
    for (i, rr) in enumerate(rows)
        # condition => signal (channel × time × epoch) and good channels of each recording
        S = Dict{String, Vector{Tuple{Array{Float64, 3}, Vector{Bool}}}}()
        cs_i = String[]
        for r in rr
            obj = _silent(() -> load_neuro(paths[r]))
            chi = _get_ch(obj, ch, false)
            isempty(chi) && throw(ArgumentError("No channels selected in $(d.file[r])."))
            sig = _study_sig(obj, chi)
            if isnothing(ref)
                ref = sig
                ref_file = d.file[r]
                unit = String.(obj.header.recording[:unit][chi])
                roi && length(unique(unit)) > 1 &&
                    throw(ArgumentError("All channels must have the same unit."))
                bl != (0, 0) &&
                    _check_tuple(bl, (obj.epoch_time[1], obj.epoch_time[end]), "bl")
                init(obj.epoch_time)
            else
                iss = _study_compat(ref, sig)
                isempty(iss) || throw(
                    ArgumentError(
                        "Recording $(d.file[r]) is not compatible with $ref_file: $iss (see study_check()).",
                    ),
                )
            end
            _is_avg(obj) && nepochs(obj) == 1 &&
                throw(
                    ArgumentError(
                        "$(d.file[r]) contains only the average, no single epochs.",
                    ),
                )
            cs = if isnothing(condition)
                tbl = _epochs_table(obj)
                c = Base.filter(
                    !isempty, _conditions(_is_avg(obj) ? tbl[2:end, :] : tbl),
                )
                isempty(c) ? [""] : c
            else
                vcat(condition)
            end
            good = .!Vector{Bool}(obj.header.recording[:bad_channel][chi])
            for c in cs
                ep = _single_epochs(obj, c)
                isempty(ep) && continue
                x = obj.data[chi, :, ep]
                if bl != (0, 0)
                    idx = vsearch(bl[1], obj.epoch_time):vsearch(bl[2], obj.epoch_time)
                    x .-= mean(@view(x[:, idx, :]); dims = 2)
                end
                push!(get!(S, c, valtype(S)()), (x, good))
                c in cs_i || push!(cs_i, c)
            end
            next!(p)
        end
        for c in cs_i
            c in conds || push!(conds, c)
            # number of recordings in which the channel is good
            n_ok = sum(g for (_, g) in S[c])
            X = if roi
                a = [(g ./ max.(n_ok, 1)) ./ count(>(0), n_ok) for (_, g) in S[c]]
                any(>(0), n_ok) ?
                [[
                    dropdims(sum(x .* q; dims = 1); dims = 1)
                    for ((x, _), q) in zip(S[c], a) if any(>(0), q)
                ]] : [Matrix{Float64}[]]
            else
                [
                    [x[k, :, :] ./ n_ok[k] for (x, g) in S[c] if g[k]] for
                    k in eachindex(n_ok)
                ]
            end
            f(i, c, X, sum(size(x, 3) for (x, _) in S[c]))
        end
    end
    finish!(p)

    # conditions: as requested, otherwise in the order of their first appearance
    isnothing(condition) || (conds = [c for c in vcat(condition) if c in conds])
    isempty(conds) &&
        throw(ArgumentError("No epochs of the condition(s) $(repr(condition))."))
    return (
        conditions = conds,
        channels = roi ? [join(ref.labels, ", ")] : ref.labels,
        unit = roi ? unit[1:1] : unit,
    )
end

# design table of the included recordings (of the group `group`), the IDs of its subjects (or
# recordings, `sessions`) and their rows
function _study_subject_rows(
    study::NA.STUDY; group::Union{Nothing, String} = nothing, sessions::Bool = false,
)::Tuple{DataFrame, Vector{String}, Vector{Vector{Int64}}}
    d = study.design[study.design.include, :]
    DataFrames.nrow(d) == 0 && throw(ArgumentError("No recordings included."))
    if !isnothing(group)
        group in d.group || throw(
            ArgumentError(
                "No subjects of the group $(repr(group)) (groups: $(join(repr.(unique(d.group)), ", "))).",
            ),
        )
        d = d[d.group .== group, :]
    end
    sessions && return d, String.(d.subject), [[r] for r = 1:DataFrames.nrow(d)]
    subj = unique(String.(d.subject))
    return d, subj, [findall(==(s), d.subject) for s in subj]
end

"""
    study_avg_quality(study; <keyword arguments>)

Table of the data quality of the averaged responses (ERP, ERF) of a study: the standardized measurement error (SME; Luck et al. 2021) of the amplitudes and latencies, and the baseline noise, one row per subject, condition, channel and measure, e.g. to find subjects or channels with noisy data and to compare processing pipelines. See `avg_quality()` for the methods.

The single epochs are needed, so the recordings are loaded; the study measure `:avg` is not used.

# Arguments

- `study::NeuroAnalyzer.STUDY`
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `roi::Bool=false`: if `true`, the mean of the channels (region of interest, without the bad channels of the subject) is measured instead of each channel
- `condition::Union{Nothing, String, Vector{String}}=nothing`: condition(s) or bin(s) (see `get_epochs()`); `nothing`: the conditions of all recordings
- `measures::Union{Symbol, Vector{Symbol}}=:mean`: measure(s), see `avg_quality()`
- `t::Union{Nothing, Real, Tuple{Real, Real}}=nothing`: time window or time point (the nearest sample) in seconds; `nothing`: the whole epoch
- `peak::Symbol=:abs`, `neighbors::Int64=0`, `frac_peak::Real=0.5`, `frac_area::Real=0.5`: peak, local peak and fractional latencies, see `avg_measures()`
- `bl::Tuple{Real, Real}=(0, 0)`: baseline window in seconds; when not `(0, 0)` the mean of this window is subtracted from each epoch
- `sessions::Bool=false`: if `true`, one row per recording (session) instead of per subject
- `nboot::Int64=1000`: number of bootstrap averages
- `rng::AbstractRNG=Random.default_rng()`: random number generator of the bootstrap (e.g. `Random.Xoshiro(1)` for reproducible results)

# Returns

- `DataFrame`:
    - `subject`, `session` (`sessions = true`), `group`, `condition`
    - `n_epochs`: number of epochs of the subject (without the rejected ones)
    - `channel`: channel (`roi = true`: the channels)
    - `noise`, `measure`, `unit`, `value`, `sme`, `found`: baseline noise, measure, its value and error, see `avg_quality()`
    - covariates of the design table (`sessions = false`: the mean of a numeric covariate over the sessions of a subject; other covariates that differ between the sessions: `missing`)

# Notes

The averages of the recordings of one subject are averaged first (unless `sessions = true`), as by `study_avg_measures()`; the bootstrap draws the epochs of each recording separately. Channels marked as bad in a subject have no row.

# See also

`avg_quality()`, `study_avg_reliability()`, `study_avg_measures()`, `study_overview()`

# Examples

```julia
q = study_avg_quality(study; ch = ["Cz", "Pz"], t = (0.25, 0.6), bl = (-0.2, 0),
    measures = [:mean, :t_peak], peak = :pos)
```

# References

1. Luck SJ, Stewart AX, Simmons AM, Rhemtulla M. Standardized measurement error: A universal metric of data quality for averaged event-related potentials. Psychophysiology. 2021;58(6):e13793.
"""
function study_avg_quality(
    study::NA.STUDY;
    ch::Union{String, Vector{String}, Regex},
    roi::Bool = false,
    condition::Union{Nothing, String, Vector{String}} = nothing,
    measures::Union{Symbol, Vector{Symbol}} = :mean,
    t::Union{Nothing, Real, Tuple{Real, Real}} = nothing,
    peak::Symbol = :abs,
    neighbors::Int64 = 0,
    frac_peak::Real = 0.5,
    frac_area::Real = 0.5,
    bl::Tuple{Real, Real} = (0, 0),
    sessions::Bool = false,
    nboot::Int64 = 1000,
    rng::AbstractRNG = Random.default_rng(),
)::DataFrame
    # validate
    measures = _quality_measures(measures)
    nboot >= 2 || throw(ArgumentError("nboot must be ≥ 2."))
    d, _, rows = _study_subject_rows(study; sessions)

    # (subject, condition, channel, n, noise, measurement error)
    res = Vector{Tuple{Int64, String, Int64, Int64, Float64, NamedTuple}}()
    w, n_idx = (;), 1:0
    function init(et)
        w = _avg_window(
            et, something(t, (et[1], et[end])); peak, neighbors, frac_peak, frac_area,
        )
        return n_idx = _noise_window(et, bl)
    end
    nb = all(in(_LINEAR_MEASURES), measures) ? 0 : nboot
    info = _study_single_epochs(init, study, d, rows; ch, roi, condition, bl) do i, c, X, n
        good = findall(!isempty, X)
        isempty(good) && return nothing
        # the same epochs are drawn in all channels with the same recordings
        W = Dict(
            k => _boot_weights(k, nb, rng) for k in unique([size.(x, 2) for x in X[good]])
        )
        r = Vector{NamedTuple}(undef, length(good))
        noise = zeros(length(good))
        win, idx = w, n_idx
        _blas_serial() do
            Threads.@threads for j in collect(eachindex(good))
                x = X[good[j]]
                r[j] = _measurement_error(x, W[size.(x, 2)], win, measures)
                noise[j] = _baseline_noise(x, idx)
            end
        end
        for (j, k) in enumerate(good)
            push!(res, (i, c, k, n, noise[j], r[j]))
        end
        return nothing
    end
    isempty(res) && throw(ArgumentError("No data of the selected channels."))

    # the same order as in study_avg_measures(): conditions, subjects, channels
    sort!(res; by = x -> (findfirst(==(x[2]), info.conditions), x[1], x[3]))
    cov = setdiff(propertynames(d), [:subject, :session, :group, :file, :include])
    cols = sessions ? [:subject, :session, :group] : [:subject, :group]
    df = DataFrame()
    for (i, c, k, n, noise, r) in res, (m, name) in enumerate(measures)
        x = Dict{Symbol, Any}(
            col => _study_subject_value(d[rows[i], col]) for col in vcat(cols, cov)
        )
        x[:condition] = c
        x[:n_epochs] = n
        x[:channel] = info.channels[k]
        x[:noise] = noise
        x[:measure] = name
        x[:unit] = _measure_unit(name, info.unit[k])
        x[:value], x[:sme], x[:found] = r.value[m], r.sme[m], r.found[m]
        push!(df, x; cols = :union, promote = true)
    end
    DataFrames.select!(
        df,
        vcat(
            cols,
            [
                :condition,
                :n_epochs,
                :channel,
                :noise,
                :measure,
                :unit,
                :value,
                :sme,
                :found,
            ],
            cov,
        ),
    )

    return df
end

# weights of the epochs in the averages of the first and of the second half of the epochs
# (`split`: `:random`, `nsplit` splits, or `:odd_even`), one matrix per recording each; `n`:
# numbers of epochs of the recordings (≥ 2)
function _half_weights(
    n::Vector{Int64}, split::Symbol, nsplit::Int64, rng::AbstractRNG,
)::NTuple{2, Vector{Matrix{Float64}}}
    W1, W2 = Matrix{Float64}[], Matrix{Float64}[]
    for k in n
        h = split === :random ? k ÷ 2 : (k + 1) ÷ 2
        w1 = zeros(k, nsplit)
        for i = 1:nsplit
            w1[split === :random ? randperm(rng, k)[1:h] : (1:2:k), i] .= 1 / h
        end
        push!(W1, w1)
        push!(W2, (w1 .== 0) ./ (k - h))
    end
    return W1, W2
end

"""
    study_avg_reliability(study; <keyword arguments>)

Reliability of the amplitudes and latencies of the averaged responses (ERP, ERF) of a study, i.e. how well they distinguish the subjects: the proportion of their variance between subjects that is not a measurement error (0–1). It is estimated in two ways, for each condition, channel and measure:

- **split-half reliability**: the epochs of each subject are divided into two halves, each half is averaged and measured, and the values of the halves are correlated across subjects. The correlation is corrected for the number of epochs, which is two times larger in the whole average (Spearman-Brown formula, `2r / (1 + r)`)
- from the **standardized measurement error** (SME, see `avg_quality()`): `1 - mean(sme²) / var(value)` (Luck et al. 2021)

The single epochs are needed, so the recordings are loaded; the study measure `:avg` is not used.

# Arguments

- `study::NeuroAnalyzer.STUDY`
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `roi::Bool=false`: if `true`, the mean of the channels (region of interest, without the bad channels of the subject) is measured instead of each channel
- `condition::Union{Nothing, String, Vector{String}}=nothing`: condition(s) or bin(s) (see `get_epochs()`); `nothing`: the conditions of all recordings
- `group::Union{Nothing, String}=nothing`: subjects of one group; `nothing`: all subjects
- `measures::Union{Symbol, Vector{Symbol}}=:mean`: measure(s), see `avg_quality()`
- `t::Union{Nothing, Real, Tuple{Real, Real}}=nothing`: time window or time point (the nearest sample) in seconds; `nothing`: the whole epoch
- `peak::Symbol=:abs`, `neighbors::Int64=0`, `frac_peak::Real=0.5`, `frac_area::Real=0.5`: peak, local peak and fractional latencies, see `avg_measures()`
- `bl::Tuple{Real, Real}=(0, 0)`: baseline window in seconds; when not `(0, 0)` the mean of this window is subtracted from each epoch
- `split::Symbol=:random`: halves of the epochs:
    - `:random` - `nsplit` random divisions, their correlations are averaged
    - `:odd_even` - odd and even epochs (one division; both halves contain epochs of the whole recording)
- `nsplit::Int64=1000`: number of random divisions
- `nboot::Int64=1000`: number of bootstrap averages for the SME of peaks and latencies
- `rng::AbstractRNG=Random.default_rng()`: random number generator of the divisions and of the bootstrap (e.g. `Random.Xoshiro(1)` for reproducible results)

# Returns

- `DataFrame`: one row per condition, channel and measure:
    - `condition`, `channel` (`roi = true`: the channels)
    - `measure`, `unit`: name of the measure, unit of `mean`, `sd` and `sme`
    - `n`: number of subjects in which the measure was found
    - `mean`, `sd`: mean and standard deviation of the measure across subjects
    - `sme`: root mean square of the SME of the subjects
    - `r`: correlation of the halves (mean of the random divisions)
    - `reliability`: split-half reliability, `r` with the Spearman-Brown correction
    - `reliability_sme`: reliability calculated from the SME

# Notes

The reliability depends on the differences between the subjects: with the same measurement error it is higher in a heterogeneous group. It is not a property of the data quality alone (see `study_avg_quality()`), and the subjects of several groups should be tested together only if the groups are also analyzed together. A low reliability limits the correlations with other variables; it does not exclude a large difference between conditions.

With few subjects (< 30) both estimates are imprecise. Both may be negative, which means that no reliable differences between the subjects were found.

The averages of the recordings of one subject are averaged first; the epochs of each recording are divided separately. Subjects in which the channel is bad or that have fewer than 2 epochs of the condition in a recording are left out.

# See also

`avg_quality()`, `study_avg_quality()`, `study_avg_measures()`

# Examples

```julia
study_avg_reliability(study; ch = "Pz", t = (0.25, 0.6), bl = (-0.2, 0),
    measures = [:mean, :peak, :t_peak], peak = :pos)
```

# References

1. Luck SJ, Stewart AX, Simmons AM, Rhemtulla M. Standardized measurement error: A universal metric of data quality for averaged event-related potentials. Psychophysiology. 2021;58(6):e13793.
2. Parsons S, Kruijt AW, Fox E. Psychological science needs a standard practice of reporting the reliability of cognitive-behavioral measurements. Advances in Methods and Practices in Psychological Science. 2019;2(4):378-395.
"""
function study_avg_reliability(
    study::NA.STUDY;
    ch::Union{String, Vector{String}, Regex},
    roi::Bool = false,
    condition::Union{Nothing, String, Vector{String}} = nothing,
    group::Union{Nothing, String} = nothing,
    measures::Union{Symbol, Vector{Symbol}} = :mean,
    t::Union{Nothing, Real, Tuple{Real, Real}} = nothing,
    peak::Symbol = :abs,
    neighbors::Int64 = 0,
    frac_peak::Real = 0.5,
    frac_area::Real = 0.5,
    bl::Tuple{Real, Real} = (0, 0),
    split::Symbol = :random,
    nsplit::Int64 = 1000,
    nboot::Int64 = 1000,
    rng::AbstractRNG = Random.default_rng(),
)::DataFrame
    # validate
    measures = _quality_measures(measures)
    _check_var(split, [:random, :odd_even], "split")
    nsplit >= 1 || throw(ArgumentError("nsplit must be ≥ 1."))
    nboot >= 2 || throw(ArgumentError("nboot must be ≥ 2."))
    split === :random || (nsplit = 1)
    d, _, rows = _study_subject_rows(study; group)
    length(rows) >= 3 || throw(ArgumentError("At least 3 subjects are needed."))

    # (condition, channel) => per subject: measurement error, values of the halves
    # (measure × split)
    res = Dict{
        Tuple{String, Int64},
        Vector{Tuple{NamedTuple, Matrix{Float64}, Matrix{Float64}}},
    }()
    w = (;)
    init(et) =
        w = _avg_window(
            et, something(t, (et[1], et[end])); peak, neighbors, frac_peak, frac_area,
        )
    nb = all(in(_LINEAR_MEASURES), measures) ? 0 : nboot
    left_out = 0
    info = _study_single_epochs(init, study, d, rows; ch, roi, condition, bl) do i, c, X, n
        good = findall(!isempty, X)
        k_ok = [k for k in good if all(x -> size(x, 2) >= 2, X[k])]
        isempty(k_ok) && !isempty(good) && (left_out += 1)
        isempty(k_ok) && return nothing
        # the same epochs in all channels with the same recordings
        W = Dict(
            k => (
                _boot_weights(k, nb, rng), _half_weights(k, split, nsplit, rng)...,
            ) for k in unique([size.(x, 2) for x in X[k_ok]])
        )
        r = Vector{Tuple{NamedTuple, Matrix{Float64}, Matrix{Float64}}}(
            undef, length(k_ok),
        )
        win = w
        _blas_serial() do
            Threads.@threads for j in collect(eachindex(k_ok))
                x = X[k_ok[j]]
                wb, w1, w2 = W[size.(x, 2)]
                r[j] = (
                    _measurement_error(x, wb, win, measures),
                    _weighted_measures(x, w1, win, measures),
                    _weighted_measures(x, w2, win, measures),
                )
            end
        end
        for (j, k) in enumerate(k_ok)
            push!(get!(res, (c, k), valtype(res)()), r[j])
        end
        return nothing
    end
    left_out > 0 && _warn(
        "$left_out subject × condition combination(s) with fewer than 2 epochs in a recording left out.",
    )

    df = DataFrame()
    for c in info.conditions,
        k in eachindex(info.channels),
        (m, name) in enumerate(measures)

        s = get(res, (c, k), nothing)
        isnothing(s) && continue
        v = [x[1].value[m] for x in s]
        e = [x[1].sme[m] for x in s]
        ok = isfinite.(v) .&& isfinite.(e)
        n = count(ok)
        sd = n > 1 ? std(v[ok]) : NaN
        sme = n > 0 ? sqrt(mean(abs2, e[ok])) : NaN
        # correlation of the halves in each split, of the subjects in which both were measured
        r = Float64[]
        for q = 1:nsplit
            a = [x[2][m, q] for x in s]
            b = [x[3][m, q] for x in s]
            f = isfinite.(a) .&& isfinite.(b)
            count(f) >= 3 || continue
            z = cor(a[f], b[f])
            isfinite(z) && push!(r, z)
        end
        r_m = isempty(r) ? NaN : mean(r)
        push!(
            df,
            (
                condition = c, channel = info.channels[k], measure = name,
                unit = _measure_unit(name, info.unit[k]), n = n,
                mean = n > 0 ? mean(v[ok]) : NaN, sd = sd, sme = sme, r = r_m,
                reliability = 2 * r_m / (1 + r_m),
                reliability_sme = n >= 3 ? 1 - sme^2 / sd^2 : NaN,
            ),
        )
    end
    DataFrames.nrow(df) == 0 && throw(ArgumentError("No data of the selected channels."))

    return df
end
