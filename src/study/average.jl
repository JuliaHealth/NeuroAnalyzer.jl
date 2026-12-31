export study_averages
export study_avg
export study_values

"""
    study_averages(study, kind; <keyword arguments>)

Grand average of a study measure (see `study_measure!()`) over subjects, for each level of the design factor(s) `by` (e.g. group) and each condition. The recordings of one subject (e.g. sessions, if `:session` is not in `by`) are averaged first, so each subject counts once. Bad channels (`NaN`) are left out, so the number of subjects may differ between channels.

# Arguments

- `study::NeuroAnalyzer.STUDY`
- `kind::Symbol`: measure (`:avg`, `:psd`, `:tf`, `:itpc`, `:erds` or the name of an `:fc` or `:cor` measure)
- `by::Union{Symbol, Vector{Symbol}}=:group`: design column(s) defining the levels, e.g. `:group`, `[:group, :session]`; `Symbol[]`: all subjects together
- `condition::Union{Nothing, String, Vector{String}}=nothing`: condition(s); `nothing`: all conditions of the measure
- `db::Bool=true`: for `:psd` and `:tf`, convert the power of each subject to dB before averaging
- `weighted::Bool=false`: if `true`, weight the subjects by the number of their epochs, see Notes

# Returns

Named tuple:

- `kind::Symbol`, `measure::Symbol`: the measure (`kind`, or the name of an `:fc` or `:cor` measure)
- `levels::DataFrame`: one row per level: the `by` columns, `condition`, `n` (number of subjects) and `n_epochs` (number of their epochs)
- `data::Array{Float64}`: mean over subjects, shape (level, channel, time or frequency) or (level, channel, frequency, time) for `:tf`, `:itpc` and `:erds`
- `sd::Array{Float64}`: standard deviation over subjects (same shape; with `weighted = true`, weighted)
- `n::Matrix{Int64}`: number of subjects, shape (level, channel)
- `labels::Vector{String}`: channel labels
- `unit::Vector{String}`: channel units
- `t::Vector{Float64}`: time points in seconds (`:avg`, `:tf`, `:itpc`, `:erds`)
- `f::Vector{Float64}`: frequencies in Hz (`:psd`, `:tf`, `:itpc`, `:erds`)
- `db::Bool`: powers in dB
- `weighted::Bool`: subjects weighted by the number of their epochs
- for `:fc` and `:cor`: `fun`, `channels`, `pairs`, `layout` (see `study_measure!()`); `labels` are the labels of the channel pairs; see `fc_matrix()`

# Notes

By default each subject has the same weight. With `weighted = true` the weight is the number of epochs (`n_epochs` of the measure; of averaged recordings: the number of averaged epochs), also of the recordings of one subject: the grand average of `:avg` is the average of the epochs of all subjects taken together. Subjects with few epochs, whose averages are noisier, contribute less, but the result represents the epochs rather than the subjects, e.g. it is dominated by subjects with many epochs. The statistics (`study_stats()`) and the plots of the groups (e.g. `plot_study_avg()`) are not weighted.

The averages can be plotted with the plots of arrays, e.g. `plot_psd(f, data[1, :, :]; clabels = labels)`; for ERPs `study_avg()` returns a NEURO object for `plot_avg()` and `plot_topo()`.

# See also

`study_avg()`, `study_values()`, `study_stats()`

# Examples

```julia
study_measure!(study, :avg; ch = "eeg", bl = (-0.2, 0))
a = study_averages(study, :avg; by = :group)
# weighted by the number of epochs
a = study_averages(study, :avg; by = :group, weighted = true)
```
"""
function study_averages(
    study::NA.STUDY,
    kind::Symbol;
    by::Union{Symbol, Vector{Symbol}} = :group,
    condition::Union{Nothing, String, Vector{String}} = nothing,
    db::Bool = true,
    weighted::Bool = false,
)::NamedTuple
    measure = _study_kind(kind)
    m = _study_measure(study, measure)
    kind = m.kind
    by = by isa Symbol ? [by] : by
    for b in by
        b in propertynames(study.design) ||
            throw(ArgumentError("Design table has no column $b."))
    end
    d, idx = _study_measure_rows(study, m)
    ci = _study_conditions(m, condition)
    X = selectdim(m.data, 1, idx)
    db = db && kind in (:psd, :tf)
    if db
        X = map(x -> x > 0 ? 10 * log10(x) : NaN, X)
    end

    weighted && _study_check_weights(m)

    # levels: combinations of the `by` columns (in order of appearance) and conditions
    lv = isempty(by) ? DataFrame() : unique(d[!, by])
    nlv = max(1, DataFrames.nrow(lv))
    sz = size(m.data)[3:end]
    data = fill(NaN, nlv * length(ci), sz...)
    sd = fill(NaN, nlv * length(ci), sz...)
    n = zeros(Int64, nlv * length(ci), sz[1])
    levels = DataFrame()
    row = 0
    for l = 1:nlv
        sel =
            isempty(by) ? trues(DataFrames.nrow(d)) :
            [all(d[r, b] == lv[l, b] for b in by) for r = 1:DataFrames.nrow(d)]
        for c in ci
            row += 1
            ne = m.n_epochs[idx, c]
            mu, s, nn = if weighted
                _nanstats(
                    _study_subject_wavg(selectdim(X, 2, c), d, sel, :session in by, ne)...,
                )
            else
                _nanstats(_study_subject_avg(selectdim(X, 2, c), d, sel, :session in by))
            end
            selectdim(data, 1, row) .= mu
            selectdim(sd, 1, row) .= s
            n[row, :] = nn[:, ntuple(_ -> 1, ndims(nn) - 1)...]
            r = isempty(by) ? DataFrame() : DataFrame(lv[l:l, :])
            r[!, :condition] = [m.conditions[c]]
            r[!, :n] = [maximum(n[row, :])]
            r[!, :n_epochs] = [sum(ne[sel])]
            levels = vcat(levels, r)
        end
    end

    r = (
        kind = kind,
        measure = measure,
        levels = levels,
        data = data,
        sd = sd,
        n = n,
        labels = m.labels,
        unit = m.unit,
        t = m.t,
        f = m.f,
        db = db,
        weighted = weighted,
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
    study_avg(study; <keyword arguments>)

Grand average ERP (ERF for MEG) of a study as a NEURO object, e.g. for `plot_avg()` and `plot_topo()`: epoch 1 is the grand average over subjects, the following epochs are the averages of the subjects (as `average_epochs()`). `study_averages()` returns the averages of any measure as arrays. Requires the `:avg` measure (see `study_measure!()`).

The header and channel locations are those of the first recording. Channels marked as bad in a subject are left out of the grand average; in the epoch of that subject they are replaced by the grand average.

# Arguments

- `study::NeuroAnalyzer.STUDY`
- `condition::Union{Nothing, String}=nothing`: condition; may be omitted if the measure has one condition
- `group::Union{Nothing, String}=nothing`: group of subjects; `nothing`: all subjects
- `weighted::Bool=false`: if `true`, weight the subjects by the number of their epochs, see Notes

# Returns

- `NeuroAnalyzer.NEURO`

# Notes

By default each subject has the same weight. With `weighted = true` the grand average is weighted by the number of epochs of the subjects (see `study_averages()`). Only epoch 1 is weighted: what is calculated from the averages of the subjects (epochs 2:end), e.g. the standard error of `avg_measures()` and the mean with its 95% CI of `plot_avg()`, is not.

# See also

`study_averages()`, `study_values()`, `study_stats()`, `plot_study_avg()`
"""
function study_avg(
    study::NA.STUDY;
    condition::Union{Nothing, String} = nothing,
    group::Union{Nothing, String} = nothing,
    weighted::Bool = false,
)::NA.NEURO
    m = _study_measure(study, :avg)
    if isnothing(condition)
        length(m.conditions) == 1 || throw(
            ArgumentError(
                "condition must be given (conditions: $(join(repr.(m.conditions), ", "))).",
            ),
        )
        condition = m.conditions[1]
    end
    c = only(_study_conditions(m, condition))
    d, idx = _study_measure_rows(study, m)
    sel = isnothing(group) ? trues(DataFrames.nrow(d)) : d.group .== group
    any(sel) || throw(ArgumentError("No recordings of group $(repr(group))."))
    X = selectdim(selectdim(m.data, 1, idx), 2, c)
    if weighted
        _study_check_weights(m)
        S, W = _study_subject_wavg(X, d, sel, false, m.n_epochs[idx, c])
    else
        S = _study_subject_avg(X, d, sel, false)
    end
    subj = unique(d.subject[sel])
    # subjects without epochs of the condition
    has = [!all(isnan, selectdim(S, 1, k)) for k in axes(S, 1)]
    any(has) || throw(ArgumentError("No epochs of condition $(repr(condition))."))
    S = S[has, :, :]
    subj = subj[has]
    ga, _, _ = weighted ? _nanstats(S, W[has, :, :]) : _nanstats(S)
    any(isnan, ga) && _warn("Channels bad in all subjects are NaN.")
    # bad channels of a subject: the grand average
    for k in axes(S, 1)
        v = @view S[k, :, :]
        v[isnan.(v)] .= ga[isnan.(v)]
    end

    # header of the first recording of the selected subjects
    obj = _silent(() -> load_neuro(_study_path(study, d.file[findfirst(sel)])))
    _silent(() -> keep_channel!(obj; ch = m.labels))
    labels(obj) == m.labels || _silent(() -> reorder_channels!(obj; order = m.labels))
    obj.data = cat(reshape(ga, size(ga)..., 1), permutedims(S, (2, 3, 1)); dims = 3)
    obj.time_pts, _ = _get_t(obj)
    obj.epoch_time = copy(m.t)
    obj.markers = obj.markers[1:0, :]
    obj.epochs = DataFrame(
        :condition => fill(condition, size(obj.data, 3)),
        :source    => ["grand average"; subj],
        :reject    => falses(size(obj.data, 3)),
        :onset     => fill(NaN, size(obj.data, 3)),
    )
    obj.header.recording[:data_type] = "avg"
    # (the average of the subjects)
    obj.header.recording[:nave] = length(subj)
    obj.header.recording[:bad_channel] = falses(nchannels(obj))
    haskey(obj.header.recording, :impedance) &&
        (obj.header.recording[:impedance] = fill(NaN, nchannels(obj)))
    obj.header.recording[:file_name] = ""
    obj.history = [
        "study_avg(study; condition = $(repr(condition)), group = $(repr(group)), weighted = $weighted) # $(length(subj)) subjects" *
        (isempty(study.name) ? "" : ", study $(study.name)"),
    ]

    return obj
end

"""
    study_values(study, kind; <keyword arguments>)

Subject-level values of a study measure: the mean of the measure over a region of channels × time points and/or frequencies (a time window, a frequency band, or the points of a cluster of `study_stats()`), one value per subject and condition. For plots (`plot_study_values()`, `plot_study_covariate()`) and for statistics in other software (e.g. mixed models with covariates).

The recordings of one subject are averaged first (unless `sessions = true`), as in `study_averages()` and `study_stats()`; bad channels (`NaN`) are left out of the mean.

# Arguments

- `study::NeuroAnalyzer.STUDY`
- `kind::Symbol`: measure (`:avg`, `:psd`, `:tf`, `:itpc`, `:erds` or the name of an `:fc` or `:cor` measure)
- `ch::Union{Nothing, String, Vector{String}}=nothing`: channel(s), for `:fc` and `:cor` channel pair(s) (e.g. `"Fp1 – Fp2"`, see `labels` of the measure); `nothing`: all channels (pairs)
- `tlim::Union{Nothing, Tuple{Real, Real}}=nothing`: time window in seconds (`:avg`, `:tf`, `:itpc`, `:erds`, `:fc`, `:cor` with time points; lags for `:xcor`, `:xcov`, `:acor`, `:acov`); `nothing`: the whole epoch (all lags)
- `flim::Union{Nothing, Tuple{Real, Real}}=nothing`: frequency band in Hz (`:psd`, `:tf`, `:itpc`, `:erds`, `:fc` with frequencies); `nothing`: all frequencies
- `stats::Union{Nothing, NamedTuple}=nothing`: result of `study_stats()` for the same measure: the mean over the points of a cluster (`correction = :cluster`, see `cluster`) or over the significant points (`mask`, other corrections), instead of `ch`, `tlim` and `flim`
- `cluster::Union{Nothing, Int64}=nothing`: cluster ID (see `cluster_summary()`); `nothing`: the cluster with the smallest p-value
- `condition::Union{Nothing, String, Vector{String}}=nothing`: condition(s); `nothing`: all conditions of the measure
- `db::Bool=true`: for `:psd` and `:tf`, convert the power of each subject to dB before averaging
- `sessions::Bool=false`: if `true`, one row per recording (session) instead of per subject

# Returns

- `DataFrame`: one row per subject (or recording) and condition with data at the selected points:
    - `subject`, `session` (`sessions = true`), `group`, `condition`
    - `value`: mean of the measure (in dB for `db = true`)
    - `n_points`: number of averaged points (bad channels are left out)
    - covariates of the design table (`sessions = false`: the mean of a numeric covariate over the sessions of a subject; other covariates that differ between the sessions: `missing`)

# See also

`study_averages()`, `study_avg()`, `study_avg_measures()`, `study_stats()`, `plot_study_values()`

# Examples

```julia
# mean amplitude of each subject at Pz, 300-500 ms
v = study_values(study, :avg; ch = "Pz", tlim = (0.3, 0.5))
```
"""
function study_values(
    study::NA.STUDY,
    kind::Symbol;
    ch::Union{Nothing, String, Vector{String}} = nothing,
    tlim::Union{Nothing, Tuple{Real, Real}} = nothing,
    flim::Union{Nothing, Tuple{Real, Real}} = nothing,
    stats::Union{Nothing, NamedTuple} = nothing,
    cluster::Union{Nothing, Int64} = nothing,
    condition::Union{Nothing, String, Vector{String}} = nothing,
    db::Bool = true,
    sessions::Bool = false,
)::DataFrame
    return _study_values(
        study,
        kind;
        ch,
        tlim,
        flim,
        stats,
        cluster,
        condition,
        db,
        sessions,
    ).df
end

# subject-level values (see study_values()), the unit of the values and a description of
# the averaged points
function _study_values(
    study::NA.STUDY,
    kind::Symbol;
    ch::Union{Nothing, String, Vector{String}},
    tlim::Union{Nothing, Tuple{Real, Real}},
    flim::Union{Nothing, Tuple{Real, Real}},
    stats::Union{Nothing, NamedTuple},
    cluster::Union{Nothing, Int64},
    condition::Union{Nothing, String, Vector{String}},
    db::Bool,
    sessions::Bool,
)
    measure = _study_kind(kind)
    m = _study_measure(study, measure)
    kind = m.kind
    d, idx = _study_measure_rows(study, m)
    ci = _study_conditions(m, condition)
    M, desc = _study_value_mask(m, measure; ch, tlim, flim, stats, cluster)
    X = selectdim(m.data, 1, idx)
    db = db && kind in (:psd, :tf)
    db && (X = map(x -> x > 0 ? 10 * log10(x) : NaN, X))

    # rows of the design table of each subject (or recording)
    subj = unique(d.subject)
    groups =
        sessions ? [[r] for r = 1:DataFrames.nrow(d)] :
        [findall(==(s), d.subject) for s in subj]
    cov = setdiff(propertynames(d), [:subject, :session, :group, :file, :include])
    cols = sessions ? [:subject, :session, :group] : [:subject, :group]
    df = DataFrame()
    for c in ci
        S = _study_subject_avg(selectdim(X, 2, c), d, trues(DataFrames.nrow(d)), sessions)
        for (k, rr) in enumerate(groups)
            v = Base.filter(!isnan, selectdim(S, 1, k)[M])
            isempty(v) && continue
            r = Dict{Symbol, Any}(
                col => _study_subject_value(d[rr, col]) for col in vcat(cols, cov)
            )
            r[:condition] = m.conditions[c]
            r[:value] = mean(v)
            r[:n_points] = length(v)
            push!(df, r; cols = :union, promote = true)
        end
    end
    DataFrames.nrow(df) == 0 && throw(ArgumentError("No data at the selected points."))
    DataFrames.select!(df, vcat(cols, [:condition, :value, :n_points], cov))
    unit = join(unique(m.unit[vec(any(M; dims = 2:ndims(M)))]), ", ")

    return (df = df, unit = unit, desc = desc, db = db, kind = kind, m = m)
end

# a value of the subject in the design table: the value if it is the same in all recordings of the
# subject, the mean of numeric values, otherwise missing
function _study_subject_value(v::AbstractVector)
    u = unique(v)
    length(u) == 1 && return u[1]
    all(x -> x isa Real, v) && return mean(v)
    return missing
end

# points of the measure (channel × points) averaged by study_values() and their description
# (`measure`: kind, or the name of an :fc or :cor measure)
function _study_value_mask(
    m, measure::Symbol;
    ch::Union{Nothing, String, Vector{String}},
    tlim::Union{Nothing, Tuple{Real, Real}},
    flim::Union{Nothing, Tuple{Real, Real}},
    stats::Union{Nothing, NamedTuple},
    cluster::Union{Nothing, Int64},
)
    kind = m.kind
    sz = size(m.data)[3:end]
    if !isnothing(stats)
        (isnothing(ch) && isnothing(tlim) && isnothing(flim)) ||
            throw(ArgumentError("ch, tlim and flim are not used with stats."))
        (
            haskey(stats, :kind) && get(stats, :measure, stats.kind) === measure &&
            haskey(stats, :mask)
        ) ||
            throw(ArgumentError("stats must be a result of study_stats() for :$measure."))
        (size(stats.mask) == sz && stats.labels == m.labels) || throw(
            ArgumentError(
                "stats and the :$measure measure have different channels or points.",
            ),
        )
        if stats.correction === :cluster
            ids = stats.clusters.id
            isempty(ids) && throw(ArgumentError("stats has no clusters."))
            id = isnothing(cluster) ? ids[argmin(stats.clusters.p)] : cluster
            id in ids || throw(
                ArgumentError("Cluster $id not found (clusters: $(join(ids, ", ")))."),
            )
            M = BitArray(stats.cluster_id .== id)
            p = stats.clusters.p[findfirst(==(id), ids)]
            desc =
                "cluster $id (p " * (p < 0.001 ? "< 0.001" : "= $(round(p; digits = 3))") *
                ")"
        else
            isnothing(cluster) ||
                throw(ArgumentError("cluster requires stats with correction = :cluster."))
            M = BitArray(stats.mask)
            any(M) || throw(ArgumentError("stats has no significant points."))
            desc = "significant points"
        end
        return M, desc
    end
    isnothing(cluster) || throw(ArgumentError("cluster requires stats."))
    kind === :psd && !isnothing(tlim) && throw(ArgumentError("tlim is not used with :psd."))
    kind === :avg && !isnothing(flim) && throw(ArgumentError("flim is not used with :avg."))
    kind in _STUDY_PAIR_KINDS && isempty(m.f) && !isnothing(flim) &&
        throw(ArgumentError("flim is not used: :$measure has no frequencies."))
    kind in _STUDY_PAIR_KINDS && isempty(m.t) && !isnothing(tlim) &&
        throw(ArgumentError("tlim is not used: :$measure has no time points."))
    chs = isnothing(ch) ? m.labels : ch isa String ? [ch] : ch
    isempty(chs) && throw(ArgumentError("No channels selected."))
    chi = indexin(chs, m.labels)
    any(isnothing, chi) && throw(
        ArgumentError(
            (
                kind in _STUDY_PAIR_KINDS && m.layout !== :chan ? "Channel pairs" :
                "Channels"
            ) *
            " not in measure :$measure: $(join(chs[isnothing.(chi)], ", ")).",
        ),
    )
    function _sel(x, lim, name)
        isnothing(lim) && return trues(length(x))
        lim[1] <= lim[2] || throw(ArgumentError("$name[1] must be ≤ $name[2]."))
        s = (x .>= lim[1]) .& (x .<= lim[2])
        any(s) || throw(ArgumentError("$name contains no points of the measure."))
        return s
    end
    chm = falses(sz[1])
    chm[Int64.(chi)] .= true
    if kind in _STUDY_PAIR_KINDS
        M = if !isempty(m.f) && !isempty(m.t)
            chm .& reshape(_sel(m.f, flim, "flim"), 1, :, 1) .&
            reshape(_sel(m.t, tlim, "tlim"), 1, 1, :)
        elseif !isempty(m.t)
            chm .& reshape(_sel(m.t, tlim, "tlim"), 1, :)
        elseif !isempty(m.f)
            chm .& reshape(_sel(m.f, flim, "flim"), 1, :)
        else
            reshape(chm, :, 1)
        end
    elseif kind === :avg
        M = chm .& reshape(_sel(m.t, tlim, "tlim"), 1, :)
    elseif kind === :psd
        M = chm .& reshape(_sel(m.f, flim, "flim"), 1, :)
    else
        M =
            chm .& reshape(_sel(m.f, flim, "flim"), 1, :, 1) .&
            reshape(_sel(m.t, tlim, "tlim"), 1, 1, :)
    end
    _r(x) = round(x; digits = 3)
    what = kind in _STUDY_PAIR_KINDS && m.layout !== :chan ? "channel pairs" : "channels"
    desc =
        isnothing(ch) ? "all $what" :
        length(chs) == 1 ? chs[1] : "mean of $(length(chs)) $what"
    isnothing(flim) || (desc *= ", $(_r(flim[1]))–$(_r(flim[2])) Hz")
    isnothing(tlim) || (desc *= ", $(_r(tlim[1]))–$(_r(tlim[2])) s")
    return BitArray(M), desc
end

# design rows of the included recordings and their rows in the measure
function _study_measure_rows(study::NA.STUDY, m)
    d = study.design[study.design.include, :]
    idx = indexin(d.file, m.files)
    any(isnothing, idx) && throw(
        ArgumentError(
            "Recordings not in measure :$(m.kind): $(join(d.file[isnothing.(idx)], ", ")); run study_measure!() to update it.",
        ),
    )
    return d, Int64.(idx)
end

# condition numbers in the measure
function _study_conditions(m, condition)::Vector{Int64}
    isnothing(condition) && return collect(eachindex(m.conditions))
    cs = condition isa String ? [condition] : condition
    ci = indexin(cs, m.conditions)
    any(isnothing, ci) && throw(
        ArgumentError(
            "Conditions not in measure :$(m.kind): $(join(repr.(cs[isnothing.(ci)]), ", ")) (conditions: $(join(repr.(m.conditions), ", "))).",
        ),
    )
    return Int64.(ci)
end

# averages of the subjects of the selected recordings (the recordings of one subject are
# averaged, unless `sessions`), shape (subject, values...)
function _study_subject_avg(
    X::AbstractArray, d::DataFrame, sel::AbstractVector{Bool}, sessions::Bool,
)::Array{Float64}
    rows = findall(sel)
    keys_ =
        sessions ? collect(eachindex(rows)) :
        indexin(d.subject[rows], unique(d.subject[rows]))
    nk = maximum(keys_)
    S = fill(NaN, nk, size(X)[2:end]...)
    for k = 1:nk
        rr = rows[keys_ .== k]
        mu, _, _ = _nanstats(selectdim(X, 1, rr))
        selectdim(S, 1, k) .= mu
    end
    return S
end

# as _study_subject_avg(), the recordings of one subject weighted by their numbers of epochs `n`
# (one per row of `d`); the averages and their weights (numbers of epochs without the
# recordings in which the channel is bad), both of shape (subject, values...)
function _study_subject_wavg(
    X::AbstractArray, d::DataFrame, sel::AbstractVector{Bool}, sessions::Bool,
    n::AbstractVector{<:Integer},
)::Tuple{Array{Float64}, Array{Float64}}
    rows = findall(sel)
    keys_ =
        sessions ? collect(eachindex(rows)) :
        indexin(d.subject[rows], unique(d.subject[rows]))
    S = fill(NaN, maximum(keys_), size(X)[2:end]...)
    W = zeros(size(S))
    for k in axes(S, 1)
        rr = rows[keys_ .== k]
        x = collect(Float64, selectdim(X, 1, rr))
        w = n[rr] .* .!isnan.(x)
        sw = sum(w; dims = 1)
        mu = sum(w .* ifelse.(isnan.(x), 0.0, x); dims = 1) ./ sw
        selectdim(S, 1, k) .= dropdims(mu; dims = 1)
        selectdim(W, 1, k) .= dropdims(sw; dims = 1)
    end
    return S, W
end

# the numbers of epochs can be the weights: they are known for all recordings
function _study_check_weights(m)::Nothing
    m.data_type == "avg" && any(==(1), m.n_epochs) &&
        _warn(
            "Averages with an unknown number of averaged epochs have the weight of 1 epoch.",
        )
    return nothing
end

# weighted mean and standard deviation (unbiased for equal variances) and number of non-NaN
# values along dimension 1; weights `W`: the same shape as `X`
function _nanstats(X::AbstractArray, W::AbstractArray)
    ok = .!isnan.(X)
    x = ifelse.(ok, X, 0.0)
    w = ok .* W
    v1 = sum(w; dims = 1)
    mu = sum(w .* x; dims = 1) ./ v1
    v2 = sum(abs2, w; dims = 1)
    n = sum(ok; dims = 1)
    ss = sum(w .* abs2.(x .- mu); dims = 1)
    sd = ifelse.(n .> 1, sqrt.(ss ./ (v1 .- v2 ./ v1)), NaN)
    return dropdims(mu; dims = 1), dropdims(sd; dims = 1), dropdims(n; dims = 1)
end

# mean, standard deviation and number of non-NaN values along dimension 1
function _nanstats(X::AbstractArray)
    n1 = size(X, 1)
    rest = size(X)[2:end]
    M = reshape(collect(Float64, X), n1, :)
    mu = fill(NaN, size(M, 2))
    sd = fill(NaN, size(M, 2))
    n = zeros(Int64, size(M, 2))
    @inbounds for j in axes(M, 2)
        v = Base.filter(!isnan, @view M[:, j])
        n[j] = length(v)
        n[j] > 0 && (mu[j] = mean(v))
        n[j] > 1 && (sd[j] = std(v))
    end
    return reshape(mu, rest), reshape(sd, rest), reshape(n, rest)
end
