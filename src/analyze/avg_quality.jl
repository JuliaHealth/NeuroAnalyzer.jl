export avg_quality

# measures of the average that are the mean of the measures of the single epochs
const _LINEAR_MEASURES = (:mean, :auc)

# validated names of the measures (columns of avg_measures())
function _quality_measures(measures::Union{Symbol, Vector{Symbol}})::Vector{Symbol}
    measures = vcat(measures)
    isempty(measures) && throw(ArgumentError("No measures selected."))
    allunique(measures) || throw(ArgumentError("measures must be unique."))
    for k in measures
        _check_var(k, collect(setdiff(_AVG_MEASURES, (:edge,))), "measures")
    end
    return measures
end

# unit of the measure `k` of a channel with the unit `u`
_measure_unit(k::Symbol, u::String)::String =
    startswith(string(k), "t_") ? "s" : startswith(string(k), "auc") ? "$u·s" : u

# samples of the window in which the baseline noise is measured: `bl`, or (`(0, 0)`) from the
# beginning of the epoch to 0; empty if it has fewer than 2 samples
function _noise_window(et::AbstractVector, bl::Tuple{Real, Real})::UnitRange{Int64}
    idx = if bl != (0, 0)
        _check_tuple(bl, (et[1], et[end]), "bl")
        vsearch(bl[1], et):vsearch(bl[2], et)
    else
        et[1] < 0 <= et[end] ? (1:vsearch(0, et)) : (1:0)
    end
    return length(idx) < 2 ? (1:0) : idx
end

# numbers of the single epochs of the condition `c` ("": all), without the rejected ones; the
# epochs of an average have already been selected
function _single_epochs(
    obj::NA.NEURO, c::Union{String, Vector{String}, Regex},
)::Vector{Int64}
    avg = _is_avg(obj)
    ep = get_epochs(obj; condition = c == "" ? nothing : c, rejected = avg)
    return avg ? setdiff(ep, 1) : ep
end

# The signal of a subject is given by the matrices `X` (time × epoch), one per recording: the
# average is the sum of the means of their epochs (the epochs of several recordings are
# multiplied by the weight of the recording before). The columns of the matrices `W` (epoch ×
# resample) are the weights of the epochs in a mean.

# weights of the epochs in `nboot` averages of epochs drawn with replacement; `n`: numbers of
# epochs of the recordings
function _boot_weights(
    n::Vector{Int64}, nboot::Int64, rng::AbstractRNG,
)::Vector{Matrix{Float64}}
    return map(n) do k
        w = zeros(k, nboot)
        for i = 1:nboot, j in rand(rng, 1:k, k)
            w[j, i] += 1 / k
        end
        return w
    end
end

# measures of the averages of the epochs `X` with the weights `W`, shape (measure, resample)
function _weighted_measures(
    X::Vector{Matrix{Float64}}, W::Vector{Matrix{Float64}}, w::NamedTuple,
    measures::Vector{Symbol},
)::Matrix{Float64}
    r = zeros(length(measures), size(W[1], 2))
    for (i, k) in enumerate(measures)
        k in _LINEAR_MEASURES || continue
        for (x, wt) in zip(X, W)
            r[i, :] .+= wt' * _linear_measure(x, w, k)
        end
    end
    nl = findall(!in(_LINEAR_MEASURES), measures)
    isempty(nl) && return r
    A = sum(x * wt for (x, wt) in zip(X, W))
    for j in axes(A, 2)
        v = _wave_measures(@view(A[:, j]), w)
        for i in nl
            r[i, j] = v[measures[i]]
        end
    end
    return r
end

# mean amplitude or area of each epoch (column of `x`) in the window `w`
_linear_measure(x::AbstractMatrix, w::NamedTuple, k::Symbol)::Vector{Float64} =
    k === :mean ? vec(mean(@view(x[w.idx, :]); dims = 1)) :
    [_auc(@view(x[w.idx, j]), w.t) for j in axes(x, 2)]

# standard measurement error of the measures of the average of the epochs `X`: the values of the
# average, their errors and the proportions of the resamples (`W`) in which they were found
function _measurement_error(
    X::Vector{Matrix{Float64}}, W::Vector{Matrix{Float64}}, w::NamedTuple,
    measures::Vector{Symbol},
)::@NamedTuple{value::Vector{Float64}, sme::Vector{Float64}, found::Vector{Float64}}
    v = _wave_measures(sum(vec(mean(x; dims = 2)) for x in X), w)
    sme = fill(NaN, length(measures))
    found = ones(length(measures))
    if all(x -> size(x, 2) > 1, X)
        for (i, k) in enumerate(measures)
            # the variances of the means of independent recordings are added
            k in _LINEAR_MEASURES && (
                sme[i] =
                    sqrt(sum(var(_linear_measure(x, w, k)) / size(x, 2) for x in X))
            )
        end
        nl = findall(!in(_LINEAR_MEASURES), measures)
        if !isempty(nl)
            r = _weighted_measures(X, W, w, measures[nl])
            for (j, i) in enumerate(nl)
                b = Base.filter(isfinite, @view(r[j, :]))
                found[i] = length(b) / size(r, 2)
                length(b) > 1 && (sme[i] = std(b))
            end
        end
    end
    return (value = Float64[v[k] for k in measures], sme = sme, found = found)
end

# standard deviation of the average of the epochs `X` in the samples `idx`
_baseline_noise(X::Vector{Matrix{Float64}}, idx::UnitRange{Int64})::Float64 =
    isempty(idx) ? NaN : std(sum(vec(mean(@view(x[idx, :]); dims = 2)) for x in X))

"""
    avg_quality(obj; <keyword arguments>)

Data quality of the averaged responses (ERP, ERF, averaged MEP or NIRS epochs): the standardized measurement error (SME; Luck et al. 2021) of the amplitudes and latencies, and the baseline noise of each channel and condition.

The SME is the standard error of a measure of the average: how much it would vary if the same recording was repeated. It depends on the variability of the single epochs, on their number and on how the average is measured, so it must be calculated for the measure and the window used in the analysis. It is calculated from the single epochs:

- mean amplitude and area (`:mean`, `:auc`): analytic SME, the standard deviation of the measures of the single epochs divided by the square root of the number of epochs
- other measures (peaks, latencies): bootstrapped SME: `nboot` averages of epochs drawn at random with replacement are measured; the SME is the standard deviation of these values

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object: epochs, or averaged epochs with the single epochs (`average_epochs()`)
- `ch::Union{String, Vector{String}, Regex}="all"`: channel name(s)
- `condition::Union{Nothing, String, Vector{String}}=nothing`: condition(s) or bin(s) (see `get_epochs()`), each is averaged separately; `nothing`: all conditions, for an averaged object all averaged epochs together
- `measures::Union{Symbol, Vector{Symbol}}=:mean`: measure(s): `:mean`, `:min`, `:max`, `:ptp`, `:peak`, `:auc`, `:auc_pos`, `:auc_neg`, `:auc_abs` (amplitudes and areas), `:t_min`, `:t_max`, `:t_peak`, `:t_onset`, `:t_offset`, `:t_area` (latencies), see `avg_measures()`
- `t::Union{Real, Tuple{Real, Real}}=(obj.epoch_time[1], obj.epoch_time[end])`: time window or time point (the nearest sample) in seconds
- `peak::Symbol=:abs`, `neighbors::Int64=0`, `frac_peak::Real=0.5`, `frac_area::Real=0.5`: peak, local peak and fractional latencies, see `avg_measures()`
- `bl::Tuple{Real, Real}=(0, 0)`: baseline window in seconds; when not `(0, 0)` the mean of this window is subtracted from each epoch before measuring
- `nboot::Int64=1000`: number of bootstrap averages
- `rng::AbstractRNG=Random.default_rng()`: random number generator of the bootstrap (e.g. `Random.Xoshiro(1)` for reproducible results)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

- `DataFrame`: one row per condition, channel and measure:
    - `channel`, `type`, `condition`: name and type of the channel, condition
    - `n`: number of epochs (without the rejected ones)
    - `noise`: baseline noise: standard deviation of the average over the samples of the baseline (`bl`, by default from the beginning of the epoch to 0), in the unit of the channel; `NaN` if the epochs have no baseline
    - `measure`: name of the measure
    - `unit`: unit of `value` and `sme`: unit of the channel, `"s"` for latencies, unit of the channel × s for areas
    - `value`: the measure of the average, as returned by `avg_measures()`
    - `sme`: its standardized measurement error; `NaN` if there are fewer than 2 epochs
    - `found`: proportion of the bootstrap averages in which the measure was found (e.g. a local peak), only these are used for `sme`; 1 for the analytic SME

# Notes

The SME has the unit of the measure, so it can be compared with the differences between conditions or subjects. For a difference of the mean amplitudes of two conditions with different epochs it is `√(sme₁² + sme₂²)`.

A small `found` means that the measure is not reliable, also if `sme` is small.

The baseline noise contains only the noise that remains in the average, at frequencies that change within the baseline; slow drifts are better seen in the SME of a mean amplitude.

# See also

`avg_measures()`, `average_epochs()`, `study_avg_quality()`, `study_avg_reliability()`

# Examples

```julia
e = epoch(eeg; marker_value = ["s70", "s71"], offset = 0.2, ep_len = 1)
# mean amplitude of P300
avg_quality(e; ch = "eeg", t = (0.25, 0.5), bl = (-0.2, 0))
# its peak and latency
avg_quality(e; ch = "Pz", measures = [:peak, :t_peak], peak = :pos, t = (0.25, 0.5),
    bl = (-0.2, 0), rng = Random.Xoshiro(1))
```

# References

1. Luck SJ, Stewart AX, Simmons AM, Rhemtulla M. Standardized measurement error: A universal metric of data quality for averaged event-related potentials. Psychophysiology. 2021;58(6):e13793.
"""
function avg_quality(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex} = "all",
    condition::Union{Nothing, String, Vector{String}} = nothing,
    measures::Union{Symbol, Vector{Symbol}} = :mean,
    t::Union{Real, Tuple{Real, Real}} = (obj.epoch_time[1], obj.epoch_time[end]),
    peak::Symbol = :abs,
    neighbors::Int64 = 0,
    frac_peak::Real = 0.5,
    frac_area::Real = 0.5,
    bl::Tuple{Real, Real} = (0, 0),
    nboot::Int64 = 1000,
    rng::AbstractRNG = Random.default_rng(),
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::DataFrame
    # validate
    measures = _quality_measures(measures)
    w = _avg_window(obj.epoch_time, t; peak, neighbors, frac_peak, frac_area)
    n_idx = _noise_window(obj.epoch_time, bl)
    nboot >= 2 || throw(ArgumentError("nboot must be ≥ 2."))
    _is_avg(obj) && nepochs(obj) == 1 &&
        throw(ArgumentError("OBJ contains only the average, no single epochs."))

    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    # conditions, their labels and epochs
    whole_avg = _is_avg(obj) && isnothing(condition)
    cs = if !isnothing(condition)
        vcat(condition)
    else
        c = whole_avg ? String[] : epoch_conditions(obj)
        isempty(c) ? [""] : c
    end
    lbl = whole_avg ? [String(_epochs_table(obj).condition[1])] : cs
    eps = [_single_epochs(obj, c) for c in cs]
    for (c, ep) in zip(cs, eps)
        isempty(ep) && throw(
            ArgumentError(
                "No epochs" * (isempty(c) ? "" : " of the condition $(repr(c))") *
                " (rejected epochs are excluded).",
            ),
        )
    end
    maximum(length, eps) > 1 ||
        throw(ArgumentError("At least 2 epochs of a condition are needed."))

    df = DataFrame()
    differs = 0
    for (l, ep) in zip(lbl, eps)
        W = _boot_weights(
            [length(ep)], all(in(_LINEAR_MEASURES), measures) ? 0 : nboot, rng,
        )
        r = Vector{NamedTuple}(undef, length(ch))
        noise = zeros(length(ch))
        differ = fill(false, length(ch))
        _blas_serial() do
            Threads.@threads for k in collect(eachindex(ch))
                X = [_signal_epochs(obj, ch[k], ep, bl)]
                r[k] = _measurement_error(X, W, w, measures)
                noise[k] = _baseline_noise(X, n_idx)
                whole_avg || continue
                a = vec(_signal_epochs(obj, ch[k], [1], bl))
                differ[k] = !isapprox(a, vec(mean(X[1]; dims = 2)); rtol = 1e-3)
            end
        end
        differs += count(differ)
        u = String.(obj.header.recording[:unit][ch])
        n_m = length(measures)
        append!(
            df,
            DataFrame(
                :channel   => repeat(labels(obj)[ch]; inner = n_m),
                :type      => repeat(String.(obj.header.recording[:channel_type][ch]); inner = n_m),
                :condition => l,
                :n         => length(ep),
                :noise     => repeat(noise; inner = n_m),
                :measure   => repeat(measures, length(ch)),
                :unit      => [_measure_unit(m, x) for x in u for m in measures],
                :value     => reduce(vcat, [x.value for x in r]),
                :sme       => reduce(vcat, [x.sme for x in r]),
                :found     => reduce(vcat, [x.found for x in r]),
            ),
        )
    end

    differs > 0 && _warn(
        "The average is not the mean of the single epochs ($differs channel(s)), the mean of the epochs is measured; if the baseline was subtracted from the average only, give its window (bl).",
    )

    return df
end

# epochs `ep` of the channel `c` (time × epoch) without the mean of the baseline `bl`
function _signal_epochs(
    obj::NA.NEURO, c::Int64, ep::Vector{Int64}, bl::Tuple{Real, Real},
)::Matrix{Float64}
    x = Matrix{Float64}(@view(obj.data[c, :, ep]))
    bl == (0, 0) && return x
    idx = vsearch(bl[1], obj.epoch_time):vsearch(bl[2], obj.epoch_time)
    return x .- mean(@view(x[idx, :]); dims = 1)
end
