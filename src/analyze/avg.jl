export avg_peaks
export avg_measures

# error if epoch 1 of `obj` is not an average; NIRS objects with averages of several
# conditions, one in each epoch (`import_snirf()`; onset of the epoch: NaN), are accepted
function _check_averaged(obj::NA.NEURO)::Nothing
    _check_datatype(obj, ["avg", "nirs"])
    datatype(obj) == "nirs" &&
        !isnan(_epochs_table(obj).onset[1]) &&
        throw(
            ArgumentError("NIRS epochs must be averaged first, see average_epochs()."),
        )
    return nothing
end

"""
    avg_peaks(obj; <keyword arguments>)

Detect the positive and negative peak of each channel's averaged response (epoch 1: ERP, ERF, MEP, averaged NIRS), in the whole epoch or in a time window.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object: averaged epochs (`average_epochs()`)
- `t::Tuple{Real, Real}=(obj.epoch_time[1], obj.epoch_time[end])`: time window in seconds (epoch time)

# Returns

- `Matrix{Int64}`: shape `(channels, 2)` - column 1 is the positive peak sample index, column 2 is the negative peak sample index (samples of the epoch, also for a time window)

# See also

`avg_measures()`, `plot_avg()`, `average_epochs()`

# Examples

```julia
erp = average_epochs(epoch(eeg; marker_value = "s70", offset = 0.2, ep_len = 1))
p = avg_peaks(erp)
# latencies of the positive peaks (s)
erp.epoch_time[p[:, 1]]
# peaks between 80 and 150 ms
p = avg_peaks(erp; t = (0.08, 0.15))
```
"""
function avg_peaks(
    obj::NA.NEURO;
    t::Tuple{Real, Real} = (obj.epoch_time[1], obj.epoch_time[end]),
)::Matrix{Int64}
    # validate
    _check_averaged(obj)
    _check_tuple(t, (obj.epoch_time[1], obj.epoch_time[end]), "t")

    # time point indices
    t_idx = vsearch(t[1], obj.epoch_time):vsearch(t[2], obj.epoch_time)

    # number of channels
    ch_n = size(obj, 1)

    #  pre-allocate output
    p = zeros(ch_n, 2)

    @inbounds Threads.@threads for ch_idx = 1:ch_n
        s = @view obj.data[ch_idx, t_idx, 1]
        # positive peak: sample index of maximum
        p[ch_idx, 1] = t_idx[argmax(s)]
        # negative peak: sample index of minimum
        p[ch_idx, 2] = t_idx[argmin(s)]
    end

    return p
end

# epochs measured by default: the average of an averaged object, otherwise all
# epochs that are not marked as rejected
function _epochs_default_sel(obj::NA.NEURO)::Vector{Int64}
    _is_avg(obj) && return [1]
    ep = findall(.!_epochs_table(obj).reject)
    isempty(ep) && throw(ArgumentError("All epochs are marked as rejected."))
    return ep
end

# numbers of the measured epochs, `nothing`: the default ones
function _measured_epochs(
    obj::NA.NEURO, ep::Union{Nothing, Int64, AbstractVector{<:Integer}, Symbol},
)::Vector{Int64}
    isnothing(ep) && return _epochs_default_sel(obj)
    _check_epochs(obj, ep)
    ep = vcat(_ep(obj, ep))
    isempty(ep) && throw(ArgumentError("No epochs selected."))
    return ep
end

# area under the curve `s` sampled at the times `t` (trapezoidal rule); NaN for one sample
_auc(s::AbstractVector, t::AbstractVector)::Float64 = length(s) > 1 ? _trapz(t, s) : NaN

# local peak of `s` within the samples `r`: the largest value that is not smaller than both adjacent
# samples and is larger than the mean of the `n` samples before it and of the `n` samples after it
# (fewer at the ends of `s`); `nothing` if there is none
function _local_peak(
    s::AbstractVector, r::AbstractUnitRange, n::Int64,
)::Union{Nothing, Int64}
    p = nothing
    for i = max(first(r), 2):min(last(r), length(s) - 1)
        s[i] >= s[i - 1] && s[i] >= s[i + 1] || continue
        s[i] > mean(@view(s[max(1, i - n):(i - 1)])) || continue
        s[i] > mean(@view(s[(i + 1):min(end, i + n)])) || continue
        (isnothing(p) || s[i] > s[p]) && (p = i)
    end
    return p
end

# time at which `s`, followed from its positive peak at the sample `p` backwards (`step = -1`) or
# forwards (`step = 1`), falls to the fraction `frac` of the peak (interpolated between the
# samples); NaN if it does not, or if the peak is not positive
function _frac_peak_time(
    s::AbstractVector, t::AbstractVector, p::Int64, frac::Real, step::Int64,
)::Float64
    s[p] > 0 || return NaN
    y = frac * s[p]
    k = p + step
    while k in eachindex(s)
        if s[k] <= y
            j = k - step
            return t[k] + (t[j] - t[k]) * (y - s[k]) / (s[j] - s[k])
        end
        k += step
    end
    return NaN
end

# time at which the area under `s` (≥ 0, linear between the samples) from the first sample reaches
# the fraction `frac` of the whole area; NaN if there is no area
function _frac_area_time(s::AbstractVector, t::AbstractVector, frac::Real)::Float64
    seg = [(s[k] + s[k + 1]) / 2 * (t[k + 1] - t[k]) for k = 1:(length(s) - 1)]
    total = sum(seg; init = 0.0)
    total > 0 || return NaN
    a = frac * total
    for k in eachindex(seg)
        if a <= seg[k]
            dt = t[k + 1] - t[k]
            q = s[k]^2 + 2 * a * (s[k + 1] - s[k]) / dt
            return t[k] + 2 * a / (s[k] + sqrt(max(q, 0)))
        end
        a -= seg[k]
    end
    return Float64(t[end])
end

# measures of a waveform (see avg_measures()), in the order of the table
const _AVG_MEASURES = (
    :mean, :min, :max, :t_min, :t_max, :ptp, :peak, :t_peak, :edge, :t_onset, :t_offset,
    :auc,
    :auc_pos, :auc_neg, :auc_abs, :t_area,
)

# validated arguments of the measures and the measured samples of an epoch with the time points
# `et`: `idx`: the window or time point `t`, `n_idx`: with the neighbors of its samples
function _avg_window(
    et::AbstractVector, t::Union{Real, Tuple{Real, Real}};
    peak::Symbol, neighbors::Int64, frac_peak::Real, frac_area::Real,
)::NamedTuple
    _check_var(peak, [:abs, :pos, :neg], "peak")
    neighbors >= 0 || throw(ArgumentError("neighbors must be ≥ 0."))
    neighbors > 0 && !(t isa Tuple) &&
        throw(ArgumentError("neighbors requires a time window, not a time point."))
    0 < frac_peak < 1 || throw(ArgumentError("frac_peak must be in (0, 1)."))
    0 < frac_area < 1 || throw(ArgumentError("frac_area must be in (0, 1)."))
    if t isa Tuple
        _check_tuple(t, (et[1], et[end]), "t")
    else
        et[1] <= t <= et[end] ||
            throw(ArgumentError("t must be in [$(et[1]), $(et[end])]."))
    end
    idx = vsearch(first(t), et):vsearch(last(t), et)
    t isa Tuple && length(idx) < 2 &&
        throw(ArgumentError("t must span at least 2 samples."))
    n_idx = max(1, first(idx) - neighbors):min(length(et), last(idx) + neighbors)
    return (; idx, n_idx, t = et[idx], peak, neighbors, frac_peak, frac_area)
end

# measures of the waveform `x` (a whole epoch, baseline subtracted) in the window `w`
# (_avg_window())
function _wave_measures(x::AbstractVector, w::NamedTuple)::NamedTuple{_AVG_MEASURES}
    s = x[w.idx]
    tw = w.t
    f = w.peak === :abs ? abs : w.peak === :pos ? identity : -
    s_min, p_min = findmin(s)
    s_max, p_max = findmax(s)
    # peak (`nothing`: no local peak), onset and offset
    p = if w.neighbors == 0
        argmax(f.(s))
    else
        d = first(w.idx) - first(w.n_idx)
        q = _local_peak(f.(@view(x[w.n_idx])), (1:length(s)) .+ d, w.neighbors)
        isnothing(q) ? nothing : q - d
    end
    pk, t_pk, t_on, t_off = NaN, NaN, NaN, NaN
    if !isnothing(p)
        pk, t_pk = s[p], tw[p]
        # (the signal with a positive peak)
        sp = w.peak === :neg || (w.peak === :abs && s[p] < 0) ? -s : s
        t_on = _frac_peak_time(sp, tw, p, w.frac_peak, -1)
        t_off = _frac_peak_time(sp, tw, p, w.frac_peak, 1)
    end
    # (the signal clipped at 0: no gaps between the positive stretches are integrated over)
    auc_pos = _auc(max.(s, 0), tw)
    auc_neg = _auc(min.(s, 0), tw)
    return NamedTuple{_AVG_MEASURES}((
        mean(s), s_min, s_max, tw[p_min], tw[p_max], s_max - s_min, pk, t_pk,
        w.neighbors == 0 && p in (1, length(s)), t_on, t_off, _auc(s, tw), auc_pos, auc_neg,
        auc_pos - auc_neg, _frac_area_time(max.(f.(s), 0), tw, w.frac_area),
    ))
end

"""
    avg_measures(obj; <keyword arguments>)

Table of the amplitude measures of the channels in a time window or at a time point: mean amplitude and its standard error across epochs, minimum, maximum and their times, peak-to-peak amplitude, peak, time to peak (peak latency), onset and offset (fractional peak latency), area under the curve and fractional area latency.

For averaged objects (ERP, ERF, averaged MEP or NIRS epochs) the measures are those of the average (epoch 1); the single epochs are measured if their numbers are given (`ep = 2:nepochs(obj)`), e.g. for single-trial statistics. For other objects (epoched or continuous signals) each epoch is measured.

The standard error is calculated for the average from the averaged single epochs (epochs 2:end): the standard deviation of their mean amplitudes in the window divided by the square root of their number. For a grand average of `study_avg()` it is the standard error across subjects (too small for channels that are bad in some subjects, as they are replaced by the grand average).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}="all"`: channel name(s)
- `ep::Union{Nothing, Int64, AbstractVector{<:Integer}, Symbol}=nothing`: epoch number(s); `:all`: all epochs (for averaged objects also the average); `nothing`: the average for averaged objects, for other objects all epochs without those marked as rejected (`obj.epochs.reject`, see `epoch_reject!()`)
- `t::Union{Real, Tuple{Real, Real}}=(obj.epoch_time[1], obj.epoch_time[end])`: time window or time point (the nearest sample) in seconds: epoch time (e.g. relative to the stimulus), for continuous objects time of the recording
- `peak::Symbol=:abs`: which peak to measure:
    - `:abs` - the largest deviation from 0, positive or negative (component of any polarity)
    - `:pos` - the largest value (e.g. P300, HbO)
    - `:neg` - the smallest value (e.g. N100, HbR)
- `neighbors::Int64=0`: if > 0, `peak` is a local peak: the largest value in the window that exceeds the mean of this number of samples before it and the mean of this number of samples after it (also outside the window) and is not smaller than the adjacent samples; the edge of a larger deflection that is mostly outside the window is not a peak then. `0`: the largest value in the window
- `frac_peak::Real=0.5`: fraction of the peak amplitude (0–1) that defines the onset and offset (e.g. 0.5: 50% peak latency)
- `frac_area::Real=0.5`: fraction of the area (0–1) that defines the fractional area latency (0.5: the latency that divides the area into two equal parts)
- `bl::Tuple{Real, Real}=(0, 0)`: baseline window in seconds; when not `(0, 0)` the mean of this window is subtracted from the average and from each single epoch before measuring. Give the window used in `average_epochs()` with `blfirst = false`: there the baseline is subtracted from the average only
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

- `DataFrame`: one row per channel and epoch (the channels of the first epoch, then those of the next one):
    - `channel`, `type`, `unit`: name, type and unit of the channel
    - `epoch`, `condition`: number and condition of the epoch
    - `n`: number of averaged epochs (`obj.header.recording[:nave]`; 1 for single epochs or if not known)
    - `mean`: mean amplitude in the window (for a time point: the amplitude)
    - `se`: standard error of `mean` across epochs; `NaN` for single epochs, if there are fewer than 2 single epochs (e.g. imported averages) or if the average is not the mean of the single epochs (see `bl`)
    - `min`, `max`: the smallest and the largest amplitude (negative and positive peak)
    - `t_min`, `t_max`: their times in seconds
    - `ptp`: peak-to-peak amplitude, `max - min` (e.g. the amplitude of a MEP)
    - `peak`: amplitude of the peak
    - `t_peak`: time of the peak in seconds
    - `edge`: `true` if the peak is the first or the last sample of the window: the signal may be larger outside the window, so `t_peak` may not be the time of a peak (always `false` for local peaks)
    - `t_onset`, `t_offset`: fractional peak latencies in seconds: the last time before the peak and the first time after it at which the amplitude is `frac_peak` of the peak; `NaN` if it is not reached in the window
    - `auc`: area under the curve in the window (channel unit × s, trapezoidal rule): the sum of `auc_pos` and `auc_neg`; `NaN` for a time point
    - `auc_pos`, `auc_neg`: area of the positive and of the negative (≤ 0) part of the signal
    - `auc_abs`: rectified area (≥ 0), `auc_pos - auc_neg`
    - `t_area`: fractional area latency in seconds: the time at which the area from the beginning of the window reaches `frac_area` of the whole area: of the positive (`peak = :pos`), negative (`:neg`) or rectified (`:abs`) area; `NaN` if there is no such area

# Notes

`peak`, `t_peak`, `t_onset` and `t_offset` are `NaN` if there is no local peak in the window (`neighbors` > 0); `min`, `max`, `ptp` and their times are always the extreme values of the window.

`t_onset`, `t_offset` and `t_area` are interpolated between the samples. The amplitudes are relative to 0, so the baseline must be subtracted. The window has to contain the whole component: `t_area` depends on the window, and noise or other components in it change it; low-pass filtering makes `t_onset` and `t_offset` more reliable. `plot_avg_measures()` shows the window and the measured points on the waveforms.

# See also

`average_epochs()`, `avg_peaks()`, `avg_quality()`, `plot_avg_measures()`, `study_avg_measures()`

# Examples

```julia
e = epoch(eeg; marker_value = "s70", offset = 0.2, ep_len = 1)
erp = average_epochs(e; bl = (-0.2, 0), blfirst = true)
# P300
avg_measures(erp; ch = "eeg", t = (0.25, 0.5), peak = :pos)
# onset of P300: 50% of a local peak larger than 5 samples on each side
avg_measures(erp; ch = "Pz", t = (0.2, 0.6), peak = :pos, neighbors = 5).t_onset
# amplitude at 100 ms
avg_measures(erp; ch = "eeg", t = 0.1).mean
# single trials
avg_measures(erp; ch = "Pz", ep = 2:nepochs(erp), t = (0.25, 0.5))
# motor evoked potentials: amplitude (peak-to-peak) and latencies of each pulse
mep = import_duomag("mep.ascii")
avg_measures(mep; t = (0.015, 0.05))[:, [:epoch, :ptp, :t_min, :t_max]]
```
"""
function avg_measures(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex} = "all",
    ep::Union{Nothing, Int64, AbstractVector{<:Integer}, Symbol} = nothing,
    t::Union{Real, Tuple{Real, Real}} = (obj.epoch_time[1], obj.epoch_time[end]),
    peak::Symbol = :abs,
    neighbors::Int64 = 0,
    frac_peak::Real = 0.5,
    frac_area::Real = 0.5,
    bl::Tuple{Real, Real} = (0, 0),
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::DataFrame
    # validate
    w = _avg_window(obj.epoch_time, t; peak, neighbors, frac_peak, frac_area)
    bl != (0, 0) && _check_tuple(bl, (obj.epoch_time[1], obj.epoch_time[end]), "bl")
    bl_idx = vsearch(bl[1], obj.epoch_time):vsearch(bl[2], obj.epoch_time)

    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    # epochs
    ep_tbl = _epochs_table(obj)
    ep = _measured_epochs(obj, ep)
    # number of single epochs (epochs of other objects are not those of an average)
    ep_n = _is_avg(obj) ? nepochs(obj) - 1 : 0

    # measures and standard errors, shape (channels, epochs)
    ch_n = length(ch)
    r = Matrix{NamedTuple}(undef, ch_n, length(ep))
    se = fill(NaN, ch_n, length(ep))
    # channels whose average is not the mean of the single epochs
    differs = 0

    @inbounds for (e_idx, e) in enumerate(ep), (c_idx, c) in enumerate(ch)
        s = obj.data[c, :, e]
        bl == (0, 0) || (s .-= mean(@view(obj.data[c, bl_idx, e])))
        r[c_idx, e_idx] = _wave_measures(s, w)

        # the average: mean amplitudes of the single epochs
        (e == 1 && ep_n > 1) || continue
        a = vec(mean(@view(obj.data[c, w.idx, 2:end]); dims = 1))
        bl == (0, 0) || (a .-= vec(mean(@view(obj.data[c, bl_idx, 2:end]); dims = 1)))
        sd = std(a)
        if isapprox(mean(a), r[c_idx, e_idx].mean; atol = 1e-3 * sd, rtol = 1e-6)
            se[c_idx, e_idx] = sd / sqrt(ep_n)
        else
            differs += 1
        end
    end

    differs > 0 && _warn(
        "The average is not the mean of the single epochs ($differs channel(s)), SE is not calculated; if the baseline was subtracted from the average only, give its window (bl).",
    )

    # epochs 2:end of an averaged object are single epochs
    n = [_is_avg(obj) && e > 1 ? 1 : _nave(obj) for e in ep]

    df = DataFrame(
        :channel   => repeat(labels(obj)[ch], length(ep)),
        :type      => repeat(String.(obj.header.recording[:channel_type][ch]), length(ep)),
        :unit      => repeat(String.(obj.header.recording[:unit][ch]), length(ep)),
        :epoch     => repeat(ep; inner = ch_n),
        :condition => repeat(String.(ep_tbl.condition[ep]); inner = ch_n),
        :n         => repeat(n; inner = ch_n),
    )
    for k in _AVG_MEASURES
        df[!, k] = [x[k] for x in vec(r)]
        k === :mean && (df[!, :se] = vec(se))
    end
    return df
end
