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

# area under the curve `s` sampled at the times `t`; NaN for one sample
_auc(s::AbstractVector, t::AbstractVector)::Float64 =
    length(s) > 1 ? Simpson.simpson(s, t; dx = t[2] - t[1]) : NaN

"""
    avg_measures(obj; <keyword arguments>)

Table of the amplitude measures of the channels in a time window or at a time point: mean amplitude and its standard error across epochs, minimum, maximum and their times, peak-to-peak amplitude, peak, time to peak (peak latency) and area under the curve.

For averaged objects (ERP, ERF, averaged MEP or NIRS epochs) the measures are those of the average (epoch 1); the single epochs are measured if their numbers are given (`ep = 2:nepochs(obj)`), e.g. for single-trial statistics. For other objects (epoched or continuous signals) each epoch is measured.

The standard error is calculated for the average from the averaged single epochs (epochs 2:end): the standard deviation of their mean amplitudes in the window divided by the square root of their number. For a grand average of `study_avg()` it is the standard error across subjects (too small for channels that are bad in some subjects, as they are replaced by the grand average).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}="all"`: channel name(s)
- `ep::Union{Nothing, Int64, AbstractVector{<:Integer}, Symbol}=nothing`: epoch number(s); `:all`: all epochs (for averaged objects also the average); `nothing`: the average for averaged objects, for other objects all epochs without those marked as rejected (`obj.epochs.reject`, see `epoch_reject!()`)
- `t::Union{Real, Tuple{Real, Real}}=(obj.epoch_time[1], obj.epoch_time[end])`: time window or time point (the nearest sample) in seconds: epoch time (e.g. relative to the stimulus), for continuous objects time of the recording
- `peak::Symbol=:abs`: which peak to measure:
    - `:abs` - the largest deviation from 0, positive or negative
    - `:pos` - the largest value (e.g. P300, HbO)
    - `:neg` - the smallest value (e.g. N100, HbR)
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
    - `edge`: `true` if the peak is the first or the last sample of the window: the signal may be larger outside the window, so `t_peak` may not be the time of a peak
    - `auc`: area under the curve in the window (channel unit × s): the sum of `auc_pos` and `auc_neg`; `NaN` for a time point
    - `auc_pos`, `auc_neg`: area of the positive and of the negative (≤ 0) part of the signal

# See also

`average_epochs()`, `avg_peaks()`, `study_values()`

# Examples

```julia
e = epoch(eeg; marker_value = "s70", offset = 0.2, ep_len = 1)
erp = average_epochs(e; bl = (-0.2, 0), blfirst = true)
# P300
avg_measures(erp; ch = "eeg", t = (0.25, 0.5), peak = :pos)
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
    bl::Tuple{Real, Real} = (0, 0),
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::DataFrame
    # validate
    _check_var(peak, [:abs, :pos, :neg], "peak")
    t_lim = (obj.epoch_time[1], obj.epoch_time[end])
    if t isa Tuple
        _check_tuple(t, t_lim, "t")
    else
        t_lim[1] <= t <= t_lim[2] ||
            throw(ArgumentError("t must be in [$(t_lim[1]), $(t_lim[2])]."))
    end
    bl != (0, 0) && _check_tuple(bl, t_lim, "bl")

    # time point indices
    t_idx = vsearch(first(t), obj.epoch_time):vsearch(last(t), obj.epoch_time)
    t isa Tuple &&
        length(t_idx) < 2 &&
        throw(ArgumentError("t must span at least 2 samples."))
    bl_idx = vsearch(bl[1], obj.epoch_time):vsearch(bl[2], obj.epoch_time)

    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    # epochs
    ep_tbl = _epochs_table(obj)
    if isnothing(ep)
        ep = _epochs_default_sel(obj)
    else
        _check_epochs(obj, ep)
        ep = vcat(_ep(obj, ep))
        isempty(ep) && throw(ArgumentError("No epochs selected."))
    end
    # number of single epochs (epochs of other objects are not those of an average)
    ep_n = _is_avg(obj) ? nepochs(obj) - 1 : 0

    # pre-allocate output, shape (channels, epochs)
    ch_n = length(ch)
    m, s_min, s_max, t_min, t_max, pk, t_pk, auc, auc_pos, auc_neg =
        (zeros(ch_n, length(ep)) for _ = 1:10)
    se = fill(NaN, ch_n, length(ep))
    edge = fill(false, ch_n, length(ep))
    # channels whose average is not the mean of the single epochs
    differs = 0

    tw = obj.epoch_time[t_idx]
    f = peak === :abs ? abs : peak === :pos ? identity : -

    @inbounds for (e_idx, e) in enumerate(ep), (c_idx, c) in enumerate(ch)
        s = obj.data[c, t_idx, e]
        bl == (0, 0) || (s .-= mean(@view(obj.data[c, bl_idx, e])))
        m[c_idx, e_idx] = mean(s)
        s_min[c_idx, e_idx], p = findmin(s)
        t_min[c_idx, e_idx] = tw[p]
        s_max[c_idx, e_idx], p = findmax(s)
        t_max[c_idx, e_idx] = tw[p]
        p = argmax(f.(s))
        pk[c_idx, e_idx] = s[p]
        t_pk[c_idx, e_idx] = tw[p]
        edge[c_idx, e_idx] = p in (1, length(s))
        auc[c_idx, e_idx] = _auc(s, tw)
        # (the signal clipped at 0: no gaps between the positive stretches are integrated over)
        auc_pos[c_idx, e_idx] = _auc(max.(s, 0), tw)
        auc_neg[c_idx, e_idx] = _auc(min.(s, 0), tw)

        # the average: mean amplitudes of the single epochs
        (e == 1 && ep_n > 1) || continue
        a = vec(mean(@view(obj.data[c, t_idx, 2:end]); dims = 1))
        bl == (0, 0) || (a .-= vec(mean(@view(obj.data[c, bl_idx, 2:end]); dims = 1)))
        sd = std(a)
        if isapprox(mean(a), m[c_idx, e_idx]; atol = 1e-3 * sd, rtol = 1e-6)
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

    return DataFrame(
        :channel   => repeat(labels(obj)[ch], length(ep)),
        :type      => repeat(String.(obj.header.recording[:channel_type][ch]), length(ep)),
        :unit      => repeat(String.(obj.header.recording[:unit][ch]), length(ep)),
        :epoch     => repeat(ep; inner = ch_n),
        :condition => repeat(String.(ep_tbl.condition[ep]); inner = ch_n),
        :n         => repeat(n; inner = ch_n),
        :mean      => vec(m),
        :se        => vec(se),
        :min       => vec(s_min),
        :max       => vec(s_max),
        :t_min     => vec(t_min),
        :t_max     => vec(t_max),
        :ptp       => vec(s_max .- s_min),
        :peak      => vec(pk),
        :t_peak    => vec(t_pk),
        :edge      => vec(edge),
        :auc       => vec(auc),
        :auc_pos   => vec(auc_pos),
        :auc_neg   => vec(auc_neg),
    )
end
