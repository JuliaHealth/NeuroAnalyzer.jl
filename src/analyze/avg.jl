export avg_peaks
export amp_at
export avgamp_at
export maxamp_at
export minamp_at
export avg_auc
export avg_measures

# error if epoch 1 of `obj` is not an average (or a MEP); NIRS objects with averages of several
# conditions, one in each epoch (`import_snirf()`; onset of the epoch: NaN), are accepted
function _check_averaged(obj::NA.NEURO)::Nothing
    _check_datatype(obj, ["avg", "mep", "nirs"])
    datatype(obj) == "nirs" &&
        !isnan(_epochs_table(obj).onset[1]) &&
        throw(
            ArgumentError("NIRS epochs must be averaged first, see average_epochs()."),
        )
    return nothing
end

# `f` (e.g. mean) of the samples of each channel and epoch in the time segment `t` (epoch
# time, for continuous objects the time of the recording), shape (channels, epochs)
function _amp_seg(f::Function, obj::NA.NEURO, t::Tuple{Real, Real})::Matrix{Float64}
    # validate
    _check_tuple(t, (obj.epoch_time[1], obj.epoch_time[end]), "t")

    # time point indices
    t_idx = vsearch(t[1], obj.epoch_time):vsearch(t[2], obj.epoch_time)

    # number of channels
    ch_n = size(obj, 1)
    # number of epochs
    ep_n = size(obj, 3)

    # pre-allocate output
    p = zeros(ch_n, ep_n)

    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        p[ch_idx, ep_idx] = f(@view(obj.data[ch_idx, t_idx, ep_idx]))
    end

    return p
end

"""
    avg_peaks(obj; <keyword arguments>)

Detect the positive and negative peak of each channel's ERP/ERF/MEP or averaged NIRS response (epoch 1), in the whole epoch or in a time window.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object: averaged epochs (`average_epochs()`) or MEP
- `t::Tuple{Real, Real}=(obj.epoch_time[1], obj.epoch_time[end])`: time window in seconds (epoch time)

# Returns

- `Matrix{Int64}`: shape `(channels, 2)` - column 1 is the positive peak sample index, column 2 is the negative peak sample index (samples of the epoch, also for a time window)

# See also

`avg_measures()`, `amp_at()`, `avgamp_at()`, `maxamp_at()`, `minamp_at()`, `plot_avg()`, `avg_auc()`, `average_epochs()`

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

"""
    amp_at(obj; <keyword arguments>)

Calculate amplitude at a given time point.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `t::Real`: time in seconds: epoch time (e.g. relative to the stimulus), for continuous objects time of the recording

# Returns

- `Matrix{Float64}`: amplitude for each channel per epoch, shape (channels, epochs) or `(channels, 1)` for continuous objects

# See also

`avgamp_at()`, `maxamp_at()`, `minamp_at()`, `avg_peaks()`

# Examples

```julia
erp = average_epochs(epoch(eeg; marker_value = "s70", offset = 0.2, ep_len = 1))
a = amp_at(erp; t = 0.1)
```
"""
function amp_at(obj::NA.NEURO; t::Real)::Matrix{Float64}
    # validate
    t >= obj.epoch_time[1] || throw(ArgumentError("t must be ≥ $(obj.epoch_time[1])."))
    t <= obj.epoch_time[end] || throw(ArgumentError("t must be ≤ $(obj.epoch_time[end])."))

    return obj.data[:, vsearch(t, obj.epoch_time), :]
end

"""
    avgamp_at(obj; <keyword arguments>)

Calculate mean amplitude over a time segment.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `t::Tuple{Real, Real}`: time segment in seconds: epoch time (e.g. relative to the stimulus), for continuous objects time of the recording

# Returns

- `Matrix{Float64}`: mean amplitude for each channel per epoch, shape (channels, epochs) or `(channels, 1)` for continuous objects

# See also

`amp_at()`, `maxamp_at()`, `minamp_at()`, `avg_peaks()`

# Examples

```julia
erp = average_epochs(epoch(eeg; marker_value = "s70", offset = 0.2, ep_len = 1))
# mean amplitude between 100 and 200 ms
a = avgamp_at(erp; t = (0.1, 0.2))
```
"""
function avgamp_at(obj::NA.NEURO; t::Tuple{Real, Real})::Matrix{Float64}
    return _amp_seg(mean, obj, t)
end

"""
    maxamp_at(obj; <keyword arguments>)

Calculate maximum amplitude over a time segment.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `t::Tuple{Real, Real}`: time segment in seconds: epoch time (e.g. relative to the stimulus), for continuous objects time of the recording

# Returns

- `Matrix{Float64}`: maximum amplitude for each channel per epoch, shape (channels, epochs) or `(channels, 1)` for continuous objects

# See also

`amp_at()`, `avgamp_at()`, `minamp_at()`, `avg_peaks()`

# Examples

```julia
erp = average_epochs(epoch(eeg; marker_value = "s70", offset = 0.2, ep_len = 1))
a = maxamp_at(erp; t = (0.1, 0.2))
```
"""
function maxamp_at(obj::NA.NEURO; t::Tuple{Real, Real})::Matrix{Float64}
    return _amp_seg(maximum, obj, t)
end

"""
    minamp_at(obj; <keyword arguments>)

Calculate minimum amplitude over a time segment.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `t::Tuple{Real, Real}`: time segment in seconds: epoch time (e.g. relative to the stimulus), for continuous objects time of the recording

# Returns

- `Matrix{Float64}`: minimum amplitude for each channel per epoch, shape (channels, epochs) or `(channels, 1)` for continuous objects

# See also

`amp_at()`, `avgamp_at()`, `maxamp_at()`, `avg_peaks()`

# Examples

```julia
erp = average_epochs(epoch(eeg; marker_value = "s70", offset = 0.2, ep_len = 1))
a = minamp_at(erp; t = (0.1, 0.2))
```
"""
function minamp_at(obj::NA.NEURO; t::Tuple{Real, Real})::Matrix{Float64}
    return _amp_seg(minimum, obj, t)
end

"""
    avg_auc(obj; <keyword arguments>)

Compute area under curve of an ERP/ERF/MEP or an averaged NIRS response (epoch 1).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object: averaged epochs (`average_epochs()`) or MEP
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)
- `seg::Tuple{Real, Real}=(obj.epoch_time[1], obj.epoch_time[end])`: time segment in seconds
- `type::Symbol=:all`: which part of the signal to integrate:
    - `:all` - full waveform
    - `:pos` - positive values only
    - `:neg` - negative values only

# Returns

- `Vector{Float64}`: area under the curve for each channel (`:neg`: negative area)

# See also

`avg_measures()`, `avg_peaks()`, `avgamp_at()`

# Examples

```julia
erp = average_epochs(epoch(eeg; marker_value = "s70", offset = 0.2, ep_len = 1))
a = avg_auc(erp; ch = "eeg", seg = (0.1, 0.3))
```
"""
function avg_auc(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    seg::Tuple{Real, Real} = (obj.epoch_time[1], obj.epoch_time[end]),
    type::Symbol = :all,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::Vector{Float64}
    # validate
    _check_averaged(obj)
    _check_var(type, [:all, :pos, :neg], "type")
    _check_tuple(seg, (obj.epoch_time[1], obj.epoch_time[end]), "seg")

    # time point indices
    t1 = vsearch(seg[1], obj.epoch_time)
    t2 = vsearch(seg[2], obj.epoch_time)
    t2 > t1 || throw(ArgumentError("seg must span at least 2 samples."))

    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    # pre-allocate output
    auc = zeros(length(ch))

    # time vector and resolution for the selected segment.
    t = obj.epoch_time[t1:t2]
    dx = t[2] - t[1]

    @inbounds for ch_idx in eachindex(ch)

        # extract the signal segment for this channel (epoch 1 = ERP/ERF average).
        s = @view obj.data[ch[ch_idx], t1:t2, 1]
        if type === :all
            auc[ch_idx] = Simpson.simpson(s, t; dx = dx)
        elseif type === :pos
            # area of the positive part: the signal clipped at 0 (no gaps between
            # positive stretches are integrated over)
            auc[ch_idx] = Simpson.simpson(max.(s, 0), t; dx = dx)
        elseif type === :neg
            auc[ch_idx] = Simpson.simpson(min.(s, 0), t; dx = dx)
        end
    end

    return auc
end

"""
    avg_measures(obj; <keyword arguments>)

Table of the response measures of an ERP/ERF/MEP or an averaged NIRS response in a time window: mean amplitude and its standard error across epochs, peak amplitude, time to peak (peak latency) and area under the curve of each channel.

The measures are those of the average (epoch 1). The standard error is calculated from the averaged single epochs (epochs 2:end): the standard deviation of their mean amplitudes in the window divided by the square root of their number. For a grand average of `study_avg()` it is the standard error across subjects (too small for channels that are bad in some subjects, as they are replaced by the grand average).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object: averaged epochs (`average_epochs()`) or MEP
- `ch::Union{String, Vector{String}, Regex}="all"`: channel name(s)
- `t::Tuple{Real, Real}`: time window in seconds (epoch time)
- `peak::Symbol=:abs`: which peak to measure:
    - `:abs` - the largest deviation from 0, positive or negative
    - `:pos` - the largest value (e.g. P300, HbO)
    - `:neg` - the smallest value (e.g. N100, HbR)
- `bl::Tuple{Real, Real}=(0, 0)`: baseline window in seconds; when not `(0, 0)` the mean of this window is subtracted from the average and from each single epoch before measuring. Give the window used in `average_epochs()` with `blfirst = false`: there the baseline is subtracted from the average only
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

- `DataFrame`: one row per channel:
    - `channel`, `type`, `unit`: name, type and unit of the channel
    - `n`: number of averaged epochs (`obj.header.recording[:nave]`; 1 if not known)
    - `mean`: mean amplitude in the window
    - `se`: standard error of `mean` across epochs; `NaN` if there are fewer than 2 single epochs (e.g. imported averages) or if the average is not the mean of the single epochs (see `bl`)
    - `peak`: amplitude of the peak
    - `t_peak`: time of the peak in seconds (epoch time)
    - `edge`: `true` if the peak is the first or the last sample of the window: the signal may be larger outside the window, so `t_peak` may not be the time of a peak
    - `auc`: area under the curve in the window (channel unit × s; negative values are subtracted)

# See also

`average_epochs()`, `avg_peaks()`, `avgamp_at()`, `avg_auc()`, `study_values()`

# Examples

```julia
erp = average_epochs(epoch(eeg; marker_value = "s70", offset = 0.2, ep_len = 1); bl = (-0.2, 0), blfirst = true)
# P300
avg_measures(erp; ch = "eeg", t = (0.25, 0.5), peak = :pos)
```
"""
function avg_measures(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex} = "all",
    t::Tuple{Real, Real},
    peak::Symbol = :abs,
    bl::Tuple{Real, Real} = (0, 0),
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::DataFrame
    # validate
    _check_averaged(obj)
    _check_var(peak, [:abs, :pos, :neg], "peak")
    _check_tuple(t, (obj.epoch_time[1], obj.epoch_time[end]), "t")
    bl != (0, 0) && _check_tuple(bl, (obj.epoch_time[1], obj.epoch_time[end]), "bl")

    # time point indices
    t_idx = vsearch(t[1], obj.epoch_time):vsearch(t[2], obj.epoch_time)
    length(t_idx) > 1 || throw(ArgumentError("t must span at least 2 samples."))
    bl_idx = vsearch(bl[1], obj.epoch_time):vsearch(bl[2], obj.epoch_time)

    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    ch_n = length(ch)
    # number of single epochs (epochs of other objects are not those of the average)
    ep_n = _is_avg(obj) ? nepochs(obj) - 1 : 0

    # pre-allocate output
    m = zeros(ch_n)
    se = fill(NaN, ch_n)
    pk = zeros(ch_n)
    t_pk = zeros(ch_n)
    edge = falses(ch_n)
    auc = zeros(ch_n)
    # channels whose average is not the mean of the single epochs
    differs = 0

    tw = obj.epoch_time[t_idx]
    f = peak === :abs ? abs : peak === :pos ? identity : -

    @inbounds for (idx, c) in enumerate(ch)
        # the average
        s = obj.data[c, t_idx, 1]
        bl == (0, 0) || (s .-= mean(@view(obj.data[c, bl_idx, 1])))
        m[idx] = mean(s)
        p = argmax(f.(s))
        pk[idx] = s[p]
        t_pk[idx] = tw[p]
        edge[idx] = p in (1, length(s))
        auc[idx] = Simpson.simpson(s, tw; dx = tw[2] - tw[1])

        # mean amplitudes of the single epochs
        ep_n > 1 || continue
        a = vec(mean(@view(obj.data[c, t_idx, 2:end]); dims = 1))
        bl == (0, 0) || (a .-= vec(mean(@view(obj.data[c, bl_idx, 2:end]); dims = 1)))
        sd = std(a)
        if isapprox(mean(a), m[idx]; atol = 1e-3 * sd, rtol = 1e-6)
            se[idx] = sd / sqrt(ep_n)
        else
            differs += 1
        end
    end

    differs > 0 && _warn(
        "The average is not the mean of the single epochs ($differs channel(s)), SE is not calculated; if the baseline was subtracted from the average only, give its window (bl).",
    )

    return DataFrame(
        :channel => labels(obj)[ch],
        :type    => String.(obj.header.recording[:channel_type][ch]),
        :unit    => String.(obj.header.recording[:unit][ch]),
        :n       => fill(_nave(obj), ch_n),
        :mean    => m,
        :se      => se,
        :peak    => pk,
        :t_peak  => t_pk,
        :edge    => Vector{Bool}(edge),
        :auc     => auc,
    )
end
