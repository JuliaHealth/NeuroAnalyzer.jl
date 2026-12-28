export erp_peaks
export amp_at
export avgamp_at
export maxamp_at
export minamp_at
export erp_auc

# error if epoch 1 of `obj` is not an average: ERP, ERF and MEP objects, NIRS objects
# averaged by average_epochs() or imported as averages (onset of the epoch: NaN)
function _check_averaged(obj::NA.NEURO)::Nothing
    _check_datatype(obj, ["erp", "erf", "mep", "nirs"])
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
    erp_peaks(obj)

Detect the positive and negative peak of each channel's ERP/ERF/MEP or averaged NIRS response (epoch 1).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object: ERP, ERF, MEP or NIRS averaged with `average_epochs()`

# Returns

- `Matrix{Int64}`: shape `(channels, 2)` - column 1 is the positive peak sample index, column 2 is the negative peak sample index

# See also

`amp_at()`, `avgamp_at()`, `maxamp_at()`, `minamp_at()`, `plot_erp()`, `erp_auc()`, `average_epochs()`

# Examples

```julia
erp = average_epochs(epoch(eeg; marker_value = "s70", offset = 0.2, ep_len = 1))
p = erp_peaks(erp)
# latencies of the positive peaks (s)
erp.epoch_time[p[:, 1]]
```
"""
function erp_peaks(obj::NA.NEURO)::Matrix{Int64}
    # validate
    _check_averaged(obj)

    # number of channels
    ch_n = size(obj, 1)

    #  pre-allocate output
    p = zeros(ch_n, 2)

    @inbounds Threads.@threads for ch_idx = 1:ch_n
        s = @view obj.data[ch_idx, :, 1]
        # positive peak: sample index of maximum
        p[ch_idx, 1] = argmax(s)
        # negative peak: sample index of minimum
        p[ch_idx, 2] = argmin(s)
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

`avgamp_at()`, `maxamp_at()`, `minamp_at()`, `erp_peaks()`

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

`amp_at()`, `maxamp_at()`, `minamp_at()`, `erp_peaks()`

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

`amp_at()`, `avgamp_at()`, `minamp_at()`, `erp_peaks()`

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

`amp_at()`, `avgamp_at()`, `maxamp_at()`, `erp_peaks()`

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
    erp_auc(obj; <keyword arguments>)

Compute area under curve of an ERP/ERF/MEP or an averaged NIRS response (epoch 1).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object: ERP, ERF, MEP or NIRS averaged with `average_epochs()`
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

`erp_peaks()`, `avgamp_at()`

# Examples

```julia
erp = average_epochs(epoch(eeg; marker_value = "s70", offset = 0.2, ep_len = 1))
a = erp_auc(erp; ch = "eeg", seg = (0.1, 0.3))
```
"""
function erp_auc(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    seg::Tuple{Real, Real} = (obj.epoch_time[1], obj.epoch_time[end]),
    type::Symbol = :all,
    exclude_bad_channels::Bool = NA.exclude_bad_channels,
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
