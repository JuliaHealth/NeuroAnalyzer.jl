export average_epochs
export average_epochs!
export sort_epochs
export sort_epochs!

"""
    average_epochs(obj; <keyword arguments>)

Average EEG, iEEG, MEG, NIRS or MEP epochs and prepend the average as epoch 1. Non-signal channels are removed. `obj.header.recording[:data_type]` is updated to `"avg"`. The average of an averaged object is calculated from its single epochs. Imported averages of several conditions, one in each epoch (HRF, see `import_snirf()`): `condition` selects the average of one condition; if the objects of several subjects are joined with `append_epochs()`, it is the average over the subjects. The number of averaged epochs is stored in the header (`obj.header.recording[:nave]`).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `bl::Tuple{Real, Real}=(0, 0)`: baseline window in seconds; when not `(0, 0)` the mean of this window is subtracted from the signal
- `blfirst::Bool=false`: when `true`, subtract the baseline from each epoch before averaging; when `false`, subtract the baseline from the averaged epoch only
- `condition::Union{Nothing, String, Vector{String}, Regex}=nothing`: average only the epochs of these condition(s) or bin(s) (epoch metadata, see `get_epochs()`, `assign_bins()`); `nothing`: all epochs
- `rejected::Bool=false`: if `true`, include the epochs marked as rejected (`obj.epochs.reject`, see `epoch_reject!()`); by default they are removed
- `plus_minus::Bool=false`: if `true`, calculate the plus-minus average (noise estimate) instead of the average, see Notes

# Returns

- `NeuroAnalyzer.NEURO`

# Notes

Plus-minus average (Schimmel 1967): the epochs are averaged with alternating signs, so that the response, which is the same in all epochs, cancels out, and the noise is reduced as much as in the average: it shows the noise that remains in the average. The signs alternate within each condition (at least 2 epochs of each condition are required), and the positive and negative epochs have the same total weight, also if their number is odd. Only epoch 1 is the plus-minus average: the single epochs are not changed, so what is calculated from them (e.g. the 95% CI of `plot_avg()`) still contains the response.

# See also

`epoch()`, `epoch_reject()`, `get_epochs()`, `sort_epochs()`, `npl()`

# Examples

```julia
e = epoch(eeg; marker_value = ["s70", "s71"], offset = 0.2, ep_len = 1)
# one condition, baseline: 200 ms before the stimulus
a = average_epochs(e; condition = "s71", bl = (-0.2, 0))
# noise of this average
n = average_epochs(e; condition = "s71", bl = (-0.2, 0), plus_minus = true)
```
"""
function average_epochs(
    obj::NA.NEURO;
    bl::Tuple{Real, Real} = (0, 0),
    blfirst::Bool = false,
    condition::Union{Nothing, String, Vector{String}, Regex} = nothing,
    rejected::Bool = false,
    plus_minus::Bool = false,
)::NA.NEURO
    # the data are replaced, not modified: they do not have to be copied
    obj_new = _copy_shared(obj)
    average_epochs!(
        obj_new; bl = bl, blfirst = blfirst, condition = condition, rejected = rejected,
        plus_minus = plus_minus,
    )

    return _own_data!(obj_new, obj)
end

"""
    average_epochs!(obj; <keyword arguments>)

Average EEG, iEEG, MEG, NIRS or MEP epochs in-place and prepend the average as epoch 1. Non-signal channels are removed. `obj.header.recording[:data_type]` is updated to `"avg"`. The average of an averaged object is calculated from its single epochs. Imported averages of several conditions, one in each epoch (HRF, see `import_snirf()`): `condition` selects the average of one condition; if the objects of several subjects are joined with `append_epochs()`, it is the average over the subjects. The number of averaged epochs is stored in the header (`obj.header.recording[:nave]`).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `bl::Tuple{Real, Real}=(0, 0)`: baseline window in seconds; when not `(0, 0)` the mean of this window is subtracted from the signal
- `blfirst::Bool=false`: when `true`, subtract the baseline from each epoch before averaging; when `false`, subtract the baseline from the averaged epoch only
- `condition::Union{Nothing, String, Vector{String}, Regex}=nothing`: average only the epochs of these condition(s) or bin(s) (epoch metadata, see `get_epochs()`, `assign_bins()`); `nothing`: all epochs
- `rejected::Bool=false`: if `true`, include the epochs marked as rejected (`obj.epochs.reject`, see `epoch_reject!()`); by default they are removed
- `plus_minus::Bool=false`: if `true`, calculate the plus-minus average (noise estimate) instead of the average, see Notes

# Returns

- `Nothing`

# Notes

Plus-minus average (Schimmel 1967): the epochs are averaged with alternating signs, so that the response, which is the same in all epochs, cancels out, and the noise is reduced as much as in the average: it shows the noise that remains in the average. The signs alternate within each condition (at least 2 epochs of each condition are required), and the positive and negative epochs have the same total weight, also if their number is odd. Only epoch 1 is the plus-minus average: the single epochs are not changed, so what is calculated from them (e.g. the 95% CI of `plot_avg()`) still contains the response.

# See also

`epoch()`, `epoch_reject()`, `get_epochs()`, `sort_epochs()`, `npl()`

# Examples

```julia
e = epoch(eeg; marker_value = ["s70", "s71"], offset = 0.2, ep_len = 1)
# one condition, baseline: 200 ms before the stimulus
average_epochs!(e; condition = "s71", bl = (-0.2, 0))
```
"""
function average_epochs!(
    obj::NA.NEURO;
    bl::Tuple{Real, Real} = (0, 0),
    blfirst::Bool = false,
    condition::Union{Nothing, String, Vector{String}, Regex} = nothing,
    rejected::Bool = false,
    plus_minus::Bool = false,
)::Nothing
    # validate
    _check_chtype(obj, _SIGNAL_CH_TYPES)

    # epochs to average: condition(s), without the rejected ones (the others are removed)
    ep_sel = get_epochs(obj; condition = condition, rejected = rejected)
    # (the average of an averaged object is not an epoch to average)
    if _is_avg(obj)
        nepochs(obj) > 1 ||
            throw(ArgumentError("OBJ contains only the average, no single epochs."))
        ep_sel = setdiff(ep_sel, 1)
    end
    isempty(ep_sel) && throw(
        ArgumentError(
            "No epochs to average" *
            (isnothing(condition) ? "" : " for condition $(repr(condition))") *
            (rejected ? "." : " (rejected epochs are excluded)."),
        ),
    )
    # weights of the epochs in the plus-minus average
    pm = plus_minus ? _pm_weights(_epochs_table(obj).condition[ep_sel]) : nothing
    n0 = length(obj.history)
    length(ep_sel) < nepochs(obj) && keep_epoch!(obj; ep = ep_sel)

    # signal channels (get_channel(; type) returns names)
    # (EEG-like, MEG and NIRS optical and derived channels; also of several types, e.g. EEG
    # recorded with NIRS)
    sig_ch = labels(obj)[in(_SIGNAL_CH_TYPES).(obj.header.recording[:channel_type])]
    isempty(sig_ch) && throw(ArgumentError("OBJ does not contain signal channels."))
    nchannels(obj) > length(sig_ch) && _warn("Non-signal channels will be removed.")
    # non-signal channels are removed
    nchannels(obj) > length(sig_ch) && keep_channel!(obj; ch = sig_ch)

    # remove baseline prior to averaging
    bl_samples = if bl != (0, 0)
        _check_tuple(bl, (obj.epoch_time[1], obj.epoch_time[end]), "bl")
        (vsearch(bl[1], obj.epoch_time), vsearch(bl[2], obj.epoch_time))
    else
        nothing
    end

    # one epoch that already is an average (hemodynamic response function of one condition, see
    # import_snirf()): there are no single epochs
    if nepochs(obj) == 1 &&
       all(startswith("nirs_hrf_"), obj.header.recording[:channel_type])
        isnothing(bl_samples) || (obj.data = _remove_dc(obj.data, bl_samples))
        obj.header.recording[:data_type] = "avg"
        _history!(
            obj, "average_epochs", (; bl, blfirst, condition, rejected, plus_minus);
            from = n0,
        )
        return nothing
    end

    # subtract baseline from each epoch before averaging (pre-average correction)
    if blfirst && !isnothing(bl_samples)
        obj.data = _remove_dc(obj.data, bl_samples)
    end

    # epoch metadata: the average epoch has the condition and source of the averaged
    # epochs (if they are the same), no onset (NaN)
    ep_tbl = _epochs_table(obj)
    _uq(x) = length(unique(x)) == 1 ? x[1] : join(unique(x), ";")
    obj.epochs = vcat(
        DataFrame(
            :condition => _uq(ep_tbl.condition),
            :source    => _uq(ep_tbl.source),
            :reject    => false,
            :onset     => NaN,
        ),
        ep_tbl;
        cols = :union,
    )

    # (other columns, e.g. the stimulation intensity: the value if it is the same in all epochs)
    for k in setdiff(names(ep_tbl), ["condition", "source", "reject", "onset"])
        allequal(ep_tbl[!, k]) || continue
        obj.epochs[1, k] = ep_tbl[1, k]
        any(ismissing, obj.epochs[!, k]) || DataFrames.disallowmissing!(obj.epochs, k)
    end

    # (average of selected bins: named after them)
    if !isnothing(condition)
        b = Base.filter(x -> _bin_match(x, condition), _bin_names(ep_tbl))
        if !isempty(b)
            obj.epochs[1, :condition] = obj.epochs[1, :bins] = join(b, ";")
            DataFrames.disallowmissing!(obj.epochs, :bins; error = false)
        end
    end

    # prepend the trial average as epoch 1; original epochs follow
    # (a new array, `obj.data` is not modified: average_epochs() shares it with its input)
    obj.header.recording[:nave] = nepochs(obj)
    data = Array{Float64, 3}(undef, nchannels(obj), epoch_len(obj), nepochs(obj) + 1)
    data[:, :, 1] =
        plus_minus ? reshape(obj.data, :, nepochs(obj)) * pm : mean(obj.data; dims = 3)
    copyto!(data, length(@view(data[:, :, 1])) + 1, obj.data, 1, length(obj.data))
    obj.data = data

    obj.header.recording[:data_type] = "avg"
    obj.time_pts, obj.epoch_time = _get_t(obj)

    # subtract baseline from the averaged epoch only (post-average correction)
    if !blfirst && !isnothing(bl_samples)
        obj.data[:, :, 1] = _remove_dc(obj.data[:, :, [1]], bl_samples)
    end

    # markers (in seconds) follow their epochs, which are shifted by the prepended average epoch
    obj.markers[!, :start] .+= n2t(size(obj.data, 2), sr(obj))

    _history!(
        obj, "average_epochs", (; bl, blfirst, condition, rejected, plus_minus);
        from = n0,
    )

    return nothing
end

# weights of the epochs in the plus-minus average: alternating signs within each condition, so
# that the response of each condition cancels out; the sum of the absolute weights is 1
function _pm_weights(condition::AbstractVector)::Vector{Float64}
    n = length(condition)
    w = zeros(n)
    for c in unique(condition)
        idx = findall(==(c), condition)
        length(idx) >= 2 || throw(
            ArgumentError(
                "The plus-minus average requires ≥ 2 epochs" *
                (isempty(c) ? "." : " of each condition (condition $(repr(c)): 1 epoch)."),
            ),
        )
        for (s, k) in ((1, idx[1:2:end]), (-1, idx[2:2:end]))
            w[k] .= s * length(idx) / (2 * n * length(k))
        end
    end
    return w
end

"""
    sort_epochs(obj; <keyword arguments>)

Sort epochs 2:end of an averaged object according to a permutation vector. Epoch 1 (the average) is always kept in place.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object (must be averaged, see `average_epochs()`)
- `s::Vector{Int64}`: permutation vector of length `nepochs(obj) - 1`; values must be in `2:nepochs(obj)` to avoid overwriting the average epoch

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`average_epochs()`
"""
function sort_epochs(obj::NA.NEURO; s::Vector{Int64})::NA.NEURO
    obj_new = deepcopy(obj)
    sort_epochs!(obj_new; s = s)

    return obj_new
end

"""
    sort_epochs!(obj; <keyword arguments>)

Sort epochs 2:end of an averaged object in-place according to a permutation vector. Epoch 1 (the average) is always kept in place.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object (must be averaged, see `average_epochs()`); modified in-place
- `s::Vector{Int64}`: permutation vector of length `nepochs(obj) - 1`; values must be in `2:nepochs(obj)` to avoid overwriting the average epoch

# Returns

- `Nothing`

# See also

`average_epochs()`
"""
function sort_epochs!(obj::NA.NEURO; s::Vector{Int64})::Nothing
    # validate
    _check_datatype(obj, "avg")
    length(s) == nepochs(obj) - 1 ||
        throw(
            ArgumentError(
                "Length of s must be $(nepochs(obj) - 1) (number of non-average epochs).",
            ),
        )

    all(i -> 2 <= i <= nepochs(obj), s) ||
        throw(
            ArgumentError(
                "All values in s must be in 2:$(nepochs(obj)); epoch 1 is the average and cannot be reordered.",
            ),
        )
    allunique(s) || throw(ArgumentError("s must be a permutation (no repeated epochs)."))

    obj.data[:, :, 2:end] = obj.data[:, :, s]
    obj.epochs = _epochs_table(obj)[vcat(1, s), :]

    # markers move with their epochs: epoch s[i] becomes epoch i + 1
    ep_len = epoch_len(obj)
    new_pos = Dict(e => i + 1 for (i, e) in enumerate(s))
    obj.markers = _remap_markers(
        obj.markers,
        sr(obj),
        q -> begin
            e = (q - 1) ÷ ep_len + 1
            e == 1 ? q : (new_pos[e] - 1) * ep_len + (q - 1) % ep_len + 1
        end,
    )
    _history!(obj, "sort_epochs", (; s))

    return nothing
end
