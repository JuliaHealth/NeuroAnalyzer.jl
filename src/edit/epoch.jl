export epoch
export epoch!
export epoch_ts
export epoch_ts!
export subepoch
export subepoch!

"""
    epoch(obj; <keyword arguments>)

Return a copy of `obj` split into epochs.

Epochs are created either by splitting at marker positions (when `marker_value` or `bins` is specified) or by dividing the signal into fixed-length windows (`ep_len`). Marker-based epochs get a condition label (epoch metadata, `obj.epochs.condition`; see `get_epochs()`, `epoch_conditions()`). The extra columns of their markers (e.g. `trial_type` of BIDS events, `response_time` and `correct`, see `match_responses()`) are copied to the epoch metadata. The onsets of the epochs in the recording (`obj.epochs.onset`) include the pauses of the recording if their length is known (`boundary` markers `"gap: … s"`).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must be continuous (1 epoch)
- `marker_value::Union{String, Vector{String}, Regex}=""`: value(s) of the markers to split at: one value, a list of values or a regular expression (e.g. `r"^s7"`); if empty, split by `ep_len`
- `marker_type::String=""`: if not empty, only markers of this type are used (e.g. `"stim"`, so that an annotation with the same value is not used)
- `bins::Union{Nothing, Symbol, String, Vector{String}}=nothing`: instead of `marker_value`: split at the events (markers) of these bins (see `assign_bins()`): `:all` or name(s) of the bins; an event in several bins gives one epoch, its bins are stored in the epoch metadata (`obj.epochs.bins`)
- `offset::Real=0`: time offset in seconds for marker-based epoching (each epoch begins at `marker_time - offset`)
- `ep_len::Union{Real, Nothing}=nothing`: epoch length in seconds
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true`, epochs that overlap a bad segment (marker of type `"BAD"`, also one that begins before the epoch) of all channels are skipped, epochs that overlap a bad segment of some channels are marked as rejected (`obj.epochs.reject`) (default: the `exclude_bad_segments` preference, see `set_exclude_bad_segments()`)
- `reject::Union{Nothing, Real, AbstractDict}=nothing`: epochs with a peak-to-peak amplitude above this threshold in at least one channel are skipped; a number (for the signal channels, which must be of one type, e.g. the EEG channels) or a dictionary of channel types and thresholds (e.g. `Dict("eeg" => 150, "eog" => 250)`), in the units of the channels (e.g. μV); channels marked as bad are not checked
- `flat::Union{Nothing, Real, AbstractDict}=nothing`: epochs with a peak-to-peak amplitude below this threshold in at least one channel are skipped (flat signal); as `reject`
- `condition::Union{String, AbstractDict}="value"`: condition label of each marker-based epoch (`obj.epochs.condition`): the name of a marker column (`"value"`, `"type"` or an extra column, e.g. `"trial_type"` of BIDS events) or a dictionary of marker values and condition labels (e.g. `Dict("s70" => "face", "s71" => "face", "s130" => "house")`; values not in the dictionary are their own labels)
- `overlap::Real=0`: overlap of consecutive fixed-length epochs in seconds (0 ≤ `overlap` < `ep_len`); markers inside the overlapping parts appear in each epoch; for marker-based epoching only with `split = true`
- `split::Bool=false`: if `true`, long markers (e.g. sleep stages, periods with eyes open or closed) are split into epochs of `ep_len` seconds (with `overlap`), beginning at the start of the marker: each epoch gets the condition label of its marker, a last part shorter than `ep_len` and markers shorter than `ep_len` are left out; the markers of the output are parts of the original ones, one for each epoch; `offset` must be 0

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# See also

`merge_epochs()`, `subepoch()`, `epoch_ts()`, `get_epochs()`, `epoch_reject()`, `average_epochs()`, `match_responses()`, `assign_bins()`

# Examples

```julia
# fixed length
e = epoch(eeg; ep_len = 10)
```

```julia
# from 0.2 s before to 0.8 s after the stimuli
e = epoch(eeg; marker_value = ["s70", "s71"], offset = 0.2, ep_len = 1)
```

```julia
# epochs of the events in bins
eeg = assign_bins(eeg, bin("target after standard", "s71"; prev = "s70"))
e = epoch(eeg; bins = :all, offset = 0.2, ep_len = 1)
```

```julia
# epochs of 2 s within long markers
e = epoch(eeg; marker_value = "eyes closed", ep_len = 2, split = true)
```
"""
function epoch(
    obj::NA.NEURO;
    marker_value::Union{String, Vector{String}, Regex} = "",
    marker_type::String = "",
    bins::Union{Nothing, Symbol, String, Vector{String}} = nothing,
    offset::Real = 0,
    ep_len::Union{Real, Nothing} = nothing,
    overlap::Real = 0,
    split::Bool = false,
    condition::Union{String, AbstractDict} = "value",
    exclude_bad_segments::Bool = _exclude_bad_segments(),
    reject::Union{Nothing, Real, AbstractDict} = nothing,
    flat::Union{Nothing, Real, AbstractDict} = nothing,
)::NA.NEURO
    # the data are replaced, not modified: they do not have to be copied
    obj_new = _copy_shared(obj)
    epoch!(
        obj_new;
        marker_value = marker_value,
        marker_type = marker_type,
        bins = bins,
        offset = offset,
        ep_len = ep_len,
        overlap = overlap,
        split = split,
        condition = condition,
        exclude_bad_segments = exclude_bad_segments,
        reject = reject,
        flat = flat,
    )

    return _own_data!(obj_new, obj)
end

"""
    epoch!(obj; <keyword arguments>)

Split `obj` into epochs in-place.

Epochs are created either by splitting at marker positions (when `marker_value` or `bins` is specified) or by dividing the signal into fixed-length windows (`ep_len`). Marker-based epochs get a condition label (epoch metadata, `obj.epochs.condition`; see `get_epochs()`, `epoch_conditions()`). The extra columns of their markers (e.g. `trial_type` of BIDS events, `response_time` and `correct`, see `match_responses()`) are copied to the epoch metadata. The onsets of the epochs in the recording (`obj.epochs.onset`) include the pauses of the recording if their length is known (`boundary` markers `"gap: … s"`).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must be continuous (1 epoch); modified in-place
- `marker_value::Union{String, Vector{String}, Regex}=""`: value(s) of the markers to split at: one value, a list of values or a regular expression (e.g. `r"^s7"`); if empty, split by `ep_len`
- `marker_type::String=""`: if not empty, only markers of this type are used (e.g. `"stim"`, so that an annotation with the same value is not used)
- `bins::Union{Nothing, Symbol, String, Vector{String}}=nothing`: instead of `marker_value`: split at the events (markers) of these bins (see `assign_bins()`): `:all` or name(s) of the bins; an event in several bins gives one epoch, its bins are stored in the epoch metadata (`obj.epochs.bins`)
- `offset::Real=0`: time offset in seconds for marker-based epoching (each epoch begins at `marker_time - offset`)
- `ep_len::Union{Real, Nothing}=nothing`: epoch length in seconds
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true`, epochs that overlap a bad segment (marker of type `"BAD"`, also one that begins before the epoch) of all channels are skipped, epochs that overlap a bad segment of some channels are marked as rejected (`obj.epochs.reject`) (default: the `exclude_bad_segments` preference, see `set_exclude_bad_segments()`)
- `reject::Union{Nothing, Real, AbstractDict}=nothing`: epochs with a peak-to-peak amplitude above this threshold in at least one channel are skipped; a number (for the signal channels, which must be of one type, e.g. the EEG channels) or a dictionary of channel types and thresholds (e.g. `Dict("eeg" => 150, "eog" => 250)`), in the units of the channels (e.g. μV); channels marked as bad are not checked
- `flat::Union{Nothing, Real, AbstractDict}=nothing`: epochs with a peak-to-peak amplitude below this threshold in at least one channel are skipped (flat signal); as `reject`
- `condition::Union{String, AbstractDict}="value"`: condition label of each marker-based epoch (`obj.epochs.condition`): the name of a marker column (`"value"`, `"type"` or an extra column, e.g. `"trial_type"` of BIDS events) or a dictionary of marker values and condition labels (e.g. `Dict("s70" => "face", "s71" => "face", "s130" => "house")`; values not in the dictionary are their own labels)
- `overlap::Real=0`: overlap of consecutive fixed-length epochs in seconds (0 ≤ `overlap` < `ep_len`); markers inside the overlapping parts appear in each epoch; for marker-based epoching only with `split = true`
- `split::Bool=false`: if `true`, long markers (e.g. sleep stages, periods with eyes open or closed) are split into epochs of `ep_len` seconds (with `overlap`), beginning at the start of the marker: each epoch gets the condition label of its marker, a last part shorter than `ep_len` and markers shorter than `ep_len` are left out; the markers of the output are parts of the original ones, one for each epoch; `offset` must be 0

# Returns

- `Nothing`

# See also

`merge_epochs()`, `subepoch()`, `epoch_ts()`, `get_epochs()`, `epoch_reject()`, `average_epochs()`, `match_responses()`, `assign_bins()`

# Examples

```julia
# fixed length
epoch!(eeg; ep_len = 10)
```

```julia
# from 0.2 s before to 0.8 s after the stimuli
epoch!(eeg; marker_value = ["s70", "s71"], offset = 0.2, ep_len = 1)
```

```julia
# epochs of the events in bins
assign_bins!(eeg, bin("target after standard", "s71"; prev = "s70"))
epoch!(eeg; bins = :all, offset = 0.2, ep_len = 1)
```

```julia
# epochs of 2 s within long markers
epoch!(eeg; marker_value = "eyes closed", ep_len = 2, split = true)
```
"""
function epoch!(
    obj::NA.NEURO;
    marker_value::Union{String, Vector{String}, Regex} = "",
    marker_type::String = "",
    bins::Union{Nothing, Symbol, String, Vector{String}} = nothing,
    offset::Real = 0,
    ep_len::Union{Real, Nothing} = nothing,
    overlap::Real = 0,
    split::Bool = false,
    condition::Union{String, AbstractDict} = "value",
    exclude_bad_segments::Bool = _exclude_bad_segments(),
    reject::Union{Nothing, Real, AbstractDict} = nothing,
    flat::Union{Nothing, Real, AbstractDict} = nothing,
)::Nothing
    # validate
    nepochs(obj) == 1 ||
        throw(ArgumentError("epoch() must be applied to continuous object."))
    overlap >= 0 || throw(ArgumentError("overlap must be ≥ 0."))
    # marker-based epoching
    by_marker = !(marker_value isa String && marker_value == "")
    if !isnothing(bins)
        by_marker &&
            throw(ArgumentError("bins and marker_value cannot be used together."))
        bins isa Symbol && _check_var(bins, [:all], "bins")
        by_marker = true
    end
    marker_value isa Vector && isempty(marker_value) &&
        throw(ArgumentError("marker_value must not be an empty list."))
    !split || by_marker ||
        throw(ArgumentError("split requires marker_value or bins."))
    !split || offset == 0 ||
        throw(ArgumentError("offset must be 0 with split = true."))
    overlap == 0 || ((!by_marker || split) && !isnothing(ep_len)) ||
        throw(
            ArgumentError(
                "overlap can only be used for fixed-length epoching (ep_len) or with split = true.",
            ),
        )
    overlap == 0 || overlap < ep_len ||
        throw(ArgumentError("overlap must be < ep_len."))

    # thresholds are checked before the signal is epoched
    _ptp_thresholds(obj, reject, "reject")
    _ptp_thresholds(obj, flat, "flat")

    # epoch metadata of the continuous signal: onset of its first sample in the original
    # recording and its source
    ep_tbl = _epochs_table(obj)
    # markers of the continuous signal (bad segments are checked against them)
    mrk0   = copy(obj.markers)
    gaps   = _boundary_gaps(mrk0, sr(obj))
    onset0 = ep_tbl[1, :onset]
    source = ep_tbl[1, :source]
    fs     = sr(obj)

    if by_marker
        # marker-based epoching
        _has_markers(obj) || throw(ArgumentError("OBJ does not contain markers."))
        isnothing(ep_len) &&
            throw(ArgumentError("ep_len must be specified for marker-based epoching."))

        mrk_sel = _marker_select(obj.markers, marker_value, marker_type)
        if isnothing(bins)
            any(mrk_sel) || throw(
                ArgumentError(
                    "Marker $(repr(marker_value))" *
                    (marker_type == "" ? "" : " of type '$marker_type'") *
                    " not found.",
                ),
            )
        else
            # events of the bins
            mrk_bins = _bins(obj.markers)
            bin_all = _bin_names(obj.markers)
            isempty(bin_all) &&
                throw(ArgumentError("OBJ has no events in bins, see assign_bins()."))
            bin_sel = bins isa Symbol ? bin_all : bins isa String ? [bins] : bins
            for b in bin_sel
                b in bin_all || throw(
                    ArgumentError(
                        "Bin $(repr(b)) not found or without events; bins: $(join(bin_all, ", ")).",
                    ),
                )
            end
            mrk_sel .&= [any(in(bin_sel), b) for b in mrk_bins]
            any(mrk_sel) ||
                throw(ArgumentError("No events of type '$marker_type' in the bins."))
            # (only the selected bins are kept)
            mrk0[!, :bins] = [join(filter(in(bin_sel), b), ";") for b in mrk_bins]
        end
        # condition label of each selected marker
        mrk_cond = _marker_conditions(obj.markers, condition)
        mrk_idx  = findall(mrk_sel)
        # remove markers that would begin before the signal start
        mrk_idx   = [idx for idx in mrk_idx if obj.markers[idx, :start] - offset >= obj.time_pts[1]]
        mrk_start = obj.markers[mrk_idx, :start]
        mrk_len   = obj.markers[mrk_idx, :length]

        isempty(mrk_start) && throw(
            ArgumentError(
                "No markers remain after applying offset; all markers fall before signal start.",
            ),
        )

        split || offset + ep_len >= maximum(mrk_len) ||
            throw(
                ArgumentError(
                    "offset + ep_len must be ≥ $(maximum(mrk_len)) (maximum marker length); to split long markers into epochs use split = true.",
                ),
            )

        # 1-based sample number of each marker (a marker at t = 0 s is sample 1)
        mrk_smp = t2s.(mrk_start, fs)
        # long markers: each epoch within a marker is regarded as a marker
        if split
            mrk_smp, mrk_idx =
                _split_markers(obj.markers, mrk_idx, ep_len, overlap, signal_len(obj), fs)
        end
        mrk_tbl =
            split ? obj.markers[setdiff(1:nrow(obj.markers), mrk_idx), :] : obj.markers
        epochs, mrk_new = _make_epochs_bymarkers(
            obj.data;
            marker       = "",
            markers      = deepcopy(mrk_tbl),
            marker_start = mrk_smp,
            offset       = t2n(offset, fs),
            ep_len       = t2n(ep_len, fs),
            fs           = fs,
        )
        if split
            # parts of the split markers, one for each epoch
            m = deepcopy(obj.markers[mrk_idx, :])
            m[!, :start] = s2t.((0:(nrow(m) - 1)) .* t2n(ep_len, fs) .+ 1, fs)
            m[!, :length] .= Float64(ep_len)
            mrk_new = sort!(vcat(m, mrk_new), :start)
        end
        obj.markers = mrk_new
        # first samples of the epochs kept by _make_epochs_bymarkers (epochs that fall,
        # even partially, outside the signal are dropped)
        ep_starts = mrk_smp .- t2n(offset, fs)
        ep_keep =
            (ep_starts .>= 1) .& (ep_starts .+ t2n(ep_len, fs) .- 1 .<= signal_len(obj))
        ep_starts = ep_starts[ep_keep]
        ep_cond = mrk_cond[mrk_idx][ep_keep]
        ep_mrk = mrk_idx[ep_keep]

    else
        # fixed-length epoching
        ep_n_smp = signal_len(obj)
        if !isnothing(ep_len)
            ep_len <= signal_len(obj) / sr(obj) || throw(
                ArgumentError(
                    "ep_len must be ≤ signal length ($(signal_len(obj) / sr(obj)) s).",
                ),
            )
            ep_n_smp = round(Int64, ep_len * sr(obj))
        end

        ovl_n = round(Int64, overlap * sr(obj))
        if ovl_n == 0
            epochs = _make_epochs(obj.data; ep_len = ep_n_smp)
            ep_starts = collect(1:ep_n_smp:(ep_n_smp * (size(epochs, 3) - 1) + 1))

            # remove markers that fall outside the new epoch grid (trailing samples are dropped)
            n_total = size(epochs, 2) * size(epochs, 3)
            obj.markers = _remap_markers(
                obj.markers, sr(obj), s -> 1 <= s <= n_total ? s : nothing,
            )
        else
            ovl_n < ep_n_smp || throw(
                ArgumentError(
                    "overlap must be < ep_len ($(ep_n_smp) samples after rounding).",
                ),
            )
            # windows start every (ep_len - overlap) samples; trailing samples that do not
            # fill a complete window are dropped
            step = ep_n_smp - ovl_n
            ep_starts = collect(1:step:(signal_len(obj) - ep_n_smp + 1))
            epochs, obj.markers = _make_epochs_bymarkers(
                obj.data;
                marker       = "",
                markers      = deepcopy(obj.markers),
                marker_start = ep_starts,
                offset       = 0,
                ep_len       = ep_n_smp,
                fs           = sr(obj),
            )
        end
        # (condition of the signal, e.g. of a block cropped by markers)
        ep_cond = fill(ep_tbl[1, :condition], length(ep_starts))
        ep_mrk = Int64[]
    end

    size(epochs, 3) == length(ep_starts) ||
        throw(ArgumentError("Internal error: epochs and their onsets do not match."))
    obj.data = epochs
    obj.epochs = DataFrame(
        :condition => ep_cond,
        :source    => fill(source, length(ep_starts)),
        :reject    => falses(length(ep_starts)),
        # (with the pauses of the recording before each epoch)
        :onset     => [onset0 + (s - 1) / fs + _gap_time(gaps, 1, s) for s in ep_starts],
    )
    # extra columns of the markers (e.g. response_time), without the empty ones
    for c in _marker_extra_cols(mrk0)
        (isempty(ep_mrk) || c in names(obj.epochs)) && continue
        x = mrk0[ep_mrk, c]
        c == "bins" && (x = coalesce.(x, ""))
        all(y -> ismissing(y) || (c == "bins" && isempty(y)), x) && continue
        obj.epochs[!, c] = any(ismissing, x) ? x : DataFrames.disallowmissing(x)
    end
    _check_bin_names(ep_cond, _bins(obj.epochs))
    obj.time_pts, obj.epoch_time = _get_t(obj)
    obj.epoch_time .-= offset

    _history!(
        obj,
        "epoch",
        (;
            marker_value,
            marker_type,
            bins,
            offset,
            ep_len,
            overlap,
            split,
            condition,
            exclude_bad_segments,
            reject,
            flat,
        ),
    )
    # epochs skipped below are part of this call (not recorded as delete_epoch())
    n0 = length(obj.history)

    # bad segments of the continuous signal (markers of type "BAD"; also those that begin
    # before an epoch, whose markers are not kept in the epochs): epochs overlapping a bad
    # segment of all channels are skipped, epochs overlapping a bad segment of some
    # channels are marked as rejected
    if exclude_bad_segments
        n_ep = size(obj.data, 2)
        drop = Int64[]
        rej = Int64[]
        for m in eachrow(mrk0)
            m[:type] == "BAD" || continue
            m1 = t2s(m[:start], fs)
            m2 = max(m1, round(Int64, (m[:start] + m[:length]) * fs))
            for (k, s0) in enumerate(ep_starts)
                (m1 <= s0 + n_ep - 1 && m2 >= s0) || continue
                push!(isempty(m[:channel]) ? drop : rej, k)
            end
        end
        drop = sort(unique(drop))
        rej = setdiff(unique(rej), drop)
        obj.epochs[rej, :reject] .= true
        !isempty(rej) && _info(
            "$(length(rej)) epoch(s) with bad segments of some channels marked as rejected",
        )
        if !isempty(drop)
            length(drop) < nepochs(obj) ||
                throw(ArgumentError("All epochs overlap bad segments."))
            # (delete_epoch!() keeps the epoch time axis, i.e. the offset)
            delete_epoch!(obj; ep = drop)
            _info("$(length(drop)) epoch(s) overlapping bad segments skipped")
        end
    end

    # peak-to-peak amplitude thresholds (as reject/flat of MNE-Python)
    if !isnothing(reject) || !isnothing(flat)
        r = _ptp_bad_epochs(obj, reject, flat)
        if !isempty(r.ep)
            length(r.ep) < nepochs(obj) || throw(
                ArgumentError("All epochs exceed the reject or flat thresholds."),
            )
            delete_epoch!(obj; ep = r.ep)
        end
        _info(
            "$(length(r.ep)) epoch(s) skipped: $(r.n_reject) above reject, $(r.n_flat) below flat (peak-to-peak)",
        )
    end
    length(obj.history) > n0 && deleteat!(obj.history, (n0 + 1):length(obj.history))

    return nothing
end

"""
    epoch_ts(obj; <keyword arguments>)

Return a copy of `obj` with the epoch time axis shifted by `ts` seconds.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ts::Real`: time shift in seconds (positive → later start, negative → earlier start)

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# See also

`subepoch()`, `epoch()`

# Examples

```julia
e = epoch(eeg; ep_len = 10)
# epoch time: -2 … 8 s
e = epoch_ts(e; ts = -2)
```
"""
function epoch_ts(obj::NA.NEURO; ts::Real)::NA.NEURO
    obj_new = deepcopy(obj)
    epoch_ts!(obj_new; ts = ts)

    return obj_new
end

"""
    epoch_ts!(obj; <keyword arguments>)

Shift the epoch time axis by `ts` seconds in-place.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ts::Real`: time shift in seconds (positive → later start, negative → earlier start)

# Returns

- `Nothing`

# See also

`subepoch()`, `epoch()`

# Examples

```julia
e = epoch(eeg; ep_len = 10)
# epoch time: -2 … 8 s
epoch_ts!(e; ts = -2)
```
"""
function epoch_ts!(obj::NA.NEURO; ts::Real)::Nothing
    obj.epoch_time .+= ts
    _history!(obj, "epoch_ts", (; ts))

    return nothing
end

"""
    subepoch(obj; <keyword arguments>)

Return a copy of `obj` trimmed to a sub-range within each epoch.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ep_start::Real`: sub-epoch start in seconds (relative to epoch start)
- `ep_end::Real`: sub-epoch end in seconds (relative to epoch start)

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# See also

`epoch_ts()`, `epoch()`

# Examples

```julia
e = epoch(eeg; ep_len = 10)
e = subepoch(e; ep_start = 2, ep_end = 4)
```
"""
function subepoch(
    obj::NA.NEURO;
    ep_start::Real,
    ep_end::Real,
)::NA.NEURO
    # the data are replaced, not modified: they do not have to be copied
    obj_new = _copy_shared(obj)
    subepoch!(obj_new; ep_start = ep_start, ep_end = ep_end)

    return _own_data!(obj_new, obj)
end

"""
    subepoch!(obj; <keyword arguments>)

Trim each epoch to a sub-range in-place.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ep_start::Real`: sub-epoch start in seconds (relative to epoch start)
- `ep_end::Real`: sub-epoch end in seconds (relative to epoch start)

# Returns

- `Nothing`

# See also

`epoch_ts()`, `epoch()`

# Examples

```julia
e = epoch(eeg; ep_len = 10)
subepoch!(e; ep_start = 2, ep_end = 4)
```
"""
function subepoch!(
    obj::NA.NEURO;
    ep_start::Real,
    ep_end::Real,
)::Nothing
    # validate
    ep_time = obj.epoch_time
    ep_start >= ep_time[1] || throw(ArgumentError("ep_start must be ≥ $(ep_time[1])."))
    ep_end <= ep_time[end] || throw(ArgumentError("ep_end must be ≤ $(ep_time[end])."))
    ep_start < ep_end || throw(ArgumentError("ep_start must be < ep_end."))

    ep_start_idx = vsearch(ep_start, ep_time)
    ep_end_idx   = vsearch(ep_end, ep_time)
    # epoch length before trimming (needed to remap the markers)
    l_old = epoch_len(obj)

    obj.data = obj.data[:, ep_start_idx:ep_end_idx, :]
    obj.epoch_time = ep_time[ep_start_idx:ep_end_idx]
    # epoch onsets: first retained sample of each epoch (with the pauses before it)
    obj.epochs = copy(_epochs_table(obj))
    gaps = _boundary_gaps(obj.markers, sr(obj))
    for ep in axes(obj.epochs, 1)
        s1 = (ep - 1) * l_old + 1
        obj.epochs[ep, :onset] +=
            (ep_start_idx - 1) / sr(obj) + _gap_time(gaps, s1, s1 + ep_start_idx - 1)
    end
    obj.time_pts, _ = _get_t(obj)

    # markers: keep those within the retained window of their epoch and move
    # them to the corresponding sample of the trimmed epoch
    l_new = ep_end_idx - ep_start_idx + 1
    obj.markers = _remap_markers(
        obj.markers,
        sr(obj),
        s -> begin
            ep = (s - 1) ÷ l_old
            w = (s - 1) % l_old + 1
            ep_start_idx <= w <= ep_end_idx ? ep * l_new + w - ep_start_idx + 1 : nothing
        end,
    )

    _history!(obj, "subepoch", (; ep_start, ep_end))

    return nothing
end
