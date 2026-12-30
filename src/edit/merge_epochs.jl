export merge_epochs
export merge_epochs!

"""
    merge_epochs(obj; <keyword arguments>)

Merge the epochs of an epoched object into one continuous signal, e.g. for functions that require a continuous object. The epochs are placed one after another; their joints are marked with markers of type `"boundary"` (value `"epoch"`, the first sample of the next epoch), so that filters and the analyses that respect boundaries do not run across them.

Rejected epochs (`obj.epochs.reject`) are kept and marked as bad segments (markers of type `"BAD"`, value `"rejected"`). Markers are kept; markers longer than their epoch are cut at its end, unless the next epoch is its continuation in the recording.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must be epoched (≥ 2 epochs), not ERP/ERF
- `boundaries::Symbol=:all`: joints to be marked:
    - `:all`: all joints
    - `:gaps`: not those between epochs that are consecutive in the recording (same source, the next epoch begins where the previous one ends; `obj.epochs.source`, `obj.epochs.onset`), e.g. fixed-length epochs of which some were deleted; do not use it if the epochs were modified separately (e.g. baseline correction, detrending) or if their onsets are not known (epochs imported without onsets have the onsets of consecutive epochs)
- `epoch_markers::Bool=false`: if `true`, add a marker of type `"epoch"` for each epoch: its value is the condition of the epoch (`"epoch"` if it has none), its length is the length of the epoch

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object (1 epoch)

# Notes

- The time axis of the merged signal begins at 0, its condition and source are those of the epochs if they are the same in all of them, its onset is that of the first epoch.
- Epochs separated only by a pause of the recording of a known length (`boundary` marker `"gap: … s"`) are consecutive; the marker of the pause is kept.
- Merging does not restore the original recording: the parts between the epochs are missing, and the parts shared by overlapping epochs are repeated (there is a warning).
- By default `filter()` filters each part between boundaries separately, so merging does not make filtering of short epochs possible. To remove the steps of the signal at the joints, use `repair_boundaries()`.

# See also

`epoch()`, `join_epochs()`, `append_epochs()`, `repair_boundaries()`

# Examples

```julia
e = epoch(eeg; marker_value = ["s70", "s71"], offset = 0.5, ep_len = 2)
c = merge_epochs(e; epoch_markers = true)
# the same epochs
e = epoch(c; marker_value = ["s70", "s71"], marker_type = "epoch", ep_len = 2)
```
"""
function merge_epochs(
    obj::NA.NEURO;
    boundaries::Symbol = :all,
    epoch_markers::Bool = false,
)::NA.NEURO
    obj_new = deepcopy(obj)
    merge_epochs!(obj_new; boundaries = boundaries, epoch_markers = epoch_markers)

    return obj_new
end

"""
    merge_epochs!(obj; <keyword arguments>)

Merge the epochs of an epoched object into one continuous signal in-place, e.g. for functions that require a continuous object. The epochs are placed one after another; their joints are marked with markers of type `"boundary"` (value `"epoch"`, the first sample of the next epoch), so that filters and the analyses that respect boundaries do not run across them.

Rejected epochs (`obj.epochs.reject`) are kept and marked as bad segments (markers of type `"BAD"`, value `"rejected"`). Markers are kept; markers longer than their epoch are cut at its end, unless the next epoch is its continuation in the recording.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must be epoched (≥ 2 epochs), not ERP/ERF; modified in-place
- `boundaries::Symbol=:all`: joints to be marked:
    - `:all`: all joints
    - `:gaps`: not those between epochs that are consecutive in the recording (same source, the next epoch begins where the previous one ends; `obj.epochs.source`, `obj.epochs.onset`), e.g. fixed-length epochs of which some were deleted; do not use it if the epochs were modified separately (e.g. baseline correction, detrending) or if their onsets are not known (epochs imported without onsets have the onsets of consecutive epochs)
- `epoch_markers::Bool=false`: if `true`, add a marker of type `"epoch"` for each epoch: its value is the condition of the epoch (`"epoch"` if it has none), its length is the length of the epoch

# Returns

- `Nothing`

# Notes

- The time axis of the merged signal begins at 0, its condition and source are those of the epochs if they are the same in all of them, its onset is that of the first epoch.
- Epochs separated only by a pause of the recording of a known length (`boundary` marker `"gap: … s"`) are consecutive; the marker of the pause is kept.
- Merging does not restore the original recording: the parts between the epochs are missing, and the parts shared by overlapping epochs are repeated (there is a warning).
- By default `filter()` filters each part between boundaries separately, so merging does not make filtering of short epochs possible. To remove the steps of the signal at the joints, use `repair_boundaries()`.

# See also

`epoch()`, `join_epochs()`, `append_epochs()`, `repair_boundaries()`

# Examples

```julia
e = epoch(eeg; marker_value = ["s70", "s71"], offset = 0.5, ep_len = 2)
merge_epochs!(e; epoch_markers = true)
# the same epochs
e = epoch(e; marker_value = ["s70", "s71"], marker_type = "epoch", ep_len = 2)
```
"""
function merge_epochs!(
    obj::NA.NEURO;
    boundaries::Symbol = :all,
    epoch_markers::Bool = false,
)::Nothing
    # validate
    _check_var(boundaries, [:all, :gaps], "boundaries")
    datatype(obj) in ("erp", "erf") && throw(
        ArgumentError(
            "merge_epochs() requires epoched data, not $(datatype(obj)) (epoch 1 is the average).",
        ),
    )
    ep_n = nepochs(obj)
    ep_n > 1 || throw(ArgumentError("OBJ contains only one epoch."))
    haskey(obj.header.recording, :nave) && (obj.header.recording[:nave] = 0)

    fs = sr(obj)
    l = epoch_len(obj)
    ep_tbl = _epochs_table(obj)
    source, onset = ep_tbl[!, :source], ep_tbl[!, :onset]

    # does epoch `ep` continue the previous one?
    cont = _epochs_cont(obj)
    _epochs_overlap(ep_tbl, l, fs) &&
        _warn("Epochs overlap; the shared parts of the signal are repeated.")

    # markers must not run into the next epoch, unless it continues the previous one
    m = _markers_cut(obj.markers, cont, l, fs)

    # new markers: (type, first sample, length, value)
    # (a joint may already have a boundary marker, e.g. of the continuous recording)
    is_cut = m[!, :type] .== "boundary"
    cuts = Set(t2s(t, fs) for t in m[is_cut, :start])
    # (not the whole time between the epochs, e.g. after an epoch was deleted: length unknown)
    for i in findall(is_cut)
        ep, s = fldmod1(t2s(m[i, :start], fs), l)
        s == 1 && 1 < ep <= ep_n && !cont[ep] && startswith(m[i, :value], "gap: ") &&
            (m[i, :value] = "epoch")
    end
    joints = [
        ep for ep = 2:ep_n if
        (boundaries === :all || !cont[ep]) && !((ep - 1) * l + 1 in cuts)
    ]
    rejected = findall(ep_tbl[!, :reject])
    new = [("boundary", ep, 0.0, "epoch") for ep in joints]
    append!(new, [("BAD", ep, l / fs, "rejected") for ep in rejected])
    if epoch_markers
        for (ep, c) in enumerate(ep_tbl[!, :condition])
            push!(new, ("epoch", ep, l / fs, isempty(c) ? "epoch" : c))
        end
    end
    for (type, ep, len, value) in new
        _markers_push!(
            m,
            (
                type = type,
                start = s2t((ep - 1) * l + 1, fs),
                length = len,
                value = value,
                channel = String[],
            ),
        )
    end
    obj.markers = sort!(m, :start)

    # epoch metadata: values common to all epochs
    common(v) = allequal(v) ? first(v) : ""
    obj.epochs = DataFrame(
        :condition => [common(ep_tbl[!, :condition])],
        :source    => [common(source)],
        :reject    => [false],
        :onset     => [onset[1]],
    )

    obj.data = reshape(obj.data, size(obj.data, 1), :, 1)
    # (without the offset of the epoch time axis)
    obj.epoch_time = Float64[]
    obj.time_pts, obj.epoch_time = _get_t(obj)

    _info(
        "$ep_n epochs merged, $(length(joints)) boundary marker(s) added" *
        (isempty(rejected) ? "" : ", $(length(rejected)) rejected epoch(s) marked as bad"),
    )
    _history!(obj, "merge_epochs", (; boundaries, epoch_markers))

    return nothing
end
