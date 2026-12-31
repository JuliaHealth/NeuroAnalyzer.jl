export delete_channel
export delete_channel!
export keep_channel
export keep_channel!

"""
    delete_channel(obj; <keyword arguments>)

Return a copy of `obj` with the specified channel(s) removed.

All per-channel header fields are updated, including MEG sensor index lists (`:magnetometers`, `:gradiometers`), SSP channel mask and projection vectors, sensor geometry (`:coil_loc`), and MEP stimulation intensities and coil types.

For NIRS objects, a deleted intensity or OD channel is deleted together with the channels of the same type and optode pair at the other wavelengths (the conversion to concentration requires all wavelengths of a pair); with `pair`, all channels of a source-detector pair are deleted: intensity, OD and concentration channels at all wavelengths. The optode labels and locations are kept, as they may be used by other pairs (use `delete_optode()` to remove optodes).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{Nothing, String, Vector{String}, Regex}=nothing`: channel name(s) to remove
- `pair::Union{Nothing, String, Vector{String}}=nothing`: NIRS source-detector pair(s) given as `"source_detector"` labels, e.g. `"S1_D2"`; either `ch` or `pair` must be given

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# See also

`keep_channel()`, `delete_optode()`, `nirs_quality()`

# Examples

```julia
eeg = delete_channel(eeg; ch = ["A1", "A2"])
eeg = delete_channel(eeg; ch = r"^EOG")
nirs = delete_channel(nirs; pair = "S1_D1")
```
"""
function delete_channel(
    obj::NA.NEURO;
    ch::Union{Nothing, String, Vector{String}, Regex} = nothing,
    pair::Union{Nothing, String, Vector{String}} = nothing,
)::NA.NEURO
    obj_new = _copy_shared(obj)
    delete_channel!(obj_new; ch, pair)

    return _own_data!(obj_new, obj)
end

# NIRS: add to `ch_idx` the intensity / OD channels of the same type and optode pair at the
# other wavelengths (channels described by :wavelength_index / :optode_pairs come first)
function _nirs_pair_wl(
    obj::NA.NEURO,
    ch_idx::Vector{Int64};
    msg::String,
)::Vector{Int64}
    rec = obj.header.recording
    n_opt = length(rec[:wavelength_index])
    ct = rec[:channel_type]
    chp = rec[:optode_pairs]
    add = Int64[]
    for i in ch_idx
        (i <= n_opt && ct[i] in ("nirs_int", "nirs_od")) || continue
        for j = 1:n_opt
            (j in ch_idx || j in add) && continue
            ct[j] == ct[i] && chp[j, :] == chp[i, :] && push!(add, j)
        end
    end
    isempty(add) && return ch_idx
    _info("$msg the other wavelengths of the same optode pairs: $(labels(obj)[sort(add)])")

    return vcat(ch_idx, add)
end

# NIRS: the channels described by the optode pairs must be the first ones of `idx`; returns
# these channels
function _nirs_check_first(rec::Dict, idx::Vector{Int64})::Vector{Int64}
    n_opt = _nirs_n_opt(rec)
    opt = Base.filter(<=(n_opt), idx)
    idx[1:length(opt)] == opt || throw(
        ArgumentError(
            "The NIRS channels described by optode pairs (channels 1:$n_opt) must stay the first channels.",
        ),
    )
    return opt
end

# index-based core of delete_channel(); used directly by keep_channel() so
# that channels are never re-resolved by (possibly duplicated) labels
function _delete_channel!(
    obj::NA.NEURO,
    ch_idx::Vector{Int64},
)::Nothing
    ch_n = nchannels(obj)
    ch_idx = unique(ch_idx)
    isempty(ch_idx) && throw(ArgumentError("No channels selected."))
    all(i -> 1 <= i <= ch_n, ch_idx) ||
        throw(ArgumentError("Channel indices must be in [1, $ch_n]."))
    # NIRS: an intensity or OD channel is deleted together with the channels of the same
    # type and optode pair at the other wavelengths (OD -> concentration needs all of them)
    _nirs_n_opt(obj.header.recording) > 0 &&
        (ch_idx = _nirs_pair_wl(obj, ch_idx; msg = "Also deleting"))
    length(ch_idx) < ch_n || throw(
        ArgumentError(
            "Number of channels to delete ($(length(ch_idx))) must be smaller than number of all channels ($ch_n).",
        ),
    )

    # channels that remain, in original order
    keep = setdiff(_c(ch_n), ch_idx)
    # history entry: labels before the header is modified
    del_lbl = labels(obj)[sort(ch_idx)]

    # locations: remove entries of deleted channels (matched by label);
    # labels also used by a kept channel are left untouched
    del_labels = setdiff(labels(obj)[ch_idx], labels(obj)[keep])
    obj.locs = obj.locs[.!in(del_labels).(obj.locs[!, :label]), :]

    _select_channels!(obj, keep)

    # markers refer to channels by label (empty = all channels): deleted channels are
    # removed from them, markers of deleted channels only are removed
    n_del = _markers_delete_channels!(obj.markers, del_labels)
    n_del > 0 && _info("$n_del marker(s) of deleted channels removed")

    _history!(obj, "delete_channel", (; ch = del_lbl))

    return nothing
end

# keep the channels `idx` (indices, in the new order: a subset and/or a permutation of the
# channels): data and all per-channel header fields; locations and markers refer to the
# channels by label and are not changed
function _select_channels!(obj::NA.NEURO, idx::Vector{Int64})::Nothing
    ch_n = nchannels(obj)
    allunique(idx) && all(i -> 1 <= i <= ch_n, idx) ||
        throw(ArgumentError("Channel indices must be unique and in [1, $ch_n]."))
    # new position of each old channel (0: removed)
    new_pos = zeros(Int64, ch_n)
    new_pos[idx] = 1:length(idx)

    rec = obj.header.recording

    # universal per-channel header vectors
    _rec_filters!(rec)
    for field in (:label, :channel_type, :bad_channel, :unit, :lowpass, :highpass, :notch)
        rec[field] = rec[field][idx]
    end

    # per-channel header fields of any modality present in the header (objects may contain
    # channels of several types, e.g. EEG and NIRS)
    for field in keys(_REC_CH_FIELDS)
        field === :ssp_channels && continue
        _rec_has_ch_field(rec, field, ch_n) && (rec[field] = rec[field][idx])
    end
    # sensor geometry, one row per channel
    _rec_has_ch_field(rec, :coil_loc, ch_n) && (rec[:coil_loc] = rec[:coil_loc][idx, :])

    # MEG sensor index lists: removed channels dropped, the others renumbered
    for field in (:gradiometers, :magnetometers)
        haskey(rec, field) || continue
        rec[field] = sort(Int64[new_pos[i] for i in rec[field] if new_pos[i] > 0])
    end

    # SSP: the columns of ssp_data are the channels marked in ssp_channels (in the channel
    # order)
    if _rec_has_ch_field(rec, :ssp_channels, ch_n)
        ssp_mask = rec[:ssp_channels]
        if any(ssp_mask)
            ssp_col = cumsum(ssp_mask)
            cols = Int64[ssp_col[i] for i in idx if ssp_mask[i]]
            if length(cols) < count(ssp_mask)
                _warn(
                    "$(count(ssp_mask) - length(cols)) deleted channel(s) are part of SSP projectors; their weights are removed from the projection vectors.",
                )
            end
            haskey(rec, :ssp_data) && !isempty(rec[:ssp_data]) &&
                (rec[:ssp_data] = rec[:ssp_data][:, cols])
        end
        rec[:ssp_channels] = ssp_mask[idx]
    end

    # NIRS: the first entries of wavelength_index / optode_pairs describe the first channels
    # (intensity or OD); they must stay the first channels
    if _nirs_n_opt(rec) > 0
        opt = _nirs_check_first(rec, idx)
        rec[:wavelength_index] = rec[:wavelength_index][opt]
        rec[:optode_pairs] = rec[:optode_pairs][opt, :]
    end

    rec[:channel_order] = _sort_channels(rec[:channel_type])
    obj.data = obj.data[idx, :, :]

    return nothing
end

"""
    delete_channel!(obj; <keyword arguments>)

Delete channel(s) in-place.

All per-channel header fields are updated, including MEG sensor index lists (`:magnetometers`, `:gradiometers`), SSP channel mask and projection vectors, sensor geometry (`:coil_loc`), and MEP stimulation intensities and coil types.

For NIRS objects, a deleted intensity or OD channel is deleted together with the channels of the same type and optode pair at the other wavelengths (the conversion to concentration requires all wavelengths of a pair); with `pair`, all channels of a source-detector pair are deleted: intensity, OD and concentration channels at all wavelengths. The optode labels and locations are kept, as they may be used by other pairs (use `delete_optode()` to remove optodes).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ch::Union{Nothing, String, Vector{String}, Regex}=nothing`: channel name(s) to remove
- `pair::Union{Nothing, String, Vector{String}}=nothing`: NIRS source-detector pair(s) given as `"source_detector"` labels, e.g. `"S1_D2"`; either `ch` or `pair` must be given

# Returns

- `Nothing`

# See also

`keep_channel()`, `delete_optode()`, `nirs_quality()`

# Examples

```julia
delete_channel!(eeg; ch = ["A1", "A2"])
delete_channel!(eeg; ch = r"^EOG")
delete_channel!(nirs; pair = "S1_D1")
```
"""
function delete_channel!(
    obj::NA.NEURO;
    ch::Union{Nothing, String, Vector{String}, Regex} = nothing,
    pair::Union{Nothing, String, Vector{String}} = nothing,
)::Nothing
    isnothing(ch) == isnothing(pair) &&
        throw(ArgumentError("Either ch or pair must be given."))
    if !isnothing(pair)
        n0 = length(obj.history)
        _delete_channel!(obj, _nirs_pair_ch(obj, pair isa String ? [pair] : pair))
        _history!(obj, "delete_channel", (; pair); from = n0)
        return nothing
    end

    # resolve channel names to integer indices
    ch_idx = get_channel(obj; ch = ch)
    ch_idx = ch_idx isa Integer ? [Int64(ch_idx)] : Vector{Int64}(ch_idx)
    isempty(ch_idx) && throw(ArgumentError("No channels selected."))
    _delete_channel!(obj, ch_idx)

    return nothing
end

# indices of all channels of the NIRS source-detector pairs ("S1_D1")
function _nirs_pair_ch(obj::NA.NEURO, pairs::Vector{String})::Vector{Int64}
    # validate
    _check_chtype(obj, "nirs")
    isempty(pairs) && throw(ArgumentError("No pairs selected."))

    # channels described by :optode_pairs (source index, detector index) come first
    rec = obj.header.recording
    n_opt = size(rec[:optode_pairs], 1)
    ch_idx = Int64[]
    for p in pairs
        sd = split(p, "_")
        length(sd) == 2 || throw(
            ArgumentError(
                "Pair must be given as \"source_detector\", e.g. \"S1_D1\" (got \"$p\").",
            ),
        )
        s = findfirst(==(sd[1]), rec[:src_labels])
        d = findfirst(==(sd[2]), rec[:det_labels])
        isnothing(s) && throw(ArgumentError("Source $(sd[1]) not found."))
        isnothing(d) && throw(ArgumentError("Detector $(sd[2]) not found."))
        idx = [j for j = 1:n_opt if rec[:optode_pairs][j, :] == [s, d]]
        isempty(idx) && throw(ArgumentError("No channels of pair $p found."))
        append!(ch_idx, idx)
    end

    return ch_idx
end

"""
    keep_channel(obj; <keyword arguments>)

Return a copy of `obj` retaining only the specified channel(s).

For NIRS objects, keeping an intensity or OD channel keeps the channels of the same type and optode pair at the other wavelengths.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s) to keep

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# See also

`delete_channel()`, `get_channel()`, `reorder_channels()`

# Examples

```julia
eeg = keep_channel(eeg; ch = ["Fz", "Cz", "Pz"])
```
"""
function keep_channel(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
)::NA.NEURO
    obj_new = _copy_shared(obj)
    keep_channel!(obj_new; ch = ch)

    return _own_data!(obj_new, obj)
end

"""
    keep_channel!(obj; <keyword arguments>)

Keep only the specified channel(s) in-place.

For NIRS objects, keeping an intensity or OD channel keeps the channels of the same type and optode pair at the other wavelengths.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ch::Union{String, Vector{String}, Regex}`: channel name(s) to keep

# Returns

- `Nothing`

# See also

`delete_channel()`, `get_channel()`, `reorder_channels()`

# Examples

```julia
keep_channel!(eeg; ch = ["Fz", "Cz", "Pz"])
```
"""
function keep_channel!(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
)::Nothing
    ch_n = nchannels(obj)
    # resolve channel names to integer indices
    ch_idx = get_channel(obj; ch = ch)
    ch_idx = unique(ch_idx isa Integer ? [Int64(ch_idx)] : Vector{Int64}(ch_idx))
    isempty(ch_idx) && throw(ArgumentError("No channels selected."))
    # NIRS: keeping an intensity or OD channel keeps the channels of the same type and
    # optode pair at the other wavelengths
    _nirs_n_opt(obj.header.recording) > 0 &&
        (ch_idx = _nirs_pair_wl(obj, ch_idx; msg = "Also keeping"))
    # nothing to remove
    length(ch_idx) == ch_n && return nothing
    # labels of the kept channels (history), before the header is modified
    keep_lbl = labels(obj)[sort(ch_idx)]
    # delete by index: re-resolving by label would select wrong channels
    # when labels are duplicated
    n0 = length(obj.history)
    _delete_channel!(obj, setdiff(_c(ch_n), ch_idx))
    # record the user's call rather than the internal deletion
    _history!(obj, "keep_channel", (; ch = keep_lbl); from = n0)

    return nothing
end
