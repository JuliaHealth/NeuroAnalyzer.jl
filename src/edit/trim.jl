export trim
export trim!
export crop
export crop!

"""
    _trim(s; <keyword arguments>)

Remove segment from the signal.

# Arguments

- `s::AbstractVector`: signal vector
- `seg::Tuple{Int64, Int64}`: segment (from, to) in samples
- `keep::Bool=false`: if `true`, keep the segment

# Returns

- `Vector{Float64}`
"""
function _trim(
    s::AbstractVector;
    seg::Tuple{Int64, Int64},
    keep::Bool = false,
)::Vector{Float64}
    # validate
    _check_segment(s, seg[1], seg[2])

    if keep
        return s[seg[1]:seg[2]]
    else
        return vcat(s[1:(seg[1] - 1)], s[(seg[2] + 1):end])
    end
end

"""
    _trim(s; <keyword arguments>)

Remove segment from the signal.

# Arguments

- `s::AbstractMatrix`: signal matrix, shape (channel, samples)
- `seg::Tuple{Int64, Int64}`: segment (from, to) in samples
- `keep::Bool=false`: if `true`, keep the segment

# Returns

- `Matrix{Float64}`
"""
function _trim(
    s::AbstractMatrix;
    seg::Tuple{Int64, Int64},
    keep::Bool = false,
)::Matrix{Float64}
    # validate
    _check_segment(s[1, :], seg[1], seg[2])

    if keep
        return s[:, seg[1]:seg[2]]
    else
        return hcat(s[:, 1:(seg[1] - 1)], s[:, (seg[2] + 1):end])
    end
end

"""
    _trim(s; <keyword arguments>)

Remove segment from a 3-D signal array.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `seg::Tuple{Int64, Int64}`: segment (from, to) in samples
- `keep::Bool=false`: if `true`, keep the segment

# Returns

- `Array{Float64, 3}`
"""
function _trim(
    s::AbstractArray;
    seg::Tuple{Int64, Int64},
    keep::Bool = false,
)::Array{Float64, 3}
    # validate that the input is s proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # validate
    _check_segment(s[1, :, 1], seg[1], seg[2])

    if keep
        return s[:, seg[1]:seg[2], :]
    else
        return hcat(s[:, 1:(seg[1] - 1), :], s[:, (seg[2] + 1):end, :])
    end
end

"""
    trim(obj; <keyword arguments>)

Trim signal by removing parts of the signal. Markers that begin in the removed part are deleted; bad segments (markers of type `"BAD"`) are cut: their part that is still in the signal is kept.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `seg::Tuple{Real, Real}`: segment to be removed (from, to) in seconds; to keep the segment, use `crop()`

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# See also

`crop()`, `segment_reject()`, `repair_boundaries()`

# Examples

```julia
# remove the first 10 s
eeg = trim(eeg; seg = (0, 10))
```
"""
function trim(
    obj::NA.NEURO;
    seg::Tuple{Real, Real},
    keep::Bool = false,
)::NA.NEURO
    # the data are replaced, not modified: they do not have to be copied
    obj_new = _copy_shared(obj)
    trim!(obj_new; seg = seg, keep = keep)

    return _own_data!(obj_new, obj)
end

"""
    trim!(obj; <keyword arguments>)

Trim signal by removing parts of the signal in-place. Markers that begin in the removed part are deleted; bad segments (markers of type `"BAD"`) are cut: their part that is still in the signal is kept.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `seg::Tuple{Real, Real}`: segment to be removed (from, to) in seconds; to keep the segment, use `crop()`

# Returns

- `Nothing`

# See also

`crop()`, `segment_reject()`, `repair_boundaries()`

# Examples

```julia
# remove the first 10 s
trim!(eeg; seg = (0, 10))
```
"""
function trim!(
    obj::NA.NEURO;
    seg::Tuple{Real, Real},
    keep::Bool = false,
)::Nothing
    # old argument (until version 0.30)
    if keep
        _warn(
            "The argument keep of trim() is deprecated, please use crop(obj; seg = seg) instead.",
        )
        return crop!(obj; seg)
    end
    nepochs(obj) == 1 ||
        throw(ArgumentError("trim() must be applied to continuous object."))

    _cut!(obj, seg; keep = false)
    _history!(obj, "trim", (; seg))

    return nothing
end

# remove the segment `seg` (s) of a continuous signal (trim()) or everything outside it
# (`keep = true`, crop())
function _cut!(obj::NA.NEURO, seg::Tuple{Real, Real}; keep::Bool)::Nothing
    NA._check_segment(obj, seg)

    # first and last sample of the segment
    s1, s2 = vsearch(seg[1], obj.time_pts), vsearch(seg[2], obj.time_pts)

    _has_ssp(obj) && _warn(
        "OBJ contains SSP projections data, you should apply them before modifying OBJ data.",
    )

    # onset of the continuous signal in the original recording: moves if its beginning is
    # removed (cuts inside the signal are marked with `boundary` markers)
    obj.epochs = copy(_epochs_table(obj))
    # (new first sample; the pauses of the recording before it are included)
    s_first = keep ? s1 : s1 == 1 ? s2 + 1 : 1
    obj.epochs[1, :onset] +=
        (s_first - 1) / sr(obj) + _gap_time(_boundary_gaps(obj.markers, sr(obj)), 1, s_first)
    n = signal_len(obj)
    obj.data = _trim(obj.data; seg = (s1, s2), keep = keep)
    obj.time_pts, obj.epoch_time = _get_t(obj)

    # markers in the removed part are deleted, the others are moved; bad segments are cut
    fs = sr(obj)
    obj.markers = _trim_markers(obj.markers, fs, n, s1, s2; keep = keep)
    if !keep
        # mark the position of the cut (the last sample if the end was removed)
        s_cut = min(s1, size(obj.data, 2))
        _markers_push!(
            obj.markers,
            (
                type = "boundary",
                start = s2t(s_cut, fs),
                length = 0.0,
                value = "DELETED",
                channel = String[],
            ),
        )
        obj.markers = sort(unique(obj.markers), :start)
    end

    return nothing
end

"""
    crop(obj; <keyword arguments>)

Crop signal by removing parts of the signal: keep one segment (`seg`), or split the signal into blocks by markers (`marker_value`, `marker_type`; e.g. eyes open and closed, blocks of a task), each block as a separate object. Markers that begin before the segment are not kept, except bad segments (markers of type `"BAD"`), of which the part in the segment is kept.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must be continuous (1 epoch)
- `seg::Union{Nothing, Tuple{Real, Real}}=nothing`: segment to be cropped (from, to) in seconds
- `marker_value::Union{String, Vector{String}, Regex}=""`: value(s) of the markers at which the blocks begin: one value, a list of values or a regular expression (e.g. `r"^eyes"`); if empty, all markers of the type `marker_type`
- `marker_type::String=""`: if not empty, only markers of this type begin the blocks (e.g. `"annotation"`)
- `marker_end::Union{Symbol, String, Vector{String}, Regex}=:length`: end of the blocks:
    - `:length`: the end of the marker (its duration); markers without a duration are skipped
    - `:next`: the next of the selected markers; the last block ends at the end of the signal
    - value(s) of the markers that end the blocks (as `marker_value`, of any type), e.g. `"stop"`; a block without its end marker (the next block begins, or the signal ends before it) is skipped

# Returns

- `NeuroAnalyzer.NEURO`: with `seg`: output NEURO object
- `Vector{NeuroAnalyzer.NEURO}`: with `marker_value` or `marker_type`: the blocks, in the order of time (also if there is only one). A block begins at the first sample of its marker and ends before the first sample of the end marker. The value of the marker is the condition label of the block (`obj.epochs.condition`), `obj.epochs.onset` is its start in the recording

# See also

`trim()`, `epoch()`

# Examples

```julia
eeg10 = crop(eeg; seg = (0, 10))
# blocks of the signal: the duration of the markers
blocks = crop(eeg; marker_value = ["eyes open", "eyes closed"])
# from each "start" to the next "stop"
blocks = crop(eeg; marker_value = "start", marker_end = "stop")
```
"""
function crop(
    obj::NA.NEURO;
    seg::Union{Nothing, Tuple{Real, Real}} = nothing,
    marker_value::Union{String, Vector{String}, Regex} = "",
    marker_type::String = "",
    marker_end::Union{Symbol, String, Vector{String}, Regex} = :length,
)::Union{NA.NEURO, Vector{NA.NEURO}}
    # validate
    nepochs(obj) == 1 ||
        throw(ArgumentError("crop() must be applied to continuous object."))
    marker_value isa Vector && isempty(marker_value) &&
        throw(ArgumentError("marker_value must not be an empty list."))
    by_marker = marker_value != "" || marker_type != ""
    isnothing(seg) == by_marker || throw(
        ArgumentError("Either seg or marker_value (marker_type) must be given."),
    )
    by_marker || marker_end === :length ||
        throw(ArgumentError("marker_end requires marker_value or marker_type."))

    by_marker || return _crop(obj, seg)

    _has_markers(obj) || throw(ArgumentError("OBJ does not contain markers."))
    idx, segs = _marker_blocks(
        obj.markers, marker_value, marker_type, marker_end, signal_len(obj), sr(obj),
    )
    blocks = map(idx, segs) do i, (s1, s2)
        b = _crop(obj, (obj.time_pts[s1], obj.time_pts[s2]))
        b.epochs[1, :condition] = string(obj.markers[i, :value])
        return b
    end
    _info("$(length(blocks)) block(s) cropped")

    return blocks
end

"""
    crop!(obj; <keyword arguments>)

Crop signal by removing parts of the signal in-place: keep one segment. Markers that begin before the segment are not kept, except bad segments (markers of type `"BAD"`), of which the part in the segment is kept. To split the signal into blocks by markers, use `crop()`, which returns each block as a separate object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must be continuous (1 epoch); modified in-place
- `seg::Tuple{Real, Real}`: segment to be cropped (from, to) in seconds

# Returns

- `Nothing`

# See also

`trim()`, `epoch()`

# Examples

```julia
crop!(eeg; seg = (0, 10))
```
"""
function crop!(obj::NA.NEURO; seg::Tuple{Real, Real})::Nothing
    nepochs(obj) == 1 ||
        throw(ArgumentError("crop!() must be applied to continuous object."))

    _cut!(obj, seg; keep = true)
    _history!(obj, "crop", (; seg))

    return nothing
end

# copy of the segment `seg` (s)
function _crop(obj::NA.NEURO, seg::Tuple{Real, Real})::NA.NEURO
    # the data are replaced, not modified: they do not have to be copied
    obj_new = _copy_shared(obj)
    crop!(obj_new; seg)

    return _own_data!(obj_new, obj)
end
