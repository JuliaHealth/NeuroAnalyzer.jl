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

Trim signal by removing parts of the signal.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `seg::Tuple{Real, Real}`: segment to be removed (from, to) in seconds
- `keep::Bool=false`: if `true`, keep the segment

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object
"""
function trim(
    obj::NeuroAnalyzer.NEURO;
    seg::Tuple{Real, Real},
    keep::Bool = false,
)::NeuroAnalyzer.NEURO
    # the data are replaced, not modified: they do not have to be copied
    obj_new = _copy_shared(obj)
    trim!(obj_new; seg = seg, keep = keep)

    return _own_data!(obj_new, obj)
end

"""
    trim!(obj; <keyword arguments>)

Trim signal by removing parts of the signal.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `seg::Tuple{Real, Real}`: segment to be removed (from, to) in seconds
- `keep::Bool=false`: if `true`, keep the segment

# Returns

- `Nothing`
"""
function trim!(
    obj::NeuroAnalyzer.NEURO;
    seg::Tuple{Real, Real},
    keep::Bool = false,
)::Nothing
    # validate
    nepochs(obj) == 1 ||
        throw(ArgumentError("trim() must be applied to continuous object."))
    NeuroAnalyzer._check_segment(obj, seg)

    # first and last sample of the segment
    s1, s2 = vsearch(seg[1], obj.time_pts), vsearch(seg[2], obj.time_pts)

    _has_ssp(obj) && _warn(
        "OBJ contains SSP projections data, you should apply them before modifying OBJ data.",
    )

    # onset of the continuous signal in the original recording: moves if its beginning is
    # removed (cuts inside the signal are marked with `boundary` markers)
    obj.epochs = copy(_epochs_table(obj))
    if keep
        obj.epochs[1, :onset] += (s1 - 1) / sr(obj)
    elseif s1 == 1
        obj.epochs[1, :onset] += (s2 - s1 + 1) / sr(obj)
    end
    obj.data = _trim(obj.data; seg = (s1, s2), keep = keep)
    obj.time_pts, obj.epoch_time = _get_t(obj)

    fs = sr(obj)
    if keep
        # keep the markers inside the segment, relative to its start
        obj.markers =
            _remap_markers(obj.markers, fs, s -> s1 <= s <= s2 ? s - s1 + 1 : nothing)
    else
        # drop the markers inside the removed segment, shift the later ones back
        n_del = s2 - s1 + 1
        obj.markers = _remap_markers(
            obj.markers, fs, s -> s < s1 ? s : (s > s2 ? s - n_del : nothing),
        )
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

    _history!(obj, "trim", (; seg, keep))

    return nothing
end

"""
    crop(obj; <keyword arguments>)

Crop signal by removing parts of the signal.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `seg::Tuple{Real, Real}`: segment to be cropped (from, to) in seconds

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object
"""
function crop(obj::NeuroAnalyzer.NEURO; seg::Tuple{Real, Real})::NeuroAnalyzer.NEURO
    # validate
    nepochs(obj) == 1 ||
        throw(ArgumentError("crop() must be applied to continuous object."))

    obj_tmp = trim(obj; seg = seg, keep = true)

    return obj_tmp
end

"""
    crop!(obj; <keyword arguments>)

Crop signal by removing parts of the signal.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `seg::Tuple{Real, Real}`: segment to be cropped (from, to) in seconds

# Returns

- `Nothing`
"""
function crop!(obj::NeuroAnalyzer.NEURO; seg::Tuple{Real, Real})::Nothing
    nepochs(obj) == 1 ||
        throw(ArgumentError("crop!() must be applied to continuous object."))

    obj_tmp = trim(obj; seg = seg, keep = true)
    obj.data = obj_tmp.data
    obj.history = obj_tmp.history
    obj.time_pts = obj_tmp.time_pts
    obj.epoch_time = obj_tmp.epoch_time
    obj.markers = obj_tmp.markers
    obj.epochs = obj_tmp.epochs
    obj_tmp = nothing

    return nothing
end
