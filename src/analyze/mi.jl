export mutual_information

"""
    _mutual_information(s1, s2)

Calculate mutual information between two 1-D signal vectors.

Wraps `InformationMeasures.get_mutual_information()` for mutual information estimation using the maximum likelihood estimator.

# Arguments

- `s1::AbstractVector`: signal vector
- `s2::AbstractVector`: signal vector

# Returns

- `Float64`: mutual information
"""
function _mutual_information(s1::AbstractVector, s2::AbstractVector)::Float64
    return InformationMeasures.get_mutual_information(s1, s2)
end

"""
    _mutual_information(s1, s2)

Calculate mutual information between matched channel pairs of two 3-D signal arrays.

Wraps `InformationMeasures.get_mutual_information()` for mutual information estimation using the maximum likelihood estimator.

# Arguments

- `s1::AbstractArray`: signal array, shape (channels, samples, epochs)
- `s2::AbstractArray`: signal array, shape (channels, samples, epochs)

# Returns

- `Matrix{Float64}`: mutual information matrix, shape (channels, epochs)
"""
function _mutual_information(s1::AbstractArray, s2::AbstractArray)::Matrix{Float64}
    # validate
    size(s1) == size(s2) || throw(ArgumentError("s1 and s2 must have the same size."))

    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s1)
    _chk3d(s2)

    # number of channels
    ch_n = size(s1, 1)
    # number of epochs
    ep_n = size(s1, 3)

    # pre-allocate output
    mi = zeros(ch_n, ep_n)

    # calculate over channel and epochs
    @inbounds Threads.@threads :static for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        mi[ch_idx, ep_idx] = _mutual_information(
            @view(s1[ch_idx, :, ep_idx]),
            @view(s2[ch_idx, :, ep_idx]),
        )
    end

    return mi
end

"""
    _mutual_information(s)

Calculate mutual information between all channel pairs of a 3-D signal array.

Wraps `InformationMeasures.get_mutual_information()` for mutual information estimation using the maximum likelihood estimator.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)

# Returns

- `Array{Float64, 3}`: symmetric mutual information matrix, shape `(channels, channels, epochs)`
"""
function _mutual_information(s::AbstractArray)::Array{Float64, 3}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    # initialize progress bar
    progbar =
        Progress(ep_n * ch_n; dt = 1, barlen = 20, color = :white, enabled = progress_bar)

    mi = zeros(ch_n, ch_n, ep_n)

    # calculate over channel and epochs
    # calculate over channel and epochs
    @inbounds Threads.@threads :static for idx in CartesianIndices((ch_n, ep_n))
        ch_idx1, ep_idx = idx[1], idx[2]
        for ch_idx2 = 1:(ch_idx1 - 1)
            mi[ch_idx1, ch_idx2, ep_idx] = _mutual_information(
                @view(s[ch_idx1, :, ep_idx]),
                @view(s[ch_idx2, :, ep_idx]),
            )
        end
        progress_bar && next!(progbar)
    end
    progress_bar && finish!(progbar)

    # mirror the lower triangle to the upper triangle to produce the full symmetric matrix
    return _copy_lt2ut(mi)
end

"""
    mutual_information(obj; <keyword arguments>)

Calculate mutual information between all channel pairs of a NEURO object.

Wraps `InformationMeasures.get_mutual_information()` for mutual information estimation using the maximum likelihood estimator.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true`, bad segments (markers of type `"BAD"` of all channels or of the selected channels) of a continuous signal are not used: their samples are removed and the remaining parts are joined (default: the `exclude_bad_segments` preference, see `set_exclude_bad_segments()`)

# Returns

- `Array{Float64, 3}`: symmetric mutual information matrix, shape `(channels, channels, epochs)`
"""
function mutual_information(
    obj::NeuroAnalyzer.NEURO;
    ch::Union{String, Vector{String}, Regex},
    exclude_bad_channels::Bool = NeuroAnalyzer.exclude_bad_channels,
    exclude_bad_segments::Bool = NeuroAnalyzer.exclude_bad_segments,
)::Array{Float64, 3}
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    return _mutual_information(_seg_data(obj, ch, exclude_bad_segments))
end

"""
    mutual_information(obj1, obj2; <keyword arguments>)

Calculate mutual information between matched channel pairs of two NEURO objects.

Wraps `InformationMeasures.get_mutual_information()` for mutual information estimation using the maximum likelihood estimator.

# Arguments

- `obj1::NeuroAnalyzer.NEURO`: input NEURO object
- `obj2::NeuroAnalyzer.NEURO`: input NEURO object
- `ch1::Union{String, Vector{String}, Regex}`: channel name(s) in `obj1`
- `ch2::Union{String, Vector{String}, Regex}`: channel name(s) in `obj2`
- `ep1::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj1`; `:all`: all epochs
- `ep2::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj2`; `:all`: all epochs
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true` and both objects are continuous, the samples in bad segments of either object (markers of type `"BAD"` of all channels or of the selected channels) are removed from both signals, so that the samples stay paired (default: the `exclude_bad_segments` preference, see `set_exclude_bad_segments()`)

# Returns

- `Matrix{Float64}`: mutual information matrix, shape (channels, epochs)
"""
function mutual_information(
    obj1::NeuroAnalyzer.NEURO,
    obj2::NeuroAnalyzer.NEURO;
    ch1::Union{String, Vector{String}, Regex},
    ch2::Union{String, Vector{String}, Regex},
    ep1::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    ep2::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    exclude_bad_channels::Bool = NeuroAnalyzer.exclude_bad_channels,
    exclude_bad_segments::Bool = NeuroAnalyzer.exclude_bad_segments,
)::Matrix{Float64}
    ep1 = _ep(obj1, ep1)
    ep2 = _ep(obj2, ep2)
    # resolve the channel pairs (user order kept, bad pairs removed)
    ch1, ch2 = _ch_pairs(obj1, ch1, obj2, ch2, exclude_bad_channels)
    isempty(ch1) && throw(ArgumentError("No channels selected."))
    isempty(ch2) && throw(ArgumentError("No channels selected."))
    length(ch1) == length(ch2) || throw(
        ArgumentError(
            "Lengths of ch1 ($(length(ch1))) and ch2 ($(length(ch2))) must be equal.",
        ),
    )

    # validate epoch indices and ensure both objects have matching epoch structure
    _check_epochs(obj1, ep1)
    _check_epochs(obj2, ep2)
    # normalize scalar epoch arguments to vectors so indexing is uniform
    ep1 = _n2v(ep1)
    ep2 = _n2v(ep2)
    length(ep1) == length(ep2) || throw(
        ArgumentError(
            "Lengths of ep1 ($(length(ep1))) and ep2 ($(length(ep2))) must be equal.",
        ),
    )
    epoch_len(obj1) == epoch_len(obj2) ||
        throw(ArgumentError("OBJ1 and OBJ2 must have the same epoch lengths."))

    s1, s2 = _seg_data(obj1, ch1, ep1, obj2, ch2, ep2, exclude_bad_segments)
    return _mutual_information(s1, s2)
end
