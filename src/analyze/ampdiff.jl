export ampdiff

"""
    _ampdiff(s)

Calculate amplitude difference to reference mean: amplitude difference between each channel and mean amplitude of reference channels.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)

# Returns

- `Array{Float64, 3}`: amplitude difference, shape (channels, samples, epochs)
"""
function _ampdiff(
    s::AbstractArray,
)::Array{Float64, 3}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)
    size(s, 1) >= 2 || throw(ArgumentError("At least 2 channels are required."))

    # number of channels
    ch_n = size(s, 1)
    ch = 1:ch_n
    # number of epochs
    ep_n = size(s, 3)

    # pre-allocate output
    amp_diff = similar(s, Float64)

    # calculate over channel and epochs
    @inbounds Threads.@threads :static for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        ref_ch = setdiff(ch, ch_idx)
        amp_ref = dropdims(mean(@view(s[ref_ch, :, ep_idx]), dims = 1), dims = 1)
        amp_diff[ch_idx, :, ep_idx] .= @view(s[ch_idx, :, ep_idx]) .- amp_ref
    end

    return amp_diff
end

"""
    ampdiff(obj; <keyword arguments>)

Calculate amplitude difference to reference mean: amplitude difference between each channel and mean amplitude of reference channels.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s); each selected channel is compared with the mean of the other selected channels
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

- `Array{Float64, 3}`: amplitude difference, shape (channels, samples, epochs)
"""
function ampdiff(
    obj::NeuroAnalyzer.NEURO;
    ch::Union{String, Vector{String}, Regex},
    exclude_bad_channels::Bool = NeuroAnalyzer.exclude_bad_channels,
)::Array{Float64, 3}
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    return _ampdiff(@view(obj.data[ch, :, :]))
end
