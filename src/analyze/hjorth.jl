export hjorth

# internal helper: Hjorth mobility = sqrt( var(s') / var(s) )
_h_mob(s::AbstractVector)::Float64 = sqrt(var(_derivative(s)) / var(s))

"""
    _hjorth(s)

Calculate Hjorths parameters for a 1-D signal vector.

Three features derived from a signal and its successive derivatives:

- Activity - total power of the signal (`var(s)`)
- Mobility - estimate of the mean frequency (`sqrt(var(s') / var(s))`)
- Complexity - similarity of the signal shape to a pure sine wave (`Mobility(s') / Mobility(s)`)
where s' = derivative(s).

# Arguments

- `s::AbstractVector`: signal vector

# Returns

Named tuple:

- `h_act::Float64`: activity
- `h_mob::Float64`: mobility
- `h_comp::Float64`: complexity
"""
function _hjorth(
    s::AbstractVector,
)::@NamedTuple{
    h_act::Float64,
    h_mob::Float64,
    h_comp::Float64,
}
    h_act = var(s)
    # the first derivative is used by both
    ds = _derivative(s)
    var_ds = var(ds)
    h_mob = sqrt(var_ds / h_act)
    h_comp = sqrt(var(_derivative(ds)) / var_ds) / h_mob

    return (; h_act, h_mob, h_comp)
end

"""
    _hjorth(s)

Calculate Hjorths parameters for a 3-D signal array.

Three features derived from a signal and its successive derivatives:

- Activity - total power of the signal (`var(s)`)
- Mobility - estimate of the mean frequency (`sqrt(var(s') / var(s))`)
- Complexity - similarity of the signal shape to a pure sine wave (`Mobility(s') / Mobility(s)`)
where s' = derivative(s).

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)

# Returns

Named tuple:

- `h_act::Matrix{Float64}`: activity, shape (channels, epochs)
- `h_mob::Matrix{Float64}`: mobility, shape (channels, epochs)
- `h_comp::Matrix{Float64}`: complexity, shape (channels, epochs)
"""
function _hjorth(
    s::AbstractArray,
)::@NamedTuple{
    h_act::Matrix{Float64},
    h_mob::Matrix{Float64},
    h_comp::Matrix{Float64},
}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    # pre-allocate output
    h_act = zeros(ch_n, ep_n)
    h_mob = zeros(ch_n, ep_n)
    h_comp = zeros(ch_n, ep_n)

    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        hjorth_data = _hjorth(@view(s[ch_idx, :, ep_idx]))
        h_act[ch_idx, ep_idx] = hjorth_data.h_act
        h_mob[ch_idx, ep_idx] = hjorth_data.h_mob
        h_comp[ch_idx, ep_idx] = hjorth_data.h_comp
    end

    return (; h_act, h_mob, h_comp)
end

"""
    hjorth(obj; <keyword arguments>)

Calculate Hjorths parameters for a NEURO object.

Three features derived from a signal and its successive derivatives:

- Activity - total power of the signal (`var(s)`)
- Mobility - estimate of the mean frequency (`sqrt(var(s') / var(s))`)
- Complexity - similarity of the signal shape to a pure sine wave (`Mobility(s') / Mobility(s)`)
where s' = derivative(s).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true`, bad segments (markers of type `"BAD"` of all channels or of the selected channels) of a continuous signal are not used: their samples are removed and the remaining parts are joined (default: the `exclude_bad_segments` preference, see `set_exclude_bad_segments()`)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

Named tuple:

- `h_act::Matrix{Float64}`: activity, shape (channels, epochs)
- `h_mob::Matrix{Float64}`: mobility, shape (channels, epochs)
- `h_comp::Matrix{Float64}`: complexity, shape (channels, epochs)

# See also

`hfd()`, `ghexp()`, `zipratio()`, `dirinrg()`
"""
function hjorth(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    exclude_bad_segments::Bool = _exclude_bad_segments(),
)::@NamedTuple{
    h_act::Matrix{Float64},
    h_mob::Matrix{Float64},
    h_comp::Matrix{Float64},
}
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    return _hjorth(_seg_data(obj, ch, exclude_bad_segments))
end
