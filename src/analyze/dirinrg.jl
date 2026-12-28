export dirinrg

"""
    _dirinrg(s)

Calculate Dirichlet energy for a 1-D signal vector.

It measures the "roughness" of a discrete signal by summing the squared differences between consecutive samples: E(s) = Σ (s[i+1] - s[i])² = ‖diff(s)‖²

A smooth, slowly-varying signal has low Dirichlet energy; a noisy or rapidly oscillating signal has high energy.

# Arguments

- `s::AbstractVector`: signal vector

# Returns

- `Float64`: Dirichlet energy
"""
function _dirinrg(s::AbstractVector)::Float64
    # sum(abs2, diff(s)) = Σ(Δs)²
    # equivalent to norm(diff(s), 2)^2 but avoids the sqrt in norm() immediately followed by squaring it back
    return sum(abs2, diff(s))
end

"""
    _dirinrg(s)

Calculate Dirichlet energy. It measures the "roughness" of a discrete signal by summing the squared differences between consecutive samples: E(s) = Σ (s[i+1] - s[i])²  =  ‖diff(s)‖²

A smooth, slowly-varying signal has low Dirichlet energy; a noisy or rapidly oscillating signal has high energy.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)

# Returns

- `Matrix{Float64}`: Dirichlet energy, shape (channels, epochs)
"""
function _dirinrg(s::AbstractArray)::Matrix{Float64}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    # pre-allocate output
    dn = zeros(ch_n, ep_n)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        dn[ch_idx, ep_idx] = _dirinrg(@view(s[ch_idx, :, ep_idx]))
    end

    return dn
end

"""
    dirinrg(obj; <keyword arguments>)

Calculate Dirichlet energy for a NEURO object.

It measures the "roughness" of a discrete signal by summing the squared differences between consecutive samples: E(s) = Σ (s[i+1] - s[i])²  =  ‖diff(s)‖²

A smooth, slowly-varying signal has low Dirichlet energy; a noisy or rapidly oscillating signal has high energy.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

- `Matrix{Float64}`: Dirichlet energy, shape (channels, epochs)

# See also

`hfd()`, `hjorth()`, `ghexp()`, `zipratio()`
"""
function dirinrg(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    exclude_bad_channels::Bool = NA.exclude_bad_channels,
)::Matrix{Float64}
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    return _dirinrg(@view(obj.data[ch, :, :]))
end
