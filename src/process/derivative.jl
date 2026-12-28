export derivative
export derivative!

"""
    _derivative(s)

Return the derivative of a discrete signal using the symmetric difference quotient.

For interior samples: `ds[i] = (s[i+1] − s[i−1]) / 2`.

For the boundary samples the one-sided half-difference is used so that the output has the same length as the input.

# Arguments

- `s::AbstractVector`: signal vector; must contain at least 3 elements

# Returns

- `Vector{Float64}`: derivative signal of the same length as `s`
"""
function _derivative(s::AbstractVector)::Vector{Float64}
    return _derivative!(Vector{Float64}(undef, length(s)), s)
end

# derivative written to `d`
function _derivative!(
    d::AbstractVector{Float64},
    s::AbstractVector,
)::AbstractVector{Float64}
    # validate
    n = length(s)
    n > 2 || throw(ArgumentError("Signal length must be > 2."))

    # forward half-difference at left boundary
    d[1] = (s[2] - s[1]) / 2
    # symmetric: left + right half-differences
    @inbounds @simd for i = 2:(n - 1)
        d[i] = (s[i] - s[i - 1]) / 2 + (s[i + 1] - s[i]) / 2
    end
    # backward half-difference at right boundary
    d[n] = (s[n] - s[n - 1]) / 2

    return d
end

"""
    _derivative(s)

Return the derivative of a discrete signal using the symmetric difference quotient.

For interior samples: `ds[i] = (s[i+1] − s[i−1]) / 2`.

For the boundary samples the one-sided half-difference is used so that the output has the same length as the input.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)

# Returns

- `Array{Float64, 3}`: derivative array of the same shape as `s`
"""
function _derivative(s::AbstractArray)::Array{Float64, 3}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    # pre-allocate output
    s_new = similar(s, Float64)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        _derivative!(@view(s_new[ch_idx, :, ep_idx]), @view(s[ch_idx, :, ep_idx]))
    end

    return s_new
end

"""
    derivative(obj; <keyword arguments>)

Return the derivative of a discrete signal using the symmetric difference quotient of selected channels of a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)

# Returns

- `NeuroAnalyzer.NEURO`: new object with differentiated channels

# See also

`detrend()`, `filter()`
"""
function derivative(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
)::NA.NEURO
    obj_new = deepcopy(obj)
    derivative!(obj_new; ch = ch)

    return obj_new
end

"""
    derivative!(obj; <keyword arguments>)

Replace the signal of selected channels of a NEURO object in-place with its derivative, calculated using the symmetric difference quotient.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)

# Returns

- `Nothing`

# See also

`detrend()`, `filter()`
"""
function derivative!(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
)::Nothing
    # resolve channel names to integer indices
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    obj.data[ch, :, :] = _derivative(obj.data[ch, :, :])
    _history!(obj, "derivative", (; ch))

    return nothing
end
