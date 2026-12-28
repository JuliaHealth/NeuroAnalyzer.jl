export remove_dc
export remove_dc!

"""
    _remove_dc(s, n)

Remove mean value (DC offset).

# Arguments

- `s::AbstractVector`: signal vector
- `n::Union{Int64, Tuple{Int64, Int64}}=0`: if `n` is greater than 0, mean value is calculated for the first `n` samples or if `n` is a tuple greater than (0, 0), mean value is calculated for `n[1]` to `n[2]` samples

# Returns

- `Vector{Float64}`: output signal vector
"""
function _remove_dc(
    s::AbstractVector,
    n::Union{Int64, Tuple{Int64, Int64}} = 0,
)::Vector{Float64}
    # validate
    if isa(n, Int64)
        n >= 0 || throw(ArgumentError("n must be ≥ 0."))
        n <= length(s) || throw(ArgumentError("n must be ≤ $(length(s))."))
        return n == 0 ? s .- mean(s) : s .- mean(s[1:n])

    else
        n != (0, 0) && _check_tuple(n, (1, length(s)), "n")
        return n == (0, 0) ? s .- mean(s) : s .- mean(s[n[1]:n[2]])
    end
end

"""
    _remove_dc(s, n)

Remove mean value (DC offset).

# Arguments

- `s::AbstractMatrix`: signal matrix, shape (channels, samples)
- `n::Union{Int64, Tuple{Int64, Int64}}=0`: if `n` is greater than 0, mean value is calculated for the first `n` samples or if `n` is a tuple greater than (0, 0), mean value is calculated for `n[1]` to `n[2]` samples

# Returns

- `Matrix{Float64}`: output signal matrix, shape (channels, samples)
"""
function _remove_dc(
    s::AbstractMatrix,
    n::Union{Int64, Tuple{Int64, Int64}} = 0,
)::Matrix{Float64}
    # validate
    ch_n = size(s, 1)

    s_new = similar(s, Float64)
    Threads.@threads for ch_idx = 1:ch_n
        s_new[ch_idx, :] = _remove_dc(@view(s[ch_idx, :]), n)
    end

    return s_new
end

"""
    _remove_dc(s, n)

Remove mean value (DC offset) for a 3-D signal array.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `n::Union{Int64, Tuple{Int64, Int64}}=0`: if `n` is greater than 0, mean value is calculated for the first `n` samples or if `n` is a tuple greater than (0, 0), mean value is calculated for `n[1]` to `n[2]` samples

# Returns

- `Array{Float64, 3}`: output signal array, shape (channels, samples, epochs)
"""
function _remove_dc(
    s::AbstractArray,
    n::Union{Int64, Tuple{Int64, Int64}} = 0,
)::Array{Float64, 3}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    # pre-allocate output
    s_new = similar(s, Float64)

    # calculate over channels and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        s_new[ch_idx, :, ep_idx] = _remove_dc(@view(s[ch_idx, :, ep_idx]), n)
    end

    return s_new
end

"""
    remove_dc(obj; <keyword arguments>)

Remove mean value (DC offset).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `n::Union{Int64, Tuple{Int64, Int64}}=0`: if `n` is greater than 0, mean value is calculated for the first `n` samples or if `n` is a tuple greater than (0, 0), mean value is calculated for `n[1]` to `n[2]` samples

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# See also

`detrend()`, `filter()`

# Examples

```julia
eeg = remove_dc(eeg; ch = "eeg")
```
"""
function remove_dc(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    n::Union{Int64, Tuple{Int64, Int64}} = 0,
)::NA.NEURO
    obj_new = deepcopy(obj)
    remove_dc!(obj_new; ch = ch, n = n)

    return obj_new
end

"""
    remove_dc!(obj; <keyword arguments>)

Remove mean value (DC offset) in-place.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `n::Union{Int64, Tuple{Int64, Int64}}=0`: if `n` is greater than 0, mean value is calculated for the first `n` samples or if `n` is a tuple greater than (0, 0), mean value is calculated for `n[1]` to `n[2]` samples

# Returns

- `Nothing`

# See also

`detrend()`, `filter()`

# Examples

```julia
remove_dc!(eeg; ch = "eeg")
```
"""
function remove_dc!(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    n::Union{Int64, Tuple{Int64, Int64}} = 0,
)::Nothing
    # resolve channel names to integer indices
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    obj.data[ch, :, :] = _remove_dc(@view(obj.data[ch, :, :]), n)
    _history!(obj, "remove_dc", (; ch, n))

    return nothing
end
