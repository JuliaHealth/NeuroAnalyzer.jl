export rng

"""
    rng(x)

Calculate the range of an array (maximum − minimum).

# Arguments

- `x::AbstractArray`: input array; must not be empty

# Returns

- `Float64`: range of `x`

# See also

`summary_stats()`
"""
function rng(x::AbstractArray)::Float64
    length(x) > 0 || throw(ArgumentError("x must not be empty."))

    return Float64(maximum(x) - minimum(x))
end
