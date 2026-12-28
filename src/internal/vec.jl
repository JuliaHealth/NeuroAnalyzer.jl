"""
    _flipx(s)

Flip a signal along the amplitude axis: returns `mean(s) - s`, i.e. the negated signal shifted by its mean.

Maxima of `s` become minima of the result and vice versa, at the same positions (used to find the minima of `s` with a peak finder).

# Returns

- `Vector{Float64}`: flipped signal of the same length as `s`
"""
function _flipx(s::AbstractVector)::Vector{Float64}
    m = mean(s)
    return m .- s
end

"""
    _zeros(s)

Count the number of zero crossings in signal `s`.

A zero crossing is detected wherever the sign of consecutive samples differs.
"""
_zeros(s::AbstractVector)::Int64 =
    count(i -> sign(s[i]) - sign(s[i - 1]) != 0, (firstindex(s) + 1):lastindex(s))

"""
    _window_indices(n, wlen, wstep, full)

Return start/end index pairs for a sliding window over a signal of length `n`.

# Arguments

- `n::Int64`: total signal length
- `wlen::Int64`: window length in samples
- `wstep::Int64`: step between window starts (the overlap between consecutive windows is `wlen - wstep`)
- `full::Bool`: if `true`, omit any trailing partial window; if `false`, include it

# Returns

- `Matrix{Int64}`: Nx2 matrix where each row is `[start, stop]` (1-based, inclusive)

# Notes

`vcat` inside a loop is O(n²) — this implementation collects start indices first then builds the matrix in one pass to avoid repeated allocation.
"""
function _window_indices(
    n::Int64,
    wlen::Int64,
    wstep::Int64,
    full::Bool,
)::Matrix{Int64}
    # validate (wstep < 1 would loop forever)
    wlen >= 1 || throw(ArgumentError("wlen must be ≥ 1."))
    wstep >= 1 || throw(ArgumentError("wstep must be ≥ 1."))

    # number of complete windows, start of the next one
    n_win = n >= wlen ? (n - wlen) ÷ wstep + 1 : 0
    idx   = n_win * wstep + 1
    # optionally include a trailing partial window
    !full && idx <= n && (n_win += 1)
    w = Matrix{Int64}(undef, n_win, 2)
    @inbounds for i = 1:n_win
        w[i, 1] = (i - 1) * wstep + 1
        w[i, 2] = min(w[i, 1] + wlen - 1, n)
    end
    return w
end

"""
    _split(s; <keyword arguments>)

Split signal `s` into overlapping windows of length `wlen`.

The last window may be shorter than `wlen` if the signal length is not an exact multiple of the step.

# Arguments

- `s::AbstractVector`: input signal
- `wlen::Int64`: window length in samples
- `wstep::Int64=max(1, wlen - round(Int64, wlen * 0.9))`: step between window starts in samples, from 1 to `wlen`; default: the windows overlap by 90%

# Returns

- `Vector{Vector{Float64}}`: vector of windows, each of length ≤ `wlen`
"""
function _split(
    s::AbstractVector;
    wlen::Int64,
    wstep::Int64 = max(1, wlen - round(Int64, wlen * 0.9)),
)::Vector{Vector{Float64}}
    idx_mat = _window_indices(length(s), wlen, wstep, false)
    return [
        Vector{Float64}(@view(s[idx_mat[i, 1]:idx_mat[i, 2]])) for i in axes(idx_mat, 1)
    ]
end

"""
    _fsplit(s; <keyword arguments>)

Split signal `s` into overlapping windows of exactly `wlen` samples.

Unlike `_split`, trailing partial windows are discarded.

# Arguments

- `s::AbstractVector`: input signal
- `wlen::Int64`: window length in samples
- `wstep::Int64=max(1, wlen - round(Int64, wlen * 0.9))`: step between window starts in samples, from 1 to `wlen`; default: the windows overlap by 90%

# Returns

- `Vector{Vector{Float64}}`: vector of complete windows, each of length `wlen`
"""
function _fsplit(
    s::AbstractVector;
    wlen::Int64,
    wstep::Int64 = max(1, wlen - round(Int64, wlen * 0.9)),
)::Vector{Vector{Float64}}
    idx_mat = _window_indices(length(s), wlen, wstep, true)
    return [
        Vector{Float64}(@view(s[idx_mat[i, 1]:idx_mat[i, 2]])) for i in axes(idx_mat, 1)
    ]
end

"""
    _chunks(n; <keyword arguments>)

Return start/stop index pairs for all windows over a signal of length `n` (or `length(s)`). The last window may be shorter than `wlen`.

# Arguments

- `n::Int64`: signal length
- `wlen::Int64`: window length in samples
- `wstep::Int64=max(1, wlen - round(Int64, wlen * 0.9))`: step between window starts in samples, from 1 to `wlen`; default: the windows overlap by 90%

# Returns

- `Matrix{Int64}`: Nx2 matrix of `[start stop]` index pairs (1-based, inclusive)
"""
function _chunks(
    n::Int64;
    wlen::Int64,
    wstep::Int64 = max(1, wlen - round(Int64, wlen * 0.9)),
)::Matrix{Int64}
    return _window_indices(n, wlen, wstep, false)
end

"""
    _chunks(s; <keyword arguments>)

Return start/stop index pairs for all windows over a signal of length `n` (or `length(s)`). The last window may be shorter than `wlen`.

# Arguments

- `s::AbstractVector`: input signal
- `wlen::Int64`: window length in samples
- `wstep::Int64=max(1, wlen - round(Int64, wlen * 0.9))`: step between window starts in samples, from 1 to `wlen`; default: the windows overlap by 90%

# Returns

- `Matrix{Int64}`: Nx2 matrix of `[start stop]` index pairs (1-based, inclusive)
"""
_chunks(
    s::AbstractVector;
    wlen::Int64,
    wstep::Int64 = max(1, wlen - round(Int64, wlen * 0.9)),
)::Matrix{Int64} = _chunks(length(s); wlen = wlen, wstep = wstep)

"""
    _fchunks(n; <keyword arguments>)

Return start/stop index pairs for complete windows only. Trailing partial windows
are omitted.

# Arguments

- `n::Int64`: signal length
- `wlen::Int64`: window length in samples
- `wstep::Int64=max(1, wlen - round(Int64, wlen * 0.9))`: step between window starts in samples, from 1 to `wlen`; default: the windows overlap by 90%

# Returns

- `Matrix{Int64}`: Nx2 matrix of `[start stop]` index pairs (1-based, inclusive)
"""
function _fchunks(
    n::Int64;
    wlen::Int64,
    wstep::Int64 = max(1, wlen - round(Int64, wlen * 0.9)),
)::Matrix{Int64}
    return _window_indices(n, wlen, wstep, true)
end

"""
    _fchunks(s; <keyword arguments>)

Return start/stop index pairs for complete windows only. Trailing partial windows are omitted.

# Arguments

- `s::AbstractVector`: input signal
- `wlen::Int64`: window length in samples
- `wstep::Int64=max(1, wlen - round(Int64, wlen * 0.9))`: step between window starts in samples, from 1 to `wlen`; default: the windows overlap by 90%

# Returns

- `Matrix{Int64}`: Nx2 matrix of `[start stop]` index pairs (1-based, inclusive)
"""
_fchunks(
    s::AbstractVector;
    wlen::Int64,
    wstep::Int64 = max(1, wlen - round(Int64, wlen * 0.9)),
)::Matrix{Int64} = _fchunks(length(s); wlen = wlen, wstep = wstep)

"""
    _dot(x, y)

Calculate the dot product of two real vectors. Used in multithreaded loops instead of `dot()`: for long vectors BLAS starts its own threads, which slow down the threads of the loop.

# Arguments

- `x::AbstractVector`
- `y::AbstractVector`

# Returns

- `Float64`
"""
function _dot(x::AbstractVector, y::AbstractVector)::Float64
    length(x) == length(y) ||
        throw(ArgumentError("Both vectors must have the same length."))
    d = 0.0
    @inbounds @simd for i in eachindex(x, y)
        d += x[i] * y[i]
    end
    return d
end
