export filter_poly
export filter_poly!

"""
    _filter_poly(s; <keyword arguments>)

Filter a signal using a piecewise polynomial (Savitzky-Golay-style) filter.

The signal is split into non-overlapping windows. A polynomial of degree `order` is fitted to each window and used to replace the raw samples. Window boundaries are then smoothed with a Loess regression to suppress discontinuities between adjacent windows.

# Arguments

- `s::AbstractVector`: signal vector
- `order::Int64=8`: polynomial degree; must be ≥ 2 and < `window`
- `window::Int64=10`: window length in samples; must satisfy `1 ≤ window ≤ length(s)`

# Returns

- `Vector{Float64}`: filtered signal of the same length as `s`
"""
function _filter_poly(
    s::AbstractVector;
    order::Int64 = 8,
    window::Int64 = 10,
)::Vector{Float64}
    # validate
    order >= 2 || throw(ArgumentError("order must be ≥ 2."))
    (window >= 1 && window <= length(s)) ||
        throw(ArgumentError("window must be in [1, $(length(s))]."))
    order < window || throw(ArgumentError("order must be < window ($window)."))

    return _filter_poly(s, _filter_poly_config(length(s); order = order, window = window))
end

# fits of all windows and junctions of a signal of `n` samples: they are linear functions of the
# samples in the window, the same for each window of the same length
function _filter_poly_config(
    n::Int64;
    order::Int64,
    window::Int64,
)::@NamedTuple{
    window::Int64,
    window_n::Int64,
    window_last::Int64,
    half::Int64,
    smoother::Union{Nothing, Matrix{Float64}},
    q::Matrix{Float64},
    q_last::Matrix{Float64},
}
    window_n = n ÷ window
    window_last = n - window_n * window
    half = window ÷ 4
    # LOESS smoothing of a junction is linear, too; it is worth calculating its matrix only
    # if there are more junctions than samples in each of them
    m = 2 * half + 1
    smoother = nothing
    if half > 0 && window_n - 1 > m
        t = collect(1.0:m)
        smoother = reduce(
            hcat,
            [Loess.predict(Loess.loess(t, Float64.(1:m .== i); span = 1.0), t) for i = 1:m],
        )
    end
    return (;
        window, window_n, window_last, half, smoother,
        q = _poly_basis(window, order),
        q_last = _poly_basis(window + window_last, order),
    )
end

# orthonormal basis of polynomials of the given order at `n` equally spaced points
function _poly_basis(n::Int64, order::Int64)::Matrix{Float64}
    t = n == 1 ? [0.0] : collect(range(-1, 1, n))
    # Chebyshev polynomials: well-conditioned also for high orders
    v = [cos(k * acos(clamp(ti, -1, 1))) for ti in t, k = 0:min(order, n - 1)]
    return Matrix(LinearAlgebra.qr(v).Q)
end

function _filter_poly(s::AbstractVector, cfg::NamedTuple)::Vector{Float64}
    window, window_n, half = cfg.window, cfg.window_n, cfg.half
    s_filtered = Vector{Float64}(s)

    # polynomial of each window; the last window includes the remaining samples
    @inbounds for window_idx = 1:window_n
        i1 = (window_idx - 1) * window + 1
        i2 = window_idx * window
        q = cfg.q
        window_idx == window_n && (i2 += cfg.window_last; q = cfg.q_last)
        for k in axes(q, 2)
            # coefficient of the k-th basis polynomial
            c = 0.0
            for i = i1:i2
                c += s[i] * q[i - i1 + 1, k]
            end
            for i = i1:i2
                s_filtered[i] = (k == 1 ? 0.0 : s_filtered[i]) + c * q[i - i1 + 1, k]
            end
        end
    end

    # smooth junctions between windows, their first and last samples are not changed
    half == 0 && return s_filtered
    x = zeros(2 * half + 1)
    @inbounds for junction = window:window:(window * (window_n - 1))
        j1 = junction - half
        copyto!(x, 1, s_filtered, j1, length(x))
        if isnothing(cfg.smoother)
            t = collect(1.0:length(x))
            y = Loess.predict(Loess.loess(t, x; span = 1.0), t)
            for i = 2:(length(x) - 1)
                s_filtered[j1 + i - 1] = y[i]
            end
        else
            for i = 2:(length(x) - 1)
                y = 0.0
                for j in eachindex(x)
                    y += cfg.smoother[i, j] * x[j]
                end
                s_filtered[j1 + i - 1] = y
            end
        end
    end

    return s_filtered
end

"""
    _filter_poly(s; <keyword arguments>)

Apply a piecewise polynomial filter to every channel × epoch slice of a 3-D signal array.

# Arguments

- `s::AbstractArray`: 3-D signal array, shape (channels, samples, epochs)
- `order::Int64=8`: polynomial degree; must be ≥ 2 and < `window`
- `window::Int64=10`: window length in samples; must satisfy `1 ≤ window ≤ size(s, 2)`

# Returns

- `Array{Float64, 3}`: filtered array of the same shape as `s`
"""
function _filter_poly(
    s::AbstractArray;
    order::Int64 = 8,
    window::Int64 = 10,
)::Array{Float64, 3}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    # pre-allocate output
    s_filtered = similar(s, Float64)
    # validate the arguments
    _filter_poly(zeros(size(s, 2)); order = order, window = window)
    cfg = _filter_poly_config(size(s, 2); order = order, window = window)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        s_filtered[ch_idx, :, ep_idx] = _filter_poly(@view(s[ch_idx, :, ep_idx]), cfg)
    end

    return s_filtered
end

"""
    filter_poly(obj; <keyword arguments>)

Apply a piecewise polynomial filter to selected channels of a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `order::Int64=8`: polynomial degree; must be ≥ 2 and < `window`
- `window::Int64=10`: window length in samples; must satisfy `1 ≤ window ≤ epoch_len(obj)`

# Returns

- `NeuroAnalyzer.NEURO`: new object with filtered channels

# See also

`filter_sg()`, `filter_mavg()`, `filter_mmed()`
"""
function filter_poly(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    order::Int64 = 8,
    window::Int64 = 10,
)::NA.NEURO
    obj_new = deepcopy(obj)
    filter_poly!(obj_new; ch = ch, order = order, window = window)

    return obj_new
end

"""
    filter_poly!(obj; <keyword arguments>)

Apply a piecewise polynomial filter in-place to selected channels of a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `order::Int64=8`: polynomial degree; must be ≥ 2 and < `window`
- `window::Int64=10`: window length in samples; must satisfy `1 ≤ window ≤ epoch_len(obj)`

# Returns

- `Nothing`

# See also

`filter_sg()`, `filter_mavg()`, `filter_mmed()`
"""
function filter_poly!(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    order::Int64 = 8,
    window::Int64 = 10,
)::Nothing
    # resolve channel names to integer indices
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    obj.data[ch, :, :] = _filter_poly(
        @view(obj.data[ch, :, :]);
        order = order,
        window = window,
    )
    _history!(obj, "filter_poly", (; ch, order, window))

    return nothing
end
