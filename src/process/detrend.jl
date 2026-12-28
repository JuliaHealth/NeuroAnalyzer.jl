export detrend
export detrend!

# samples at which the local regression is fitted; between them the trend is interpolated: the
# signal is divided into halves until the parts have at most `leaf` samples (Cleveland & Grosse
# 1991)
function _loess_nodes(n::Int64, leaf::Int64)::Vector{Int64}
    nodes = Set([1, n])
    parts = [1:n]
    while !isempty(parts)
        r = pop!(parts)
        length(r) <= leaf && continue
        m = first(r) + (length(r) + 1) ÷ 2 - 1
        push!(nodes, m)
        length(r) > 1 && push!(parts, first(r):m, (m + 1):last(r))
    end
    return sort!(collect(nodes))
end

# weights of the `q` samples closest to the sample `v` of `n`, which give the value and the slope
# (per sample) of the local quadratic fit at `v`: (samples, weights (samples × 2))
function _loess_weights(
    n::Int64,
    q::Int64,
    v::Int64,
)::Tuple{UnitRange{Int64}, Matrix{Float64}}
    from = clamp(v - (q - 1) ÷ 2, 1, n - q + 1)
    r = from:(from + q - 1)
    d = max(v - first(r), last(r) - v, 1)
    # time is scaled to [-1, 1]: with the numbers of samples the fit is not accurate in long
    # signals; in very short ones it has no single solution and would depend on the scale
    scale = q < 8 ? 1 : d
    w = [sqrt((1 - (abs(t - v) / d)^3)^3) for t in r]
    x = [w[i] * ((r[i] - v) / scale)^p for i in eachindex(r), p = 0:2]
    return r, (pinv(x)[1:2, :] .* w')' ./ [1 scale]
end

# remove the local regression (degree 2, tricubic weights, span `f`) from each channel and epoch;
# the same as `Loess.jl`, but the weights are calculated once
function _detrend_loess(s::AbstractArray, f::Float64)::Array{Float64, 3}
    f <= 1 || throw(ArgumentError("f must be in (0, 1]."))
    ch_n, n, ep_n = size(s)
    s_new = Array{Float64, 3}(s)
    nodes = _loess_nodes(n, floor(Int64, 0.2 * f * n))
    q = max(1, floor(Int64, f * n))

    # value and slope of the trend at the nodes, shape (channels, 2, nodes, epochs)
    b = Array{Float64, 4}(undef, ch_n, 2, length(nodes), ep_n)
    _blas_serial() do
        Threads.@threads for i in eachindex(nodes)
            r, w = _loess_weights(n, q, nodes[i])
            for ep = 1:ep_n
                mul!(@view(b[:, :, i, ep]), @view(s_new[:, r, ep]), w)
            end
        end
    end

    # subtract the trend: cubic polynomials between the nodes
    Threads.@threads for ep = 1:ep_n
        @inbounds for i in eachindex(nodes)
            v = nodes[i]
            for ch = 1:ch_n
                s_new[ch, v, ep] -= b[ch, 1, i, ep]
            end
            i == length(nodes) && break
            h = nodes[i + 1] - v
            for t = 1:(h - 1)
                u = t / h
                h00, h10 = (1 + 2u) * (1 - u)^2, h * u * (1 - u)^2
                h01, h11 = u^2 * (3 - 2u), h * u^2 * (u - 1)
                @simd for ch = 1:ch_n
                    s_new[ch, v + t, ep] -=
                        h00 * b[ch, 1, i, ep] + h10 * b[ch, 2, i, ep] +
                        h01 * b[ch, 1, i + 1, ep] + h11 * b[ch, 2, i + 1, ep]
                end
            end
        end
    end

    return s_new
end

"""
    _detrend(s; <keyword arguments>)

Remove a trend.

# Arguments

- `s::AbstractVector`: signal vector; must contain at least 2 elements
- `type::Symbol=:linear`: detrending method:
    - `:linear`: subtract a 1st-order polynomial (linear trend); equivalent to `:poly` with `order=1`
    - `:ls`: subtract a linear least-squares fit using an efficient closed-form solution
    - `:poly`: subtract a polynomial of degree `order` fitted with `Polynomials.fit`
    - `:loess`: subtract a Loess smooth fitted with smoothing factor `f`
    - `:mean`: subtract the signal mean
    - `:constant`: subtract `offset`
- `offset::Real=0`: constant subtracted when `type = :constant`
- `order::Int64=1`: polynomial degree for `type = :poly`; must be ≥ 1 and < `length(s)`
- `f::Float64=1.0`: loess smoothing span ∈ `(0, 1]` for `type = :loess`

# Returns

- `Vector{Float64}`: detrended signal of the same length as `s`
"""
function _detrend(
    s::AbstractVector;
    type::Symbol = :linear,
    offset::Real = 0,
    order::Int64 = 1,
    f::Float64 = 1.0,
)::Vector{Float64}
    # validate
    _check_var(type, [:ls, :linear, :mean, :constant, :poly, :loess], "type")
    f > 0 || throw(ArgumentError("f must be > 0."))
    order >= 1 || throw(ArgumentError("order must be ≥ 1."))

    # synthetic time points
    t = 1.0:length(s)

    if type === :loess
        return vec(_detrend(reshape(s, 1, :, 1); type = :loess, f = f))

    elseif type === :poly
        p = Polynomials.fit(t, s, order)
        trend = [p(ti) for ti in t]
        return s .- trend

    elseif type === :mean
        return s .- mean(s)

    elseif type === :constant
        return s .- offset

    elseif type === :ls
        T = eltype(s)
        N = length(s)
        # build design matrix A = [t  1] with t ∈ [0, 1]
        A = Matrix{T}(undef, N, 2)
        A[:, 1] = range(T(0), T(1); length = N)
        A[:, 2] .= one(T)
        # closed-form OLS: coefficients = (AᵀA)⁻¹ Aᵀ s
        R = A' * A
        Rinv = inv(R)
        return s .- A * (Rinv * (A' * s))

    elseif type === :linear
        # least-squares line through the mean of the signal at the mean time
        t_m = mean(t)
        s_m = mean(s)
        st = 0.0
        tt = 0.0
        @inbounds for i in eachindex(t)
            st += (t[i] - t_m) * (s[i] - s_m)
            tt += (t[i] - t_m)^2
        end
        slope = tt > 0 ? st / tt : 0.0
        return s .- (s_m .+ slope .* (t .- t_m))
    end
end

"""
    _detrend(s; <keyword arguments>)

Remove a trend in a 3-D signal array.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `type::Symbol=:linear`: detrending method:
    - `:linear`: subtract a 1st-order polynomial (linear trend); equivalent to `:poly` with `order=1`
    - `:ls`: subtract a linear least-squares fit using an efficient closed-form solution
    - `:poly`: subtract a polynomial of degree `order` fitted with `Polynomials.fit`
    - `:loess`: subtract a Loess smooth fitted with smoothing factor `f`
    - `:mean`: subtract the signal mean
    - `:constant`: subtract `offset`
- `offset::Real=0`: constant subtracted when `type = :constant`
- `order::Int64=1`: polynomial degree for `type = :poly`; must be ≥ 1 and < `length(s)`
- `f::Float64=1.0`: loess smoothing span ∈ `(0, 1]` for `type = :loess`

# Returns

- `Array{Float64, 3}`: detrended array of the same shape as `s`
"""
function _detrend(
    s::AbstractArray;
    type::Symbol = :linear,
    offset::Real = 0,
    order::Int64 = 1,
    f::Float64 = 1.0,
)::Array{Float64, 3}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    # the weights of the local fits are the same for all channels and epochs
    type === :loess && return _detrend_loess(s, f)

    # pre-allocate output
    s_new = similar(s, Float64)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        s_new[ch_idx, :, ep_idx] = _detrend(
            @view(s[ch_idx, :, ep_idx]),
            type = type,
            offset = offset,
            order = order,
            f = f,
        )
    end

    return s_new
end

"""
    detrend(obj; <keyword arguments>)

Remove a trend from selected channels of a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `type::Symbol=:linear`: detrending method:
    - `:linear`: subtract a 1st-order polynomial (linear trend); equivalent to `:poly` with `order=1`
    - `:ls`: subtract a linear least-squares fit using an efficient closed-form solution
    - `:poly`: subtract a polynomial of degree `order` fitted with `Polynomials.fit`
    - `:loess`: subtract a Loess smooth fitted with smoothing factor `f`
    - `:mean`: subtract the signal mean
    - `:constant`: subtract `offset`
- `offset::Real=0`: constant subtracted when `type = :constant`
- `order::Int64=1`: polynomial degree for `type = :poly`; must be ≥ 1 and < `length(s)`
- `f::Float64=1.0`: loess smoothing span ∈ `(0, 1]` for `type = :loess`

# Returns

- `NeuroAnalyzer.NEURO`: new object with detrended channels

# See also

`remove_dc()`, `filter()`

# Examples

```julia
eeg = detrend(eeg; ch = "eeg")
eeg = detrend(eeg; ch = "eeg", type = :poly, order = 3)
```
"""
function detrend(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    type::Symbol = :linear,
    offset::Real = 0,
    order::Int64 = 1,
    f::Float64 = 1.0,
)::NA.NEURO
    obj_new = deepcopy(obj)
    detrend!(obj_new; ch = ch, type = type, offset = offset, order = order, f = f)

    return obj_new
end

"""
    detrend!(obj; <keyword arguments>)

Remove a trend in-place from selected channels of a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `type::Symbol=:linear`: detrending method:
    - `:linear`: subtract a 1st-order polynomial (linear trend); equivalent to `:poly` with `order=1`
    - `:ls`: subtract a linear least-squares fit using an efficient closed-form solution
    - `:poly`: subtract a polynomial of degree `order` fitted with `Polynomials.fit`
    - `:loess`: subtract a Loess smooth fitted with smoothing factor `f`
    - `:mean`: subtract the signal mean
    - `:constant`: subtract `offset`
- `offset::Real=0`: constant subtracted when `type = :constant`
- `order::Int64=1`: polynomial degree for `type = :poly`; must be ≥ 1 and < `length(s)`
- `f::Float64=1.0`: loess smoothing span ∈ `(0, 1]` for `type = :loess`

# Returns

- `Nothing`

# See also

`remove_dc()`, `filter()`

# Examples

```julia
detrend!(eeg; ch = "eeg")
detrend!(eeg; ch = "eeg", type = :poly, order = 3)
```
"""
function detrend!(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    type::Symbol = :linear,
    offset::Real = 0,
    order::Int64 = 1,
    f::Float64 = 1.0,
)::Nothing
    # resolve channel names to integer indices
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    obj.data[ch, :, :] = _detrend(
        @view(obj.data[ch, :, :]);
        type = type,
        offset = offset,
        order = order,
        f = f,
    )
    _history!(obj, "detrend", (; ch, type, offset, order, f))

    return nothing
end
