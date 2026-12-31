# ------------------------------------------------------------------------------
# least-squares design of linear-phase FIR filters: the amplitude response
# A(x) = ∑ aₙ cos(πnx) with the smallest weighted squared error ∫ w(x) (A(x) - d(x))² dx,
# x = f / Nyquist frequency; d and w are linear between the band edges
# ------------------------------------------------------------------------------

# ∫ u(x) v(x) cos(πnx) dx; u, v: values at the knots x, linear between them
function _firls_int(
    x::AbstractVector, u::AbstractVector, v::AbstractVector, n::Real,
)::Float64
    s = 0.0
    θ = pi * n
    for i = 1:(length(x) - 1)
        h = x[i + 1] - x[i]
        h > 0 || continue
        p1, p2 = u[i] * v[i], u[i + 1] * v[i + 1]
        if n == 0
            s += h / 6 * (p1 + (u[i] + u[i + 1]) * (v[i] + v[i + 1]) + p2)
        else
            # by parts: p sin(θx) / θ + p' cos(θx) / θ² - p'' sin(θx) / θ³, p = u v
            du, dv = (u[i + 1] - u[i]) / h, (v[i + 1] - v[i]) / h
            d1, d2 = du * v[i] + u[i] * dv, du * v[i + 1] + u[i + 1] * dv
            c = 2 * du * dv / θ^2
            s += ((p2 - c) * sinpi(n * x[i + 1]) - (p1 - c) * sinpi(n * x[i])) / θ
            s += (d2 * cospi(n * x[i + 1]) - d1 * cospi(n * x[i])) / θ^2
        end
    end
    return s
end

"""
    _firls(taps, f, d, w; <keyword arguments>)

Design a linear-phase (symmetric) FIR filter by weighted least squares.

# Arguments

- `taps::Int64`: number of filter coefficients
- `f::AbstractVector`: band edges in Hz, ascending, from 0 to `fs / 2`
- `d::AbstractVector`: desired amplitude at the band edges, linear between them
- `w::AbstractVector`: weights at the band edges, linear between them
- `fs::Real`: sampling rate in Hz

# Returns

- `Vector{Float64}`: filter coefficients
"""
function _firls(
    taps::Int64,
    f::AbstractVector,
    d::AbstractVector,
    w::AbstractVector;
    fs::Real,
)::Vector{Float64}
    # validate
    taps >= 1 || throw(ArgumentError("taps must be ≥ 1."))
    fs > 0 || throw(ArgumentError("fs must be > 0."))
    length(f) == length(d) == length(w) ||
        throw(ArgumentError("f, d and w must have the same length."))
    issorted(f) && f[1] == 0 && f[end] == fs / 2 ||
        throw(ArgumentError("f must be ascending, from 0 to fs / 2."))

    x = f ./ (fs / 2)

    # cosines of the amplitude response: n = 0, 1, … (odd number of taps) or 1/2, 3/2, …
    n = (0:((taps + 1) ÷ 2 - 1)) .+ (isodd(taps) ? 0.0 : 0.5)

    # normal equations; 2 cos(πix) cos(πjx) = cos(π(i - j)x) + cos(π(i + j)x)
    q = [_firls_int(x, w, ones(length(x)), k) for k = 0:(2 * length(n) - 1)]
    qm = [q[Int64(abs(i - j)) + 1] + q[Int64(i + j) + 1] for i in n, j in n]
    h = qm \ [_firls_int(x, w, d, k) for k in n]

    return isodd(taps) ? [reverse(h[2:end]); 2 * h[1]; h[2:end]] : [reverse(h); h]
end
