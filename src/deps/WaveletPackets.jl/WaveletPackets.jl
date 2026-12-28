module WaveletPackets

using Wavelets: WT

export wpd
export iwpd

# ------------------------------------------------------------------------------
# undecimated wavelet packet decomposition of a signal (periodic boundaries): the children of
# node k are the nodes 2k (low-pass) and 2k + 1 (high-pass), node 1 is the signal; at depth d
# the filters are upsampled (2^d - 1 zeros between the taps)
# ------------------------------------------------------------------------------

# circular filtering: y[i] = Σⱼ f[j] * x[i + offset + (j - 1) * step]; `add`: added to y
function circ_filter!(
    y::AbstractVector{Float64},
    x::AbstractVector{Float64},
    f::Vector{Float64},
    offset::Int64,
    step::Int64;
    add::Bool = false,
)::Nothing
    n = length(x)
    step = mod(step, n)
    @inbounds for i in eachindex(y)
        k = mod1(i + offset, n)
        v = 0.0
        for a in f
            v += a * x[k]
            k += step
            k > n && (k -= n)
        end
        y[i] = add ? y[i] + v : v
    end
    return nothing
end

"""
    wpd_filters(wt, type)

Low-pass and high-pass filters of the undecimated wavelet packet decomposition.

# Arguments

- `wt::WT.OrthoFilter`: orthogonal wavelet
- `type::Symbol`:
    - `:sdwt`: stationary transform: filters of the wavelet
    - `:acdwt`: autocorrelation transform (Saito & Beylkin 1993): autocorrelations of the filters of the wavelet (symmetric: no phase shift)

# Returns

Named tuple:

- `lo::Vector{Float64}`: low-pass filter
- `hi::Vector{Float64}`: high-pass filter
- `lo_first::Int64`: position of the first tap of the low-pass filter relative to the output sample (in taps)
- `hi_first::Int64`: position of the first tap of the high-pass filter
"""
function wpd_filters(
    wt::WT.OrthoFilter,
    type::Symbol,
)::@NamedTuple{
    lo::Vector{Float64},
    hi::Vector{Float64},
    lo_first::Int64,
    hi_first::Int64,
}
    if type === :sdwt
        lo, hi = WT.makereverseqmfpair(wt, true)
        return (
            lo = Vector{Float64}(reverse(lo)),
            hi = Vector{Float64}(reverse(hi)),
            lo_first = -1,
            hi_first = 1 - length(hi),
        )
    else
        q = WT.qmf(wt)
        n = length(q)
        # autocorrelation of the filter at the lags 1:(n - 1)
        a = [sum(q[i] * q[i + k] for i = 1:(n - k)) for k = 1:(n - 1)] ./ sqrt(2)
        c = 1 / sqrt(2)
        return (
            lo = vcat(reverse(a), c, a),
            hi = vcat(-reverse(a), c, -a),
            lo_first = 1 - n,
            hi_first = 1 - n,
        )
    end
end

"""
    wpd(s, wt, l; type)

Undecimated wavelet packet decomposition.

# Arguments

- `s::AbstractVector`: signal
- `wt::WT.OrthoFilter`: orthogonal wavelet
- `l::Int64`: number of levels
- `type::Symbol`: `:sdwt` (stationary) or `:acdwt` (autocorrelation) transform

# Returns

- `Matrix{Float64}`: coefficients (samples × `2^(l + 1) - 1` nodes)
"""
function wpd(s::AbstractVector, wt::WT.OrthoFilter, l::Int64; type::Symbol)::Matrix{Float64}
    f = wpd_filters(wt, type)
    dc = zeros(length(s), 2^(l + 1) - 1)
    dc[:, 1] = s
    for k = 1:(2 ^ l - 1)
        # 2^depth of the node
        st = prevpow(2, k)
        v = @view dc[:, k]
        circ_filter!(@view(dc[:, 2k]), v, f.lo, f.lo_first * st, st)
        circ_filter!(@view(dc[:, 2k + 1]), v, f.hi, f.hi_first * st, st)
    end
    return dc
end

"""
    iwpd(dc, wt, l; type)

Inverse of `wpd()`: reconstruct the signal from the nodes of the last level.

# Arguments

- `dc::Matrix{Float64}`: coefficients (samples × `2^(l + 1) - 1` nodes); only the last `2^l` nodes are used
- `wt::WT.OrthoFilter`: orthogonal wavelet
- `l::Int64`: number of levels
- `type::Symbol`: `:sdwt` (stationary) or `:acdwt` (autocorrelation) transform

# Returns

- `Vector{Float64}`
"""
function iwpd(
    dc::Matrix{Float64},
    wt::WT.OrthoFilter,
    l::Int64;
    type::Symbol,
)::Vector{Float64}
    dc = copy(dc)
    if type === :sdwt
        # the inverse is half of the adjoint transform, i.e. filtering with the time-reversed
        # filters (the mean of the inverses of the two decimated transforms: even and odd
        # samples)
        f = wpd_filters(wt, type)
        lo, hi = reverse(f.lo) ./ 2, reverse(f.hi) ./ 2
        lo_first = 1 - length(lo) - f.lo_first
        hi_first = 1 - length(hi) - f.hi_first
        for k = (2 ^ l - 1):-1:1
            st = prevpow(2, k)
            v = @view dc[:, k]
            circ_filter!(v, @view(dc[:, 2k]), lo, lo_first * st, st)
            circ_filter!(v, @view(dc[:, 2k + 1]), hi, hi_first * st, st; add = true)
        end
    else
        # the autocorrelation filters add up to a unit impulse × √2
        for k = (2 ^ l - 1):-1:1
            @views @. dc[:, k] = (dc[:, 2k] + dc[:, 2k + 1]) / sqrt(2)
        end
    end
    return dc[:, 1]
end

end
