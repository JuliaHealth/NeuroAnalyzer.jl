# ------------------------------------------------------------------------------
# k-nearest neighbor estimators of information measures
#
# Kraskov-Stögbauer-Grassberger (KSG, algorithm 1) estimator of the mutual information and its
# extension to the conditional mutual information (Frenzel & Pompe 2007). The neighbors are
# searched for with NearestNeighbors.jl. In the marginal spaces, only the points strictly
# closer than the k-th neighbor in the joint space are counted, as in the original papers
# (Associations.jl also counts the points at this distance, which biases the estimates).
# ------------------------------------------------------------------------------

# digamma function of 1, 2, …, n
function _digamma_table(n::Int64)::Vector{Float64}
    d = Vector{Float64}(undef, n)
    d[1] = -Base.MathConstants.eulergamma
    for i = 2:n
        d[i] = d[i - 1] + 1 / (i - 1)
    end
    return d
end

# standardized signal (mean 0, SD 1) with very small noise (10⁻¹⁰ SD) added, so that no
# values are equal (e.g. of quantized signals); a flat signal remains flat
function _ksg_prepare(s::AbstractVector, rng::Random.AbstractRNG)::Vector{Float64}
    x = Vector{Float64}(s)
    x .-= mean(x)
    sd = std(x)
    sd > 0 || return zeros(length(x))
    return x ./ sd .+ 1e-10 .* randn(rng, length(x))
end

# distance of each point (column of `p`) to its k-th nearest neighbor (maximum norm)
function _knn_dist(p::Matrix{Float64}, k::Int64)::Vector{Float64}
    tree = NearestNeighbors.KDTree(p, NearestNeighbors.Chebyshev())
    # the point itself is its first neighbor
    e = Vector{Float64}(undef, size(p, 2))
    Threads.@threads for r in _sample_blocks(length(e), 1; min_len = 512)
        idx, dist = Vector{Int64}(undef, k + 1), Vector{Float64}(undef, k + 1)
        for i in r
            NearestNeighbors.knn!(idx, dist, tree, @view(p[:, i]), k + 1)
            e[i] = maximum(dist)
        end
    end
    return e
end

# counts of `_count_closer()` in more than one dimension, with a k-d tree (a separate function, as the type of the tree
# depends on the number of dimensions)
function _count_closer!(
    c::Vector{Int64},
    tree::NearestNeighbors.KDTree,
    p::Matrix{Float64},
    e::Vector{Float64},
)::Nothing
    Threads.@threads for i in eachindex(c)
        @inbounds c[i] =
            NearestNeighbors.inrangecount(tree, @view(p[:, i]), prevfloat(e[i]))
    end
    return nothing
end

# number of the points (columns of `p`) closer to each point than `e` (the point itself
# included)
function _count_closer(p::Matrix{Float64}, e::Vector{Float64})::Vector{Int64}
    n = size(p, 2)
    c = zeros(Int64, n)
    if size(p, 1) == 1
        # one dimension: search in the sorted values; the limits are adjusted to the exact
        # condition (rounding errors of v ± e)
        s = sort(vec(p))
        @inbounds for i = 1:n
            v = p[1, i]
            lo = searchsortedfirst(s, v - e[i])
            while lo <= n && v - s[lo] >= e[i]
                lo += 1
            end
            while lo > 1 && v - s[lo - 1] < e[i]
                lo -= 1
            end
            hi = searchsortedlast(s, v + e[i])
            while hi >= 1 && s[hi] - v >= e[i]
                hi -= 1
            end
            while hi < n && s[hi + 1] - v < e[i]
                hi += 1
            end
            c[i] = hi - lo + 1
        end
    else
        _count_closer!(c, NearestNeighbors.KDTree(p, NearestNeighbors.Chebyshev()), p, e)
    end
    return c
end

# KSG estimate of the mutual information I(x; y) in nats (points: columns of `x` and `y`)
function _ksg_mi(x::Matrix{Float64}, y::Matrix{Float64}, k::Int64)::Float64
    n = size(x, 2)
    e = _knn_dist(vcat(x, y), k)
    psi = _digamma_table(n)
    nx, ny = _count_closer(x, e), _count_closer(y, e)
    return psi[k] + psi[n] - mean(psi[nx[i]] + psi[ny[i]] for i = 1:n)
end

# estimate of the conditional mutual information I(x; y | z) in nats
function _ksg_cmi(
    x::Matrix{Float64},
    y::Matrix{Float64},
    z::Matrix{Float64},
    k::Int64,
)::Float64
    n = size(x, 2)
    e = _knn_dist(vcat(x, y, z), k)
    psi = _digamma_table(n)
    nxz, nyz = _count_closer(vcat(x, z), e), _count_closer(vcat(y, z), e)
    nz = _count_closer(z, e)
    return psi[k] + mean(psi[nz[i]] - psi[nxz[i]] - psi[nyz[i]] for i = 1:n)
end
