# ------------------------------------------------------------------------------
# k-nearest neighbor estimators of information measures
#
# Kraskov-Stögbauer-Grassberger (KSG, algorithm 1) estimator of the mutual information and its
# extension to the conditional mutual information (Frenzel & Pompe 2007). In the marginal spaces,
# only the points strictly closer than the k-th neighbor in the joint space are counted, as in the
# original papers (Associations.jl also counts the points at this distance, which biases the
# estimates).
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

# number of the values `x` closer to each value than `e` (the value itself included); `s`: sorted
# values; `jobs`: number of such calculations that run at the same time (they share the threads)
function _count_closer!(
    c::Vector{Int64},
    s::Vector{Float64},
    x::AbstractVector{Float64},
    e::Vector{Float64};
    jobs::Int64 = 1,
)::Vector{Int64}
    n = length(s)
    # search in the sorted values; the limits are adjusted to the exact condition (rounding errors
    # of v ± e)
    Threads.@threads for r in _sample_blocks(n, jobs; min_len = 1024)
        @inbounds for i in r
            v = x[i]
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
            c[i] = max(hi - lo + 1, 0)
        end
    end
    return c
end

# KSG estimate of the mutual information I(x; y) in nats
function _ksg_mi(x::Vector{Float64}, y::Vector{Float64}, k::Int64)::Float64
    n = length(x)
    e = _kd_knn!(zeros(n), _kd_tree(permutedims([x y]); leaf = _kd_leaf(k)), k)
    psi = _digamma_table(n)
    nx, ny = (_count_closer!(zeros(Int64, n), sort(v), v, e) for v in (x, y))
    return psi[k] + psi[n] - mean(psi[nx[i]] + psi[ny[i]] for i = 1:n)
end

# work space for the estimates of the conditional mutual information I(x; y | z), used again for
# many estimates with the same numbers of points and dimensions
struct _KsgCmi
    nx::Int64               # number of dimensions of x (y: 1)
    xyz::Matrix{Float64}    # points (dimensions × points) in the joint and in the marginal spaces
    xz::Matrix{Float64}
    yz::Matrix{Float64}
    z::Matrix{Float64}
    t_xyz::_KdTree
    t_xz::_KdTree
    t_yz::_KdTree
    t_z::_KdTree
    e::Vector{Float64}      # distances to the k-th neighbor
    n_xz::Vector{Int64}     # numbers of closer points
    n_yz::Vector{Int64}
    n_z::Vector{Int64}
    psi::Vector{Float64}
end

# `nx`, `nz`: numbers of dimensions, `n`: number of points
_KsgCmi(nx::Int64, nz::Int64, n::Int64) = _KsgCmi(
    nx,
    (zeros(d, n) for d in (nx + 1 + nz, nx + nz, 1 + nz, nz))...,
    (_KdTree(d, n) for d in (nx + 1 + nz, nx + nz, 1 + nz, nz))...,
    zeros(n), (zeros(Int64, n) for _ = 1:3)..., _digamma_table(n),
)

# prepare the spaces without x (the same for all x), after `w.yz` is filled
function _ksg_target!(w::_KsgCmi)::Nothing
    nx = w.nx
    @inbounds for i in axes(w.yz, 2)
        w.xyz[nx + 1, i] = w.yz[1, i]
        for j in axes(w.z, 1)
            w.z[j, i] = w.xz[nx + j, i] = w.xyz[nx + 1 + j, i] = w.yz[1 + j, i]
        end
    end
    _kd_build!(w.t_yz, w.yz)
    # one dimension: only the sorted values are needed
    size(w.z, 1) == 1 ? sort!(copyto!(w.t_z.v, w.z)) : _kd_build!(w.t_z, w.z)
    return nothing
end

# estimate of the conditional mutual information in nats, after `_ksg_target!()`; x: the first `nx`
# rows of `w.xz`; `jobs`: number of estimates calculated at the same time
function _ksg_cmi!(w::_KsgCmi, k::Int64; jobs::Int64 = 1)::Float64
    @inbounds for i in axes(w.xz, 2), j = 1:w.nx
        w.xyz[j, i] = w.xz[j, i]
    end
    _kd_knn!(w.e, _kd_build!(w.t_xyz, w.xyz; leaf = _kd_leaf(k)), k; jobs)
    _kd_count!(w.n_xz, _kd_build!(w.t_xz, w.xz), w.e; jobs)
    _kd_count!(w.n_yz, w.t_yz, w.e; jobs)
    size(w.z, 1) == 1 ? _count_closer!(w.n_z, w.t_z.v, vec(w.z), w.e; jobs) :
    _kd_count!(w.n_z, w.t_z, w.e; jobs)
    psi = w.psi
    return psi[k] +
           mean(psi[w.n_z[i]] - psi[w.n_xz[i]] - psi[w.n_yz[i]] for i in eachindex(w.e))
end
