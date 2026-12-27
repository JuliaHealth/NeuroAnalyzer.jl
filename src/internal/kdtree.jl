# ------------------------------------------------------------------------------
# k-d tree for the maximum norm
#
# All points of a set are searched for at once (the k-th nearest neighbor of each point, the number
# of points within a distance of each point), so the search is made for whole leaves: the leaves
# that may be needed are found once for all points of a leaf. The points are stored in the order of
# the leaves, one column per dimension, so the distances to the points of a leaf are calculated with
# SIMD instructions. The results are exact.
# ------------------------------------------------------------------------------

# the arrays can be used again for other points (`_kd_build!()`)
struct _KdTree
    p::Matrix{Float64}      # points in the order of the leaves (points × dimensions)
    idx::Vector{Int64}      # their original numbers
    v::Vector{Float64}      # work space
    from::Vector{Int64}     # nodes: first and last point
    to::Vector{Int64}
    right::Vector{Int64}    # second child (the first child is the next node); 0: leaf
    lo::Vector{Float64}     # limits of the points of each node (dimensions of node 1, of node 2, …)
    hi::Vector{Float64}
end

# tree for `n` points in `d` dimensions, still without points
_KdTree(d::Int64, n::Int64) = _KdTree(
    zeros(n, d), zeros(Int64, n), zeros(n), Int64[], Int64[], Int64[], Float64[],
    Float64[],
)

# largest number of points in a leaf (there are at least half as many); if `k` neighbors are
# searched for, each leaf must have more points than that
_kd_leaf(k::Int64 = 0)::Int64 = max(32, 2 * (k + 1))

# tree of the points `p` (dimensions × points)
_kd_tree(p::Matrix{Float64}; leaf::Int64 = _kd_leaf())::_KdTree =
    _kd_build!(_KdTree(size(p)...), p; leaf)

function _kd_build!(t::_KdTree, p::Matrix{Float64}; leaf::Int64 = _kd_leaf())::_KdTree
    d, n = size(p)
    foreach(empty!, (t.from, t.to, t.right, t.lo, t.hi))
    copyto!(t.idx, 1:n)
    _kd_split!(t, p, 1, n, leaf)
    @inbounds for j = 1:d, i = 1:n
        t.p[i, j] = p[j, t.idx[i]]
    end
    return t
end

# add the node of the points `t.idx[a:b]` and its children; returns its number
function _kd_split!(
    t::_KdTree,
    p::Matrix{Float64},
    a::Int64,
    b::Int64,
    leaf::Int64,
)::Int64
    idx, v = t.idx, t.v
    push!(t.from, a)
    push!(t.to, b)
    push!(t.right, 0)
    node = length(t.from)
    # split in the dimension with the largest range
    dim, width = 1, -1.0
    for j in axes(p, 1)
        l, h = Inf, -Inf
        @inbounds @simd for i = a:b
            x = p[j, idx[i]]
            l = ifelse(x < l, x, l)
            h = ifelse(x > h, x, h)
        end
        push!(t.lo, l)
        push!(t.hi, h)
        h - l > width && ((dim, width) = (j, h - l))
    end
    b - a + 1 <= leaf && return node
    @inbounds for i = a:b
        v[i] = p[dim, idx[i]]
    end
    m = (a + b) ÷ 2
    _kd_select!(v, idx, a, b, m)
    _kd_split!(t, p, a, m, leaf)
    t.right[node] = _kd_split!(t, p, m + 1, b, leaf)
    return node
end

# order `v[a:b]` (and `idx`) so that the values at a:m are not larger than those at (m + 1):b
function _kd_select!(
    v::Vector{Float64},
    idx::Vector{Int64},
    a::Int64,
    b::Int64,
    m::Int64,
)::Nothing
    @inbounds while a < b
        # median of three
        x, y, z = v[a], v[(a + b) ÷ 2], v[b]
        w = max(min(x, y), min(max(x, y), z))
        i, j = a, b
        while i <= j
            while v[i] < w
                i += 1
            end
            while v[j] > w
                j -= 1
            end
            if i <= j
                v[i], v[j] = v[j], v[i]
                idx[i], idx[j] = idx[j], idx[i]
                i += 1
                j -= 1
            end
        end
        if m <= j
            b = j
        elseif m >= i
            a = i
        else
            break
        end
    end
    return nothing
end

# numbers of the leaves, and the largest number of points in them
function _kd_leaves(t::_KdTree)::Tuple{Vector{Int64}, Int64}
    leaves = findall(iszero, t.right)
    return leaves, maximum(i -> t.to[i] - t.from[i] + 1, leaves)
end

# smallest and largest possible distance between the points of the nodes `a` and `b`
@inline function _kd_range(t::_KdTree, a::Int64, b::Int64)::Tuple{Float64, Float64}
    near, far = 0.0, 0.0
    d = size(t.p, 2)
    @inbounds for j = 1:d
        ja, jb = (a - 1) * d + j, (b - 1) * d + j
        x, y = t.lo[ja] - t.hi[jb], t.lo[jb] - t.hi[ja]
        near = max(near, x, y)
        far = max(far, -x, -y)
    end
    return near, far
end

# smallest and largest possible distance between the point `i` and the points of a node
@inline function _kd_point_range(
    t::_KdTree,
    i::Int64,
    node::Int64,
)::Tuple{Float64, Float64}
    near, far = 0.0, 0.0
    d = size(t.p, 2)
    @inbounds for j = 1:d
        jn = (node - 1) * d + j
        x, y = t.lo[jn] - t.p[i, j], t.p[i, j] - t.hi[jn]
        near = max(near, x, y)
        far = max(far, -x, -y)
    end
    return near, far
end

# distances between the point `i` and the points `r`
@inline function _kd_dist!(
    d::Vector{Float64},
    t::_KdTree,
    i::Int64,
    r::UnitRange{Int64},
)::Nothing
    p, o = t.p, first(r) - 1
    @inbounds x = p[i, 1]
    @inbounds @simd for l in r
        d[l - o] = abs(x - p[l, 1])
    end
    for j = 2:size(p, 2)
        @inbounds x = p[i, j]
        @inbounds @simd for l in r
            y = abs(x - p[l, j])
            d[l - o] = ifelse(y > d[l - o], y, d[l - o])
        end
    end
    return nothing
end

# put the first `n` distances `d` into the column `c` of `near`: the smallest ones, ascending
@inline function _kd_nearest!(
    near::Matrix{Float64},
    c::Int64,
    d::Vector{Float64},
    n::Int64,
)::Nothing
    m = size(near, 1)
    @inbounds for l = 1:n
        x = d[l]
        x < near[m, c] || continue
        j = m
        while j > 1 && near[j - 1, c] > x
            near[j, c] = near[j - 1, c]
            j -= 1
        end
        near[j, c] = x
    end
    return nothing
end

# distance of each point of the tree (built with `leaf = _kd_leaf(k)`) to its k-th nearest
# neighbor; `jobs`: number of such calculations that run at the same time (they share the threads)
function _kd_knn!(
    e::Vector{Float64},
    t::_KdTree,
    k::Int64;
    jobs::Int64 = 1,
)::Vector{Float64}
    leaves, n = _kd_leaves(t)
    Threads.@threads for r in _sample_blocks(length(leaves), jobs; min_len = 16)
        # the point itself is its first neighbor
        d, near = zeros(n), zeros(k + 1, n)
        found, stack = Int64[], Int64[]
        for i in r
            _kd_knn_leaf!(e, t, leaves[i], d, near, found, stack)
        end
    end
    return e
end

function _kd_knn_leaf!(
    e::Vector{Float64},
    t::_KdTree,
    node::Int64,
    d::Vector{Float64},
    near::Matrix{Float64},
    found::Vector{Int64},
    stack::Vector{Int64},
)::Nothing
    m = size(near, 1)
    own = t.from[node]:t.to[node]
    # the neighbors in the same leaf give the upper limits of the distances
    fill!(near, Inf)
    e_max = 0.0
    @inbounds for (c, i) in enumerate(own)
        _kd_dist!(d, t, i, own)
        _kd_nearest!(near, c, d, length(own))
        e_max = max(e_max, near[m, c])
    end
    # other leaves that may have closer points
    empty!(found)
    push!(empty!(stack), 1)
    @inbounds while !isempty(stack)
        x = pop!(stack)
        (x == node || _kd_range(t, node, x)[1] >= e_max) && continue
        t.right[x] == 0 ? push!(found, x) : push!(stack, t.right[x], x + 1)
    end
    @inbounds for (c, i) in enumerate(own)
        for x in found
            _kd_point_range(t, i, x)[1] < near[m, c] || continue
            r = t.from[x]:t.to[x]
            _kd_dist!(d, t, i, r)
            _kd_nearest!(near, c, d, length(r))
        end
        e[t.idx[i]] = near[m, c]
    end
    return nothing
end

# number of points closer to each point of the tree than `e` (the point itself included); `jobs`:
# see `_kd_knn!()`
function _kd_count!(
    c::Vector{Int64},
    t::_KdTree,
    e::Vector{Float64};
    jobs::Int64 = 1,
)::Vector{Int64}
    leaves, n = _kd_leaves(t)
    Threads.@threads for r in _sample_blocks(length(leaves), jobs; min_len = 16)
        d = zeros(n)
        found, stack = Int64[], Int64[]
        for i in r
            _kd_count_leaf!(c, t, leaves[i], e, d, found, stack)
        end
    end
    return c
end

function _kd_count_leaf!(
    c::Vector{Int64},
    t::_KdTree,
    node::Int64,
    e::Vector{Float64},
    d::Vector{Float64},
    found::Vector{Int64},
    stack::Vector{Int64},
)::Nothing
    own = t.from[node]:t.to[node]
    e_min, e_max = extrema(i -> e[t.idx[i]], own)
    # `inside`: number of points in the nodes that are close enough to all points of the leaf
    inside = 0
    empty!(found)
    push!(empty!(stack), 1)
    @inbounds while !isempty(stack)
        x = pop!(stack)
        near, far = _kd_range(t, node, x)
        near >= e_max && continue
        if far < e_min
            inside += t.to[x] - t.from[x] + 1
        elseif t.right[x] == 0
            push!(found, x)
        else
            push!(stack, t.right[x], x + 1)
        end
    end
    @inbounds for i in own
        limit = e[t.idx[i]]
        n = inside
        for x in found
            near, far = _kd_point_range(t, i, x)
            near < limit || continue
            r = t.from[x]:t.to[x]
            if far < limit
                n += length(r)
            else
                _kd_dist!(d, t, i, r)
                h = 0
                @simd for l in eachindex(r)
                    h += d[l] < limit
                end
                n += h
            end
        end
        c[t.idx[i]] = n
    end
    return nothing
end
