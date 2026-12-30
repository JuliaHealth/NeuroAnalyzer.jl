module RandomForest

using Random: AbstractRNG, Random
using Statistics: mean, quantile

export rf_fit
export rf_predict

# ------------------------------------------------------------------------------
# random forest regression (Breiman 2001): bagged regression trees, each split chosen among
# a random subset of the features; the features are binned (at most 256 bins with equal
# numbers of samples), so that the best split of a node is found from a histogram
# ------------------------------------------------------------------------------

# regression tree: node k is a leaf (feature[k] == 0) or sends the samples with
# x[feature[k]] <= threshold[k] to node left[k], the others to node right[k]
struct RFTree
    feature::Vector{Int32}
    threshold::Vector{Float64}
    left::Vector{Int32}
    right::Vector{Int32}
    value::Vector{Float64}
end

RFTree() = RFTree(Int32[], Float64[], Int32[], Int32[], Float64[])

# add a leaf, return its number
function rf_leaf!(t::RFTree, value::Float64)::Int32
    push!(t.feature, 0)
    push!(t.threshold, 0.0)
    push!(t.left, 0)
    push!(t.right, 0)
    push!(t.value, value)
    return Int32(length(t.feature))
end

"""
    rf_tree(bins, edges, y, idx, mtry, min_leaf, rng)

Grow a regression tree on the samples `idx` (reordered in-place).

# Arguments

- `bins::Matrix{UInt8}`: binned features (samples × features): number of bin edges below the value
- `edges::Vector{Vector{Float64}}`: bin edges of each feature
- `y::AbstractVector{Float64}`: response
- `idx::Vector{Int64}`: samples of the tree (may be repeated)
- `mtry::Int64`: number of features tried at each split
- `min_leaf::Int64`: minimum number of samples in a leaf
- `rng::AbstractRNG`: random number generator

# Returns

- `RFTree`
"""
function rf_tree(
    bins::Matrix{UInt8},
    edges::Vector{Vector{Float64}},
    y::AbstractVector{Float64},
    idx::Vector{Int64},
    mtry::Int64,
    min_leaf::Int64,
    rng::AbstractRNG,
)::RFTree
    t = RFTree()
    features = collect(axes(bins, 2))
    n_bin = zeros(Int64, 256)   # number of samples in each bin
    s_bin = zeros(256)          # sum of the response in each bin

    # nodes to split: node number and the range of its samples in idx
    nodes = [(rf_leaf!(t, mean(@view y[idx])), 1, length(idx))]
    while !isempty(nodes)
        node, first_idx, last_idx = pop!(nodes)
        n = last_idx - first_idx + 1
        n < 2 * min_leaf && continue
        # deviations from the mean of the node: no loss of precision with large offsets
        m = t.value[node]
        best_gain = 0.0
        best_feature = 0
        best_bin = 0
        s_node = 0.0
        ss = 0.0
        @inbounds for k = first_idx:last_idx
            d = y[idx[k]] - m
            s_node += d
            ss += abs2(d)
        end
        # splits of different features that give the same two groups of samples (common in
        # small nodes) have equal gains: the first one is used, not the one favored by the
        # rounding error, so that e.g. an offset of the response does not change the tree
        tol = 1e-7 * ss
        # partial shuffle: the first mtry features are a random subset
        for j = 1:mtry
            k = rand(rng, j:length(features))
            features[j], features[k] = features[k], features[j]
            f = features[j]
            lo, hi = 256, 1
            @inbounds for k = first_idx:last_idx
                i = idx[k]
                b = Int64(bins[i, f]) + 1
                n_bin[b] += 1
                s_bin[b] += y[i] - m
                lo = min(lo, b)
                hi = max(hi, b)
            end
            # decrease of the sum of squares for a split after each bin (s_node is 0 except
            # for the rounding error, which matters if the response is constant)
            n_left = 0
            s_left = 0.0
            @inbounds for b = lo:(hi - 1)
                n_left += n_bin[b]
                s_left += s_bin[b]
                (n_bin[b] == 0 || n_left < min_leaf) && continue
                n - n_left < min_leaf && break
                gain =
                    abs2(s_left) / n_left + abs2(s_node - s_left) / (n - n_left) -
                    abs2(s_node) / n
                if gain > best_gain + tol
                    best_gain = gain
                    best_feature = f
                    best_bin = b
                end
            end
            @inbounds for b = lo:hi
                n_bin[b] = 0
                s_bin[b] = 0.0
            end
        end
        # no split better than the rounding error
        best_feature == 0 && continue

        # samples of the left node first
        i, k = first_idx, last_idx
        @inbounds while i <= k
            if Int64(bins[idx[i], best_feature]) + 1 <= best_bin
                i += 1
            else
                idx[i], idx[k] = idx[k], idx[i]
                k -= 1
            end
        end
        t.feature[node] = best_feature
        t.threshold[node] = edges[best_feature][best_bin]
        left = rf_leaf!(t, mean(l -> y[l], @view idx[first_idx:k]))
        right = rf_leaf!(t, mean(l -> y[l], @view idx[(k + 1):last_idx]))
        t.left[node] = left
        t.right[node] = right
        push!(nodes, (left, first_idx, k), (right, k + 1, last_idx))
    end

    return t
end

"""
    rf_fit(x, y; <keyword arguments>)

Fit a random forest regression.

# Arguments

- `x::AbstractMatrix{Float64}`: features (samples × features)
- `y::AbstractVector{Float64}`: response
- `ntrees::Int64=100`: number of trees
- `mtry::Int64=max(1, size(x, 2) ÷ 3)`: number of features tried at each split
- `min_leaf::Int64=5`: minimum number of samples in a leaf
- `rng::AbstractRNG=Random.default_rng()`: random number generator; the result does not depend on the number of threads

# Returns

- `Vector{RFTree}`
"""
function rf_fit(
    x::AbstractMatrix{Float64},
    y::AbstractVector{Float64};
    ntrees::Int64 = 100,
    mtry::Int64 = max(1, size(x, 2) ÷ 3),
    min_leaf::Int64 = 5,
    rng::AbstractRNG = Random.default_rng(),
)::Vector{RFTree}
    n, p = size(x)
    n == length(y) || throw(ArgumentError("x and y must have the same number of samples."))
    (n > 0 && p > 0) || throw(ArgumentError("x must not be empty."))
    ntrees >= 1 || throw(ArgumentError("ntrees must be ≥ 1."))
    1 <= mtry <= p || throw(ArgumentError("mtry must be in [1, $p]."))
    min_leaf >= 1 || throw(ArgumentError("min_leaf must be ≥ 1."))
    (all(isfinite, x) && all(isfinite, y)) ||
        throw(ArgumentError("x and y must not contain NaN or Inf."))

    edges = Vector{Vector{Float64}}(undef, p)
    bins = Matrix{UInt8}(undef, n, p)
    Threads.@threads for f = 1:p
        edges[f] = quantile(@view(x[:, f]), (1:255) ./ 256)
        for i = 1:n
            bins[i, f] = searchsortedfirst(edges[f], x[i, f]) - 1
        end
    end

    # one seed per tree
    seeds = rand(rng, UInt64, ntrees)
    trees = Vector{RFTree}(undef, ntrees)
    Threads.@threads for k = 1:ntrees
        rng_tree = Random.Xoshiro(seeds[k])
        # bootstrap sample
        idx = rand(rng_tree, 1:n, n)
        trees[k] = rf_tree(bins, edges, y, idx, mtry, min_leaf, rng_tree)
    end

    return trees
end

"""
    rf_predict(trees, x)

Predict the response with a random forest: mean of the predictions of the trees.

# Arguments

- `trees::Vector{RFTree}`: random forest, see `rf_fit()`
- `x::AbstractMatrix{Float64}`: features (samples × features)

# Returns

- `Vector{Float64}`
"""
function rf_predict(trees::Vector{RFTree}, x::AbstractMatrix{Float64})::Vector{Float64}
    y = zeros(size(x, 1))
    Threads.@threads for i in eachindex(y)
        s = 0.0
        for t in trees
            k = Int32(1)
            while t.feature[k] > 0
                k = x[i, t.feature[k]] <= t.threshold[k] ? t.left[k] : t.right[k]
            end
            s += t.value[k]
        end
        y[i] = s / length(trees)
    end

    return y
end

end
