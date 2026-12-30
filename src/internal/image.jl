# image processing: threshold, dilation, connected regions

# threshold of Otsu (1979): separates the values of `x` into two classes with the largest variance
# between the classes; `bin_n`: number of bins of the histogram
function _otsu_threshold(x::AbstractArray{<:Real}; bin_n::Int64 = 256)::Float64
    lo, hi = Float64.(extrema(x))
    # all values are equal
    lo == hi && return lo
    w = (hi - lo) / bin_n
    p = zeros(bin_n)
    for v in x
        p[clamp(floor(Int64, (v - lo) / w) + 1, 1, bin_n)] += 1
    end
    p ./= length(x)
    edges = [lo + (idx - 1) * w for idx = 1:bin_n]

    # probability and mean of the first class for each threshold
    c0, c1 = cumsum(p), cumsum(edges .* p)
    best, t = 0.0, 1
    for idx = 1:(bin_n - 1)
        v = (c1[end] * c0[idx] - c1[idx])^2 / (c0[idx] * (1 - c0[idx]))
        v > best && ((best, t) = (v, idx))
    end
    return edges[t]
end

# dilation of a mask by one pixel in all directions (3 × 3 pixels)
function _dilate(m::AbstractMatrix{Bool})::BitMatrix
    # pixel k and its neighbors, without those outside of the image
    near(k, n) = max(k - 1, 1):min(k + 1, n)
    r, c = size(m)
    return [any(@view(m[near(i, r), near(j, c)])) for i = 1:r, j = 1:c]
end

# connected regions of a mask: elements that share a side (4 neighbors in 2-D, 6 in 3-D) get the
# same number (1, 2, …, in the order of their first elements), elements outside of the mask: 0
function _label_components(m::AbstractArray{Bool, N})::Array{Int64, N} where {N}
    lab = zeros(Int64, size(m))
    idx = CartesianIndices(m)
    steps = [CartesianIndex(ntuple(k -> k == d ? s : 0, N)) for d = 1:N for s in (-1, 1)]
    queue = eltype(idx)[]
    n = 0
    for start in idx
        (m[start] && lab[start] == 0) || continue
        n += 1
        lab[start] = n
        push!(queue, start)
        while !isempty(queue)
            i = pop!(queue)
            for s in steps
                j = i + s
                (j in idx && m[j] && lab[j] == 0) || continue
                lab[j] = n
                push!(queue, j)
            end
        end
    end
    return lab
end
