export l1
export l2
export perm_cmp
export tavg
export areduce

"""
    l1(a1, a2)

Compare two arrays using the L1 (Manhattan) distance.

Computes `∑|a1ᵢ - a2ᵢ|` element-wise.

Suitable for comparing spectrograms, feature maps, or any same-shaped numeric arrays.

# Arguments

- `a1::AbstractArray`: first array
- `a2::AbstractArray`: second array; must be the same size as `a1`.

# Returns

- `Float64`: L1 distance between `a1` and `a2`

# See also

`l2()`
"""
function l1(a1::AbstractArray, a2::AbstractArray)::Float64
    # validate
    size(a1) == size(a2) || throw(ArgumentError("a1 and a2 must have the same size."))

    return sum(abs.(a1 .- a2))
end

"""
    l2(a1, a2)

Compare two arrays using the L2 (Euclidean) distance.

Computes `√∑(a1ᵢ - a2ᵢ)²` element-wise via `Distances.euclidean`.

Suitable for comparing spectrograms, feature maps, or any same-shaped numeric arrays.

# Arguments

- `a1::AbstractArray`: first array
- `a2::AbstractArray`: second array; must be the same size as `a1`

# Returns

- `Float64`: L2 distance between `a1` and `a2`.

# See also

`l1()`
"""
function l2(a1::AbstractArray, a2::AbstractArray)::Float64
    # validate
    size(a1) == size(a2) || throw(ArgumentError("a1 and a2 must have the same size."))

    return euclidean(a1, a2)
end

"""
    perm_cmp(a1, a2; <keyword arguments>)

Compare two 3-dimensional arrays using a permutation-based statistic.

Randomly shuffles the combined pool of epochs `perm_n` times, splits each shuffle into two equal halves, and builds a null distribution of difference maps. The real difference map is then Z-scored against this null distribution and thresholded at the Z-value corresponding to `p`.

# Arguments

- `a1::Array{<:Real, 3}`: first array (e.g. spectrogram), shape `(freq, time, epochs)`
- `a2::Array{<:Real, 3}`: second array; must match `a1` in size.
- `p::Float64=0.05`: two-tailed p-value threshold; must be in `(0, 1)`
- `perm_n::Int64=1000`: number of permutations (must be > 0)
- `rng::AbstractRNG=Random.default_rng()`: random number generator (e.g. `Random.Xoshiro(1)` for reproducible results)

# Returns

Named tuple:

- `zmap::Matrix{Float64}`: Z-scored difference map `(a2 mean − a1 mean)` normalized by the permutation null distribution
- `bm::BitMatrix`: Boolean mask where `true` indicates a **statistically significant** position (`|z| ≥ zval`)

# See also

`mass_perm()`
"""
function perm_cmp(
    a1::Array{<:Real, 3},
    a2::Array{<:Real, 3};
    p::Float64 = 0.05,
    perm_n::Int64 = 1000,
    rng::AbstractRNG = Random.default_rng(),
)::@NamedTuple{
    zmap::Matrix{Float64},
    bm::BitMatrix,
}
    # validate
    size(a1) == size(a2) || throw(ArgumentError("Both arrays must have the same size"))
    perm_n > 0 || throw(ArgumentError("perm_n must be > 0."))
    _bin(p, (0, 1), "p")

    # real observed difference (a2 − a1), averaged across epochs
    spec_diff = dropdims(mean(a2; dims = 3) .- mean(a1; dims = 3); dims = 3)

    # z-value threshold corresponding to the two-tailed p-value
    zval = quantile(Distributions.Normal(), 1 - p / 2)

    # pool all epochs from both conditions
    spec_all = cat(a1, a2; dims = 3)
    ep_n = size(spec_all, 3)
    half = ep_n ÷ 2

    # build null distribution via random epoch label permutations
    # (each permutation is a column of weights: the difference map is a matrix product)
    n_px = length(spec_diff)
    x = reshape(spec_all, n_px, ep_n)
    signs = zeros(ep_n, perm_n)
    for perm_idx = 1:perm_n
        rand_idx = sample(rng, 1:ep_n, ep_n; replace = false)
        # difference between the two random halves → one null sample
        signs[rand_idx[1:half], perm_idx] .= -1 / half
        signs[rand_idx[(half + 1):end], perm_idx] .= 1 / (ep_n - half)
    end

    # H0 distribution statistics (mean and SD across permutations), in blocks of pixels: the maps
    # of all permutations would need a lot of memory
    mean_h0 = zeros(size(spec_diff))
    std_h0 = zeros(size(spec_diff))
    for b in Iterators.partition(1:n_px, max(1, 2^22 ÷ perm_n))
        perm_maps = @view(x[b, :]) * signs
        mean_h0[b] = mean(perm_maps; dims = 2)
        std_h0[b] = std(perm_maps; dims = 2)
    end

    # z-score the real difference map against the null distribution
    zmap = @. (spec_diff - mean_h0) / std_h0

    # build binary significance mask: true = |z| ≥ threshold (significant)
    bm = BitMatrix(abs.(zmap) .>= zval)

    return (; zmap, bm)
end

"""
    tavg(s)

Average a 3-dimensional signal array across the trial (third) dimension.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)

# Returns

- `AbstractArray`: mean across epochs, shape `(channels, samples, 1)`

# See also

`average_epochs()`
"""
function tavg(s::AbstractArray)::AbstractArray
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    return mean(s; dims = 3)
end

"""
    areduce(a, f; <keyword arguments>)

Reduce an array by resampling along its second axis at regular intervals of `n`.

Useful for downsampling a frequency axis (and its associated data) when the number of frequency bins is very large. Only the nearest existing frequency bin to each target frequency is used (via `vsearch`); no interpolation is performed.

# Arguments

- `a::AbstractArray`: 2- or 3-dimensional data array whose second axis corresponds to `f`, shape `(channels, frequencies)` or `(channels, frequencies, epochs)`
- `f::AbstractVector`: frequency (or index) vector; `length(f)` must equal `size(a, 2)`
- `n::Float64=0.5`: step size between retained values (in the same units as `f`); smaller values retain more points; larger values reduce more aggressively

# Returns

- `Array{eltype(a), ndims(a)}`: reduced data array
- `Vector{eltype(f)}`: reduced frequency vector

# See also

`vreduce()`
"""
function areduce(
    a::AbstractArray,
    f::AbstractVector;
    n::Float64 = 0.5,
)::Tuple{AbstractArray, AbstractVector}
    # validate
    ndims(a) in (2, 3) ||
        throw(ArgumentError("areduce() only works for 2- and 3-dimensional arrays."))
    n > 0 || throw(ArgumentError("n must be > 0."))
    size(a, 2) == length(f) || throw(
        ArgumentError("size(a, 2) ($(size(a, 2))) must equal length(f) ($(length(f)))."),
    )

    # build the reduced frequency grid from the rounded min/max frequencies
    f1 = round(f[vsearch(round(f[1]), f)])
    f2 = round(f[vsearch(round(f[end]), f)])
    frq_vec = collect(f1:n:f2)

    # nearest existing bin for each target frequency (computed once, shared by all channels/epochs)
    f_idx = vsearch(frq_vec, f)
    arr_new = ndims(a) == 2 ? a[:, f_idx] : a[:, f_idx, :]

    return arr_new, frq_vec
end
