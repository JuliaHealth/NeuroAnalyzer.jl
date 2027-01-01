export mutual_information

"""
    _mutual_information(s1, s2; <keyword arguments>)

Calculate mutual information (in bits) between two 1-D signal vectors.

# Arguments

- `s1::AbstractVector`: signal vector
- `s2::AbstractVector`: signal vector
- `method::Symbol=:ml`: estimator:
    - `:ml`: maximum likelihood estimator from the histograms of the signals
    - `:ksg`: Kraskov-Stögbauer-Grassberger estimator (algorithm 1), based on the distances to the nearest neighbors, without histograms; see Notes of `mutual_information()`
- `k::Int64=4`: number of nearest neighbors (`:ksg`); larger values: smaller variance, larger bias
- `rng::AbstractRNG=Random.MersenneTwister(42)`: random number generator of the very small noise that separates equal values (`:ksg`); by default the result is always the same

# Returns

- `Float64`: mutual information
"""
function _mutual_information(
    s1::AbstractVector,
    s2::AbstractVector;
    method::Symbol = :ml,
    k::Int64 = 4,
    rng::AbstractRNG = Random.MersenneTwister(42),
)::Float64
    _check_mutual_information(length(s1), method, k)
    method === :ml && return _mi_ml(_mi_bins(s1)..., _mi_bins(s2)...)

    length(s1) == length(s2) ||
        throw(ArgumentError("s1 and s2 must have the same length."))
    x, y = _ksg_prepare(s1, rng), _ksg_prepare(s2, rng)
    # flat signal: no information
    (all(iszero, x) || all(iszero, y)) && return 0.0
    return _ksg_mi(x, y, k) / log(2)
end

# bins of the samples of a signal and their number: √n bins of equal width
function _mi_bins(s::AbstractVector)::Tuple{Vector{Int64}, Int64}
    lo, hi = extrema(s)
    # flat signal: a single bin
    lo == hi && return ones(Int64, length(s)), 1
    hi > lo || throw(ArgumentError("The signal must not contain NaN."))
    n = round(Int64, sqrt(length(s)))
    edges = collect(range(lo, hi; length = n + 1))
    # lt = <: -0.0 and 0.0 are equal
    return [clamp(searchsortedlast(edges, x; lt = <), 1, n) for x in s], n
end

# maximum likelihood estimate of mutual information in bits: `id1`, `id2`: bins of the samples of
# both signals, `n1`, `n2`: numbers of bins
function _mi_ml(id1::Vector{Int64}, n1::Int64, id2::Vector{Int64}, n2::Int64)::Float64
    length(id1) == length(id2) ||
        throw(ArgumentError("Both signals must have the same length."))
    n = length(id1)
    c = zeros(Int64, n1, n2)
    @inbounds for i in eachindex(id1, id2)
        c[id1[i], id2[i]] += 1
    end
    p1, p2 = vec(sum(c; dims = 2)) ./ n, vec(sum(c; dims = 1)) ./ n
    mi = 0.0
    @inbounds for j = 1:n2, i = 1:n1
        # empty bins do not contribute
        c[i, j] == 0 && continue
        p = c[i, j] / n
        mi += p * log(p / (p1[i] * p2[j]))
    end
    return mi / log(2)
end

# check the arguments of `mutual_information()`; `n`: number of samples
function _check_mutual_information(n::Int64, method::Symbol, k::Int64)::Nothing
    _check_var(method, [:ml, :ksg], "method")
    method === :ml && return nothing
    k >= 1 || throw(ArgumentError("k must be ≥ 1."))
    n > k + 1 || throw(ArgumentError("The signal ($n samples) is too short for k = $k."))
    return nothing
end

"""
    _mutual_information(s1, s2; <keyword arguments>)

Calculate mutual information (in bits) between matched channel pairs of two 3-D signal arrays.

# Arguments

- `s1::AbstractArray`: signal array, shape (channels, samples, epochs)
- `s2::AbstractArray`: signal array, shape (channels, samples, epochs)
- `method::Symbol=:ml`: estimator:
    - `:ml`: maximum likelihood estimator from the histograms of the signals
    - `:ksg`: Kraskov-Stögbauer-Grassberger estimator (algorithm 1), based on the distances to the nearest neighbors, without histograms; see Notes of `mutual_information()`
- `k::Int64=4`: number of nearest neighbors (`:ksg`); larger values: smaller variance, larger bias
- `rng::AbstractRNG=Random.MersenneTwister(42)`: random number generator of the very small noise that separates equal values (`:ksg`); by default the result is always the same

# Returns

- `Matrix{Float64}`: mutual information matrix, shape (channels, epochs)
"""
function _mutual_information(
    s1::AbstractArray,
    s2::AbstractArray;
    method::Symbol = :ml,
    k::Int64 = 4,
    rng::AbstractRNG = Random.MersenneTwister(42),
)::Matrix{Float64}
    # validate
    size(s1) == size(s2) || throw(ArgumentError("s1 and s2 must have the same size."))

    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s1)
    _chk3d(s2)
    _check_mutual_information(size(s1, 2), method, k)

    # number of channels
    ch_n = size(s1, 1)
    # number of epochs
    ep_n = size(s1, 3)

    # pre-allocate output
    mi = zeros(ch_n, ep_n)

    # one seed per channel and epoch: the result does not depend on the number of threads
    seeds = rand(rng, UInt64, ch_n, ep_n)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        mi[ch_idx, ep_idx] = _mutual_information(
            @view(s1[ch_idx, :, ep_idx]),
            @view(s2[ch_idx, :, ep_idx]);
            method = method,
            k = k,
            rng = Random.Xoshiro(seeds[ch_idx, ep_idx]),
        )
    end

    return mi
end

"""
    _mutual_information(s; <keyword arguments>)

Calculate mutual information (in bits) between all channel pairs of a 3-D signal array.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `method::Symbol=:ml`: estimator:
    - `:ml`: maximum likelihood estimator from the histograms of the signals
    - `:ksg`: Kraskov-Stögbauer-Grassberger estimator (algorithm 1), based on the distances to the nearest neighbors, without histograms; see Notes of `mutual_information()`
- `k::Int64=4`: number of nearest neighbors (`:ksg`); larger values: smaller variance, larger bias
- `rng::AbstractRNG=Random.MersenneTwister(42)`: random number generator of the very small noise that separates equal values (`:ksg`); by default the result is always the same

# Returns

- `Array{Float64, 3}`: symmetric mutual information matrix, shape `(channels, channels, epochs)`
"""
function _mutual_information(
    s::AbstractArray;
    method::Symbol = :ml,
    k::Int64 = 4,
    rng::AbstractRNG = Random.MersenneTwister(42),
)::Array{Float64, 3}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)
    _check_mutual_information(size(s, 2), method, k)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    # initialize progress bar
    progbar = Progress(
        ep_n * ch_n; dt = 1, barlen = 20, color = :white, enabled = _progress_bar(),
    )

    mi = zeros(ch_n, ch_n, ep_n)
    # samples of each channel are binned once
    bins =
        Matrix{Tuple{Vector{Int64}, Int64}}(undef, method === :ml ? (ch_n, ep_n) : (0, 0))
    @inbounds Threads.@threads for idx in CartesianIndices(bins)
        bins[idx] = _mi_bins(@view(s[idx[1], :, idx[2]]))
    end

    # one seed per channel and epoch: the result does not depend on the number of threads
    seeds = rand(rng, UInt64, ch_n, ep_n)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx1, ep_idx = idx[1], idx[2]
        rng_ch = Random.Xoshiro(seeds[ch_idx1, ep_idx])
        for ch_idx2 = 1:(ch_idx1 - 1)
            if method === :ml
                mi[ch_idx1, ch_idx2, ep_idx] =
                    _mi_ml(bins[ch_idx1, ep_idx]..., bins[ch_idx2, ep_idx]...)
                continue
            end
            mi[ch_idx1, ch_idx2, ep_idx] = _mutual_information(
                @view(s[ch_idx1, :, ep_idx]),
                @view(s[ch_idx2, :, ep_idx]);
                method = method,
                k = k,
                rng = rng_ch,
            )
        end
        _progress_bar() && next!(progbar)
    end
    _progress_bar() && finish!(progbar)

    # mirror the lower triangle to the upper triangle to produce the full symmetric matrix
    return _copy_lt2ut(mi)
end

"""
    mutual_information(obj; <keyword arguments>)

Calculate mutual information (in bits) between all channel pairs of a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true`, bad segments (markers of type `"BAD"` of all channels or of the selected channels) of a continuous signal are not used: their samples are removed and the remaining parts are joined (default: the `exclude_bad_segments` preference, see `set_prefs()`)
- `method::Symbol=:ml`: estimator:
    - `:ml`: maximum likelihood estimator from the histograms of the signals
    - `:ksg`: Kraskov-Stögbauer-Grassberger estimator (algorithm 1), based on the distances to the nearest neighbors, without histograms; see Notes of `mutual_information()`
- `k::Int64=4`: number of nearest neighbors (`:ksg`); larger values: smaller variance, larger bias
- `rng::AbstractRNG=Random.MersenneTwister(42)`: random number generator of the very small noise that separates equal values (`:ksg`); by default the result is always the same

# Returns

`NeuroAnalyzer.CONNECTIVITY`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `mi::Array{Float64, 3}`: symmetric mutual information matrix, shape `(channels, channels, epochs)`

# Notes

The `:ml` estimate depends on the number of bins and is biased upwards: it is positive also for independent signals. The `:ksg` estimate is almost unbiased for independent signals (small negative values are possible) and detects non-linear dependencies well, but it is slower. The signals are standardized before `:ksg` and very small noise (10⁻¹⁰ SD) is added to separate equal values (e.g. of quantized signals).

Both estimators treat the samples as independent: neighboring samples of a signal with a high sampling rate are not, so test the significance with surrogate signals (e.g. shifted in time).

# See also

`plot(connectivity)`, `transfer_entropy()`, `entropy()`

# Examples

```julia
m = mutual_information(eeg; ch = ["Fz", "Cz", "Pz"])
plot(m)
```

# References

1. Kraskov A, Stögbauer H, Grassberger P. Estimating mutual information. Phys Rev E. 2004;69(6):066138.
"""
function mutual_information(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    method::Symbol = :ml,
    k::Int64 = 4,
    rng::AbstractRNG = Random.MersenneTwister(42),
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    exclude_bad_segments::Bool = _exclude_bad_segments(),
)::NA.CONNECTIVITY
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    mi = _mutual_information(
        _seg_data(obj, ch, exclude_bad_segments);
        method = method,
        k = k,
        rng = rng,
    )
    return _result(NA.CONNECTIVITY, :mutual_information, obj, ch, (; mi); method)
end

"""
    mutual_information(obj1, obj2; <keyword arguments>)

Calculate mutual information (in bits) between matched channel pairs of two NEURO objects.

# Arguments

- `obj1::NeuroAnalyzer.NEURO`: input NEURO object
- `obj2::NeuroAnalyzer.NEURO`: input NEURO object
- `ch1::Union{String, Vector{String}, Regex}`: channel name(s) in `obj1`
- `ch2::Union{String, Vector{String}, Regex}`: channel name(s) in `obj2`
- `ep1::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj1`; `:all`: all epochs
- `ep2::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj2`; `:all`: all epochs
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true` and both objects are continuous, the samples in bad segments of either object (markers of type `"BAD"` of all channels or of the selected channels) are removed from both signals, so that the samples stay paired (default: the `exclude_bad_segments` preference, see `set_prefs()`)
- `method::Symbol=:ml`: estimator:
    - `:ml`: maximum likelihood estimator from the histograms of the signals
    - `:ksg`: Kraskov-Stögbauer-Grassberger estimator (algorithm 1), based on the distances to the nearest neighbors, without histograms; see Notes of `mutual_information()`
- `k::Int64=4`: number of nearest neighbors (`:ksg`); larger values: smaller variance, larger bias
- `rng::AbstractRNG=Random.MersenneTwister(42)`: random number generator of the very small noise that separates equal values (`:ksg`); by default the result is always the same

# Returns

`NeuroAnalyzer.CONNECTIVITY`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `mi::Matrix{Float64}`: mutual information, shape `(pairs, epochs)`

# Notes

The `:ml` estimate depends on the number of bins and is biased upwards: it is positive also for independent signals. The `:ksg` estimate is almost unbiased for independent signals (small negative values are possible) and detects non-linear dependencies well, but it is slower. The signals are standardized before `:ksg` and very small noise (10⁻¹⁰ SD) is added to separate equal values (e.g. of quantized signals).

Both estimators treat the samples as independent: neighboring samples of a signal with a high sampling rate are not, so test the significance with surrogate signals (e.g. shifted in time).

# See also

`plot(connectivity)`, `transfer_entropy()`, `entropy()`

# References

1. Kraskov A, Stögbauer H, Grassberger P. Estimating mutual information. Phys Rev E. 2004;69(6):066138.
"""
function mutual_information(
    obj1::NA.NEURO,
    obj2::NA.NEURO;
    ch1::Union{String, Vector{String}, Regex},
    ch2::Union{String, Vector{String}, Regex},
    ep1::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    ep2::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    method::Symbol = :ml,
    k::Int64 = 4,
    rng::AbstractRNG = Random.MersenneTwister(42),
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    exclude_bad_segments::Bool = _exclude_bad_segments(),
)::NA.CONNECTIVITY
    ep1 = _ep(obj1, ep1)
    ep2 = _ep(obj2, ep2)
    # resolve the channel pairs (user order kept, bad pairs removed)
    ch1, ch2 = _ch_pairs(obj1, ch1, obj2, ch2, exclude_bad_channels)
    isempty(ch1) && throw(ArgumentError("No channels selected."))
    isempty(ch2) && throw(ArgumentError("No channels selected."))
    _check_channels(ch1, ch2)

    # validate epoch indices and ensure both objects have matching epoch structure
    _check_epochs(obj1, ep1)
    _check_epochs(obj2, ep2)
    # normalize scalar epoch arguments to vectors so indexing is uniform
    ep1 = _n2v(ep1)
    ep2 = _n2v(ep2)
    _check_epochs(ep1, ep2)
    epoch_len(obj1) == epoch_len(obj2) ||
        throw(ArgumentError("OBJ1 and OBJ2 must have the same epoch lengths."))

    s1, s2 = _seg_data(obj1, ch1, ep1, obj2, ch2, ep2, exclude_bad_segments)
    mi = _mutual_information(s1, s2; method = method, k = k, rng = rng)
    return _result(
        NA.CONNECTIVITY, :mutual_information, obj1, ch1, obj2, ch2, (; mi);
        ep = ep1, method,
    )
end
