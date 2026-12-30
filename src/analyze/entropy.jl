export entropy
export negentropy

"""
    _entropy(s)

Calculate signal entropy descriptors for a 1-D signal vector:

- histogram-based entropy in bits (Freedman-Diaconis binning)
- Shannon entropy (Wavelets.coefentropy)
- log energy entropy (Wavelets.coefentropy)
- sample entropy (ComplexityMeasures)
- normalized sample entropy (ComplexityMeasures)
- differential entropy

# Arguments

- `s::AbstractVector`: signal vector

# Returns

Named tuple:

- `ent::Float64`: entropy in bits
- `shent::Float64`: Shanon entropy
- `leent::Float64`: log energy entropy
- `sent::Float64`: sample entropy (`NaN` if undefined, see Note)
- `nsent::Float64`: normalized sample entropy (`NaN` if undefined, see Note)
- `dent::Float64`: differential entropy

# Note

Histogram entropy uses Freedman-Diaconis binning: `p = n / sum(n)`, `ent = −Σ p·log₂(p)`. Shannon and log energy entropy use `Wavelets.coefentropy()`. Sample entropy approaches zero for completely regular signals and increases
with irregularity; `sent` and `nsent` are `NaN` when sample entropy is undefined (Richman & Moorman, 2000): no pair of templates of length m + 1 = 3 matches within the tolerance r (0.2 × standard deviation of the signal), i.e. SampEn = −log(0/B), or no pair of templates of length m = 2 matches. This happens with short, irregular signals (e.g. about 0.3% of 100 samples of white noise); it is unlikely for EEG signals of usual lengths.
"""
function _entropy(
    s::AbstractVector,
)::@NamedTuple{
    ent::Float64,
    shent::Float64,
    leent::Float64,
    sent::Float64,
    nsent::Float64,
    dent::Float64,
}
    sent = _sample_entropy(s, 2, 0.2 * std(s))

    return (
        ent = _histogram_entropy(s),
        shent = Wavelets.coefentropy(s, ShannonEntropy()),
        leent = Wavelets.coefentropy(s, LogEnergyEntropy()),
        sent = sent,
        nsent = _sample_entropy_norm(sent, length(s), 2),
        dent = _differential_entropy(s),
    )
end

# histogram entropy in bits
function _histogram_entropy(s::AbstractVector)::Float64
    n = length(s)

    # Freedman-Diaconis rule: optimal bin width = 2·IQR·N^(−1/3).
    maxmin_range = maximum(s) - minimum(s)
    q = StatsBase.iqr(s)
    # IQR = 0 (e.g. flat or heavily quantized signal): fall back to √n bins
    fd_bins =
        q > 0 ? max(1, ceil(Int64, maxmin_range / (2.0 * q * n^(-1 / 3)))) :
        max(1, ceil(Int64, sqrt(n)))

    # fit histogram and convert bin counts to probabilities
    h = StatsBase.fit(Histogram, s; nbins = fd_bins)
    p = h.weights ./ sum(h.weights)

    # eps() guards against log(0)
    return -sum(p .* log2.(p .+ eps()))
end

# differential entropy in bits
function _differential_entropy(s::AbstractVector)::Float64
    # estimate the PDF using Kernel Density Estimation (KDE)
    kde_model = kde(s)
    # integrate over the whole KDE grid (it includes the kernel tails beyond [min, max]);
    # truncating to the data range makes the estimate depend on the signal scale
    points = collect(kde_model.x)
    pdf_values = max.(kde_model.density, 0)
    return -_trapz(points, pdf_values .* log2.(pdf_values .+ eps()))
end

# sequences of `k` samples starting at the first `n` samples of the signal (sequences × samples),
# sorted by their first sample; `p`: their positions
function _sorted_sequences(
    x::AbstractVector{Float64},
    n::Int64,
    k::Int64,
)::@NamedTuple{e::Matrix{Float64}, p::Vector{Int64}}
    p = sortperm(@view(x[1:n]))
    return (; e = [x[i + j] for i in p, j = 0:(k - 1)], p)
end

"""
    _sample_entropy(s, m, r)

Calculate sample entropy (Richman & Moorman, 2000), the same as `ComplexityMeasures.SampleEntropy`. Sequences are sorted by their first sample, so each is compared only with those that may match.

# Arguments

- `s::AbstractVector`: signal vector
- `m::Int64`: length of the compared sequences
- `r::Real`: tolerance, in the units of the signal

# Returns

- `Float64`: sample entropy (nats); `NaN` if undefined
"""
function _sample_entropy(s::AbstractVector, m::Int64, r::Real)::Float64
    m >= 1 || throw(ArgumentError("m must be ≥ 1."))
    r > 0 || throw(ArgumentError("r must be > 0 (is the signal flat?)."))
    x = Vector{Float64}(s)
    n = length(x) - m
    n >= 1 || throw(ArgumentError("Signal must be longer than m = $m samples."))

    a, b = _count_matches(_sorted_sequences(x, n, m + 1).e, Float64(r), Val(m))
    # each pair is counted twice
    a, b = 2 * a, 2 * b
    # the last sequence of m samples has no next sample
    b += count(i -> all(k -> abs(x[i + k] - x[n + 1 + k]) <= r, 0:(m - 1)), 1:n)

    return a == 0 || b == 0 ? NaN : -log(a / b)
end

# numbers of pairs of the sequences `e` (sorted by the first column) with all of the M + 1 samples
# and with the first M samples within `r`
function _count_matches(
    e::Matrix{Float64},
    r::Float64,
    ::Val{M},
)::Tuple{Int64, Int64} where {M}
    n = size(e, 1)
    a, b = 0, 0
    j2 = 1
    @inbounds for i = 1:(n - 1)
        while j2 < n && e[j2 + 1, 1] - e[i, 1] <= r
            j2 += 1
        end
        ei = ntuple(k -> e[i, k], Val(M + 1))
        @simd for j = (i + 1):j2
            # the first samples are within r
            mb = mapreduce(
                k -> k == 1 || abs(e[j, k] - ei[k]) <= r,
                &,
                ntuple(identity, Val(M)),
            )
            b += mb
            a += mb & (abs(e[j, M + 1] - ei[M + 1]) <= r)
        end
    end
    return a, b
end

# sample entropy scaled to the range of its possible nonzero values for signals of `n` samples
# (Richman & Moorman, 2000)
function _sample_entropy_norm(h::Float64, n::Int64, m::Int64)::Float64
    isfinite(h) || return h
    l = 1 / (2 * (n - m - 1) * (n - m))
    u = log(n - m) + log(n - m - 1) - log(2)
    return (h - l) / (u - l)
end

"""
    _entropy(s)

Calculate signal entropy descriptors for a 3-D signal array:

- histogram-based entropy in bits (Freedman-Diaconis binning)
- Shannon entropy (Wavelets.coefentropy)
- log energy entropy (Wavelets.coefentropy)
- sample entropy (ComplexityMeasures)
- normalised sample entropy (ComplexityMeasures)
- differential entropy

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)

# Returns

Named tuple:

- `ent::Matrix{Float64}`: entropy in bits, shape (channels, epochs)
- `shent::Matrix{Float64}`: Shanon entropy, shape (channels, epochs)
- `leent::Matrix{Float64}`: log energy entropy, shape (channels, epochs)
- `sent::Matrix{Float64}`: sample entropy, shape (channels, epochs) (`NaN` if undefined, see Note)
- `nsent::Matrix{Float64}`: normalized sample entropy, shape (channels, epochs) (`NaN` if undefined, see Note)
- `dent::Matrix{Float64}`: differential entropy, shape (channels, epochs)

# Note

Sample entropy approaches zero for completely regular signals and increases with irregularity; `sent` and `nsent` are `NaN` when sample entropy is undefined (Richman & Moorman, 2000): no pair of templates of length m + 1 = 3 matches within the tolerance r (0.2 × standard deviation of the signal), i.e. SampEn = −log(0/B), or no pair of templates of length m = 2 matches. This happens with short, irregular signals (e.g. about 0.3% of 100 samples of white noise); it is unlikely for EEG signals of usual lengths.
"""
function _entropy(
    s::AbstractArray,
)::@NamedTuple{
    ent::Matrix{Float64},
    shent::Matrix{Float64},
    leent::Matrix{Float64},
    sent::Matrix{Float64},
    nsent::Matrix{Float64},
    dent::Matrix{Float64},
}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    # pre-allocate outputs
    ent = zeros(ch_n, ep_n)
    shent = zeros(ch_n, ep_n)
    leent = zeros(ch_n, ep_n)
    sent = zeros(ch_n, ep_n)
    nsent = zeros(ch_n, ep_n)
    dent = zeros(ch_n, ep_n)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        entropy_data = _entropy(@view(s[ch_idx, :, ep_idx]))
        ent[ch_idx, ep_idx] = entropy_data.ent
        shent[ch_idx, ep_idx] = entropy_data.shent
        leent[ch_idx, ep_idx] = entropy_data.leent
        sent[ch_idx, ep_idx] = entropy_data.sent
        nsent[ch_idx, ep_idx] = entropy_data.nsent
        dent[ch_idx, ep_idx] = entropy_data.dent
    end

    return (; ent, shent, leent, sent, nsent, dent)
end

"""
    entropy(obj; <keyword arguments>)

Calculate signal entropy descriptors:

- histogram-based entropy in bits (Freedman-Diaconis binning)
- Shannon entropy (Wavelets.coefentropy)
- log energy entropy (Wavelets.coefentropy)
- sample entropy (ComplexityMeasures)
- normalized sample entropy (ComplexityMeasures)
- differential entropy

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true`, bad segments (markers of type `"BAD"` of all channels or of the selected channels) of a continuous signal are not used: their samples are removed and the remaining parts are joined (default: the `exclude_bad_segments` preference, see `set_exclude_bad_segments()`)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

Named tuple:

- `ent::Matrix{Float64}`: entropy in bits, shape (channels, epochs)
- `shent::Matrix{Float64}`: Shanon entropy, shape (channels, epochs)
- `leent::Matrix{Float64}`: log energy entropy, shape (channels, epochs)
- `sent::Matrix{Float64}`: sample entropy, shape (channels, epochs) (`NaN` if undefined, see Note)
- `nsent::Matrix{Float64}`: normalized sample entropy, shape (channels, epochs) (`NaN` if undefined, see Note)
- `dent::Matrix{Float64}`: differential entropy, shape (channels, epochs)

# Notes

Sample entropy approaches zero for completely regular signals and increases with irregularity; `sent` and `nsent` are `NaN` when sample entropy is undefined (Richman & Moorman, 2000): no pair of templates of length m + 1 = 3 matches within the tolerance r (0.2 × standard deviation of the signal), i.e. SampEn = −log(0/B), or no pair of templates of length m = 2 matches. This happens with short, irregular signals (e.g. about 0.3% of 100 samples of white noise); it is unlikely for EEG signals of usual lengths.

Other estimators: `permutation_entropy()`, `approximate_entropy()`, `multiscale_entropy()` and `spectral_entropy()`.

# See also

`approximate_entropy()`, `multiscale_entropy()`, `permutation_entropy()`, `spectral_entropy()`, `negentropy()`
"""
function entropy(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    exclude_bad_segments::Bool = _exclude_bad_segments(),
)::@NamedTuple{
    ent::Matrix{Float64},
    shent::Matrix{Float64},
    leent::Matrix{Float64},
    sent::Matrix{Float64},
    nsent::Matrix{Float64},
    dent::Matrix{Float64},
}
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    return _entropy(_seg_data(obj, ch, exclude_bad_segments))
end

"""
    _negentropy(s; <keyword arguments>)

Calculate negentropy for a 1-D signal vector.

Negentropy measures how far a signal's distribution departs from Gaussian: `ne = 0.5·log₂(2πe·var(s)) − H(s)` (bits), where `H(s)` is the entropy selected by `type` (differential entropy by default). ne ≈ 0 for Gaussian; ne > 0 for distributions that are more structured (peaky, multi-modal, etc.).

# Arguments

- `s::AbstractVector`: signal vector
- `demean::Bool=true`: if `true`, subtract DC before calculating negentropy
- `norm::Bool=true`: if `true`, normalize the signal by its total energy
- `type::Symbol=:diff`: entropy type used for calculations (`:diff` differential, `:shannon` Shannon, `:sample` sample)

# Returns

- `Float64`: negentropy (≥ 0; equals 0 for a Gaussian signal)
"""
function _negentropy(
    s::AbstractVector;
    demean::Bool = true,
    norm::Bool = true,
    type::Symbol = :diff,
)::Float64
    # validate
    _check_var(type, [:diff, :shannon, :sample], "type")

    # work on a copy (the input, e.g. a view of the object data, is not modified)
    s = Vector{Float64}(s)
    # remove DC offset so variance reflects only signal variability
    demean && (s = _remove_dc(s))
    # normalize the signal by its total energy
    norm && (s ./= sum(abs2, s))
    # Gaussian differential entropy in bits (as the entropies below): 0.5·log₂(2πe·σ²)
    gaussian_h = 0.5 * log2(2 * π * ℯ * var(s))

    if type === :diff
        # differential entropy in bits
        signal_h = _differential_entropy(s)
    elseif type === :shannon
        signal_h = _histogram_entropy(s)
    elseif type === :sample
        signal_h = _sample_entropy(s, 2, 0.2 * std(s))
    end

    return gaussian_h - signal_h
end

"""
    _negentropy(s; <keyword arguments>)

Calculate negentropy for a 3-D signal array.

Negentropy measures how far a signal's distribution departs from Gaussian: `ne = 0.5·log₂(2πe·var(s)) − H(s)` (bits), where `H(s)` is the entropy selected by `type` (differential entropy by default). ne ≈ 0 for Gaussian; ne > 0 for distributions that are more structured (peaky, multi-modal, etc.).

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `demean::Bool=true`: if `true`, subtract DC before calculating negentropy
- `norm::Bool=true`: if `true`, normalize the signal by its total energy
- `type::Symbol=:diff`: entropy type used for calculations (`:diff` differential, `:shannon` Shannon, `:sample` sample)

# Returns

- `Matrix{Float64}`: negentropy (≥ 0; equals 0 for a Gaussian signal), shape (channel, epochs)
"""
function _negentropy(
    s::AbstractArray;
    demean::Bool = true,
    norm::Bool = true,
    type::Symbol = :diff,
)::Matrix{Float64}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    # pre-allocate output
    ne = zeros(ch_n, ep_n)

    # initialize progress bar
    progbar = Progress(
        ch_n * ep_n;
        dt = 1,
        barlen = 20,
        color = :white,
        enabled = _progress_bar(),
    )

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        ne[ch_idx, ep_idx] = _negentropy(
            @view(s[ch_idx, :, ep_idx]),
            demean = demean,
            norm = norm,
            type = type,
        )
        # update progress bar
        _progress_bar() && next!(progbar)
    end
    _progress_bar() && finish!(progbar)

    return ne
end

"""
    negentropy(obj; <keyword arguments>)

Calculate negentropy for a NEURO object.

Negentropy measures how far a signal's distribution departs from Gaussian: `ne = 0.5·log₂(2πe·var(s)) − H(s)` (bits), where `H(s)` is the entropy selected by `type` (differential entropy by default). ne ≈ 0 for Gaussian; ne > 0 for distributions that are more structured (peaky, multi-modal, etc.).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true`, bad segments (markers of type `"BAD"` of all channels or of the selected channels) of a continuous signal are not used: their samples are removed and the remaining parts are joined (default: the `exclude_bad_segments` preference, see `set_exclude_bad_segments()`)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)
- `demean::Bool=true`: if `true`, subtract DC before calculating negentropy
- `norm::Bool=true`: if `true`, normalize the signal by its total energy
- `type::Symbol=:diff`: entropy type used for calculations (`:diff` differential, `:shannon` Shannon, `:sample` sample)

# Returns

- `Matrix{Float64}`: negentropy (≥ 0; equals 0 for a Gaussian signal), shape (channel, epochs)

# See also

`approximate_entropy()`, `multiscale_entropy()`, `permutation_entropy()`, `spectral_entropy()`, `entropy()`
"""
function negentropy(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    demean::Bool = true,
    norm::Bool = true,
    type::Symbol = :diff,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    exclude_bad_segments::Bool = _exclude_bad_segments(),
)::Matrix{Float64}
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    return _negentropy(
        _seg_data(obj, ch, exclude_bad_segments);
        demean = demean,
        norm = norm,
        type = type,
    )
end
