export transfer_entropy

# continuous parts of the signal array `s`, between which no lags are taken: (epoch, samples)
_te_blocks(
    s::AbstractArray,
    spans::Union{Nothing, Vector{UnitRange{Int64}}},
)::Vector{Tuple{Int64, UnitRange{Int64}}} =
    isnothing(spans) ? [(e, 1:size(s, 2)) for e in axes(s, 3)] : [(1, r) for r in spans]

# states of the signal `v` (samples × epochs): one row of `p`, from `row` on, per lag, one column per
# time point; the first `l` samples of each block have no complete past
function _te_embed!(
    p::Matrix{Float64},
    row::Int64,
    v::Matrix{Float64},
    blocks::Vector{Tuple{Int64, UnitRange{Int64}}},
    lags::AbstractVector{Int64},
    l::Int64,
)::Nothing
    c = 0
    @inbounds for (e, r) in blocks, t = (first(r) + l):last(r)
        c += 1
        for (i, d) in enumerate(lags)
            p[row + i - 1, c] = v[t - d, e]
        end
    end
    return nothing
end

# channel `c` of `x`, each block circularly shifted
function _te_shift!(
    v::Matrix{Float64},
    x::Array{Float64, 3},
    c::Int64,
    blocks::Vector{Tuple{Int64, UnitRange{Int64}}},
    shifts::AbstractMatrix{Int64},
)::Matrix{Float64}
    for (i, (e, r)) in enumerate(blocks)
        circshift!(@view(v[r, e]), @view(x[r, e, c]), shifts[i, c])
    end
    return v
end

# transfer entropy (bits) between all pairs of channels of `x` (samples × epochs × channels) for each
# set of shifts (blocks × channels × sets); shape (channels, channels, sets)
function _te_pairs(
    x::Array{Float64, 3},
    blocks::Vector{Tuple{Int64, UnitRange{Int64}}},
    shifts::Array{Int64, 3};
    k::Int64,
    src::AbstractVector{Int64},
    trg::AbstractVector{Int64},
)::Array{Float64, 3}
    ch_n, set_n = size(shifts, 2), size(shifts, 3)
    l = max(maximum(src), maximum(trg))
    n = sum(b -> length(b[2]) - l, blocks)
    te = zeros(ch_n, ch_n, set_n)
    # flat channels: no information
    used = [c for c = 1:ch_n if !all(iszero, @view(x[:, :, c]))]
    length(used) > 1 || return te
    # targets with their sources; if there are more threads than targets, the sources are divided
    parts = clamp(cld(Threads.nthreads(), length(used) * set_n), 1, length(used) - 1)
    jobs = Tuple{Int64, Int64, Vector{Int64}}[]
    for set = 1:set_n, j in used, part = 1:parts
        push!(jobs, (set, j, filter(!=(j), used)[part:parts:end]))
    end
    progbar = Progress(
        length(jobs);
        dt = 1, barlen = 20, color = :white, enabled = _progress_bar() && set_n > 1,
    )
    # each task has its own work space
    next = Threads.Atomic{Int64}(1)
    @sync for _ = 1:min(Threads.nthreads(), length(jobs))
        Threads.@spawn begin
            w = _KsgCmi(length(src), length(trg), n)
            v = zeros(size(x, 1), size(x, 2))
            while (t = Threads.atomic_add!(next, 1)) <= length(jobs)
                set, j, sources = jobs[t]
                sh = @view(shifts[:, :, set])
                _te_shift!(v, x, j, blocks, sh)
                _te_embed!(w.yz, 1, v, blocks, 0:0, l)
                _te_embed!(w.yz, 2, v, blocks, trg, l)
                _ksg_target!(w)
                for i in sources
                    _te_embed!(w.xz, 1, _te_shift!(v, x, i, blocks, sh), blocks, src, l)
                    te[i, j, set] = _ksg_cmi!(w, k; jobs = length(jobs)) / log(2)
                end
                next!(progbar)
            end
        end
    end
    finish!(progbar)
    return te
end

"""
    _transfer_entropy(s; <keyword arguments>)

Calculate transfer entropy between all pairs of channels of a 3-D signal array (see `transfer_entropy()`).

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `lag::Int64=1`: delay of the source, in samples
- `dsrc::Int64=1`: number of past samples of the source
- `dtrg::Int64=1`: number of past samples of the target
- `tau::Int64=1`: delay between the past samples, in samples
- `k::Int64=4`: number of nearest neighbors
- `nperm::Int64=0`: number of time-shift permutations; 0: no permutation test
- `rng::AbstractRNG=Random.MersenneTwister(42)`: random number generator of the permutation test and of the very small noise that separates equal values; by default the result is always the same
- `spans::Union{Nothing, Vector{UnitRange{Int64}}}=nothing`: good spans of a continuous signal (sample ranges, see `_good_spans()`); `nothing`: the whole signal

# Returns

Named tuple:

- `te::Matrix{Float64}`: transfer entropy (bits), shape (channels, channels)
- `te_eff::Matrix{Float64}`: effective transfer entropy
- `p_perm::Matrix{Float64}`: permutation p-value
- `p_perm_adj::Matrix{Float64}`: FDR-adjusted permutation p-value
"""
function _transfer_entropy(
    s::AbstractArray;
    lag::Int64 = 1,
    dsrc::Int64 = 1,
    dtrg::Int64 = 1,
    tau::Int64 = 1,
    k::Int64 = 4,
    nperm::Int64 = 0,
    rng::AbstractRNG = Random.MersenneTwister(42),
    spans::Union{Nothing, Vector{UnitRange{Int64}}} = nothing,
)::@NamedTuple{
    te::Matrix{Float64},
    te_eff::Matrix{Float64},
    p_perm::Matrix{Float64},
    p_perm_adj::Matrix{Float64},
}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)
    # validate
    for (v, n) in ((lag, "lag"), (dsrc, "dsrc"), (dtrg, "dtrg"), (tau, "tau"), (k, "k"))
        v >= 1 || throw(ArgumentError("$n must be ≥ 1."))
    end
    nperm >= 0 || throw(ArgumentError("nperm must be ≥ 0."))
    ch_n = size(s, 1)
    ch_n >= 2 || throw(ArgumentError("At least 2 channels must be selected."))

    # past samples of the source and of the target
    src = collect(range(lag; step = tau, length = dsrc))
    trg = collect(range(1; step = tau, length = dtrg))
    l = max(maximum(src), maximum(trg))
    # parts of the signal long enough for the past samples (and for the permutations)
    blocks = filter(b -> length(b[2]) > 2 * (l + 1), _te_blocks(s, spans))
    isempty(blocks) &&
        throw(ArgumentError("The signal is too short for the past of $l samples."))
    n = sum(b -> length(b[2]) - l, blocks)
    n > k + 1 ||
        throw(ArgumentError("The signal is too short for k = $k ($n time points)."))

    # each epoch (good span) is demeaned; the channels are standardized over the samples used
    # (not over the bad segments, left at 0)
    x = zeros(size(s, 2), size(s, 3), ch_n)
    for c = 1:ch_n
        v = reduce(vcat, [s[c, b, e] .- mean(@view(s[c, b, e])) for (e, b) in blocks])
        v = _ksg_prepare(v, rng)
        i = 0
        for (e, b) in blocks
            x[b, e, c] = @view(v[(i + 1):(i + length(b))])
            i += length(b)
        end
    end

    # permutations: every channel of every block is circularly shifted by an independent random lag
    # (the first set: no shifts)
    shifts = zeros(Int64, length(blocks), ch_n, nperm + 1)
    for i = 1:nperm, c = 1:ch_n, (j, (_, b)) in enumerate(blocks)
        m = length(b)
        mn = min(max(l + 1, m ÷ 10), m ÷ 2)
        shifts[j, c, i + 1] = rand(rng, mn:(m - mn))
    end
    tes = _te_pairs(x, blocks, shifts; k, src, trg)

    te = tes[:, :, 1]
    te_eff, p, p_adj = (fill(NaN, ch_n, ch_n) for _ = 1:3)
    if nperm > 0
        pmean, cnt = zeros(ch_n, ch_n), zeros(Int64, ch_n, ch_n)
        for i = 1:nperm
            tp = @view(tes[:, :, i + 1])
            pmean .+= tp ./ nperm
            cnt .+= tp .>= te
        end
        te_eff = te .- pmean
        p = (cnt .+ 1) ./ (nperm + 1)
        for i = 1:ch_n
            te_eff[i, i] = 0
            p[i, i] = 1
        end
        p_adj = _gc_fdr(p)
    end

    return (; te, te_eff, p_perm = p, p_perm_adj = p_adj)
end

"""
    transfer_entropy(obj; <keyword arguments>)

Calculate transfer entropy between all pairs of selected channels.

Transfer entropy from X to Y is the information about the present of Y provided by the past of X, beyond that provided by the past of Y itself: the conditional mutual information `I(Y(t); X(t - lag) | Y(t - 1))`. It is a directed measure of the same kind as Granger causality (for Gaussian signals they are equivalent: `TE = GC / (2 ln 2)` bits), but it does not assume a linear model, so it also detects non-linear interactions.

It is estimated with the k-nearest neighbor estimator of the conditional mutual information (Frenzel & Pompe 2007; an extension of the Kraskov-Stögbauer-Grassberger estimator). Each epoch (or good span) is demeaned, the channels are standardized and the epochs are pooled; the past samples never cross the boundaries of the epochs.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s), at least 2
- `lag::Int64=1`: delay of the source, in samples: the most recent sample of the source used is `t - lag`
- `dsrc::Int64=1`: number of past samples of the source: `t - lag`, `t - lag - tau`, …
- `dtrg::Int64=1`: number of past samples of the target: `t - 1`, `t - 1 - tau`, …
- `tau::Int64=1`: delay between the past samples, in samples
- `k::Int64=4`: number of nearest neighbors; larger values: smaller variance, larger bias
- `nperm::Int64=0`: number of time-shift permutations; 0: no permutation test
- `rng::AbstractRNG=Random.MersenneTwister(42)`: random number generator of the permutation test and of the very small noise that separates equal values; by default the result is always the same
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true`, bad segments (markers of type `"BAD"` of all channels or of the selected channels) of a continuous signal are not used: the good spans (between bad segments and discontinuities, markers of type `"boundary"`) are pooled as the epochs (default: the `exclude_bad_segments` preference, see `set_prefs()`)

# Returns

`NeuroAnalyzer.CONNECTIVITY`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `te::Matrix{Float64}`: transfer entropy (bits), shape (channels, channels); `te[i, j]`: i → j
- `te_eff::Matrix{Float64}`: effective transfer entropy: `te` minus the mean of the permutations, which removes the bias of the estimator (`NaN` if `nperm = 0`)
- `p_perm::Matrix{Float64}`: permutation p-value (`NaN` if `nperm = 0`)
- `p_perm_adj::Matrix{Float64}`: Benjamini-Hochberg FDR-adjusted permutation p-value (`NaN` if `nperm = 0`)
- `labels::Vector{String}`: channel labels

# Notes

- The estimates vary around the true value, so for unrelated signals small positive and negative values are obtained: use the permutation test and the effective transfer entropy.
- The permutation test circularly shifts every channel of every epoch by an independent random lag (at least 10% of the epoch length), which keeps the dynamics of each channel and destroys the dependencies between channels. The p-values cannot be smaller than 1 / (nperm + 1).
- If the past of the target is described incompletely (`dtrg` and `tau` too small), its own dynamics may be attributed to the source: with a high sampling rate neighboring samples are nearly equal, so downsample the signal or use a larger `tau` and several past samples.
- Interactions are detected only if `lag` (with `dsrc` and `tau`) covers their delay: compare several values of `lag`.
- The number of samples needed grows with `dsrc + dtrg`.
- The calculation time grows with the number of samples, channel pairs and permutations: about 0.05 s per pair for 25,000 samples, multiplied by `nperm + 1`, divided by the number of threads.
- Volume conduction and a common reference create spurious interactions in scalp EEG, and a common source driving both channels with different delays is not distinguished from a direct interaction.

# See also

`plot(connectivity)`, `granger()`, `granger_spectral()`, `plot_granger()`

# Examples

```julia
e = epoch(eeg; ep_len = 10)
te = transfer_entropy(e; ch = ["Fz", "Cz", "Pz"])
```

# References

1. Schreiber T. Measuring information transfer. Phys Rev Lett. 2000;85(2):461-464.
2. Frenzel S, Pompe B. Partial mutual information for coupling analysis of multivariate time series. Phys Rev Lett. 2007;99(20):204101.
3. Kraskov A, Stögbauer H, Grassberger P. Estimating mutual information. Phys Rev E. 2004;69(6):066138.
4. Barnett L, Barrett AB, Seth AK. Granger causality and transfer entropy are equivalent for Gaussian variables. Phys Rev Lett. 2009;103(23):238701.
"""
function transfer_entropy(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    lag::Int64 = 1,
    dsrc::Int64 = 1,
    dtrg::Int64 = 1,
    tau::Int64 = 1,
    k::Int64 = 4,
    nperm::Int64 = 0,
    rng::AbstractRNG = Random.MersenneTwister(42),
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    exclude_bad_segments::Bool = _exclude_bad_segments(),
)::NA.CONNECTIVITY
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    length(ch) >= 2 || throw(ArgumentError("At least 2 channels must be selected."))

    r = _transfer_entropy(
        @view(obj.data[ch, :, :]);
        lag, dsrc, dtrg, tau, k, nperm, rng,
        spans = _good_spans(obj, ch, exclude_bad_segments),
    )
    return _result(
        NA.CONNECTIVITY, :transfer_entropy, obj, ch, (; r..., labels = labels(obj)[ch]),
    )
end
