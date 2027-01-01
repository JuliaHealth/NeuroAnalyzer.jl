export acov

"""
    _acov(s; <keyword arguments>)

Calculate auto-covariance for a 1-D signal vector.

# Arguments

- `s::AbstractVector`: signal vector
- `l::Int64=round(Int64, min(length(s) - 1, 10 * log10(length(s))))`: range of lags is `-l:l`
- `demean::Bool=true`: subtract the mean before computing auto-covariance
- `biased::Bool=true`: calculate biased or unbiased auto-covariance
- `spans::Union{Nothing, Vector{UnitRange{Int64}}}=nothing`: good spans of a continuous signal (sample ranges, see `_good_spans()`): lagged products are computed only within the spans, see `_span_xcov()` (`method` is not used); `nothing`: the whole signal
- `method::Symbol=:sum`: method of calculating auto-covariance:
    - `:sum`: `acf = sum(s[1:(end - l)] .* s[(1 + l):end])`
    - `:cov`: `acf = cov(s[1:(end - l)], s[(1 + l):end])`
    - `:stat`: use StatsBase `autocov()`, `biased` value is ignored

# Returns

- `Vector{Float64}`: auto-covariance of length `2l + 1`
"""
function _acov(
    s::AbstractVector;
    l::Int64 = round(Int64, min(length(s) - 1, 10 * log10(length(s)))),
    demean::Bool = true,
    biased::Bool = true,
    method::Symbol = :sum,
    spans::Union{Nothing, Vector{UnitRange{Int64}}} = nothing,
)::Vector{Float64}
    # reject any method symbol not in the supported set
    _check_var(method, [:sum, :cov, :stat], "method")

    # good spans of a continuous signal: lagged products within the spans only
    isnothing(spans) ||
        return _span_xcov(s, s, spans; l = l, demean = demean, biased = biased)

    # pre-allocate output for lags 0 … l (negative lags added later)
    autocov = zeros(l + 1)

    if method === :sum

        # compute auto-covariance via dot products
        demean && (s = _remove_dc(s))
        n = length(s)
        # hoist the biased branch: denominator formula is the only difference
        denom = biased ? (idx -> n) : (idx -> n - idx)
        @inbounds for idx = 0:l
            # dot avoids allocating the intermediate product array
            autocov[idx + 1] =
                _dot(
                    @view(s[1:(end - idx)]),
                    @view(s[(1 + idx):end]),
                ) / denom(idx)
        end

    elseif method === :cov

        # similar to :sum but uses a covariance-based approach internally
        demean && (s = _remove_dc(s))
        corrected = !biased
        @inbounds for idx = 0:l
            autocov[idx + 1] = cov(
                @view(s[1:(end - idx)]),
                @view(s[(1 + idx):end]),
                corrected = corrected,
            )
        end

    elseif method === :stat

        # delegate entirely to StatsBase.autocor, which handles normalization internally
        # the `biased` keyword is intentionally ignored here
        autocov = StatsBase.autocov(
            s,
            0:l;
            demean = demean,
        )
    end

    autocov = vcat(reverse(autocov), autocov[2:end])

    return autocov
end

"""
    _acov(s; <keyword arguments>)

Calculate auto-covariance for a 3-D signal array.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `l::Int64=round(Int64, min(size(s, 2) - 1, 10 * log10(size(s, 2))))`: range of lags is `-l:l`
- `demean::Bool=true`: subtract the mean before computing auto-covariance
- `biased::Bool=true`: calculate biased or unbiased auto-covariance
- `spans::Union{Nothing, Vector{UnitRange{Int64}}}=nothing`: good spans of a continuous signal (sample ranges, see `_good_spans()`): lagged products are computed only within the spans, see `_span_xcov()` (`method` is not used); `nothing`: the whole signal
- `method::Symbol=:sum`: method of calculating auto-covariance:
    - `:sum`: `acf = sum(s[1:(end - l)] .* s[1+l:end])`
    - `:cov`: `acf = cov(s[1:(end - l)], s[1+l:end])`
    - `:stat`: use StatsBase `autocor()`, `biased` value is ignored

# Returns

- `Array{Float64, 3}`: auto-covariances, shape (channels, 2l+1, epochs)
"""
function _acov(
    s::AbstractArray;
    l::Int64 = round(Int64, min(size(s, 2) - 1, 10 * log10(size(s, 2)))),
    demean::Bool = true,
    biased::Bool = true,
    method::Symbol = :sum,
    spans::Union{Nothing, Vector{UnitRange{Int64}}} = nothing,
)::Array{Float64, 3}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    # pre-allocate output
    autocov = zeros(ch_n, length((-l):l), ep_n)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        autocov[ch_idx, :, ep_idx] = _acov(
            @view(s[ch_idx, :, ep_idx]),
            l = l,
            demean = demean,
            biased = biased,
            method = method,
            spans = spans,
        )
    end

    return autocov
end

"""
    acov(obj; <keyword arguments>)

Calculate auto-covariance for a NEURO object.

For ERP return trial-averaged auto-covariance.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true`, bad segments (markers of type `"BAD"` of all channels or of the selected channels) of a continuous signal are not used: the lagged products are computed only within the good spans (between bad segments and discontinuities, markers of type `"boundary"`), so that no lag crosses a bad segment or a discontinuity; `method` is not used (default: the `exclude_bad_segments` preference, see `set_prefs()`)
- `l::Int64=round(Int64, min(size(obj.data, 2) - 1, 10 * log10(size(obj.data, 2))))`: range of lags is `-l:l`
- `demean::Bool=true`: subtract the mean before computing auto-covariance
- `biased::Bool=true`: calculate biased or unbiased auto-covariance
- `method::Symbol=:sum`: method of calculating auto-covariance:
    - `:sum`: `acf = sum(s[1:(end - l)] .* s[(1 + l):end])`
    - `:cov`: `acf = cov(s[1:(end - l)], s[(1 + l):end])`
    - `:stat`: use StatsBase `autocor()`, `biased` value is ignored

# Returns

`NeuroAnalyzer.CORRELATION`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `autocov::Array{Float64, 3}`: auto-covariances of, shape (channels, 2l+1, epochs)
- `lags::Vector{Float64}`: lags in seconds

# See also

`plot(correlation)`, `acor()`, `acw()`, `pacor()`, `xcor()`, `xcov()`, `axc2frq()`
"""
function acov(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    l::Int64 = round(Int64, min(size(obj.data, 2) - 1, 10 * log10(size(obj.data, 2)))),
    demean::Bool = true,
    biased::Bool = true,
    method::Symbol = :sum,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    exclude_bad_segments::Bool = _exclude_bad_segments(),
)::NA.CORRELATION
    # validate lag bounds: must be non-negative and within the signal length
    l < size(obj, 2) || throw(ArgumentError("l must be < $(size(obj, 2))."))
    l >= 0 || throw(ArgumentError("l must be ≥ 0."))

    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    if _is_avg(obj)

        # epoch 1 is the pre-computed average; epochs 2:end are individual trials
        # compute per-trial auto-correlations first, then prepend the mean across
        # trials as epoch 1 of the output (preserving the ERP convention)
        autocov = _acov(
            @view(obj.data[ch, :, 2:end]);
            l = l,
            demean = demean,
            biased = biased,
            method = method,
        )
        autocov = cat(mean(autocov; dims = 3), autocov; dims = 3)

    else
        autocov = _acov(
            @view(obj.data[ch, :, :]);
            l = l,
            demean = demean,
            biased = biased,
            method = method,
            spans = _good_spans(obj, ch, exclude_bad_segments),
        )
    end

    # convert integer lag indices (-l … l) to physical time in seconds using
    # the object's sampling rate
    lags = collect((-l):l) .* 1 / sr(obj)

    return _result(NA.CORRELATION, :acov, obj, ch, (; autocov, lags))
end

"""
    _span_xcov(s1, s2, spans; <keyword arguments>)

Cross-covariance of two 1-D signal vectors at lags `-l:l` using only the pairs of samples within the same good span (continuous part of the signal between bad segments and discontinuities, see `_good_spans()`), so that no lag crosses a bad segment or a discontinuity. At lag `k > 0`, `s1` is shifted forward (`s1[t + k] * s2[t]`), as in `_xcov()`; with `s1 = s2` this is the auto-covariance.

# Arguments

- `s1::AbstractVector`: signal vector
- `s2::AbstractVector`: signal vector
- `spans::Vector{UnitRange{Int64}}`: good spans (sample ranges)
- `l::Int64`: lags are `-l:l`
- `demean::Bool=true`: subtract the means (of all samples within the spans)
- `biased::Bool=true`: divide by the number of samples within the spans (biased) or by the number of pairs of samples at each lag (unbiased; `NaN` if no span is longer than the lag)

# Returns

- `Vector{Float64}`: cross-covariance at lags `-l:l`
"""
function _span_xcov(
    s1::AbstractVector,
    s2::AbstractVector,
    spans::Vector{UnitRange{Int64}};
    l::Int64,
    demean::Bool = true,
    biased::Bool = true,
)::Vector{Float64}
    length(s1) == length(s2) ||
        throw(ArgumentError("Both signals must have the same length."))
    good = reduce(vcat, collect.(spans))
    n = length(good)
    m1 = demean ? mean(@view(s1[good])) : 0.0
    m2 = demean ? mean(@view(s2[good])) : 0.0
    xc = zeros(2 * l + 1)
    @inbounds for k = (-l):l
        acc = 0.0
        np = 0
        for r in spans
            len = length(r) - abs(k)
            len > 0 || continue
            i1 = k >= 0 ? first(r) + k : first(r)
            i2 = k >= 0 ? first(r) : first(r) - k
            for j = 0:(len - 1)
                acc += (s1[i1 + j] - m1) * (s2[i2 + j] - m2)
            end
            np += len
        end
        xc[k + l + 1] = biased ? acc / n : (np > 0 ? acc / np : NaN)
    end
    return xc
end
