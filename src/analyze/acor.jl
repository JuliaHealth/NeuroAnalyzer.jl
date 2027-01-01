export acor

"""
    _acor(s; <keyword arguments>)

Calculate auto-correlation for a 1-D signal vector.

# Arguments

- `s::AbstractVector`: signal vector
- `l::Int64=round(Int64, min(length(s) - 1, 10 * log10(length(s))))`: range of lags is `-l:l`
- `demean::Bool=true`: subtract the mean before computing auto-correlation
- `biased::Bool=true`: calculate biased or unbiased autocovariance
- `spans::Union{Nothing, Vector{UnitRange{Int64}}}=nothing`: good spans of a continuous signal (sample ranges, see `_good_spans()`): lagged products are computed only within the spans, see `_span_xcov()` (`method` is not used); `nothing`: the whole signal
- `method::Symbol=:sum`: method of calculating auto-correlation:
    - `:sum`: `acf = sum(s[1:(end - l)] .* s[(1 + l):end])`, normalized to 1 at lag 0
    - `:cor`: `acf = cov(s[1:(end - l)], s[(1 + l):end])`, normalized to 1 at lag 0
    - `:stat`: use StatsBase `autocor()`, `biased` value is ignored

# Returns

- `Vector{Float64}`: auto-correlation of length `2l + 1`
"""
function _acor(
    s::AbstractVector;
    l::Int64 = round(Int64, min(length(s) - 1, 10 * log10(length(s)))),
    demean::Bool = true,
    biased::Bool = true,
    method::Symbol = :sum,
    spans::Union{Nothing, Vector{UnitRange{Int64}}} = nothing,
)::Vector{Float64}
    # reject any method symbol not in the supported set
    _check_var(method, [:sum, :cor, :stat], "method")

    # good spans of a continuous signal: lagged products within the spans only
    if !isnothing(spans)
        autocov = _span_xcov(s, s, spans; l = l, demean = demean, biased = biased)
        return autocov ./ autocov[l + 1]
    end

    if method === :sum

        # compute raw autocovariance via element-wise products, then divide by
        # the signal variance to obtain a correlation-scale (unitless) result
        autocor = _acov(
            s;
            l = l,
            demean = demean,
            biased = biased,
            method = :sum,
        )
        # normalize by the zero-lag auto-covariance (autocorrelation = 1 at lag 0)
        autocor = autocor ./ autocor[l + 1]
    elseif method === :cor

        # similar to :sum but uses a covariance-based approach internally;
        # the final normalization step is the same
        autocor = _acov(
            s;
            l = l,
            demean = demean,
            biased = biased,
            method = :cov,
        )
        # normalize by the zero-lag auto-covariance (autocorrelation = 1 at lag 0)
        autocor = autocor ./ autocor[l + 1]
    elseif method === :stat

        # delegate entirely to StatsBase.autocor, which handles normalization internally
        # the `biased` keyword is intentionally ignored here
        autocor = StatsBase.autocor(
            s,
            0:l;
            demean = demean,
        )
        autocor = vcat(reverse(autocor), autocor[2:end])
    end

    return autocor
end

"""
    _acor(s; <keyword arguments>)

Calculate auto-correlation for a 3-D signal array.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `l::Int64=round(Int64, min(size(s, 2) - 1, 10 * log10(size(s, 2))))`: range of lags is `-l:l`
- `demean::Bool=true`: subtract the mean before computing auto-correlation
- `biased::Bool=true`: calculate biased or unbiased autocovariance
- `spans::Union{Nothing, Vector{UnitRange{Int64}}}=nothing`: good spans of a continuous signal (sample ranges, see `_good_spans()`): lagged products are computed only within the spans, see `_span_xcov()` (`method` is not used); `nothing`: the whole signal
- `method::Symbol=:sum`: method of calculating auto-correlation:
    - `:sum`: `acf = sum(s[1:(end - l)] .* s[(1 + l):end])`, normalized to 1 at lag 0
    - `:cor`: `acf = cov(s[1:(end - l)], s[(1 + l):end])`, normalized to 1 at lag 0
    - `:stat`: use StatsBase `autocor()`, `biased` value is ignored

# Returns

- `Array{Float64, 3}`: auto-correlations, shape (channels, 2l+1, epochs)
"""
function _acor(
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
    autocor = zeros(ch_n, length((-l):l), ep_n)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        autocor[ch_idx, :, ep_idx] = _acor(
            @view(s[ch_idx, :, ep_idx]),
            l = l,
            demean = demean,
            biased = biased,
            method = method,
            spans = spans,
        )
    end

    return autocor
end

"""
    acor(obj; <keyword arguments>)

Calculate auto-correlation for a NEURO object.

For ERP return trial-averaged auto-correlation.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true`, bad segments (markers of type `"BAD"` of all channels or of the selected channels) of a continuous signal are not used: the lagged products are computed only within the good spans (between bad segments and discontinuities, markers of type `"boundary"`), so that no lag crosses a bad segment or a discontinuity; `method` is not used (default: the `exclude_bad_segments` preference, see `set_prefs()`)
- `l::Int64=round(Int64, min(size(obj.data, 2) - 1, 10 * log10(size(obj.data, 2))))`: range of lags is `-l:l`
- `demean::Bool=true`: subtract the mean before computing auto-correlation
- `biased::Bool=true`: calculate biased or unbiased autocovariance
- `method::Symbol=:sum`: method of calculating auto-correlation:
    - `:sum`: `acf = sum(s[1:(end - l)] .* s[(1 + l):end])`, normalized to 1 at lag 0
    - `:cor`: `acf = cov(s[1:(end - l)], s[(1 + l):end])`, normalized to 1 at lag 0
    - `:stat`: use StatsBase `autocor()`, `biased` value is ignored

# Returns

`NeuroAnalyzer.CORRELATION`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `autocor::Array{Float64, 3}`: auto-correlations, shape (channels, 2l+1, epochs)
- `lags::Vector{Float64}`: lags in seconds

# See also

`plot(correlation)`, `acov()`, `acw()`, `pacor()`, `xcor()`, `xcov()`, `axc2frq()`, `plot_xac()`

# Examples

```julia
# lags up to 0.5 s
ac, l = acor(eeg; ch = "eeg", l = sr(eeg) ÷ 2)
```
"""
function acor(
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
        autocor = _acor(
            @view(obj.data[ch, :, 2:end]);
            l = l,
            demean = demean,
            biased = biased,
            method = method,
        )
        autocor = cat(mean(autocor; dims = 3), autocor; dims = 3)

    else
        autocor = _acor(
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

    return _result(NA.CORRELATION, :acor, obj, ch, (; autocor, lags))
end
