export xcor

"""
    _xcor(s1, s2; <keyword arguments>)

Calculate cross-correlation between two 1-D signal vectors.

# Arguments

- `s1::AbstractVector`: signal vector
- `s2::AbstractVector`: signal vector (must be the same length as `s1`)
- `l::Int64=round(Int64, min(length(s1) - 1, 10 * log10(length(s1))))`: maximum lag in samples; lags range is `−l : l`
- `demean::Bool=true`: subtract the mean before computing cross-correlation
- `biased::Bool=true`: use biased (÷ n) or unbiased (÷ n−lag) estimator
- `spans::Union{Nothing, Vector{UnitRange{Int64}}}=nothing`: good spans of a continuous signal (sample ranges, see `_good_spans()`): lagged products are computed only within the spans, see `_span_xcov()` (`method` is not used); `nothing`: the whole signal
- `method::Symbol=:sum`: computation method:
    - `:sum`: manual lag-shifted dot product
    - `:cov`: use Julia's `cor()` (`biased` is ignored)
    - `:stat`: use `StatsBase.crosscor()` (`biased` is ignored)

# Returns

- `Array{Float64, 3}`: cross-correlation at lags `−l:l`
"""
function _xcor(
    s1::AbstractVector,
    s2::AbstractVector;
    l::Int64 = round(Int64, min(length(s1) - 1, 10 * log10(length(s1)))),
    demean::Bool = true,
    biased::Bool = true,
    method::Symbol = :sum,
    spans::Union{Nothing, Vector{UnitRange{Int64}}} = nothing,
)::Array{Float64, 3}
    # validate
    _check_var(method, [:sum, :cov, :stat], "method")
    length(s1) == length(s2) ||
        throw(ArgumentError("Both signals must have the same length."))

    # good spans of a continuous signal: lagged products within the spans only,
    # normalized by the zero-lag auto-covariances (as :sum)
    if !isnothing(spans)
        xc = _span_xcov(s1, s2, spans; l = l, demean = demean, biased = biased)
        v1 = _span_xcov(s1, s1, spans; l = 0, demean = demean)[1]
        v2 = _span_xcov(s2, s2, spans; l = 0, demean = demean)[1]
        return reshape(xc ./ sqrt(v1 * v2), 1, :, 1)
    end

    # optionally remove the DC component (mean) from both signals before
    # computing cross-correlation to eliminate offset bias
    if demean
        s1_tmp = _remove_dc(s1)
        s2_tmp = _remove_dc(s2)
    else
        s1_tmp = s1
        s2_tmp = s2
    end

    # pre-allocate outputs
    xc = zeros(l + 1)
    xc_neg = zeros(l + 1)

    if method === :sum
        # ---- positive lags: s1 leads s2 by idx samples ---------------
        for idx = 0:l
            # shift s1 forward by idx: align s1[1+idx:end] with s2[1:end-idx]
            xc[idx + 1] = @views sum(s1_tmp[(1 + idx):end] .* s2_tmp[1:(end - idx)])
            # normalize: biased divides by n; unbiased by (n − lag) to
            # correct for the reduced number of overlapping samples
            xc[idx + 1] /= biased ? length(s1) : (length(s1) - idx)
        end
        # ---- negative lags: s2 leads s1 by idx samples ---------------
        for idx = 0:l
            xc_neg[idx + 1] = @views sum(s1_tmp[1:(end - idx)] .* s2_tmp[(1 + idx):end])
            xc_neg[idx + 1] /= biased ? length(s1) : (length(s1) - idx)
        end
    elseif method === :cov
        for idx = 0:l
            xc[idx + 1] = @views cor(s1_tmp[(1 + idx):end], s2_tmp[1:(end - idx)])
        end
        for idx = 0:l
            xc_neg[idx + 1] = @views cor(s1_tmp[1:(end - idx)], s2_tmp[(1 + idx):end])
        end
    elseif method === :stat
        # StatsBase crosscor handles demeaning internally; `biased` is ignored.
        xc = crosscor(s1, s2, 0:l; demean = demean)
        xc_neg = crosscor(s2, s1, 0:l; demean = demean)
    end

    # concatenate negative lags (reversed) with positive lags to produce a
    # symmetric lag vector from −l to +l. xc_neg[1] is lag 0 (same as xc[1])
    # so drop the duplicate when concatenating
    xc = vcat(reverse(xc_neg), xc[2:end])
    if method === :sum
        # normalize by the zero-lag auto-covariances (same estimator): a signal is
        # perfectly correlated with itself at lag 0
        n = length(s1)
        xc = xc ./ sqrt((dot(s1_tmp, s1_tmp) / n) * (dot(s2_tmp, s2_tmp) / n))
    end

    return reshape(xc, 1, :, 1)
end

"""
    _xcor(s1, s2; <keyword arguments>)

Calculate cross-correlation for a pair of 2-D arrays.

# Arguments

- `s1::AbstractMatrix`: signal matrix (samples, epochs)
- `s2::AbstractMatrix`: signal matrix, same size as `s1`
- `l::Int64=round(Int64, min(size(s1[1, :, 1], 1) - 1, 10 * log10(size(s1[1, :, 1], 1))))`: maximum lag in samples; lags range is `−l : l`
- `demean::Bool=true`: subtract the mean before computing cross-correlation
- `biased::Bool=true`: use biased (÷ n) or unbiased (÷ n−lag) estimator
- `spans::Union{Nothing, Vector{UnitRange{Int64}}}=nothing`: good spans of a continuous signal (sample ranges, see `_good_spans()`): lagged products are computed only within the spans, see `_span_xcov()` (`method` is not used); `nothing`: the whole signal
- `method::Symbol=:sum`: computation method:
    - `:sum`: manual lag-shifted dot product
    - `:cov`: use Julia's `cor()` (`biased` is ignored)
    - `:stat`: use `StatsBase.crosscor()` (`biased` is ignored)

# Returns

- `Array{Float64, 3}`
"""
function _xcor(
    s1::AbstractMatrix,
    s2::AbstractMatrix;
    l::Int64 = round(Int64, min(size(s1, 1), 10 * log10(size(s1, 1)))),
    demean::Bool = true,
    biased::Bool = true,
    method::Symbol = :sum,
    spans::Union{Nothing, Vector{UnitRange{Int64}}} = nothing,
)::Array{Float64, 3}
    # validate
    size(s1) == size(s2) || throw(ArgumentError("s1 and s2 must have the same size."))

    # number of epochs
    ep_n = size(s1, 2)

    # pre-allocate output
    xc = zeros(1, length((-l):l), ep_n)

    @inbounds for ep_idx = 1:ep_n
        xc[1, :, ep_idx] = @views _xcor(
            s1[:, ep_idx],
            s2[:, ep_idx];
            l = l,
            demean = demean,
            biased = biased,
            method = method,
            spans = spans,
        )
    end

    return xc
end

"""
    _xcor(s1, s2; <keyword arguments>)

Calculate cross-correlation for two 3-D signal arrays.

# Arguments

- `s1::AbstractArray`: signal array, shape (channels, samples, epochs)
- `s2::AbstractArray`: signal array, shape (channels, samples, epochs)
- `l::Int64=round(Int64, min(size(s1[1, :, 1], 1) - 1, 10 * log10(size(s1[1, :, 1], 1))))`: maximum lag in samples; lags range is `−l : l`
- `demean::Bool=true`: subtract the mean before computing cross-correlation
- `biased::Bool=true`: use biased (÷ n) or unbiased (÷ n−lag) estimator
- `spans::Union{Nothing, Vector{UnitRange{Int64}}}=nothing`: good spans of a continuous signal (sample ranges, see `_good_spans()`): lagged products are computed only within the spans, see `_span_xcov()` (`method` is not used); `nothing`: the whole signal
- `method::Symbol=:sum`: computation method:
    - `:sum`: manual lag-shifted dot product
    - `:cov`: use Julia's `cor()` (`biased` is ignored)
    - `:stat`: use `StatsBase.crosscor()` (`biased` is ignored)

# Returns

- `Array{Float64, 3}`
"""
function _xcor(
    s1::AbstractArray,
    s2::AbstractArray;
    l::Int64 = round(Int64, min(size(s1, 2), 10 * log10(size(s1, 2)))),
    demean::Bool = true,
    biased::Bool = true,
    method::Symbol = :sum,
    spans::Union{Nothing, Vector{UnitRange{Int64}}} = nothing,
)::Array{Float64, 3}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s1)
    _chk3d(s2)
    # validate
    size(s1) == size(s2) || throw(ArgumentError("s1 and s2 must have the same size."))

    # number of channels
    ch_n = size(s1, 1)
    # number of epochs
    ep_n = size(s1, 3)

    # pre-allocate output
    xc = zeros(ch_n, length((-l):l), ep_n)

    # calculate over channels and epochs
    @inbounds Threads.@threads :static for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        xc[ch_idx, :, ep_idx] = @views _xcor(
            s1[ch_idx, :, ep_idx],
            s2[ch_idx, :, ep_idx],
            l = l,
            demean = demean,
            biased = biased,
            method = method,
            spans = spans,
        )
    end

    return xc
end

"""
    xcor(obj1, obj2; <keyword arguments>)

Calculate cross-correlation between selected channels of two NEURO objects.

For ERP/ERF objects the trial-averaged cross-correlation is prepended as epoch 1.

# Arguments

- `obj1::NeuroAnalyzer.NEURO`: input NEURO object
- `obj2::NeuroAnalyzer.NEURO`: input NEURO object
- `ch1::Union{String, Vector{String}, Regex}`: channel name(s) in `obj1`
- `ch2::Union{String, Vector{String}, Regex}`: channel name(s) in `obj2`
- `ep1::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj1`; `:all`: all epochs
- `ep2::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj2`; `:all`: all epochs
- `l::Real=1`: maximum lag in seconds; lags range is `−l : l`
- `demean::Bool=true`: subtract the mean before computing cross-correlation
- `biased::Bool=true`: use biased (÷ n) or unbiased (÷ n−lag) estimator
- `method::Symbol=:sum`: computation method:
    - `:sum`: manual lag-shifted dot product
    - `:cov`: use Julia's `cor()` (`biased` is ignored)
    - `:stat`: use `StatsBase.crosscor()` (`biased` is ignored)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true`, bad segments (markers of type `"BAD"` of either object: of all channels or of the selected channels) of two continuous signals are not used: the lagged products are computed only within the good spans (between bad segments and discontinuities, markers of type `"boundary"`), so that no lag crosses a bad segment or a discontinuity; `method` is not used (default: the `exclude_bad_segments` preference, see `set_exclude_bad_segments()`)

# Returns

Named tuple:

- `xc::Array{Float64, 3}`: cross-correlation
- `lags::Vector{Float64}`: lag values in seconds
"""
function xcor(
    obj1::NeuroAnalyzer.NEURO,
    obj2::NeuroAnalyzer.NEURO;
    ch1::Union{String, Vector{String}, Regex},
    ch2::Union{String, Vector{String}, Regex},
    ep1::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    ep2::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    l::Real = 1,
    demean::Bool = true,
    biased::Bool = true,
    method::Symbol = :sum,
    exclude_bad_channels::Bool = NeuroAnalyzer.exclude_bad_channels,
    exclude_bad_segments::Bool = NeuroAnalyzer.exclude_bad_segments,
)::@NamedTuple{
    xc::Array{Float64, 3},
    lags::Vector{Float64},
}
    ep1 = _ep(obj1, ep1)
    ep2 = _ep(obj2, ep2)
    # validate
    sr(obj1) == sr(obj2) ||
        throw(ArgumentError("OBJ1 and OBJ2 must have the same sampling rate."))
    length(ep1) == length(ep2) ||
        throw(
            ArgumentError(
                "Lengths of ep1 ($(length(ep1))) and ep2 ($(length(ep2))) must be equal.",
            ),
        )
    epoch_len(obj1) == epoch_len(obj2) ||
        throw(ArgumentError("OBJ1 and OBJ2 must have the same epoch lengths."))

    # resolve the channel pairs (user order kept, bad pairs removed)
    ch1, ch2 = _ch_pairs(obj1, ch1, obj2, ch2, exclude_bad_channels)
    isempty(ch1) && throw(ArgumentError("No channels selected."))
    isempty(ch2) && throw(ArgumentError("No channels selected."))
    length(ch1) == length(ch2) || throw(
        ArgumentError(
            "Lengths of ch1 ($(length(ch1))) and ch2 ($(length(ch2))) must be equal.",
        ),
    )
    _check_epochs(obj1, ep1)
    _check_epochs(obj2, ep2)
    ep1 = _n2v(ep1)
    ep2 = _n2v(ep2)

    # validate lag bound against the epoch length (both in seconds)
    max_l = epoch_len(obj1) / sr(obj1)
    (0 <= l <= max_l) ||
        throw(ArgumentError("l must be in [0, $max_l] seconds."))

    l_samples = round(Int64, l * sr(obj1))

    if datatype(obj1) in ("erp", "erf") && datatype(obj2) in ("erp", "erf")
        xc = @views _xcor(
            reshape(obj1.data[ch1, :, 2:end], length(ch1), :, (nepochs(obj1) - 1)),
            reshape(obj2.data[ch2, :, 2:end], length(ch2), :, (nepochs(obj2) - 1)),
            l = l_samples,
            demean = demean,
            biased = biased,
            method = method,
        )
        xc = cat(mean(xc; dims = 3), xc; dims = 3)
    else
        xc = @views _xcor(
            obj1.data[ch1, :, ep1],
            obj2.data[ch2, :, ep2],
            l = l_samples,
            demean = demean,
            biased = biased,
            method = method,
            spans = _good_spans(obj1, ch1, obj2, ch2, exclude_bad_segments),
        )
    end

    # convert lag indices back to seconds for the returned lag axis
    lags = collect((-l_samples):l_samples) ./ sr(obj1)

    return (; xc, lags)
end
