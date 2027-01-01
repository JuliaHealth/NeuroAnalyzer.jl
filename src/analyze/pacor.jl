export pacor

# PACF at lags 1:l by successive OLS regressions with intercept, as
# StatsBase.pacf(; method = :regression), but solved by QR instead of Cholesky of X'X:
# lagged copies of a band-limited (e.g. low-pass filtered) signal are nearly collinear
# and X'X is numerically singular
function _pacf_reg(s::AbstractVector, l::Int64)::Vector{Float64}
    n = length(s)
    X = ones(n, l + 1)
    for k = 1:l
        X[(k + 1):n, k + 1] = @view(s[1:(n - k)])
    end
    return [(X[(k + 1):n, 1:(k + 1)] \ s[(k + 1):n])[end] for k = 1:l]
end

# as _pacf_reg(), using only the samples within good spans: the regression of order k
# uses the samples t whose k preceding samples are in the same span
function _pacf_reg(
    s::AbstractVector,
    l::Int64,
    spans::Vector{UnitRange{Int64}},
)::Vector{Float64}
    pac = fill(NaN, l)
    for k = 1:l
        t = reduce(
            vcat,
            [collect((first(r) + k):last(r)) for r in spans if length(r) > k + 1];
            init = Int64[],
        )
        length(t) > k + 1 || continue
        X = ones(length(t), k + 1)
        for j = 1:k
            X[:, j + 1] = @view(s[t .- j])
        end
        pac[k] = (X \ s[t])[end]
    end
    return pac
end

# PACF at lags 1:l from the auto-correlation r (lags 0:l) by the Durbin-Levinson recursion
# (Yule-Walker equations), as StatsBase.pacf(; method = :yulewalker)
function _pacf_dl(r::AbstractVector, l::Int64)::Vector{Float64}
    pac = zeros(l)
    phi = zeros(l)
    phi_prev = zeros(l)
    for k = 1:l
        num = r[k + 1]
        den = 1.0
        for j = 1:(k - 1)
            num -= phi_prev[j] * r[k - j + 1]
            den -= phi_prev[j] * r[j + 1]
        end
        phi[k] = num / den
        for j = 1:(k - 1)
            phi[j] = phi_prev[j] - phi[k] * phi_prev[k - j]
        end
        pac[k] = phi[k]
        phi_prev .= phi
    end
    return pac
end

"""
    _pacor(s; <keyword arguments>)

Computes the partial auto-correlation function (PACF) of a 1-D signal vector over symmetric lags −l … l using one of two methods:

- `:yw` (Yule-Walker) - fast, no matrix inversion, may need larger l
- `:reg` (regression) - via successive OLS models, more robust for small l

# Arguments

- `s::AbstractVector`: signal vector
- `l::Int64=round(Int64, min(size(s[1, :, 1], 1) - 1, 10 * log10(size(s[1, :, 1], 1))))`: symmetric lag range is `−l:l`
- `demean::Bool=true`: subtract the mean before computing PACF
- `spans::Union{Nothing, Vector{UnitRange{Int64}}}=nothing`: good spans of a continuous signal (sample ranges, see `_good_spans()`): lagged products are computed only within the spans, see `_span_xcov()` (`method` is not used); `nothing`: the whole signal
- `method::Symbol=:yw`
- `:yw`: Yule-Walker equations
- `:reg`: successive regression models

# Returns

- `Array{Float64, 3}`: shape `(1, 2l+1, 1)`
"""
function _pacor(
    s::AbstractVector;
    l::Int64 = round(Int64, min(length(s) - 1, 10 * log10(length(s)))),
    demean::Bool = true,
    method::Symbol = :yw,
    spans::Union{Nothing, Vector{UnitRange{Int64}}} = nothing,
)::Array{Float64, 3}
    _check_var(method, [:reg, :yw], "method")

    # good spans of a continuous signal: PACF from the samples within the spans only
    if !isnothing(spans)
        good = reduce(vcat, collect.(spans))
        s_tmp = demean ? s .- mean(@view(s[good])) : s
        if method === :reg
            n = length(s)
            # reversed signal: reversed spans
            spans_rev = [(n - last(r) + 1):(n - first(r) + 1) for r in reverse(spans)]
            pac = vcat(1.0, _pacf_reg(s_tmp, l, spans))
            pac_neg = vcat(1.0, _pacf_reg(reverse(s_tmp), l, spans_rev))
        else
            # the auto-correlation is symmetric: equal PACF at negative lags
            ac = _span_xcov(s_tmp, s_tmp, spans; l = l, demean = false)[(l + 1):end]
            pac = vcat(1.0, _pacf_dl(ac ./ ac[1], l))
            pac_neg = pac
        end
        return reshape(vcat(reverse(pac_neg), pac[2:end]), 1, :, 1)
    end

    s_tmp = demean ? _remove_dc(s) : s

    # positive and negative lags computed separately (reverse trick for negative)
    if method === :reg
        pac = vcat(1.0, _pacf_reg(s_tmp, l))
        pac_neg = vcat(1.0, _pacf_reg(reverse(s_tmp), l))
    else
        # from the autocorrelations (the same for the reversed signal)
        ac = autocor(s_tmp, 0:l)
        pac = vcat(1.0, _pacf_dl(ac, l))
        pac_neg = pac
    end

    # concatenate to form the symmetric lag vector: [−l … −1, 0, +1 … +l].
    pac = vcat(reverse(pac_neg), pac[2:end])

    return reshape(pac, 1, :, 1)
end

"""
    _pacor(s; <keyword arguments>)

Calculate partial auto-correlation function (PACF) for each epoch of a matrix over symmetric lags −l … l using one of two methods:

- `:yw` (Yule-Walker) - fast, no matrix inversion, may need larger l
- `:reg` (regression) - via successive OLS models, more robust for small l

# Arguments

- `s::AbstractMatrix`: signal matrix (samples × epochs)
- `l::Int64=round(Int64, min(size(s[1, :, 1], 1) - 1, 10 * log10(size(s[1, :, 1], 1))))`: symmetric lag range is `−l:l`
- `demean::Bool=true`: subtract the mean before computing PACF
- `spans::Union{Nothing, Vector{UnitRange{Int64}}}=nothing`: good spans of a continuous signal (sample ranges, see `_good_spans()`): lagged products are computed only within the spans, see `_span_xcov()` (`method` is not used); `nothing`: the whole signal
- `method::Symbol=:yw`: method of calculating auto-correlation:
- `:yw`: Yule-Walker equations
- `:reg`: successive regression models

# Returns

- `Array{Float64, 3}`
"""
function _pacor(
    s::AbstractMatrix;
    l::Int64 = round(Int64, min(size(s[:, 1], 1) - 1, 10 * log10(size(s[:, 1], 1)))),
    demean::Bool = true,
    method::Symbol = :yw,
    spans::Union{Nothing, Vector{UnitRange{Int64}}} = nothing,
)::Array{Float64, 3}
    # number of epochs
    ep_n = size(s, 2)

    # allocate output
    pac = zeros(1, length((-l):l), ep_n)

    @inbounds for ep_idx = 1:ep_n
        pac[1, :, ep_idx] =
            vec(
                _pacor(
                    @view(s[:, ep_idx]);
                    l = l,
                    demean = demean,
                    method = method,
                    spans = spans,
                ),
            )
    end

    return pac
end

"""
    _pacor(s; <keyword arguments>)

Calculate partial auto-correlation function (PACF) for a 3-D signal array over lags −l … l using one of two methods:

- `:yw` (Yule-Walker) - fast, no matrix inversion, may need larger l
- `:reg` (regression) - via successive OLS models, more robust for small l

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `l::Int64=round(Int64, min(size(s[1, :, 1], 1) - 1, 10 * log10(size(s[1, :, 1], 1))))`: symmetric lag range is `−l:l`
- `demean::Bool=true`: subtract the mean before computing PACF
- `spans::Union{Nothing, Vector{UnitRange{Int64}}}=nothing`: good spans of a continuous signal (sample ranges, see `_good_spans()`): lagged products are computed only within the spans, see `_span_xcov()` (`method` is not used); `nothing`: the whole signal
- `method::Symbol=:yw`: method of calculating auto-correlation:
- `:yw`: Yule-Walker equations
- `:reg`: successive regression models

# Returns

- `Array{Float64, 3}`: shape `(channels, 2l+1, epochs)`
"""
function _pacor(
    s::AbstractArray;
    l::Int64 = round(Int64, min(size(s[1, :, 1], 1) - 1, 10 * log10(size(s[1, :, 1], 1)))),
    demean::Bool = true,
    method::Symbol = :yw,
    spans::Union{Nothing, Vector{UnitRange{Int64}}} = nothing,
)::Array{Float64, 3}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    # pre-allocate output
    pac = zeros(ch_n, length((-l):l), ep_n)

    # calculate over channels and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        pac[ch_idx, :, ep_idx] = vec(
            _pacor(
                @view(s[ch_idx, :, ep_idx]),
                l = l,
                demean = demean,
                method = method,
                spans = spans,
            ),
        )
    end

    return pac
end

"""
    pacor(obj; <keyword arguments>)

Calculate partial auto-correlation function (PACF) for a NEURO object over lags −l … l using one of two methods:

- `:yw` (Yule-Walker) - fast, no matrix inversion, may need larger l
- `:reg` (regression) - via successive OLS models, more robust for small l

For averaged objects, the PACF is calculated for the single trials (epochs 2:end) and their average is prepended as epoch 1.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true`, bad segments (markers of type `"BAD"` of all channels or of the selected channels) of a continuous signal are not used: the PACF is computed from the auto-correlation (`:yw`) or from the regressions (`:reg`) of the samples within the good spans (between bad segments and discontinuities, markers of type `"boundary"`), so that no lag crosses a bad segment or a discontinuity (default: the `exclude_bad_segments` preference, see `set_prefs()`)
- `l::Real=1`: lag limit in seconds; lags vector is `−l:1/sr(obj):l`
- `demean::Bool=true`: subtract the mean before computing PACF
- `method::Symbol=:yw`: method of calculating auto-correlation:
    - `:yw`: Yule-Walker equations
    - `:reg`: successive regression models

# Returns

`NeuroAnalyzer.CORRELATION`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `pac::Array{Float64, 3}`: partial auto-correlations
- `lags::Vector{Float64}`: lag values in seconds

# See also

`plot(correlation)`, `acor()`, `acov()`, `acw()`, `xcor()`, `xcov()`, `axc2frq()`

# Examples

```julia
pac, l = pacor(eeg; ch = "eeg", l = 0.1)
```
"""
function pacor(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    l::Real = 1,
    demean::Bool = true,
    method::Symbol = :yw,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    exclude_bad_segments::Bool = _exclude_bad_segments(),
)::NA.CORRELATION
    # validate
    _check_var(method, [:reg, :yw], "method")

    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    # convert l from seconds to samples for the inner call
    l_samp = round(Int64, l * sr(obj))

    # validate
    l_samp < size(obj, 2) ||
        throw(ArgumentError("l must be < $(size(obj, 2) / sr(obj)) s."))
    l_samp >= 1 || throw(ArgumentError("l must be ≥ $(1 / sr(obj)) s (1 sample)."))
    if _is_avg(obj)
        pac = _pacor(
            @view(obj.data[ch, :, 2:end]);
            l = l_samp,
            demean = demean,
            method = method,
        )
        pac = cat(mean(pac; dims = 3), pac; dims = 3)

    else
        pac = _pacor(
            @view(obj.data[ch, :, :]);
            l = l_samp,
            demean = demean,
            method = method,
            spans = _good_spans(obj, ch, exclude_bad_segments),
        )
    end

    # build the symmetric lag vector in seconds
    lags = collect((-l_samp):l_samp) ./ sr(obj)

    return _result(NA.CORRELATION, :pacor, obj, ch, (; pac, lags))
end
