export nirs_hrf
export nirs_glm

"""
    nirs_hrf(; <keyword arguments>)

Canonical hemodynamic response function (HRF): a difference of two gamma functions (the SPM canonical HRF) with a peak at about 5 s and an undershoot at about 15 s:

`h(t) = t^(a1 − 1) e^(−t) / Γ(a1) − c · t^(a2 − 1) e^(−t) / Γ(a2)`, with `a1 = 6`, `a2 = 16`, `c = 1/6`

The HRF is normalized to unit sum, so that a stimulus block longer than the response gives a plateau of 1 in the convolved regressor.

# Arguments

- `fs::Int64`: sampling rate in Hz
- `duration::Real=32`: length of the HRF in seconds

# Returns

Named tuple:

- `t::Vector{Float64}`: time points in seconds
- `h::Vector{Float64}`: HRF

# See also

`nirs_glm()`

# Examples

```julia
h = nirs_hrf(; fs = 10)
plot_signal(h.t, h.h; title = "HRF")
```
"""
function nirs_hrf(;
    fs::Int64,
    duration::Real = 32,
)::@NamedTuple{
    t::Vector{Float64},
    h::Vector{Float64},
}
    # validate
    fs > 0 || throw(ArgumentError("fs must be > 0."))
    duration > 0 || throw(ArgumentError("duration must be > 0."))

    t = collect(0:(1 / fs):duration)
    # gamma density with integer shape a: Γ(a) = (a - 1)!
    g(a) = t .^ (a - 1) .* exp.(-t) ./ factorial(a - 1)
    h = g(6) .- g(16) ./ 6
    h ./= sum(h)

    return (; t, h)
end

# discrete cosine drift basis (SPM): cosines with periods longer than 1 / cutoff
function _dct_drift(n::Int64, fs::Int64, cutoff::Real)::Matrix{Float64}
    k = floor(Int64, 2 * (n / fs) * cutoff + 1)
    k <= 1 && return zeros(n, 0)
    return _dct_basis(cos, n, k - 1)
end

# cosines (`f = cos`, DCT basis) or sines (`f = sin`) of 1:k half-periods over n samples
function _dct_basis(f::Function, n::Int64, k::Int64)::Matrix{Float64}
    out = Matrix{Float64}(undef, n, k)
    Threads.@threads for j = 1:k
        @inbounds for t = 0:(n - 1)
            out[t + 1, j] = f(pi * (2 * t + 1) * j / (2 * n))
        end
    end
    return out
end

# sums of x[t] x[t + k] for the lags k = 0:pmax (in blocks of samples that fit in the CPU cache;
# not BLAS: its threads slow down the Julia threads that process the channels)
function _autocor_sums(x::AbstractVector, pmax::Int64)::Vector{Float64}
    n = length(x)
    r = zeros(pmax + 1)
    for i1 = 1:4096:n, k = 0:pmax
        s = 0.0
        @inbounds @simd for t = i1:min(i1 + 4095, n - k)
            s = muladd(x[t], x[t + k], s)
        end
        r[k + 1] += s
    end
    return r
end

# Prewhitened cross-products of the GLM of one channel: XᵀX, Xᵀe and eᵀe of the design matrix
# X = [task regressors | 1 | cosine drifts] and of the signal e, both filtered with the whitening
# filter x[t] - Σ a[j] x[t - j] and limited to the samples t > length(a).
#
# The filter only scales the constant and changes the amplitude and phase of the cosines (a
# filtered cosine is a sum of this cosine and the sine of the same frequency, `X_sin`), so only the
# task regressors have to be filtered. The samples are processed in short blocks: no whitened copy
# of the whole design matrix is needed for each channel.
function _glm_whitened(
    X::Matrix{Float64},
    X_sin::Matrix{Float64},
    e::AbstractVector,
    a::Vector{Float64},
)::Tuple{Matrix{Float64}, Vector{Float64}, Float64}
    n, k = size(X)
    n_dct = size(X_sin, 2)
    n_task = k - 1 - n_dct
    p = length(a)
    # response of the filter to the constant and to the cosines
    gain = 1 - sum(a)
    c_cos = [1 - sum(a[j] * cospi(j * f / n) for j = 1:p) for f = 1:n_dct]
    c_sin = [-sum(a[j] * sinpi(j * f / n) for j = 1:p) for f = 1:n_dct]

    # y .= x[t] - Σ a[j] x[t - j] for the m samples t after i0
    function whiten!(y, x, i0, m)
        @inbounds @simd for i = 1:m
            y[i] = x[i0 + i]
        end
        @inbounds for j = 1:p
            aj = a[j]
            @simd for i = 1:m
                y[i] = muladd(-aj, x[i0 + i - j], y[i])
            end
        end
        return nothing
    end

    len = 256
    # block of samples of the filtered X and e (the last column)
    W = zeros(len, k + 1)
    G = zeros(k + 1, k + 1)
    for i0 = p:len:(n - 1)
        m = min(len, n - i0)
        for j = 1:n_task
            whiten!(view(W, :, j), view(X, :, j), i0, m)
        end
        W[1:m, n_task + 1] .= gain
        @inbounds for f = 1:n_dct
            j = n_task + 1 + f
            @simd for i = 1:m
                W[i, j] = c_cos[f] * X[i0 + i, j] + c_sin[f] * X_sin[i0 + i, f]
            end
        end
        whiten!(view(W, :, k + 1), e, i0, m)
        @inbounds for j2 = 1:(k + 1), j1 = 1:j2
            s = 0.0
            @simd for i = 1:m
                s = muladd(W[i, j1], W[i, j2], s)
            end
            G[j1, j2] += s
        end
    end

    return Matrix(Symmetric(G[1:k, 1:k])), G[1:k, k + 1], G[k + 1, k + 1]
end

# least-squares solution of X B = Y: normal equations if X (columns scaled to unit length) is well
# conditioned, otherwise QR (much slower)
function _ols(X::Matrix{Float64}, Y::Matrix{Float64})::Matrix{Float64}
    XtX = X' * X
    d = sqrt.(diag(XtX))
    if all(>(0), d)
        S = Symmetric(XtX ./ (d .* d'))
        cond(S) < 1e4 && return (cholesky(S) \ ((X' * Y) ./ d)) ./ d
    end
    return X \ Y
end

# AR(p) models of x for all orders p = 1:pmax (Yule-Walker, Levinson-Durbin): the coefficients
# and the innovation variance of each order; the recursion of order p contains all lower orders,
# so the autocorrelation is calculated once
function _ar_yw(
    x::AbstractVector,
    pmax::Int64,
)::Tuple{Vector{Vector{Float64}}, Vector{Float64}}
    n = length(x)
    r = _autocor_sums(x, pmax) ./ n
    as = Vector{Vector{Float64}}(undef, pmax)
    es = zeros(pmax)
    a = Float64[]
    e = r[1]
    for k = 1:pmax
        acc = r[k + 1] - sum(a[j] * r[k - j + 1] for j = 1:(k - 1); init = 0.0)
        kk = acc / e
        a_new = zeros(k)
        a_new[k] = kk
        for j = 1:(k - 1)
            a_new[j] = a[j] - kk * a[k - j]
        end
        a = a_new
        e *= (1 - kk^2)
        as[k] = a
        es[k] = e
    end

    return as, es
end

"""
    nirs_glm(obj; <keyword arguments>)

Estimate the hemodynamic activation of NIRS channels using the general linear model (GLM).

For each condition (by default a marker value; see `condition`), a boxcar function of the stimulation blocks (marker onsets, block durations from the marker lengths or `duration`) is convolved with the canonical HRF (`nirs_hrf()`). The design matrix contains these regressors, a constant and a discrete cosine basis modeling slow drifts (periods longer than 1 / `drift` seconds). The model is fitted to each channel by ordinary least squares; the serially correlated noise of NIRS signals is accounted for by prewhitening with an autoregressive model of the residuals (AR(p), order selected by BIC up to `ar`, as in the AR-IRLS method of Barker et al. 2013, without the robust weighting).

The object must be continuous (one epoch) and contain markers.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}=get_channel(obj; type = ["nirs_hbo", "nirs_hbr"])`: channel name(s), default is all HbO and HbR channels
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)
- `cond::Union{Nothing, String, Vector{String}}=nothing`: conditions (condition labels, by default marker values); `nothing`: all conditions
- `marker_type::String=""`: if not empty, only markers of this type are used (e.g. `"stim"`)
- `condition::Union{String, AbstractDict}="value"`: condition label of each marker: the name of a marker column (`"value"`, `"type"` or an extra column, e.g. `"trial_type"` of BIDS events) or a dictionary of marker values and condition labels (e.g. `Dict("1" => "task", "2" => "task")`: one regressor for both markers; values not in the dictionary are their own labels)
- `duration::Union{Nothing, Real}=nothing`: block duration in seconds; `nothing`: the marker lengths
- `drift::Real=0.01`: cut-off frequency of the drift model in Hz (`0`: no drift regressors)
- `ar::Int64=2 * sr(obj)`: maximum order of the AR prewhitening model (`0`: no prewhitening)

# Returns

- `DataFrame`: columns `channel`, `condition`, `beta` (in the units of the channel, for a block plateau), `se`, `t`, `df`, `p`

# See also

`nirs_hrf()`, `nirs_ssr()`, `average_epochs()`, `plot_hb()`

# Examples

```julia
nirs = od2conc(intensity2od(nirs))
g = nirs_glm(nirs)
```

# References

1. Barker JW, Aarabi A, Huppert TJ. Autoregressive model based algorithm for correcting motion and serially correlated errors in fNIRS. Biomedical Optics Express. 2013;4(8):1366–1379.
2. Friston KJ, et al. Statistical parametric maps in functional imaging: a general linear approach. Human Brain Mapping. 1994;2(4):189–210.
"""
function nirs_glm(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex} = get_channel(
        obj;
        type = ["nirs_hbo", "nirs_hbr"],
    ),
    cond::Union{Nothing, String, Vector{String}} = nothing,
    marker_type::String = "",
    condition::Union{String, AbstractDict} = "value",
    duration::Union{Nothing, Real} = nothing,
    drift::Real = 0.01,
    ar::Int64 = 2 * sr(obj),
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::DataFrame
    # validate
    _check_chtype(obj, "nirs")
    nepochs(obj) == 1 || throw(ArgumentError("OBJ must be continuous (one epoch)."))
    _has_markers(obj) || throw(ArgumentError("OBJ does not contain markers."))
    isnothing(duration) || duration > 0 || throw(ArgumentError("duration must be > 0."))
    drift >= 0 || throw(ArgumentError("drift must be ≥ 0."))
    ar >= 0 || throw(ArgumentError("ar must be ≥ 0."))
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    fs = sr(obj)
    n = epoch_len(obj)
    mrk = obj.markers
    # condition label of each marker (markers of other types and without a label are not used)
    m_cond = _marker_conditions(mrk, condition)
    m_use = _marker_select(mrk, "", marker_type) .& (m_cond .!= "")
    avail = unique(m_cond[m_use])
    conds = isnothing(cond) ? avail : (cond isa String ? [cond] : cond)
    isempty(conds) && throw(ArgumentError("No markers to model."))
    for c in conds
        c in avail || throw(ArgumentError("No markers of condition $c."))
    end

    # task regressors: boxcars convolved with the canonical HRF
    h = nirs_hrf(; fs = fs).h
    X_task = zeros(n, length(conds))
    for (k, c) in enumerate(conds)
        u = zeros(n)
        for (i, r) in enumerate(eachrow(mrk))
            (m_use[i] && m_cond[i] == c) || continue
            dur = isnothing(duration) ? r[:length] : duration
            dur > 0 || throw(
                ArgumentError(
                    "Markers of condition $c have length 0: block duration must be given.",
                ),
            )
            i1 = clamp(round(Int64, r[:start] * fs) + 1, 1, n)
            i2 = clamp(round(Int64, (r[:start] + dur) * fs), 1, n)
            u[i1:i2] .= 1
        end
        X_task[:, k] = DSP.conv(u, h)[1:n]
    end
    X_drift = _dct_drift(n, fs, drift)
    X_sin = ar > 0 ? _dct_basis(sin, n, size(X_drift, 2)) : zeros(n, 0)
    X = hcat(X_task, ones(n), X_drift)
    k = size(X, 2)

    # ordinary least squares of all channels at once (the design is the same for all channels)
    Y = permutedims(obj.data[ch, :, 1])
    B_ols = _ols(X, Y)
    # residuals
    mul!(Y, X, B_ols, -1, 1)
    XtX_ols = X' * X

    # one row per channel and condition: (beta, se, t, df, p)
    rows =
        Vector{Vector{Tuple{Float64, Float64, Float64, Int64, Float64}}}(undef, length(ch))
    _blas_serial() do
        Threads.@threads for ch_idx in eachindex(ch)
            b = B_ols[:, ch_idx]
            res = @view(Y[:, ch_idx])
            a = Float64[]
            if ar > 0
                # AR order by BIC (models of all orders from one Levinson-Durbin recursion)
                pmax = min(ar, n ÷ 4)
                as, es = _ar_yw(res .- mean(res), pmax)
                best = (Inf, 0)
                for p = 1:pmax
                    es[p] > 0 || break
                    bic = n * log(es[p]) + p * log(n)
                    bic < best[1] && (best = (bic, p))
                end
                best[2] > 0 && (a = as[best[2]])
            end
            if isempty(a)
                XtX = XtX_ols
                rss = sum(abs2, res)
            else
                # the whitened model is fitted to the whitened residuals of the ordinary least
                # squares: its estimates are the corrections of b
                XtX, Xte, ete = _glm_whitened(X, X_sin, res, a)
                db = Symmetric(XtX) \ Xte
                b .+= db
                rss = ete - dot(db, Xte)
            end
            dfr = n - length(a) - k
            sigma2 = rss / dfr
            cov_b = sigma2 .* inv(Symmetric(XtX))
            rows[ch_idx] = map(eachindex(conds)) do j
                se = sqrt(cov_b[j, j])
                tv = b[j] / se
                (b[j], se, tv, dfr, 2 * ccdf(TDist(dfr), abs(tv)))
            end
        end
    end

    df_out = DataFrame(;
        channel = String[], condition = String[], beta = Float64[], se = Float64[],
        t = Float64[], df = Int64[], p = Float64[],
    )
    for (ch_idx, c) in enumerate(ch), (j, cn) in enumerate(conds)
        push!(df_out, (labels(obj)[c], cn, rows[ch_idx][j]...))
    end

    return df_out
end
