export pair_adjacency
export fc_matrix

# kinds of study measures of channel pairs (study_measure!(study, kind; fun))
const _STUDY_PAIR_KINDS = (:fc, :cor)

# functional connectivity (:fc) and correlation (:cor) measures of studies
# (study_measure!(study, kind; fun)):
#   kind: :fc or :cor
#   f: the function; single-object method f(obj; ch, exclude_bad_channels, kwargs...)
#      returning (channels, channels[, epochs][, frequencies]) or, with `two = true`, the
#      two-object method f(obj, obj; ch1, ch2, exclude_bad_channels, kwargs...) returning
#      (channel pairs, frequencies[, time points]) for the pairs ch1[k] - ch2[k]
#   field: field of the result with the values
#   layout: the channel pairs stored:
#     :sym: symmetric measures, pairs i < j
#     :anti: antisymmetric measures (value of j - i = -value of i - j), pairs i < j
#     :dir: directed measures, pairs i ≠ j
#     :cfc: cross-frequency coupling, all pairs i, j (the diagonal is the coupling within
#           each channel)
#     :lag: lagged measures (value of j - i at lag τ = value of i - j at lag -τ), pairs
#           i < j with all lags
#     :chan: measures of single channels (autocorrelation), "pairs" i, i
#   epochs: the result has an epoch dimension (the last one), averaged
#   freq, time: fields of the frequencies and time points (`nothing`: none)
#   lag: the time points are lags (seconds), the recordings may have different epoch
#        times
const _FC_ENTRY = @NamedTuple{
    kind::Symbol,
    f::Function,
    field::Symbol,
    layout::Symbol,
    two::Bool,
    epochs::Bool,
    freq::Union{Nothing, Symbol},
    time::Union{Nothing, Symbol},
    lag::Bool,
}
_fc_entry(
    f::Function,
    field::Symbol,
    layout::Symbol;
    two::Bool = false,
    epochs::Bool = true,
    freq::Union{Nothing, Symbol} = nothing,
    time::Union{Nothing, Symbol} = nothing,
    lag::Bool = false,
    kind::Symbol = :fc,
)::_FC_ENTRY = (; kind, f, field, layout, two, epochs, freq, time, lag)

const _STUDY_FC = Dict{Symbol, _FC_ENTRY}(
    :plv => _fc_entry(plv, :pv, :sym),
    :pli => _fc_entry(pli, :pv, :sym),
    :wpli => _fc_entry(wpli, :pv, :sym),
    :iplv => _fc_entry(iplv, :ipl, :sym),
    :ispc => _fc_entry(ispc, :ispcv, :sym),
    :psa => _fc_entry(psa, :ps, :sym),
    :aecor => _fc_entry(aecor, :aec, :sym),
    :corm => _fc_entry(corm, :cor, :sym; kind = :cor),
    :cosim => _fc_entry(cosim, :cs, :sym),
    :mutual_information => _fc_entry(mutual_information, :mi, :sym),
    :coherence =>
        _fc_entry(coherence, :msc, :sym; two = true, epochs = false, freq = :f),
    :imcoh =>
        _fc_entry(coherence, :imcoh, :anti; two = true, epochs = false, freq = :f),
    :wcoherence => _fc_entry(
        wcoherence,
        :msc,
        :sym;
        two = true,
        epochs = false,
        freq = :f,
        time = :t,
    ),
    :psi => _fc_entry(psi, :psi, :anti),
    :dpli => _fc_entry(dpli, :pv, :dir),
    :escor => _fc_entry(escor, :esc, :dir),
    :granger => _fc_entry(granger, :gc, :dir; epochs = false),
    :granger_spectral =>
        _fc_entry(granger_spectral, :gc, :dir; epochs = false, freq = :frq),
    :transfer_entropy => _fc_entry(transfer_entropy, :te, :dir; epochs = false),
    :corr => _fc_entry(corr, :cor, :sym; kind = :cor),
    :covm => _fc_entry(covm, :cov, :sym; kind = :cor),
    :xcor =>
        _fc_entry(xcor, :xc, :lag; two = true, time = :lags, lag = true, kind = :cor),
    :xcov =>
        _fc_entry(xcov, :xc, :lag; two = true, time = :lags, lag = true, kind = :cor),
    :acor => _fc_entry(acor, :autocor, :chan; time = :lags, lag = true, kind = :cor),
    :acov => _fc_entry(acov, :autocov, :chan; time = :lags, lag = true, kind = :cor),
    :aac => _fc_entry(aac, :aacv, :cfc),
    :ppc => _fc_entry(ppc, :ppcv, :cfc),
    :pac => _fc_entry(pac, :pacv, :cfc),
)

# channel pairs (pair × 2: channel numbers) of n channels for the pair layout
function _fc_pairs(n::Int64, layout::Symbol)::Matrix{Int64}
    p = if layout in (:sym, :anti, :lag)
        [(i, j) for i = 1:n for j = (i + 1):n]
    elseif layout === :chan
        [(i, i) for i = 1:n]
    elseif layout === :dir
        [(i, j) for i = 1:n for j = 1:n if i != j]
    else
        [(i, j) for i = 1:n for j = 1:n]
    end
    return isempty(p) ? zeros(Int64, 0, 2) : [first.(p) last.(p)]
end

# labels of the channel pairs ("Fp1 – Fp2"; channel labels may contain "-", e.g. "Fp1-F3")
# (measures of single channels: the channel labels)
_fc_pair_labels(
    lbl::AbstractVector{<:AbstractString},
    pairs::AbstractMatrix{<:Integer},
    layout::Symbol,
) =
    layout === :chan ? [lbl[pairs[k, 1]] for k in axes(pairs, 1)] :
    [lbl[pairs[k, 1]] * " – " * lbl[pairs[k, 2]] for k in axes(pairs, 1)]

"""
    pair_adjacency(pairs)

Adjacency of channel pairs (connections): two pairs are adjacent if they share a channel. Used as `ch_adj` of the cluster-based permutation test of functional connectivity (`study_stats()` of an `:fc` or `:cor` measure, `mass_perm()`): a cluster is then a connected set of connections (network-based statistic, Zalesky et al. 2010).

# Arguments

- `pairs::AbstractMatrix{<:Integer}`: channel pairs, shape (pair, 2), e.g. `pairs` of an `:fc` or `:cor` measure or of `study_stats()`

# Returns

- `BitMatrix`: pair × pair adjacency (the diagonal is `false`)

# See also

`fc_matrix()`, `channel_adjacency()`, `mass_perm()`

# References

1. Zalesky, A., Fornito, A., & Bullmore, E. T. (2010). Network-based statistic: identifying differences in brain networks. NeuroImage, 53(4), 1197-1207.
"""
function pair_adjacency(pairs::AbstractMatrix{<:Integer})::BitMatrix
    size(pairs, 2) == 2 || throw(ArgumentError("pairs must be a (pair, 2) matrix."))
    n = size(pairs, 1)
    adj = falses(n, n)
    @inbounds for a = 1:n, b = 1:n
        a == b && continue
        adj[a, b] = !isdisjoint((pairs[a, 1], pairs[a, 2]), (pairs[b, 1], pairs[b, 2]))
    end
    return adj
end

"""
    fc_matrix(x, pairs, n; <keyword arguments>)

Channel × channel matrix of the values of channel pairs (connections), e.g. for `plot_matrix()`.

# Arguments

- `x::AbstractVector`: values of the pairs
- `pairs::AbstractMatrix{<:Integer}`: channel pairs, shape (pair, 2)
- `n::Int64`: number of channels
- `symmetric::Bool=true`: if `true`, the value of the pair (i, j) is also put at (j, i)
- `antisymmetric::Bool=false`: if `true`, the negative value of the pair (i, j) is put at (j, i)

# Returns

- `Matrix{Float64}`: channel × channel matrix; `NaN` where there is no pair

# See also

`pair_adjacency()`, `plot_connectivity_circle()`, `study_stats()`
"""
function fc_matrix(
    x::AbstractVector,
    pairs::AbstractMatrix{<:Integer},
    n::Int64;
    symmetric::Bool = true,
    antisymmetric::Bool = false,
)::Matrix{Float64}
    length(x) == size(pairs, 1) ||
        throw(ArgumentError("Length of x must be equal to the number of pairs."))
    size(pairs, 2) == 2 || throw(ArgumentError("pairs must be a (pair, 2) matrix."))
    all(p -> 1 <= p <= n, pairs) || throw(ArgumentError("pairs must be in 1:$n."))
    symmetric && antisymmetric &&
        throw(ArgumentError("symmetric and antisymmetric must not both be true."))
    M = fill(NaN, n, n)
    for k in eachindex(x)
        i, j = pairs[k, 1], pairs[k, 2]
        M[i, j] = x[k]
        symmetric && (M[j, i] = x[k])
        antisymmetric && (M[j, i] = -x[k])
    end
    return M
end

"""
    fc_matrix(r; <keyword arguments>)

Channel × channel matrix of a result for a functional connectivity (`:fc`) or correlation (`:cor`) measure (see `study_measure!()`), e.g. for `plot_matrix()`. For measures with frequencies (and time points), the values are averaged over the frequency band `flim` (and the time window `tlim`); for `value = :mask`, a pair is `true` if any of its points is significant.

# Arguments

- `r::NamedTuple`: result of `study_stats()` or `study_averages()` for an `:fc` or `:cor` measure
- `value::Symbol=:stat`: values: `:stat`, `:p`, `:p_adj`, `:mask`, `:d`, `:g` or `:eta2` (effect size, see `effect_size()`), `:r` or `:slope` (covariates; `study_stats()`) or `:data`, `:sd` (`study_averages()`)
- `level::Int64=1`: level (row of `r.levels`, `study_averages()`)
- `flim::Union{Nothing, Tuple{Real, Real}}=nothing`: frequency band in Hz; `nothing`: all frequencies
- `tlim::Union{Nothing, Tuple{Real, Real}}=nothing`: time window in seconds; `nothing`: all time points

# Returns

- `Matrix{Float64}`: channel × channel matrix (channels: `r.channels`); symmetric for symmetric measures, antisymmetric for antisymmetric measures (`:imcoh`, `:psi`), for lagged measures (`:xcor`, `:xcov`) `[j, i]` is the value of i – j at the lags `-tlim`, otherwise `[i, j]` is the pair i – j; `NaN` where there is no pair

# See also

`pair_adjacency()`, `plot_connectivity_circle()`, `study_stats()`
"""
function fc_matrix(
    r::NamedTuple;
    value::Symbol = :stat,
    level::Int64 = 1,
    flim::Union{Nothing, Tuple{Real, Real}} = nothing,
    tlim::Union{Nothing, Tuple{Real, Real}} = nothing,
)::Matrix{Float64}
    (haskey(r, :kind) && r.kind in _STUDY_PAIR_KINDS && haskey(r, :pairs)) || throw(
        ArgumentError(
            "r must be a result of study_stats() or study_averages() for an :fc or :cor measure.",
        ),
    )
    es = haskey(_ES_NAMES, value) && haskey(r, :stat)
    es || haskey(r, value) || throw(ArgumentError("r has no field $value."))
    r.layout === :chan &&
        throw(ArgumentError("fc_matrix() is not used for measures of single channels."))
    x = es ? _es_points(r, value) : getproperty(r, value)
    if haskey(r, :levels) && value in (:data, :sd)
        1 <= level <= size(x, 1) ||
            throw(ArgumentError("level must be in 1:$(size(x, 1))."))
        x = selectdim(x, 1, level)
    end
    # points of the pair: frequencies (dimension 2) and time points (dimension 3)
    function _sel(v, lim, n, name)
        (isempty(v) || isnothing(lim)) && return trues(n)
        lim[1] <= lim[2] || throw(ArgumentError("$name[1] must be ≤ $name[2]."))
        s = (v .>= lim[1]) .& (v .<= lim[2])
        any(s) || throw(ArgumentError("$name contains no points of the measure."))
        return s
    end
    isempty(r.f) && !isnothing(flim) &&
        throw(ArgumentError("flim is not used: the measure has no frequencies."))
    isempty(r.t) && !isnothing(tlim) &&
        throw(ArgumentError("tlim is not used: the measure has no time points."))
    # selected points of a pair (the dimensions after the pair: frequencies, time points)
    function _mask(tl)
        msk = if !isempty(r.f) && !isempty(r.t)
            _sel(r.f, flim, length(r.f), "flim") .&
            reshape(_sel(r.t, tl, length(r.t), "tlim"), 1, :)
        elseif !isempty(r.f)
            _sel(r.f, flim, length(r.f), "flim")
        elseif !isempty(r.t)
            _sel(r.t, tl, length(r.t), "tlim")
        else
            trues(1)
        end
        size(msk) == size(x)[2:end] ||
            throw(
                ArgumentError("Values do not match the frequencies and time points of r."),
            )
        return msk
    end
    # (local names differ from those of fc_matrix(): a closure shares the variables of the
    # enclosing function)
    function _reduce(sel)
        red = zeros(size(x, 1))
        for k in axes(x, 1)
            pts = selectdim(x, 1, k)[sel]
            red[k] = if value === :mask
                any(pts)
            else
                q = Base.filter(!isnan, Float64.(pts))
                isempty(q) ? NaN : mean(q)
            end
        end
        return red
    end
    vals = _reduce(_mask(tlim))
    if r.layout === :lag
        r.t ≈ -reverse(r.t) || throw(
            ArgumentError(
                "fc_matrix() of lagged measures needs negative and positive lags (study_stats() without tlim and windows, or symmetric around 0).",
            ),
        )
        # [j, i]: the value of i - j at the lags -tlim
        vals_m = _reduce(_mask(isnothing(tlim) ? nothing : (-tlim[2], -tlim[1])))
        out = fc_matrix(vals, r.pairs, length(r.channels); symmetric = false)
        for k in axes(r.pairs, 1)
            out[r.pairs[k, 2], r.pairs[k, 1]] = vals_m[k]
        end
        return out
    end
    return fc_matrix(vals, r.pairs, length(r.channels);
        symmetric = r.layout === :sym, antisymmetric = r.layout === :anti)
end

# FC or correlation measure of one recording and condition (see _STUDY_FC): values of the pairs, shape
# (pair, 1), (pair, frequency) or (pair, frequency, time point), averaged over the epochs;
# frequencies and time points
function _study_fc(
    obj::NA.NEURO,
    chi::Vector{Int64},
    fun::Symbol,
    pairs::AbstractMatrix{<:Integer};
    kwargs...,
)::@NamedTuple{x::Array{Float64}, f::Vector{Float64}, t::Vector{Float64}}
    e = _STUDY_FC[fun]
    lbl = labels(obj)[chi]
    np = size(pairs, 1)
    if e.two
        r = e.f(obj, obj; ch1 = lbl[pairs[:, 1]], ch2 = lbl[pairs[:, 2]],
            exclude_bad_channels = false, kwargs...)
        A = getproperty(r, e.field)
        size(A, 1) == np || throw(
            ArgumentError("$fun() returned $(size(A, 1)) values for $np channel pairs."),
        )
        e.epochs && (A = dropdims(mean(A; dims = ndims(A)); dims = ndims(A)))
        x = collect(Float64, A)
    elseif e.layout === :chan
        r = e.f(obj; ch = lbl, exclude_bad_channels = false, kwargs...)
        A = getproperty(r, e.field)
        size(A, 1) == length(chi) || throw(
            ArgumentError(
                "$fun() returned $(size(A, 1)) values for $(length(chi)) channels.",
            ),
        )
        e.epochs && (A = dropdims(mean(A; dims = ndims(A)); dims = ndims(A)))
        x = collect(Float64, A)
    else
        r = e.f(obj; ch = lbl, exclude_bad_channels = false, kwargs...)
        A = getproperty(r, e.field)
        size(A, 1) == size(A, 2) == length(chi) || throw(
            ArgumentError(
                "$fun() returned $(size(A, 1)) × $(size(A, 2)) values for $(length(chi)) channels.",
            ),
        )
        e.epochs && (A = dropdims(mean(A; dims = 3); dims = 3))
        rest = size(A)[3:end]
        x = zeros(np, rest...)
        for k = 1:np
            selectdim(x, 1, k) .=
                A[pairs[k, 1], pairs[k, 2], ntuple(_ -> Colon(), length(rest))...]
        end
    end
    ndims(x) == 1 && (x = reshape(x, :, 1))
    f = isnothing(e.freq) ? Float64[] : collect(Float64, getproperty(r, e.freq))
    t = isnothing(e.time) ? Float64[] : collect(Float64, getproperty(r, e.time))
    # autocorrelation is symmetric in the lag: lags ≥ 0
    if e.layout === :chan && !isempty(t)
        keep = t .>= -sqrt(eps())
        x = x[:, keep]
        t = t[keep]
    end
    size(x)[2:end] ==
    (isempty(f) && isempty(t) ? (1,) : Tuple(length(v) for v in (f, t) if !isempty(v))) ||
        throw(
            ArgumentError(
                "$fun() returned values that do not match its frequencies and time points.",
            ),
        )
    return (; x, f, t)
end
