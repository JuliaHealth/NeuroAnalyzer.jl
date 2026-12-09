export pair_adjacency
export fc_matrix

# functional connectivity measures of studies (study_measure!(study, :fc; fc)):
#   f: the function; single-object method f(obj; ch, exclude_bad_channels, kwargs...)
#      returning (channels, channels[, epochs][, frequencies]) or, with `two = true`, the
#      two-object method f(obj, obj; ch1, ch2, exclude_bad_channels, kwargs...) returning
#      (channel pairs, frequencies[, time points]) for the pairs ch1[k] - ch2[k]
#   field: field of a named tuple result (`nothing`: the result itself)
#   layout: the channel pairs stored:
#     :sym: symmetric measures, pairs i < j
#     :anti: antisymmetric measures (value of j - i = -value of i - j), pairs i < j
#     :dir: directed measures, pairs i ≠ j
#     :cfc: cross-frequency coupling, all pairs i, j (the diagonal is the coupling within
#           each channel)
#   epochs: the result has an epoch dimension (3), averaged
#   freq, time: fields of the frequencies and time points (`nothing`: none)
#   elem: element of tuple values (`nothing`: not tuples)
const _FC_ENTRY = @NamedTuple{
    f::Function,
    field::Union{Nothing, Symbol},
    layout::Symbol,
    two::Bool,
    epochs::Bool,
    freq::Union{Nothing, Symbol},
    time::Union{Nothing, Symbol},
    elem::Union{Nothing, Int64},
}
_fc_entry(
    f::Function,
    field::Union{Nothing, Symbol},
    layout::Symbol;
    two::Bool = false,
    epochs::Bool = true,
    freq::Union{Nothing, Symbol} = nothing,
    time::Union{Nothing, Symbol} = nothing,
    elem::Union{Nothing, Int64} = nothing,
)::_FC_ENTRY = (; f, field, layout, two, epochs, freq, time, elem)

const _STUDY_FC = Dict{Symbol, _FC_ENTRY}(
    :plv => _fc_entry(plv, nothing, :sym),
    :pli => _fc_entry(pli, nothing, :sym),
    :wpli => _fc_entry(wpli, nothing, :sym),
    :iplv => _fc_entry(iplv, nothing, :sym),
    :ispc => _fc_entry(ispc, :ispcv, :sym),
    :psa => _fc_entry(psa, nothing, :sym),
    :aecor => _fc_entry(aecor, nothing, :sym),
    :corm => _fc_entry(corm, nothing, :sym),
    :cosim => _fc_entry(cosim, nothing, :sym),
    :mutual_information => _fc_entry(mutual_information, nothing, :sym),
    :coherence => _fc_entry(coherence, :msc, :sym; two = true, epochs = false, freq = :f),
    :imcoh => _fc_entry(coherence, :imcoh, :anti; two = true, epochs = false, freq = :f),
    :wcoherence => _fc_entry(
        wcoherence,
        :msc,
        :sym;
        two = true,
        epochs = false,
        freq = :f,
        time = :t,
    ),
    :psi => _fc_entry(psi, nothing, :anti; elem = 1),
    :dpli => _fc_entry(dpli, nothing, :dir),
    :escor => _fc_entry(escor, nothing, :dir),
    :granger => _fc_entry(granger, :gc, :dir; epochs = false),
    :granger_spectral => _fc_entry(granger_spectral, :gc, :dir; epochs = false, freq = :frq),
    :aac => _fc_entry(aac, nothing, :cfc),
    :ppc => _fc_entry(ppc, :ppcv, :cfc),
    :pac => _fc_entry(pac, :pacv, :cfc),
)

# channel pairs (pair × 2: channel numbers) of n channels for the pair layout
function _fc_pairs(n::Int64, layout::Symbol)::Matrix{Int64}
    p = if layout in (:sym, :anti)
        [(i, j) for i = 1:n for j = (i + 1):n]
    elseif layout === :dir
        [(i, j) for i = 1:n for j = 1:n if i != j]
    else
        [(i, j) for i = 1:n for j = 1:n]
    end
    return isempty(p) ? zeros(Int64, 0, 2) : [first.(p) last.(p)]
end

# labels of the channel pairs ("Fp1 – Fp2"; channel labels may contain "-", e.g. "Fp1-avg")
_fc_pair_labels(lbl::AbstractVector{<:AbstractString}, pairs::AbstractMatrix{<:Integer}) =
    [lbl[pairs[k, 1]] * " – " * lbl[pairs[k, 2]] for k in axes(pairs, 1)]

"""
    pair_adjacency(pairs)

Adjacency of channel pairs (connections): two pairs are adjacent if they share a channel. Used as `ch_adj` of the cluster-based permutation test of functional connectivity (`study_stats()` of an `:fc` measure, `cluster_perm()`): a cluster is then a connected set of connections (network-based statistic, Zalesky et al. 2010).

# Arguments

- `pairs::AbstractMatrix{<:Integer}`: channel pairs, shape (pair, 2), e.g. `pairs` of an `:fc` measure or of `study_stats()`

# Returns

- `BitMatrix`: pair × pair adjacency (the diagonal is `false`)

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

Channel × channel matrix of a result for a functional connectivity measure (`:fc`, see `study_measure!()`), e.g. for `plot_matrix()`. For measures with frequencies (and time points), the values are averaged over the frequency band `flim` (and the time window `tlim`); for `value = :mask`, a pair is `true` if any of its points is significant.

# Arguments

- `r::NamedTuple`: result of `study_stats()` or `study_average()` for an `:fc` measure
- `value::Symbol=:stat`: values: `:stat`, `:p`, `:p_adj`, `:mask` (`study_stats()`) or `:data`, `:sd` (`study_average()`)
- `level::Int64=1`: level (row of `r.levels`, `study_average()`)
- `flim::Union{Nothing, Tuple{Real, Real}}=nothing`: frequency band in Hz; `nothing`: all frequencies
- `tlim::Union{Nothing, Tuple{Real, Real}}=nothing`: time window in seconds; `nothing`: all time points

# Returns

- `Matrix{Float64}`: channel × channel matrix (channels: `r.channels`); symmetric for symmetric measures, antisymmetric for antisymmetric measures (`:imcoh`, `:psi`), otherwise `[i, j]` is the pair i – j; `NaN` where there is no pair
"""
function fc_matrix(
    r::NamedTuple;
    value::Symbol = :stat,
    level::Int64 = 1,
    flim::Union{Nothing, Tuple{Real, Real}} = nothing,
    tlim::Union{Nothing, Tuple{Real, Real}} = nothing,
)::Matrix{Float64}
    (haskey(r, :kind) && r.kind === :fc && haskey(r, :pairs)) || throw(
        ArgumentError(
            "r must be a result of study_stats() or study_average() for an :fc measure.",
        ),
    )
    haskey(r, value) || throw(ArgumentError("r has no field $value."))
    x = getfield(r, value)
    if haskey(r, :levels) && value in (:data, :sd)
        1 <= level <= size(x, 1) || throw(ArgumentError("level must be in 1:$(size(x, 1))."))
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
    fs = _sel(r.f, flim, size(x, 2), "flim")
    ts = ndims(x) >= 3 ? _sel(r.t, tlim, size(x, 3), "tlim") : trues(1)
    v = zeros(size(x, 1))
    for k in axes(x, 1)
        p = ndims(x) >= 3 ? vec(x[k, fs, ts]) : vec(x[k, fs])
        v[k] = if value === :mask
            any(p)
        else
            q = Base.filter(!isnan, Float64.(p))
            isempty(q) ? NaN : mean(q)
        end
    end
    return fc_matrix(v, r.pairs, length(r.channels);
        symmetric = r.layout === :sym, antisymmetric = r.layout === :anti)
end

# FC measure of one recording and condition (see _STUDY_FC): values of the pairs, shape
# (pair, 1), (pair, frequency) or (pair, frequency, time point), averaged over the epochs;
# frequencies and time points
function _study_fc(
    obj::NeuroAnalyzer.NEURO,
    chi::Vector{Int64},
    fc::Symbol,
    pairs::AbstractMatrix{<:Integer};
    kwargs...,
)::@NamedTuple{x::Array{Float64}, f::Vector{Float64}, t::Vector{Float64}}
    e = _STUDY_FC[fc]
    lbl = labels(obj)[chi]
    np = size(pairs, 1)
    if e.two
        r = e.f(obj, obj; ch1 = lbl[pairs[:, 1]], ch2 = lbl[pairs[:, 2]],
            exclude_bad_channels = false, kwargs...)
        A = isnothing(e.field) ? r : getfield(r, e.field)
        size(A, 1) == np || throw(
            ArgumentError("$fc() returned $(size(A, 1)) values for $np channel pairs."),
        )
        x = collect(Float64, A)
    else
        r = e.f(obj; ch = lbl, exclude_bad_channels = false, kwargs...)
        A = isnothing(e.field) ? r : getfield(r, e.field)
        isnothing(e.elem) || (A = getindex.(A, e.elem))
        size(A, 1) == size(A, 2) == length(chi) || throw(
            ArgumentError(
                "$fc() returned $(size(A, 1)) × $(size(A, 2)) values for $(length(chi)) channels.",
            ),
        )
        e.epochs && (A = dropdims(mean(A; dims = 3); dims = 3))
        rest = size(A)[3:end]
        x = zeros(np, rest...)
        for k = 1:np
            selectdim(x, 1, k) .= A[pairs[k, 1], pairs[k, 2], ntuple(_ -> Colon(), length(rest))...]
        end
    end
    ndims(x) == 1 && (x = reshape(x, :, 1))
    f = isnothing(e.freq) ? Float64[] : collect(Float64, getfield(r, e.freq))
    t = isnothing(e.time) ? Float64[] : collect(Float64, getfield(r, e.time))
    isnothing(e.freq) && size(x)[2:end] != (1,) &&
        throw(ArgumentError("$fc() returned more than one value per channel pair."))
    return (; x, f, t)
end
