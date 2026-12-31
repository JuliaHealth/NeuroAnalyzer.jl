export normalize
export normalize!

# methods of normalize()
const _NORMALIZE_METHODS = [
    :zscore,
    :minmax,
    :log,
    :log10,
    :neglog,
    :neglog10,
    :neg,
    :pos,
    :perc,
    :gauss,
    :invroot,
    :n,
    :softmax,
    :sigmoid,
    :mad,
    :rank,
    :fisher,
    :none,
]

"""
    normalize(s, method; <keyword arguments>)

Normalize a signal vector or array.

# Arguments

- `s::AbstractArray`: signal vector or array of ≤ 3 dimensions, shape (channels, samples, epochs)
- `method::Symbol`: normalization method:
    - `:zscore`: by z-score
    - `:minmax`: in [-n, +n]
    - `:log`: using log-transformation
    - `:log10`: using log10-transformation
    - `:neglog`: using -log-transformation
    - `:neglog10`: using -log10-transformation
    - `:neg`: in [-∞, 0]
    - `:pos`: in [0, +∞]
    - `:perc`: in percentages
    - `:gauss`: to Gaussian
    - `:invroot`: to inverse root: 1/sqrt(x)
    - `:n`: in [0, n], default is [0, 1]
    - `:softmax`: using softmax function: exp(x_i) / sum(exp(x))
    - `:sigmoid`: using sigmoid function: 1 /  1 + exp(-x_i)
    - `:mad`: by MAD
    - `:rank`: using tiedranks
    - `:fisher`: Fisher z-transform of the signal scaled to [-1, +1]
    - `:none`: no normalization
- `n::Real=1`: scaling parameter used by `:minmax`, `:n`
- `bych::Bool=false`: if `true`, normalize each channel (of each epoch) separately; not used for vectors

# Returns

- `AbstractArray`: normalized signal, same shape as `s`

# Notes

- The method must be given: `normalize(s)` is the function of the `LinearAlgebra` standard library, which scales a vector to unit length.

# See also

`standardize()`, `normpower()`

# Examples

```julia
normalize([1, 2, 3, 4], :minmax)          # [-1, 1]
normalize([1, 2, 3, 4], :minmax; n = 5)   # [-5, 5]
normalize(eeg.data, :zscore; bych = true)
```
"""
function normalize(
    s::AbstractArray,
    method::Symbol;
    n::Real = 1,
    bych::Bool = false,
)::AbstractArray
    _check_var(method, _NORMALIZE_METHODS, "method")
    # vectors: one channel
    kw = s isa AbstractVector ? (;) : (; bych)

    method === :zscore && return _normalize_zscore(s; kw...)
    method === :minmax && return _normalize_minmax(s, n; kw...)
    method === :log && return _normalize_log(s; kw...)
    method === :log10 && return _normalize_log10(s; kw...)
    method === :neglog && return _normalize_neglog(s; kw...)
    method === :neglog10 && return _normalize_neglog10(s; kw...)
    method === :neg && return _normalize_neg(s; kw...)
    method === :pos && return _normalize_pos(s; kw...)
    method === :perc && return _normalize_perc(s; kw...)
    method === :gauss && return _normalize_gauss(s; kw...)
    method === :invroot && return _normalize_invroot(s; kw...)
    method === :n && return _normalize_n(s, n; kw...)
    method === :softmax && return _normalize_softmax(s; kw...)
    method === :sigmoid && return _normalize_sigmoid(s; kw...)
    method === :mad && return _normalize_mad(s; kw...)
    method === :rank && return _normalize_rank(s; kw...)
    method === :fisher && return _normalize_fisher(s; kw...)
    # :none
    return s
end

"""
    normalize(obj; <keyword arguments>)

Normalize selected channels of a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `method::Symbol`: normalization method:
    - `:zscore`: by z-score
    - `:minmax`: in [-n, +n]
    - `:log`: using log-transformation
    - `:log10`: using log10-transformation
    - `:neglog`: using -log-transformation
    - `:neglog10`: using -log10-transformation
    - `:neg`: in [-∞, 0]
    - `:pos`: in [0, +∞]
    - `:perc`: in percentages
    - `:gauss`: to Gaussian
    - `:invroot`: to inverse root: 1/sqrt(x)
    - `:n`: in [0, n], default is [0, 1]
    - `:softmax`: using softmax function: exp(x_i) / sum(exp(x))
    - `:sigmoid`: using sigmoid function: 1 /  1 + exp(-x_i)
    - `:mad`: by MAD
    - `:rank`: using tiedranks
    - `:fisher`: Fisher z-transform of the signal scaled to [-1, +1]
    - `:none`
- `bych::Bool=false`: if `true`, normalize each channel separately
- `n::Real=1`: scaling parameter used by `:minmax`, `:n`

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# See also

`standardize()`, `normpower()`

# Examples

```julia
eeg = normalize(eeg; ch = "eeg", method = :zscore)
# each channel separately, in [-1, 1]
eeg = normalize(eeg; ch = "eeg", method = :minmax, bych = true)
```
"""
function normalize(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    method::Symbol,
    bych::Bool = false,
    n::Real = 1,
)::NA.NEURO
    obj_new = deepcopy(obj)
    normalize!(obj_new; ch = ch, method = method, bych = bych, n = n)

    return obj_new
end

"""
    normalize!(obj; <keyword arguments>)

Normalize selected channels of a NEURO object in-place.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `method::Symbol`: normalization method:
    - `:zscore`: by z-score
    - `:minmax`: in [-n, +n]
    - `:log`: using log-transformation
    - `:log10`: using log10-transformation
    - `:neglog`: using -log-transformation
    - `:neglog10`: using -log10-transformation
    - `:neg`: in [-∞, 0]
    - `:pos`: in [0, +∞]
    - `:perc`: in percentages
    - `:gauss`: to Gaussian
    - `:invroot`: to inverse root: 1/sqrt(x)
    - `:n`: in [0, n], default is [0, 1]
    - `:softmax`: using softmax function: exp(x_i) / sum(exp(x))
    - `:sigmoid`: using sigmoid function: 1 /  1 + exp(-x_i)
    - `:mad`: by MAD
    - `:rank`: using tiedranks
    - `:fisher`: Fisher z-transform of the signal scaled to [-1, +1]
    - `:none`
- `bych::Bool=false`: if `true`, normalize each channel separately
- `n::Real=1`: scaling parameter used by `:minmax`, `:n`

# Returns

- `Nothing`

# See also

`standardize()`, `normpower()`

# Examples

```julia
normalize!(eeg; ch = "eeg", method = :zscore)
# each channel separately, in [-1, 1]
normalize!(eeg; ch = "eeg", method = :minmax, bych = true)
```
"""
function normalize!(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    method::Symbol,
    bych::Bool = false,
    n::Real = 1,
)::Nothing
    # resolve channel names to integer indices
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    ch_n = length(ch)
    ep_n = nepochs(obj)

    if bych
        # normalize each (channel, epoch) slice independently
        @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
            ch_idx, ep_idx = idx[1], idx[2]
            obj.data[ch[ch_idx], :, ep_idx] =
                normalize(@view(obj.data[ch[ch_idx], :, ep_idx]), method; n)
        end
    else
        # normalize the entire selected channel block at once
        obj.data[ch, :, :] = normalize(obj.data[ch, :, :], method; n)
    end

    _history!(obj, "normalize", (; ch, method, n, bych))

    return nothing
end

# ------------------------------------------------------------------ #
# individual normalization methods                                   #
# ------------------------------------------------------------------ #

"""
    _normalize_zscore(s)

Normalize by z-score: `(x − x̄) / σ`. If `σ = 0`, subtracts the mean only.

# Arguments

- `s::AbstractVector`: signal vector

# Returns

- `AbstractVector`: normalized signal, same shape as `s`

# See also

`_normalize_fisher()`, `_normalize_gauss()`, `_normalize_rank()`, `normalize()`, `_normalize_mad()`
"""
function _normalize_zscore(s::AbstractVector)::AbstractVector
    m = mean(s)
    sd = std(s)
    if sd != 0
        return @. (s - m) / sd
    else
        _warn("STD is 0; values normalized to (x − x̄).")
        return @. (s - m)
    end
end

"""
    _normalize_zscore(s; <keyword arguments>)

Normalize by z-score across the whole array, or per channel when `bych=true`.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `bych::Bool=false`: if true, normalize each channel separately

# Returns

- `AbstractArray`: normalized signal, same shape as `s`

# See also

`_normalize_fisher()`, `_normalize_gauss()`, `_normalize_rank()`, `normalize()`, `_normalize_mad()`
"""
function _normalize_zscore(s::AbstractArray; bych::Bool = false)::AbstractArray
    # validate
    ndims(s) <= 3 ||
        throw(ArgumentError("normalize() only works for arrays of ≤ 3 dimensions."))

    if !bych
        m = mean(s)
        sd = std(s)
        if sd != 0
            return @. (s - m) / sd
        else
            _warn("STD is 0; values normalized to (x − x̄).")
            return @. (s - m)
        end
    else
        sn = zeros(size(s))
        if ndims(s) == 2
            for idx in axes(s, 1)
                sn[idx, :] = _normalize_zscore(@view(s[idx, :]))
            end
        else
            for ep in axes(s, 3), ch in axes(s, 1)
                sn[ch, :, ep] = _normalize_zscore(@view(s[ch, :, ep]))
            end
        end
        return sn
    end
end

"""
    _normalize_minmax(s, n)

Normalize in [-n, +n]. Constant signals are mapped to `+n`.

# Arguments

- `s::AbstractVector`: signal vector
- `n::Real=1`: scaling parameter

# Returns

- `AbstractVector`: normalized signal, same shape as `s`

# See also

`_normalize_n()`, `_normalize_perc()`, `normalize()`

# Examples

```julia
_normalize_minmax([1, 2, 3, 4])      # [-1, 1]
_normalize_minmax([1, 2, 3, 4], 5)   # [-5, 5]
```
"""
function _normalize_minmax(s::AbstractVector, n::Real = 1)::AbstractVector
    # replace negative zero to avoid unexpected behavior with extrema
    s = replace(s, -0.0 => 0.0)

    if length(unique(s)) == 1
        return ones(length(s)) .* n
    end
    mi, mx = extrema(s)

    return @. ((2 * (s - mi) / (mx - mi)) - 1) * n
end

"""
    _normalize_minmax(s, n; <keyword arguments>)

Normalize to `[−n, +n]` across the array, or per channel when `bych=true`. Constant signals are mapped to `+n`.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `n::Real=1`: scaling parameter
- `bych::Bool=false`: if true, normalize each channel separately

# Returns

- `AbstractArray`: normalized signal, same shape as `s`

# See also

`_normalize_n()`, `_normalize_perc()`, `normalize()`
"""
function _normalize_minmax(s::AbstractArray, n::Real = 1; bych::Bool = false)::AbstractArray
    # replace negative zero to avoid unexpected behavior with extrema
    s = replace(s, -0.0 => 0.0)
    length(unique(s)) == 1 && return ones(size(s)) .* n

    ndims(s) <= 3 ||
        throw(ArgumentError("normalize() only works for arrays of ≤ 3 dimensions."))

    length(unique(s)) == 1 && return ones(size(s)) .* n
    if !bych
        mi, mx = extrema(s)
        return @. ((2 * (s - mi) / (mx - mi)) - 1) * n
    else
        sn = zeros(size(s))
        if ndims(s) == 2
            for idx in axes(s, 1)
                sn[idx, :] = _normalize_minmax(@view(s[idx, :]), n)
            end
        else
            for ep in axes(s, 3), ch in axes(s, 1)
                sn[ch, :, ep] = _normalize_minmax(@view(s[ch, :, ep]), n)
            end
        end
        return sn
    end
end

"""
    _normalize_n(s, n)

Normalize to `[0, n]` (default `[0, 1]`). Constant signals map to `n`.

# Arguments

- `s::AbstractVector`: signal vector
- `n::Real=1`: scaling parameter

# Returns

- `AbstractVector`: normalized signal, same shape as `s`

# See also

`_normalize_minmax()`, `_normalize_perc()`, `normalize()`
"""
function _normalize_n(s::AbstractVector, n::Real = 1)::AbstractVector
    # replace negative zero to avoid unexpected behavior with extrema
    s = replace(s, -0.0 => 0.0)

    if length(unique(s)) == 1
        return ones(length(s)) .* n
    end
    smin, smax = extrema(s)

    return @. n * (s - smin) / (smax - smin)
end

"""
    _normalize_n(s, n; <keyword arguments>)

Normalize to `[0, n]`, or per channel when `bych=true`.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `n::Real=1`
- `bych::Bool=false`: if true, normalize each channel separately

# Returns

- `AbstractArray`: normalized signal, same shape as `s`

# See also

`_normalize_minmax()`, `_normalize_perc()`, `normalize()`
"""
function _normalize_n(s::AbstractArray, n::Real = 1; bych::Bool = false)::AbstractArray
    # validate
    ndims(s) <= 3 ||
        throw(ArgumentError("normalize() only works for arrays of ≤ 3 dimensions."))

    # replace negative zero to avoid unexpected behavior with extrema
    s = replace(s, -0.0 => 0.0)

    if length(unique(s)) == 1
        return ones(size(s)) .* n
    end

    if !bych
        smin, smax = extrema(s)
        return @. n * (s - smin) / (smax - smin)
    else
        sn = zeros(size(s))
        if ndims(s) == 2
            for idx in axes(s, 1)
                sn[idx, :] = _normalize_n(@view(s[idx, :]), n)
            end
        else
            for ep in axes(s, 3), ch in axes(s, 1)
                sn[ch, :, ep] = _normalize_n(@view(s[ch, :, ep]), n)
            end
        end
        return sn
    end
end

"""
    _normalize_log(s)

Log-normalize: `log(1 + x + |min(x)|)`, ensuring the argument is always ≥ 1.

# Arguments

- `s::AbstractVector`: signal vector

# Returns

- `AbstractVector`: normalized signal, same shape as `s`

# See also

`_normalize_invroot()`, `_normalize_log10()`, `normalize()`
"""
function _normalize_log(s::AbstractVector)::AbstractVector
    m = abs(minimum(s))
    sn = @. log(1 + s + m)

    return sn
end

"""
    _normalize_log(s; <keyword arguments>)

Normalize using log-transformation.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `bych::Bool=false`: if true, normalize each channel separately

# Returns

- `AbstractArray`: normalized signal, same shape as `s`

# See also

`_normalize_invroot()`, `_normalize_log10()`, `normalize()`
"""
function _normalize_log(s::AbstractArray; bych::Bool = false)::AbstractArray
    # validate
    ndims(s) <= 3 ||
        throw(ArgumentError("normalize() only works for arrays of ≤ 3 dimensions."))

    if !bych
        m = abs(minimum(s))
        return @. log(1 + s + m)
    else
        sn = zeros(size(s))
        if ndims(s) == 2
            for idx in axes(s, 1)
                sn[idx, :] = _normalize_log(@view(s[idx, :]))
            end
        else
            for ep in axes(s, 3), ch in axes(s, 1)
                sn[ch, :, ep] = _normalize_log(@view(s[ch, :, ep]))
            end
        end
        return sn
    end
end

"""
    _normalize_gauss(s)

Normalize to Gaussian via rank-based inverse normal transform (Van der Waerden): `Φ⁻¹(tiedrank(x) / (n+1))`, Φ⁻¹: standard normal quantile function.

# Arguments

- `s::AbstractVector`: signal vector

# Returns

- `AbstractVector`: normalized signal, same shape as `s`

# See also

`_normalize_fisher()`, `_normalize_rank()`, `_normalize_zscore()`, `normalize()`
"""
function _normalize_gauss(s::AbstractVector)::AbstractVector
    # quantiles of the standard normal distribution at rank / (n + 1)
    return quantile.(Distributions.Normal(), tiedrank(s) ./ (length(s) + 1))
end

"""
    _normalize_gauss(s; <keyword arguments>)

Normalize to Gaussian via rank-based inverse normal transform (Van der Waerden): `Φ⁻¹(tiedrank(x) / (n+1))`, Φ⁻¹: standard normal quantile function.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `bych::Bool=false`: if true, normalize each channel separately

# Returns

- `AbstractArray`: normalized signal, same shape as `s`

# See also

`_normalize_fisher()`, `_normalize_rank()`, `_normalize_zscore()`, `normalize()`
"""
function _normalize_gauss(s::AbstractArray; bych::Bool = false)::AbstractArray
    # validate
    ndims(s) <= 3 ||
        throw(ArgumentError("normalize() only works for arrays of ≤ 3 dimensions."))

    if !bych
        return quantile.(Distributions.Normal(), tiedrank(s) ./ (length(s) + 1))
    else
        sn = zeros(size(s))
        if ndims(s) == 2
            for idx in axes(s, 1)
                sn[idx, :] = _normalize_gauss(@view(s[idx, :]))
            end
        else
            for ep in axes(s, 3), ch in axes(s, 1)
                sn[ch, :, ep] = _normalize_gauss(@view(s[ch, :, ep]))
            end
        end
        return sn
    end
end

"""
    _normalize_log10(s)

Log₁₀-normalize: `log10(x + 1 + |min(x)|)`.

# Arguments

- `s::AbstractVector`: signal vector

# Returns

- `AbstractVector`: normalized signal, same shape as `s`

# See also

`_normalize_invroot()`, `_normalize_log()`, `normalize()`
"""
function _normalize_log10(s::AbstractVector)::AbstractVector
    m = 1 + abs(minimum(s))
    return @. log10(s + m)
end

"""
    _normalize_log10(s; <keyword arguments>)

Log₁₀-normalize: `log10(x + 1 + |min(x)|)`.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `bych::Bool=false`: if true, normalize each channel separately

# Returns

- `AbstractArray`: normalized signal, same shape as `s`

# See also

`_normalize_invroot()`, `_normalize_log()`, `normalize()`
"""
function _normalize_log10(s::AbstractArray; bych::Bool = false)::AbstractArray
    # validate
    ndims(s) <= 3 ||
        throw(ArgumentError("normalize() only works for arrays of ≤ 3 dimensions."))

    if !bych
        m = 1 + abs(minimum(s))
        return @. log10(s + m)
    else
        sn = zeros(size(s))
        if ndims(s) == 2
            for idx in axes(s, 1)
                sn[idx, :] = _normalize_log10(@view(s[idx, :]))
            end
        else
            for ep in axes(s, 3), ch in axes(s, 1)
                sn[ch, :, ep] = _normalize_log10(@view(s[ch, :, ep]))
            end
        end
        return sn
    end
end

"""
    _normalize_neglog(s; <keyword arguments>)

Negative log-normalize: `−log(x)`. `bych` is ignored (element-wise operation).

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `bych::Bool=false`: ignored

# Returns

- `Vector{Float64}`

# See also

`_normalize_neglog10()`, `normalize()`
"""
function _normalize_neglog(s::AbstractArray; bych::Bool = false)::AbstractArray
    return @. -log(s)
end

"""
    _normalize_neglog10(s; <keyword arguments>)

Negative log-normalize: `−log(x)`. `bych` is ignored (element-wise operation).

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `bych::Bool=false`: ignored

# Returns

- `AbstractArray`: normalized signal, same shape as `s`

# See also

`_normalize_neglog()`, `normalize()`
"""
function _normalize_neglog10(s::AbstractArray; bych::Bool = false)::AbstractArray
    return @. -log10(s)
end

"""
    _normalize_neg(s)

Shift signal to `(−∞, 0]` by subtracting the maximum.

# Arguments

- `s::AbstractVector`: signal vector

# Returns

- `AbstractVector`: normalized signal, same shape as `s`

# See also

`_normalize_pos()`, `normalize()`
"""
function _normalize_neg(s::AbstractVector)::AbstractVector
    return s .- maximum(s)
end

"""
    _normalize_neg(s; <keyword arguments>)

Shift signal to `(−∞, 0]` by subtracting the maximum.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `bych::Bool=false`: if true, normalize each channel separately

# Returns

- `AbstractArray`: normalized signal, same shape as `s`

# See also

`_normalize_pos()`, `normalize()`
"""
function _normalize_neg(s::AbstractArray; bych::Bool = false)::AbstractArray
    # validate
    ndims(s) <= 3 ||
        throw(ArgumentError("normalize() only works for arrays of ≤ 3 dimensions."))

    if !bych
        return s .- maximum(s)
    else
        sn = zeros(size(s))
        if ndims(s) == 2
            for idx in axes(s, 1)
                sn[idx, :] = _normalize_neg(@view(s[idx, :]))
            end
        else
            for ep in axes(s, 3), ch in axes(s, 1)
                sn[ch, :, ep] = _normalize_neg(@view(s[ch, :, ep]))
            end
        end
        return sn
    end
end

"""
    _normalize_pos(s)

Shift signal to `[0, +∞)` by adding `|min(x)|`.

# Arguments

- `s::AbstractVector`: signal vector

# Returns

- `AbstractVector`: normalized signal, same shape as `s`

# See also

`_normalize_neg()`, `normalize()`
"""
function _normalize_pos(s::AbstractVector)::AbstractVector
    return s .+ abs(minimum(s))
end

"""
    _normalize_pos(s; <keyword arguments>)

Shift signal to `[0, +∞)` by adding `|min(x)|`.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `bych::Bool=false`: if true, normalize each channel separately

# Returns

- `AbstractArray`: normalized signal, same shape as `s`

# See also

`_normalize_neg()`, `normalize()`
"""
function _normalize_pos(s::AbstractArray; bych::Bool = false)::AbstractArray
    # validate
    ndims(s) <= 3 ||
        throw(ArgumentError("normalize() only works for arrays of ≤ 3 dimensions."))

    if !bych
        return s .+ abs(minimum(s))
    else
        sn = zeros(size(s))
        if ndims(s) == 2
            for idx in axes(s, 1)
                sn[idx, :] = _normalize_pos(@view(s[idx, :]))
            end
        else
            for ep in axes(s, 3), ch in axes(s, 1)
                sn[ch, :, ep] = _normalize_pos(@view(s[ch, :, ep]))
            end
        end
        return sn
    end
end

"""
    _normalize_perc(s)

Normalize to percentages: `(x − min) / (max − min)`. Constant signals produce all-zeros.

# Arguments

- `s::AbstractVector`: signal vector

# Returns

- `AbstractVector`: normalized signal, same shape as `s`

# See also

`_normalize_minmax()`, `_normalize_n()`, `normalize()`
"""
function _normalize_perc(s::AbstractVector)::AbstractVector
    m1 = minimum(s)
    m = maximum(s) - m1
    return m != 0 ? (s .- m1) ./ m : (s .- m1)
end

"""
    _normalize_perc(s; <keyword arguments>)

Normalize to percentages: `(x − min) / (max − min)`. Constant signals produce all-zeros.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `bych::Bool=false`: if true, normalize each channel separately

# Returns

- `AbstractArray`: normalized signal, same shape as `s`

# See also

`_normalize_minmax()`, `_normalize_n()`, `normalize()`
"""
function _normalize_perc(s::AbstractArray; bych::Bool = false)::AbstractArray
    # validate
    ndims(s) <= 3 ||
        throw(ArgumentError("normalize() only works for arrays of ≤ 3 dimensions."))

    if !bych
        m1 = minimum(s)
        m = maximum(s) - m1
        return m != 0 ? (s .- m1) ./ m : (s .- m1)
    else
        sn = zeros(size(s))
        if ndims(s) == 2
            for idx in axes(s, 1)
                sn[idx, :] = _normalize_perc(@view(s[idx, :]))
            end
        else
            for ep in axes(s, 3), ch in axes(s, 1)
                sn[ch, :, ep] = _normalize_perc(@view(s[ch, :, ep]))
            end
        end
        return sn
    end
end

"""
    _normalize_invroot(s)

Inverse-root normalize: `1 / √x`. Exact zeros are replaced with `eps()` to avoid division by zero. A copy of `s` is made to avoid mutating the input.

# Arguments

- `s::AbstractVector`: signal vector

# Returns

- `AbstractVector`: normalized signal, same shape as `s`

# See also

`_normalize_log()`, `_normalize_log10()`, `normalize()`
"""
function _normalize_invroot(s::AbstractVector)::AbstractVector
    sc = copy(s)
    idx = findall(iszero, sc)
    isempty(idx) || (sc[idx] .= eps())

    return 1 ./ sqrt.(sc)
end

"""
    _normalize_invroot(s; <keyword arguments>)

Inverse-root normalize: `1 / √x`. Exact zeros are replaced with `eps()` to avoid division by zero. A copy of `s` is made to avoid mutating the input.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `bych::Bool=false`: if true, normalize each channel separately

# Returns

- `AbstractArray`: normalized signal, same shape as `s`

# See also

`_normalize_log()`, `_normalize_log10()`, `normalize()`
"""
function _normalize_invroot(s::AbstractArray; bych::Bool = false)::AbstractArray
    # validate
    ndims(s) <= 3 ||
        throw(ArgumentError("normalize() only works for arrays of ≤ 3 dimensions."))

    if !bych
        sc = copy(s)
        idx = findall(iszero, sc)
        isempty(idx) || (sc[idx] .= eps())
        return 1 ./ sqrt.(sc)
    else
        sn = zeros(size(s))
        if ndims(s) == 2
            for idx in axes(s, 1)
                sn[idx, :] = _normalize_invroot(@view(s[idx, :]))
            end
        else
            for ep in axes(s, 3), ch in axes(s, 1)
                sn[ch, :, ep] = _normalize_invroot(@view(s[ch, :, ep]))
            end
        end
        return sn
    end
end

"""
    _normalize_softmax(s; <keyword arguments>)

Softmax normalization: `exp(xᵢ) / Σexp(x)`. `bych` is ignored.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `bych::Bool=false`: ignored

# Returns

- `AbstractArray`: normalized signal, same shape as `s`

# See also

`_normalize_sigmoid()`, `normalize()`
"""
function _normalize_softmax(s::AbstractArray; bych::Bool = false)::AbstractArray
    # (subtracting the maximum does not change the result and prevents overflow)
    ex = exp.(s .- maximum(s))
    return ex ./ sum(ex)
end

"""
    _normalize_sigmoid(s; <keyword arguments>)

Sigmoid normalization: `1 / (1 + e^{−xᵢ})`. `bych` is ignored.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `bych::Bool=false`: ignored

# Returns

- `AbstractArray`: normalized signal, same shape as `s`

# See also

`_normalize_softmax()`, `normalize()`
"""
function _normalize_sigmoid(s::AbstractArray; bych::Bool = false)::AbstractArray
    return @. 1 / (1 + exp(-s))
end

"""
    _normalize_mad(s)

Normalize by MAD: `(x − x̃) / (1.4826 × MAD)`. If MAD = 0, subtracts the median only.

The `1.4826` factor is the standard consistency constant for a normal distribution (scales MAD to estimate σ).

# Arguments

- `s::AbstractVector`: signal vector

# Returns

- `AbstractVector`: normalized signal, same shape as `s`

# See also

`_normalize_zscore()`, `normalize()`
"""
function _normalize_mad(s::AbstractVector)::AbstractVector
    m = median(s)
    md = 1.4826 * mad(s; normalize = false)
    if md != 0
        return @. (s - m) / md
    else
        _warn("MAD is 0; values normalized to (x − x̃).")
        return @. (s - m)
    end
end

"""
    _normalize_mad(s; <keyword arguments>)

Normalize by MAD: `(x − x̃) / (1.4826 × MAD)`. If MAD = 0, subtracts the median only.

The `1.4826` factor is the standard consistency constant for a normal distribution (scales MAD to estimate σ).

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `bych::Bool=false`: if true, normalize each channel separately

# Returns

- `AbstractArray`: normalized signal, same shape as `s`

# See also

`_normalize_zscore()`, `normalize()`
"""
function _normalize_mad(s::AbstractArray; bych::Bool = false)::AbstractArray
    # validate
    ndims(s) <= 3 ||
        throw(ArgumentError("normalize() only works for arrays of ≤ 3 dimensions."))

    if !bych
        m = median(s)
        md = 1.4826 * mad(s; normalize = false)
        if md != 0
            return @. (s - m) / md
        else
            _warn("MAD is 0; values normalized to (x − x̃).")
            return @. (s - m)
        end
    else
        sn = zeros(size(s))
        if ndims(s) == 2
            for idx in axes(s, 1)
                sn[idx, :] = _normalize_mad(@view(s[idx, :]))
            end
        else
            for ep in axes(s, 3), ch in axes(s, 1)
                sn[ch, :, ep] = _normalize_mad(@view(s[ch, :, ep]))
            end
        end
        return sn
    end
end

"""
    _normalize_rank(s)

Normalize using tied ranks (result is in `[1, n]`).

# Arguments

- `s::AbstractVector`: signal vector

# Returns

- `AbstractVector`: normalized signal, same shape as `s`

# See also

`_normalize_fisher()`, `_normalize_gauss()`, `_normalize_zscore()`, `normalize()`
"""
function _normalize_rank(s::AbstractVector)::AbstractVector
    sn = tiedrank(s)

    return sn
end

"""
    _normalize_rank(s; <keyword arguments>)

Normalize using tied ranks (result is in `[1, n]`).

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `bych::Bool=false`: if true, normalize each channel separately

# Returns

- `AbstractArray`: normalized signal, same shape as `s`

# See also

`_normalize_fisher()`, `_normalize_gauss()`, `_normalize_zscore()`, `normalize()`
"""
function _normalize_rank(s::AbstractArray; bych::Bool = false)::AbstractArray
    # validate
    ndims(s) <= 3 ||
        throw(ArgumentError("normalize() only works for arrays of ≤ 3 dimensions."))

    if !bych
        return tiedrank(s)
    else
        sn = zeros(size(s))
        if ndims(s) == 2
            for idx in axes(s, 1)
                sn[idx, :] = _normalize_rank(@view(s[idx, :]))
            end
        else
            for ep in axes(s, 3), ch in axes(s, 1)
                sn[ch, :, ep] = _normalize_rank(@view(s[ch, :, ep]))
            end
        end
        return sn
    end
end

"""
    _normalize_fisher(s)

Fisher z-transform normalization. First normalizes to `[−1, +1]` via `_normalize_minmax`, then applies `atanh(x) = 0.5 × ln((1+x)/(1−x))`. Endpoint values ±1 are nudged inward by `eps()` to avoid infinite output.

This is mathematically equivalent to `atanh`, and converts a uniform distribution into a normal distribution.

# Arguments

- `s::AbstractVector`: signal vector

# Returns

- `AbstractVector`: normalized signal, same shape as `s`

# See also

`_normalize_gauss()`, `_normalize_rank()`, `_normalize_zscore()`, `normalize()`
"""
function _normalize_fisher(s::AbstractVector)::AbstractVector
    sn = _normalize_minmax(s)
    # clamp boundary values to avoid atanh(±1) = ±Inf.
    sn[sn .== -1.0] .= -1.0 + eps()
    sn[sn .== 1.0] .= 1.0 - eps()
    # `log(ℯ, x)` = `atanh`.
    return atanh.(sn)
end

"""
    _normalize_fisher(s; <keyword arguments>)

Fisher z-transform normalization. First normalizes to `[−1, +1]` via `_normalize_minmax`, then applies `atanh(x) = 0.5 × ln((1+x)/(1−x))`. Endpoint values ±1 are nudged inward by `eps()` to avoid infinite output.

This is mathematically equivalent to `atanh`, and converts a uniform distribution into a normal distribution.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `bych::Bool=false`: ignored

# Returns

- `AbstractArray`: normalized signal, same shape as `s`

# See also

`_normalize_gauss()`, `_normalize_rank()`, `_normalize_zscore()`, `normalize()`
"""
function _normalize_fisher(s::AbstractArray; bych::Bool = false)::AbstractArray
    sn = _normalize_minmax(s)
    sn[sn .== -1.0] .= -1.0 + eps()
    sn[sn .== 1.0] .= 1.0 - eps()
    # `log(ℯ, x)` = `atanh`.
    return atanh.(sn)
end
