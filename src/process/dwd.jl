export dwd
export idwd

"""
    _dwd(s; <keyword arguments>)

Perform discrete wavelet decomposition (DWD).

Returns the decomposition coefficient matrix. Each row corresponds to one subspace node; each column corresponds to one time sample.

# Arguments

- `s::AbstractVector`: signal vector
- `wt<:DiscreteWavelet=wavelet(WT.haar)`: discrete wavelet; see Wavelets.jl documentation for the list of available wavelets
- `type::Symbol`: decomposition type:
    - `:sdwt`: stationary discrete wavelet transform
    - `:acdwt`: discrete autocorrelation wavelet transform
- `l::Int64=maxtransformlevels(s)`: number of decomposition levels; must be ≥ 1 and ≤ `maxtransformlevels(s)`

# Returns

- `Matrix{Float64}`: DWD coefficient matrix of shape `((1 + Σ 2^k for k=1..l), length(s))`
"""
function _dwd(
    s::AbstractVector;
    wt::T = wavelet(WT.haar),
    type::Symbol,
    l::Int64 = maxtransformlevels(s),
)::Matrix{Float64} where {T <: DiscreteWavelet}
    # validate
    _check_var(type, [:sdwt, :acdwt], "type")

    1 <= l <= maxtransformlevels(s) ||
        throw(ArgumentError("l must be in [1, $(maxtransformlevels(s))]."))

    return permutedims(WaveletPackets.wpd(s, wt, l; type = type))
end

"""
    _dwd(s; <keyword arguments>)

Perform discrete wavelet decomposition (DWD).

Returns the decomposition coefficient matrix for a 3-D signal array.

Each row corresponds to one subspace node; each column corresponds to one time sample.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `wt<:DiscreteWavelet=wavelet(WT.haar)`: discrete wavelet; see Wavelets.jl documentation for the list of available wavelets
- `type::Symbol`: transformation type:
    - `:sdwt`: stationary discrete wavelet transform
    - `:acdwt`: discrete autocorrelation wavelet transform
- `l::Int64=maxtransformlevels(s)`: number of decomposition levels; must be ≥ 1 and ≤ `maxtransformlevels(s)`

# Returns

- `Array{Float64, 4}`: DWD coefficients of shape `(channels, n_nodes, samples, epochs)`
"""
function _dwd(
    s::AbstractArray;
    wt::T = wavelet(WT.haar),
    type::Symbol,
    l::Int64 = maxtransformlevels(s[1, :, 1]),
)::Array{Float64, 4} where {T <: DiscreteWavelet}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels, epoch length and number of epochs
    ch_n, ep_len, ep_n = size(s)

    n_nodes = 1 + sum(2 .^ (1:l))
    # 8 bytes per Float64
    mem_mb = (ch_n * n_nodes * ep_len * ep_n * 8) / 1_048_576
    mem_mb < _fmem() ||
        throw(ArgumentError("Insufficient memory: need ≈ $(round(mem_mb, digits = 1)) MB."))

    dc = zeros(ch_n, n_nodes, ep_len, ep_n)

    # logging is restored on errors
    _log_off()
    try
        # calculate over channel and epochs
        @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
            ch_idx, ep_idx = idx[1], idx[2]
            dc[ch_idx, :, :, ep_idx] =
                _dwd(@view(s[ch_idx, :, ep_idx]); wt = wt, type = type, l = l)
        end
    finally
        _log_on()
    end

    return dc
end

"""
    dwd(obj; <keyword arguments>)

Perform discrete wavelet decomposition on selected channels of a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `wt<:DiscreteWavelet=wavelet(WT.haar)`: discrete wavelet; see Wavelets.jl documentation for the list of available wavelets
- `type::Symbol`: transformation type:
    - `:sdwt`: stationary discrete wavelet transform
    - `:acdwt`: discrete autocorrelation wavelet transform
- `l::Int64=maxtransformlevels(s)`: number of decomposition levels; must be ≥ 1 and ≤ `maxtransformlevels(s)`

# Returns

- `Array{Float64, 4}`: DWD coefficients of shape `(channels, n_nodes, samples, epochs)`

# See also

`idwd()`, `plot_dwc()`

# Examples

```julia
e = epoch(eeg; ep_len = 8)
d = dwd(e; ch = "Fz", type = :sdwt)
# channel 1, epoch 1
s = idwd(d[1, :, :, 1]; type = :sdwt)
```
"""
function dwd(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    wt::T = wavelet(WT.haar),
    type::Symbol,
    l::Int64 = 0,
)::Array{Float64, 4} where {T <: DiscreteWavelet}
    if l == 0
        l = maxtransformlevels(obj.data[1, :, 1])
        _info("Calculating DWD using maximum level: $l")
    end

    # resolve channel names to integer indices
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    return _dwd(@view(obj.data[ch, :, :]); wt = wt, type = type, l = l)
end

"""
    idwd(dc; <keyword arguments>)

Perform inverse discrete wavelet decomposition (iDWD).

Reconstructs a signal from the wavelet packet decomposition returned by `dwd()`. The reconstruction uses the `2^l` nodes of the last level (the last `2^l` rows of `dc`); rows not selected by `c` are set to zero.

# Arguments

- `dc::Matrix{Float64}`: DWD coefficient matrix of shape `(n_nodes, samples)` as returned by [`dwd`](@ref)
- `wt<:DiscreteWavelet=wavelet(WT.haar)`: discrete wavelet; see Wavelets.jl documentation for the list of available wavelets
- `type::Symbol`: transformation type:
    - `:sdwt`: average-based stationary discrete wavelet transform
    - `:acdwt`: discrete autocorrelation wavelet transform
- `c::Union{Int64, Vector{Int64}, AbstractUnitRange{Int64}}=axes(dc, 1)`: row indices of coefficients to use for reconstruction; default uses all rows; indices must be in `[1, size(dc, 1)]`

# Returns

- `Vector{Float64}`: reconstructed signal

# See also

`dwd()`, `plot_dwc()`

# Examples

```julia
e = epoch(eeg; ep_len = 8)
d = dwd(e; ch = "Fz", type = :sdwt)
# channel 1, epoch 1
s = idwd(d[1, :, :, 1]; type = :sdwt)
```
"""
function idwd(
    dc::Matrix{Float64};
    wt::T = wavelet(WT.haar),
    type::Symbol,
    c::Union{Int64, Vector{Int64}, AbstractUnitRange{Int64}} = axes(dc, 1),
)::Vector{Float64} where {T <: DiscreteWavelet}
    # validate
    _check_var(type, [:sdwt, :acdwt], "type")

    # validate and normalize coefficient index selection
    c_vec = c isa Int64 ? [c] : sort(collect(c))
    n = size(dc, 1)
    for idx in c_vec
        (idx >= 1 && idx <= n) || throw(ArgumentError("c index $idx must be in [1, $n]."))
    end

    # number of levels: the packet tree has 2^(l + 1) - 1 nodes
    l = round(Int64, log2(n + 1)) - 1
    2^(l + 1) - 1 == n || throw(
        ArgumentError(
            "dc must have 2^(l + 1) - 1 rows (wavelet packet decomposition from dwd()).",
        ),
    )

    # unselected nodes are zeroed (the packet layout must be kept)
    xw = zeros(size(dc, 2), n)
    xw[:, c_vec] = permutedims(dc[c_vec, :])

    return WaveletPackets.iwpd(xw, wt, l; type = type)
end
