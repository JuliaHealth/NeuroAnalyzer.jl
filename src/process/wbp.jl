export wbp
export wbp!

"""
    _wbp(s; <keyword arguments>)

Perform wavelet band-pass filtering: convolution with a complex Morlet wavelet centered at `frq` (unit gain at `frq`, zero phase).

# Arguments

- `s::AbstractVector`: signal vector
- `pad::Int64=0`: number of zeros to append
- `frq::Real`: filter frequency
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `ncyc::Int64=6`: Morlet wavelet cycles

# Returns

- `Vector{Float64}`
"""
function _wbp(
    s::AbstractVector;
    pad::Int64 = 0,
    frq::Real,
    fs::Int64,
    ncyc::Int64 = 6,
)::Vector{Float64}
    # validate
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))
    frq > 0 || throw(ArgumentError("frq must be > 0."))
    ncyc > 0 || throw(ArgumentError("ncyc must be > 0."))
    pad >= 0 || throw(ArgumentError("pad must be ≥ 0."))
    frq <= fs / 2 || throw(ArgumentError("frq must be ≤ $(fs / 2)."))

    kernel = generate_morlet(fs, frq, 1; ncyc = ncyc, complex = true)
    return _wbp(s, _fconv_config(kernel, length(s) + pad); pad = pad)
end

# `cfg`: prepared wavelet, see _fconv_config()
function _wbp(s::AbstractVector, cfg::NamedTuple; pad::Int64)::Vector{Float64}
    # the complex wavelet passes only the positive frequencies of the real signal: the
    # real part is doubled for unit gain at frq; the padding is removed
    y = _fconv(pad > 0 ? pad0(s, pad) : s, cfg)
    return 2 .* real.(@view(y[1:length(s)]))
end

"""
    _wbp(s; <keyword arguments>)

Perform wavelet band-pass filtering for a 3-D signal array.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `pad::Int64=0`: pad the `signal` with `pad` zeros
- `frq::Real`: filter frequency
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `ncyc::Int64=6`: Morlet wavelet cycles

# Returns

- `Array{Float64, 3}`
"""
function _wbp(
    s::AbstractArray;
    pad::Int64 = 0,
    frq::Real,
    fs::Int64,
    ncyc::Int64 = 6,
)::Array{Float64, 3}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    # pre-allocate output
    s_new = similar(s, Float64)

    # validate the arguments
    _wbp(zeros(size(s, 2)); pad = pad, frq = frq, fs = fs, ncyc = ncyc)
    # the spectrum of the wavelet is calculated once
    kernel = generate_morlet(fs, frq, 1; ncyc = ncyc, complex = true)
    cfg = _fconv_config(kernel, size(s, 2) + pad)

    # calculate over channels and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        s_new[ch_idx, :, ep_idx] = _wbp(@view(s[ch_idx, :, ep_idx]), cfg; pad = pad)
    end

    return s_new
end

"""
    wbp(obj; <keyword arguments>)

Perform wavelet band-pass filtering.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `pad::Int64=0`: pad the `signal` with `pad` zeros
- `frq::Real`: filter frequency
- `ncyc::Int64=6`: Morlet wavelet cycles

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# See also

`cbp()`, `filter()`

# Examples

```julia
eeg = wbp(eeg; ch = "eeg", frq = 10, ncyc = 8)
```
"""
function wbp(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    pad::Int64 = 0,
    frq::Real,
    ncyc::Int64 = 6,
)::NA.NEURO
    obj_new = deepcopy(obj)
    wbp!(obj_new; ch = ch, pad = pad, frq = frq, ncyc = ncyc)

    return obj_new
end

"""
    wbp!(obj; <keyword arguments>)

Perform wavelet band-pass filtering in-place.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `pad::Int64=0`: pad the `signal` with `pad` zeros
- `frq::Real`: filter frequency
- `ncyc::Int64=6`: Morlet wavelet cycles

# Returns

- `Nothing`

# See also

`cbp()`, `filter()`

# Examples

```julia
wbp!(eeg; ch = "eeg", frq = 10, ncyc = 8)
```
"""
function wbp!(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    pad::Int64 = 0,
    frq::Real,
    ncyc::Int64 = 6,
)::Nothing
    # resolve channel names to integer indices
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    obj.data[ch, :, :] =
        _wbp(@view(obj.data[ch, :, :]); pad = pad, frq = frq, fs = sr(obj), ncyc = ncyc)
    _history!(obj, "wbp", (; ch, pad, frq, ncyc))

    return nothing
end
