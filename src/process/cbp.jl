export cbp
export cbp!

"""
    _cbp(s; <keyword arguments>)

Perform convolution band-pass filtering at a single frequency.

Convolves the signal with a cosine kernel at `frq` Hz over a ±1 s window. The kernel is even (no phase shift) and scaled to unit gain at `frq`, so this acts as a narrow zero-phase band-pass filter centred at `frq`.

# Arguments

- `s::AbstractVector`: signal vector
- `pad::Int64=0`: number of zeros to append before filtering; must be ≥ 0
- `frq::Real`: filter centre frequency in Hz; must be in `(0, fs/2]`
- `fs::Int64`: sampling rate in Hz; must be ≥ 1

# Returns

- `Vector{Float64}`: band-pass filtered signal of the same length as `s` (padding is removed after convolution)
"""
function _cbp(
    s::AbstractVector;
    pad::Int64 = 0,
    frq::Real,
    fs::Int64,
)::Vector{Float64}
    # validate
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))
    pad >= 0 || throw(ArgumentError("pad must be ≥ 0."))
    frq > 0 || throw(ArgumentError("frq must be > 0."))
    frq <= fs / 2 || throw(ArgumentError("frq must be ≤ $(fs / 2) Hz."))

    n = length(s)
    pad > 0 && (s = pad0(s, pad))
    kernel = generate_cosine(frq, -1:(1 / fs):1)
    # unit gain at frq
    kernel ./= sum(abs2, kernel)

    # remove the padding
    return _tconv(s; kernel = kernel)[1:n]
end

"""
    cbp(obj; <keyword arguments>)

Perform convolution band-pass filtering on selected channels of a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `pad::Int64=0`: number of zeros to append before filtering; must be ≥ 0
- `frq::Real`: filter centre frequency in Hz; must be in `(0, fs/2]`

# Returns

- `NeuroAnalyzer.NEURO`: new object with filtered channels

# See also

`wbp()`, `filter()`

# Examples

```julia
eeg = cbp(eeg; ch = "eeg", frq = 10)
```
"""
function cbp(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    pad::Int64 = 0,
    frq::Real,
)::NA.NEURO
    obj_new = deepcopy(obj)
    cbp!(obj_new; ch = ch, pad = pad, frq = frq)

    return obj_new
end

"""
    cbp!(obj; <keyword arguments>)

Perform convolution band-pass filtering in-place on selected channels of a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `pad::Int64=0`: number of zeros to append before filtering; must be ≥ 0
- `frq::Real`: filter centre frequency in Hz; must be in `(0, fs/2]`

# Returns

- `Nothing`

# See also

`wbp()`, `filter()`

# Examples

```julia
cbp!(eeg; ch = "eeg", frq = 10)
```
"""
function cbp!(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    pad::Int64 = 0,
    frq::Real,
)::Nothing
    # resolve channel names to integer indices
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    # number of channels
    ch_n = length(ch)
    # number of epochs
    ep_n = nepochs(obj)
    # sampling rate
    fs = sr(obj)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        obj.data[ch[ch_idx], :, ep_idx] = _cbp(
            @view(obj.data[ch[ch_idx], :, ep_idx]),
            pad = pad,
            frq = frq,
            fs = fs,
        )
    end

    _history!(obj, "cbp", (; ch, pad, frq))

    return nothing
end
