export fconv

"""
    _fconv(s; <keyword arguments>)

Perform convolution in the frequency domain.

Both `s` and `kernel` are zero-padded to length `length(s) + length(kernel) - 1` before the FFT so the result is equivalent to linear (non-circular) convolution.

# Arguments

- `s::AbstractVector`: signal vector
- `kernel::AbstractVector`: convolution kernel (must be non-empty)
- `norm::Bool=true`: normalize the kernel FFT by its maximum magnitude to keep post-convolution amplitudes on the same scale as the input

# Returns

- `Vector{ComplexF64}`: convolved signal (same length as `s`)
"""
function _fconv(
    s::AbstractVector;
    kernel::AbstractVector,
    norm::Bool = true,
)::Vector{ComplexF64}
    # validate
    isempty(kernel) &&
        throw(ArgumentError("kernel must be non-empty."))

    return _fconv(s, _fconv_config(kernel, length(s); norm = norm))
end

# spectrum of the kernel (normalized by its largest magnitude if `norm`) and FFT plans for the
# convolution of signals of `n` samples; may be used by many threads at the same time
function _fconv_config(kernel::AbstractVector, n::Int64; norm::Bool = true)::NamedTuple
    isempty(kernel) && throw(ArgumentError("kernel must be non-empty."))
    nfft = n + length(kernel) - 1
    flags = FFTW.ESTIMATE | FFTW.UNALIGNED
    plan = FFTW.plan_fft!(zeros(ComplexF64, nfft); flags = flags)
    iplan = FFTW.plan_ifft!(zeros(ComplexF64, nfft); flags = flags)

    k_fft = zeros(ComplexF64, nfft)
    copyto!(k_fft, kernel)
    plan * k_fft
    if norm
        km = cmax(k_fft)
        # guard against a zero kernel (all elements zero → cmax = 0)
        iszero(km) && throw(
            ArgumentError(
                "kernel is all-zero; convolution would produce NaN output.",
            ),
        )
        k_fft ./= km
    end

    return (; k_fft, plan, iplan, kernel)
end

function _fconv(s::AbstractVector, cfg::NamedTuple)::Vector{ComplexF64}
    length(s) + length(cfg.kernel) - 1 == length(cfg.k_fft) ||
        throw(ArgumentError("cfg was prepared for signals of another length."))
    x = zeros(ComplexF64, length(cfg.k_fft))
    copyto!(x, s)
    cfg.plan * x
    x .*= cfg.k_fft
    cfg.iplan * x
    return _remove_kernel(x, cfg.kernel)
end

"""
    _fconv(s; <keyword arguments>)

Perform convolution in the frequency domain for a 3-D signal array.

Both `s` and `kernel` are zero-padded to length `length(s) + length(kernel) - 1` before the FFT so the result is equivalent to linear (non-circular) convolution.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `kernel::AbstractVector`: convolution kernel (must be non-empty)
- `norm::Bool=true`: normalize the kernel FFT by its maximum magnitude to keep post-convolution amplitudes on the same scale as the input

# Returns

- `Array{ComplexF64, 3}`: convolved signal, same shape as `s`
"""
function _fconv(
    s::AbstractArray;
    kernel::AbstractVector,
    norm::Bool = true,
)::Array{ComplexF64, 3}
    # validate
    isempty(kernel) &&
        throw(ArgumentError("kernel must be non-empty."))

    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    # pre-allocate output
    s_new = zeros(ComplexF64, size(s))
    # the spectrum of the kernel is calculated once
    cfg = _fconv_config(kernel, size(s, 2); norm = norm)

    # initialize progress bar
    progbar = Progress(
        ep_n * ch_n; dt = 1, barlen = 20, color = :white, enabled = _progress_bar(),
    )

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        s_new[ch_idx, :, ep_idx] =
            _fconv(@view(s[ch_idx, :, ep_idx]), cfg)

        # update progress bar
        _progress_bar() && next!(progbar)
    end
    _progress_bar() && finish!(progbar)

    return s_new
end

"""
    fconv(obj; <keyword arguments>)

Perform convolution in the frequency domain on selected channels of a `NeuroAnalyzer.NEURO` object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `kernel::AbstractVector`: convolution kernel (must be non-empty)
- `norm::Bool=true`: normalize the kernel FFT by its maximum magnitude to keep post-convolution amplitudes on the same scale as the input

# Returns

- `Array{ComplexF64, 3}`: convolved signal for the selected channels

# See also

`tconv()`

# Examples

```julia
k = generate_morlet(sr(eeg), 10, 1)
s = fconv(eeg; ch = "eeg", kernel = k)
```
"""
function fconv(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    kernel::AbstractVector,
    norm::Bool = true,
)::Array{ComplexF64, 3}
    # resolve channel names to integer indices
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    _info(
        "Output aligned with the input: group delay of $(_group_delay(kernel)) samples removed",
    )

    return _fconv(@view(obj.data[ch, :, :]); kernel = kernel, norm = norm)
end
