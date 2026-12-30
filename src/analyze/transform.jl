export ftransform
export htransform
export transform
export hanalytic

# FFT plans of _hilbert() by signal length
const _HILBERT_PLANS = Dict{Int64, Any}()
const _HILBERT_LOCK = ReentrantLock()

function _hilbert_plans(n::Int64)
    # estimated plans do not depend on the data; unaligned: valid for any array
    flags = FFTW.ESTIMATE | FFTW.UNALIGNED
    plans() = (
        FFTW.plan_rfft(zeros(n); flags = flags),
        FFTW.plan_ifft!(zeros(ComplexF64, n); flags = flags),
    )
    # plans of long signals are large and cheap relative to the transform; plans must not be
    # stored in a precompiled package
    (n > 2^16 || ccall(:jl_generating_output, Cint, ()) == 1) && return plans()
    return lock(_HILBERT_LOCK) do
        haskey(_HILBERT_PLANS, n) || length(_HILBERT_PLANS) < 16 || empty!(_HILBERT_PLANS)
        return get!(plans, _HILBERT_PLANS, n)
    end
end

function _hilbert_apply(x::Vector{Float64}, plan, iplan)::Vector{ComplexF64}
    n = length(x)
    c = zeros(ComplexF64, n)
    LinearAlgebra.mul!(@view(c[1:(n ÷ 2 + 1)]), plan, x)
    # positive frequencies are doubled, negative are zero
    @inbounds for idx = 2:((n + 1) ÷ 2)
        c[idx] *= 2
    end
    return iplan * c
end

"""
    _hilbert(s)

Calculate the analytic signal (`s + i·H(s)`) of a 1-D signal vector: the same as `DSP.hilbert()`, but the FFT plans are reused for signals of the same length. FFTW creates only one plan at a time, so planning in each call would block multithreaded calculations.
"""
function _hilbert(s::AbstractVector)::Vector{ComplexF64}
    isempty(s) && throw(ArgumentError("s must not be empty."))
    # function barrier: the plans are not type-stable
    return _hilbert_apply(Vector{Float64}(s), _hilbert_plans(length(s))...)
end

# analytic signals of the channels `ch` of a (channels, samples, epochs) array, shape
# (samples, channels, epochs); for functions that compare each channel with all others
function _hilbert_channels(
    s::AbstractArray,
    ch::AbstractVector{<:Integer},
)::Array{ComplexF64, 3}
    c = Array{ComplexF64, 3}(undef, size(s, 2), length(ch), size(s, 3))
    @inbounds Threads.@threads for idx in CartesianIndices((length(ch), size(s, 3)))
        c[:, idx[1], idx[2]] = _hilbert(@view(s[ch[idx[1]], :, idx[2]]))
    end
    return c
end

# cosines and sines of the phases of the channels `ch`, shape (samples, channels, epochs)
function _hilbert_cossin(
    s::AbstractArray,
    ch::AbstractVector{<:Integer},
)::NTuple{2, Array{Float64, 3}}
    u = _hilbert_channels(s, ch)
    c, d = Array{Float64, 3}(undef, size(u)), Array{Float64, 3}(undef, size(u))
    Threads.@threads for idx in CartesianIndices((size(u, 2), size(u, 3)))
        @inbounds for i in axes(u, 1)
            d[i, idx], c[i, idx] = sincos(DSP.angle(u[i, idx]))
        end
    end
    return c, d
end

# mean of cis(ph1 - ph2) of two signals given by the cosines and sines of their phases
function _mean_phasor(
    c1::AbstractVector{Float64},
    s1::AbstractVector{Float64},
    c2::AbstractVector{Float64},
    s2::AbstractVector{Float64},
)::ComplexF64
    re, im = 0.0, 0.0
    @inbounds @simd for i in eachindex(c1, s1, c2, s2)
        re += c1[i] * c2[i] + s1[i] * s2[i]
        im += s1[i] * c2[i] - c1[i] * s2[i]
    end
    return ComplexF64(re, im) / length(c1)
end

"""
    ftransform(s; <keyword arguments>)

Calculate Fourier transform (FFT / rFFT) for a 1-D signal vector.

# Arguments

- `s::AbstractVector`: signal vector
- `pad::Int64=0`: number of zeros to append
- `db::Bool=false`: normalize powers to dB
- `nf::Bool=false`: : if true, return coefficients for negative **and** positive frequencies; otherwise return coefficients for positive frequencies only

# Returns

Named tuple:

- `c::Vector{ComplexF64}`: Fourier coefficients (not normalized)
- `a::Vector{Float64}`: amplitudes (`|c| / N`, one-sided: doubled except 0 Hz and Nyquist); a sine of amplitude `A` has amplitude `A`
- `p::Vector{Float64}`: powers (mean square per frequency, `|c|² / N²`, one-sided: doubled except 0 Hz and Nyquist); a sine of amplitude `A` has power `A² / 2` and the powers sum to the mean square of the signal (Parseval's theorem)
- `ph::Vector{Float64}`: phases in radians

# Notes

`N` is the signal length before padding. To obtain the matching frequency vector use `f, _ = freqs(length(s) + pad, fs)`.

# See also

`transform()`, `htransform()`, `hanalytic()`
"""
function ftransform(
    s::AbstractVector;
    pad::Int64 = 0,
    db::Bool = false,
    nf::Bool = false,
)::@NamedTuple{
    c::Vector{ComplexF64},
    a::Vector{Float64},
    p::Vector{Float64},
    ph::Vector{Float64},
}
    # number of samples
    n = length(s)

    # compute FFT: full spectrum (positive + negative) or one-sided (positive only)
    c = nf ? fft0(s, pad) : rfft0(s, pad)

    # amplitudes: normalize by N; compensate for the removed negative-frequency
    # mirror by doubling all bins except DC (index 1) and Nyquist (index end)
    # (the last bin is the Nyquist frequency only for an even FFT length)
    dbl = iseven(n + pad) ? (2:(length(c) - 1)) : (2:length(c))
    a = abs.(c) ./ n
    !nf && (a[dbl] .*= 2)
    # powers: mean square per frequency (|c|² / N², one-sided bins doubled), so that the powers sum to the
    # mean square of the signal (Parseval's theorem); a sine of amplitude A has power A² / 2
    p = abs2.(c) ./ n^2
    !nf && (p[dbl] .*= 2)

    # convert powers to dB if requested
    db && (p = pow2db.(p))

    # zero out near-zero coefficients before computing phase to avoid numerical noise polluting the phase angles
    c[abs.(c) .< eps()] .= 0
    ph = DSP.angle.(c)

    return (; c, a, p, ph)
end

"""
    ftransform(s; <keyword arguments>)

Calculate Fourier transform (FFT / rFFT) for a 3-D signal array.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `pad::Int64=0`: number of zeros to append
- `db::Bool=false`: normalize powers to dB
- `nf::Bool=false`: if true, return Fourier coefficients for negative and positive frequencies, otherwise return Fourier coefficients for positive frequencies only

# Returns

Named tuple:

- `c::Array{ComplexF64, 3}`: Fourier coefficients, shape (channels, samples, epochs)
- `a::Array{Float64, 3}`: amplitudes, shape (channels, samples, epochs)
- `p::Array{Float64, 3}`: powers, shape (channels, samples, epochs)
- `ph::Array{Float64, 3}`: phases in radians, shape (channels, samples, epochs)

# See also

`transform()`, `htransform()`, `hanalytic()`
"""
function ftransform(
    s::AbstractArray;
    pad::Int64 = 0,
    db::Bool = false,
    nf::Bool = false,
)::@NamedTuple{
    c::Array{ComplexF64, 3},
    a::Array{Float64, 3},
    p::Array{Float64, 3},
    ph::Array{Float64, 3},
}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    _ftransform(x) = ftransform(
        x;
        pad = pad,
        db = db,
        nf = nf,
    )

    # first channel/epoch also determines the output data
    fft_tmp = _ftransform(@view(s[1, :, 1]))
    c = zeros(ComplexF64, ch_n, length(fft_tmp.c), ep_n)
    c[1, :, 1] = fft_tmp.c
    a = zeros(Float64, ch_n, length(fft_tmp.a), ep_n)
    a[1, :, 1] = fft_tmp.a
    p = zeros(Float64, ch_n, length(fft_tmp.p), ep_n)
    p[1, :, 1] = fft_tmp.p
    ph = zeros(Float64, ch_n, length(fft_tmp.ph), ep_n)
    ph[1, :, 1] = fft_tmp.ph

    # calculate over channel and epochs (skipping the one already done)
    idxs = CartesianIndices((ch_n, ep_n))[2:end]
    @inbounds Threads.@threads for idx in idxs
        ch_idx, ep_idx = idx[1], idx[2]
        ftransform_data = _ftransform(@view(s[ch_idx, :, ep_idx]))
        c[ch_idx, :, ep_idx] = ftransform_data.c
        a[ch_idx, :, ep_idx] = ftransform_data.a
        p[ch_idx, :, ep_idx] = ftransform_data.p
        ph[ch_idx, :, ep_idx] = ftransform_data.ph
    end

    return (; c, a, p, ph)
end

"""
    htransform(s; <keyword arguments>)

Calculate Hilbert transform (analytic signal) for a 1-D signal vector.

# Arguments

- `s::AbstractVector`: signal vector
- `db::Bool=false`: normalize powers to dB

# Returns

Named tuple:

- `c::Vector{ComplexF64}`: analytic (Hilbert) coefficients
- `a::Vector{Float64}`: instantaneous amplitudes
- `p::Vector{Float64}`: instantaneous powers
- `ph::Vector{Float64}`: instantaneous phases in radians

# See also

`transform()`, `ftransform()`, `hanalytic()`
"""
function htransform(
    s::AbstractVector;
    db::Bool = false,
)::@NamedTuple{
    c::Vector{ComplexF64},
    a::Vector{Float64},
    p::Vector{Float64},
    ph::Vector{Float64},
}
    # compute the analytic signal via the Hilbert transform
    c = _hilbert(s)

    # instantaneous amplitude (envelope)
    a = abs.(c)

    # instantaneous phase
    ph = DSP.angle.(c)

    # instantaneous power
    p = abs2.(c)
    db && (p = pow2db.(p))

    return (; c, a, p, ph)
end

"""
    htransform(s; <keyword arguments>)

Calculate Hilbert transform (analytic signal) for a 3-D signal array.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `db::Bool=false`: normalize powers to dB

# Returns

Named tuple:

- `c::Array{ComplexF64, 3}`: Hilbert coefficients
- `a::Array{Float64, 3}`: amplitudes
- `p::Array{Float64, 3}`: powers
- `ph::Array{Float64, 3}`: phases (in radians)

# See also

`transform()`, `ftransform()`, `hanalytic()`
"""
function htransform(
    s::AbstractArray;
    db::Bool = false,
)::@NamedTuple{
    c::Array{ComplexF64, 3},
    a::Array{Float64, 3},
    p::Array{Float64, 3},
    ph::Array{Float64, 3},
}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels
    ch_n = size(s, 1)
    # epoch length
    ep_len = size(s, 2)
    # number of epochs
    ep_n = size(s, 3)

    # pre-allocate outputs
    c = zeros(ComplexF64, ch_n, ep_len, ep_n)
    a = similar(s, Float64)
    p = similar(s, Float64)
    ph = similar(s, Float64)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        htransform_data = htransform(
            @view(s[ch_idx, :, ep_idx]),
            db = db,
        )
        c[ch_idx, :, ep_idx] = htransform_data.c
        a[ch_idx, :, ep_idx] = htransform_data.a
        p[ch_idx, :, ep_idx] = htransform_data.p
        ph[ch_idx, :, ep_idx] = htransform_data.ph
    end

    return (; c, a, p, ph)
end

"""
    _transform(s; <keyword arguments>)

Calculate Fourier or Hilbert transformation for a 3-D signal array.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `pad::Int64=0`: (FFT only) number of zeros to append
- `h::Bool=false`: if true, use Hilbert transform instead of FFT
- `db::Bool=false`: normalize powers to dB
- `nf::Bool=false`: (FFT only) if true, return negative and positive frequency coefficients; otherwise positive frequencies only

# Returns

Named tuple:

- `c::Array{ComplexF64, 3}`: Fourier or Hilbert coefficients
- `a::Array{Float64, 3}`: amplitudes
- `p::Array{Float64, 3}`: powers
- `ph::Array{Float64, 3}: phases in radians
"""
function _transform(
    s::AbstractArray;
    pad::Int64 = 0,
    h::Bool = false,
    db::Bool = false,
    nf::Bool = false,
)::@NamedTuple{
    c::Array{ComplexF64, 3},
    a::Array{Float64, 3},
    p::Array{Float64, 3},
    ph::Array{Float64, 3},
}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    if h
        _warn(
            "htransform() uses Hilbert transform, the signal should be narrowband for best results.",
        )
        return htransform(s; db = db)
    else
        return ftransform(s; pad = pad, db = db, nf = nf)
    end
end

"""
    transform(obj; <keyword arguments>)

Calculate Fourier/Hilbert transform for a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)
- `pad::Int64=0`: (FFT only) number of zeros to append
- `h::Bool=false`: if true, use Hilbert transform instead of FFT
- `db::Bool=false`: normalize powers to dB
- `nf::Bool=false`: (FFT only) if true, return negative and positive frequency coefficients; otherwise positive frequencies only

# Returns

Named tuple:

- `c::Array{ComplexF64, 3}`: Fourier or Hilbert coefficients
- `a::Array{Float64, 3}`: amplitudes
- `p::Array{Float64, 3}`: powers
- `ph::Array{Float64, 3}: phases in radians

# See also

`ftransform()`, `htransform()`, `hanalytic()`
"""
function transform(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    pad::Int64 = 0,
    h::Bool = false,
    db::Bool = false,
    nf::Bool = false,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::@NamedTuple{
    c::Array{ComplexF64, 3},
    a::Array{Float64, 3},
    p::Array{Float64, 3},
    ph::Array{Float64, 3},
}
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    return _transform(
        obj.data[ch, :, :];
        pad = pad,
        h = h,
        db = db,
        nf = nf,
    )
end

"""
    _hanalytic(s)

Calculate complex analytic signal (`s + i·H(s)`) using Hilbert transformation for a 1-D signal vector.

# Arguments

- `s::AbstractVector`: signal vector

# Returns

- `Vector{ComplexF64}`: complex analytic signal
"""
function _hanalytic(s::AbstractVector)::Vector{ComplexF64}
    ha = _hilbert(s)

    return ha
end

"""
    _hanalytic(s; <keyword arguments>)

Calculate complex analytic signal (`s + i·H(s)`) using Hilbert transformation for a 3-D signal array.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)

# Returns

- `Array{ComplexF64, 3}`: complex analytic signal, shape (channels, samples, epochs)
"""
function _hanalytic(s::AbstractArray)::Array{ComplexF64, 3}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels
    ch_n = size(s, 1)
    # epoch length
    ep_len = size(s, 2)
    # number of epochs
    ep_n = size(s, 3)

    # pre-allocate outputs
    ha = zeros(ComplexF64, ch_n, ep_len, ep_n)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        ha[ch_idx, :, ep_idx] = _hilbert(@view(s[ch_idx, :, ep_idx]))
    end

    return ha
end

"""
    hanalytic(obj; <keyword arguments>)

Calculate complex analytic signal (`s + i·H(s)`) using Hilbert transformation for a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

- `Array{ComplexF64, 3}`: complex analytic signal, shape (channels, samples, epochs)

# See also

`transform()`, `ftransform()`, `htransform()`, `phases()`
"""
function hanalytic(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::Array{ComplexF64, 3}
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    return NA._hanalytic(@view(obj.data[ch, :, :]))
end
