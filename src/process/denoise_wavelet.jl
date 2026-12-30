export denoise_cwd
export denoise_cwd!
export denoise_dwd
export denoise_dwd!

"""
    _denoise_cwd(s; <keyword arguments>)

Perform denoising by zeroing a frequency band in the continuous wavelet domain.

Computes the CWD, reconstructs the coefficients in the band `[nf − w, nf + w]` Hz via the inverse CWD and subtracts them from the signal. The inverse CWD is approximate and not strictly band-limited: check the result, as a narrow band may be removed only partially.

# Arguments

- `s::AbstractVector`: signal vector
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `wt::T where {T <: CWT}=wavelet(Morlet(2π), β=1)`: wavelet (β = 1: more scales per octave than the `cwd()` default, for a more accurate reconstruction); see ContinuousWavelets.jl documentation for the list of available wavelets
- `nf::Real`: noise frequency to suppress in Hz; must be in `[1, fs/2]`
- `w::Int64=5`: half-width of the suppression band in Hz; the zeroed region is `[nf − w, nf + w]`
- `type::Symbol=:pd`: reconstruction method:
    - `:pd`: PenroseDelta (default; most accurate)
    - `:nd`: NaiveDelta
    - `:df`: DualFrames

# Returns

- `Vector{Float64}`: denoised signal of the same length as `s`
"""
function _denoise_cwd(
    s::AbstractVector;
    fs::Int64,
    wt::T = wavelet(Morlet(2π); β = 1),
    nf::Real,
    w::Int64 = 5,
    type::Symbol = :pd,
)::Vector{Float64} where {T <: CWT}
    # validate
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))
    nf >= 1 || throw(ArgumentError("nf must be ≥ 1."))
    nf <= fs / 2 || throw(ArgumentError("nf must be ≤ $(fs / 2)."))

    # perform CWD and keep only the noise frequency band
    # complex coefficients are needed for an accurate reconstruction
    s_cwd = NA._cwd(s; wt = wt, complex = true)
    f = _cwtfrq(s; fs = fs, wt = wt)
    f_idx1 = vsearch(nf - w, f)
    f_idx2 = vsearch(nf + w, f)
    noise = zero(s_cwd)
    noise[f_idx1:f_idx2, :] = @view(s_cwd[f_idx1:f_idx2, :])

    # reconstruct the noise band and subtract it (the iCWD is approximate: reconstructing
    # the whole signal would distort it also outside the band)
    return s .- vec(icwd(noise; wt = wt, type = type))
end

"""
    _denoise_cwd(s; <keyword arguments>)

Perform denoising by zeroing a frequency band in the continuous wavelet domain for a 3-D signal array.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `wt::T where {T <: CWT}=wavelet(Morlet(2π), β=1)`: wavelet (β = 1: more scales per octave than the `cwd()` default, for a more accurate reconstruction); see ContinuousWavelets.jl documentation for the list of available wavelets
- `nf::Real`: noise frequency to suppress in Hz; must be in `[1, fs/2]`
- `w::Int64=5`: half-width of the suppression band in Hz; the zeroed region is `[nf − w, nf + w]`
- `type::Symbol=:pd`: reconstruction method:
    - `:pd`: PenroseDelta (default; most accurate)
    - `:nd`: NaiveDelta
    - `:df`: DualFrames

# Returns

- `Array{Float64, 3}`: denoised signal array
"""
function _denoise_cwd(
    s::AbstractArray;
    fs::Int64,
    wt::T = wavelet(Morlet(2π); β = 1),
    nf::Real,
    w::Int64 = 5,
    type::Symbol = :pd,
)::Array{Float64, 3} where {T <: CWT}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    # pre-allocate output
    s_new = similar(s, Float64)

    f = _cwtfrq(s[1, :, 1]; fs = fs, wt = wt)
    f_idx = vsearch(nf, f)
    f_idx1 = vsearch(nf - w, f)
    f_idx2 = vsearch(nf + w, f)
    _info("Noise at: $(f[f_idx]) Hz")
    _info("Noise width: $(f[f_idx1]) to $(f[f_idx2]) Hz")

    # initialize progress bar
    progbar = Progress(
        ep_n * ch_n; dt = 1, barlen = 20, color = :white, enabled = _progress_bar(),
    )

    # ContinuousWavelets.jl logs warnings for every slice; logging is restored on errors
    _log_off()
    try
        # calculate over channel and epochs
        @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
            ch_idx, ep_idx = idx[1], idx[2]
            s_new[ch_idx, :, ep_idx] = _denoise_cwd(
                @view(s[ch_idx, :, ep_idx]); fs = fs, wt = wt, nf = nf, w = w,
                type = type,
            )
            # update progress bar
            _progress_bar() && next!(progbar)
        end
        _progress_bar() && finish!(progbar)
    finally
        _log_on()
    end

    return s_new
end

"""
    denoise_cwd(obj; <keyword arguments>)

Perform denoising by zeroing a frequency band in the continuous wavelet domain on selected channels of a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `wt::T where {T <: CWT}=wavelet(Morlet(2π), β=1)`: wavelet (β = 1: more scales per octave than the `cwd()` default, for a more accurate reconstruction); see ContinuousWavelets.jl documentation for the list of available wavelets
- `nf::Real`: noise frequency to suppress in Hz; must be in `[1, fs/2]`
- `w::Int64=5`: half-width of the suppression band in Hz; the zeroed region is `[nf − w, nf + w]`
- `type::Symbol=:pd`: reconstruction method:
    - `:pd`: PenroseDelta (default; most accurate)
    - `:nd`: NaiveDelta
    - `:df`: DualFrames

# Returns

- `NeuroAnalyzer.NEURO`: new object with denoised channels

# See also

`denoise_dwd()`, `denoise_fft()`, `denoise_wien()`, `remove_powerline()`

# Examples

```julia
# 45-55 Hz
eeg = denoise_cwd(eeg; ch = "eeg", nf = 50, w = 5)
```
"""
function denoise_cwd(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    wt::T = wavelet(Morlet(2π); β = 1),
    nf::Real,
    w::Int64 = 5,
    type::Symbol = :pd,
)::NA.NEURO where {T <: CWT}
    obj_new = deepcopy(obj)
    denoise_cwd!(obj_new; ch = ch, wt = wt, nf = nf, w = w, type = type)

    return obj_new
end

"""
    denoise_cwd!(obj; <keyword arguments>)

Perform denoising by zeroing a frequency band in the continuous wavelet domain in-place on selected channels of a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `wt::T where {T <: CWT}=wavelet(Morlet(2π), β=1)`: wavelet (β = 1: more scales per octave than the `cwd()` default, for a more accurate reconstruction); see ContinuousWavelets.jl documentation for the list of available wavelets
- `nf::Real`: noise frequency to suppress in Hz; must be in `[1, fs/2]`
- `w::Int64=5`: half-width of the suppression band in Hz; the zeroed region is `[nf − w, nf + w]`
- `type::Symbol=:pd`: reconstruction method:
    - `:pd`: PenroseDelta (default; most accurate)
    - `:nd`: NaiveDelta
    - `:df`: DualFrames

# Returns

- `Nothing`

# See also

`denoise_dwd()`, `denoise_fft()`, `denoise_wien()`, `remove_powerline()`

# Examples

```julia
# 45-55 Hz
denoise_cwd!(eeg; ch = "eeg", nf = 50, w = 5)
```
"""
function denoise_cwd!(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    wt::T = wavelet(Morlet(2π); β = 1),
    nf::Real,
    w::Int64 = 5,
    type::Symbol = :pd,
)::Nothing where {T <: CWT}
    # resolve channel names to integer indices
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    obj.data[ch, :, :] = _denoise_cwd(
        @view(obj.data[ch, :, :]);
        fs = sr(obj),
        wt = wt,
        nf = nf,
        w = w,
        type = type,
    )
    _history!(obj, "denoise_cwd", (; ch, wt, nf, w, type))

    return nothing
end

"""
    _denoise_dwd(s; <keyword arguments>)

Perform threshold denoising using discrete wavelet decomposition (DWD).

# Arguments

- `s::AbstractVector`: signal vector
- `wt<:DiscreteWavelet=wavelet(WT.haar)`: discrete wavelet, see Wavelets.jl documentation for the list of available wavelets
- `l::Int64=0`: decomposition level; `0` uses the maximum available level (`maxtransformlevels(s)`); must be ≤ `maxtransformlevels(s)`
- `dnt<:DNFT=VisuShrink(SoftTH(), 1.0)`: threshold type and threshold in units of the noise level (estimated from the finest detail coefficients), see Wavelets.jl documentation for the list of available threshold types; default: soft threshold of 1 × the noise level (the universal threshold of a signal of `n` samples is `VisuShrink(n)`)
- `smooth::Symbol=:regular`: smoothing method (dyadic signal lengths only; other lengths are denoised with the default method):
    - `:regular`: threshold all coefficients
    - `:undersmooth`: do not threshold the lowest-frequency subspace

# Returns

- `Vector{Float64}`: denoised signal
"""
function _denoise_dwd(
    s::AbstractVector;
    wt::T1 = wavelet(WT.haar),
    l::Int64 = 0,
    dnt::T2 = VisuShrink(SoftTH(), 1.0),
    smooth::Symbol = :regular,
)::Vector{Float64} where {T1 <: DiscreteWavelet, T2 <: DNFT}
    # validate
    _check_var(smooth, [:regular, :undersmooth], "smooth")

    l <= maxtransformlevels(s) ||
        throw(ArgumentError("l must be ≤ $(maxtransformlevels(s))."))
    l == 0 && (l = maxtransformlevels(s))

    if smooth === :undersmooth && isdyadic(length(s))
        # the first length(s) / 2^l coefficients are the lowest-frequency subspace
        dc = dwt(s, wt, l)
        n = length(s) >> l
        @views Wavelets.threshold!(
            dc[(n + 1):end], dnt.th, Wavelets.noisest(s, wt) * dnt.t,
        )
        return idwt(dc, wt, l)
    end

    return Wavelets.denoise(s, wt; L = l, dnt = dnt)
end

"""
    _denoise_dwd(s; <keyword arguments>)

Perform threshold denoising using discrete wavelet decomposition (DWD) for a 3-D signal array.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `wt<:DiscreteWavelet`: discrete wavelet, e.g. `wt = wavelet(WT.haar)`; see Wavelets.jl documentation for the list of available wavelets
- `l::Int64=0`: decomposition level; `0` uses the maximum available level (`maxtransformlevels(s)`); must be ≤ `maxtransformlevels(s)`
- `dnt<:DNFT=VisuShrink(SoftTH(), 1.0)`: threshold type and threshold in units of the noise level (estimated from the finest detail coefficients), see Wavelets.jl documentation for the list of available threshold types; default: soft threshold of 1 × the noise level (the universal threshold of a signal of `n` samples is `VisuShrink(n)`)
- `smooth::Symbol=:regular`: smoothing method:
    - `:regular`: threshold all coefficients
    - `:undersmooth`: do not threshold the lowest-frequency subspace

# Returns

- `Array{Float64, 3}`: denoised signal array
"""
function _denoise_dwd(
    s::AbstractArray;
    wt::T1 = wavelet(WT.haar),
    l::Int64 = 0,
    dnt::T2 = VisuShrink(SoftTH(), 1.0),
    smooth::Symbol = :regular,
)::Array{Float64, 3} where {T1 <: DiscreteWavelet, T2 <: DNFT}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    # pre-allocate output
    s_new = similar(s, Float64)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        s_new[ch_idx, :, ep_idx] = _denoise_dwd(
            @view(s[ch_idx, :, ep_idx]),
            wt = wt,
            l = l,
            dnt = dnt,
            smooth = smooth,
        )
    end

    return s_new
end

"""
    denoise_dwd(obj; <keyword arguments>)

Perform denoising using discrete wavelet decomposition (DWD) on selected channels of a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `wt<:DiscreteWavelet`: discrete wavelet, e.g. `wt = wavelet(WT.haar)`; see Wavelets.jl documentation for the list of available wavelets
- `l::Int64=0`: decomposition level; `0` uses the maximum available level (`maxtransformlevels(s)`); must be ≤ `maxtransformlevels(s)`
- `dnt<:DNFT=VisuShrink(SoftTH(), 1.0)`: threshold type and threshold in units of the noise level (estimated from the finest detail coefficients), see Wavelets.jl documentation for the list of available threshold types; default: soft threshold of 1 × the noise level (the universal threshold of a signal of `n` samples is `VisuShrink(n)`)
- `smooth::Symbol=:regular`: smoothing method:
    - `:regular`: threshold all coefficients
    - `:undersmooth`: do not threshold the lowest-frequency subspace

# Returns

- `NeuroAnalyzer.NEURO`: new object with denoised channels

# See also

`denoise_cwd()`, `denoise_fft()`, `denoise_wien()`

# Examples

```julia
using Wavelets
# the number of samples must be divisible by a power of 2, e.g. 8 s at 256 Hz: 2048 samples
e = epoch(eeg; ep_len = 8)
e = denoise_dwd(e; ch = "eeg", wt = wavelet(WT.db4))
```
"""
function denoise_dwd(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    wt::T1 = wavelet(WT.haar),
    l::Int64 = 0,
    dnt::T2 = VisuShrink(SoftTH(), 1.0),
    smooth::Symbol = :regular,
)::NA.NEURO where {T1 <: DiscreteWavelet, T2 <: DNFT}
    obj_new = deepcopy(obj)
    denoise_dwd!(obj_new; ch = ch, wt = wt, l = l, dnt = dnt, smooth = smooth)

    return obj_new
end

"""
    denoise_dwd!(obj; <keyword arguments>)

Perform denoising using discrete wavelet decomposition (DWD) in-place on selected channels of a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `wt<:DiscreteWavelet`: discrete wavelet, e.g. `wt = wavelet(WT.haar)`; see Wavelets.jl documentation for the list of available wavelets
- `l::Int64=0`: decomposition level; `0` uses the maximum available level (`maxtransformlevels(s)`); must be ≤ `maxtransformlevels(s)`
- `dnt<:DNFT=VisuShrink(SoftTH(), 1.0)`: threshold type and threshold in units of the noise level (estimated from the finest detail coefficients), see Wavelets.jl documentation for the list of available threshold types; default: soft threshold of 1 × the noise level (the universal threshold of a signal of `n` samples is `VisuShrink(n)`)
- `smooth::Symbol=:regular`: smoothing method:
    - `:regular`: threshold all coefficients
    - `:undersmooth`: do not threshold the lowest-frequency subspace

# Returns

- `Nothing`

# See also

`denoise_cwd()`, `denoise_fft()`, `denoise_wien()`

# Examples

```julia
using Wavelets
# the number of samples must be divisible by a power of 2, e.g. 8 s at 256 Hz: 2048 samples
e = epoch(eeg; ep_len = 8)
denoise_dwd!(e; ch = "eeg", wt = wavelet(WT.db4))
```
"""
function denoise_dwd!(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    wt::T1 = wavelet(WT.haar),
    l::Int64 = 0,
    dnt::T2 = VisuShrink(SoftTH(), 1.0),
    smooth::Symbol = :regular,
)::Nothing where {T1 <: DiscreteWavelet, T2 <: DNFT}
    if l == 0
        l = maxtransformlevels(obj.data[1, :, 1])
        _info("Calculating DWD using maximum level: $l")
    end

    # resolve channel names to integer indices
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    obj.data[ch, :, :] =
        @views _denoise_dwd(obj.data[ch, :, :], wt = wt, l = l, dnt = dnt, smooth = smooth)
    _history!(obj, "denoise_dwd", (; ch, wt, l, dnt, smooth))

    return nothing
end
