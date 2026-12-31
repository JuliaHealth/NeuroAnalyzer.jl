export denoise
export denoise!

# methods of denoise() and their arguments (besides `ch` and `method`)
const _DENOISE_ARGS = (
    wien = (:ref, :fsmooth),
    dwd = (:wt, :l, :dnt, :smooth),
    cwd = (:nf, :w, :wt, :type),
    fft = (:pad, :t),
)

"""
    denoise(obj; <keyword arguments>)

Denoise selected channels of a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `method::Symbol`: denoising method:
    - `:wien`: Wiener filter that keeps the signal common to the channels (or to the epochs)
    - `:dwd`: thresholding of the coefficients of the discrete wavelet decomposition
    - `:cwd`: removal of a frequency band in the continuous wavelet domain
    - `:fft`: removal of the frequencies with the highest power

Arguments of `:wien`:

- `ref::Symbol=:channels`: reference:
    - `:channels`: mean of the selected channels (in each epoch); requires ≥ 2 channels
    - `:epochs`: mean of the epochs of each channel; requires ≥ 2 epochs
- `fsmooth::Real=2`: width (Hz) of the moving average smoothing the power spectra; `0` for no smoothing

Arguments of `:dwd`:

- `wt<:DiscreteWavelet=wavelet(WT.haar)`: discrete wavelet; see Wavelets.jl documentation for the list of available wavelets
- `l::Int64=0`: decomposition level; `0` uses the maximum available level (`maxtransformlevels(s)`); must be ≤ `maxtransformlevels(s)`
- `dnt<:DNFT=VisuShrink(SoftTH(), 1.0)`: threshold type and threshold in units of the noise level (estimated from the finest detail coefficients), see Wavelets.jl documentation for the list of available threshold types; default: soft threshold of 1 × the noise level (the universal threshold of a signal of `n` samples is `VisuShrink(n)`)
- `smooth::Symbol=:regular`: smoothing method:
    - `:regular`: threshold all coefficients
    - `:undersmooth`: do not threshold the lowest-frequency subspace

Arguments of `:cwd`:

- `nf::Real`: noise frequency to suppress in Hz; must be in `[1, fs/2]`
- `w::Int64=5`: half-width of the suppression band in Hz; the zeroed region is `[nf − w, nf + w]`
- `wt<:CWT=wavelet(Morlet(2π), β=1)`: wavelet (β = 1: more scales per octave than the `cwd()` default, for a more accurate reconstruction); see ContinuousWavelets.jl documentation for the list of available wavelets
- `type::Symbol=:pd`: reconstruction method:
    - `:pd`: PenroseDelta (default; most accurate)
    - `:nd`: NaiveDelta
    - `:df`: DualFrames

Arguments of `:fft`:

- `pad::Int64=0`: number of zeros to append before FFT; must be ≥ 0
- `t::Real=0`: power spectral density threshold; components with power > `t` are zeroed; if `t = 0`, the mean power across all frequency bins is used

# Returns

- `NeuroAnalyzer.NEURO`: new object with denoised channels

# Notes

- `:wien`: the reference is the mean of the selected channels in each epoch (`ref = :channels`) or the mean of the epochs of each channel (`ref = :epochs`, e.g. the ERP). The noise of each signal is its difference from the reference. At each frequency, the signal is multiplied by `Ŝ / (Ŝ + N)`, where `Ŝ` is the power of the common signal (power of the reference minus the noise left in it) and `N` the noise power of the signal: frequencies at which the signal follows the reference are kept, frequencies dominated by activity not shared with the reference are attenuated. The filter does not shift the phase.
- `:cwd`: the inverse decomposition is approximate and not strictly band-limited: check the result, as a narrow band may be removed only partially.

# See also

`smooth()`, `filter()`, `remove_powerline()`, `artrem_cwd()`

# Examples

```julia
eeg = denoise(eeg; ch = "eeg", method = :wien)
# 45-55 Hz
eeg = denoise(eeg; ch = "eeg", method = :cwd, nf = 50, w = 5)
# :dwd: the number of samples must be divisible by a power of 2, e.g. 8 s at 256 Hz: 2048 samples
using Wavelets
e = epoch(eeg; ep_len = 8)
e = denoise(e; ch = "eeg", method = :dwd, wt = wavelet(WT.db4))
```
"""
function denoise(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    method::Symbol,
    kwargs...,
)::NA.NEURO
    obj_new = deepcopy(obj)
    denoise!(obj_new; ch, method, kwargs...)

    return obj_new
end

"""
    denoise!(obj; <keyword arguments>)

Denoise selected channels of a NEURO object in-place.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `method::Symbol`: denoising method:
    - `:wien`: Wiener filter that keeps the signal common to the channels (or to the epochs)
    - `:dwd`: thresholding of the coefficients of the discrete wavelet decomposition
    - `:cwd`: removal of a frequency band in the continuous wavelet domain
    - `:fft`: removal of the frequencies with the highest power

Arguments of `:wien`:

- `ref::Symbol=:channels`: reference:
    - `:channels`: mean of the selected channels (in each epoch); requires ≥ 2 channels
    - `:epochs`: mean of the epochs of each channel; requires ≥ 2 epochs
- `fsmooth::Real=2`: width (Hz) of the moving average smoothing the power spectra; `0` for no smoothing

Arguments of `:dwd`:

- `wt<:DiscreteWavelet=wavelet(WT.haar)`: discrete wavelet; see Wavelets.jl documentation for the list of available wavelets
- `l::Int64=0`: decomposition level; `0` uses the maximum available level (`maxtransformlevels(s)`); must be ≤ `maxtransformlevels(s)`
- `dnt<:DNFT=VisuShrink(SoftTH(), 1.0)`: threshold type and threshold in units of the noise level (estimated from the finest detail coefficients), see Wavelets.jl documentation for the list of available threshold types; default: soft threshold of 1 × the noise level (the universal threshold of a signal of `n` samples is `VisuShrink(n)`)
- `smooth::Symbol=:regular`: smoothing method:
    - `:regular`: threshold all coefficients
    - `:undersmooth`: do not threshold the lowest-frequency subspace

Arguments of `:cwd`:

- `nf::Real`: noise frequency to suppress in Hz; must be in `[1, fs/2]`
- `w::Int64=5`: half-width of the suppression band in Hz; the zeroed region is `[nf − w, nf + w]`
- `wt<:CWT=wavelet(Morlet(2π), β=1)`: wavelet (β = 1: more scales per octave than the `cwd()` default, for a more accurate reconstruction); see ContinuousWavelets.jl documentation for the list of available wavelets
- `type::Symbol=:pd`: reconstruction method:
    - `:pd`: PenroseDelta (default; most accurate)
    - `:nd`: NaiveDelta
    - `:df`: DualFrames

Arguments of `:fft`:

- `pad::Int64=0`: number of zeros to append before FFT; must be ≥ 0
- `t::Real=0`: power spectral density threshold; components with power > `t` are zeroed; if `t = 0`, the mean power across all frequency bins is used

# Returns

- `Nothing`

# Notes

- `:wien`: the reference is the mean of the selected channels in each epoch (`ref = :channels`) or the mean of the epochs of each channel (`ref = :epochs`, e.g. the ERP). The noise of each signal is its difference from the reference. At each frequency, the signal is multiplied by `Ŝ / (Ŝ + N)`, where `Ŝ` is the power of the common signal (power of the reference minus the noise left in it) and `N` the noise power of the signal: frequencies at which the signal follows the reference are kept, frequencies dominated by activity not shared with the reference are attenuated. The filter does not shift the phase.
- `:cwd`: the inverse decomposition is approximate and not strictly band-limited: check the result, as a narrow band may be removed only partially.

# See also

`smooth()`, `filter()`, `remove_powerline()`, `artrem_cwd()`

# Examples

```julia
denoise!(eeg; ch = "eeg", method = :wien)
# 45-55 Hz
denoise!(eeg; ch = "eeg", method = :cwd, nf = 50, w = 5)
# :dwd: the number of samples must be divisible by a power of 2, e.g. 8 s at 256 Hz: 2048 samples
using Wavelets
e = epoch(eeg; ep_len = 8)
denoise!(e; ch = "eeg", method = :dwd, wt = wavelet(WT.db4))
```
"""
function denoise!(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    method::Symbol,
    kwargs...,
)::Nothing
    _check_method_args("denoise", _DENOISE_ARGS, method, kwargs)
    method === :wien && return _denoise_wien!(obj; ch, kwargs...)
    method === :dwd && return _denoise_dwd!(obj; ch, kwargs...)
    method === :cwd && return _denoise_cwd!(obj; ch, kwargs...)
    return _denoise_fft!(obj; ch, kwargs...)
end
