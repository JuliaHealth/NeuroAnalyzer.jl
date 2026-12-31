export generate_window
export generate_sine
export generate_cosine
export generate_csine
export generate_sinc
export generate_morlet
export generate_gaussian
export generate_noise
export generate_signal
export generate_morlet_fwhm
export generate_square
export generate_triangle

"""
    generate_window(type, n; <keyword arguments>)

Return an `n`-point symmetric window of the given type.

# Arguments

- `type::Symbol`: window type:
    - `:hann`: Hann
    - `:bh`: Blackman-Harris
    - `:bohman`: Bohman
    - `:flat`: Flat-top
    - `:bn`: Blackman-Nuttall
    - `:nutall`: Nuttall
    - `:triangle`: symmetric triangle, linear ramp up to the centre and down again (left half ↑, right half ↓)
    - `:exp`: symmetric reciprocal decay from the centre, `1/k` for the `k`-th sample from the centre (left half ↑, right half ↓)
- `n::Int64`: window length in samples; must be ≥ 1
- `even::Bool=false`: if `true`, and `n` is odd, increment `n` by 1 to enforce even length

# Returns

- `Vector{Float64}`: generated window of length `n` (or `n + 1` if `even=true` and `n` was odd)

# See also

`taper()`

# Examples

```julia
w = generate_window(:hann, 256)
```
"""
function generate_window(
    type::Symbol,
    n::Int64;
    even::Bool = false,
)::Vector{Float64}
    # validate
    _check_var(type, [:hann, :bh, :bohman, :flat, :bn, :nutall, :triangle, :exp], "type")
    n >= 1 || throw(ArgumentError("n must be ≥ 1."))

    even && mod(n, 2) != 0 && (n += 1)
    # a single-point window is just its peak value (range(0, 1, 1) is not defined)
    n == 1 && return [1.0]
    t = range(0, 1, n)

    if type === :hann

        # Standard Hann window: 0.5 × (1 − cos(2πt))
        return @. 0.5 * (1 - cos(2 * pi * t))

    elseif type === :bh

        # Blackman-Harris 4-term window
        return @. 0.35875 - 0.48829 * cos(2 * pi * t) + 0.14128 * cos(4 * pi * t) -
                  0.01168 * cos(6 * pi * t)

    elseif type === :bohman

        # Bohman window (product of triangle and sinc)
        return @. (1 - abs(t * 2 - 1)) * cos(pi * abs(t * 2 - 1)) +
                  (1 / pi) * sin(pi * abs(t * 2 - 1))

    elseif type === :flat

        # Flat-top 5-term window (minimises amplitude error)
        return @. 0.21557 - 0.41663 * cos(2 * pi * t) + 0.27726 * cos(4 * pi * t) -
                  0.08357 * cos(6 * pi * t) + 0.00694 * cos(8 * pi * t)

    elseif type === :bn

        # Blackman-Nuttall 4-term window
        return @. 0.3635819 - 0.4891775 * cos(2 * pi * t) + 0.1365995 * cos(4 * pi * t) -
                  0.0106411 * cos(6 * pi * t)

    elseif type === :nutall

        # Nuttall 4-term window
        return @. 0.355768 - 0.487396 * cos(2 * pi * t) + 0.144232 * cos(4 * pi * t) -
                  0.012604 * cos(6 * pi * t)

    elseif type === :triangle

        # symmetric triangle: linear ramp up to the midpoint, then ramp down
        w = Float64.(min.(1:n, n:-1:1))
        return w ./ maximum(w)

    elseif type === :exp

        # symmetric exponential: decaying from center outwards
        w = ones(n)
        if mod(n, 2) == 0
            @inbounds for idx = 1:(n ÷ 2)
                w[idx] = 1 / idx
            end
            w[1:((n ÷ 2))] = reverse(w[1:((n ÷ 2))])
            w[((n ÷ 2) + 1):n] = reverse(w[1:(n ÷ 2)])
        else
            @inbounds for idx = 1:((n ÷ 2) + 1)
                w[idx] = 1 / idx
            end
            w[1:((n ÷ 2) + 1)] = reverse(w[1:((n ÷ 2) + 1)])
            w[((n ÷ 2) + 2):n] = reverse(w[1:(n ÷ 2)])
        end
        return w
    end
end

"""
    generate_sine(f, t, a, p)

Generate a sine wave.

Computes `a × sin(2πft + φ)` where `φ = deg2rad(p)`.

# Arguments

- `f::Real`: frequency in Hz
- `t::AbstractVector`: time vector in seconds
- `a::Real=1`: amplitude; the signal ranges over `[-a, +a]`
- `p::Real=0`: phase shift in degrees

# Returns

- `Vector{Float64}`: sine wave sampled at the points in `t`

# See also

`generate_cosine()`, `generate_csine()`

# Examples

```julia
t = 0:(1 / 256):1
s = generate_sine(10, t, 2)
```
"""
function generate_sine(
    f::Real,
    t::AbstractVector,
    a::Real = 1,
    p::Real = 0,
)::Vector{Float64}
    return @. a * sin(2 * pi * f * t + deg2rad(p))
end

"""
    generate_cosine(f, t, a, p)

Generate a cosine wave.

Computes `a × cos(2πft + φ)` where `φ = deg2rad(p)`.

# Arguments

- `f::Real`: frequency in Hz
- `t::AbstractVector`: time vector in seconds
- `a::Real=1`: amplitude; the signal ranges over `[-a, +a]`
- `p::Real=0`: phase shift in degrees

# Returns

- `Vector{Float64}`: cosine wave sampled at the points in `t`

# See also

`generate_sine()`, `generate_csine()`
"""
function generate_cosine(
    f::Real,
    t::AbstractVector,
    a::Real = 1,
    p::Real = 0,
)::Vector{Float64}
    return @. a * cos(2 * pi * f * t + deg2rad(p))
end

"""
    generate_csine(f, t, a)

Generate a complex sine wave (complex exponential).

Computes `a × exp(i × 2πft)`.

# Arguments

- `f::Real`: frequency in Hz
- `t::AbstractVector`: time vector in seconds
- `a::Real=1`: amplitude; the signal ranges over `[-a, +a]`

# Returns

- `Vector{ComplexF64}`: complex exponential sampled at the points in `t`

# See also

`generate_cosine()`, `generate_sine()`
"""
function generate_csine(
    f::Real,
    t::AbstractVector,
    a::Real = 1,
)::Vector{ComplexF64}
    return @. a * exp(1im * 2 * pi * f * t)
end

"""
    generate_sinc(t; <keyword arguments>)

Generate a sinc function.

Produces either the normalized (`sin(2πf(t−peak)) / (π(t−peak))`) or unnormalized (`sin(2f(t−peak)) / (t−peak)`) sinc. At `t = peak` the exact limit (`2f` in both cases) is used.

# Arguments

- `t::AbstractVector=-2:0.01:2`: time vector
- `f::Real=1.0`: frequency in Hz
- `peak::Real=0`: time of the sinc peak (location of the singularity)
- `norm::Bool=true`: if `true`, generate the normalized sinc; otherwise generate the unnormalized sinc

# Returns

- `Vector{Float64}`: sinc function sampled at the points in `t`

# See also

`generate_square()`, `generate_triangle()`
"""
function generate_sinc(
    t::AbstractVector = -2:0.01:2;
    f::Real = 1.0,
    peak::Real = 0,
    norm::Bool = true,
)::Vector{Float64}
    s = if norm
        (@. sin(2 * pi * f * (t - peak)) / (pi * (t - peak)))
    else
        (@. sin(2 * f * (t - peak)) / (t - peak))
    end

    # resolve the singularity at t == peak (0/0) with its exact limit
    s[t .== peak] .= 2 * f

    return s
end

"""
    generate_morlet(fs, f, t; <keyword arguments>)

Generate a Morlet wavelet.

The wavelet is the product of a complex (or real) sine wave at frequency `f` and a Gaussian envelope whose width is determined by `ncyc`. The time axis spans `−t : 1/fs : t`.

# Arguments

- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `f::Real`: centre frequency in Hz; must be ≥ 0
- `t::Real=1`: half-length of the wavelet in seconds; must be > 0
- `ncyc::Int64=5`: number of cycles; controls the Gaussian width; must be ≥ 1
- `complex::Bool=false`: if `true`, return a complex Morlet; otherwise return the real part only

# Returns

- `Union{Vector{Float64}, Vector{ComplexF64}}`: Morlet wavelet of length `length(-t:1/fs:t)`

# See also

`generate_gaussian()`, `generate_morlet_fwhm()`

# Examples

```julia
w = generate_morlet(256, 10, 1; ncyc = 7, complex = true)
```
"""
function generate_morlet(
    fs::Int64,
    f::Real,
    t::Real = 1;
    ncyc::Int64 = 5,
    complex::Bool = false,
)::Union{Vector{Float64}, Vector{ComplexF64}}

    # validate
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))
    ncyc >= 1 || throw(ArgumentError("ncyc must be ≥ 1."))
    t > 0 || throw(ArgumentError("t must be > 0."))

    tvec = (-t):(1 / fs):t
    sin_wave = @. exp(im * 2 * pi * f * tvec)
    g = generate_gaussian(fs, f, t; ncyc = ncyc)

    return @. complex ? sin_wave * g : real(sin_wave) * g
end

"""
    generate_gaussian(fs, f, t; <keyword arguments>)

Generate a Gaussian envelope.

The standard deviation of the Gaussian is `σ = ncyc / (2πf)`. The time axis spans `−t : 1/fs : t`.

# Arguments

- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `f::Real`: frequency in Hz; must be ≥ 0; determines the Gaussian width via `σ = ncyc / (2πf)` (`f = 0` gives a flat envelope)
- `t::Real=1`: half-length of the time axis in seconds; must be > 0
- `ncyc::Int64=5`: number of cycles; controls the width (SD) of the Gaussian; must be ≥ 1
- `a::Real=1.0`: peak amplitude

# Returns

- `Vector{Float64}`: Gaussian envelope of length `length(-t:1/fs:t)`

# See also

`generate_morlet()`, `generate_morlet_fwhm()`
"""
function generate_gaussian(
    fs::Int64,
    f::Real,
    t::Real = 1;
    ncyc::Int64 = 5,
    a::Real = 1.0,
)::Vector{Float64}

    # validate
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))
    # f = 0 is allowed: σ = ∞, i.e. a flat envelope (the DC limit)
    f >= 0 || throw(ArgumentError("f must be ≥ 0."))
    ncyc >= 1 || throw(ArgumentError("ncyc must be ≥ 1."))
    t > 0 || throw(ArgumentError("t must be > 0."))

    # time points
    tvec = (-t):(1 / fs):t
    # Gaussian SD: wider for more cycles
    s = ncyc / (2 * pi * f)

    return @. a * exp(-0.5 * (tvec / s)^2)
end

"""
    generate_noise(n, a; <keyword arguments>)

Generate a noise signal.

The raw noise is normalized to `[−1, 1]` and then scaled by `a`.

# Arguments

- `n::Int64`: number of samples; must be ≥ 1
- `a::Real=1.0`: amplitude; the output ranges over `[-a, +a]`
- `type::Symbol=:whiten`: noise type:
    - `:whiten`: white noise (normally distributed)
    - `:whiteu`: white noise (uniformly distributed)
    - `:pink`: pink noise (power spectral density ∝ 1/f)
- `rng::AbstractRNG=Random.default_rng()`: random number generator (e.g. `Random.Xoshiro(1)` for reproducible results)

# Returns

- `Vector{Float64}`: noise signal of length `n`

# See also

`generate_signal()`

# Examples

```julia
s = generate_noise(2560, 10; type = :pink)
```
"""
function generate_noise(
    n::Int64,
    a::Real = 1.0;
    type::Symbol = :whiten,
    rng::AbstractRNG = Random.default_rng(),
)::Vector{Float64}

    # validate
    _check_var(type, [:whiten, :whiteu, :pink], "type")
    n >= 1 || throw(ArgumentError("n must be ≥ 1."))

    if type === :whiten
        s = randn(rng, n)
    elseif type === :whiteu
        s = rand(rng, n)
    elseif type === :pink
        # spectral coloring of white noise: scaling the amplitude of bin k by 1/√k
        # gives power ∝ 1/f; the DC bin (k = 0) is left unchanged
        spec = rfft(randn(rng, n))
        spec[2:end] ./= sqrt.(1:(length(spec) - 1))
        s = irfft(spec, n)
    end

    return _normalize_minmax(s) .* a
end

"""
    generate_signal(n, a; <keyword arguments>)

Generate a random walk signal based on cumulative normally distributed noise.

The cumulative sum introduces temporal autocorrelation, producing a Brownian-motion–like signal. The result is normalized to `[−1, 1]` and scaled by `a`.

# Arguments

- `n::Int64`: number of samples; must be ≥ 1
- `a::Real=1.0`: amplitude; the output ranges over `[-a, +a]`
- `rng::AbstractRNG=Random.default_rng()`: random number generator (e.g. `Random.Xoshiro(1)` for reproducible results)

# Returns

- `Vector{Float64}`: random walk signal of length `n`

# See also

`generate_noise()`
"""
function generate_signal(
    n::Int64,
    a::Real = 1.0;
    rng::AbstractRNG = Random.default_rng(),
)::Vector{Float64}

    # validate
    n >= 1 || throw(ArgumentError("n must be ≥ 1."))

    s = cumsum(randn(rng, n))

    return _normalize_minmax(s) .* a
end

"""
    generate_morlet_fwhm(fs, f, t; <keyword arguments>)

Generate a complex Morlet wavelet parameterized by full-width at half-maximum (FWHM).

Uses the FWHM-based Gaussian envelope `exp(−4 ln 2 × t² / h²)` instead of a cycle-count parameter, providing more intuitive control over time–frequency resolution.

# Arguments

- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `f::Real`: centre frequency in Hz
- `t::Real=1`: half-length of the wavelet in seconds; must be > 0
- `h::Float64=0.25`: full-width at half-maximum of the Gaussian envelope in seconds; must be > 0

# Returns

- `Vector{ComplexF64}`: complex Morlet wavelet of length `length(-t:1/fs:t)`

# See also

`generate_gaussian()`, `generate_morlet()`

# References

1. Cohen MX. A better way to define and describe Morlet wavelets for time-frequency analysis. NeuroImage. 2019 Oct;199:81–6.
"""
function generate_morlet_fwhm(
    fs::Int64,
    f::Real,
    t::Real = 1;
    h::Float64 = 0.25,
)::Vector{ComplexF64}

    # validate
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))
    t > 0 || throw(ArgumentError("t must be > 0."))
    h > 0 || throw(ArgumentError("h must be > 0."))

    # time points
    tvec = (-t):(1 / fs):t

    return @. exp(2 * 1im * π * f * tvec) * exp((-4 * log(2) * tvec^2) / h^2)
end

"""
    generate_square(t, a, p; <keyword arguments>)

Generate a square wave.

# Arguments

- `t::AbstractVector`: time vector
- `a::Real`: amplitude scaling factor
- `p::Real`: phase (horizontal shift of the wave) = duty cycle
- `w::Real=1`: width = duty-cycle threshold; samples where `mod(p + t, 2) > w` are high
- `offset::Real=0`: vertical amplitude offset

# Returns

- `Vector{Float64}`: square wave sampled at the points in `t`

# See also

`generate_triangle()`, `generate_sinc()`
"""
function generate_square(
    t::AbstractVector,
    a::Real,
    p::Real;
    w::Real = 1,
    offset::Real = 0,
)::Vector{Float64}
    return @. offset + a * (mod(p + t, 2) > w)
end

"""
    generate_triangle(t, a)

Generate a triangle wave.

Computes `a × |mod(t, 2) − 1|`, which produces a symmetric triangle wave with period 2 and amplitude `a`.

# Arguments

- `t::AbstractVector`: time vector
- `a::Real=1`: amplitude scaling factor

# Returns

- `Vector{Float64}`: triangle wave sampled at the points in `t`

# See also

`generate_square()`, `generate_sinc()`
"""
function generate_triangle(
    t::AbstractVector,
    a::Real = 1,
)::Vector{Float64}
    return @. a * abs(mod(t, 2) - 1)
end
