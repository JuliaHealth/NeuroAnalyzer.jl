export cpsd

"""
    _cpsd(s1, s2; <keyword arguments>)

Calculate the complex cross power spectral density (CPSD) between two 1-D signal vectors via one of three estimators:

- `:mt`: multi-taper (DSP.mt_cross_power_spectra)
- `:fft`: single-window FFT
- `:stft`: segmented FFT averaged over overlapping windows

# Arguments

- `s1::AbstractVector`: signal vector
- `s2::AbstractVector`: signal vector
- `method::Symbol=:mt`: method used to calculate CPSD:
    - `:mt`: multi-tapered cross-power spectra
    - `:fft`: fast Fourier transformation
    - `:stft`: short-time Fourier transformation
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `flim::Tuple{Real, Real}=(0, fs / 2)`: frequency limits
- `demean::Bool=false`: if true, the channel-wise mean will be subtracted from the input signals before the cross spectral powers are computed
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `wlen::Int64=fs`: window length in samples (default = 1 second); used by `:welch` and `:stft`
- `wstep::Int64=min(round(Int64, wlen * 0.90), wlen - 1)`: step between window starts
- `w::Bool=true`: if `true`, apply Hanning window; ignored when `method=:mt`

# Returns

Named tuple:

- `pxy::Vector{ComplexF64}`: cross-power spectrum
- `f::Vector{Float64}`: frequencies
"""
function _cpsd(
    s1::AbstractVector,
    s2::AbstractVector;
    method::Symbol = :mt,
    fs::Int64,
    flim::Tuple{Real, Real} = (0, fs / 2),
    demean::Bool = false,
    nt::Int64 = 7,
    wlen::Int64 = fs,
    wstep::Int64 = round(Int64, wlen * 0.9),
    w::Bool = true,
)::@NamedTuple{
    pxy::Vector{ComplexF64},
    f::Vector{Float64},
}
    # validate
    _check_var(method, [:mt, :fft, :stft], "method")
    s1, s2 = _veqlen(s1, s2)
    nt >= 1 || throw(ArgumentError("nt must be ≥ 1."))
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))
    wlen <= length(s1) || throw(ArgumentError("wlen must be ≤ $(length(s1))."))
    wlen >= 2 || throw(ArgumentError("wlen must be ≥ 2."))
    wstep < wlen || throw(ArgumentError("wstep must be < $(wlen)."))
    wstep >= 0 || throw(ArgumentError("wstep must be ≥ 0."))
    _check_tuple(flim, (0, fs / 2), "flim")

    n_samples = length(s1)

    if method === :mt

        # ignore Hanning window (DPSS Slepian tapers will be applied)

        # stack signals as rows
        s = hcat(s1, s2)'

        # compute the full cross-power spectra matrix.
        pxy_mt = DSP.mt_cross_power_spectra(
            s;
            fs = fs,
            demean = demean,
            nfft = nextfastfft(n_samples),
            nw = ((nt + 1) ÷ 2),
            ntapers = nt,
        )
        f = DSP.freq(pxy_mt)
        pxy = DSP.power(pxy_mt)

        # trim to the requested frequency band.
        f1_idx = vsearch(flim[1], f)
        f2_idx = vsearch(flim[2], f)
        f = f[f1_idx:f2_idx]

        # extract the s1→s2 cross-spectrum (off-diagonal element [1,2])
        pxy = pxy[1, 2, f1_idx:f2_idx]

    elseif method === :stft

        # segment the signals into overlapping windows
        chunks_idx = _fchunks(length(s1); wlen = wlen, wstep = wstep)
        nfft = nextpow(2, wlen)
        pxy = zeros(ComplexF64, nfft)
        # apply Hanning window (or unit window)
        win = w ? hanning(wlen) : ones(wlen)

        for idx in axes(chunks_idx, 1)
            r = chunks_idx[idx, 1]:chunks_idx[idx, 2]
            s1_tmp = demean ? _remove_dc(@view(s1[r])) : @view(s1[r])
            s2_tmp = demean ? _remove_dc(@view(s2[r])) : @view(s2[r])
            # FFT each segment
            # zero-pad to next power of 2, normalize by window length
            ss1 = fft0(s1_tmp .* win, nfft - wlen) / wlen
            ss2 = fft0(s2_tmp .* win, nfft - wlen) / wlen
            # accumulate: CPSD = conj(S1) * S2 for each segment
            pxy .+= conj.(ss1) .* ss2
        end

        # average cross-power over all segments
        pxy /= size(chunks_idx, 1)

        f = freqs(nfft, fs)[1]

        # trim to the requested frequency band
        f1_idx = vsearch(flim[1], f)
        f2_idx = vsearch(flim[2], f)
        f = f[f1_idx:f2_idx]
        pxy = pxy[f1_idx:f2_idx]

    elseif method === :fft

        # apply Hanning window (or unit window)
        win = w ? hanning(n_samples) : ones(n_samples)
        if demean
            s1_tmp = _remove_dc(s1) .* win
            s2_tmp = _remove_dc(s2) .* win
        else
            s1_tmp = s1 .* win
            s2_tmp = s2 .* win
        end
        # FFT each signal
        ss1 = fft0(s1_tmp, nextfastfft(n_samples) - n_samples) / n_samples
        ss2 = fft0(s2_tmp, nextfastfft(n_samples) - n_samples) / n_samples
        f, _ = freqs(nextfastfft(n_samples), fs)
        # CPSD = conj(S1) * S2
        pxy = conj.(ss1) .* ss2

        # trim to the requested frequency band
        f1_idx = vsearch(flim[1], f)
        f2_idx = vsearch(flim[2], f)
        f = f[f1_idx:f2_idx]
        pxy = pxy[f1_idx:f2_idx]
    end

    return (; pxy, f)
end

"""
    _cpsd(s1, s2; <keyword arguments>)

Calculate the complex cross power spectral density (CPSD) between two 3-D signal arrays via one of three estimators:

- `:mt`: multi-taper (DSP.mt_cross_power_spectra)
- `:fft`: single-window FFT
- `:stft`: segmented FFT averaged over overlapping windows

# Arguments

- `s1::AbstractArray`: signal array, shape (channels, samples, epochs)
- `s2::AbstractArray`: signal array, shape (channels, samples, epochs)
- `method::Symbol=:mt`: method used to calculate CPSD:
    - `:mt`: multi-tapered cross-power spectra
    - `:fft`: fast Fourier transformation
    - `:stft`: short-time Fourier transformation
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `flim::Tuple{Real, Real}=(0, fs / 2)`: frequency limits
- `demean::Bool=false`: if true, the channel-wise mean will be subtracted from the input signals before the cross spectral powers are computed
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `wlen::Int64=fs`: window length in samples (default = 1 second); used by `:welch` and `:stft`
- `wstep::Int64=min(round(Int64, wlen * 0.90), wlen - 1)`: step between window starts
- `w::Bool=true`: if `true`, apply Hanning window

# Returns

Named tuple:

- `pxy::Array{ComplexF64, 3}`: cross-power spectrum, shape `(channels, frequencies, epochs)`
- `f::Vector{Float64}`: frequencies
"""
function _cpsd(
    s1::AbstractArray,
    s2::AbstractArray;
    method::Symbol = :mt,
    fs::Int64,
    flim::Tuple{Real, Real} = (0, fs / 2),
    demean::Bool = false,
    nt::Int64 = 7,
    wlen::Int64 = fs,
    wstep::Int64 = round(Int64, wlen * 0.9),
    w::Bool = true,
)::@NamedTuple{
    pxy::Array{ComplexF64, 3},
    f::Vector{Float64},
}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s1)
    _chk3d(s2)
    # validate
    size(s1) == size(s2) || throw(ArgumentError("s1 and s2 must have the same size."))

    # number of channels
    ch_n = size(s1, 1)
    # number of epochs
    ep_n = size(s1, 3)

    # fry run to pre-compute the frequency vector
    cpsd_data = _cpsd(
        @view(s1[1, :, 1]),
        @view(s2[1, :, 1]);
        method = method,
        fs = fs,
        flim = flim,
        demean = demean,
        nt = nt,
        wlen = wlen,
        wstep = wstep,
        w = w,
    )
    f = cpsd_data.f

    # pre-allocate output
    pxy = zeros(ComplexF64, ch_n, length(f), ep_n)

    # calculate over channel and epochs
    @inbounds Threads.@threads :static for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        pxy[ch_idx, :, ep_idx], _ = _cpsd(
            @view(s1[ch_idx, :, ep_idx]),
            @view(s2[ch_idx, :, ep_idx]),
            method = method,
            fs = fs,
            flim = flim,
            demean = demean,
            nt = nt,
            wlen = wlen,
            wstep = wstep,
            w = w,
        )
    end

    return (; pxy, f)
end

"""
    cpsd(obj1, obj2; <keyword arguments>)

Calculate the complex cross power spectral density (CPSD) between paired channels of two NEURO objects via one of three estimators:

- `:mt`: multi-taper (DSP.mt_cross_power_spectra)
- `:fft`: single-window FFT
- `:stft`: segmented FFT averaged over overlapping windows

# Arguments

- `obj1::NeuroAnalyzer.NEURO`: input NEURO object
- `obj2::NeuroAnalyzer.NEURO`: input NEURO object
- `ch1::Union{String, Vector{String}, Regex}`: channel name(s) in `obj1`
- `ch2::Union{String, Vector{String}, Regex}`: channel name(s) in `obj2`
- `ep1::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj1`; `:all`: all epochs
- `ep2::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj2`; `:all`: all epochs
- `method::Symbol=:mt`: method used to calculate CPSD:
    - `:mt`: multi-tapered cross-power spectra
    - `:fft`: fast Fourier transformation
    - `:stft`: short-time Fourier transformation
- `flim::Tuple{Real, Real}=(0, sr(obj1) / 2)`: frequency limits
- `demean::Bool=false`: if true, the channel-wise mean will be subtracted from the input signals before the cross spectral powers are computed
- `nt::Int64=7`: number of Slepian tapers (used by `:mt`)
- `wlen::Int64=sr(obj1)`: window length in samples, default is 1 second
- `wstep::Int64=min(round(Int64, wlen * 0.90), wlen - 1)`: step between window starts
- `w::Bool=true`: if `true`, apply Hanning window
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

Named tuple:

- `pxy::Array{ComplexF64, 3}`: cross-power spectrum, shape `(channels, frequencies, epochs)`
- `f::Vector{Float64}`: frequencies
"""
function cpsd(
    obj1::NeuroAnalyzer.NEURO,
    obj2::NeuroAnalyzer.NEURO;
    ch1::Union{String, Vector{String}, Regex},
    ch2::Union{String, Vector{String}, Regex},
    ep1::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    ep2::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    method::Symbol = :mt,
    flim::Tuple{Real, Real} = (0, sr(obj1) / 2),
    demean::Bool = false,
    nt::Int64 = 7,
    wlen::Int64 = sr(obj1),
    wstep::Int64 = round(Int64, wlen * 0.9),
    w::Bool = true,
    exclude_bad_channels::Bool = NeuroAnalyzer.exclude_bad_channels,
)::@NamedTuple{
    pxy::Array{ComplexF64, 3},
    f::Vector{Float64},
}
    ep1 = _ep(obj1, ep1)
    ep2 = _ep(obj2, ep2)
    # validate
    sr(obj1) == sr(obj2) ||
        throw(ArgumentError("OBJ1 and OBJ2 must have the same sampling rate."))

    # resolve the channel pairs (user order kept, bad pairs removed)
    ch1, ch2 = _ch_pairs(obj1, ch1, obj2, ch2, exclude_bad_channels)
    isempty(ch1) && throw(ArgumentError("No channels selected."))
    isempty(ch2) && throw(ArgumentError("No channels selected."))
    length(ch1) == length(ch2) ||
        throw(
            ArgumentError(
                "Lengths of ch1 ($(length(ch1))) and ch2 ($(length(ch2))) must be equal.",
            ),
        )

    # validate epoch indices and ensure both objects have matching epoch structure
    _check_epochs(obj1, ep1)
    _check_epochs(obj2, ep2)
    # normalize scalar epoch arguments to vectors so indexing is uniform
    ep1 = _n2v(ep1)
    ep2 = _n2v(ep2)
    length(ep1) == length(ep2) ||
        throw(
            ArgumentError(
                "Lengths of ep1 ($(length(ep1))) and ep2 ($(length(ep2))) must be equal.",
            ),
        )
    epoch_len(obj1) == epoch_len(obj2) ||
        throw(ArgumentError("OBJ1 and OBJ2 must have the same epoch lengths."))

    return _cpsd(
        @view(obj1.data[ch1, :, ep1]),
        @view(obj2.data[ch2, :, ep2]);
        method = method,
        fs = sr(obj1),
        flim = flim,
        demean = demean,
        nt = nt,
        wlen = wlen,
        wstep = wstep,
        w = w,
    )
end
