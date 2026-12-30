export cph

"""
    _cph(s1, s2; <keyword arguments>)

Computes the instantaneous phase of the cross-power spectrum between two 1-D signal vectors using multi-taper estimation.

# Arguments

- `s1::AbstractVector`: signal vector
- `s2::AbstractVector`: signal vector
- `fs::Int64`: sampling rate in Hz; must be ≥ 1

# Returns

Named tuple:

- `ph::Vector{Float64}`: cross-power spectrum phase in radians
- `f::Vector{Float64}`: cross-power spectrum frequencies
"""
function _cph(
    s1::AbstractVector,
    s2::AbstractVector;
    fs::Int64,
)::@NamedTuple{
    ph::Vector{Float64},
    f::Vector{Float64},
}
    # validate
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))
    length(s1) == length(s2) || throw(ArgumentError("s1 and s2 must have the same length."))

    # stack signals as rows and compute the multi-taper cross-power spectrum
    # mt_cross_power_spectra returns a complex-valued (channels × channels × freq) object
    ps = mt_cross_power_spectra(hcat(s1, s2)'; fs = fs)

    # the phase angle of a complex number z is angle(z) = atan(imag(z), real(z))
    # angle() must be applied to the full complex value, not just its imaginary part
    ph = DSP.angle.(ps.power[1, 2, :])

    # get the vector of frequencies
    f = Vector(ps.freq)

    return (; ph, f)
end

# spectra of a signal multiplied by the tapers of _cpsd_mt_config(), one column for each taper
function _mt_spectra!(
    y::AbstractMatrix{ComplexF64},
    s::AbstractVector,
    cfg::NamedTuple,
)::Nothing
    x = zeros(cfg.nfft)
    @inbounds for k in axes(cfg.tapers, 2)
        for i in eachindex(s)
            x[i] = s[i] * cfg.tapers[i, k]
        end
        LinearAlgebra.mul!(@view(y[:, k]), cfg.plan, x)
    end
    return nothing
end

"""
    _cph(s; <keyword arguments>)

Computes the instantaneous phase of the cross-power spectrum between all channel pairs of a 3-D signal array using multi-taper estimation.

# Arguments

- `s::AbstractArray`: signal array, shape (channels, samples, epochs)
- `fs::Int64`: sampling rate in Hz; must be ≥ 1

# Returns

Named tuple:

- `ph::Array{Float64, 4}`: cross-power spectrum phase (in radians), shape (channels, channels, frequencies, epochs)
- `f::Vector{Float64}`: cross-power spectrum frequencies
"""
function _cph(
    s::AbstractArray;
    fs::Int64,
)::@NamedTuple{
    ph::Array{Float64, 4},
    f::Vector{Float64},
}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels
    ch_n = size(s, 1)
    # epoch length
    ep_len = size(s, 2)
    # number of epochs
    ep_n = size(s, 3)

    # the same tapers and FFT length as in the calculation for two signals
    cfg = _cpsd_mt_config(ep_len; fs = fs, nt = 7, nfft = nextpow(2, ep_len))
    f = cfg.f
    # pre-allocate output
    ph = zeros(ch_n, ch_n, length(f), ep_n)
    # spectra of the tapered channels, calculated once for each channel
    x = zeros(ComplexF64, length(f), size(cfg.tapers, 2), ch_n)

    # initialize progress bar
    progbar = Progress(
        ep_n * ch_n; dt = 1, barlen = 20, color = :white, enabled = _progress_bar(),
    )

    @inbounds for ep_idx = 1:ep_n
        Threads.@threads for ch_idx = 1:ch_n
            _mt_spectra!(@view(x[:, :, ch_idx]), @view(s[ch_idx, :, ep_idx]), cfg)
        end
        Threads.@threads for ch_idx1 = 1:ch_n
            pxy = zeros(ComplexF64, length(f))
            for ch_idx2 = 1:ch_idx1
                fill!(pxy, 0)
                for k in axes(x, 2)
                    @views pxy .+= x[:, k, ch_idx1] .* conj.(x[:, k, ch_idx2])
                end
                @views ph[ch_idx1, ch_idx2, :, ep_idx] .= DSP.angle.(pxy)
            end
            _progress_bar() && next!(progbar)
        end
    end
    _progress_bar() && finish!(progbar)

    # mirror the lower triangle to the upper triangle: the phase of the cross-spectrum is
    # antisymmetric (S[j, i] = conj(S[i, j]))
    @inbounds Threads.@threads for idx in CartesianIndices((length(f), ep_n))
        f_idx, ep_idx = idx[1], idx[2]
        for ch_idx1 = 1:(ch_n - 1)
            for ch_idx2 = (ch_idx1 + 1):ch_n
                ph[ch_idx1, ch_idx2, f_idx, ep_idx] = -ph[ch_idx2, ch_idx1, f_idx, ep_idx]
            end
        end
    end

    return (; ph, f)
end

"""
    _cph(s1, s2; <keyword arguments>)

Calculate cross-phases between paired channels of two 3-D signal arrays.

# Arguments

- `s1::AbstractArray`: signal array, shape (channels, samples, epochs)
- `s2::AbstractArray`: signal array, shape (channels, samples, epochs)
- `fs::Int64`: sampling rate in Hz; must be ≥ 1

# Returns

Named tuple:

- `ph::Array{Float64, 3}`: cross-power spectrum phase in radians, shape `(channels, frequencies, epochs)`
- `f::Vector{Float64}`: cross-power spectrum frequencies
"""
function _cph(
    s1::AbstractArray,
    s2::AbstractArray;
    fs::Int64,
)::@NamedTuple{
    ph::Array{Float64, 3},
    f::Vector{Float64},
}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    size(s1) == size(s2) || throw(ArgumentError("s1 and s2 must have the same size."))
    _chk3d(s1)
    _chk3d(s2)

    # number of channels
    ch_n = size(s1, 1)
    # epoch length
    ep_len = size(s1, 2)
    # number of epochs
    ep_n = size(s1, 3)

    cfg = _cpsd_mt_config(ep_len; fs = fs, nt = 7, nfft = nextpow(2, ep_len))
    f = cfg.f
    # pre-allocate output
    ph = zeros(ch_n, length(f), ep_n)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        ph[ch_idx, :, ep_idx] = DSP.angle.(
            _cpsd_mt(
                @view(s1[ch_idx, :, ep_idx]),
                @view(s2[ch_idx, :, ep_idx]),
                cfg;
                demean = false,
            ),
        )
    end

    return (; ph, f)
end

"""
    cph(obj; <keyword arguments>)

Calculate cross-phases between all channel pairs of a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

Named tuple:

- `ph::Array{Float64, 4}`: cross-power spectrum phase in radians, shape `(channels, channels, frequencies, epochs)`
- `f::Vector{Float64}`: cross-power spectrum frequencies

# See also

`phdiff()`, `ispc()`, `phases()`
"""
function cph(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::@NamedTuple{
    ph::Array{Float64, 4},
    f::Vector{Float64},
}
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    return _cph(@view(obj.data[ch, :, :]); fs = sr(obj))
end

"""
    cph(obj1, obj2; <keyword arguments>)

Calculate cross-phases between paired channels of two NEURO objects.

# Arguments

- `obj1::NeuroAnalyzer.NEURO`: input NEURO object
- `obj2::NeuroAnalyzer.NEURO`: input NEURO object
- `ch1::Union{String, Vector{String}, Regex}`: channel name(s) in `obj1`
- `ch2::Union{String, Vector{String}, Regex}`: channel name(s) in `obj2`
- `ep1::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj1`; `:all`: all epochs
- `ep2::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj2`; `:all`: all epochs
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

Named tuple:

- `ph::Array{Float64, 3}`: cross-power spectrum phase in radians, shape `(channels, frequencies, epochs)`
- `f::Vector{Float64}`: cross-power spectrum frequencies

# See also

`phdiff()`, `ispc()`, `phases()`
"""
function cph(
    obj1::NA.NEURO,
    obj2::NA.NEURO;
    ch1::Union{String, Vector{String}, Regex},
    ch2::Union{String, Vector{String}, Regex},
    ep1::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    ep2::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::@NamedTuple{ph::Array{Float64, 3}, f::Vector{Float64}}
    ep1 = _ep(obj1, ep1)
    ep2 = _ep(obj2, ep2)
    # validate
    sr(obj1) == sr(obj2) ||
        throw(ArgumentError("OBJ1 and OBJ2 must have the same sampling rate."))

    # resolve the channel pairs (user order kept, bad pairs removed)
    ch1, ch2 = _ch_pairs(obj1, ch1, obj2, ch2, exclude_bad_channels)
    isempty(ch1) && throw(ArgumentError("No channels selected."))
    isempty(ch2) && throw(ArgumentError("No channels selected."))
    _check_channels(ch1, ch2)

    # validate epoch indices and ensure both objects have matching epoch structure
    _check_epochs(obj1, ep1)
    _check_epochs(obj2, ep2)
    # normalize scalar epoch arguments to vectors so indexing is uniform
    ep1 = _n2v(ep1)
    ep2 = _n2v(ep2)
    _check_epochs(ep1, ep2)
    epoch_len(obj1) == epoch_len(obj2) ||
        throw(ArgumentError("OBJ1 and OBJ2 must have the same epoch lengths."))

    return _cph(
        @view(obj1.data[ch1, :, ep1]),
        @view(obj2.data[ch2, :, ep2]);
        fs = sr(obj1),
    )
end
