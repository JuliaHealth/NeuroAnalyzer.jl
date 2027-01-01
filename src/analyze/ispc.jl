export ispc

"""
    _ispc(s1, s2)

Calculate ISPC (Inter-Site-Phase Clustering) for two 1-D signal vectors.

ISPC measures the consistency of the phase difference between two signals across trials (or, here, across time within a single trial):

ISPC value = |mean( exp(i·Δφ) )| (0 = no clustering, 1 = perfect lock)

ISPC angle = angle( mean( exp(i·Δφ) ) ) (preferred phase difference)

# Arguments

- `s1::AbstractVector`: signal vector
- `s2::AbstractVector`: signal vector

# Returns

Named tuple:

- `ispcv::Float64`: ISPC value (phase-locking magnitude)
- `ispca::Float64`: ISPC angle (preferred phase difference)
- `sd::Vector{Float64}`: signal difference (s1 - s2)
- `phd::Vector{Float64}`: phase difference (s1 - s2)
- `s1ph::Vector{Float64}`: instantaneous phase of s1
- `s2ph::Vector{Float64}`: instantaneous phase of s2
"""
function _ispc(
    s1::AbstractVector,
    s2::AbstractVector,
)::@NamedTuple{
    ispcv::Float64,
    ispca::Float64,
    sd::Vector{Float64},
    phd::Vector{Float64},
    s1ph::Vector{Float64},
    s2ph::Vector{Float64},
}
    length(s1) == length(s2) ||
        throw(ArgumentError("Both signals must have the same length."))

    s1ph = phases(s1)
    s2ph = phases(s2)

    # signal and phase differences
    sd = s1 .- s2
    phd = s1ph .- s2ph

    ispcv, ispca = _ispc_phases(s1ph, s2ph)

    return (; ispcv, ispca, sd, phd, s1ph, s2ph)
end

# ISPC value and angle of two signals from their instantaneous phases
function _ispc_phases(
    s1ph::AbstractVector,
    s2ph::AbstractVector,
)::@NamedTuple{ispcv::Float64, ispca::Float64}
    # compute the mean complex phase difference once and reuse it for both the magnitude (ispcv) and angle (ispca)
    mcphd = mean(idx -> Base.cis(s1ph[idx] - s2ph[idx]), eachindex(s1ph, s2ph))

    return (; ispcv = abs(mcphd), ispca = DSP.angle(mcphd))
end

"""
    ispc(obj; <keyword arguments>)

Calculate ISPC (Inter-Site Phase Clustering) for all channel pairs of a NEURO object.

ISPC measures the consistency of the phase difference between two signals across trials (or, here, across time within a single trial):

ISPC value = |mean( exp(i·Δφ) )| (0 = no clustering, 1 = perfect lock)

ISPC angle = angle( mean( exp(i·Δφ) ) ) (preferred phase difference)

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)

# Returns

`NeuroAnalyzer.CONNECTIVITY`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `ispcv::Array{Float64, 3}`: ISPC value matrices, shape `(channels, channels, epochs)`
- `ispca::Array{Float64, 3}`: ISPC angle matrices, shape `(channels, channels, epochs)`; `ispca[i, j, :]` is the preferred phase difference channel `i` - channel `j` (`ispca[j, i, :] == -ispca[i, j, :]`)

# See also

`plot(connectivity)`, `plot_ispc()`, `plv()`, `pli()`, `itpc()`

# Examples

```julia
e = epoch(eeg; ep_len = 10)
i = ispc(e; ch = "eeg")
```
"""
function ispc(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::NA.CONNECTIVITY
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    # number of channels
    ch_n = length(ch)
    # number of epochs
    ep_n = nepochs(obj)

    # pre-allocate output: channels × channels × epochs
    # only the lower triangle is computed
    ispcv = zeros(ch_n, ch_n, ep_n)
    ispca = zeros(ch_n, ch_n, ep_n)

    # phases are calculated once for all pairs of channels
    c, d = _hilbert_cossin(obj.data, ch)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx1, ep_idx = idx[1], idx[2]
        for ch_idx2 = 1:(ch_idx1 - 1)
            v = _mean_phasor(
                @view(c[:, ch_idx1, ep_idx]), @view(d[:, ch_idx1, ep_idx]),
                @view(c[:, ch_idx2, ep_idx]), @view(d[:, ch_idx2, ep_idx]),
            )
            ispcv[ch_idx1, ch_idx2, ep_idx] = abs(v)
            ispca[ch_idx1, ch_idx2, ep_idx] = DSP.angle(v)
        end
    end

    # mirror the lower triangle to the upper triangle: values are symmetric, angles are
    # antisymmetric (the phase difference s1 - s2 is the opposite of s2 - s1)
    ispcv = _copy_lt2ut(ispcv)
    ispca = ispca .- permutedims(ispca, (2, 1, 3))

    return _result(NA.CONNECTIVITY, :ispc, obj, ch, (; ispcv, ispca))
end

"""
    ispc(obj1, obj2; <keyword arguments>)

Calculate ISPC (Inter-Site Phase Clustering) between channel-matched pairs of two NEURO objects.

# Arguments

- `obj1::NeuroAnalyzer.NEURO`: input NEURO object
- `obj2::NeuroAnalyzer.NEURO`: input NEURO object
- `ch1::Union{String, Vector{String}, Regex}`: channel name(s) in `obj1`
- `ch2::Union{String, Vector{String}, Regex}`: channel name(s) in `obj2`
- `ep1::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj1`; `:all`: all epochs
- `ep2::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj2`; `:all`: all epochs
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)

# Returns

`NeuroAnalyzer.CONNECTIVITY`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `ispcv::Matrix{Float64}`: ISPC value, shape (channels, epochs)
- `ispca::Matrix{Float64}`: ISPC angle, shape (channels, epochs)
- `sd::Array{Float64, 3}`: signal difference (s1 - s2), shape (channels, samples, epochs)
- `phd::Array{Float64, 3}`: phase difference (s1 - s2), shape (channels, samples, epochs)
- `s1ph::Array{Float64, 3}`: signal 1 phases, shape (channels, samples, epochs)
- `s2ph::Array{Float64, 3}`: signal 2 phases, shape (channels, samples, epochs)

# See also

`plot(connectivity)`, `plot_ispc()`, `plv()`, `pli()`, `itpc()`
"""
function ispc(
    obj1::NA.NEURO,
    obj2::NA.NEURO;
    ch1::Union{String, Vector{String}, Regex},
    ch2::Union{String, Vector{String}, Regex},
    ep1::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    ep2::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::NA.CONNECTIVITY
    ep1 = _ep(obj1, ep1)
    ep2 = _ep(obj2, ep2)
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

    # number of channels
    ch_n = length(ch1)
    # number of epochs
    ep_n = length(ep1)

    # pre-allocate output
    ispcv = zeros(ch_n, ep_n)
    ispca = zeros(ch_n, ep_n)
    sd = zeros(ch_n, epoch_len(obj1), ep_n)
    phd = zeros(ch_n, epoch_len(obj1), ep_n)
    s1ph = zeros(ch_n, epoch_len(obj1), ep_n)
    s2ph = zeros(ch_n, epoch_len(obj1), ep_n)

    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        ispc_data = _ispc(
            @view(obj1.data[ch1[ch_idx], :, ep1[ep_idx]]),
            @view(obj2.data[ch2[ch_idx], :, ep2[ep_idx]]),
        )
        ispcv[ch_idx, ep_idx] = ispc_data.ispcv
        ispca[ch_idx, ep_idx] = ispc_data.ispca
        sd[ch_idx, :, ep_idx] = ispc_data.sd
        phd[ch_idx, :, ep_idx] = ispc_data.phd
        s1ph[ch_idx, :, ep_idx] = ispc_data.s1ph
        s2ph[ch_idx, :, ep_idx] = ispc_data.s2ph
    end

    return _result(
        NA.CONNECTIVITY, :ispc, obj1, ch1, obj2, ch2, (; ispcv, ispca, sd, phd, s1ph, s2ph);
        ep = ep1,
    )
end
