export aecor
export escor

"""
    _aecor(s1, s2)

Calculate Amplitude Envelope Correlation (AEC) for 1-D signal vectors.

# Arguments

- `s1::AbstractVector`: signal vector
- `s2::AbstractVector`: signal vector

# Returns

- `Float64`: AEC value

# References

1. Bruns, A., Eckhorn, R., Jokeit, H., & Ebner, A. (2000). Amplitude envelope correlation detects coupling among incoherent brain signals. Neuroreport, 11(7), 1509-1514.
"""
function _aecor(s1::AbstractVector, s2::AbstractVector)::Float64
    # validate
    length(s1) == length(s2) ||
        throw(ArgumentError("Both signals must have the same length."))

    # instantaneous amplitude envelopes via Hilbert transform
    ht1 = htransform(s1)
    ht2 = htransform(s2)
    e1 = ht1.a
    e2 = ht2.a

    # AEC is the Pearson correlation of the two amplitude envelopes
    return cor(e1, e2)
end

"""
    aecor(obj1, obj2; <keyword arguments>)

Calculate Amplitude Envelope Correlation (AEC) for two NEURO objects.

# Arguments

- `obj1::NeuroAnalyzer.NEURO`: input NEURO object
- `obj2::NeuroAnalyzer.NEURO`: input NEURO object
- `ch1::Union{String, Vector{String}, Regex}`: channel name(s) in `obj1`
- `ch2::Union{String, Vector{String}, Regex}`: channel name(s) in `obj2`
- `ep1::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj1`; `:all`: all epochs
- `ep2::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj2`; `:all`: all epochs
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

- `Matrix{Float64}`: AEC value, shape (channels, epochs)
"""
function aecor(
    obj1::NeuroAnalyzer.NEURO,
    obj2::NeuroAnalyzer.NEURO;
    ch1::Union{String, Vector{String}, Regex},
    ch2::Union{String, Vector{String}, Regex},
    ep1::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    ep2::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    exclude_bad_channels::Bool = NeuroAnalyzer.exclude_bad_channels,
)::Matrix{Float64}
    ep1 = _ep(obj1, ep1)
    ep2 = _ep(obj2, ep2)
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

    # number of channels
    ch_n = length(ch1)
    # number of epochs
    ep_n = length(ep1)

    # pre-allocate output
    aec = zeros(ch_n, ep_n)

    # calculate over channel and epochs
    @inbounds Threads.@threads :static for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        aec[ch_idx, ep_idx] = _aecor(
            @view(obj1.data[ch1[ch_idx], :, ep1[ep_idx]]),
            @view(obj2.data[ch2[ch_idx], :, ep2[ep_idx]]),
        )
    end

    return aec
end

"""
    aecor(obj; <keyword arguments>)

Calculate Amplitude Envelope Correlation (AEC) for a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

- `Array{Float64, 3}`: AEC value, shape `(channels, channels, epochs)`
"""
function aecor(
    obj::NeuroAnalyzer.NEURO;
    ch::Union{String, Vector{String}, Regex},
    exclude_bad_channels::Bool = NeuroAnalyzer.exclude_bad_channels,
)::Array{Float64, 3}
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))
    # number of channels
    ch_n = length(ch)
    # number of epochs
    ep_n = nepochs(obj)

    # pre-allocate output
    aec = zeros(ch_n, ch_n, ep_n)

    # calculate over channel and epochs
    @inbounds Threads.@threads :static for idx in CartesianIndices((ch_n, ep_n))
        ch_idx1, ep_idx = idx[1], idx[2]
        for ch_idx2 = 1:ch_idx1
            aec[ch_idx1, ch_idx2, ep_idx] = _aecor(
                @view(obj.data[ch[ch_idx1], :, ep_idx]),
                @view(obj.data[ch[ch_idx2], :, ep_idx]),
            )
        end
    end

    # mirror the lower triangle to the upper triangle to produce the full symmetric matrix
    return _copy_lt2ut(aec)
end

"""
    _escor(s1, s2)

Calculate Envelope-to-Signal Correlation (ESC).

# Arguments

- `s1::AbstractVector`: signal vector
- `s2::AbstractVector`: signal vector

# Returns

- `Float64`: ESC value

# References

1. Bruns, A., & Eckhorn, R. (2004). Task-related coupling from high-to low-frequency signals among visual cortical areas in human subdural recordings. International Journal of Psychophysiology, 51(2), 97-116.
"""
function _escor(s1::AbstractVector, s2::AbstractVector)::Float64
    # validate
    length(s1) == length(s2) ||
        throw(ArgumentError("Both signals must have the same length."))

    # instantaneous amplitude envelope via Hilbert transform
    # only s2's envelope is needed; s1 enters the correlation as the raw signal
    ht2 = htransform(s2)
    e2 = ht2.a

    # ESC: correlation of the raw s1 signal against s2's amplitude envelope
    return cor(s1, e2)
end

"""
    escor(obj1, obj2; <keyword arguments>)

Calculate Envelope-to-Signal Correlation (ESC) for two NEURO objects.

# Arguments

- `obj1::NeuroAnalyzer.NEURO`: input NEURO object
- `obj2::NeuroAnalyzer.NEURO`: input NEURO object
- `ch1::Union{String, Vector{String}, Regex}`: channel name(s) in `obj1`
- `ch2::Union{String, Vector{String}, Regex}`: channel name(s) in `obj2`
- `ep1::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj1`; `:all`: all epochs
- `ep2::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj2`; `:all`: all epochs
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

- `Matrix{Float64}`: ESC value, shape (channels, epochs)
"""
function escor(
    obj1::NeuroAnalyzer.NEURO,
    obj2::NeuroAnalyzer.NEURO;
    ch1::Union{String, Vector{String}, Regex},
    ch2::Union{String, Vector{String}, Regex},
    ep1::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    ep2::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    exclude_bad_channels::Bool = NeuroAnalyzer.exclude_bad_channels,
)::Matrix{Float64}
    ep1 = _ep(obj1, ep1)
    ep2 = _ep(obj2, ep2)
    # resolve the channel pairs (user order kept, bad pairs removed)
    ch1, ch2 = _ch_pairs(obj1, ch1, obj2, ch2, exclude_bad_channels)
    isempty(ch1) && throw(ArgumentError("No channels selected."))
    isempty(ch2) && throw(ArgumentError("No channels selected."))
    (length(ch1) == length(ch2)) || throw(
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
    (length(ep1) == length(ep2)) || throw(
        ArgumentError(
            "Lengths of ep1 ($(length(ep1))) and ep2 ($(length(ep2))) must be equal.",
        ),
    )
    epoch_len(obj1) == epoch_len(obj2) ||
        throw(ArgumentError("OBJ1 and OBJ2 must have the same epoch lengths."))

    # number of channels
    ch_n = length(ch1)
    # number of epochs
    ep_n = length(ep1)

    # pre-allocate output
    esc = zeros(ch_n, ep_n)

    # calculate over channel and epochs
    @inbounds Threads.@threads :static for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        esc[ch_idx, ep_idx] = _escor(
            @view(obj1.data[ch1[ch_idx], :, ep1[ep_idx]]),
            @view(obj2.data[ch2[ch_idx], :, ep2[ep_idx]]),
        )
    end

    return esc
end

"""
    escor(obj; <keyword arguments>)

Calculate Envelope-to-Signal Correlation (ESC) for a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

- `Array{Float64, 3}`: ESC value, shape `(channels, channels, epochs)`; `[i, j]`: signal of channel i vs envelope of channel j (not symmetric)
"""
function escor(
    obj::NeuroAnalyzer.NEURO;
    ch::Union{String, Vector{String}, Regex},
    exclude_bad_channels::Bool = NeuroAnalyzer.exclude_bad_channels,
)::Array{Float64, 3}
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))
    # number of channels
    ch_n = length(ch)
    # number of epochs
    ep_n = nepochs(obj)

    # pre-allocate output
    esc = zeros(ch_n, ch_n, ep_n)
    # calculate over channels and epochs; ESC is not symmetric (signal of channel 1 vs
    # envelope of channel 2), the full matrix is calculated
    @inbounds Threads.@threads :static for idx in CartesianIndices((ch_n, ep_n))
        ch_idx1, ep_idx = idx[1], idx[2]
        for ch_idx2 = 1:ch_n
            esc[ch_idx1, ch_idx2, ep_idx] = _escor(
                @view(obj.data[ch[ch_idx1], :, ep_idx]),
                @view(obj.data[ch[ch_idx2], :, ep_idx]),
            )
        end
    end
    return esc
end
