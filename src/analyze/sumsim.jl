export sumsim

"""
    _sumsim(s1, s2; <keyword arguments>)

Calculate summed similarity using an exponential decay model between two 1-D signal vectors.

# Arguments

- `s1::AbstractVector`: signal vector
- `s2::AbstractVector`: signal vector
- `theta::Real`: decay parameter

# Returns

- `Float64`: summed similarity

# Notes

Values of `ss` are in the range [0, 1]; higher value indicates larger similarity.
"""
function _sumsim(s1::AbstractVector, s2::AbstractVector; theta::Real)::Float64
    # validate
    length(s1) == length(s2) ||
        throw(
            ArgumentError(
                "Lengths of s1 ($(length(s1))) and s2 ($(length(s2))) must be equal.",
            ),
        )

    ss = exp(-theta * sqrt(sum((s1 .- s2) .^ 2)))

    return ss
end

"""
    _sumsim(s1, s2; <keyword arguments>)

Calculate summed similarity using an exponential decay model between two 3-D signal arrays.

# Arguments

- `s1::AbstractArray`: signal array, shape (channels, samples, epochs)
- `s2::AbstractArray`: signal array, shape (channels, samples, epochs)
- `theta::Real`: decay parameter

# Returns

- `Matrix{Float64}`: summed similarity

# Notes

Values of `ss` are in the range [0, 1]; higher value indicates larger similarity.
"""
function _sumsim(s1::AbstractArray, s2::AbstractArray; theta::Real)::Matrix{Float64}
    # validate
    size(s1) == size(s2) || throw(
        ArgumentError("Sizes of s1 ($(size(s1))) and s2 ($(size(s2))) must be equal."),
    )
    _chk3d(s1)
    _chk3d(s2)

    ch_n = size(s1, 1)
    ep_n = size(s2, 3)

    ss = zeros(ch_n, ep_n)

    @inbounds Threads.@threads :static for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        ss[ch_idx, ep_idx] = _sumsim(
            @view(s1[ch_idx, :, ep_idx]),
            @view(s2[ch_idx, :, ep_idx]),
            theta = theta,
        )
    end

    return ss
end

"""
    sumsim(obj; <keyword arguments>)

Calculate summed similarity using an exponential decay model between two NEURO objects.

# Arguments

- `obj1::NeuroAnalyzer.NEURO`: input NEURO object
- `obj2::NeuroAnalyzer.NEURO`: input NEURO object
- `ch1::Union{String, Vector{String}, Regex}`: channel name(s) in `obj1`
- `ch2::Union{String, Vector{String}, Regex}`: channel name(s) in `obj2`
- `ep1::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj1`; `:all`: all epochs
- `ep2::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj2`; `:all`: all epochs
- `theta::Real`: decay parameter
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

- `Matrix{Float64}`: summed similarity

# Notes

Values of `ss` are in the range [0, 1]; higher value indicates larger similarity.
"""
function sumsim(
    obj1::NeuroAnalyzer.NEURO,
    obj2::NeuroAnalyzer.NEURO;
    ch1::Union{String, Vector{String}, Regex},
    ch2::Union{String, Vector{String}, Regex},
    ep1::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    ep2::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    theta::Real,
    exclude_bad_channels::Bool = NeuroAnalyzer.exclude_bad_channels,
)::Matrix{Float64}
    ep1 = _ep(obj1, ep1)
    ep2 = _ep(obj2, ep2)
    # validate
    length(ep1) == length(ep2) ||
        throw(
            ArgumentError(
                "Lengths of ep1 ($(length(ep1))) and ep2 ($(length(ep2))) must be equal.",
            ),
        )
    epoch_len(obj1) == epoch_len(obj2) ||
        throw(ArgumentError("OBJ1 and OBJ2 must have the same epoch lengths."))

    # resolve the channel pairs (user order kept, bad pairs removed)
    ch1, ch2 = _ch_pairs(obj1, ch1, obj2, ch2, exclude_bad_channels)
    isempty(ch1) && throw(ArgumentError("No channels selected."))
    isempty(ch2) && throw(ArgumentError("No channels selected."))
    length(ch1) == length(ch2) || throw(
        ArgumentError(
            "Lengths of ch1 ($(length(ch1))) and ch2 ($(length(ch2))) must be equal.",
        ),
    )
    _check_epochs(obj1, ep1)
    _check_epochs(obj2, ep2)
    ep1 = _n2v(ep1)
    ep2 = _n2v(ep2)

    return _sumsim(
        @view(obj1.data[ch1, :, ep1]),
        @view(obj2.data[ch2, :, ep2]);
        theta = theta,
    )
end
