export cosim

"""
    _cosim(s1, s2)

Measures the cosine of the angle between two 1-D signal vectors.

CS = (s1 · s2) / (‖s1‖ · ‖s2‖) ∈ [-1, 1]

- CS = 1 → identical direction (perfectly similar)
- CS = 0 → orthogonal (no similarity)
- CS = -1 → opposite direction

# Arguments

- `s1::AbstractVector`: signal vector
- `s2::AbstractVector`: signal vector

# Returns

- `Float64`: cosine similarity value ∈ [-1, 1]
"""
function _cosim(s1::AbstractVector, s2::AbstractVector)::Float64
    # validate
    length(s1) == length(s2) ||
        throw(ArgumentError("Both signals must have the same length."))

    # CS = (s1 · s2) / (‖s1‖ · ‖s2‖)
    return _dot(s1, s2) / (norm(s1) * norm(s2))
end

"""
    cosim(obj1, obj2; <keyword arguments>)

Measures the cosine of the angle between paired channels across two NEURO objects.

CS = (s1 · s2) / (‖s1‖ · ‖s2‖) ∈ [-1, 1]

- CS = 1 → identical direction (perfectly similar)
- CS = 0 → orthogonal (no similarity)
- CS = -1 → opposite direction

# Arguments

- `obj1::NeuroAnalyzer.NEURO`: input NEURO object
- `obj2::NeuroAnalyzer.NEURO`: input NEURO object
- `ch1::Union{String, Vector{String}, Regex}`: channel name(s) in `obj1`
- `ch2::Union{String, Vector{String}, Regex}`: channel name(s) in `obj2`
- `ep1::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj1`; `:all`: all epochs
- `ep2::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj2`; `:all`: all epochs
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true` and both objects are continuous, the samples in bad segments of either object (markers of type `"BAD"` of all channels or of the selected channels) are removed from both signals, so that the samples stay paired (default: the `exclude_bad_segments` preference, see `set_prefs()`)

# Returns

`NeuroAnalyzer.CONNECTIVITY`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `cs::Matrix{Float64}`: cosine similarity values, shape `(pairs, epochs)`

# See also

`plot(connectivity)`, `corm()`, `covm()`, `corr()`
"""
function cosim(
    obj1::NA.NEURO,
    obj2::NA.NEURO;
    ch1::Union{String, Vector{String}, Regex},
    ch2::Union{String, Vector{String}, Regex},
    ep1::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    ep2::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    exclude_bad_segments::Bool = _exclude_bad_segments(),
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

    s1, s2 = _seg_data(obj1, ch1, ep1, obj2, ch2, ep2, exclude_bad_segments)

    # number of channels
    ch_n = length(ch1)
    # number of epochs
    ep_n = length(ep1)

    # pre-allocate output
    cs = zeros(ch_n, ep_n)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        cs[ch_idx, ep_idx] = _cosim(
            @view(s1[ch_idx, :, ep_idx]),
            @view(s2[ch_idx, :, ep_idx]),
        )
    end

    return _result(NA.CONNECTIVITY, :cosim, obj1, ch1, obj2, ch2, (; cs); ep = ep1)
end

"""
    cosim(obj; <keyword arguments>)

Measures the cosine of the angle between channels of a NEURO object.

CS = (s1 · s2) / (‖s1‖ · ‖s2‖) ∈ [-1, 1]

- CS = 1 → identical direction (perfectly similar)
- CS = 0 → orthogonal (no similarity)
- CS = -1 → opposite direction

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true`, bad segments (markers of type `"BAD"` of all channels or of the selected channels) of a continuous signal are not used: their samples are removed and the remaining parts are joined (default: the `exclude_bad_segments` preference, see `set_prefs()`)

# Returns

`NeuroAnalyzer.CONNECTIVITY`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `cs::Array{Float64, 3}`: cosine similarity values, shape `(channels, channels, epochs)`

# See also

`plot(connectivity)`, `corm()`, `covm()`, `corr()`
"""
function cosim(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    exclude_bad_segments::Bool = _exclude_bad_segments(),
)::NA.CONNECTIVITY
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))
    # samples of a channel next to each other in memory
    x = permutedims(_seg_data(obj, ch, exclude_bad_segments), (2, 1, 3))
    nx = sqrt.(sum(abs2, x; dims = 1))

    # number of channels
    ch_n = length(ch)
    # number of epochs
    ep_n = nepochs(obj)

    # pre-allocate output
    cs = zeros(ch_n, ch_n, ep_n)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx1, ep_idx = idx[1], idx[2]
        for ch_idx2 = 1:ch_idx1
            cs[ch_idx1, ch_idx2, ep_idx] =
                _dot(@view(x[:, ch_idx1, ep_idx]), @view(x[:, ch_idx2, ep_idx])) /
                (nx[1, ch_idx1, ep_idx] * nx[1, ch_idx2, ep_idx])
        end
    end

    # mirror the lower triangle to the upper triangle to produce the full symmetric matrix
    return _result(NA.CONNECTIVITY, :cosim, obj, ch, (; cs = _copy_lt2ut(cs)))
end
