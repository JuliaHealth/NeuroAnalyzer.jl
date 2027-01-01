export corr

"""
    corr(obj1, obj2; <keyword arguments>)

Compute the Pearson correlation between paired channels across two NEURO objects.

# Arguments

- `obj1::NeuroAnalyzer.NEURO`: input NEURO object
- `obj2::NeuroAnalyzer.NEURO`: input NEURO object
- `ch1::Union{String, Vector{String}, Regex}`: channel name(s)
- `ch2::Union{String, Vector{String}, Regex}`: channel name(s)
- `ep1::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj1`; `:all`: all epochs
- `ep2::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) in `obj2`; `:all`: all epochs
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true` and both objects are continuous, the samples in bad segments of either object (markers of type `"BAD"` of all channels or of the selected channels) are removed from both signals, so that the samples stay paired (default: the `exclude_bad_segments` preference, see `set_prefs()`)

# Returns

`NeuroAnalyzer.CONNECTIVITY`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `cor::Matrix{Float64}`: correlation coefficients, shape `(pairs, epochs)`

# See also

`plot(connectivity)`, `corm()`, `covm()`, `cosim()`, `cor_test()`

# Examples

```julia
r = corr(eeg, eeg; ch1 = ["F3", "C3"], ch2 = ["F4", "C4"])
plot(r)
```
"""
function corr(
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
    cr = zeros(ch_n, ep_n)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        cr[ch_idx, ep_idx] = cor(
            @view(s1[ch_idx, :, ep_idx]),
            @view(s2[ch_idx, :, ep_idx]),
        )
    end

    return _result(NA.CONNECTIVITY, :corr, obj1, ch1, obj2, ch2, (; cor = cr); ep = ep1)
end

"""
    corr(obj; <keyword arguments>)

Compute the Pearson correlation between all channel pairs within a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true`, bad segments (markers of type `"BAD"` of all channels or of the selected channels) of a continuous signal are not used: their samples are removed and the remaining parts are joined (default: the `exclude_bad_segments` preference, see `set_prefs()`)

# Returns

`NeuroAnalyzer.CONNECTIVITY`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `cor::Array{Float64, 3}`: correlation coefficient, shape `(channels, channels, epochs)`

# See also

`plot(connectivity)`, `corm()`, `covm()`, `cosim()`, `cor_test()`
"""
function corr(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    exclude_bad_segments::Bool = _exclude_bad_segments(),
)::NA.CONNECTIVITY
    # resolve channel names to integer indices, optionally skipping bad channels
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))
    # samples of a channel next to each other in memory
    x = Array{Float64}(permutedims(_seg_data(obj, ch, exclude_bad_segments), (2, 1, 3)))
    x .-= mean(x; dims = 1)
    nx = sqrt.(sum(abs2, x; dims = 1))

    # number of channels
    ch_n = length(ch)
    # number of epochs
    ep_n = nepochs(obj)

    # pre-allocate symmetric output: channels × channels × epochs
    # only the lower triangle is computed
    cr = zeros(ch_n, ch_n, ep_n)

    # calculate over channel and epochs
    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx1, ep_idx = idx[1], idx[2]
        for ch_idx2 = 1:ch_idx1
            r =
                _dot(@view(x[:, ch_idx1, ep_idx]), @view(x[:, ch_idx2, ep_idx])) /
                (nx[1, ch_idx1, ep_idx] * nx[1, ch_idx2, ep_idx])
            # rounding errors
            cr[ch_idx1, ch_idx2, ep_idx] = clamp(r, -1.0, 1.0)
        end
    end

    # mirror the lower triangle to the upper triangle to produce the full symmetric matrix
    return _result(NA.CONNECTIVITY, :corr, obj, ch, (; cor = _copy_lt2ut(cr)))
end
