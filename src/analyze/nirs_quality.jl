export nirs_distance
export nirs_sci
export nirs_cv
export nirs_quality

# NIRS: optical channels (described by :wavelength_index / :optode_pairs) come first; for
# each source-detector pair: its label ("S1_D1"), its row in :optode_pairs and the channels
# of the pair of a given type
function _nirs_pairs(
    obj::NA.NEURO,
)::Vector{@NamedTuple{
    label::String,
    src::Int64,
    det::Int64,
    ch::Vector{Int64},
}}
    rec = obj.header.recording
    chp = rec[:optode_pairs]
    n_opt = size(chp, 1)
    out = NamedTuple[]
    seen = Tuple{Int64, Int64}[]
    for j = 1:n_opt
        p = (chp[j, 1], chp[j, 2])
        (p[1] == 0 || p[2] == 0 || p in seen) && continue
        push!(seen, p)
        ch = [k for k = 1:n_opt if (chp[k, 1], chp[k, 2]) == p]
        label = rec[:src_labels][p[1]] * "_" * rec[:det_labels][p[2]]
        push!(out, (; label, src = p[1], det = p[2], ch))
    end

    return out
end

# channels of `pair` of type `type`, ordered by wavelength index
function _nirs_pair_ch(
    obj::NA.NEURO,
    pair::NamedTuple,
    type::String,
)::Vector{Int64}
    rec = obj.header.recording
    ch = [k for k in pair.ch if rec[:channel_type][k] == type]

    return ch[sortperm(rec[:wavelength_index][ch])]
end

# source-detector distance of each NIRS optical channel in mm (NaN: not known) and whether the unit
# of the optode positions is known (if not: in the unit of the positions)
function _nirs_distance(obj::NA.NEURO)::Tuple{Vector{Float64}, Bool}
    rec = obj.header.recording
    chp = rec[:optode_pairs]
    lc = locs_coord(obj)
    # (a guessed unit is not used for distances)
    scale = lc.guessed ? nothing : _length_to_mm(lc.unit)
    pos = Dict(r.label => (r.loc_x, r.loc_y, r.loc_z) for r in eachrow(obj.locs))
    d = fill(NaN, size(chp, 1))
    for j in eachindex(d)
        (chp[j, 1] == 0 || chp[j, 2] == 0) && continue
        s = get(pos, rec[:src_labels][chp[j, 1]], nothing)
        t = get(pos, rec[:det_labels][chp[j, 2]], nothing)
        (isnothing(s) || isnothing(t)) && continue
        d[j] = something(scale, 1.0) * sqrt(sum(abs2, s .- t))
    end
    return d, !isnothing(scale)
end

"""
    nirs_distance(obj)

Calculate the source-detector distance of each NIRS optical channel (the channels described by the optode pairs, i.e. intensity, OD and concentration channels).

The distances are calculated from the 3-D optode positions in `obj.locs` and converted to mm using the unit of the locations (`locs_coord()`, or guessed from the head size if it is not known); if it cannot be determined, mm are assumed (with a warning).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object

# Returns

Named tuple:

- `ch::Vector{String}`: channel labels
- `d::Vector{Float64}`: source-detector distances in mm

# See also

`nirs_cv()`, `nirs_sci()`, `nirs_quality()`
"""
function nirs_distance(
    obj::NA.NEURO,
)::@NamedTuple{
    ch::Vector{String},
    d::Vector{Float64},
}
    # validate
    _check_chtype(obj, "nirs")
    rec = obj.header.recording
    chp = rec[:optode_pairs]
    n_opt = size(chp, 1)
    n_opt > 0 || throw(ArgumentError("OBJ does not contain NIRS optical channels."))

    d, known = _nirs_distance(obj)
    # (NaN: also channels without a source or a detector)
    j = findfirst(j -> isnan(d[j]) && all(>(0), chp[j, :]), 1:n_opt)
    if !isnothing(j)
        sl, dl = rec[:src_labels][chp[j, 1]], rec[:det_labels][chp[j, 2]]
        throw(ArgumentError("Optode locations of $sl / $dl not found in OBJ locs."))
    end
    known || _warn(
        "Length unit of the optode positions is unknown; positions are assumed to be in mm.",
    )

    return (; ch = rec[:label][1:n_opt], d)
end

"""
    nirs_sci(obj; <keyword arguments>)

Calculate the scalp coupling index (SCI) of each NIRS source-detector pair.

The SCI is the correlation between the signals of the two wavelengths of a pair, band-pass filtered in the range of the cardiac pulsation (`flim`). With good optode-scalp coupling, the heartbeat is visible in both wavelengths and the SCI is close to 1; values below about 0.75 indicate poor coupling. The intensity channels are used (or the OD channels, if there are no intensity channels). For pairs with more than two wavelengths, the first two are used.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `flim::Tuple{Real, Real}=(0.5, 2.5)`: frequency range of the cardiac pulsation in Hz; at low sampling rates it ends at half of the sampling rate

# Returns

Named tuple:

- `pair::Vector{String}`: source-detector pairs (e.g. `"S1_D1"`)
- `sci::Matrix{Float64}`: SCI, shape (pairs, epochs)

# See also

`nirs_cv()`, `nirs_quality()`, `nirs_distance()`

# References

1. Pollonini L, Olds C, Abaya H, Bortfeld H, Beauchamp MS, Oghalai JS. Auditory cortex activation to natural speech and simulated cochlear implant speech measured with functional near-infrared spectroscopy. Hearing Research. 2014;309:84–93.
"""
function nirs_sci(
    obj::NA.NEURO;
    flim::Tuple{Real, Real} = (0.5, 2.5),
)::@NamedTuple{
    pair::Vector{String},
    sci::Matrix{Float64},
}
    # validate
    _check_chtype(obj, "nirs")
    fs = sr(obj)
    0 < flim[1] < min(flim[2], fs / 2) ||
        throw(ArgumentError("flim must be in ascending order, between 0 and $(fs / 2) Hz."))
    type = !isempty(get_channel(obj; type = "nirs_int")) ? "nirs_int" : "nirs_od"
    isempty(get_channel(obj; type = type)) &&
        throw(ArgumentError("OBJ does not contain NIRS intensity or OD channels."))

    # (low sampling rates: the range ends at half of the sampling rate)
    band = flim[2] < fs / 2 ? Bandpass(flim[1], flim[2]) : Highpass(flim[1])
    flt = digitalfilter(band, Butterworth(4); fs = fs)
    pairs = [p for p in _nirs_pairs(obj) if length(_nirs_pair_ch(obj, p, type)) >= 2]
    isempty(pairs) && throw(ArgumentError("No source-detector pairs with two wavelengths."))
    ep_n = nepochs(obj)
    sci = zeros(length(pairs), ep_n)
    ch = [_nirs_pair_ch(obj, p, type)[1:2] for p in pairs]
    # filtered signal without its mean
    flt_ch(c, ep_idx) =
        let s = obj.data[c, :, ep_idx]
            filtfilt(flt, s .-= mean(s))
        end
    Threads.@threads for k in CartesianIndices((length(pairs), ep_n))
        idx, ep_idx = Tuple(k)
        s1 = flt_ch(ch[idx][1], ep_idx)
        s2 = flt_ch(ch[idx][2], ep_idx)
        sci[idx, ep_idx] = (std(s1) > 0 && std(s2) > 0) ? cor(s1, s2) : 0.0
    end

    return (; pair = [p.label for p in pairs], sci)
end

"""
    nirs_cv(obj)

Calculate the coefficient of variation (CV) of the NIRS intensity channels: `100 × SD / mean` (in %). High CV (e.g. > 15%) indicates a noisy channel (poor coupling, motion, low light level).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object

# Returns

Named tuple:

- `ch::Vector{String}`: channel labels
- `cv::Matrix{Float64}`: CV in %, shape (channels, epochs)

# See also

`nirs_sci()`, `nirs_quality()`, `nirs_distance()`
"""
function nirs_cv(
    obj::NA.NEURO,
)::@NamedTuple{
    ch::Vector{String},
    cv::Matrix{Float64},
}
    # validate
    _check_chtype(obj, "nirs")
    ch = get_channel(obj; ch = get_channel(obj; type = "nirs_int"))
    isempty(ch) && throw(ArgumentError("OBJ does not contain NIRS intensity channels."))

    cv = zeros(length(ch), nepochs(obj))
    for (idx, c) in enumerate(ch), ep_idx = 1:nepochs(obj)
        s = @view(obj.data[c, :, ep_idx])
        m = mean(abs, s)
        cv[idx, ep_idx] = m > 0 ? 100 * std(s) / m : Inf
    end

    return (; ch = labels(obj)[ch], cv)
end

"""
    nirs_quality(obj; <keyword arguments>)

Assess the signal quality of each NIRS source-detector pair: scalp coupling index (SCI, see `nirs_sci()`), coefficient of variation of the intensity channels (CV, see `nirs_cv()`; the largest CV of the pair's wavelengths) and the source-detector distance (see `nirs_distance()`). A pair is marked as bad if its SCI is below `sci_t` or its CV is above `cv_t`. For epoched objects, the SCI and CV are averaged over epochs.

Bad pairs can be removed using `delete_channel()` (`pair`).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `sci_t::Real=0.75`: SCI threshold
- `cv_t::Real=15`: CV threshold in % (ignored if there are no intensity channels)
- `flim::Tuple{Real, Real}=(0.5, 2.5)`: frequency range of the cardiac pulsation in Hz (for the SCI); at low sampling rates it ends at half of the sampling rate

# Returns

- `DataFrame`: columns `pair`, `distance` (mm), `sci`, `cv` (`NaN` without intensity channels), `bad`

# See also

`nirs_cv()`, `nirs_sci()`, `nirs_distance()`, `nirs_dpf()`

# Examples

```julia
q = nirs_quality(nirs; sci_t = 0.75, cv_t = 15)
```
"""
function nirs_quality(
    obj::NA.NEURO;
    sci_t::Real = 0.75,
    cv_t::Real = 15,
    flim::Tuple{Real, Real} = (0.5, 2.5),
)::DataFrame
    # validate
    _check_chtype(obj, "nirs")
    -1 <= sci_t <= 1 || throw(ArgumentError("sci_t must be in [-1, 1]."))
    cv_t > 0 || throw(ArgumentError("cv_t must be > 0."))

    s = nirs_sci(obj; flim = flim)
    sci = vec(mean(s.sci; dims = 2))
    pairs = Dict(p.label => p for p in _nirs_pairs(obj))
    dist = nirs_distance(obj).d

    cv = fill(NaN, length(s.pair))
    has_int = !isempty(get_channel(obj; type = "nirs_int"))
    if has_int
        c = nirs_cv(obj)
        cv_ch = Dict(zip(c.ch, vec(mean(c.cv; dims = 2))))
        for (idx, p) in enumerate(s.pair)
            ch = _nirs_pair_ch(obj, pairs[p], "nirs_int")
            cv[idx] = maximum(cv_ch[labels(obj)[k]] for k in ch)
        end
    end
    d = [dist[first(pairs[p].ch)] for p in s.pair]
    bad = (sci .< sci_t) .|| (has_int .&& (cv .> cv_t))

    return DataFrame(; pair = s.pair, distance = d, sci = sci, cv = cv, bad = bad)
end

# NIRS channel locations: midpoints of the source and detector of each optical channel
# (labels = channel labels), e.g. for topographical maps of channel values
function _nirs_chlocs(obj::NA.NEURO)::DataFrame
    rec = obj.header.recording
    chp = rec[:optode_pairs]
    lbl = String[]
    xyz = Vector{Float64}[]
    for j in axes(chp, 1)
        (chp[j, 1] == 0 || chp[j, 2] == 0) && continue
        si = findfirst(==(rec[:src_labels][chp[j, 1]]), obj.locs[!, :label])
        di = findfirst(==(rec[:det_labels][chp[j, 2]]), obj.locs[!, :label])
        (isnothing(si) || isnothing(di)) && continue
        push!(lbl, rec[:label][j])
        push!(
            xyz,
            [(obj.locs[si, c] + obj.locs[di, c]) / 2 for c in (:loc_x, :loc_y, :loc_z)],
        )
    end
    n = length(lbl)
    locs = DataFrame(
        :label => lbl,
        :loc_radius => zeros(n),
        :loc_theta => zeros(n),
        :loc_x => [p[1] for p in xyz],
        :loc_y => [p[2] for p in xyz],
        :loc_z => [p[3] for p in xyz],
        :loc_radius_sph => zeros(n),
        :loc_theta_sph => zeros(n),
        :loc_phi_sph => zeros(n),
    )
    _locs_convert!(locs; from = :cart, to = [:sph, :pol])

    return locs
end
