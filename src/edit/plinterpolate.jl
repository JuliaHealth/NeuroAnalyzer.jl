export plinterpolate_channel
export plinterpolate_channel!
export plinterpolate

# sample range (within an epoch) of the time segment seg, in seconds of the epoch time
function _epoch_seg(obj::NA.NEURO, seg::Tuple{Real, Real})::UnitRange{Int64}
    seg[1] < seg[2] || throw(ArgumentError("seg[1] must be < seg[2]."))
    et = obj.epoch_time
    et[1] <= seg[1] && seg[2] <= et[end] ||
        throw(ArgumentError("seg must be within the epoch time [$(et[1]), $(et[end])] s."))
    return vsearch(seg[1], et):vsearch(seg[2], et)
end

"""
    plinterpolate_channel(obj; <keyword arguments>)

Interpolate channel using planar interpolation.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::String`: channel to interpolate
- `ep::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) within to interpolate; `:all`: all epochs
- `seg::Union{Nothing, Tuple{Real, Real}}=nothing`: time segment (from, to) in seconds of the epoch time to interpolate, e.g. a short artifact in a continuous recording; default: the whole epoch(s)
- `imethod::Symbol=:tp`: interpolation method:
    - `:sh`: Shepard
    - `:mq`: Multiquadratic
    - `:imq`: Inverse Multiquadratic
    - `:tp`: ThinPlate
    - `:nn`: Nearest Neighbour
    - `:ga`: Gaussian
    - `:sib`: Sibson (natural neighbour)
    - `:sib1`: Sibson-1 (smooth natural neighbour)
    - `:lap`: Laplace (non-Sibsonian natural neighbour)
    - `:far`: Farin (C1 natural neighbour)
    - `:hiy`: Hiyoshi (C2 natural neighbour)
    - `:tri`: piecewise linear on Delaunay triangles
    - `:sph`: spherical spline (Perrin et al. 1989); delegates to `sphinterpolate_channel()` with its default parameters (EEG only, Cartesian locations required)

The channel is interpolated from the other good signal channels (bad channels are not used), whose locations must be available; the interpolated value is computed exactly at the location of `ch`.
- `reset_bads::Bool=false`: if `true`, unmark the interpolated channel(s) as bad (`obj.header.recording[:bad_channel]`)

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# See also

`sphinterpolate_channel()`, `lrinterpolate_channel()`, `mlinterpolate_channel()`

# Examples

```julia
eeg = plinterpolate_channel(eeg; ch = "Cz")
# from 20 to 22 s
eeg = plinterpolate_channel(eeg; ch = "Cz", seg = (20, 22))
```
"""
function plinterpolate_channel(
    obj::NA.NEURO;
    ch::String,
    ep::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    seg::Union{Nothing, Tuple{Real, Real}} = nothing,
    imethod::Symbol = :tp,
    reset_bads::Bool = false,
)::NA.NEURO
    ep = _ep(obj, ep)
    obj_new = deepcopy(obj)
    plinterpolate_channel!(
        obj_new;
        ch = ch,
        ep = ep,
        seg = seg,
        imethod = imethod,
        reset_bads = reset_bads,
    )

    return obj_new
end

"""
    plinterpolate_channel!(obj; <keyword arguments>)

Interpolate channel using planar interpolation in-place.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ch::String`: channel to interpolate
- `ep::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) within to interpolate; `:all`: all epochs
- `seg::Union{Nothing, Tuple{Real, Real}}=nothing`: time segment (from, to) in seconds of the epoch time to interpolate, e.g. a short artifact in a continuous recording; default: the whole epoch(s)
- `imethod::Symbol=:tp`: interpolation method:
    - `:sh`: Shepard
    - `:mq`: Multiquadratic
    - `:imq`: Inverse Multiquadratic
    - `:tp`: ThinPlate
    - `:nn`: Nearest Neighbour
    - `:ga`: Gaussian
    - `:sib`: Sibson (natural neighbour)
    - `:sib1`: Sibson-1 (smooth natural neighbour)
    - `:lap`: Laplace (non-Sibsonian natural neighbour)
    - `:far`: Farin (C1 natural neighbour)
    - `:hiy`: Hiyoshi (C2 natural neighbour)
    - `:tri`: piecewise linear on Delaunay triangles
    - `:sph`: spherical spline (Perrin et al. 1989); delegates to `sphinterpolate_channel()` with its default parameters (EEG only, Cartesian locations required)

The channel is interpolated from the other good signal channels (bad channels are not used), whose locations must be available; the interpolated value is computed exactly at the location of `ch`.
- `reset_bads::Bool=false`: if `true`, unmark the interpolated channel(s) as bad (`obj.header.recording[:bad_channel]`)

# Returns

- `Nothing`

# See also

`sphinterpolate_channel()`, `lrinterpolate_channel()`, `mlinterpolate_channel()`

# Examples

```julia
plinterpolate_channel!(eeg; ch = "Cz")
# from 20 to 22 s
plinterpolate_channel!(eeg; ch = "Cz", seg = (20, 22))
```
"""
function plinterpolate_channel!(
    obj::NA.NEURO;
    ch::String,
    ep::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    seg::Union{Nothing, Tuple{Real, Real}} = nothing,
    imethod::Symbol = :tp,
    reset_bads::Bool = false,
)::Nothing
    ep = _ep(obj, ep)
    # validate
    _check_var(imethod, _IMETHODS, "imethod")

    # spherical spline: one fixed weight matrix for all samples instead of a fit per sample
    imethod === :sph &&
        return sphinterpolate_channel!(
            obj;
            ch = ch,
            ep = ep,
            seg = seg,
            reset_bads = reset_bads,
        )

    _has_locs(obj)
    _check_epochs(obj, ep)
    ep = _n2v(ep)
    # samples to interpolate within each epoch
    t_rng = isnothing(seg) ? (1:epoch_len(obj)) : _epoch_seg(obj, seg)

    # signal channels of the type of ch (names); the reference channels exclude ch and bad
    # channels
    signal = _signal_channels_like(obj, ch)
    ch in signal ||
        throw(
            ArgumentError(
                "ch must be a signal channel; cannot interpolate non-signal channels.",
            ),
        )
    bad = labels(obj)[obj.header.recording[:bad_channel]]
    ref = setdiff(signal, [ch], bad)
    length(ref) >= 3 || throw(
        ArgumentError("At least 3 good signal channels are needed for interpolation."),
    )

    # channel numbers and locations (matched by label)
    ch_num(l) = findfirst(==(l), labels(obj))
    loc_labels = lowercase.(String.(obj.locs[!, :label]))
    loc_idx = [findfirst(==(lowercase(l)), loc_labels) for l in vcat(ref, ch)]
    any(isnothing, loc_idx) &&
        throw(ArgumentError("Locations of all reference channels and of ch are required."))
    # locations are stored in their original units: scale the montage to the unit sphere
    locs = _locs_unit(obj.locs)
    loc_x = Float64.(locs[Vector{Int64}(loc_idx), :loc_x])
    loc_y = Float64.(locs[Vector{Int64}(loc_idx), :loc_y])
    ref_num = ch_num.(ref)
    ch_idx = ch_num(ch)
    # target: the location of ch
    target = [loc_x[end], loc_y[end]]
    loc_x, loc_y = loc_x[1:(end - 1)], loc_y[1:(end - 1)]

    # the interpolated value is a linear combination of the values of the reference channels:
    # their weights (values interpolated from unit vectors) are the same for all samples
    w = [
        _interpolator(
            imethod, loc_x, loc_y, Float64.(eachindex(ref_num) .== idx),
        )(
            target[1:1],
            target[2:2],
        )[1] for idx in eachindex(ref_num)
    ]

    # value at the location of ch, interpolated from the reference channels at each sample
    for ep_idx in ep
        @views obj.data[ch_idx, t_rng, ep_idx] =
            transpose(obj.data[ref_num, t_rng, ep_idx]) * w
    end

    reset_bads && (obj.header.recording[:bad_channel][ch_idx] = false)

    _history!(obj, "plinterpolate_channel", (; ch, ep, seg, imethod, reset_bads))

    return nothing
end

"""
    plinterpolate(s; <keyword arguments>)

Interpolate a 2-D map (planar interpolation) of channel values, leaving out channel `ch`: the map shows the values that the other channels predict at the location of `ch`.

# Arguments

- `s::AbstractVector`: one value per location (row) of `locs`
- `locs::DataFrame`: columns: channel, labels, loc_radius, loc_theta, loc_x, loc_y, loc_z, loc_radius_sph, loc_theta_sph, loc_phi_sph
- `ch::Int64`: location (row of `locs`) to leave out
- `imethod::Symbol=:tp`: interpolation method:
    - `:sh`: Shepard
    - `:mq`: Multiquadratic
    - `:imq`: Inverse Multiquadratic
    - `:tp`: ThinPlate
    - `:nn`: Nearest Neighbour
    - `:ga`: Gaussian
    - `:sib`: Sibson (natural neighbour)
    - `:sib1`: Sibson-1 (smooth natural neighbour)
    - `:lap`: Laplace (non-Sibsonian natural neighbour)
    - `:far`: Farin (C1 natural neighbour)
    - `:hiy`: Hiyoshi (C2 natural neighbour)
    - `:tri`: piecewise linear on Delaunay triangles
    - `:sph`: spherical spline (Perrin et al. 1989)
- `nmethod::Symbol=:minmax`: method for normalization, see `normalize()`
- `cart::Bool=false`: if true, use Cartesian coordinates, otherwise use polar coordinates
- `ifactor::Int64=100`: interpolation quality (grid size)

# Returns

Named tuple:

- `int_s::Matrix{Float64}`: interpolated map
- `int_x::Vector{Float64}`: X-axis coordinates
- `int_y::Vector{Float64}`: Y-axis coordinates

# See also

`plinterpolate_channel()`, `plot_topo()`
"""
function plinterpolate(
    s::AbstractVector;
    locs::DataFrame,
    ch::Int64,
    imethod::Symbol = :tp,
    nmethod::Symbol = :minmax,
    cart::Bool = false,
    ifactor::Int64 = 100,
)::@NamedTuple{
    int_s::Matrix{Float64},
    int_x::Vector{Float64},
    int_y::Vector{Float64},
}
    # locations are stored in their original units: scale the montage to the unit sphere
    locs = _locs_unit(locs)
    # validate
    length(s) == DataFrames.nrow(locs) ||
        throw(ArgumentError("Length of s must equal the number of locations."))
    ch in eachindex(s) || throw(ArgumentError("ch must be in [1, $(length(s))]."))
    _check_var(imethod, _IMETHODS, "imethod")

    keep = setdiff(eachindex(s), ch)
    if cart
        loc_x = Float64.(locs[keep, :loc_x])
        loc_y = Float64.(locs[keep, :loc_y])
    else
        xy = [pol2cart(locs[idx, :loc_radius], locs[idx, :loc_theta]) for idx in keep]
        loc_x = first.(xy)
        loc_y = last.(xy)
    end

    int_s, int_x, int_y =
        _interpolate2d(Float64.(s[keep]), loc_x, loc_y, ifactor, imethod, nmethod)

    return (; int_s, int_x, int_y)
end
