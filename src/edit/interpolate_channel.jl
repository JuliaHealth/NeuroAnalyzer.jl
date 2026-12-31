export interpolate_channel
export interpolate_channel!

# methods of interpolate_channel() and their arguments (besides `ch` and `method`)
const _INTERPOLATE_ARGS = (
    sph = (:ep, :seg, :m, :n, :lambda, :reset_bads),
    pl = (:ep, :seg, :imethod, :reset_bads),
    lr = (:ep, :ep_ref, :seg, :reset_bads),
    ml = (:ep, :ep_ref, :model, :ntrees, :rng, :reset_bads),
)

"""
    interpolate_channel(obj; <keyword arguments>)

Interpolate channel(s) from the other good channels, e.g. to repair a bad channel, a bad epoch or a short artifact.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel(s) to interpolate; one channel (`String`) for `:pl`, `:lr` and `:ml`
- `method::Symbol=:sph`: interpolation method:
    - `:sph`: spherical splines (Perrin et al. 1989) fitted to the good channels; EEG only, needs channel locations (Cartesian coordinates)
    - `:pl`: planar interpolation of the good channels of the same type; needs channel locations
    - `:lr`: linear regression: the channel is modelled as a linear combination of the good channels; needs data in which the channel is good (other epochs or the rest of the epoch)
    - `:ml`: as `:lr`, with a machine-learning regression model
- `reset_bads::Bool=false`: if `true`, unmark the interpolated channel(s) as bad (`obj.header.recording[:bad_channel]`)

Arguments of the methods `:sph` and `:pl`:

- `ep::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) within to interpolate; `:all`: all epochs
- `seg::Union{Nothing, Tuple{Real, Real}}=nothing`: time segment (from, to) in seconds of the epoch time to interpolate, e.g. a short artifact in a continuous recording; default: the whole epoch(s)
- `m::Int64=4` (`:sph`): spline flexibility constant; must be in `[2, 10]`; higher values give a smoother (stiffer) spline
- `n::Int64=50` (`:sph`): number of Legendre terms; must be ≥ 1
- `lambda::Real=1e-5` (`:sph`): regularization (smoothing) of the spline fit; must be ≥ 0
- `imethod::Symbol=:tp` (`:pl`): method of the planar interpolation:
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
    - `:sph`: spherical spline, the same as `method = :sph`

Arguments of the methods `:lr` and `:ml`:

- `ep::Int64`: number of the epoch to interpolate (`:lr`: `1` for a continuous signal)
- `ep_ref::Union{Int64, Vector{Int64}, AbstractUnitRange{Int64}}`: reference epochs used for training; default: all epochs except `ep`
- `seg::Union{Nothing, Tuple{Real, Real}}=nothing` (`:lr`): time segment (from, to) in seconds of the epoch time to interpolate; the samples of epoch `ep` outside the segment are added to the training data, so that a segment of a continuous signal can be repaired; default: the whole epoch (requires reference epochs)
- `model::Union{Symbol, Function}=:rf` (`:ml`): regression model:
    - `:rf`: random forest (Breiman 2001; one third of the channels tried at each split, at least 5 samples in a leaf)
    - a function `(x, y, x_new) -> y_new`: fits any other model to the features `x` (samples × channels) and the response `y`, and returns its predictions (a vector) for the rows of `x_new`
- `ntrees::Int64=100` (`:ml`): number of trees of the random forest
- `rng::AbstractRNG=Random.default_rng()` (`:ml`): random number generator of the random forest (e.g. `Random.Xoshiro(1)` for reproducible results)

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# Notes

- Bad channels are not used to interpolate the other channels (`:ml` uses all signal channels).
- `:sph`: the electrode positions are projected onto the unit sphere; each interpolated channel is a fixed weighted sum of the good channels, computed once and applied to all samples.
- `:pl`: the interpolated value is computed exactly at the location of `ch`.

# See also

`study_interpolate!()`, `delete_channel()`, `epoch_reject()`

# Examples

```julia
eeg = interpolate_channel(eeg; ch = ["Fp1", "Cz"])
# from 20 to 22 s
eeg = interpolate_channel(eeg; ch = "Cz", method = :pl, seg = (20, 22))
# epoch 1; the model is fitted to the other epochs
e = epoch(eeg; ep_len = 10)
e = interpolate_channel(e; ch = "Cz", method = :lr, ep = 1)
```

# References

Perrin F, Pernier J, Bertrand O, Echallier JF. Spherical splines for scalp potential and current density mapping. Electroencephalography and Clinical Neurophysiology. 1989;72(2):184–187.
"""
function interpolate_channel(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    method::Symbol = :sph,
    kwargs...,
)::NA.NEURO
    obj_new = deepcopy(obj)
    interpolate_channel!(obj_new; ch, method, kwargs...)

    return obj_new
end

"""
    interpolate_channel!(obj; <keyword arguments>)

Interpolate channel(s) from the other good channels in-place, e.g. to repair a bad channel, a bad epoch or a short artifact.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ch::Union{String, Vector{String}, Regex}`: channel(s) to interpolate; one channel (`String`) for `:pl`, `:lr` and `:ml`
- `method::Symbol=:sph`: interpolation method:
    - `:sph`: spherical splines (Perrin et al. 1989) fitted to the good channels; EEG only, needs channel locations (Cartesian coordinates)
    - `:pl`: planar interpolation of the good channels of the same type; needs channel locations
    - `:lr`: linear regression: the channel is modelled as a linear combination of the good channels; needs data in which the channel is good (other epochs or the rest of the epoch)
    - `:ml`: as `:lr`, with a machine-learning regression model
- `reset_bads::Bool=false`: if `true`, unmark the interpolated channel(s) as bad (`obj.header.recording[:bad_channel]`)

Arguments of the methods `:sph` and `:pl`:

- `ep::Union{Int64, AbstractVector{<:Integer}, Symbol}=:all`: epoch number(s) within to interpolate; `:all`: all epochs
- `seg::Union{Nothing, Tuple{Real, Real}}=nothing`: time segment (from, to) in seconds of the epoch time to interpolate, e.g. a short artifact in a continuous recording; default: the whole epoch(s)
- `m::Int64=4` (`:sph`): spline flexibility constant; must be in `[2, 10]`; higher values give a smoother (stiffer) spline
- `n::Int64=50` (`:sph`): number of Legendre terms; must be ≥ 1
- `lambda::Real=1e-5` (`:sph`): regularization (smoothing) of the spline fit; must be ≥ 0
- `imethod::Symbol=:tp` (`:pl`): method of the planar interpolation:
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
    - `:sph`: spherical spline, the same as `method = :sph`

Arguments of the methods `:lr` and `:ml`:

- `ep::Int64`: number of the epoch to interpolate (`:lr`: `1` for a continuous signal)
- `ep_ref::Union{Int64, Vector{Int64}, AbstractUnitRange{Int64}}`: reference epochs used for training; default: all epochs except `ep`
- `seg::Union{Nothing, Tuple{Real, Real}}=nothing` (`:lr`): time segment (from, to) in seconds of the epoch time to interpolate; the samples of epoch `ep` outside the segment are added to the training data, so that a segment of a continuous signal can be repaired; default: the whole epoch (requires reference epochs)
- `model::Union{Symbol, Function}=:rf` (`:ml`): regression model:
    - `:rf`: random forest (Breiman 2001; one third of the channels tried at each split, at least 5 samples in a leaf)
    - a function `(x, y, x_new) -> y_new`: fits any other model to the features `x` (samples × channels) and the response `y`, and returns its predictions (a vector) for the rows of `x_new`
- `ntrees::Int64=100` (`:ml`): number of trees of the random forest
- `rng::AbstractRNG=Random.default_rng()` (`:ml`): random number generator of the random forest (e.g. `Random.Xoshiro(1)` for reproducible results)

# Returns

- `Nothing`

# Notes

- Bad channels are not used to interpolate the other channels (`:ml` uses all signal channels).
- `:sph`: the electrode positions are projected onto the unit sphere; each interpolated channel is a fixed weighted sum of the good channels, computed once and applied to all samples.
- `:pl`: the interpolated value is computed exactly at the location of `ch`.

# See also

`study_interpolate!()`, `delete_channel()`, `epoch_reject()`

# Examples

```julia
interpolate_channel!(eeg; ch = ["Fp1", "Cz"])
# from 20 to 22 s
interpolate_channel!(eeg; ch = "Cz", method = :pl, seg = (20, 22))
# epoch 1; the model is fitted to the other epochs
e = epoch(eeg; ep_len = 10)
interpolate_channel!(e; ch = "Cz", method = :lr, ep = 1)
```

# References

Perrin F, Pernier J, Bertrand O, Echallier JF. Spherical splines for scalp potential and current density mapping. Electroencephalography and Clinical Neurophysiology. 1989;72(2):184–187.
"""
function interpolate_channel!(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    method::Symbol = :sph,
    kwargs...,
)::Nothing
    _check_method_args("interpolate_channel", _INTERPOLATE_ARGS, method, kwargs)
    method === :sph && return _sphinterpolate_channel!(obj; ch, kwargs...)
    ch isa String ||
        throw(ArgumentError("ch must be one channel (String) for method = :$method."))
    method === :pl && return _plinterpolate_channel!(obj; ch, kwargs...)
    method === :lr && return _lrinterpolate_channel!(obj; ch, kwargs...)
    return _mlinterpolate_channel!(obj; ch, kwargs...)
end
