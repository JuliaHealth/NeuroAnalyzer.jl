export lrinterpolate_channel
export lrinterpolate_channel!

"""
    lrinterpolate_channel(obj; <keyword arguments>)

Interpolate channel using linear regression: the channel is modelled as a linear combination of the other good signal channels (bad channels are not used), the model is fitted to reference data and used to predict the channel.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::String`: channel to interpolate
- `ep::Int64`: epoch index to interpolate (`1` for a continuous signal)
- `ep_ref::Union{Int64, Vector{Int64}, AbstractUnitRange{Int64}}=setdiff(_c(nepochs(obj)), ep)`: reference epochs used for training; default is all epochs except `ep`
- `seg::Union{Nothing, Tuple{Real, Real}}=nothing`: time segment (from, to) in seconds of the epoch time to interpolate; the samples of epoch `ep` outside the segment are added to the training data, so that a segment of a continuous signal can be repaired; default: the whole epoch (requires reference epochs)
- `reset_bads::Bool=false`: if `true`, unmark the interpolated channel(s) as bad (`obj.header.recording[:bad_channel]`)

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# See also

`mlinterpolate_channel()`, `plinterpolate_channel()`, `sphinterpolate_channel()`

# Examples

```julia
e = epoch(eeg; ep_len = 10)
# epoch 1; the model is fitted to the other epochs
e = lrinterpolate_channel(e; ch = "Cz", ep = 1)
# from 20 to 22 s of a continuous signal
eeg = lrinterpolate_channel(eeg; ch = "Cz", ep = 1, seg = (20, 22))
```
"""
function lrinterpolate_channel(
    obj::NA.NEURO;
    ch::String,
    ep::Int64,
    ep_ref::Union{Int64, Vector{Int64}, AbstractUnitRange{Int64}} = setdiff(
        _c(nepochs(obj)),
        ep,
    ),
    seg::Union{Nothing, Tuple{Real, Real}} = nothing,
    reset_bads::Bool = false,
)::NA.NEURO
    obj_new = deepcopy(obj)
    lrinterpolate_channel!(
        obj_new; ch = ch, ep = ep, ep_ref = ep_ref, seg = seg, reset_bads = reset_bads,
    )

    return obj_new
end

"""
    lrinterpolate_channel!(obj; <keyword arguments>)

Interpolate channel using linear regression in-place: the channel is modelled as a linear combination of the other good signal channels (bad channels are not used), the model is fitted to reference data and used to predict the channel.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ch::String`: channel to interpolate
- `ep::Int64`: epoch index to interpolate (`1` for a continuous signal)
- `ep_ref::Union{Int64, Vector{Int64}, AbstractUnitRange{Int64}}=setdiff(_c(nepochs(obj)), ep)`: reference epochs used for training; default is all epochs except `ep`
- `seg::Union{Nothing, Tuple{Real, Real}}=nothing`: time segment (from, to) in seconds of the epoch time to interpolate; the samples of epoch `ep` outside the segment are added to the training data, so that a segment of a continuous signal can be repaired; default: the whole epoch (requires reference epochs)
- `reset_bads::Bool=false`: if `true`, unmark the interpolated channel(s) as bad (`obj.header.recording[:bad_channel]`)

# Returns

- `Nothing`

# See also

`mlinterpolate_channel()`, `plinterpolate_channel()`, `sphinterpolate_channel()`

# Examples

```julia
e = epoch(eeg; ep_len = 10)
# epoch 1; the model is fitted to the other epochs
lrinterpolate_channel!(e; ch = "Cz", ep = 1)
# from 20 to 22 s of a continuous signal
lrinterpolate_channel!(eeg; ch = "Cz", ep = 1, seg = (20, 22))
```
"""
function lrinterpolate_channel!(
    obj::NA.NEURO;
    ch::String,
    ep::Int64,
    ep_ref::Union{Int64, Vector{Int64}, AbstractUnitRange{Int64}} = setdiff(
        _c(nepochs(obj)),
        ep,
    ),
    seg::Union{Nothing, Tuple{Real, Real}} = nothing,
    reset_bads::Bool = false,
)::Nothing
    # resolve channel names to integer indices
    ch_idx = get_channel(obj; ch = ch)
    isempty(ch_idx) && throw(ArgumentError("No channels selected."))
    ch_idx = ch_idx[1]
    # signal channels of the type of ch
    channels = Int64[
        findfirst(==(l), labels(obj)) for
        l in _signal_channels_like(obj, labels(obj)[ch_idx])
    ]
    ch_idx in channels ||
        throw(
            ArgumentError(
                "ch must be a signal channel; cannot interpolate non-signal channels.",
            ),
        )
    _check_epochs(obj, ep)
    ep_ref = _n2v(ep_ref)
    _check_epochs(obj, ep_ref)
    ep in ep_ref && throw(ArgumentError("ep must not be in ep_ref."))
    # predictors: the other good signal channels
    ch_ref = setdiff(channels, ch_idx, findall(obj.header.recording[:bad_channel]))
    isempty(ch_ref) && throw(ArgumentError("No good signal channels to predict ch from."))

    # samples to predict; training data: the reference epochs (all samples) and the
    # samples of epoch ep outside the segment
    if isnothing(seg)
        isempty(ep_ref) && throw(
            ArgumentError(
                "Training the model requires reference epochs (or a segment, seg).",
            ),
        )
        t_rng = 1:epoch_len(obj)
        t_train = Int64[]
    else
        t_rng = _epoch_seg(obj, seg)
        t_train = setdiff(1:epoch_len(obj), t_rng)
    end
    y = vcat(vec(obj.data[ch_idx, :, ep_ref]), obj.data[ch_idx, t_train, ep])
    # predictors in columns, the first one is the intercept
    x = ones(length(y), length(ch_ref) + 1)
    n_ref = length(ep_ref) * epoch_len(obj)
    for (i, c) in enumerate(ch_ref)
        @views x[1:n_ref, i + 1] .= vec(obj.data[c, :, ep_ref])
        @views x[(n_ref + 1):end, i + 1] .= obj.data[c, t_train, ep]
    end
    length(y) > length(ch_ref) + 1 ||
        throw(
            ArgumentError("Not enough training samples for $(length(ch_ref)) predictors."),
        )

    # linear regression of ch on the other signal channels (matrices: a formula would be compiled
    # for each number of channels)
    linear_regressor = GLM.lm(x, y)

    # accuracy on the training data
    err = y .- GLM.predict(linear_regressor)
    R2, R2adj, aic, bic = infcrit(linear_regressor)
    _info("Accuracy report (training data):")
    _info(" R²: $(round(R2, digits = 3))")
    _info(" R² adj: $(round(R2adj, digits = 3))")
    _info(" AIC: $(round(aic, digits = 3))")
    _info(" BIC: $(round(bic, digits = 3))")
    _info(" RMSE: $(round(sqrt(mean(abs2, err)), digits = 3))")
    _info(" MAE: $(round(mean(abs, err), digits = 3))")

    # predict ch in epoch ep (within the segment) from the other channels
    x_ep = hcat(ones(length(t_rng)), obj.data[ch_ref, t_rng, ep]')
    obj.data[ch_idx, t_rng, ep] = GLM.predict(linear_regressor, x_ep)

    reset_bads && (obj.header.recording[:bad_channel][ch_idx] = false)

    _history!(obj, "lrinterpolate_channel", (; ch, ep, ep_ref, seg, reset_bads))

    return nothing
end
