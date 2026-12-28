export mlinterpolate_channel
export mlinterpolate_channel!

"""
    mlinterpolate_channel(obj; <keyword arguments>)

Interpolate a single channel in a specified epoch using a machine-learning regression model trained on the remaining epochs.

The model is trained with all other signal channels as features and the target channel as the response. After training, the fitted model predicts the target channel's values for the epoch to interpolate.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::String`: name of the channel to interpolate
- `ep::Int64`: index of the epoch to interpolate
- `ep_ref::Union{Int64, Vector{Int64}, AbstractUnitRange{Int64}}=setdiff(_c(nepochs(obj)), ep)`: reference epochs used for training; default is all epochs except `ep`
- `model::Union{Symbol, Function}=:rf`: regression model:
    - `:rf`: random forest (Breiman 2001; one third of the channels tried at each split, at least 5 samples in a leaf)
    - a function `(x, y, x_new) -> y_new`: fits any other model to the features `x` (samples × channels) and the response `y`, and returns its predictions (a vector) for the rows of `x_new`
- `ntrees::Int64=100`: number of trees of the random forest
- `rng::AbstractRNG=Random.default_rng()`: random number generator of the random forest (e.g. `Random.Xoshiro(1)` for reproducible results)
- `reset_bads::Bool=false`: if `true`, unmark the interpolated channel(s) as bad (`obj.header.recording[:bad_channel]`)

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object with the specified channel/epoch replaced by the model's prediction

# See also

`lrinterpolate_channel()`, `plinterpolate_channel()`, `sphinterpolate_channel()`

# Examples

```julia
e = epoch(eeg; ep_len = 10)
e = mlinterpolate_channel(e; ch = "Cz", ep = 1, ep_ref = 2:4)
```
"""
function mlinterpolate_channel(
    obj::NA.NEURO;
    ch::String,
    ep::Int64,
    ep_ref::Union{Int64, Vector{Int64}, AbstractUnitRange{Int64}} = setdiff(
        _c(nepochs(obj)),
        ep,
    ),
    model::Union{Symbol, Function} = :rf,
    ntrees::Int64 = 100,
    rng::AbstractRNG = Random.default_rng(),
    reset_bads::Bool = false,
)::NA.NEURO
    obj_new = deepcopy(obj)
    mlinterpolate_channel!(
        obj_new;
        ch = ch,
        ep = ep,
        ep_ref = ep_ref,
        model = model,
        ntrees = ntrees,
        rng = rng,
        reset_bads = reset_bads,
    )

    return obj_new
end

"""
    mlinterpolate_channel!(obj; <keyword arguments>)

Interpolate a single channel in a specified epoch in-place using a machine-learning regression model trained on the remaining epochs.

The model is trained with all other signal channels as features and the target channel as the response. After training, the fitted model predicts the target channel's values for the epoch to interpolate.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ch::String`: name of the channel to interpolate
- `ep::Int64`: index of the epoch to interpolate
- `ep_ref::Union{Int64, Vector{Int64}, AbstractUnitRange{Int64}}=setdiff(_c(nepochs(obj)), ep)`: reference epochs used for training; default is all epochs except `ep`
- `model::Union{Symbol, Function}=:rf`: regression model:
    - `:rf`: random forest (Breiman 2001; one third of the channels tried at each split, at least 5 samples in a leaf)
    - a function `(x, y, x_new) -> y_new`: fits any other model to the features `x` (samples × channels) and the response `y`, and returns its predictions (a vector) for the rows of `x_new`
- `ntrees::Int64=100`: number of trees of the random forest
- `rng::AbstractRNG=Random.default_rng()`: random number generator of the random forest (e.g. `Random.Xoshiro(1)` for reproducible results)
- `reset_bads::Bool=false`: if `true`, unmark the interpolated channel(s) as bad (`obj.header.recording[:bad_channel]`)

# Returns

- `Nothing`

# See also

`lrinterpolate_channel()`, `plinterpolate_channel()`, `sphinterpolate_channel()`

# Examples

```julia
e = epoch(eeg; ep_len = 10)
mlinterpolate_channel!(e; ch = "Cz", ep = 1, ep_ref = 2:4)
```
"""
function mlinterpolate_channel!(
    obj::NA.NEURO;
    ch::String,
    ep::Int64,
    ep_ref::Union{Int64, Vector{Int64}, AbstractUnitRange{Int64}} = setdiff(
        _c(nepochs(obj)),
        ep,
    ),
    model::Union{Symbol, Function} = :rf,
    ntrees::Int64 = 100,
    rng::AbstractRNG = Random.default_rng(),
    reset_bads::Bool = false,
)::Nothing
    model isa Symbol && _check_var(model, [:rf], "model")
    ntrees >= 1 || throw(ArgumentError("ntrees must be ≥ 1."))

    # signal channels of the type of ch: names and numbers
    channel_labels = _signal_channels_like(obj, ch)
    channel_indices = [findfirst(==(l), labels(obj)) for l in channel_labels]

    # validate
    length(channel_indices) > 1 ||
        throw(ArgumentError("Signal must contain > 1 signal channel."))
    ch in channel_labels ||
        throw(
            ArgumentError(
                "\"$ch\" is not a signal channel; cannot interpolate non-signal channels.",
            ),
        )
    nepochs(obj) > 1 ||
        throw(ArgumentError("Training the model requires > 1 epoch."))
    _check_epochs(obj, ep)
    _check_epochs(obj, ep_ref)
    ep in ep_ref && throw(ArgumentError("ep ($ep) must not be included in ep_ref."))

    ch_idx = get_channel(obj; ch = ch)[1]     # String → Int64

    # ------------------------------------------------------------------ #
    # build training data from reference epochs                          #
    # flatten the selected epochs into a single time axis:               #
    #   (ch × samples × n_ref_epochs) → (ch × samples*n_ref_epochs)      #
    # ------------------------------------------------------------------ #
    # extract only the signal channels from the reference epochs
    ref_data = obj.data[channel_indices, :, ep_ref] # signal ch × samples × ep_ref
    n_ch_sig = length(channel_indices)
    n_samples = epoch_len(obj)
    n_ref = length(ep_ref)

    # reshape to (signal_channels × total_samples)
    ref_flat = reshape(ref_data, n_ch_sig, n_samples * n_ref)

    # find the position of ch_idx within channel_indices (1-based into ref_flat)
    ch_pos = findfirst(==(ch_idx), channel_indices)
    ch_ref_pos = setdiff(1:n_ch_sig, ch_pos)

    # target vector: the channel to interpolate, flattened over reference epochs
    y = ref_flat[ch_pos, :]

    # feature matrices (rows = samples) of the reference epochs and of the epoch to
    # reconstruct: all other signal channels, in the same order
    x = permutedims(ref_flat[ch_ref_pos, :])
    x_new = permutedims(obj.data[channel_indices[ch_ref_pos], :, ep])

    # ------------------------------------------------------------------ #
    # Train the model, predict the reference epochs and the interpolated #
    # epoch                                                              #
    # ------------------------------------------------------------------ #
    x_all = vcat(x, x_new)
    y_all = if model === :rf
        RandomForest.rf_predict(
            RandomForest.rf_fit(x, y; ntrees = ntrees, rng = rng), x_all,
        )
    else
        model(x, y, x_all)
    end
    (y_all isa AbstractVector{<:Real} && length(y_all) == size(x_all, 1)) || throw(
        ArgumentError("model must return a vector with one value for each row of x_new."),
    )

    # report training accuracy metrics for diagnostics
    err = y .- y_all[eachindex(y)]
    _info("Training accuracy on reference epochs:")
    _info("  R²:   $(round(1 - sum(abs2, err) / sum(abs2, y .- mean(y)); digits = 4))")
    _info("  RMSE: $(round(sqrt(mean(abs2, err)); digits = 4))")

    obj.data[ch_idx, :, ep] = y_all[(length(y) + 1):end]

    reset_bads && (obj.header.recording[:bad_channel][ch_idx] = false)

    _history!(obj, "mlinterpolate_channel", (; ch, ep, ep_ref, model, ntrees, reset_bads))

    return nothing
end
