export noise_cov

"""
    noise_cov(obj; <keyword arguments>)

Estimate the noise covariance matrix (channels × channels) for source localization (minimum norm estimates, beamformers, dipole fitting): from the baseline of epochs (`seg`, e.g. the pre-stimulus interval) or from a recording without the activity of interest (empty-room MEG, resting baseline).

The samples of all epochs (in `seg`) are concatenated and their mean is removed.

- `:empirical`: sample covariance (divided by the number of samples)
- `:ledoit_wolf`: shrinkage of the sample covariance towards a scaled identity matrix with the optimal shrinkage of Ledoit and Wolf (2004): better conditioned, recommended for short baselines or many channels

The covariance is in the units of the channels (μV², fT², (fT/cm)²); channels of different types have similar magnitudes in these units. `reg` adds a fraction of the mean variance of each channel type to its diagonal (regularization).

# Arguments

- `obj::NeuroAnalyzer.NEURO`
- `ch::Union{String, Vector{String}, Regex}`: channel names (e.g. `get_channel(obj; type = ["eeg", "mag", "grad"])`)
- `seg::Union{Nothing, Tuple{Real, Real}}=nothing`: time window (s) of each epoch, e.g. `(-0.2, 0.0)` for a baseline; `nothing`: whole epochs
- `method::Symbol=:empirical`: `:empirical` or `:ledoit_wolf`
- `reg::Real=0.0`: regularization (fraction of the mean variance of each channel type added to the diagonal)

# Returns

- `NeuroAnalyzer.NOISECOV`: covariance (units of the channels), degrees of freedom (number of samples - 1), method, shrinkage, regularization; `header[:sss]`: the data were Maxwell-filtered (`maxwell_filter()`), `header[:sss_rank]`: number of SSS components (used by `whitener()`)

# See also

`whitener()`, `inverse_operator()`, `import_cov()`, `export_cov()`

# Examples

```julia
e = epoch(eeg; marker_value = "s70", offset = 0.2, ep_len = 1)
# baseline of the epochs
nc = noise_cov(e; ch = "eeg", seg = (-0.2, 0))
```
"""
function noise_cov(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    seg::Union{Nothing, Tuple{Real, Real}} = nothing,
    method::Symbol = :empirical,
    reg::Real = 0.0,
)::NA.NOISECOV
    _check_var(method, [:empirical, :ledoit_wolf], "method")
    reg >= 0 || throw(ArgumentError("reg must be ≥ 0."))
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    # samples × channels: all epochs (time window seg)
    t = obj.epoch_time
    idx = if isnothing(seg)
        eachindex(t)
    else
        seg[1] < seg[2] || throw(ArgumentError("seg[1] must be < seg[2]."))
        findall(x -> seg[1] <= x <= seg[2], t)
    end
    isempty(idx) &&
        throw(ArgumentError("No samples in seg $seg (epoch time $(t[1])-$(t[end]) s)."))
    x = reduce(vcat, [permutedims(obj.data[ch, idx, ep]) for ep in axes(obj.data, 3)])
    n = size(x, 1)
    n > length(ch) || _warn(
        "Fewer samples ($n) than channels ($(length(ch))): the covariance is rank-deficient.",
    )
    x = x .- sum(x; dims = 1) ./ n
    c = (x' * x) ./ n

    # Ledoit-Wolf shrinkage (as scikit-learn ledoit_wolf)
    shrinkage = 0.0
    if method === :ledoit_wolf
        p = size(c, 1)
        mu = LinearAlgebra.tr(c) / p
        x2 = x .^ 2
        beta = sum((x2' * x2) ./ n .- c .^ 2) / n
        delta = sum((c - mu * LinearAlgebra.I) .^ 2)
        beta = min(beta, delta)
        shrinkage = delta == 0 ? 0.0 : beta / delta
        c = (1 - shrinkage) .* c
        c[LinearAlgebra.diagind(c)] .+= shrinkage * mu
    end

    # regularization per channel type
    types = obj.header.recording[:channel_type][ch]
    if reg > 0
        for ty in unique(types)
            i = findall(==(ty), types)
            m = sum(c[j, j] for j in i) / length(i)
            for j in i
                c[j, j] += reg * m
            end
        end
    end
    # Maxwell filtering (whitener(): MEG channels whitened together, rank of SSS)
    rec = obj.header.recording
    header = Dict{Symbol, Any}(:n_samples => n, :seg => seg, :sss => get(rec, :sss, false))
    if header[:sss] && haskey(rec, :sss_info) && haskey(rec[:sss_info], :rank)
        header[:sss_rank] = rec[:sss_info][:rank]
    end
    _info(
        "Noise covariance ($method): $(length(ch)) channels, $n samples" *
        (method === :ledoit_wolf ? ", shrinkage $(round(shrinkage; digits = 4))" : ""),
    )
    return NA.NOISECOV(
        c,
        labels(obj)[ch],
        String.(types),
        String.(obj.header.recording[:unit][ch]),
        n - 1,
        method,
        shrinkage,
        Float64(reg),
        header,
        ["noise_cov(OBJ; method = :$method, reg = $reg, seg = $seg)"],
    )
end
