export ica_decompose
export ica_remove
export ica_remove!
export ica_find_artifacts

"""
    _ica_decompose(s; <keyword arguments>)

Decompose a signal into Independent Components (ICs) using the FastICA algorithm.

# Arguments

- `s::AbstractMatrix`: input signal, shape `(channels,  samples)`
- `n::Int`: number of independent components to extract
- `iter::Int=100`: max iterations per tolerance level
- `f::Symbol=:tanh`: nonlinear function for neg-entropy approximation (`:tanh` or `:gaus`)
- `rng::AbstractRNG=Random.Xoshiro(42)`: random number generator of the initial unmixing matrix

# Returns

Named tuple:

- `ic::Matrix{Float64}`: independent components, shape (n, samples)
- `ic_mw::Matrix{Float64}`: mixing matrix (component weights at the channels), shape (channels, n)
"""
function _ica_decompose(
    s::AbstractMatrix;
    n::Int64,
    iter::Int64 = 100,
    f::Symbol = :tanh,
    rng::AbstractRNG = Random.Xoshiro(42),
)::@NamedTuple{
    ic::Matrix{Float64},
    ic_mw::Matrix{Float64},
}
    # validate
    _check_var(f, [:tanh, :gaus], "f")
    n >= 1 || throw(ArgumentError("n must be ≥ 1."))
    n <= size(s, 1) || throw(ArgumentError("n must be ≤ number of channels."))

    # map symbols to MultivariateStats functors
    functor = f === :tanh ? MultivariateStats.Tanh(1.0) : MultivariateStats.Gaus()

    # tolerance schedule: try strictest first, fallback to looser if convergence fails
    tols = [1.0e-6, 1.0e-5, 1.0e-4, 1.0e-3, 1.0e-2, 0.1, 0.5, 0.9, 0.99]
    model = nothing
    final_tol = nothing

    _warn("Signal should be artifact-cleaned and HP filtered (1-2 Hz) before ICA.")
    _info("Attempting to calculate $n components across $(length(tols)) tolerance levels")
    _info(
        "Training will end when W change = $(tols[end]) or after $(iter * length(tols)) steps",
    )
    _info("Data will be demeaned and pre-whitened")

    final_tol = nothing

    # initialize progress bar
    progbar = Progress(
        iter * length(tols);
        dt = 1,
        barlen = 20,
        color = :white,
        enabled = _progress_bar(),
    )

    # centered and whitened signal: the same for all tolerances
    ms = mean(s; dims = 2)
    z = s .- ms
    e = LinearAlgebra.eigen(z * transpose(z) .* (1.0 / (size(s, 2) - 1)))
    ord = sortperm(e.values; rev = true)[1:n]
    w0 = e.vectors[:, ord] ./ sqrt.(e.values[ord])'
    z = transpose(w0) * z

    for tol in tols
        # attempt fit with current tolerance
        w = _fastica!(randn(rng, eltype(s), n, n), z, functor, iter, tol)
        if isnothing(w)
            # not converged
            _progress_bar() && next!(progbar)
        else
            model = w0 * w
            final_tol = tol
            break # exit loop if converged
        end
    end
    # the loop stops at the first tolerance that converges
    _progress_bar() && finish!(progbar)

    model === nothing &&
        throw(ErrorException("ICA failed to converge even at highest tolerance."))
    _info("Converged at tolerance: $final_tol")

    # W is the unmixing matrix; ic_mw is the mixing matrix (W⁻¹ or W⁺)
    # transpose used to align with signal reconstruction logic (channels × components)
    ic_mw = n == size(s, 1) ? inv(model)' : pinv(model)'
    ic_mw = Matrix(ic_mw)
    ic = transpose(model) * (s .- ms)

    return (; ic, ic_mw)
end

# FastICA (symmetric) of the whitened signal `x` (components × samples), the same algorithm as
# `MultivariateStats.fastica!()` with the nonlinearity evaluated in parallel; `w`: initial
# matrix (components × components). Returns `nothing` if it did not converge
function _fastica!(
    w::Matrix{Float64},
    x::Matrix{Float64},
    fun::MultivariateStats.ICAGDeriv,
    maxiter::Int64,
    tol::Real,
)::Union{Nothing, Matrix{Float64}}
    k = size(w, 2)
    n = size(x, 2)
    wp = similar(w)
    u = Matrix{Float64}(undef, n, k)
    y = similar(w)
    e = zeros(k)
    w ./= sqrt.(sum(abs2, w; dims = 1))

    for _ = 1:maxiter
        copyto!(wp, w)
        LinearAlgebra.mul!(u, transpose(x), w)
        # u ← g(u), e ← mean g'(u)
        Threads.@threads for j = 1:k
            MultivariateStats.update!(fun, @view(u[:, j:j]), @view(e[j:j]))
        end
        LinearAlgebra.mul!(y, x, u)
        w .= y ./ n .- e' .* w
        # symmetric decorrelation: w * (w'w)^(-1/2)
        f = LinearAlgebra.eigen(LinearAlgebra.Symmetric(w' * w))
        w .= w * (f.vectors * LinearAlgebra.Diagonal(1 ./ sqrt.(f.values)) * f.vectors')
        chg = maximum(abs(abs(sum(w[i, j] * wp[i, j] for j = 1:k)) - 1) for i = 1:k)
        chg < tol && return w
    end
    return nothing
end

"""
    ica_decompose(obj; <keyword arguments>)

Decompose selected channels of a NEURO object (continuous or epoched) into Independent Components (ICs). Sorts components by variance explained.

Methods:

- `:fastica` (default): FastICA (MultivariateStats), neg-entropy approximation with the nonlinearity `f`
- `:amica`: AMICA (Adaptive Mixture ICA): the AMICA program installed by the user (e.g. `amica`, from the AMICA plugin of EEGLAB or https://github.com/sccn/amica) is run on the signal (written to a temporary file, with the default parameters of `runamica15()` of EEGLAB) and its output is read (see `import_amica()`); the components of model 1 are returned
- `:infomax`: extended Infomax (as `runica()` of EEGLAB, the default of EEGLAB and the decomposition ICLabel was trained on): natural-gradient learning on random blocks of samples after PCA reduction (if `n` < number of channels) and sphering; with `extended = true`, components with sub-Gaussian (e.g. line noise) and super-Gaussian (e.g. eye blinks) distributions are separated; `extended = false`: logistic Infomax (super-Gaussian sources only)

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)
- `n::Union{Nothing, Int64}=nothing`: number of independent components to extract; default: the number of selected channels
- `method::Symbol=:fastica`: ICA algorithm: `:fastica`, `:infomax` or `:amica`
- `iter::Union{Nothing, Int64}=nothing`: `:fastica`: maximum number of iterations per tolerance level (default: 100); `:infomax`: maximum number of training steps (passes through the data; default: 512); `:amica`: maximum number of iterations (default: 2000)
- `f::Symbol=:tanh`: nonlinear function for neg-entropy approximation (`:tanh` or `:gaus`) (`:fastica`)
- `extended::Bool=true`: extended Infomax (sub- and super-Gaussian sources) (`:infomax`)
- `rng::AbstractRNG=Random.Xoshiro(42)`: random number generator of the initial unmixing matrix (`:fastica`) or of the random order of the samples (`:infomax`); by default the result is always the same
- `amica::String="amica"`: AMICA program: name in the `PATH` or path (`:amica`)
- `amica_models::Int64=1`: number of ICA models (`:amica`)
- `amica_threads::Int64=Sys.CPU_THREADS`: number of threads (`:amica`)
- `amica_outdir::Union{Nothing, String}=nothing`: folder for the AMICA output, kept (e.g. for `import_amica()` of other models); default: a temporary folder, deleted (`:amica`)

# Returns

Named tuple:

- `ic::Union{Matrix{Float64}, Array{Float64, 3}}`: independent components, shape (n, samples); epoched objects: (n, samples, epochs)
- `ic_mw::Matrix{Float64}`: mixing matrix (component weights at the channels), shape (channels, n)
- `ic_var::Vector{Float64}`: variance explained by each component

# Notes

The decomposition of a long continuous signal is preferred: calculate it before epoching. An epoched object is decomposed when only the epochs are available (e.g. an imported epoched dataset), or to use only the task-related parts of a recording. The epochs are joined along time, so one mixing matrix is estimated for all epochs, and the components are returned for each epoch:

- the total length of the epochs matters: as a rule of thumb at least 20 × n² samples are needed for n components
- correction with a short pre-stimulus baseline before ICA makes the components less reliable (Groppe et al. 2009): high-pass filter the continuous signal, or subtract the mean of the whole epoch, and correct the baseline after removing the components
- the samples of overlapping epochs are used several times (a warning is given)
- epochs marked as rejected (`obj.epochs.reject`) are used as well (a warning is given): delete them before (`delete_epoch!()`)

# See also

`ica_find_artifacts()`, `plot_ica()`, `plot_icatopo()`, `ica_remove()`

# Examples

```julia
i = ica_decompose(eeg; ch = "eeg", n = 15)
# remove component 1
eeg = ica_remove(eeg; ch = "eeg", ic = i.ic, ic_mw = i.ic_mw, ic_idx = 1)
```

# References

1. Hyvärinen A, Oja E. Independent component analysis: algorithms and applications. Neural Netw. 2000;13(4-5):411-430.
2. Lee TW, Girolami M, Sejnowski TJ. Independent component analysis using an extended infomax algorithm for mixed subgaussian and supergaussian sources. Neural Comput. 1999;11(2):417-441.
3. Palmer JA, Kreutz-Delgado K, Makeig S. AMICA: An Adaptive Mixture of Independent Component Analyzers with Shared Components. Technical report, Swartz Center for Computational Neuroscience, UCSD; 2011.
4. Groppe DM, Makeig S, Kutas M. Identifying reliable independent components via split-half comparisons. Neuroimage. 2009;45(4):1199-1211.
"""
function ica_decompose(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    n::Union{Nothing, Int64} = nothing,
    method::Symbol = :fastica,
    iter::Union{Nothing, Int64} = nothing,
    f::Symbol = :tanh,
    extended::Bool = true,
    rng::AbstractRNG = Random.Xoshiro(42),
    amica::String = "amica",
    amica_models::Int64 = 1,
    amica_threads::Int64 = Sys.CPU_THREADS,
    amica_outdir::Union{Nothing, String} = nothing,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::@NamedTuple{
    ic::Union{Matrix{Float64}, Array{Float64, 3}},
    ic_mw::Matrix{Float64},
    ic_var::Vector{Float64},
}
    # validate
    _check_var(method, [:fastica, :infomax, :amica], "method")
    _ica_check_epochs(obj)
    signal_len(obj) / sr(obj) <= 10 &&
        _warn("For ICA decomposition the signal length should be >10 seconds.")

    # resolve channel names to integer indices
    ch = _get_ch(obj, ch, exclude_bad_channels)
    length(ch) >= 2 || throw(ArgumentError("At least 2 channels must be selected."))
    isnothing(n) && (n = length(ch))

    # signal to decompose: epochs are joined
    s = _ica_signal(obj, ch)

    # Infomax and AMICA need full-rank data (e.g. average reference: rank = number of channels - 1)
    if method in (:infomax, :amica)
        r = _data_rank(s)
        if n > r
            _warn("Data rank ($r) < number of components ($n): n reduced to $r.")
            n = r
        end
    end

    # perform decomposition on the selected slice
    ica_data = if method === :fastica
        _ica_decompose(
            s;
            n = n,
            iter = something(iter, 100),
            f = f,
            rng = rng,
        )
    elseif method === :infomax
        _ica_infomax(
            s;
            n = n,
            iter = something(iter, 512),
            extended = extended,
            rng = rng,
        )
    else
        _ica_amica(
            s;
            n = n,
            iter = something(iter, 2000),
            amica = amica,
            models = amica_models,
            threads = amica_threads,
            outdir = amica_outdir,
        )
    end
    r = _ica_vaf_sort(s, ica_data.ic, ica_data.ic_mw)

    return (; ic = _ica_split(obj, r.ic), r.ic_mw, r.ic_var)
end

# signal of the channels `ch` with the epochs joined along time (channels × all samples)
_ica_signal(obj::NA.NEURO, ch::Vector{Int64})::Matrix{Float64} =
    reshape(obj.data[ch, :, :], length(ch), :)

# components with the epochs joined (components × all samples; the memory is shared); their
# size must match the object
function _ica_join(
    obj::NA.NEURO,
    ic::Union{Matrix{Float64}, Array{Float64, 3}},
)::Matrix{Float64}
    (size(ic, 2), size(ic, 3)) == (epoch_len(obj), nepochs(obj)) || throw(
        ArgumentError(
            "ic has $(size(ic, 2)) samples and $(size(ic, 3)) epoch$(_pl(size(ic, 3))), " *
            "OBJ has $(epoch_len(obj)) samples and $(nepochs(obj)) epoch$(_pl(nepochs(obj))).",
        ),
    )
    return reshape(ic, size(ic, 1), :)
end

# joined components split into the epochs of the object (continuous objects: unchanged)
_ica_split(
    obj::NA.NEURO,
    ic::Matrix{Float64},
)::Union{Matrix{Float64}, Array{Float64, 3}} =
    nepochs(obj) == 1 ? ic : reshape(ic, size(ic, 1), epoch_len(obj), nepochs(obj))

# do epochs of the same source recording overlap (from their onsets)? Equal onsets of all
# epochs: the onsets are not known
function _ica_overlap(obj::NA.NEURO)::Bool
    nepochs(obj) > 1 || return false
    ep = _epochs_table(obj)
    allequal(ep.onset) && return false
    len = (epoch_len(obj) - 0.5) / sr(obj)
    return any(unique(ep.source)) do s
        return any(<(len), diff(sort(ep.onset[ep.source .== s])))
    end
end

# epochs of an object to decompose
function _ica_check_epochs(obj::NA.NEURO)::Nothing
    nepochs(obj) == 1 && return nothing
    datatype(obj) in ("erp", "erf") && throw(
        ArgumentError("ICA cannot be calculated from averaged epochs (ERP/ERF object)."),
    )
    _ica_overlap(obj) && _warn(
        "Epochs overlap: their common samples are used several times. Calculate ICA before epoching.",
    )
    nr = count(_epochs_table(obj).reject)
    nr > 0 && _warn(
        "$nr epoch$(_pl(nr)) marked as rejected will be used; to exclude them, delete them before ICA.",
    )
    return nothing
end

# variance accounted for (VAF, %) by each component of a decomposition of the signal `s`
# (channels × samples): 100 × (1 - var(s - component back-projection) / var(s)) of the
# demeaned signal; the components must have zero means
function _ica_vaf(
    s::AbstractMatrix,
    ic::AbstractMatrix,
    ic_mw::AbstractMatrix,
)::Vector{Float64}
    d = Matrix{Float64}(s)
    d .-= mean(d; dims = 2)
    total_var = var(d)
    n = size(ic, 1)
    sd, md = sum(abs2, d), mean(d)
    di = d * transpose(ic)
    ic_var = Vector{Float64}(undef, n)
    for idx = 1:n
        # reconstruct signal using only the i-th component
        # variance of d - ic_mw[:, idx] * ic[idx, :]', without calculating this matrix
        @views begin
            ss =
                sd - 2 * _dot(ic_mw[:, idx], di[:, idx]) +
                sum(abs2, ic_mw[:, idx]) * sum(abs2, ic[idx, :])
            m = md - mean(ic_mw[:, idx]) * mean(ic[idx, :])
        end
        ic_var[idx] = 100.0 * (1.0 - (ss - length(d) * m^2) / (length(d) - 1) / total_var)
    end
    return ic_var
end

# the components and their VAF (see _ica_vaf()), sorted by decreasing VAF
function _ica_vaf_sort(
    s::AbstractMatrix,
    ic::AbstractMatrix,
    ic_mw::AbstractMatrix,
)::@NamedTuple{
    ic::Matrix{Float64},
    ic_mw::Matrix{Float64},
    ic_var::Vector{Float64},
}
    n = size(ic, 1)
    ic_var = _ica_vaf(s, ic, ic_mw)

    # sort components by descending variance
    p = sortperm(ic_var; rev = true)
    for i = 1:n
        _info("Component $(lpad(i, 2)): VAF = $(round(ic_var[p[i]], digits = 2))%")
    end

    return (;
        ic = Matrix{Float64}(ic[p, :]),
        ic_mw = Matrix{Float64}(ic_mw[:, p]),
        ic_var = ic_var[p],
    )
end

"""
    ica_remove(; <keyword arguments>)

Reconstruct a signal from independent components, removing the selected component(s). The signal is the mixture of the remaining components only: channel means and the part of the signal outside the ICA subspace (if fewer components than channels) are not included; `ica_remove(obj; ...)` keeps them.

# Arguments

- `ic::Union{Matrix{Float64}, Array{Float64, 3}}`: independent components, shape (n, samples) or (n, samples, epochs)
- `ic_mw::Matrix{Float64}`: mixing matrix (component weights at the channels), shape (channels, n)
- `ic_idx::Union{Int64, Vector{Int64}, AbstractUnitRange{Int64}}`: indices of components to remove
- `keep::Bool=false`: if `true`, keep specified components and remove all other components

# Returns

- `Union{Matrix{Float64}, Array{Float64, 3}}`: reconstructed signal, shape (channels, samples) or (channels, samples, epochs)
"""
function ica_remove(;
    ic::Union{Matrix{Float64}, Array{Float64, 3}},
    ic_mw::Matrix{Float64},
    ic_idx::Union{Int64, Vector{Int64}, AbstractUnitRange{Int64}},
    keep::Bool = false,
)::Union{Matrix{Float64}, Array{Float64, 3}}
    # validate
    size(ic, 1) == size(ic_mw, 2) || throw(
        ArgumentError(
            "Dimension mismatch between ic $(size(ic)) and ic_mw $(size(ic_mw)).",
        ),
    )
    # bounds check
    all(1 .<= ic_idx .<= size(ic_mw, 2)) ||
        throw(ArgumentError("ic_idx must be in [1, $(size(ic_mw, 2))]."))

    # determine which indices to actually use for reconstruction
    target_idx = keep ? setdiff(1:size(ic_mw, 2), ic_idx) : ic_idx
    # in case a single target_idx
    target_idx = _n2v(target_idx)

    # zero target components
    ic_modified = copy(reshape(ic, size(ic, 1), :))
    ic_modified[target_idx, :] .= 0

    # reconstruction: signal = MixingMatrix * Components
    s = ic_mw * ic_modified
    return ndims(ic) == 3 ? reshape(s, size(s, 1), size(ic, 2), size(ic, 3)) : s
end

"""
    ica_remove(obj; <keyword arguments>)

Remove independent component(s) from selected channels of a NEURO object: the back-projection of the removed components (`ic_mw[:, i] * ic[i, :]`) is subtracted from the signal, so channel means and the signal outside the ICA subspace are kept. The object may be continuous or epoched.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)
- `ic::Union{Matrix{Float64}, Array{Float64, 3}}`: independent components, shape (n, samples); epoched objects: (n, samples, epochs)
- `ic_mw::Matrix{Float64}`: mixing matrix (component weights at the channels), shape (channels, n)
- `ic_idx::Union{Int64, Vector{Int64}, AbstractUnitRange{Int64}}`: indices of components to remove
- `keep::Bool=false`: if `true`, keep specified components and remove all other components

# Returns

- `NeuroAnalyzer.NEURO`: reconstructed NEURO object

# See also

`ica_decompose()`, `ica_find_artifacts()`, `plot_ica()`

# Examples

```julia
ic, ic_mw, ic_var = ica_decompose(eeg; ch = "eeg", n = 10)
# remove components 1 and 3
eeg = ica_remove(eeg; ch = "eeg", ic = ic, ic_mw = ic_mw, ic_idx = [1, 3])
```
"""
function ica_remove(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    ic::Union{Matrix{Float64}, Array{Float64, 3}},
    ic_mw::Matrix{Float64},
    ic_idx::Union{Int64, Vector{Int64}, AbstractUnitRange{Int64}},
    keep::Bool = false,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::NA.NEURO
    obj_new = deepcopy(obj)
    ica_remove!(
        obj_new;
        ch = ch,
        exclude_bad_channels = exclude_bad_channels,
        ic_idx = ic_idx,
        ic = ic,
        ic_mw = ic_mw,
        keep = keep,
    )

    return obj_new
end

"""
    ica_remove!(obj; <keyword arguments>)

Remove independent component(s) from selected channels of a NEURO object in-place: the back-projection of the removed components (`ic_mw[:, i] * ic[i, :]`) is subtracted from the signal, so channel means and the signal outside the ICA subspace are kept. The object may be continuous or epoched.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)
- `ic::Union{Matrix{Float64}, Array{Float64, 3}}`: independent components, shape (n, samples); epoched objects: (n, samples, epochs)
- `ic_mw::Matrix{Float64}`: mixing matrix (component weights at the channels), shape (channels, n)
- `ic_idx::Union{Int64, Vector{Int64}, AbstractUnitRange{Int64}}`: indices of components to remove
- `keep::Bool=false`: if `true`, keep specified components and remove all other components

# Returns

- `Nothing`

# See also

`ica_decompose()`, `ica_find_artifacts()`, `plot_ica()`

# Examples

```julia
ic, ic_mw, ic_var = ica_decompose(eeg; ch = "eeg", n = 10)
# remove components 1 and 3
ica_remove!(eeg; ch = "eeg", ic = ic, ic_mw = ic_mw, ic_idx = [1, 3])
```
"""
function ica_remove!(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    ic::Union{Matrix{Float64}, Array{Float64, 3}},
    ic_mw::Matrix{Float64},
    ic_idx::Union{Int64, Vector{Int64}, AbstractUnitRange{Int64}},
    keep::Bool = false,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::Nothing
    # resolve channel names to integer indices
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))
    size(ic_mw, 1) == length(ch) ||
        throw(
            ArgumentError(
                "ic_mw has $(size(ic_mw, 1)) rows, $(length(ch)) channels are selected.",
            ),
        )
    ic_j = _ica_join(obj, ic)
    size(ic, 1) == size(ic_mw, 2) ||
        throw(
            ArgumentError(
                "Dimension mismatch between ic $(size(ic)) and ic_mw $(size(ic_mw)).",
            ),
        )
    all(1 .<= ic_idx .<= size(ic_mw, 2)) ||
        throw(ArgumentError("ic_idx must be in [1, $(size(ic_mw, 2))]."))

    # components to remove
    rm_idx = keep ? setdiff(1:size(ic_mw, 2), ic_idx) : unique(collect(ic_idx))

    # subtract the back-projection of the removed components
    s = _ica_signal(obj, ch) .- ic_mw[:, rm_idx] * ic_j[rm_idx, :]
    obj.data[ch, :, :] = reshape(s, length(ch), epoch_len(obj), nepochs(obj))

    _history!(obj, "ica_remove", (; ch, ic_idx, keep, ic, ic_mw, exclude_bad_channels))

    return nothing
end

"""
    ica_find_artifacts(obj; <keyword arguments>)

Find independent components representing eye (EOG) and heart (ECG) artifacts by their correlation with reference channels. The components and the reference channels are band-pass filtered (zero-phase Butterworth, 4th order; EOG: `eog_flim`, ECG: `ecg_flim`) and the Pearson correlation of each component with each reference channel is calculated. A component is flagged if its absolute correlation is an outlier among all components (adaptive z-score: the z-scores of the absolute correlations are calculated, components with z > `z` are flagged and the z-scores of the remaining components are calculated again, at most twice) or if it is ≥ `r`. With several reference channels (e.g. vertical and horizontal EOG), the components flagged for any of them are returned.

To avoid edge effects of the filter, which are common to all channels and would increase the correlations, the signal is mirrored at its ends before filtering and 0.1 s at each end is not used.

Epoched objects: each epoch is filtered separately and the correlations are calculated over all epochs. The epochs should not be shorter than one period of the lowest frequency of the band (1 s for the default `eog_flim`; otherwise a warning is given), and short epochs (< 5 s) should be cut from a filtered signal (high-pass filter, line noise removed).

Any channel can be used as a reference, e.g. a frontal EEG channel (`"Fp1"`) when there is no EOG channel, or a bipolar EOG channel created with `vch()`.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object (continuous or epoched): the signal `ic` was calculated from
- `ic::Union{Matrix{Float64}, Array{Float64, 3}}`: independent components, shape (n, samples); epoched objects: (n, samples, epochs) (see `ica_decompose()`)
- `eog::Union{Nothing, String, Vector{String}, Regex}=nothing`: EOG reference channel name(s)
- `ecg::Union{Nothing, String, Vector{String}, Regex}=nothing`: ECG reference channel name(s); if both `eog` and `ecg` are `nothing`, the channels of type `"eog"` and `"ecg"` are used
- `z::Union{Nothing, Real}=3.0`: z-score threshold; `nothing`: not used. With few components the threshold may be unreachable (the largest possible z-score of `n` components is √(n - 1), e.g. 3 for 10 components): use `r` instead
- `r::Union{Nothing, Real}=nothing`: absolute correlation threshold (components with |r| ≥ `r` are flagged, e.g. 0.5); `nothing`: not used
- `eog_flim::Tuple{Real, Real}=(1, 10)`: EOG frequency band in Hz
- `ecg_flim::Tuple{Real, Real}=(8, 16)`: ECG frequency band in Hz (the QRS complex)
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: if `true`, samples in bad segments (markers of type `"BAD"` of all channels or of the reference channels) and epochs marked as rejected (`obj.epochs.reject`) are not used for the correlations (default: the `exclude_bad_segments` preference, see `set_exclude_bad_segments()`)

# Returns

Named tuple:

- `ic_idx::Vector{Int64}`: numbers of all flagged components, in ascending order (e.g. for `ica_remove()`)
- `eog::Vector{Int64}`: components flagged as EOG artifacts, by decreasing |r|
- `ecg::Vector{Int64}`: components flagged as ECG artifacts, by decreasing |r|
- `r_eog::Matrix{Float64}`: correlations of the components with the EOG channels, shape (n, EOG channels)
- `r_ecg::Matrix{Float64}`: correlations of the components with the ECG channels, shape (n, ECG channels)

# See also

`ica_decompose()`, `plot_ica()`, `plot_icatopo()`, `ica_remove()`

# Examples

```julia
ic, ic_mw, ic_var = ica_decompose(obj; ch = "eeg")
a = ica_find_artifacts(obj; ic = ic)                        # channels of type "eog" and "ecg"
a = ica_find_artifacts(obj; ic = ic, eog = ["EOG1", "EOG2"])  # EOG only
a = ica_find_artifacts(obj; ic = ic, eog = "Fp1", r = 0.6)    # frontal channel, |r| ≥ 0.6
ica_remove!(obj; ch = "eeg", ic = ic, ic_mw = ic_mw, ic_idx = a.ic_idx)
```

# References

1. Gramfort A, Luessi M, Larson E, et al. MEG and EEG data analysis with MNE-Python. Front Neurosci. 2013;7:267.
"""
function ica_find_artifacts(
    obj::NA.NEURO;
    ic::Union{Matrix{Float64}, Array{Float64, 3}},
    eog::Union{Nothing, String, Vector{String}, Regex} = nothing,
    ecg::Union{Nothing, String, Vector{String}, Regex} = nothing,
    z::Union{Nothing, Real} = 3.0,
    r::Union{Nothing, Real} = nothing,
    eog_flim::Tuple{Real, Real} = (1, 10),
    ecg_flim::Tuple{Real, Real} = (8, 16),
    exclude_bad_segments::Bool = _exclude_bad_segments(),
)::@NamedTuple{
    ic_idx::Vector{Int64},
    eog::Vector{Int64},
    ecg::Vector{Int64},
    r_eog::Matrix{Float64},
    r_ecg::Matrix{Float64},
}
    # validate
    ic_j = _ica_join(obj, ic)
    n = size(ic, 1)
    n >= 2 || throw(ArgumentError("ic must have at least 2 components."))
    isnothing(z) && isnothing(r) &&
        throw(ArgumentError("At least one of z and r must be given."))
    isnothing(z) || z > 0 || throw(ArgumentError("z must be > 0."))
    isnothing(r) || 0 < r <= 1 || throw(ArgumentError("r must be in (0, 1]."))
    fs = sr(obj)
    for (flim, nm) in ((eog_flim, "eog_flim"), (ecg_flim, "ecg_flim"))
        0 < flim[1] < flim[2] < fs / 2 ||
            throw(ArgumentError("$nm must be increasing and in (0, $(fs / 2)) Hz."))
    end
    !isnothing(z) && sqrt(n - 1) <= z &&
        _warn(
            "With $n components, z-scores cannot exceed $(round(sqrt(n - 1); digits = 2)): " *
            "z = $z is never reached, use r.",
        )

    # reference channels: given or by channel type
    function ref_ch(c, type)
        isnothing(c) && return Int64[]
        idx = get_channel(obj; ch = c)
        isempty(idx) && throw(ArgumentError("No $type channels selected."))
        return idx
    end
    if isnothing(eog) && isnothing(ecg)
        ch_eog = findall(==("eog"), obj.header.recording[:channel_type])
        ch_ecg = findall(==("ecg"), obj.header.recording[:channel_type])
        isempty(ch_eog) && isempty(ch_ecg) &&
            throw(ArgumentError("OBJ has no EOG or ECG channels: specify eog or ecg."))
    else
        ch_eog = ref_ch(eog, "EOG")
        ch_ecg = ref_ch(ecg, "ECG")
    end

    # samples outside bad segments and rejected epochs (of the joined epochs)
    ep_n = nepochs(obj)
    ep_smp = [((e - 1) * epoch_len(obj) + 1):(e * epoch_len(obj)) for e = 1:ep_n]
    spans = _good_spans(obj, vcat(ch_eog, ch_ecg), exclude_bad_segments)
    if ep_n > 1 && exclude_bad_segments
        spans = ep_smp[.!_epochs_table(obj).reject]
        isempty(spans) && throw(ArgumentError("All epochs are marked as rejected."))
    end
    # samples at the ends of the signal (of each epoch) are not used: edges of the filter
    edge = min(round(Int64, 0.1 * fs), epoch_len(obj) ÷ 4)
    smp = reduce(vcat, [collect((first(k) + edge):(last(k) - edge)) for k in ep_smp])
    isnothing(spans) || (smp = intersect(smp, reduce(vcat, collect.(spans))))
    length(smp) >= 2 || throw(ArgumentError("Too few samples outside bad segments."))

    # correlations of the band-pass filtered components and reference channels
    function ref_cor(chs, flim)
        isempty(chs) && return zeros(n, 0)
        ep_n > 1 && epoch_len(obj) / fs < 1 / flim[1] &&
            _warn(
                "Epochs ($(round(epoch_len(obj) / fs; digits = 2)) s) are shorter than one period of " *
                "$(flim[1]) Hz: the correlations are less reliable.",
            )
        flt = filter_create(;
            fprototype = :butterworth,
            ftype = :bp,
            cutoff = (Float64(flim[1]), Float64(flim[2])),
            fs = fs,
            order = 4,
        )
        # each epoch is filtered separately
        filt_ep(v) = reduce(vcat, [_filter_mirror(@view(v[k]); flt = flt) for k in ep_smp])
        icf = similar(ic_j)
        Threads.@threads for i = 1:n
            icf[i, :] = filt_ep(@view(ic_j[i, :]))
        end
        rc = zeros(n, length(chs))
        for (j, c) in enumerate(chs)
            x = filt_ep(vec(@view(obj.data[c, :, :])))
            std(@view(x[smp])) > 0 ||
                throw(ArgumentError("Reference channel $(labels(obj)[c]) is flat."))
            for i = 1:n
                rc[i, j] = cor(@view(icf[i, smp]), @view(x[smp]))
            end
        end
        return rc
    end
    r_eog = ref_cor(ch_eog, eog_flim)
    r_ecg = ref_cor(ch_ecg, ecg_flim)

    # flagged components: z-score outliers or |r| ≥ r, for any reference channel
    function flagged(rc, chs, type)
        idx = Int64[]
        for j in axes(rc, 2)
            a = abs.(rc[:, j])
            isnothing(z) || append!(idx, _z_outliers(a, z))
            isnothing(r) || append!(idx, findall(>=(r), a))
        end
        idx = unique(idx)
        isempty(rc) || sort!(idx; by = i -> -maximum(abs, rc[i, :]))
        for i in idx
            j = argmax(abs.(rc[i, :]))
            _info(
                "IC $(lpad(i, 2)): $type, r = $(round(rc[i, j]; digits = 2)) " *
                "with $(labels(obj)[chs[j]])",
            )
        end
        return idx
    end
    ic_eog = flagged(r_eog, ch_eog, "EOG")
    ic_ecg = flagged(r_ecg, ch_ecg, "ECG")
    ic_idx = sort(union(ic_eog, ic_ecg))
    isempty(ic_idx) && _info("No artifact components found")

    return (; ic_idx, eog = ic_eog, ecg = ic_ecg, r_eog, r_ecg)
end

# zero-phase filtering of a signal mirrored at both ends. The extension used by `filtfilt()`
# (point reflection about the first and the last sample) makes a step if these samples are
# far from the local mean (e.g. line noise): a large transient, similar in all channels
function _filter_mirror(x::AbstractVector; flt::_FLT_TYPES)::Vector{Float64}
    m = length(x)
    m >= 2 || throw(ArgumentError("The signal is too short to be filtered."))
    return _filter_apply([x[m:-1:2]; x; x[(m - 1):-1:1]]; flt = flt)[m:(2 * m - 1)]
end

# indices of the outliers of `x`: adaptive z-score (values with z > thr are flagged and
# the z-scores of the remaining values are calculated again, at most `max_iter` times)
function _z_outliers(
    x::AbstractVector{<:Real},
    thr::Real;
    max_iter::Int64 = 2,
)::Vector{Int64}
    bad = falses(length(x))
    for _ = 1:max_iter
        g = findall(!, bad)
        length(g) < 2 && break
        m = mean(x[g])
        s = std(x[g]; corrected = false)
        s > 0 || break
        new = g[abs.(x[g] .- m) ./ s .> thr]
        isempty(new) && break
        bad[new] .= true
    end
    return findall(bad)
end
