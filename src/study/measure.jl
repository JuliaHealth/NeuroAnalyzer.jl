export study_measure!

"""
    study_measure!(study, kind; <keyword arguments>)

Compute a measure for every included recording and condition and cache it in the study (`study.measures[kind]`, or `study.measures[name]` for `:fc` and `:cor`; saved with the study by `save_study()`). A cached measure is recomputed only when its parameters, the included recordings or their files (e.g. after `study_apply!()`) change.

The recordings must be compatible: the same data type, sampling rate and channel labels (in the same order) and, for `:avg`, `:tf`, `:itpc` and `:erds`, the same epoch time axis (see `study_check()`). Channels marked as bad in a recording are `NaN` in its measure, so that they are left out of the grand averages. Rejected epochs (see `epoch_reject!()`) are not used.

# Arguments

- `study::NeuroAnalyzer.STUDY`: modified in-place
- `kind::Symbol`: measure:
    - `:avg`: average of the epochs (ERP/ERF), shape (recording, condition, channel, time)
    - `:psd`: power spectral density (`psd()`) averaged over epochs, shape (recording, condition, channel, frequency)
    - `:tf`: time-frequency power (`spectrogram()`) averaged over epochs, shape (recording, condition, channel, frequency, time)
    - `:itpc`: inter-trial phase clustering over epochs (`itpc_spec()`), shape (recording, condition, channel, frequency, time)
    - `:erds`: event-related desynchronization/synchronization (`erds_tf()`): time-frequency power averaged over epochs as the change (in %) from the baseline `bl`, shape (recording, condition, channel, frequency, time)
    - `:fc`: functional connectivity (`fun`) averaged over epochs, shape (recording, condition, pair, 1): one value per channel pair (connection); (recording, condition, pair, frequency) for spectral measures and (recording, condition, pair, frequency, time) for wavelet coherence
    - `:cor`: correlation or covariance (`fun`) averaged over epochs, shape (recording, condition, pair, 1); (recording, condition, pair, lag) for cross-correlation and (recording, condition, channel, lag) for autocorrelation; the lags (in seconds) are stored as the time points (`t`, selected by `tlim`)
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `condition::Union{Nothing, String, Vector{String}}=nothing`: epoch condition(s) (epoch metadata, see `get_epochs()`); `nothing`: the conditions of all recordings (all epochs as condition `""` for recordings without conditions)
- `bl::Tuple{Real, Real}=(0, 0)`: baseline window in seconds: `:avg`: its mean is subtracted from the average; `:erds`: the reference interval of the ERD/ERS (required)
- `force::Bool=false`: if `true`, recompute a cached measure
- `fun::Union{Nothing, Symbol}=nothing`: the name of the function of an `:fc` or `:cor` measure:
    - `:fc`:
        - symmetric measures (pairs i < j): `:plv`, `:pli`, `:wpli`, `:iplv`, `:ispc`, `:psa`, `:aecor`, `:cosim`, `:mutual_information`; over frequencies: `:coherence` (magnitude-squared coherence of `coherence()`); over frequencies and time points: `:wcoherence` (magnitude-squared wavelet coherence of `wcoherence()`)
        - antisymmetric measures (pairs i < j; the value of j – i is the negative value of i – j): `:psi` (i → j), `:imcoh` (imaginary part of coherence over frequencies, `coherence()`)
        - directed measures (pairs i ≠ j): `:dpli`, `:escor`, `:granger` (i → j, time domain), `:granger_spectral` (i → j over frequencies), `:transfer_entropy` (i → j)
        - cross-frequency coupling (all pairs i, j; i = j: within the channel): `:aac`, `:ppc`, `:pac`
    - `:cor`:
        - pairs i < j: `:corr` (correlation coefficient, `corr()`), `:corm` (correlation coefficient, `corm()`), `:covm` (covariance, `covm()`)
        - over lags (the value of j – i at lag τ is the value of i – j at lag −τ, so the pairs i < j with all lags are stored): `:xcor` (cross-correlation), `:xcov` (cross-covariance)
        - single channels (one value per channel and lag ≥ 0, the values are symmetric in the lag): `:acor` (autocorrelation), `:acov` (autocovariance)
- `name::Union{Nothing, Symbol}=nothing`: name of an `:fc` or `:cor` measure in the study (used by `study_stats()`, `study_averages()`, `study_values()`), e.g. to keep measures of several bands; `nothing`: `fun`
- `kwargs...`: arguments of `psd()` (`:psd`), `spectrogram()` (`:tf`) or of the function `fun` (`:fc`, `:cor`, e.g. `debiased = true` of `wpli()`, `flo` and `fhi` of `ppc()`), e.g. `method`, `flim`, `wlen`; powers are always computed in linear units (dB: see `study_averages()`); for `:itpc`: `flim`, `nfrq`, `frq` and `ncyc` of `itpc_spec()` and `z::Bool=false`: if `true`, store Rayleigh's ITPC z (`N·ITPC²`) instead of ITPC; for `:erds`: arguments of `erds_tf()` (e.g. `method`, `ncyc`, `flim`, `tlim`, `itv`, other arguments of `spectrogram()`; not the bootstrap test: the subjects are tested by `study_stats()`)

# Returns

- `Nothing`

# Notes

The measure is a named tuple with the fields:

- `kind::Symbol`
- `data::Array{Float64}`: values (see `kind`); `NaN` for bad channels and for conditions missing in a recording
- `labels::Vector{String}`: channel labels
- `unit::Vector{String}`: channel units
- `data_type::String`: data type of the recordings
- `conditions::Vector{String}`: conditions
- `n_epochs::Matrix{Int64}`: number of epochs (of averaged recordings: the number of averaged epochs, `obj.header.recording[:nave]`), shape (recording, condition)
- `files::Vector{String}`: files of the recordings (as in `study.design.file`)
- `mtime::Vector{Float64}`: modification times of the files
- `t::Vector{Float64}`: time points in seconds (`:avg`, `:tf`, `:itpc`, `:erds`)
- `f::Vector{Float64}`: frequencies in Hz (`:psd`, `:tf`, `:itpc`, `:erds`)
- `params::NamedTuple`: parameters

For `:fc` and `:cor`, the measure has also the fields `fun::Symbol`, `channels::Vector{String}` (channel labels), `pairs::Matrix{Int64}` (channel pairs, shape (pair, 2)) and `layout::Symbol` (`:sym`, `:anti`, `:dir`, `:cfc`, `:lag` or `:chan`); `labels` are the labels of the pairs (e.g. `"Fp1 – Fp2"`, separated by an en dash with spaces; channel labels for measures of single channels) and `unit` is empty. A pair is `NaN` if one of its channels is bad. Measures calculated over all epochs at once (`:coherence`, `:imcoh`, `:wcoherence`, `:granger`, `:granger_spectral`, `:transfer_entropy`; `across_epochs = true` of `wpli()` and `ppc()`) have one value per recording and condition, the other measures are averaged over the epochs. The permutation tests of `granger()`, `granger_spectral()` and `transfer_entropy()` (`nperm`) are not used: the subjects are tested by `study_stats()`. The signals must be prepared for the measure (e.g. filtered in the band of interest for phase and envelope measures). `fc_matrix()` converts the values of the pairs to a channel × channel matrix.

ITPC is biased by the number of epochs: for random phases its expected value is about `√(π / 4N)` (N: number of epochs). If the numbers of epochs differ between recordings or conditions, compare ITPC z (`z = true`), or equalize the numbers of epochs first.

# See also

`study_create()`, `study_bids()`, `study_check()`, `study_files()`, `study_overview()`, `study_averages()`, `study_values()`, `study_stats()`

# Examples

```julia
study_measure!(study, :avg; ch = "eeg", bl = (-0.2, 0))
study_measure!(study, :psd; ch = "eeg")
```
"""
function study_measure!(
    study::NA.STUDY,
    kind::Symbol;
    ch::Union{String, Vector{String}, Regex},
    condition::Union{Nothing, String, Vector{String}} = nothing,
    bl::Tuple{Real, Real} = (0, 0),
    force::Bool = false,
    fun::Union{Nothing, Symbol} = nothing,
    name::Union{Nothing, Symbol} = nothing,
    kwargs...,
)::Nothing
    # validate
    kind = _study_kind(kind)
    _check_var(kind, [:avg, :psd, :tf, :itpc, :erds, :fc, :cor], "kind")
    if kind in _STUDY_PAIR_KINDS
        isnothing(fun) && throw(ArgumentError("fun must be given for :$kind."))
        if !haskey(_STUDY_FC, fun) || _STUDY_FC[fun].kind !== kind
            fs = sort([k for (k, e) in _STUDY_FC if e.kind === kind])
            hint =
                haskey(_STUDY_FC, fun) ? " (:$fun is a :$(_STUDY_FC[fun].kind) measure)" :
                ""
            throw(
                ArgumentError(
                    "Unknown :$kind measure :$fun$hint; measures: $(join(":" .* string.(fs), ", ")).",
                ),
            )
        end
        key = isnothing(name) ? fun : name
        key in (:avg, :psd, :tf, :itpc, :erds, :fc, :cor) && throw(
            ArgumentError("name must not be :avg, :psd, :tf, :itpc, :erds, :fc or :cor."),
        )
        haskey(kwargs, :exclude_bad_channels) && throw(
            ArgumentError("exclude_bad_channels is not used: bad channels are NaN."),
        )
        fc_e = _STUDY_FC[fun]
        fc_layout = fc_e.layout
        for k in (:ch, :ch1, :ch2, :ep1, :ep2)
            haskey(kwargs, k) &&
                throw(ArgumentError("$k is not used with :$kind (see ch)."))
        end
        get(kwargs, :nperm, 0) == 0 || throw(
            ArgumentError(
                "nperm is not used with :$kind: the subjects are tested by study_stats().",
            ),
        )
        fc_sig =
            fc_e.two ? (Tuple{NA.NEURO, NA.NEURO}, (:ch1, :ch2)) :
            (Tuple{NA.NEURO}, (:ch,))
        hasmethod(
            fc_e.f,
            fc_sig[1],
            (fc_sig[2]..., :exclude_bad_channels, keys(kwargs)...),
        ) ||
            throw(
                ArgumentError(
                    "Unknown arguments of $fun(): $(join(string.(keys(kwargs)), ", ")).",
                ),
            )
    else
        (isnothing(fun) && isnothing(name)) ||
            throw(ArgumentError("fun and name are used only by :fc and :cor."))
        key = kind
    end
    haskey(kwargs, :db) && throw(
        ArgumentError(
            "Powers are computed in linear units; dB conversion: study_averages(; db = true).",
        ),
    )
    kind === :avg && !isempty(kwargs) &&
        throw(
            ArgumentError(
                "Unknown arguments for :avg: $(join(string.(keys(kwargs)), ", ")).",
            ),
        )
    bl != (0, 0) && kind ∉ (:avg, :erds) &&
        throw(ArgumentError("bl is used only by :avg and :erds."))
    if kind === :erds
        bl == (0, 0) && throw(ArgumentError("bl (baseline) must be given for :erds."))
        for k in (:nboot, :alpha, :correction, :rng, :exclude_bad_channels)
            haskey(kwargs, k) && throw(
                ArgumentError(
                    "$k is not used with :erds: bad channels are NaN, the subjects are tested by study_stats().",
                ),
            )
        end
        hasmethod(erds_tf, Tuple{NA.NEURO}, (:ch, :bl, keys(kwargs)...)) ||
            throw(
                ArgumentError(
                    "Unknown arguments of erds_tf(): $(join(string.(keys(kwargs)), ", ")).",
                ),
            )
    end
    if kind === :itpc
        unk = setdiff(keys(kwargs), (:flim, :nfrq, :frq, :ncyc, :z))
        isempty(unk) || throw(
            ArgumentError(
                "Unknown arguments for :itpc: $(join(string.(unk), ", ")) (flim, nfrq, frq, ncyc, z).",
            ),
        )
    end
    rows = findall(study.design.include)
    isempty(rows) && throw(ArgumentError("No recordings included."))

    files = study.design.file[rows]
    paths = [_study_path(study, f) for f in files]
    missing_files = Base.filter(!isfile, paths)
    isempty(missing_files) ||
        throw(ArgumentError("Files not found: $(join(missing_files, ", "))."))
    mt = mtime.(paths)
    params =
        kind === :avg ? (; ch, condition, bl) :
        kind === :erds ? (; ch, condition, bl, kwargs...) :
        kind in _STUDY_PAIR_KINDS ? (; ch, condition, fun, kwargs...) :
        (; ch, condition, kwargs...)

    # the state of a random number generator before the calculations, as text (it can be saved)
    params = map(v -> v isa AbstractRNG ? repr(copy(v)) : v, params)

    # cached measure
    if !force && haskey(study.measures, key)
        m = study.measures[key]
        if m.kind === kind && isequal(m.params, params) && m.files == files &&
           m.mtime == mt
            _info("Measure :$key is up to date.")
            return nothing
        end
    end

    ref = nothing
    ref_file = ""
    lbl = String[]
    unit = String[]
    t = Float64[]
    f = Float64[]
    pairs = zeros(Int64, 0, 2)
    # per recording: condition => values (channel × axis...) and number of epochs
    res = Vector{Dict{String, Tuple{Array{Float64}, Int64}}}(undef, length(rows))
    conds = String[]
    # EEG reference of the recordings
    eeg_ref = String[]

    p = Progress(
        length(rows); dt = 1, barlen = 20, color = :white, enabled = _progress_bar(),
    )
    for (k, path) in enumerate(paths)
        obj = _silent(() -> load_neuro(path))
        chi = _get_ch(obj, ch, false)
        isempty(chi) && throw(ArgumentError("No channels selected in $(files[k])."))
        sig = _study_sig(obj, chi)
        any(in(_EEG_LIKE_TYPES), obj.header.recording[:channel_type][chi]) &&
            push!(eeg_ref, string(get(obj.header.recording, :reference, "")))
        if isnothing(ref)
            ref = sig
            ref_file = files[k]
            lbl = sig.labels
            unit = obj.header.recording[:unit][chi]
            kind in (:avg, :itpc) && (t = copy(obj.epoch_time))
            if kind in _STUDY_PAIR_KINDS
                pairs = _fc_pairs(length(chi), fc_layout)
                isempty(pairs) && throw(ArgumentError("At least 2 channels are needed."))
                unit = fill("", size(pairs, 1))
            end
        else
            iss = _study_compat(
                ref,
                sig;
                time = kind ∉ (:psd, _STUDY_PAIR_KINDS...) ||
                       (kind in _STUDY_PAIR_KINDS && !isnothing(fc_e.time) && !fc_e.lag),
            )
            isempty(iss) || throw(
                ArgumentError(
                    "Recording $(files[k]) is not compatible with $ref_file: $iss (see study_check()).",
                ),
            )
        end
        bad = obj.header.recording[:bad_channel][chi]
        cs = if isnothing(condition)
            c = epoch_conditions(obj)
            isempty(c) ? [""] : c
        else
            condition isa String ? [condition] : condition
        end

        res[k] = Dict{String, Tuple{Array{Float64}, Int64}}()
        for c in cs
            ep = get_epochs(obj; condition = isempty(c) ? nothing : c)
            isempty(ep) && continue
            o = length(ep) == nepochs(obj) ? obj : keep_epoch(obj; ep = ep)
            x = if kind === :avg
                x = dropdims(mean(@view(obj.data[chi, :, ep]); dims = 3); dims = 3)
                if bl != (0, 0)
                    _check_tuple(bl, (obj.epoch_time[1], obj.epoch_time[end]), "bl")
                    b1, b2 =
                        vsearch(bl[1], obj.epoch_time), vsearch(bl[2], obj.epoch_time)
                    x .-= mean(x[:, b1:b2]; dims = 2)
                end
                x
            elseif kind === :psd
                r = _silent(
                    () -> psd(o; ch = labels(obj)[chi], db = false,
                        exclude_bad_channels = false, kwargs...),
                )
                isempty(f) && (f = r.f)
                r.f ≈ f || throw(
                    ArgumentError(
                        "Frequencies of $(files[k]) differ from those of $ref_file.",
                    ),
                )
                dropdims(mean(r.p; dims = 3); dims = 3)
            elseif kind === :itpc
                length(ep) >= 2 || throw(
                    ArgumentError(
                        "ITPC requires ≥ 2 epochs ($(files[k]), condition $(repr(c))).",
                    ),
                )
                z = get(kwargs, :z, false)
                kw = Base.structdiff(values(kwargs), (; z = nothing))
                # channel × frequency × time
                x = nothing
                for (i, c_idx) in enumerate(chi)
                    r = _silent(
                        () -> itpc_spec(o; ch = labels(obj)[c_idx],
                            exclude_bad_channels = false, kw...),
                    )
                    if isnothing(x)
                        isempty(f) && (f = r.f)
                        r.f ≈ f || throw(
                            ArgumentError(
                                "Frequencies of $(files[k]) differ from those of $ref_file.",
                            ),
                        )
                        x = zeros(length(chi), size(r.itpcs)...)
                    end
                    x[i, :, :] = z ? r.itpczs : r.itpcs
                end
                x
            elseif kind === :erds
                length(ep) >= 2 || throw(
                    ArgumentError(
                        "ERD/ERS requires ≥ 2 epochs ($(files[k]), condition $(repr(c))).",
                    ),
                )
                r = _silent(
                    () -> erds_tf(o; ch = labels(obj)[chi], bl = bl,
                        exclude_bad_channels = false, kwargs...),
                )
                if isempty(f)
                    f = r.f
                    t = r.t
                end
                (
                    length(r.f) == length(f) && r.f ≈ f && length(r.t) == length(t) &&
                    r.t ≈ t
                ) || throw(
                    ArgumentError(
                        "Frequencies or time points of $(files[k]) differ from those of $ref_file.",
                    ),
                )
                # (freq, time, channel) → (channel, freq, time)
                permutedims(r.erds, (3, 1, 2))
            elseif kind in _STUDY_PAIR_KINDS
                r = _silent(() -> _study_fc(o, chi, fun, pairs; kwargs...))
                if isempty(f) && isempty(t)
                    f = r.f
                    t = r.t
                end
                (
                    length(r.f) == length(f) && r.f ≈ f && length(r.t) == length(t) &&
                    r.t ≈ t
                ) || throw(
                    ArgumentError(
                        "Frequencies or time points of $(files[k]) differ from those of $ref_file.",
                    ),
                )
                r.x
            else
                r = _silent(
                    () -> spectrogram(o; ch = labels(obj)[chi], db = false,
                        exclude_bad_channels = false, kwargs...),
                )
                if isempty(f)
                    f = r.f
                    t = r.t
                end
                (r.f ≈ f && length(r.t) == length(t) && r.t ≈ t) || throw(
                    ArgumentError(
                        "Frequencies or time points of $(files[k]) differ from those of $ref_file.",
                    ),
                )
                # (freq, time, channel) → (channel, freq, time)
                permutedims(dropdims(mean(r.p; dims = 4); dims = 4), (3, 1, 2))
            end
            # bad channels (pairs with a bad channel) are left out of the averages
            if kind in _STUDY_PAIR_KINDS
                selectdim(x, 1, bad[pairs[:, 1]] .| bad[pairs[:, 2]]) .= NaN
            else
                selectdim(x, 1, bad) .= NaN
            end
            # number of epochs; an average: the number of averaged epochs, if it is known
            nave = _is_avg(obj) && 1 in ep ? get(obj.header.recording, :nave, 0) : 0
            res[k][c] = (x, nave > 0 ? nave : length(ep))
            c in conds || push!(conds, c)
        end
        next!(p)
    end
    finish!(p)
    allequal(eeg_ref) || _warn(
        "The recordings have different EEG references: $(join(repr.(unique(eeg_ref)), ", ")).",
    )

    # conditions: as requested, otherwise in the order of their first appearance
    isnothing(condition) ||
        (
            conds =
                [c for c in (condition isa String ? [condition] : condition) if c in conds]
        )
    isempty(conds) &&
        throw(ArgumentError("No epochs of the condition(s) $(repr(condition))."))

    sz = size(first(v[1] for r in res for v in values(r)))
    data = fill(NaN, length(rows), length(conds), sz...)
    n_ep = zeros(Int64, length(rows), length(conds))
    for (k, r) in enumerate(res), (ci, c) in enumerate(conds)
        haskey(r, c) || continue
        selectdim(selectdim(data, 1, k), 1, ci) .= r[c][1]
        n_ep[k, ci] = r[c][2]
    end
    nm = count(==(0), n_ep)
    nm > 0 && _warn("$nm recording × condition combination(s) without epochs (NaN).")

    m = (
        kind = kind,
        data = data,
        labels = kind in _STUDY_PAIR_KINDS ? _fc_pair_labels(lbl, pairs, fc_layout) : lbl,
        unit = unit,
        data_type = ref.data_type,
        conditions = conds,
        n_epochs = n_ep,
        files = files,
        mtime = mt,
        t = t,
        f = f,
        params = params,
    )
    kind in _STUDY_PAIR_KINDS &&
        (m = merge(m, (fun = fun, channels = lbl, pairs = pairs, layout = fc_layout)))
    study.measures[key] = m
    kw = join(
        ["$k = $(k === :rng ? v : repr(v))" for (k, v) in Base.pairs(params)], ", ",
    )
    kind in _STUDY_PAIR_KINDS && !isnothing(name) && (kw *= ", name = $(repr(name))")
    push!(study.history, "study_measure!(study, :$kind; $kw)")

    return nothing
end

# old name of the measure :avg (until version 0.30)
function _study_kind(kind::Symbol)::Symbol
    (kind === :erp && _VER < v"0.30-") || return kind
    _warn("The study measure :erp is deprecated, please use :avg.")
    return :avg
end

# measure :avg was :erp in studies saved before v0.29.0
function _migrate_measures!(measures::Dict{Symbol, Any})::Nothing
    haskey(measures, :erp) &&
        (measures[:avg] = merge(pop!(measures, :erp), (kind = :avg,)))
    return nothing
end

# measure `kind` (or name of an :fc or :cor measure) of the study; an error if not computed, a
# warning if out of date
function _study_measure(study::NA.STUDY, kind::Symbol)
    if !haskey(study.measures, kind)
        ms = join(":" .* string.(sort(collect(keys(study.measures)))), ", ")
        throw(
            ArgumentError(
                "Measure :$kind is not computed (see study_measure!())" *
                (isempty(ms) ? "." : "; measures: $ms."),
            ),
        )
    end
    m = study.measures[kind]
    paths = [_study_path(study, f) for f in m.files]
    if !all(isfile, paths) || mtime.(paths) != m.mtime
        _warn("Files of measure :$kind have changed; run study_measure!() to update it.")
    end
    return m
end
