export import_set_ica

"""
    import_set_ica(obj; <keyword arguments>)

Import the ICA decomposition stored in an EEGLAB dataset (`.set`) and calculate its independent components from the signal of `obj` (EEGLAB usually does not store them: `EEG.icaact` is empty). The first three fields of the result are the same as those of `ica_decompose()` and are used in the same way (`ica_remove()`, `plot_ica()`).

The components keep the order of EEGLAB (they are not sorted by the variance), so the component numbers are the same as in EEGLAB. As in EEGLAB, the channel means are not subtracted from the signal.

`obj` is usually the dataset imported with `import_set()`; its signal may have been processed (e.g. filtered) or epoched, but must have the reference of the dataset. The channels used by the decomposition (`EEG.icachansind`) are found by their labels; an error is thrown if any of them is missing in `obj` (e.g. deleted or renamed).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `file_name::String`: name of the `.set` file

# Returns

Named tuple:

- `ic::Union{Matrix{Float64}, Array{Float64, 3}}`: independent components, shape (components, samples); epoched objects: (components, samples, epochs)
- `ic_mw::Matrix{Float64}`: mixing matrix (component weights at the channels; `EEG.icawinv`), shape (channels, components)
- `ic_var::Vector{Float64}`: variance explained by each component (%)
- `ic_uw::Matrix{Float64}`: unmixing matrix (`EEG.icaweights * EEG.icasphere`), shape (components, channels)
- `ch::Vector{String}`: labels of the channels used by the decomposition, in the order of the channels of `obj` (the order of the rows of `ic_mw`)
- `reject::Vector{Int64}`: numbers of the components marked for rejection in EEGLAB (`EEG.reject.gcompreject`), e.g. for `ica_remove()`
- `iclabel::Union{Nothing, DataFrame}`: ICLabel classification of the components (`EEG.etc.ic_classification.ICLabel`): component number (`:component`), probability of each class (`:brain`, `:muscle`, `:eye`, `:heart`, `:line_noise`, `:channel_noise`, `:other`) and the name of the most probable class (`:class`); `nothing` if the dataset is not classified

# See also

`import_set()`, `ica_remove()`, `import_amica()`

# Examples

```julia
eeg = import_set("eeg.set")
d = import_set_ica(eeg; file_name = "eeg.set")
# remove the components marked in EEGLAB
ica_remove!(eeg; ch = d.ch, ic = d.ic, ic_mw = d.ic_mw, ic_idx = d.reject)
# components classified by ICLabel as eye activity with a probability of at least 0.9
d.iclabel[d.iclabel.eye .>= 0.9, :component]
```

# References

1. Delorme A, Makeig S. EEGLAB: an open source toolbox for analysis of single-trial EEG dynamics including independent component analysis. J Neurosci Methods. 2004;134(1):9-21.
2. Pion-Tonachini L, Kreutz-Delgado K, Makeig S. ICLabel: An automated electroencephalographic independent component classifier, dataset, and website. Neuroimage. 2019;198:181-197.
"""
function import_set_ica(
    obj::NA.NEURO;
    file_name::String,
)::@NamedTuple{
    ic::Union{Matrix{Float64}, Array{Float64, 3}},
    ic_mw::Matrix{Float64},
    ic_var::Vector{Float64},
    ic_uw::Matrix{Float64},
    ch::Vector{String},
    reject::Vector{Int64},
    iclabel::Union{Nothing, DataFrame},
}
    dataset = _set_read(file_name)
    d = _set_ica(dataset)
    isnothing(d) && throw(ArgumentError("$file_name contains no ICA decomposition."))
    n = size(d.ic_mw, 2)

    # channels of the decomposition: the original labels or those cleaned by import_set()
    raw = _set_labels(dataset)
    all(1 .<= d.ch .<= length(raw)) ||
        throw(
            ArgumentError("$file_name: invalid channel numbers of the ICA decomposition."),
        )
    cleaned = _clean_labels(raw)
    l_obj = labels(obj)
    ch = [
        something(findfirst(==(raw[i]), l_obj), findfirst(==(cleaned[i]), l_obj), 0) for
        i in d.ch
    ]
    missing_ch = cleaned[d.ch[ch .== 0]]
    isempty(missing_ch) || throw(
        ArgumentError(
            "Channel$(_pl(missing_ch)) of the ICA decomposition not found in OBJ: $(Base.join(missing_ch, ", ")).",
        ),
    )
    allunique(ch) ||
        throw(
            ArgumentError(
                "$file_name: labels of the channels of the ICA decomposition are not unique.",
            ),
        )

    # order of the channels of obj
    p = sortperm(ch)
    ch = ch[p]
    ic_mw = d.ic_mw[p, :]
    ic_uw = d.ic_uw[:, p]

    # components; their variance is that of the demeaned signal
    s = _ica_signal(obj, ch)
    ic = ic_uw * s
    ic_var = _ica_vaf(s, ic .- mean(ic; dims = 2), ic_mw)

    reject = _set_ica_reject(dataset, n)
    _info(
        "Imported: ICA decomposition ($n component$(_pl(n)), $(length(ch)) channel$(_pl(length(ch)))); " *
        "marked for rejection: $(isempty(reject) ? "none" : Base.join(reject, ", "))",
    )

    return (;
        ic = _ica_split(obj, ic), ic_mw, ic_var, ic_uw, ch = l_obj[ch], reject,
        iclabel = _set_iclabel(dataset, n),
    )
end

# a numeric field of an EEGLAB dataset as a matrix (MATLAB stores a 1 × 1 matrix as a number)
_set_matrix(v)::Matrix{Float64} =
    v isa Real ? fill(Float64(v), 1, 1) :
    v isa AbstractMatrix{<:Real} ? Matrix{Float64}(v) : zeros(0, 0)

# ICA decomposition of an EEGLAB dataset: mixing and unmixing matrix and the channel numbers;
# `nothing`: no decomposition
function _set_ica(
    dataset::AbstractDict,
)::Union{
    Nothing,
    @NamedTuple{ic_mw::Matrix{Float64}, ic_uw::Matrix{Float64}, ch::Vector{Int64}},
}
    fld(k) = _set_matrix(get(dataset, k, nothing))
    w, s, ic_mw = fld("icaweights"), fld("icasphere"), fld("icawinv")
    isempty(w) && isempty(ic_mw) && return nothing
    if isempty(w)
        ic_uw = LinearAlgebra.pinv(ic_mw)
    else
        isempty(s) || size(w, 2) == size(s, 1) ||
            throw(
                ArgumentError(
                    "ICA weights $(size(w)) and sphere $(size(s)) of the dataset do not match.",
                ),
            )
        ic_uw = isempty(s) ? w : w * s
        isempty(ic_mw) && (ic_mw = LinearAlgebra.pinv(ic_uw))
    end
    # no channel numbers: all channels
    ch = Int64.(vec(fld("icachansind")))
    isempty(ch) && (ch = collect(1:Int64(dataset["nbchan"])))
    size(ic_mw) == reverse(size(ic_uw)) && size(ic_mw, 1) == length(ch) || throw(
        ArgumentError(
            "ICA matrices of the dataset do not match: mixing $(size(ic_mw)), unmixing $(size(ic_uw)), $(length(ch)) channels.",
        ),
    )
    return (; ic_mw, ic_uw, ch)
end

# numbers of the components marked for rejection (EEG.reject.gcompreject)
function _set_ica_reject(dataset::AbstractDict, n::Int64)::Vector{Int64}
    r = get(dataset, "reject", nothing)
    v = r isa AbstractDict ? _set_vec(get(r, "gcompreject", Any[])) : Any[]
    length(v) == n || return Int64[]
    return findall(x -> x isa Real && isfinite(x) && x != 0, v)
end

# ICLabel classification of the components (EEG.etc.ic_classification.ICLabel)
function _set_iclabel(dataset::AbstractDict, n::Int64)::Union{Nothing, DataFrame}
    d = dataset
    for k in ("etc", "ic_classification", "ICLabel")
        d = get(d, k, nothing)
        d isa AbstractDict || return nothing
    end
    cls = [
        replace(lowercase(c), " " => "_") for c in _set_strings(get(d, "classes", nothing))
    ]
    p = _set_matrix(get(d, "classifications", nothing))
    isempty(p) && return nothing
    if size(p) != (n, length(cls))
        _warn(
            "The ICLabel classification does not match the ICA decomposition; not imported.",
        )
        return nothing
    end
    df = DataFrame(:component => 1:n)
    for (i, c) in enumerate(cls)
        df[!, c] = p[:, i]
    end
    df[!, :class] = [cls[argmax(r)] for r in eachrow(p)]
    return df
end
