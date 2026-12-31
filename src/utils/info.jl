export sr
export nchannels
export nepochs
export signal_len
export epoch_len
export signal_duration
export epoch_duration
export get_epochs
export epoch_conditions
export history
export labels
export optode_labels
export source_labels
export detector_labels
export chtypes
export channel_pick
export channel_cluster
export band_frq
export size
export datatype
export channel_order
export anonymize
export anonymize!

# internal helper: shared band-frequency table lookup
# returns the raw (bf_low, bf_high) tuple, or nothing for :list
function _band_table(band::Symbol, nqf::Float64)::Union{Tuple{Float64, Float64}, Nothing}
    band === :list && return nothing
    band === :total && return (0.1, round(nqf; digits = 1))
    band === :delta && return (0.5, 4.0)
    band === :theta && return (4.0, 8.0)
    band === :alpha && return (8.0, 13.0)
    band === :alpha_lower && return (8.0, 10.5)
    band === :alpha_higher && return (10.5, 13.0)
    band === :beta && return (13.0, 30.0)
    band === :beta_lower && return (13.0, 25.0)
    band === :beta_higher && return (25.0, 30.0)
    band === :gamma && return (30.0, 150.0)
    band === :gamma_1 && return (30.0, 40.0)
    band === :gamma_2 && return (40.0, 50.0)
    band === :gamma_lower && return (30.0, 80.0)
    band === :gamma_higher && return (80.0, 150.0)
    return throw(ArgumentError("Unknown band: $band."))
end

"""
    sr(obj)

Return the sampling rate of a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object

# Returns

- `Int64`: sampling rate in Hz

# See also

`resample()`
"""
function sr(obj::NA.NEURO)::Int64
    return obj.header.recording[:sampling_rate]
end

"""
    nchannels(obj; <keyword arguments>)

Return the number of channels of a given type.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `type::String="all"`: channel type string (must be one of the values in the `NeuroAnalyzer._CHANNEL_TYPES` constant); use `"all"` to count every channel.

# Returns

- `Int64`: number of channels of the requested type

# See also

`labels()`, `chtypes()`
"""
function nchannels(obj::NA.NEURO; type::String = "all")::Int64
    # validate
    _check_var(type, _CHANNEL_TYPES, "type")
    length(obj.header.recording[:channel_type]) != 0 ||
        throw(ArgumentError("OBJ has no defined channel types."))

    if type == "all"
        return size(obj.data, 1)
    else
        return count(==(type), obj.header.recording[:channel_type])
    end
end

"""
    nepochs(obj)

Return the number of epochs.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object

# Returns

- `Int64`: number of epochs (third data dimension)

# See also

`epoch_len()`, `epoch_duration()`, `epoch_conditions()`
"""
function nepochs(obj::NA.NEURO)::Int64
    return size(obj.data, 3)
end

"""
    signal_len(obj)

Return the total signal length in samples (across all epochs).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object

# Returns

- `Int64`: total number of samples; for a 3-D array this equals `epoch_len × nepochs`

# See also

`signal_duration()`, `epoch_len()`
"""
function signal_len(obj::NA.NEURO)::Int64
    return size(obj.data, 2) * size(obj.data, 3)
end

"""
    epoch_len(obj)

Return the epoch length in samples.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object

# Returns

- `Int64`: number of samples per epoch (second data dimension)

# See also

`epoch_duration()`, `nepochs()`, `signal_len()`, `signal_duration()`
"""
function epoch_len(obj::NA.NEURO)::Int64
    return size(obj.data, 2)
end

"""
    signal_duration(obj)

Return the total signal duration in seconds.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object

# Returns

- `Float64`: duration in seconds

# See also

`signal_len()`, `epoch_len()`
"""
function signal_duration(obj::NA.NEURO)::Float64
    return signal_len(obj) / sr(obj)
end

"""
    epoch_duration(obj)

Return the epoch duration in seconds.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object

# Returns

- `Float64`: duration of one epoch in seconds

# See also

`epoch_len()`, `nepochs()`
"""
function epoch_duration(obj::NA.NEURO)::Float64
    return size(obj, 2) / sr(obj)
end

"""
    get_epochs(obj; <keyword arguments>)

Return the numbers of the epochs of the given condition(s) (epoch metadata, `obj.epochs`), e.g. to select them with `keep_epoch()` or `delete_epoch()`.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `condition::Union{Nothing, String, Vector{String}, Regex}=nothing`: condition label(s) or bin(s) (see `assign_bins()`): one, a list or a regular expression; `nothing`: all conditions
- `rejected::Bool=false`: if `true`, include the epochs marked as rejected (`obj.epochs.reject`, see `epoch_reject!()`)

# Returns

- `Vector{Int64}`: epoch numbers

# See also

`epoch_conditions()`, `keep_epoch()`

# Examples

```julia
faces = keep_epoch(obj; ep = get_epochs(obj; condition = "face"))
```
"""
function get_epochs(
    obj::NA.NEURO;
    condition::Union{Nothing, String, Vector{String}, Regex} = nothing,
    rejected::Bool = false,
)::Vector{Int64}
    ep_tbl = _epochs_table(obj)
    sel =
        isnothing(condition) ? trues(DataFrames.nrow(ep_tbl)) :
        _in_condition(ep_tbl, condition)
    rejected || (sel .&= .!ep_tbl.reject)
    return findall(sel)
end

"""
    epoch_conditions(obj)

Return the conditions of the epochs (epoch metadata, `obj.epochs`), in the order of their first epochs: the bins (see `assign_bins()`; an epoch can be in several bins) or, if the epochs have no bins, their condition labels.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object

# Returns

- `Vector{String}`: unique names of the bins or condition labels (without the empty label of epochs without a condition)

# See also

`get_epochs()`, `equalize_epochs()`
"""
function epoch_conditions(obj::NA.NEURO)::Vector{String}
    return Base.filter(!isempty, _conditions(_epochs_table(obj)))
end

"""
    history(obj)

Return the processing history log: one entry per processing call, written as Julia code with all its arguments (channels as labels; values that are not stored, e.g. data arrays, as `<not stored: …>`). The history can be exported as a script with `export_history()`.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object

# Returns

- `Vector{String}`: list of processing steps applied to the object

# See also

`export_history()`
"""
function history(obj::NA.NEURO)::Vector{String}
    return obj.history
end

"""
    labels(obj)

Return channel labels.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object

# Returns

- `Vector{String}`: channel label strings

# See also

`nchannels()`, `chtypes()`, `info()`, `channel_type()`
"""
function labels(obj::NA.NEURO)::Vector{String}
    # validate
    length(obj.header.recording[:label]) > 0 ||
        throw(ArgumentError("OBJ has no channel labels."))
    return obj.header.recording[:label]
end

"""
    optode_labels(obj)

Return optode labels (NIRS objects only).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must be of type `"nirs"`

# Returns

- `Vector{String}`: optode label strings

# See also

`source_labels()`, `detector_labels()`
"""
function optode_labels(obj::NA.NEURO)::Vector{String}
    # validate
    _check_chtype(obj, "nirs")
    length(obj.header.recording[:optode_labels]) > 0 ||
        throw(ArgumentError("OBJ has no optode labels."))

    return obj.header.recording[:optode_labels]
end

"""
    source_labels(obj)

Return source labels (NIRS objects only).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must be of type `"nirs"`

# Returns

- `Vector{String}`: source label strings

# See also

`optode_labels()`, `detector_labels()`
"""
function source_labels(obj::NA.NEURO)::Vector{String}
    # validate
    _check_chtype(obj, "nirs")
    length(obj.header.recording[:src_labels]) > 0 ||
        throw(ArgumentError("OBJ has no source labels."))

    return obj.header.recording[:src_labels]
end

"""
    detector_labels(obj)

Return detector labels (NIRS objects only).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must be of type `"nirs"`

# Returns

- `Vector{String}`: detector label strings

# See also

`optode_labels()`, `source_labels()`
"""
function detector_labels(obj::NA.NEURO)::Vector{String}
    # validate
    _check_chtype(obj, "nirs")
    length(obj.header.recording[:det_labels]) > 0 ||
        throw(ArgumentError("OBJ has no detector labels."))

    return obj.header.recording[:det_labels]
end

"""
    chtypes(obj)

Return channel type strings.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object

# Returns

- `Vector{String}`: channel type strings (one per channel)

# See also

`labels()`, `nchannels()`
"""
function chtypes(obj::NA.NEURO)::Vector{String}
    # validate
    length(obj.header.recording[:channel_type]) > 0 ||
        throw(ArgumentError("OBJ has no channel types."))

    return obj.header.recording[:channel_type]
end

"""
    channel_pick(obj; <keyword arguments>)

Return the names of EEG channels corresponding to a set of electrodes ("pick", e.g. left or frontal electrodes).

Region picks select channels whose label contains the region letter (`F`, `T`, `P`, `O`, or `z` for midline). Laterality picks keep channels whose label ends in an odd (left) or even (right) number; midline (`z`) channels are excluded. Region and laterality picks are combined with AND; requesting both `:left` and `:right` applies no laterality filtering.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must be of type `"eeg"`
- `pick::Union{Symbol, Vector{Symbol}}`: pick of electrodes; picks may be combined, e.g. `[:left, :frontal]`
    - `:central` / `:c`
    - `:left` / `:l`
    - `:right` / `:r`
    - `:frontal` / `:f`
    - `:temporal` / `:t`
    - `:parietal` / `:p`
    - `:occipital` / `:o`

# Returns

- `Vector{String}`: channel names matching the pick

# See also

`channel_cluster()`, `get_channel()`

# Examples

```julia
channel_pick(eeg; pick = [:left, :frontal])
```
"""
function channel_pick(
    obj::NA.NEURO;
    pick::Union{Symbol, Vector{Symbol}},
)::Vector{String}
    # validate
    _check_chtype(obj, "eeg")
    length(labels(obj)) != 0 || throw(ArgumentError("OBJ does not contain channel labels."))
    valid = [
        :central,
        :c,
        :left,
        :l,
        :right,
        :r,
        :frontal,
        :f,
        :temporal,
        :t,
        :parietal,
        :p,
        :occipital,
        :o,
    ]

    pick isa Symbol && (pick = [pick])
    foreach(p -> _check_var(p, valid, "pick"), pick)

    # map region picks to their standard 10-20 letter
    c = Vector{Char}()
    for p in pick
        (p === :central || p === :c) && push!(c, 'z')
        (p === :frontal || p === :f) && push!(c, 'F')
        (p === :temporal || p === :t) && push!(c, 'T')
        (p === :parietal || p === :p) && push!(c, 'P')
        (p === :occipital || p === :o) && push!(c, 'O')
    end

    clabels = get_channel(obj; type = "eeg")

    # region filtering (no region picks = all EEG channels); each channel is kept at most once
    sel =
        isempty(c) ? collect(eachindex(clabels)) :
        [idx for idx in eachindex(clabels) if any(x -> x in clabels[idx], c)]

    # laterality filtering on the trailing electrode number (odd = left, even = right),
    # so that e.g. F10 is right-sided although it contains the digit 1
    has_left = any(p -> p === :left || p === :l, pick)
    has_right = any(p -> p === :right || p === :r, pick)
    if has_left ⊻ has_right
        side = has_left ? isodd : iseven
        sel = Base.filter(sel) do idx
            m = match(r"(\d+)$", clabels[idx])
            return !isnothing(m) && side(parse(Int64, m[1]))
        end
    end

    return clabels[sel]
end

"""
    channel_cluster(obj; <keyword arguments>)

Return channel names belonging to a predefined spatial cluster.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `cluster::Symbol`: cluster name:
    - `:f1`: left frontal  (Fp1, F1, F3, F5, F7, F9, AF3, AF7)
    - `:f2`: right frontal (Fp2, F2, F4, F6, F8, F10, AF4, AF8)
    - `:t1`: left temporal  (C3, C5, T7, T9, FC3, FC5, FT7, FT9)
    - `:t2`: right temporal (C4, C6, T8, T10, FC4, FC6, FT8, FT10)
    - `:c1`: anterior central (Cz, C1, C2, FC1, FC2, FCz)
    - `:c2`: posterior central (Pz, P1, P2, CP1, CP2, CPz)
    - `:p1`: left parietal  (P3, P5, P7, P9, CP3, CP5, TP7, TP9)
    - `:p2`: right parietal (P4, P6, P8, P10, CP4, CP6, TP8, TP10)
    - `:o`:  occipital (O1, O2, POz, PO3, PO4, PO7, PO8, PO9, PO10)

# Returns

- `Vector{String}`: channel names present in the object that belong to the cluster

# See also

`channel_pick()`, `get_channel()`

# Examples

```julia
channel_cluster(eeg; cluster = :f1)
```
"""
function channel_cluster(obj::NA.NEURO; cluster::Symbol)::Vector{String}
    # validate
    length(labels(obj)) != 0 || throw(ArgumentError("OBJ does not contain channel labels."))
    _check_var(cluster, [:f1, :f2, :t1, :t2, :c1, :c2, :p1, :p2, :o], "cluster")

    clabels = labels(obj)

    # Map cluster symbol to the standard electrode names it encompasses
    cluster_map = Dict(
        :f1 => ["Fp1", "F1", "F3", "F5", "F7", "F9", "AF3", "AF7"],
        :f2 => ["Fp2", "F2", "F4", "F6", "F8", "F10", "AF4", "AF8"],
        :t1 => ["C3", "C5", "T7", "T9", "FC3", "FC5", "FT7", "FT9"],
        :t2 => ["C4", "C6", "T8", "T10", "FC4", "FC6", "FT8", "FT10"],
        :c1 => ["Cz", "C1", "C2", "FC1", "FC2", "FCz"],
        :c2 => ["Pz", "P1", "P2", "CP1", "CP2", "CPz"],
        :p1 => ["P3", "P5", "P7", "P9", "CP3", "CP5", "TP7", "TP9"],
        :p2 => ["P4", "P6", "P8", "P10", "CP4", "CP6", "TP8", "TP10"],
        :o => ["O1", "O2", "POz", "PO3", "PO4", "PO7", "PO8", "PO9", "PO10"],
    )

    return Base.filter(l -> l in clabels, cluster_map[cluster])
end

# internal helper: print the :list of available bands
function _band_list(bands::Vector{Symbol})
    print("Available band names: ")
    for x = 2:(length(bands) - 1)
        print(":$(bands[x]), ")
    end
    return println(":$(bands[end])")
end

# internal helper: clamp bf to the Nyquist frequency with a warning
function _clamp_band(bf::Tuple{Float64, Float64}, nqf::Float64, band::Symbol, label::String)
    bf_low, bf_high = bf
    if bf_low > nqf
        _warn(
            "Nyquist frequency ($nqf Hz) is lower than $band range: $bf. " *
            "Band truncated to: ($(nqf - 0.2), $(nqf - 0.1)).",
        )
        return (nqf - 0.2, nqf - 0.1)
    end
    if bf_high > nqf
        _warn(
            "Nyquist frequency ($nqf Hz) is lower than $band range: $bf. " *
            "Band truncated to: ($bf_low, $(nqf - 0.1)).",
        )
        return (bf_low, nqf - 0.1)
    end
    return bf
end

"""
    band_frq(obj; <keyword arguments>)

Return the frequency limits for a named EEG band.

When `band = :list`, the available band names are printed to stdout and the function returns `(0.0, sr(obj) / 2)` as a sentinel (rather than `nothing`, which would violate the declared return type).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `band::Symbol`: band name (see list below or pass `:list` to print all names):
    - `:list`
    - `:total`: 0.1 Hz-Nyquist
    - `:delta`: 0.5-4.0 Hz
    - `:theta`: 4.0-8.0 Hz
    - `:alpha`: 8.0-13.0 Hz
    - `:alpha_lower`: 8.0-10.5 Hz
    - `:alpha_higher`: 10.5-13.0 Hz
    - `:beta`: 13.0-30.0 Hz
    - `:beta_lower`: 13.0-25.0 Hz
    - `:beta_higher`: 25.0-30.0 Hz
    - `:gamma`: 30.0-150.0 Hz
    - `:gamma_1`: 30.0-40.0 Hz
    - `:gamma_2`: 40.0-50.0 Hz
    - `:gamma_lower`: 30.0-80.0 Hz
    - `:gamma_higher`: 80.0-150.0 Hz

# Returns

- `Tuple{Float64, Float64}`: `(low_Hz, high_Hz)` limits, clamped to the Nyquist frequency if necessary

# See also

`band_power()`, `bpsplit()`

# Examples

```julia
band_frq(eeg; band = :alpha)
```
"""
function band_frq(obj::NA.NEURO; band::Symbol)::Tuple{Float64, Float64}
    # validate
    bands = [
        :list, :total, :delta, :theta, :alpha, :alpha_lower, :alpha_higher,
        :beta, :beta_lower, :beta_higher, :gamma, :gamma_1, :gamma_2,
        :gamma_lower, :gamma_higher,
    ]
    _check_var(band, bands, "band")

    nqf = sr(obj) / 2.0
    bf = _band_table(band, nqf)

    if isnothing(bf)
        _band_list(bands)
        # sentinel: caller should check for :list before using the result
        return (0.0, sr(obj) / 2)
    end

    return _clamp_band(bf, nqf, band, "obj")
end

"""
    band_frq(fs; <keyword arguments>)

Return the frequency limits for a named EEG band.

When `band = :list`, the available band names are printed to stdout and the function returns `(0.0, fs / 2)` as a sentinel (rather than `nothing`, which would violate the declared return type).

# Arguments

- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `band::Symbol`: band name (see list below or pass `:list` to print all names):
    - `:list`
    - `:total`: 0.1 Hz-Nyquist
    - `:delta`: 0.5-4.0 Hz
    - `:theta`: 4.0-8.0 Hz
    - `:alpha`: 8.0-13.0 Hz
    - `:alpha_lower`: 8.0-10.5 Hz
    - `:alpha_higher`: 10.5-13.0 Hz
    - `:beta`: 13.0-30.0 Hz
    - `:beta_lower`: 13.0-25.0 Hz
    - `:beta_higher`: 25.0-30.0 Hz
    - `:gamma`: 30.0-150.0 Hz
    - `:gamma_1`: 30.0-40.0 Hz
    - `:gamma_2`: 40.0-50.0 Hz
    - `:gamma_lower`: 30.0-80.0 Hz
    - `:gamma_higher`: 80.0-150.0 Hz

# Returns

- `Tuple{Float64, Float64}`: `(low_Hz, high_Hz)` limits, clamped to the Nyquist frequency if necessary

# See also

`band_power()`, `bpsplit()`

# Examples

```julia
band_frq(256; band = :alpha)
```
"""
function band_frq(fs::Int64; band::Symbol)::Tuple{Float64, Float64}
    # validate
    bands = [
        :list, :total, :delta, :theta, :alpha, :alpha_lower, :alpha_higher,
        :beta, :beta_lower, :beta_higher, :gamma, :gamma_1, :gamma_2,
        :gamma_lower, :gamma_higher,
    ]
    _check_var(band, bands, "band")

    nqf = fs / 2.0
    bf = _band_table(band, nqf)

    if isnothing(bf)
        _band_list(bands)
        # sentinel: caller should check for :list before using the result
        return (0.0, fs / 2)
    end

    return _clamp_band(bf, nqf, band, "fs=$fs")
end

"""
    size(obj)

Return the size of the object data array.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object

# Returns

- `Tuple{Int64, Int64, Int64}`: (channels, samples, epochs).
"""
function Base.size(obj::NA.NEURO)::Tuple{Int64, Int64, Int64}
    return size(obj.data)
end

"""
    size(obj, d)

Return the size of the object data array along dimension `d`.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `d::Int64`: dimension index; must be in `[1, ndims(obj.data)]`

# Returns

- `Int64`: size along dimension `d`
"""
function Base.size(obj::NA.NEURO, d::Int64)::Int64

    # validate
    d in [1, 2, 3] || throw(ArgumentError("d must be in [1, 3]."))

    return size(obj.data, d)
end

"""
    datatype(obj)

Return the data type string of the object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object

# Returns

- `String`: data type (e.g. `"eeg"`, `"meg"`, `"nirs"`); `"avg"`: averaged epochs (ERP, ERF, averaged NIRS response; the signals are described by the channel types, see `channeltypes()`)
"""
function datatype(obj::NA.NEURO)::String
    return obj.header.recording[:data_type]
end

"""
    channel_order(obj)

Return the channel order indices stored in the object header.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object

# Returns

- `Vector{Int64}`: channel order indices

# See also

`reorder_channels()`
"""
function channel_order(obj::NA.NEURO)::Vector{Int64}
    return obj.header.recording[:channel_order]
end

"""
    anonymize(obj)

Remove subject's data from the header.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object

# Returns

- `NeuroAnalyzer.NEURO`: new NEURO object without subject's data
"""
function anonymize(obj::NA.NEURO)::NA.NEURO
    # create new dataset
    obj_tmp = deepcopy(obj)
    anonymize!(obj_tmp)

    return obj_tmp
end

"""
    anonymize!(obj)

Remove subject's data from the header in-place.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place

# Returns

- `Nothing`
"""
function anonymize!(obj::NA.NEURO)::Nothing
    obj.header.subject[:first_name] = ""
    obj.header.subject[:middle_name] = ""
    obj.header.subject[:last_name] = ""
    _history!(obj, "anonymize", NamedTuple())

    return nothing
end

# duration in seconds, rounded for display
_show_s(n::Integer, fs::Real)::String = string(round(n / fs; digits = 2)) * " s"

# continuous: length; epoched: number of epochs × epoch length
function _show_len(obj::NA.NEURO)::String
    fs = sr(obj)
    ne = nepochs(obj)
    ne == 1 && return "$(_show_s(signal_len(obj), fs)) ($(signal_len(obj)) samples)"
    return "$ne × $(_show_s(epoch_len(obj), fs)) ($(epoch_len(obj)) samples)"
end

function Base.show(io::IO, ::MIME"text/plain", obj::NA.NEURO)
    rec = obj.header.recording
    println(io, "NeuroAnalyzer NEURO ($(uppercase(datatype(obj))))")
    # channels by type, in order of appearance
    ct = String.(rec[:channel_type])
    types = [uppercase(t) * " " * string(count(==(t), ct)) for t in unique(ct)]
    nbad = count(identity, get(rec, :bad_channel, Bool[]))
    println(
        io,
        "  channels: $(nchannels(obj)) ($(join(types, ", ")))" *
        (nbad > 0 ? ", $nbad bad" : ""),
    )
    println(io, "  sampling rate: $(sr(obj)) Hz")
    println(io, "  ", nepochs(obj) == 1 ? "length" : "epochs", ": ", _show_len(obj))
    if nepochs(obj) > 1
        cond = epoch_conditions(obj)
        isempty(cond) || println(io, "  conditions: $(join(cond, ", "))")
    end
    println(io, "  markers: $(DataFrames.nrow(obj.markers))")
    println(
        io,
        "  locations: $(!_locs_known(obj) ? "none" : "$(DataFrames.nrow(obj.locs)) channels")",
    )
    print(
        io,
        "  history: $(length(obj.history)) step$(length(obj.history) == 1 ? "" : "s")",
    )
    f = get(rec, :file_name, "")
    isempty(f) || print(io, "\n  file: $f")
    return nothing
end

Base.show(io::IO, obj::NA.NEURO) = print(
    io,
    "NEURO($(uppercase(datatype(obj))), $(nchannels(obj)) ch, $(sr(obj)) Hz, " *
    (
        nepochs(obj) == 1 ? _show_s(signal_len(obj), sr(obj)) :
        "$(nepochs(obj)) epochs × $(_show_s(epoch_len(obj), sr(obj)))"
    ) * ")",
)
