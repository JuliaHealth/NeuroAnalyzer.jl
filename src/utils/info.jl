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
export header
export info
export channel_info
export channel_pick
export channel_cluster
export band_frq
export describe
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
- `condition::Union{Nothing, String, Vector{String}, Regex}=nothing`: condition label(s): one label, a list of labels or a regular expression; `nothing`: all conditions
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
    sel = if isnothing(condition)
        trues(DataFrames.nrow(ep_tbl))
    elseif condition isa Regex
        occursin.(condition, ep_tbl.condition)
    elseif condition isa Vector
        in(Set(condition)).(ep_tbl.condition)
    else
        ep_tbl.condition .== condition
    end
    rejected || (sel .&= .!ep_tbl.reject)
    return findall(sel)
end

"""
    epoch_conditions(obj)

Return the condition labels of the epochs (epoch metadata, `obj.epochs`), in the order of their first epochs.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object

# Returns

- `Vector{String}`: unique condition labels (without the empty label of epochs without a condition)

# See also

`get_epochs()`, `equalize_epochs()`
"""
function epoch_conditions(obj::NA.NEURO)::Vector{String}
    return Base.filter(!isempty, unique(_epochs_table(obj).condition))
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

`nchannels()`, `chtypes()`, `channel_info()`, `channel_type()`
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

# internal helper: print the common header/info block
# both `header()` and `info()` display identical metadata; extracted here to avoid duplication
function _print_header(obj::NA.NEURO)
    println("              Data type: $(uppercase(obj.header.recording[:data_type]))")
    n = _nave(obj)
    n > 1 && println("        Averaged epochs: $n")
    println("            File format: $(obj.header.recording[:file_type])")
    println("            Source file: $(obj.header.recording[:file_name])")
    println("       Memory size [MB]: $(round(Base.summarysize(obj) / 1024^2, digits = 2))")

    subj = obj.header.subject
    subj_name = strip("$(subj[:first_name]) $(subj[:last_name])")
    subj_str = if length(subj[:id]) > 0
        isempty(subj_name) ? "$(subj[:id])" : "$(subj[:id]): $subj_name"
    else
        subj_name
    end
    println("                Subject: $subj_str")
    g = string(get(subj, :group, ""))
    isempty(g) || println("                  Group: $g")
    for (k, l) in ((:session, "                Session"), (:run, "                    Run"))
        v = string(get(obj.header.recording, k, ""))
        isempty(v) || println("$l: $v")
    end

    rec = obj.header.recording
    println("              Recording: $(rec[:recording])")
    println("         Recording date: $(rec[:recording_date])")
    println("         Recording time: $(rec[:recording_time])")
    isempty(obj.header.notes) ||
        println(
            "                  Notes: $(replace(obj.header.notes, "\n" => "\n" * " "^25))",
        )
    println("     Sampling rate (Hz): $(sr(obj))")
    println("Signal length [samples]: $(signal_len(obj))")
    println("Signal length [seconds]: $(round(signal_len(obj) / sr(obj), digits = 4))")
    println("     Number of channels: $(nchannels(obj))")

    if !(datatype(obj) in ["mep", "sensors", "eda"])
        ep_cond = filter(!isempty, unique(_epochs_table(obj).condition))
        println(
            "       Epoch conditions: $(isempty(ep_cond) ? "none" : join(ep_cond, ", "))",
        )
        println("       Number of epochs: $(nepochs(obj))")
        println(" Epoch length [samples]: $(epoch_len(obj))")
        println(" Epoch length [seconds]: $(round(epoch_len(obj) / sr(obj), digits = 4))")
    end

    # fields of the channel types present (objects may contain several, e.g. EEG and NIRS)
    ct = rec[:channel_type]
    if _has_chtype(obj, _EEG_LIKE_TYPES) && haskey(rec, :reference)
        ref = rec[:reference] == "" ? "unknown" : rec[:reference]
        println("         Reference type: $ref")
    end

    if _has_chtype(obj, "meg") && haskey(rec, :ssp_labels)
        ssp_labels = rec[:ssp_labels]
        if length(ssp_labels) == 1
            println("       SSP projection: $(ssp_labels[1])")
        elseif length(ssp_labels) > 1
            println("        SSP projections: $(join(ssp_labels, ", "))")
        end
    end

    if _has_chtype(obj, [_EEG_LIKE_TYPES; "meg"]) && haskey(rec, :line_frequency)
        println("         Line frequency: $(rec[:line_frequency]) Hz")
    end
    if _has_chtype(obj, "nirs") && haskey(rec, :wavelengths)
        println("        Wavelength [nm]: $(rec[:wavelengths])")
    end

    if !(datatype(obj) in ["mep", "sensors", "eda"])
        println("                Markers: $(_has_markers(obj) ? "yes" : "no")")
        if DataFrames.nrow(obj.locs) > 0
            lc = locs_coord(obj)
            c = join(
                Base.filter(
                    !isempty,
                    [
                        lc.system,
                        isempty(lc.unit) ? "unit unknown" :
                        lc.guessed ? "$(lc.unit) (guessed)" : lc.unit,
                    ],
                ), ", ")
            println("      Channel locations: yes ($c)")
        else
            println("      Channel locations: no")
        end
    end

    # channel-type counts, grouped by modality (all modalities present)
    n_eeg = count(in(_EEG_LIKE_TYPES), ct)
    n_eeg > 0 && println(" Number of EEG channels: $n_eeg")
    n_mag = count(==("mag"), ct)
    n_mag > 0 && println(" Number of MAG channels: $n_mag")
    n_grad = count(==("grad"), ct)
    n_grad > 0 && println("Number of GRAD channels: $n_grad")
    n_nirs = count(t -> startswith(t, "nirs"), ct)
    n_nirs > 0 && println("Number of NIRS channels: $n_nirs")
    return nothing
end

"""
    header(obj)

Print object header metadata to stdout.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object

# Returns

- `Nothing`

# See also

`view_header()`
"""
function header(obj::NA.NEURO)::Nothing
    _print_header(obj)

    return nothing
end

"""
    info(obj; <keyword arguments>)

Print object metadata and channel table. Optionally return data as a DataFrame.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `df::Bool=false`: if `true`, return the signal data as a `DataFrame` (see [`to_df`](@ref)) with columns `:time` and one column per channel label

# Returns

- `Nothing` if `df=false`, or a `DataFrame` if `df=true`.

# See also

`version()`
"""
function info(obj::NA.NEURO; df::Bool = false)::Union{Nothing, DataFrame}
    _print_header(obj)
    println()
    println("Channels:")

    rec = obj.header.recording
    # NIRS optical channels (the first channels, described by optode pairs): wavelength column
    n_opt = _nirs_n_opt(rec)
    # impedance column: if any impedance is known
    imp = _ch_impedance(obj)
    has_imp = any(!isnan, imp)
    println(
        rpad(" ch", 8) * rpad("label", 16) * rpad("type", 12) *
        rpad("unit", 8) * rpad("bad", 8) * (n_opt > 0 ? rpad("wavelength", 12) : "") *
        (has_imp ? "impedance [kΩ]" : ""),
    )
    println(
        " " * repeat("-", 6) * " " * repeat("-", 15) * " " *
        repeat("-", 11) * " " * repeat("-", 7) * " " * repeat("-", 7) *
        (n_opt > 0 ? " " * repeat("-", 11) : "") * (has_imp ? " " * repeat("-", 14) : ""),
    )
    for idx in eachindex(rec[:label])
        wl =
            idx <= n_opt && rec[:wavelength_index][idx] > 0 ?
            string(rec[:wavelengths][rec[:wavelength_index][idx]]) : ""
        println(
            rpad(" $idx", 8) *
            rpad(rec[:label][idx], 16) *
            rpad(uppercase(rec[:channel_type][idx]), 12) *
            rpad(rec[:unit][idx], 8) *
            rpad(string(rec[:bad_channel][idx]), 8) *
            (n_opt > 0 && has_imp ? rpad(wl, 12) : wl) *
            (isnan(imp[idx]) ? "" : string(round(imp[idx]; digits = 1))),
        )
    end

    return df ? to_df(obj) : nothing
end

"""
    channel_info(obj; <keyword arguments>)

Return or print information for a single channel.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::String`: channel name; must resolve to exactly one channel
- `pr::Bool=true`: if `true`, print to stdout and return `nothing`; if `false`, return the info string

# Returns

- `Nothing` when `pr=true`, or `String` when `pr=false`.

# See also

`labels()`, `channel_type()`
"""
function channel_info(
    obj::NA.NEURO;
    ch::String,
    pr::Bool = true,
)::Union{Nothing, String}
    # resolve channel names to integer indices
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))
    length(ch) == 1 || throw(ArgumentError("ch must resolve to exactly one channel."))
    ch = ch[1]

    rec = obj.header.recording
    local chi::String

    chi =
        " ch: $(rpad(string(ch), 4))" *
        " label: $(rpad(rec[:label][ch], 8))" *
        " type: $(rpad(uppercase(rec[:channel_type][ch]), 8))" *
        " unit: $(rpad(rec[:unit][ch], 8))" *
        " bad: $(rec[:bad_channel][ch])"
    # NIRS optical channels: wavelength (wavelength_index points into the wavelengths vector)
    ch <= _nirs_n_opt(rec) && rec[:wavelength_index][ch] > 0 &&
        (chi *= " wavelength: $(rec[:wavelengths][rec[:wavelength_index][ch]]) nm")
    # impedance of the electrode, if known
    imp = _ch_impedance(obj)[ch]
    isnan(imp) || (chi *= " impedance: $(round(imp; digits = 1)) kΩ")

    if pr
        println(chi)
        return nothing
    else
        return chi
    end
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
    describe(obj; <keyword arguments>)

Print or return descriptive statistics for each channel.

Statistics reported: range, mean, SD, minimum, Q1 (25th percentile), median, Q3 (75th percentile), maximum. Each channel's statistics are computed over all of its samples in all epochs.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `df::Bool=false`: if `true`, return statistics as a `DataFrame`; otherwise print a formatted table and return `nothing`

# Returns

- `Nothing` when `df=false`, or a `DataFrame` when `df=true`

# See also

`channel_stats()`, `epoch_stats()`, `summary_stats()`
"""
function describe(obj::NA.NEURO; df::Bool = false)::Union{Nothing, DataFrame}
    d = zeros(8, nchannels(obj))
    @inbounds Threads.@threads for idx = 1:nchannels(obj)
        # all samples of the channel across epochs
        x = vec(obj.data[idx, :, :])
        q1, q2, q3 = quantile(x, (0.25, 0.50, 0.75))
        d[:, idx] = round.(
            [rng(x), mean(x), std(x), minimum(x), q1, q2, q3, maximum(x)]; digits = 2,
        )
    end

    if df
        df = DataFrame(
            :ch => collect(1:nchannels(obj)),
            :label => labels(obj),
            :type => uppercase.(obj.header.recording[:channel_type]),
            :unit => obj.header.recording[:unit],
            :range => d[1, :],
            :mean => d[2, :],
            :sd => d[3, :],
            :min => d[4, :],
            :Q1 => d[5, :],
            :median => d[6, :],
            :Q3 => d[7, :],
            :max => d[8, :],
        )

        return df

    else
        println(
            "< $(uppercase(obj.header.recording[:data_type])), " *
            "$(nchannels(obj)) × $(epoch_len(obj)) × $(nepochs(obj)) " *
            "($(signal_len(obj) / sr(obj)) s) >",
        )
        hdr =
            rpad("ch", 4) * rpad("label", 16) * rpad("type", 12) * rpad("unit", 8) *
            rpad("range", 10) * rpad("mean", 10) * rpad("sd", 10) *
            rpad("min", 10) * rpad("Q1", 10) * rpad("median", 10) *
            rpad("Q3", 10) * rpad("max", 10)
        println(hdr)
        for idx = 1:nchannels(obj)
            println(
                rpad(string(idx), 4) *
                rpad(labels(obj)[idx], 16) *
                rpad(uppercase(obj.header.recording[:channel_type][idx]), 12) *
                rpad(obj.header.recording[:unit][idx], 8) *
                Base.join(rpad.(string.(d[:, idx]), 10)),
            )
        end

        return nothing
    end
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

- `String`: data type (e.g. `"eeg"`, `"meg"`, `"nirs"`).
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
        cond = filter(!isempty, unique(_epochs_table(obj).condition))
        isempty(cond) || println(io, "  conditions: $(join(cond, ", "))")
    end
    println(io, "  markers: $(DataFrames.nrow(obj.markers))")
    println(
        io,
        "  locations: $(DataFrames.nrow(obj.locs) == 0 ? "none" : "$(DataFrames.nrow(obj.locs)) channels")",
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
