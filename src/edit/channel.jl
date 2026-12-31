export channel_type
export add_channel
export add_channel!

# ------------------------------------------------------------------------------
# internal helpers
# ------------------------------------------------------------------------------

# resolve a channel name that must match exactly one channel
function _single_channel(obj::NA.NEURO, ch::String)::Int64
    idx = get_channel(obj; ch = ch)
    idx isa Integer && return Int64(idx)
    isempty(idx) && throw(ArgumentError("No channels selected."))
    length(idx) == 1 || throw(ArgumentError("ch must resolve to exactly one channel."))
    return Int64(idx[1])
end

# true if the object holds (not yet applied) SSP projection vectors
_has_ssp(obj::NA.NEURO)::Bool =
    haskey(obj.header.recording, :ssp_data) &&
    !isempty(obj.header.recording[:ssp_data])

# rename a label in OBJ.locs (all matching rows)
function _rename_locs!(locs::DataFrame, old::String, new::String)::Nothing
    nrow(locs) == 0 && return nothing
    locs[locs[!, :label] .== old, :label] .= new
    return nothing
end

# keep MEG sensor index lists consistent with a channel's type
function _update_meg_sensor_lists!(rec::Dict, ch::Int64, type::String)::Nothing
    for field in (:magnetometers, :gradiometers)
        haskey(rec, field) || continue
        rec[field] = Base.filter(!isequal(ch), rec[field])
    end
    if type == "mag"
        rec[:magnetometers] = sort(push!(get(rec, :magnetometers, Int64[]), ch))
    elseif type == "grad"
        rec[:gradiometers] = sort(push!(get(rec, :gradiometers, Int64[]), ch))
    end
    return nothing
end

"""
    channel_type(obj; <keyword arguments>)

Return the type string of a single channel.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::String`: channel name; must resolve to exactly one channel

# Returns

- `String`: channel type (e.g. `"eeg"`, `"eog"`)

# See also

`info()`, `labels()`, `edit()`, `chtypes()`
"""
function channel_type(obj::NA.NEURO; ch::String)::String
    return obj.header.recording[:channel_type][_single_channel(obj, ch)]
end

# set the type of the channel number `ch`; channel order, MEG sensor lists and per-channel fields
# are updated
function _set_channel_type!(obj::NA.NEURO, ch::Int64, type::String)::Nothing
    rec = obj.header.recording

    rec[:channel_type][ch] = type
    rec[:channel_order] = _sort_channels(rec[:channel_type])
    (type in ("mag", "grad") || haskey(rec, :magnetometers)) &&
        _update_meg_sensor_lists!(rec, ch, type)
    # per-channel fields needed by the new type (e.g. :gain of an EEG channel)
    for f in _rec_fields_for_type(type)
        _rec_ensure_ch_field!(rec, f, nchannels(obj))
    end

    return nothing
end

# rename the channel number `ch`, also in the locations and markers
function _rename_channel!(obj::NA.NEURO, ch::Int64, name::String)::Nothing
    old = labels(obj)[ch]
    obj.header.recording[:label][ch] = name
    _rename_locs!(obj.locs, old, name)
    _markers_relabel!(obj.markers, [old], [name])

    return nothing
end

# replace the labels of all channels, also in the locations and markers
function _set_labels!(obj::NA.NEURO, clabels::Vector{String})::Nothing
    # validate
    length(clabels) == nchannels(obj) ||
        throw(ArgumentError("clabels length must be $(nchannels(obj))."))
    any(isempty, clabels) && throw(ArgumentError("clabels cannot contain empty labels."))
    allunique(clabels) || throw(ArgumentError("clabels must be unique."))

    old = labels(obj)
    obj.header.recording[:label] = copy(clabels)

    # rename locs in one pass (avoids clashes when labels are permuted)
    if nrow(obj.locs) > 0
        mapping = Dict(zip(old, clabels))
        obj.locs[!, :label] = [get(mapping, l, l) for l in obj.locs[!, :label]]
    end
    # markers refer to channels by label (renamed in one pass, like the locations)
    _markers_relabel!(obj.markers, old, clabels)

    return nothing
end

"""
    add_channel(obj; <keyword arguments>)

Return a copy of `obj` with new channel(s) added: after the last channel or at a given position.

If `obj.data` is empty the object is initialized with the provided data (time axes are created from the sampling rate); otherwise the new channels must have the same epoch length and number of epochs.

All per-channel header fields are extended with defaults: no filter for the low-pass, high-pass and notch frequencies (Nyquist frequency, 0 Hz, none), `""` for transducers and coil type, `1.0` for gain, a zero row for MEG sensor geometry (`:coil_loc`) and `0` for its coil code (`:coil_id`), `false` for SSP channel mask, `0` for MEP stimulation intensity. New MEG channels of type `"mag"`/`"grad"` are added to the magnetometer/gradiometer lists. NIRS channels cannot be added (they are described by optode pairs); other channels (e.g. EEG, auxiliary) can be added to NIRS objects.

Channels of another object are added with `add_channel(obj1, obj2)`, channels calculated from the channels of the object (e.g. bipolar EOG) with `add_channel(obj, equations)`.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `data::Array{<:Number, 3}`: channel data, shape (ch_n, epoch_len, epoch_n)
- `label::Union{String, Vector{String}}`: channel label(s)
- `type::Union{String, Vector{String}}`: channel type(s)
- `unit::Union{String, Vector{String}}`: channel unit(s)
- `pos::Union{Nothing, Int64}=nothing`: position of the (first) new channel, `1`: before the first channel; `nothing`: after the last channel

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# See also

`edit()`, `delete_channel()`, `reorder_channels()`

# Examples

```julia
s = randn(1, epoch_len(eeg), nepochs(eeg))
eeg = add_channel(eeg; data = s, label = "X1", type = "eeg", unit = "μV")
eeg = add_channel(eeg; data = s, label = "X2", type = "eeg", unit = "μV", pos = 1)
```
"""
function add_channel(
    obj::NA.NEURO;
    data::Array{<:Number, 3},
    label::Union{String, Vector{String}},
    type::Union{String, Vector{String}},
    unit::Union{String, Vector{String}},
    pos::Union{Nothing, Int64} = nothing,
)::NA.NEURO
    obj_new = deepcopy(obj)
    add_channel!(obj_new; data, label, type, unit, pos)

    return obj_new
end

"""
    add_channel!(obj; <keyword arguments>)

Add new channel(s) in-place: after the last channel or at a given position.

If `obj.data` is empty the object is initialized with the provided data (time axes are created from the sampling rate); otherwise the new channels must have the same epoch length and number of epochs.

All per-channel header fields are extended with defaults: no filter for the low-pass, high-pass and notch frequencies (Nyquist frequency, 0 Hz, none), `""` for transducers and coil type, `1.0` for gain, a zero row for MEG sensor geometry (`:coil_loc`) and `0` for its coil code (`:coil_id`), `false` for SSP channel mask, `0` for MEP stimulation intensity. New MEG channels of type `"mag"`/`"grad"` are added to the magnetometer/gradiometer lists. NIRS channels cannot be added (they are described by optode pairs); other channels (e.g. EEG, auxiliary) can be added to NIRS objects.

Channels of another object are added with `add_channel(obj1, obj2)`, channels calculated from the channels of the object (e.g. bipolar EOG) with `add_channel(obj, equations)`.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `data::Array{<:Number, 3}`: channel data, shape (ch_n, epoch_len, epoch_n)
- `label::Union{String, Vector{String}}`: channel label(s)
- `type::Union{String, Vector{String}}`: channel type(s)
- `unit::Union{String, Vector{String}}`: channel unit(s)
- `pos::Union{Nothing, Int64}=nothing`: position of the (first) new channel, `1`: before the first channel; `nothing`: after the last channel

# Returns

- `Nothing`

# See also

`edit()`, `delete_channel()`, `reorder_channels()`

# Examples

```julia
s = randn(1, epoch_len(eeg), nepochs(eeg))
add_channel!(eeg; data = s, label = "X1", type = "eeg", unit = "μV")
add_channel!(eeg; data = s, label = "X2", type = "eeg", unit = "μV", pos = 1)
```
"""
function add_channel!(
    obj::NA.NEURO;
    data::Array{<:Number, 3},
    label::Union{String, Vector{String}},
    type::Union{String, Vector{String}},
    unit::Union{String, Vector{String}},
    pos::Union{Nothing, Int64} = nothing,
)::Nothing
    ch_n = length(obj.data) > 0 ? nchannels(obj) : 0
    isnothing(pos) || _in(pos, (1, ch_n + 1), "pos")

    _add_channel!(obj; data = data, label = label, type = type, unit = unit)
    _move_new_channels!(obj, ch_n, pos)

    h = (; label = label isa String ? [label] : label,
        type = lowercase.(type isa String ? [type] : type),
        unit = unit isa String ? [unit] : unit)
    isnothing(pos) || (h = (; h..., pos))
    _history!(obj, "add_channel", (; h..., data))

    return nothing
end

"""
    add_channel(obj, equations; <keyword arguments>)

Return a copy of `obj` with channels calculated from its channels added, e.g. bipolar EOG, average of a region or linked-ears reference of single channels.

Each equation is a pair: label of the new channel => formula, e.g. `"HEOG" => "EOG1 - EOG2"`. All standard Julia operators and mathematical functions are available; the channel labels are written as in the object (case-sensitive). The equations are calculated in the given order: a formula can also use the new channels of the previous equations. The equations are recorded in the history of the object.

The formulas are evaluated sample by sample: each channel label stands for the value of that channel at a given sample. Functions of the whole signal (e.g. `mean`, `std`) therefore act on single samples, not on channels or time; e.g. the average of four channels must be written as `(C3 + C4 + Fz + Pz) / 4`, not `mean(C3 + C4 + Fz + Pz)` (which equals the sum).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `equations::Union{Pair{String, String}, Vector{Pair{String, String}}}`: equation(s): label of the new channel => formula
- `type::Union{Nothing, String, Vector{String}}=nothing`: type of the new channels, one for all or one per equation; `nothing`: type of the channels used in the formula (not counting reference channels, `"ref"`), which must be the same
- `unit::Union{Nothing, String, Vector{String}}=nothing`: unit of the new channels, one for all or one per equation; `nothing`: unit of the channels used in the formula, which must be the same, or `""` (none) if the result is in another unit (e.g. power, ratio); must be given if the formula converts the unit (e.g. `"Cz / 1000"`)
- `pos::Union{Nothing, Int64}=nothing`: position of the first new channel, `1`: before the first channel; `nothing`: after the last channel

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# Notes

A new channel is marked as bad if any of the channels used in its formula is bad. Its filter frequencies are the lower low-pass and the higher high-pass frequency and all notch frequencies of these channels. New channels have no locations.

New channels of the type `"eeg"` are selected by `ch = "eeg"`, together with the recorded channels, e.g. by the average reference or ICA; use another type (e.g. `type = "other"`) to prevent it.

To keep only the new channels, use `keep_channel()`; to get the signals as an array, use `extract_channel()`.

# See also

`reference()` (bipolar montages), `apply()`, `edit()`, `keep_channel()`, `delete_channel()`

# Examples

```julia
eeg = add_channel(eeg, "HEOG" => "EOG1 - EOG2")
eeg = add_channel(
    eeg,
    ["HEOG" => "EOG1 - EOG2", "VEOG" => "Fp1 - EOG1"];
    type = "eog",
)
# the second formula uses the channel of the first one
eeg = add_channel(eeg, ["LE" => "(A1 + A2) / 2", "Cz-LE" => "Cz - LE"]; type = ["ref", "eeg"])
```
"""
function add_channel(
    obj::NA.NEURO,
    equations::Union{Pair{String, String}, Vector{Pair{String, String}}};
    type::Union{Nothing, String, Vector{String}} = nothing,
    unit::Union{Nothing, String, Vector{String}} = nothing,
    pos::Union{Nothing, Int64} = nothing,
)::NA.NEURO
    obj_new = deepcopy(obj)
    add_channel!(obj_new, equations; type, unit, pos)

    return obj_new
end

"""
    add_channel!(obj, equations; <keyword arguments>)

Add channels calculated from the channels of the object in-place, e.g. bipolar EOG, average of a region or linked-ears reference of single channels.

Each equation is a pair: label of the new channel => formula, e.g. `"HEOG" => "EOG1 - EOG2"`. All standard Julia operators and mathematical functions are available; the channel labels are written as in the object (case-sensitive). The equations are calculated in the given order: a formula can also use the new channels of the previous equations. The equations are recorded in the history of the object.

The formulas are evaluated sample by sample: each channel label stands for the value of that channel at a given sample. Functions of the whole signal (e.g. `mean`, `std`) therefore act on single samples, not on channels or time; e.g. the average of four channels must be written as `(C3 + C4 + Fz + Pz) / 4`, not `mean(C3 + C4 + Fz + Pz)` (which equals the sum).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `equations::Union{Pair{String, String}, Vector{Pair{String, String}}}`: equation(s): label of the new channel => formula
- `type::Union{Nothing, String, Vector{String}}=nothing`: type of the new channels, one for all or one per equation; `nothing`: type of the channels used in the formula (not counting reference channels, `"ref"`), which must be the same
- `unit::Union{Nothing, String, Vector{String}}=nothing`: unit of the new channels, one for all or one per equation; `nothing`: unit of the channels used in the formula, which must be the same, or `""` (none) if the result is in another unit (e.g. power, ratio); must be given if the formula converts the unit (e.g. `"Cz / 1000"`)
- `pos::Union{Nothing, Int64}=nothing`: position of the first new channel, `1`: before the first channel; `nothing`: after the last channel

# Returns

- `Nothing`

# Notes

A new channel is marked as bad if any of the channels used in its formula is bad. Its filter frequencies are the lower low-pass and the higher high-pass frequency and all notch frequencies of these channels. New channels have no locations.

New channels of the type `"eeg"` are selected by `ch = "eeg"`, together with the recorded channels, e.g. by the average reference or ICA; use another type (e.g. `type = "other"`) to prevent it.

To keep only the new channels, use `keep_channel()`; to get the signals as an array, use `extract_channel()`.

# See also

`reference()` (bipolar montages), `apply()`, `edit()`, `keep_channel()`, `delete_channel()`

# Examples

```julia
add_channel!(eeg, "HEOG" => "EOG1 - EOG2")
add_channel!(
    eeg,
    ["HEOG" => "EOG1 - EOG2", "VEOG" => "Fp1 - EOG1"];
    type = "eog",
)
# the second formula uses the channel of the first one
add_channel!(eeg, ["LE" => "(A1 + A2) / 2", "Cz-LE" => "Cz - LE"]; type = ["ref", "eeg"])
```
"""
function add_channel!(
    obj::NA.NEURO,
    equations::Union{Pair{String, String}, Vector{Pair{String, String}}};
    type::Union{Nothing, String, Vector{String}} = nothing,
    unit::Union{Nothing, String, Vector{String}} = nothing,
    pos::Union{Nothing, Int64} = nothing,
)::Nothing
    eqs = equations isa Pair ? [equations] : equations
    n = length(eqs)
    ch_n = nchannels(obj)

    # validate before anything is calculated
    n > 0 || throw(ArgumentError("At least one equation must be given."))
    isnothing(pos) || _in(pos, (1, ch_n + 1), "pos")
    for (name, v) in (("type", type), ("unit", unit))
        v isa Vector && length(v) != n &&
            throw(ArgumentError("Length of $name must be $n (number of equations)."))
    end
    lbl = first.(eqs)
    any(isempty, lbl) && throw(ArgumentError("Labels cannot be empty."))
    allunique(lbl) || throw(ArgumentError("New labels must be unique."))
    dup = intersect(lbl, labels(obj))
    isempty(dup) || throw(ArgumentError("Channel(s) $dup already exist."))

    rec = obj.header.recording
    _rec_filters!(rec)
    # labels and header fields of the channels of the object and of the new channels
    clabels = copy(labels(obj))
    types = copy(rec[:channel_type])
    units = copy(rec[:unit])
    bad = Vector{Bool}(rec[:bad_channel])
    lp = copy(rec[:lowpass])
    hp = copy(rec[:highpass])
    notch = copy(rec[:notch])

    s = zeros(n, epoch_len(obj), nepochs(obj))
    for (k, (l, f)) in enumerate(eqs)
        f_func, idx = _formula_parse(clabels, f)
        isempty(idx) &&
            throw(ArgumentError("No channels in the formula of \"$l\": \"$f\"."))

        t = type isa Vector ? type[k] : type
        isnothing(t) || (t = lowercase(t))
        if isnothing(t)
            ts = unique(types[idx])
            length(ts) > 1 && (ts = Base.filter(!=("ref"), ts))
            length(ts) == 1 || throw(
                ArgumentError(
                    "Channels of the formula of \"$l\" are of different types ($(join(ts, ", "))): type must be given.",
                ),
            )
            t = ts[1]
        end
        u = unit isa Vector ? unit[k] : unit
        if isnothing(u)
            us = unique(units[idx])
            length(us) == 1 || throw(
                ArgumentError(
                    "Channels of the formula of \"$l\" have different units ($(join(repr.(us), ", "))): unit must be given.",
                ),
            )
            u = _formula_keeps_unit(f_func, length(idx)) ? us[1] : ""
        end

        _formula_eval!(
            @view(s[k, :, :]),
            f_func,
            (i, ep) ->
                idx[i] <= ch_n ? @view(obj.data[idx[i], :, ep]) :
                @view(s[idx[i] - ch_n, :, ep]),
            length(idx),
        )

        push!(clabels, l)
        push!(types, t)
        push!(units, u)
        push!(bad, any(bad[idx]))
        push!(lp, minimum(lp[idx]))
        push!(hp, maximum(hp[idx]))
        push!(notch, sort(unique(reduce(vcat, notch[idx]))))
    end

    new = (ch_n + 1):(ch_n + n)
    _add_channel!(obj; data = s, label = lbl, type = types[new], unit = units[new])
    rec[:bad_channel][new] = bad[new]
    rec[:lowpass][new] = lp[new]
    rec[:highpass][new] = hp[new]
    rec[:notch][new] = notch[new]
    _move_new_channels!(obj, ch_n, pos)

    kw = (; (k => v for (k, v) in pairs((; type, unit, pos)) if !isnothing(v))...)
    return _history!(obj, "add_channel", kw; args = (eqs,))
end

# compile the formula `f` into a function of the channels it uses; returns the function and the
# numbers of these channels (in the order of the arguments)
function _formula_parse(clabels::Vector{String}, f::String)::Tuple{Function, Vector{Int64}}
    # a label matches only as a whole token, not inside another label or a function name
    # (e.g. "Fp1" does not match in "Fp10", a channel "E" does not match in "mean")
    token(l) = Regex("(?<![A-Za-z0-9_])\\Q" * l * "\\E(?![A-Za-z0-9_])")

    # replace channel labels with numbered variable names, e.g. "Fp1 + Fp2" → "_x1 + _x2";
    # longer labels first, so that a shorter label can never match part of a longer one
    idx = Int64[]
    f_var = f
    for i in sort(eachindex(clabels); by = i -> length(clabels[i]), rev = true)
        occursin(token(clabels[i]), f_var) || continue
        push!(idx, i)
        f_var = replace(f_var, token(clabels[i]) => "_x$(length(idx))")
    end

    # parse and compile the formula once (a local function: no global state shared between
    # concurrent calls)
    arg_list = Base.join(["_x$k" for k in eachindex(idx)], ", ")
    f_func = try
        eval(Meta.parse("($arg_list) -> @. $f_var"))
    catch
        nothing
    end
    f_func isa Function || throw(
        ArgumentError("Formula is incorrect, check channel labels and operators: \"$f\"."),
    )

    return f_func, idx
end

# evaluate the compiled formula of `n` channels for every epoch; `sig(k, ep)`: signal of its k-th
# channel, `out`: samples × epochs
function _formula_eval!(
    out::AbstractMatrix,
    f_func::Function,
    sig::Function,
    n::Int64,
)::Nothing
    # first epoch: formula errors (e.g. unknown channel labels, which are parsed as undefined
    # variables) are reported as an ArgumentError
    args = ntuple(k -> sig(k, 1), n)
    try
        out[:, 1] .= Base.invokelatest(f_func, args...)
    catch err
        throw(
            ArgumentError(
                "Formula cannot be evaluated, check channel labels and operators: " *
                sprint(showerror, err),
            ),
        )
    end

    # @view avoids copying channel slices; ntuple builds the argument list
    Threads.@threads for ep_idx = 2:size(out, 2)
        local args = ntuple(k -> sig(k, ep_idx), n)
        out[:, ep_idx] .= Base.invokelatest(f_func, args...)
    end

    return nothing
end

# true if the result of the compiled formula of `n` channels is in the unit of the channels: twice
# as large signals give a result twice as large (e.g. differences, averages, rectified signal, but
# not power or ratios)
function _formula_keeps_unit(f_func::Function, n::Int64)::Bool
    n == 0 && return false
    x = [[1.3 + k, 0.7 / k, 0.4 * k - 2.1] for k = 1:n]
    return try
        y1 = Base.invokelatest(f_func, x...)
        y2 = Base.invokelatest(f_func, [2 .* v for v in x]...)
        isapprox(y2, 2 .* y1)
    catch
        false
    end
end

# move the channels added after the channel number `ch_n` to the position `pos` (all per-channel
# fields follow the channels)
function _move_new_channels!(
    obj::NA.NEURO,
    ch_n::Int64,
    pos::Union{Nothing, Int64},
)::Nothing
    !isnothing(pos) && pos <= ch_n &&
        _select_channels!(
            obj, vcat(1:(pos - 1), (ch_n + 1):nchannels(obj), pos:ch_n),
        )
    return nothing
end

# core of add_channel!(): data and header fields of the new channels (no history);
# `nirs_opt = true`: NIRS optical channels may be added (their optode description is set by
# the caller)
function _add_channel!(
    obj::NA.NEURO;
    data::Array{<:Number, 3},
    label::Union{String, Vector{String}},
    type::Union{String, Vector{String}},
    unit::Union{String, Vector{String}},
    nirs_opt::Bool = false,
)::Nothing
    ch_n = size(data, 1)
    ch_n > 0 || throw(ArgumentError("data must contain at least one channel."))

    # normalize to vectors for uniform handling below
    label_v = label isa String ? [label] : copy(label)
    type_v = lowercase.(type isa String ? [type] : type)
    unit_v = unit isa String ? [unit] : copy(unit)

    rec = obj.header.recording
    dt = rec[:data_type]
    # objects with NIRS channels: NIRS channels are described by optode pairs, other channels
    # (e.g. EEG, auxiliary) can be added
    !nirs_opt && (dt == "nirs" || _nirs_n_opt(rec) > 0) &&
        any(t -> startswith(t, "nirs") && t != "nirs_aux", type_v) &&
        throw(ArgumentError("NIRS channels must be added using optode functions."))

    # validate
    has_data = length(obj.data) > 0
    if has_data
        epoch_len(obj) == size(data, 2) || throw(
            ArgumentError(
                "Epoch length mismatch: new data has $(size(data, 2)), object has $(epoch_len(obj)).",
            ),
        )
        nepochs(obj) == size(data, 3) || throw(
            ArgumentError(
                "Epoch count mismatch: new data has $(size(data, 3)), object has $(nepochs(obj)).",
            ),
        )
    end
    for (name, v) in (("labels", label_v), ("types", type_v), ("units", unit_v))
        length(v) == ch_n || throw(
            ArgumentError(
                "Number of $name ($(length(v))) must equal number of new channels ($ch_n).",
            ),
        )
    end
    any(isempty, label_v) && throw(ArgumentError("Labels cannot be empty."))
    allunique(label_v) || throw(ArgumentError("New labels must be unique."))
    old_labels = has_data ? labels(obj) : String[]
    dup = intersect(label_v, old_labels)
    isempty(dup) || throw(ArgumentError("Channel(s) $dup already exist."))
    for t in type_v
        t in string.(_CHANNEL_TYPES) || throw(ArgumentError("Unknown channel type \"$t\"."))
    end

    r = obj.header.recording
    n_old = has_data ? nchannels(obj) : 0

    obj.data = has_data ? cat(obj.data, data; dims = 1) : Array{Float64}(data)
    r[:label] = vcat(old_labels, label_v)
    r[:channel_type] = vcat(has_data ? r[:channel_type] : String[], type_v)
    r[:unit] = vcat(has_data ? r[:unit] : String[], unit_v)
    _vext(field, default) = vcat(
        (has_data && haskey(r, field) && length(r[field]) == n_old) ? r[field] :
        typeof(default)[],
        fill(default, ch_n),
    )
    r[:bad_channel] = _vext(:bad_channel, false)
    # low-pass and high-pass frequency: no filter
    r[:lowpass] = _vext(:lowpass, Float64(r[:sampling_rate]) / 2)
    r[:highpass] = _vext(:highpass, 0.0)
    # notch frequencies: none (one vector per channel, not shared)
    r[:notch] = vcat(
        (has_data && haskey(r, :notch)) ? r[:notch] : Vector{Float64}[],
        [Float64[] for _ = 1:ch_n],
    )

    # per-channel fields present in the header (of any modality): default values for the
    # new channels
    for (f, d) in _REC_CH_FIELDS
        _rec_has_ch_field(r, f, n_old) && (r[f] = vcat(r[f], fill(d, ch_n)))
    end
    _rec_has_ch_field(r, :coil_loc, n_old) &&
        (r[:coil_loc] = vcat(r[:coil_loc], zeros(ch_n, 12)))
    # fields needed by the new channel types (e.g. :gain of EEG channels appended to a NIRS
    # object) and, for an empty object, by its data type
    need = unique(vcat(_rec_fields_for_type.(type_v)...))
    if !has_data
        dt in _EEG_LIKE_DATA && append!(need, [:transducers, :gain, :impedance])
        dt in _MEG_LIKE_DATA && append!(need, [:coil_type, :ssp_channels])
    end
    for f in unique(need)
        _rec_ensure_ch_field!(r, f, n_old + ch_n)
    end
    for t in unique(type_v), (k, v) in _rec_scalar_defaults(t)
        haskey(r, k) || (r[k] = deepcopy(v))
    end
    # MEG sensor index lists
    if any(in(("mag", "grad")), type_v) || haskey(r, :magnetometers)
        for field in (:magnetometers, :gradiometers)
            has_data && haskey(r, field) || (r[field] = Int64[])
        end
        for (i, t) in enumerate(type_v)
            t == "mag" && push!(r[:magnetometers], n_old + i)
            t == "grad" && push!(r[:gradiometers], n_old + i)
        end
    end

    r[:channel_order] = _sort_channels(r[:channel_type])

    # time axes for a previously empty object
    if !has_data
        fs = r[:sampling_rate]
        fs > 0 ||
            throw(ArgumentError("Sampling rate must be set to initialize an empty object."))
        n_s = size(data, 2)
        n_e = size(data, 3)
        obj.time_pts = _time_axis(n_s * n_e, fs)
        obj.epoch_time = _time_axis(n_s, fs)
    end

    return nothing
end

"""
    add_channel(obj1, obj2; <keyword arguments>)

Return a copy of `obj1` with channels of `obj2` added, e.g. EEG with auxiliary, EOG or ECG channels recorded separately, or EEG recorded simultaneously with NIRS.

The objects must have the same sampling rate, epoch length and number of epochs (the signals must be synchronized). The objects may contain channels of different types (e.g. EEG and NIRS): the header fields of all channel types are merged:

- per-channel fields: types, units, low-pass, high-pass and notch frequencies, bad channel flags, gain, transducers and impedance (EEG-like channels), coil type, geometry and code (MEG), stimulation intensity (MEP); fields missing in `obj1` are added (with default values for its channels)
- recording fields missing in `obj1` (e.g. line frequency, reference, NIRS wavelengths and optode labels, MEG device-to-head transform); if both objects have different values, those of `obj1` are kept (with a warning)
- NIRS optical channels (described by optode pairs) of `obj2`, with the other wavelengths of their optode pairs: placed before the channels of `obj1` (optical channels are the first channels), with their optode description; `obj1` must not contain optical channels
- channel locations

Markers and SSP projectors of `obj2` are not copied.

# Arguments

- `obj1::NeuroAnalyzer.NEURO`: object the channels are added to
- `obj2::NeuroAnalyzer.NEURO`: object the channels are taken from
- `ch::Union{String, Vector{String}, Regex}="all"`: channel name(s) of `obj2`

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# Notes

The channel labels of `obj2` must not exist in `obj1` (rename them with `edit()`). The data type of `obj1` is kept; functions for a channel type (e.g. referencing of EEG channels, NIRS processing) use the channels of that type.

# See also

`edit()`, `delete_channel()`, `reorder_channels()`

# Examples

```julia
eeg = add_channel(eeg, aux; ch = ["EOG", "ECG"])
```
"""
function add_channel(
    obj1::NA.NEURO,
    obj2::NA.NEURO;
    ch::Union{String, Vector{String}, Regex} = "all",
)::NA.NEURO
    obj_new = deepcopy(obj1)
    add_channel!(obj_new, obj2; ch = ch)

    return obj_new
end

"""
    add_channel!(obj1, obj2; <keyword arguments>)

Add channels of `obj2` to `obj1` in-place, e.g. EEG with auxiliary, EOG or ECG channels recorded separately, or EEG recorded simultaneously with NIRS.

The objects must have the same sampling rate, epoch length and number of epochs (the signals must be synchronized). The objects may contain channels of different types (e.g. EEG and NIRS): the header fields of all channel types are merged:

- per-channel fields: types, units, low-pass, high-pass and notch frequencies, bad channel flags, gain, transducers and impedance (EEG-like channels), coil type, geometry and code (MEG), stimulation intensity (MEP); fields missing in `obj1` are added (with default values for its channels)
- recording fields missing in `obj1` (e.g. line frequency, reference, NIRS wavelengths and optode labels, MEG device-to-head transform); if both objects have different values, those of `obj1` are kept (with a warning)
- NIRS optical channels (described by optode pairs) of `obj2`, with the other wavelengths of their optode pairs: placed before the channels of `obj1` (optical channels are the first channels), with their optode description; `obj1` must not contain optical channels
- channel locations

Markers and SSP projectors of `obj2` are not copied.

# Arguments

- `obj1::NeuroAnalyzer.NEURO`: object the channels are added to; modified in-place
- `obj2::NeuroAnalyzer.NEURO`: object the channels are taken from
- `ch::Union{String, Vector{String}, Regex}="all"`: channel name(s) of `obj2`

# Returns

- `Nothing`

# Notes

The channel labels of `obj2` must not exist in `obj1` (rename them with `edit()`). The data type of `obj1` is kept; functions for a channel type (e.g. referencing of EEG channels, NIRS processing) use the channels of that type.

# See also

`edit()`, `delete_channel()`, `reorder_channels()`

# Examples

```julia
add_channel!(eeg, aux; ch = ["EOG", "ECG"])
```
"""
function add_channel!(
    obj1::NA.NEURO,
    obj2::NA.NEURO;
    ch::Union{String, Vector{String}, Regex} = "all",
)::Nothing
    # validate
    sr(obj1) == sr(obj2) || throw(
        ArgumentError(
            "Sampling rates differ ($(sr(obj1)) and $(sr(obj2)) Hz); resample one of the objects first.",
        ),
    )
    epoch_len(obj1) == epoch_len(obj2) && nepochs(obj1) == nepochs(obj2) || throw(
        ArgumentError(
            "Signal lengths differ: $(epoch_len(obj1)) × $(nepochs(obj1)) and $(epoch_len(obj2)) × $(nepochs(obj2)) samples × epochs.",
        ),
    )
    idx = get_channel(obj2; ch = ch)
    idx = idx isa Integer ? [Int64(idx)] : Vector{Int64}(idx)
    isempty(idx) && throw(ArgumentError("No channels selected."))

    r2 = obj2.header.recording
    _rec_filters!(r2)
    lbl = labels(obj2)[idx]
    n_old = nchannels(obj1)
    n0 = length(obj1.history)
    r1 = obj1.header.recording

    # NIRS optical channels of obj2 (described by optode pairs): added before the channels of
    # obj1 (optical channels are the first channels), with their optode description
    n_opt2 = _nirs_n_opt(r2)
    opt = Base.filter(<=(n_opt2), idx)
    if !isempty(opt)
        _nirs_n_opt(r1) == 0 || throw(
            ArgumentError(
                "OBJ1 already contains NIRS optical channels; NIRS channels are merged with optode functions.",
            ),
        )
        # (the other wavelengths of the same optode pairs are needed by od2conc())
        opt2 = _nirs_pair_wl(obj2, opt; msg = "Also adding")
        if length(opt2) > length(opt)
            idx = sort(unique(vcat(idx, opt2)))
            lbl = labels(obj2)[idx]
            opt = Base.filter(<=(n_opt2), idx)
        end
        idx = vcat(opt, setdiff(idx, opt))
        lbl = labels(obj2)[idx]
    end

    # recording-level fields of obj2 missing (or empty) in obj1, before the channels are
    # added (which adds default values of some of them)
    miss1 = Set(k for k in keys(r2) if !haskey(r1, k) || _rec_empty(r1[k]))

    _add_channel!(
        obj1;
        data = obj2.data[idx, :, :],
        label = lbl,
        type = r2[:channel_type][idx],
        unit = r2[:unit][idx],
        nirs_opt = !isempty(opt),
    )

    # per-channel header fields of obj2: copied (fields missing in obj1 are added, with
    # default values for its channels)
    new = (n_old + 1):(n_old + length(idx))
    ch_n = nchannels(obj1)
    for f in (:lowpass, :highpass, :bad_channel)
        r1[f][new] = r2[f][idx]
    end
    r1[:notch][new] = [copy(n) for n in r2[:notch][idx]]
    for f in keys(_REC_CH_FIELDS)
        _rec_has_ch_field(r2, f, nchannels(obj2)) || continue
        _rec_ensure_ch_field!(r1, f, ch_n)
        r1[f][new] = r2[f][idx]
    end
    if _rec_has_ch_field(r2, :coil_loc, nchannels(obj2))
        _rec_has_ch_field(r1, :coil_loc, ch_n) || (r1[:coil_loc] = zeros(ch_n, 12))
        r1[:coil_loc][new, :] = r2[:coil_loc][idx, :]
    end
    # SSP projectors of obj2 are not copied (their vectors refer to the channels of obj2)
    if haskey(r1, :ssp_channels) && any(r1[:ssp_channels][new])
        r1[:ssp_channels][new] .= false
        _warn("SSP projectors of OBJ2 are not copied.")
    end

    # recording-level fields of obj2 missing in obj1 (e.g. line frequency, reference, NIRS
    # wavelengths and optode labels, MEG device-to-head transform); differences are reported
    skip = Set([
        :label, :channel_type, :unit, :bad_channel, :lowpass, :highpass, :notch,
        :channel_order, :coil_loc, :magnetometers, :gradiometers, :ssp_data,
        :ssp_labels,
        :wavelength_index, :optode_pairs, :data_type, :file_name,
        :file_type, :sampling_rate, keys(_REC_CH_FIELDS)...,
    ])
    differ = Symbol[]
    for (k, v) in r2
        k in skip && continue
        if k in miss1
            r1[k] = deepcopy(v)
        elseif !_rec_empty(v) && !isequal(r1[k], v) &&
               k in (:line_frequency, :reference, :wavelengths, :coord_system, :length_unit)
            push!(differ, k)
        end
    end
    isempty(differ) || _warn(
        "Header fields differ, the values of OBJ1 are kept: $(join(string.(differ), ", ")).",
    )

    # NIRS optical channels: moved to the front, optode description of obj2
    if !isempty(opt)
        n_o = length(opt)
        _select_channels!(obj1, vcat(new[1:n_o], 1:n_old, new[(n_o + 1):end]))
        r1[:wavelengths] = copy(r2[:wavelengths])
        r1[:wavelength_index] = r2[:wavelength_index][opt]
        r1[:optode_pairs] = r2[:optode_pairs][opt, :]
        for f in (:src_labels, :det_labels, :optode_labels)
            haskey(r2, f) && (r1[f] = copy(r2[f]))
        end
        _info("NIRS optical channels of OBJ2 are placed before the channels of OBJ1.")
    end

    # locations of the added channels (NIRS optical channels: of their optodes)
    if DataFrames.nrow(obj2.locs) > 0
        ll =
            isempty(opt) ? lbl :
            vcat(lbl, get(r2, :optode_labels, String[]), get(r2, :src_labels, String[]),
                get(r2, :det_labels, String[]))
        l2 = obj2.locs[in(ll).(obj2.locs[!, :label]), :]
        l2 = l2[.!in(obj1.locs[!, :label]).(l2[!, :label]), :]
        if DataFrames.nrow(l2) > 0
            obj1.locs =
                DataFrames.nrow(obj1.locs) == 0 ? copy(l2) :
                vcat(obj1.locs, l2; cols = :union)
        end
    end

    _history!(obj1, "add_channel", (; ch = lbl); args = (obj2,), from = n0)

    return nothing
end
