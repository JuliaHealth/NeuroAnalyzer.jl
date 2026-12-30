export import_curry

# Compumedics Neuroscan Curry recordings: Curry 7 (.dat + .dap + .rs3) and Curry 8/9 (.cdt +
# .cdt.dpa or .cdt.dpo), events in .cef / .ceo, positions of the head in .hpi

"""
    import_curry(file_name; <keyword arguments>)

Load a Compumedics Neuroscan Curry recording and return a `NeuroAnalyzer.NEURO` object.

A recording is a set of files with the same name:

|           | signal | parameters               | channels                 | events (optional)        | head position (MEG, optional) |
| --------- | ------ | ------------------------ | ------------------------ | ------------------------ | ----------------------------- |
| Curry 7   | `.dat` | `.dap`                   | `.rs3`                   | `.cef`, `.ceo`           | `.hpi`                        |
| Curry 8/9 | `.cdt` | `.cdt.dpa` or `.cdt.dpo` | `.cdt.dpa` or `.cdt.dpo` | `.cdt.cef`, `.cdt.ceo`   | `.cdt.hpi`                    |

- signals: 32-bit floating point, text (ASCII) or the compressed format of Curry
- channels: EEG (EEG groups), MEG (magnetometers: type `mag`; axial gradiometers: type `grad`, in fT as in the file; planar gradiometers: type `grad`) and other channels; channels listed in the file, but not stored in the signal (e.g. the reference), are skipped
- sensor positions: mm; x towards the right ear, y towards the nose, z up (Curry uses the opposite x and y directions). EEG electrodes are in the coordinates of the head; MEG sensors are moved from the coordinates of the MEG device to the coordinates of the head if the position of the head is known (see below), otherwise they stay in the coordinates of the device
- MEG geometry (as in `import_fiff()`, used by `export_fiff()`): positions and orientations of the sensors in the coordinates of the device (`obj.header.recording[:coil_loc]`, in m; the coil normals of the file), FIFF coil types (`:coil_id`: point magnetometer or Compumedics gradiometer with the baseline of 50 mm) and the device → head transform (`:dev_head_t`); not stored for planar gradiometers
- position of the head: the first measurement of the HPI coils (`.hpi`) is fitted to the digitized coils; a warning is shown if a coil is more than 5 mm away from its digitized position. Use `import_hpi()` for the other measurements, `import_landmarks()` for the landmarks and `import_dig()` for all digitized points
- impedances of the electrodes (kΩ): the most recent known measurement of each electrode, in `obj.header.recording[:impedance]`
- events: markers of type `stim`, the event code is the value of the marker; the length of the marker is the time from the event to its end, the comments of the events (if any) are in the extra column `label`
- epoched files: each trial is an epoch, its label is the condition of the epoch and the epoch time is relative to the trigger; the trial information (`accept`, `correct`, `response`, `response_time`) is added to the epochs table, if it is not empty (epochs are not rejected). Event times refer to the stored (concatenated) epochs
- averaged files: one category is imported (`category`) as an object of data type `erp` (EEG) or `erf` (MEG), with the average as its only epoch; the number of averaged epochs is stored in the header notes

Sampling rates that are not integers are converted (see `import_recording()`).

# Arguments

- `file_name::String`: name of the signal file (`.dat`, `.cdt`) or of any other file of the recording
- `category::Union{Nothing, String, Int64}=nothing`: category (trial label) of epoched and averaged files to import, its name or number (in the order of the first occurrence); `nothing`: all epochs, or the first category of an averaged file
- `detect_type::Bool=true`: infer the types of non-MEG channels from their labels (e.g. `VEO` → `eog`); `false`: `eeg` or `other`, as in the file
- `clean_labels::Bool=true`: normalize the labels of the channels (see `import_recording()`)
- `line_frequency::Real=50`: power line frequency in Hz (50 or 60; not stored in the file), saved in the header (`obj.header.recording[:line_frequency]`)

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`import_recording()`
"""
function import_curry(
    file_name::String;
    category::Union{Nothing, String, Int64} = nothing,
    detect_type::Bool = true,
    clean_labels::Bool = true,
    line_frequency::Real = 50,
)::NA.NEURO
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    line_frequency > 0 || throw(ArgumentError("line_frequency must be > 0."))
    f = _curry_files(file_name)
    isnothing(f) && throw(
        ArgumentError(
            "$file_name is not a Curry recording, or a part of it is missing (Curry 7: .dat, .dap, .rs3; Curry 8: .cdt, .cdt.dpa).",
        ),
    )

    par = _curry_sections(f.par)
    p = _curry_parameters(f.par, par)
    ch = _curry_channels(par, f.par == f.lab ? par : _curry_sections(f.lab), p.ch_n)
    data = _curry_read(f.sig, p)
    ch_n, n, ep_n = size(data)

    # channel labels, types and units
    clabels = [c.label for c in ch]
    ch_type = _curry_channel_types(ch, detect_type)
    is_meg = [c.group === :meg for c in ch]
    data_type = any(is_meg) ? "meg" : "eeg"
    reference = _detect_montage(clabels, ch_type, "eeg")
    clean_labels && (clabels = _clean_labels(clabels))
    units, gain = _resolve_units([c.unit for c in ch], ch_type)
    for i in findall(is_meg)
        haskey(_CURRY_MEG_UNITS, units[i]) || continue
        gain[i] = _CURRY_MEG_UNITS[units[i]]
        units[i] = "fT"
    end
    data .*= gain

    # epochs: labels, information
    trials = _curry_trials(par, p.ep_n)
    is_ep = p.ep_n > 1 || !isnothing(trials.info)
    cond = trials.label[1:ep_n]
    info = isnothing(trials.info) ? nothing : trials.info[1:ep_n, :]
    averaged = !isnothing(info) && all(>(1), info[:, 1])
    sel = collect(1:ep_n)
    if !is_ep
        isnothing(category) ||
            throw(
                ArgumentError(
                    "$file_name is not an epoched or averaged file (no categories).",
                ),
            )
    else
        cats = unique(cond)
        if averaged && isnothing(category)
            category = 1
            length(cats) > 1 && _info(
                "Averaged file with $(length(cats)) categories: $(Base.join(cats, ", ")); importing \"$(cats[1])\" (use `category` to choose another one)",
            )
        end
        isnothing(category) || (sel = _egi_category(file_name, cond, cats, category))
        sel == axes(data, 3) || (data = data[:, :, sel])
    end
    is_avg = averaged && length(sel) == 1
    is_avg && (data_type = data_type == "meg" ? "erf" : "erp")

    # events, in the time of the stored signal (samples counted from 0)
    markers, ev_out = _curry_events(f.ev, p.fs, n, ep_n, sel)
    ev_out > 0 && _info("$ev_out event$(_pl(ev_out)) outside the signal skipped")

    # integer sampling rate; the markers stay at their samples
    data, fs = _integer_rate(data, p.fs; nearest = findall(==("mrk"), ch_type))
    if fs != p.fs
        k = size(data, 2) / n * p.fs / fs
        markers[!, :start] .*= k
        markers[!, :length] .*= k
    end
    ep = markers[!, :epoch]
    markers[!, :start] .+= (ep .- 1) .* (size(data, 2) / fs)
    DataFrames.select!(markers, DataFrames.Not(:epoch))

    notes = _header_notes(
        "Amplifier" => p.amplifier,
        "Comments" => p.comments,
        "Averaged epochs" => is_avg ? info[sel[1], 1] : "",
    )
    common = (
        data_type = data_type,
        file_name = f.sig,
        file_type = lowercase(splitext(f.sig)[2]) == ".cdt" ? "Curry 8" : "Curry 7",
        recording = "",
        recording_date = p.date,
        recording_time = p.time,
        channel_type = ch_type,
        channel_order = _sort_channels(ch_type),
        reference = reference,
        clabels = clabels,
        units = units,
        prefiltering = repeat([""], ch_n),
        line_frequency = line_frequency,
        sampling_rate = fs,
        bad_channels = zeros(Bool, ch_n),
    )
    # MEG: geometry of the sensors, device → head transform (mm)
    coil_loc = any(is_meg) ? _curry_coil_loc(ch) : zeros(0, 12)
    T = any(is_meg) ? _curry_dev_head(f) : nothing
    r = if any(is_meg)
        _create_recording_meg(;
            common...,
            magnetometers = findall(==("mag"), ch_type),
            gradiometers = findall(==("grad"), ch_type),
            coil_type = [c.coil for c in ch],
            ssp_labels = String[],
            ssp_channels = zeros(Bool, ch_n),
            ssp_data = Matrix{Float64}(undef, 0, 0),
            coil_loc = coil_loc,
            coil_id = isempty(coil_loc) ? Int64[] : [c.coil_id for c in ch],
            dev_head_t = isnothing(T) ? zeros(0, 0) :
                         [T[1:3, 1:3] T[1:3, 4] ./ 1000; 0 0 0 1],
        )
    else
        _create_recording_eeg(; common..., transducers = repeat([""], ch_n), gain = gain)
    end
    # impedances of the electrodes (MEG: only if measured, for the EEG channels)
    imp = _curry_impedance(par, ch)
    (any(!isnan, imp) || !any(is_meg)) && (r[:impedance] = imp)
    is_avg && (r[:nave] = round(Int64, info[sel[1], 1]))
    s = _create_subject(;
        id = "", first_name = "", middle_name = "", last_name = "",
        head_circumference = -1, nasion_inion = -1, tragus_tragus = -1,
        handedness = "", weight = -1, height = -1,
    )
    pos = [_curry_ras(c.pos) for c in ch]
    isnothing(T) || (pos[is_meg] = [T[1:3, 1:3] * x .+ T[1:3, 4] for x in pos[is_meg]])
    locs = _mff_locs_table(clabels, Tuple.(pos))
    obj = NA.NEURO(
        _create_header(; subject = s, recording = r, notes = notes),
        String[],
        sort(markers, :start),
        locs,
        _time_axis(size(data, 2) * size(data, 3), fs),
        _time_axis(size(data, 2), fs; t0 = is_ep ? p.t0 : 0.0),
        data,
    )
    if DataFrames.nrow(locs) > 0
        _set_locs_coord!(obj, "", "mm")
        _info("Locs for $(DataFrames.nrow(locs)) channels found")
    else
        _initialize_locs!(obj)
    end
    if is_ep
        obj.epochs[!, :condition] = cond[sel]
        if !isnothing(info) && !is_avg
            for (k, c) in ((4, :accept), (5, :correct), (6, :response), (7, :response_time))
                v = info[sel, k]
                all(iszero, v) || (obj.epochs[!, c] = v)
            end
        end
        _info("Epoch conditions: $(Base.join(unique(cond[sel]), ", "))")
    end
    _imported(obj)
    return obj
end

# units of the MEG channels converted to fT
const _CURRY_MEG_UNITS = Dict("T" => 1.0e15, "nT" => 1.0e6, "pT" => 1.0e3, "fT" => 1.0)

# compressed signal format: its identifier in the parameter file and the one of the blocks
const _CURRY_COMPRESSED = "{2912E8D8-F5C8-4E25-A8E7-A1385967DA09}"
const _CURRY_BLOCK = 0x4e27be

# ------------------------------------------------------------------------------
# files of a recording
# ------------------------------------------------------------------------------

# files of the recording `file_name` belongs to: signal, parameters, channel labels, events and
# head positions (`nothing`: no such file); `nothing` if this is not a (complete) Curry recording
function _curry_files(
    file_name::String,
)::Union{
    Nothing,
    @NamedTuple{
        sig::String,
        par::String,
        lab::String,
        ev::Union{Nothing, String},
        hpi::Union{Nothing, String},
    },
}
    dir, base = splitdir(file_name)
    m = match(
        r"^(.*?)(\.cdt(?:\.(?:dpa|dpo|cef|ceo|hpi))?|\.dat|\.dap|\.rs3|\.cef|\.ceo|\.hpi)$"i,
        base,
    )
    isnothing(m) && return nothing
    v8 = startswith(lowercase(m[2]), ".cdt")
    # extensions in any letter case (files copied from Windows)
    files = readdir(isempty(dir) ? "." : dir)
    function find(exts...)
        for e in exts
            n = m[1] * (v8 ? ".cdt" : "") * e
            i = something(
                findfirst(==(n), files),
                findfirst(x -> lowercase(x) == lowercase(n), files),
                0,
            )
            i == 0 || return joinpath(dir, files[i])
        end
        return nothing
    end
    sig = find(v8 ? "" : ".dat")
    par = v8 ? find(".dpa", ".dpo") : find(".dap")
    lab = v8 ? par : find(".rs3")
    any(isnothing, (sig, par, lab)) && return nothing
    occursin("DATA_PARAMETERS", _curry_text(par)) || return nothing
    return (sig = sig, par = par, lab = lab, ev = find(".cef", ".ceo"), hpi = find(".hpi"))
end

# text of a file: UTF-8 (with or without a byte order mark) or Latin-1
function _curry_text(file_name::String)::String
    b = read(file_name)
    s = String(copy(b))
    isvalid(s) || (s = String(Char.(b)))
    return replace(chopprefix(s, "\ufeff"), "\r\n" => "\n")
end

# section of a Curry text file, see _curry_sections()
const _CURRY_SECTION = @NamedTuple{
    name::String,
    par::Dict{String, String},
    list::Vector{String},
}

# sections of a Curry text file, in the order of the file: name, parameters
# (`<name> START` … `<name> END`: lines `key = value`) and list (`<name> START_LIST` …
# `<name> END_LIST`: lines); the keys are in lowercase without underscores (Curry 6:
# `NUM_SAMPLES`, Curry 7 and later: `NumSamples`)
function _curry_sections(file_name::String)::Vector{_CURRY_SECTION}
    sec = _CURRY_SECTION[]
    lines = split(_curry_text(file_name), '\n')
    i = 1
    while i <= length(lines)
        m = match(r"^\s*(\w+)\s+(START_LIST|START)\b", lines[i])
        i += 1
        isnothing(m) && continue
        name = String(m[1])
        stop = Regex("^\\s*$name\\s+END")
        body = String[]
        while i <= length(lines) && !occursin(stop, lines[i])
            push!(body, String(lines[i]))
            i += 1
        end
        i <= length(lines) ||
            throw(ArgumentError("$file_name: section $name is not complete."))
        i += 1
        if m[2] == "START"
            d = Dict{String, String}()
            for l in body
                kv = split(l, '='; limit = 2)
                length(kv) == 2 &&
                    (d[lowercase(replace(strip(kv[1]), "_" => ""))] = String(strip(kv[2])))
            end
            push!(sec, (name = name, par = d, list = String[]))
        else
            # the list follows the parameters of the section
            k = findlast(s -> s.name == name, sec)
            if isnothing(k) || !isempty(sec[k].list)
                push!(sec, (name = name, par = Dict{String, String}(), list = body))
            else
                append!(sec[k].list, body)
            end
        end
    end
    return sec
end

# list of the k-th section `name` (empty if there is no such section)
function _curry_list(
    sec::Vector{_CURRY_SECTION},
    name::String,
    k::Int64 = 1,
)::Vector{String}
    s = findall(s -> s.name == name, sec)
    return k <= length(s) ? sec[s[k]].list : String[]
end

# ------------------------------------------------------------------------------
# parameters and channels
# ------------------------------------------------------------------------------

function _curry_parameters(
    file_name::String,
    sec::Vector{_CURRY_SECTION},
)::@NamedTuple{
    ch_n::Int64,
    n::Int64,
    ep_n::Int64,
    fs::Float64,
    t0::Float64,
    compressed::Bool,
    ascii::Bool,
    by_channel::Bool,
    big_endian::Bool,
    skip_lines::Int64,
    skip_cols::Int64,
    date::String,
    time::String,
    amplifier::String,
    comments::String,
}
    i = findfirst(s -> s.name == "DATA_PARAMETERS", sec)
    isnothing(i) && throw(ArgumentError("$file_name is not a Curry parameter file."))
    d = sec[i].par
    txt(k) = get(d, k, "")
    num(k) = something(tryparse(Float64, txt(k)), 0.0)
    int(k) = round(Int64, num(k))

    compressed = uppercase(txt("dataguid")) == _CURRY_COMPRESSED
    ch_n = int("numchannels")
    ch_n > 0 || throw(ArgumentError("$file_name: invalid number of channels."))
    int("frequencydomain") == 0 ||
        throw(ArgumentError("$file_name: data in the frequency domain are not supported."))

    fs = num("samplefreqhz")
    dt = num("sampletimeusec")
    fs > 0 || (fs = dt > 0 ? 1.0e6 / dt : 0.0)
    fs > 0 || throw(ArgumentError("$file_name: the sampling rate is not defined."))
    dt > 0 && !isapprox(fs, 1.0e6 / dt; rtol = 1.0e-3) &&
        _warn(
            "The sampling rate ($fs Hz) and the sampling interval ($dt μs) of the file do not match; the rate is used.",
        )

    # date and time (-1, 0 or invalid values: unknown)
    v = Int64[
        int("start" * k) for
        k in ("year", "month", "day", "hour", "min", "sec", "millisec")
    ]
    date =
        isnothing(Dates.validargs(Date, v[1:3]...)) && v[1] > 0 ?
        Dates.format(Date(v[1:3]...), "yyyy-mm-dd") : ""
    time =
        !isempty(date) && isnothing(Dates.validargs(Time, v[4:7]..., 0, 0)) ?
        Dates.format(Time(v[4:6]...), "HH:MM:SS") * "." * lpad(v[7] ÷ 10, 2, '0') : ""

    return (
        ch_n = ch_n, n = int("numsamples"), ep_n = max(1, int("numtrials")), fs = fs,
        t0 = num("triggeroffsetusec") / 1.0e6,
        compressed = compressed,
        ascii = uppercase(txt("dataformat")) in ("ASCII", "1"),
        # (compressed signals are returned by samples)
        by_channel = !compressed && uppercase(txt("datasamporder")) in ("CHAN", "1"),
        big_endian = uppercase(txt("databyteorder")) == "MOTOROLA",
        skip_lines = int("numlinesskip"), skip_cols = int("numcolumnsskip"),
        date = date, time = time, amplifier = txt("amplifierinfo"),
        comments = txt("comments"),
    )
end

# channels in the order of the signal: label, group (:meg, :eeg, :other), number in
# the list of all labels, unit, type of the MEG
# coil and its FIFF code (0: unknown), trigger flag, position (mm) and coil normal (Curry
# coordinates; NaN: unknown)
function _curry_channels(
    par::Vector{_CURRY_SECTION},
    lab::Vector{_CURRY_SECTION},
    ch_n::Int64,
)::Vector{
    @NamedTuple{
        label::String,
        group::Symbol,
        num::Int64,
        unit::String,
        coil::String,
        coil_id::Int64,
        trigger::Bool,
        pos::NTuple{3, Float64},
        nrm::NTuple{3, Float64},
    },
}
    nopos = (NaN, NaN, NaN)
    default(i) = (
        label = "EEG$i",
        group = :eeg,
        num = i,
        unit = "uV",
        coil = "eeg",
        coil_id = 1,
        trigger = false,
        pos = nopos,
        nrm = nopos,
    )
    out = [default(i) for i = 1:ch_n]
    found = falses(ch_n)

    # channel groups, e.g. DEVICE_PARAMETERS_MAG1, DEVICE_PARAMETERS, DEVICE_PARAMETERS_OTHERS
    groups = Tuple{String, Dict{String, String}}[
        (String(chopprefix(s.name, "DEVICE_PARAMETERS")), s.par) for
        s in par if startswith(s.name, "DEVICE_PARAMETERS")
    ]
    isempty(groups) && (
        groups = [
            (String(chopprefix(s.name, "LABELS")), Dict{String, String}()) for
            s in lab if startswith(s.name, "LABELS")
        ]
    )
    n_group = Dict{String, Int64}()
    last_ch = 0
    n_skip = 0
    n_lab = 0
    for (suffix, d) in groups
        # groups with the same name: sections in the order of the file
        k = n_group[suffix] = get(n_group, suffix, 0) + 1
        l = String.(strip.(_curry_list(lab, "LABELS" * suffix, k)))
        pos =
            [tryparse.(Float64, split(x)) for x in _curry_list(lab, "SENSORS" * suffix, k)]
        nrm =
            [tryparse.(Float64, split(x)) for x in _curry_list(lab, "NORMALS" * suffix, k)]
        # number of each channel in the signal (0: not stored); no list: in the order of the file
        idx = tryparse.(Int64, strip.(_curry_list(par, "CHAN_IN_FILE" * suffix, k)))
        if isempty(idx)
            idx = last_ch .+ (1:length(l))
        elseif length(idx) != length(l) || any(isnothing, idx)
            throw(
                ArgumentError(
                    "The list of the stored channels (CHAN_IN_FILE$suffix) does not match the channel labels.",
                ),
            )
        end
        isempty(idx) || (last_ch = max(last_ch, maximum(idx)))
        trig = _curry_list(par, "TRIGGER_FLAGS" * suffix, k)
        group = occursin("MAG", suffix) ? :meg : occursin("OTHER", suffix) ? :other : :eeg
        geo = findall(s -> s.name == "GEOMETRY" * suffix, lab)
        planar = k <= length(geo) && get(lab[geo[k]].par, "planarsensors", "0") != "0"
        for i in eachindex(l)
            c = idx[i]
            n_lab += 1
            if !(1 <= c <= ch_n) || found[c]
                n_skip += 1
                continue
            end
            q = i <= length(pos) ? pos[i] : Float64[]
            ok = length(q) >= 3 && !any(isnothing, q) && !all(iszero, q[1:3])
            # two positions: both coils of a gradiometer
            coil =
                group !== :meg ? String(group) :
                planar ? "pgrad" : length(q) >= 6 ? "agrad" : "mag"
            v = i <= length(nrm) ? nrm[i] : Float64[]
            ok_v = length(v) == 3 && !any(isnothing, v) && !all(iszero, v)
            coil_id = if group !== :meg
                group === :eeg ? 1 : 0
            elseif coil == "mag"
                2000
            elseif coil == "agrad" && ok && !any(isnothing, q[4:6]) &&
                   isapprox(LinearAlgebra.norm(q[4:6] .- q[1:3]), 50; atol = 1)
                9101
            else
                0
            end
            found[c] = true
            out[c] = (
                label = isempty(l[i]) ? "EEG$c" : l[i], group = group, num = n_lab,
                unit = get(d, "dataunit", ""), coil = coil, coil_id = coil_id,
                trigger = i <= length(trig) && !(strip(trig[i]) in ("", "0")),
                pos = ok ? (q[1], q[2], q[3]) : nopos,
                nrm = ok_v ? (v[1], v[2], v[3]) : nopos,
            )
        end
    end
    all(found) || _warn("$(ch_n - sum(found)) of $ch_n channels have no label in the file.")
    n_skip > 0 && _info("$n_skip channel$(_pl(n_skip)) not stored in the signal skipped")
    return out
end

# impedance (kΩ) of the electrode of each channel, NaN: unknown. The list contains the last (up
# to 10) measurements of all channels, the most recent one first, in Ω; -1: not measured
function _curry_impedance(
    par::Vector{_CURRY_SECTION},
    ch::Vector{<:NamedTuple},
)::Vector{Float64}
    out = fill(NaN, length(ch))
    rows = [
        Float64[x for x in tryparse.(Float64, split(l)) if !isnothing(x)] for
        l in _curry_list(par, "IMPEDANCE_VALUES")
    ]
    Base.filter!(!isempty, rows)
    isempty(rows) && return out
    if length(rows) == 1 || length(rows[1]) == 1 || !allequal(length.(rows))
        # not one measurement per line: 10 measurements
        v = reduce(vcat, rows)
        n = length(v) ÷ 10
        if length(v) % 10 == 0 && n >= count(c -> c.group === :eeg, ch)
            rows = [v[(k * n + 1):((k + 1) * n)] for k = 0:9]
        elseif length(rows) > 1
            return out
        end
    end
    n = length(rows[1])
    for (i, c) in enumerate(ch)
        c.group === :meg && continue
        # more values than channels: the list includes the channels not stored in the signal
        k = n > length(ch) ? c.num : i
        k <= n || continue
        r = findfirst(r -> isfinite(r[k]) && r[k] >= 0, rows)
        isnothing(r) || (out[i] = rows[r][k] / 1000)
    end
    return out
end

# Curry coordinates (x to the left, y to the back) → x to the right, y to the front
_curry_ras(p)::Vector{Float64} = [-p[1], -p[2], p[3]]

# geometry of the sensors (n_channels × 12, m; see `_create_recording_meg()`): position and axes
# of the coils (ez: coil normal); empty if it is not known for all MEG channels
function _curry_coil_loc(ch::Vector{<:NamedTuple})::Matrix{Float64}
    loc = zeros(length(ch), 12)
    for (i, c) in enumerate(ch)
        ok = all(isfinite, c.pos)
        if c.group === :meg
            if !ok || !all(isfinite, c.nrm) || c.coil == "pgrad"
                _info(
                    "Orientations of the MEG sensors are not known: MEG geometry not stored.",
                )
                return zeros(0, 12)
            end
            ez = LinearAlgebra.normalize(_curry_ras(c.nrm))
            ex = LinearAlgebra.normalize(
                LinearAlgebra.cross(
                    abs(ez[3]) < 0.9 ? [0.0, 0.0, 1.0] : [1.0, 0.0, 0.0],
                    ez,
                ),
            )
            loc[i, 4:12] = [ex; LinearAlgebra.cross(ez, ex); ez]
        end
        ok && (loc[i, 1:3] = _curry_ras(c.pos) ./ 1000)
    end
    return loc
end

# ------------------------------------------------------------------------------
# digitized points and head positions
# ------------------------------------------------------------------------------

# labels of the anatomical landmarks
const _CURRY_LANDMARKS = Dict(
    "nasion" => "nasion", "nas" => "nasion",
    "lpa" => "lpa", "left ear" => "lpa",
    "rpa" => "rpa", "right ear" => "rpa",
)

# digitized points of the channel file: labels and kinds of `import_dig()`, positions (mm, x to
# the right, y to the front) and coordinate frame: `:head` if the origin and the axes are those of
# the landmarks (LPA and RPA on the x axis, nasion on the y axis)
function _curry_dig(
    file_name::String,
)::@NamedTuple{
    label::Vector{String},
    kind::Vector{String},
    pos::Vector{Vector{Float64}},
    frame::Symbol,
}
    sec = _curry_sections(file_name)
    lbl = String[]
    kind = String[]
    pos = Vector{Float64}[]
    n_group = Dict{String, Int64}()
    for s in sec
        startswith(s.name, "LANDMARKS") || continue
        suffix = String(chopprefix(s.name, "LANDMARKS"))
        k = n_group[suffix] = get(n_group, suffix, 0) + 1
        rem = lowercase.(strip.(_curry_list(sec, "LM_REMARKS" * suffix, k)))
        idx = tryparse.(Int64, strip.(_curry_list(sec, "LM_INDICES" * suffix, k)))
        # landmarks without labels: the indices of the nasion (1), LPA (2) and RPA (3)
        pan =
            sort(something.(idx, 0)) == 1:3 ? ["nasion", "lpa", "rpa"][something.(idx, 0)] :
            String[]
        for (i, l) in enumerate(s.list)
            p = tryparse.(Float64, split(l))
            (length(p) == 3 && !any(isnothing, p)) || continue
            r = i <= length(rem) ? rem[i] : ""
            isempty(r) && (all(iszero, p) || i > length(pan)) && continue
            isempty(r) && (r = pan[i])
            m = match(r"^(hpi|h)\D?(\d+)$", r)
            a, b = if haskey(_CURRY_LANDMARKS, r)
                _CURRY_LANDMARKS[r], "cardinal"
            elseif !isnothing(m)
                m[1] == "hpi" ? ("hpi_$(m[2])", "hpi") : ("extra_$(m[2])", "extra")
            else
                _info("Landmark \"$r\" skipped")
                continue
            end
            # the same landmarks may be stored with several channel groups
            a in lbl && continue
            push!(lbl, a)
            push!(kind, b)
            push!(pos, _curry_ras(p))
        end
    end
    c = [findfirst(==(l), lbl) for l in ("nasion", "lpa", "rpa")]
    frame = :unknown
    if !any(isnothing, c)
        n, l, r = pos[c]
        all(x -> abs(x) < 0.5, (n[1], n[3], l[2], l[3], r[2], r[3])) && l[1] < 0 < r[1] &&
            n[2] > 0 &&
            (frame = :head)
    end
    return (label = lbl, kind = kind, pos = pos, frame = frame)
end

# measurements of the HPI coils: sample and coils (rows: used in the fit, x, y, z (mm, device,
# x to the right, y to the front), deviation)
function _curry_hpi(
    file_name::String,
)::Vector{@NamedTuple{
    sample::Int64,
    coils::Matrix{Float64},
}}
    out = NamedTuple{(:sample, :coils), Tuple{Int64, Matrix{Float64}}}[]
    for l in split(_curry_text(file_name), '\n')
        w = split(l)
        # header: `FileVersion: …`, `NumCoils: …`
        (isempty(w) || endswith(w[1], ':')) && continue
        v = tryparse.(Float64, w)
        (length(v) > 1 && length(v) % 5 == 1 && !any(isnothing, v)) ||
            throw(ArgumentError("$file_name: invalid head position \"$(strip(l))\"."))
        m = permutedims(reshape(Float64.(v[2:end]), 5, :))
        m[:, 2:3] .*= -1
        push!(out, (sample = round(Int64, v[1]), coils = m))
    end
    isempty(out) && throw(ArgumentError("$file_name contains no head positions."))
    return out
end

# HPI coils of `import_hpi()`: digitized and measured positions
function _curry_hpi_table(f::NamedTuple, measurement::Int64)::DataFrame
    isnothing(f.hpi) &&
        throw(ArgumentError("The recording has no file with head positions (.hpi)."))
    m = _curry_hpi(f.hpi)
    1 <= measurement <= length(m) ||
        throw(ArgumentError("measurement must be in [1, $(length(m))]."))
    c = m[measurement].coils
    c = c[[any(!iszero, r) for r in eachrow(c)], :]
    dig = _curry_dig(f.lab)
    any(==("hpi"), dig.kind) ||
        throw(ArgumentError("$(f.lab) contains no digitized HPI coils."))
    n = size(c, 1)
    lbl = ["hpi_$i" for i = 1:n]
    k = [findfirst(==(l), dig.label) for l in lbl]
    head = [isnothing(k[i]) ? NaN : dig.pos[k[i]][j] for i = 1:n, j = 1:3]
    df = DataFrame(
        :coil => collect(1:n), :label => lbl,
        :x => head[:, 1], :y => head[:, 2], :z => head[:, 3],
        :dev_x => c[:, 2], :dev_y => c[:, 3], :dev_z => c[:, 4],
        :goodness => fill(NaN, n), :used => (c[:, 1] .== 1) .& .!isnothing.(k),
        :deviation => c[:, 5],
    )
    DataFrames.metadata!(df, "frame", dig.frame; style = :note)
    DataFrames.metadata!(df, "sample", m[measurement].sample; style = :note)
    return df
end

# device → head transform (mm) from the first measurement of the HPI coils; `nothing` if the
# position of the head is not known
function _curry_dev_head(f::NamedTuple)::Union{Nothing, Matrix{Float64}}
    isnothing(f.hpi) && return nothing
    dig = _curry_dig(f.lab)
    if dig.frame !== :head || count(==("hpi"), dig.kind) < 3
        _warn(
            "The digitized HPI coils are not in the head frame of the landmarks: the position of the head is not used.",
        )
        return nothing
    end
    hpi = _curry_hpi_table(f, 1)
    if count(hpi.used) < 3
        _warn("Fewer than 3 HPI coils were measured: the position of the head is not used.")
        return nothing
    end
    T, err = hpi_dev_head(hpi)
    e = maximum(err[hpi.used])
    e > 5 && _warn(
        "The measured HPI coils do not match the digitized coils (up to $(round(e; digits = 1)) mm): the positions of the MEG sensors relative to the head are not accurate.",
    )
    return T
end

# types of the channels: the group and, except for MEG, the label
function _curry_channel_types(ch::Vector{<:NamedTuple}, detect_type::Bool)::Vector{String}
    t = [
        c.group === :meg ? (c.coil == "mag" ? "mag" : "grad") : String(c.group) for c in ch
    ]
    aux = ("eog", "ecg", "emg", "ref", "mrk", "accel")
    for (i, c) in enumerate(ch)
        c.group === :meg && continue
        if c.trigger
            t[i] = "mrk"
        elseif detect_type
            u = uppercase(c.label)
            d =
                occursin(r"^[VH]EO", u) ? "eog" :
                occursin(r"^TRIG", u) ? "mrk" :
                _set_channel_types([c.label], "other")[1]
            d in aux && (t[i] = d)
        end
    end
    return t
end

# trials: labels and information (averages, total number of epochs, type, accept, correct,
# response, response time; `nothing` if not stored)
function _curry_trials(
    sec::Vector{_CURRY_SECTION},
    ep_n::Int64,
)::@NamedTuple{
    label::Vector{String},
    info::Union{Nothing, Matrix{Int64}},
}
    rows = [
        tryparse.(Float64, split(l)) for
        l in _curry_list(sec, "EPOCH_INFORMATION") if !isempty(strip(l))
    ]
    info = nothing
    if !isempty(rows)
        if length(rows) == ep_n && all(r -> length(r) == 7 && !any(isnothing, r), rows)
            info = [round(Int64, r[k]) for r in rows, k = 1:7]
        else
            _warn(
                "The table of the epochs does not match the $ep_n epochs of the file; not used.",
            )
        end
    end
    lbl = String.(strip.(_curry_list(sec, "EPOCH_LABELS")))
    # no label: the type of the trial
    label = [
        i <= length(lbl) && !isempty(lbl[i]) ? lbl[i] :
        isnothing(info) ? "" : string(info[i, 3])
        for i = 1:ep_n
    ]
    return (label = label, info = info)
end

# ------------------------------------------------------------------------------
# signal and events
# ------------------------------------------------------------------------------

"""
    _curry_decompress(file_name, ch_n)

Signal of a compressed Curry file: values of all `ch_n` channels for the first sample, then for the second, etc.

The file has a header (24 bytes: identifier 0x4E27BE, number of channels, sampling rate as a 64-bit number, 8 bytes not used), blocks of the signal and an index of the blocks (not needed). A block has a header (28 bytes: identifier, type 2, first sample, number of samples, size of the compressed data, -1 as a 32-bit floating point number, 0) and the data compressed with zlib: for each channel the first value and the differences between the consecutive values (32-bit floating point).

A block that is not complete and the blocks after it are skipped.
"""
function _curry_decompress(file_name::String, ch_n::Int64)::Vector{Float32}
    b = read(file_name)
    i32(o) = Int64(ltoh(reinterpret(Int32, b[(o + 1):(o + 4)])[1]))
    (length(b) >= 24 && i32(0) == _CURRY_BLOCK) ||
        throw(ArgumentError("$file_name is not a compressed Curry file."))
    i32(4) == ch_n || throw(
        ArgumentError(
            "$file_name contains $(i32(4)) channels, the parameter file lists $ch_n.",
        ),
    )
    v = Float32[]
    o = 24
    while o + 28 <= length(b) && i32(o) == _CURRY_BLOCK
        type, first_s, n, sz = i32(o + 4), i32(o + 8), i32(o + 12), i32(o + 16)
        # index of the blocks: their headers again
        first_s == length(v) ÷ ch_n || break
        (type == 2 && reinterpret(Float32, Int32(i32(o + 20))) == -1 && i32(o + 24) == 0) ||
            throw(
                ArgumentError(
                    "$file_name: unknown variant of the compressed Curry format; convert the file in Curry to the Raw Float format.",
                ),
            )
        o += 28
        (n > 0 && 0 < sz <= length(b) - o) || break
        x = try
            transcode(CodecZlib.ZlibDecompressor, b[(o + 1):(o + sz)])
        catch
            throw(ArgumentError("$file_name is damaged (block at sample $(first_s + 1))."))
        end
        length(x) == 4 * n * ch_n || throw(
            ArgumentError("$file_name is damaged (block at sample $(first_s + 1))."),
        )
        d = reshape(ltoh.(reinterpret(Float32, x)), n, ch_n)
        append!(v, vec(permutedims(cumsum(d; dims = 1))))
        o += sz
    end
    return v
end

# signal: channels × samples × epochs; a truncated signal is read up to the last complete
# sample (epoched: epoch)
function _curry_read(file_name::String, p::NamedTuple)::Array{Float64, 3}
    v = if p.compressed
        _curry_decompress(file_name, p.ch_n)
    elseif p.ascii
        x = Float64[]
        for (i, l) in enumerate(eachline(file_name))
            i <= p.skip_lines && continue
            for w in Iterators.drop(eachsplit(l), p.skip_cols)
                y = tryparse(Float64, w)
                isnothing(y) && throw(
                    ArgumentError("$file_name: \"$w\" (line $i) is not a number."),
                )
                push!(x, y)
            end
        end
        x
    else
        b = Vector{Float32}(undef, filesize(file_name) ÷ 4)
        read!(file_name, b)
        b .= p.big_endian ? ntoh.(b) : ltoh.(b)
    end

    # number of samples not stored: from the size of the file
    n = p.n > 0 ? p.n : length(v) ÷ (p.ch_n * p.ep_n)
    ep_n = p.ep_n
    total = p.ch_n * n * ep_n
    if length(v) < total || n == 0
        # signal stored by channels: the end of the last channel is missing
        n_ok = length(v) ÷ p.ch_n
        ep_ok = n > 0 ? n_ok ÷ n : 0
        (p.by_channel || n_ok == 0 || (ep_n > 1 && ep_ok == 0)) &&
            throw(
                ArgumentError(
                    "$file_name: the signal is truncated ($(length(v)) of $total values).",
                ),
            )
        if ep_n > 1
            _warn("The signal is truncated: $ep_ok of $ep_n epochs imported.")
            ep_n = ep_ok
        else
            _warn("The signal is truncated: $n_ok of $n samples imported.")
            n = n_ok
        end
    elseif length(v) > total
        _warn(
            "The signal file is longer than expected ($(length(v)) values instead of $total); the end is skipped.",
        )
    end
    v = @view v[1:(p.ch_n * n * ep_n)]
    if p.by_channel
        ep_n == 1 || throw(
            ArgumentError(
                "$file_name: epoched signals stored channel by channel are not supported.",
            ),
        )
        return reshape(permutedims(Float64.(reshape(v, n, p.ch_n))), p.ch_n, n, 1)
    end
    return Float64.(reshape(v, p.ch_n, n, ep_n))
end

# events of the epochs `sel`: markers with the start relative to the epoch (s) and the number
# of the epoch (column `epoch`: position in `sel`), number of events outside the signal
function _curry_events(
    file_name::Union{Nothing, String},
    fs::Float64,
    n::Int64,
    ep_n::Int64,
    sel::Vector{Int64},
)::Tuple{DataFrame, Int64}
    markers = _egi_markers()
    epoch = Int64[]
    remark = String[]
    n_out = 0
    if !isnothing(file_name)
        sec = _curry_sections(file_name)
        txt = _curry_list(sec, "REMARK_LIST")
        i = 0
        for l in _curry_list(sec, "NUMBER_LIST")
            isempty(strip(l)) && continue
            i += 1
            # sample, …, type, …, start, end
            w = tryparse.(Int64, split(l))
            (length(w) >= 6 && !any(isnothing, w[[1, 3, 6]])) ||
                throw(ArgumentError("$file_name: invalid event \"$(strip(l))\"."))
            s = w[1]
            if !(0 <= s < n * ep_n)
                n_out += 1
                continue
            end
            e = findfirst(==(s ÷ n + 1), sel)
            isnothing(e) && continue
            push!(
                markers,
                ("stim", (s % n) / fs, max(0, w[6] - s) / fs, string(w[3]), String[]),
            )
            push!(epoch, e)
            push!(remark, i <= length(txt) ? String(strip(txt[i])) : "")
        end
    end
    any(!isempty, remark) && (markers[!, :label] = remark)
    markers[!, :epoch] = epoch
    return markers, n_out
end
