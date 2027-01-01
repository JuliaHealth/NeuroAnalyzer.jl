export import_set

"""
    import_set(file_name; <keyword arguments>)

Load SET file (exported from EEGLAB) and return `NeuroAnalyzer.NEURO` object.

Events (`EEG.event`) are imported as markers: the type is the value of the marker (`"boundary"` events: markers of type `boundary`, other events: `stim`), the latency its start and the duration its length; the channel numbers of the events (`EEG.event.channel`; 0 or empty: all channels) are converted to channel labels, and the other fields of the events (e.g. `code`, `position`, `bvmknum`; `value` as `event_value`) are kept as extra marker columns (numbers or strings; fields empty in all events are skipped).

For epoched datasets the epoch metadata (`EEG.epoch`) are imported into `obj.epochs`: the condition of each epoch is the type of its time-locking event (the event at latency 0; types of several events at latency 0 are joined with `/`; empty if there is no such event), and its onset is the latency of this event in the original continuous recording (`EEG.urevent`) plus `EEG.xmin` (if not available: its time in the event list of ERPLAB; otherwise consecutive epochs). Epoch descriptions (`EEG.epochdescription`) are added to the header notes.

Event lists of ERPLAB (`EEG.EVENTLIST`): the bins of the events are stored in the marker column `bins` (names of the bins: their descriptions, see `assign_bins()`), their flags in the column `flag` (16 bits: `flag & 0xff`: artifact flags, `flag >> 8`: user flags), and the marker value is the event code (`79`, not `B2(79)`). In epoched datasets the bins and flags of the time-locking events are also in the epoch metadata (`obj.epochs.bins`, `obj.epochs.flag`), so `condition` selects the epochs of a bin; epochs with artifacts are marked as rejected (from `EEG.reject`, see below). Event lists saved as text files are imported with `import_markers()`.

The reference (`EEG.ref`; if it is `"common"` or empty, the reference of the channels, `EEG.chanlocs.ref`) is stored as `obj.header.recording[:reference]` (`"average"` for the average reference, e.g. `"common (A1, A2)"` for reference electrodes). The condition of the dataset (`EEG.condition`, used by EEGLAB studies) is stored as `obj.header.recording[:condition]` and becomes the condition of the epochs without a condition (all epochs of a continuous dataset). The descriptions of the event fields (`EEG.eventdescription`), the channel locations file (`EEG.chaninfo.filename`), the removed channels (`EEG.chaninfo.removedchans`) and the channels without data (`EEG.chaninfo.nodatchans`, e.g. reference electrodes and fiducials) are added to the header notes; the fiducials are loaded with `import_landmarks()`.

The recording date and time are read from `EEG.etc.T0` (`[year month day hour minute second]`, EDF/BDF files imported by EEGLAB) or `EEG.etc.recordingtime` (MATLAB date number, EGI MFF files).

An ICA decomposition of the dataset (`EEG.icaweights`, `EEG.icasphere`, `EEG.icawinv`) is not stored in the object, only mentioned in the header notes; it is imported with `import_set_ica()`.

Rejection marks of epoched datasets (`EEG.reject`: manual marks `rejmanual` and automatic marks `rejjp`, `rejkurt`, `rejthresh`, `rejconst`, `rejfreq`, marks based on the ICA components `icarej…` and the summary `rejglobal`) mark the epochs as rejected (`obj.epochs.reject`, see `epoch_reject!()`); the channels marked in epochs (`rejmanualE`, `rejjpE`, … , channels × epochs) are added as markers of type `BAD` of these channels spanning the epochs (bad segments, used by `epoch_reject!()`).

Subject information of the dataset (used by EEGLAB studies) is stored in the header: the subject code (`EEG.subject`) as the subject ID (`obj.header.subject[:id]`), the group (`EEG.group`) as `obj.header.subject[:group]`, the session (`EEG.session`) and the run (`EEG.run`) as `obj.header.recording[:session]` and `obj.header.recording[:run]`; `study_create()` reads the subject, session and group from the header.

# Arguments

- `file_name::String`: name of the file to load
- `detect_type::Bool=true`: detect channel type based on its label
- `clean_labels::Bool=true`: normalize channel labels (see `import_recording()`)
- `line_frequency::Real=50`: power line frequency in Hz (50 or 60; not stored in the file), saved in the header (`obj.header.recording[:line_frequency]`)

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`import_set_ica()`, `import_erpset()`, `import_markers()`, `load_locs()`, `import_recording()`

# References

1. https://eeglab.org/tutorials/ConceptsGuide/Data_Structures.html
"""
function import_set(
    file_name::String;
    detect_type::Bool = true,
    clean_labels::Bool = true,
    line_frequency::Real = 50,
)::NA.NEURO
    # validate
    line_frequency > 0 || throw(ArgumentError("line_frequency must be > 0."))
    dataset = _set_read(file_name)

    file_type = "SET"

    ch_n = Int64(dataset["nbchan"])
    # there are no epochs if signal is matrix, not array
    ep_n = dataset["trials"] isa Real ? Int(dataset["trials"]) : 1
    data_src = nothing
    # data in .FDT file
    if dataset["data"] isa String
        data_src = joinpath(dirname(file_name), dataset["data"])
        isfile(data_src) || throw(ArgumentError("File $data_src cannot be loaded."))
        # .fdt: Float32, channels × points × trials in column-major order
        pnts = Int(dataset["pnts"])
        filesize(data_src) == ch_n * pnts * ep_n * 4 || throw(
            ArgumentError(
                "Incorrect size of $data_src: expected $(ch_n * pnts * ep_n * 4) bytes ($ch_n channels × $pnts points × $ep_n trials × 4).",
            ),
        )
        data =
            reshape(Float64.(ltoh.(reinterpret(Float32, read(data_src)))), ch_n, pnts, ep_n)
    else
        data = _f64(dataset["data"])
    end
    # (one channel or one sample may be stored as a vector)
    data isa AbstractArray || (data = fill(data, 1, 1))
    ndims(data) == 1 && (data = reshape(data, ch_n, :))
    ndims(data) == 2 && (data = reshape(data, size(data, 1), size(data, 2), 1))
    ep_n = size(data, 3)
    ep_n > 1 && _info("$ep_n epochs found")

    sampling_rate = round(Int64, dataset["srate"])
    gain = ones(ch_n)

    # locations rotated from the EEGLAB axes (x towards the nose)
    eeglab_axes = false

    # channels info
    clabels = _set_labels(dataset)
    clabels = clean_labels ? _clean_labels(clabels) : String.(strip.(clabels))
    if detect_type
        ch_type = _set_channel_types(clabels, "eeg")
    else
        # channel types stored by EEGLAB; empty (or missing) types default to EEG
        ch_type = repeat(["eeg"], ch_n)
        if haskey(dataset, "chanlocs") && length(dataset["chanlocs"]) > 0 &&
           haskey(dataset["chanlocs"], "type")
            t = lowercase.(string.(dataset["chanlocs"]["type"][:]))
            if length(t) == ch_n
                for idx = 1:ch_n
                    t[idx] in _CHANNEL_TYPES && t[idx] != "all" && (ch_type[idx] = t[idx])
                end
            end
        end
    end
    # EEGLAB stores all channels in μV: e.g. an ECG channel stays in μV (its default unit would be mV)
    units, _ = _resolve_units(fill("μV", ch_n), ch_type)
    ref = _set_ref(dataset)

    # EEGLAB metadata: subject information (EEGLAB studies)
    subject_id = _set_id(get(dataset, "subject", ""))
    condition = _set_id(get(dataset, "condition", ""))
    group = _set_id(get(dataset, "group", ""))
    session = _set_id(get(dataset, "session", ""))
    run = _set_id(get(dataset, "run", ""))
    # comments: a string or a char/string matrix (one row per line)
    note = get(dataset, "comments", "")
    note = note isa AbstractString ? note : Base.join(strip.(string.(vec(note))), " ")
    note = replace(strip(note), '"' => "")

    # history: a string or a char/cell array (one row per line)
    history = get(dataset, "history", "")
    history =
        history isa AbstractString ? split(history, "\n") :
        String[string(x) for x in (history isa AbstractArray ? vec(history) : [history])]
    # remove first two entries, 1st is empty, second is EEGLAB version
    length(history) > 2 && (history = history[3:end])
    for idx = length(history):-1:1
        history[idx] == "" && deleteat!(history, idx)
    end
    history = string.(history)
    length(history) == 0 && (history = [""])

    # channel locations
    if "chanlocs" in keys(dataset) && length(dataset["chanlocs"]) > 0
        locs = _set_locs(dataset["chanlocs"], clabels)
        DataFrames.nrow(locs) > 0 && _info(
            "Locs for $(DataFrames.nrow(locs)) channel$(_pl(DataFrames.nrow(locs))) found",
        )
        if DataFrames.nrow(locs) > 0
            if haskey(dataset, "chaninfo") && dataset["chaninfo"] isa AbstractDict &&
               get(dataset["chaninfo"], "nosedir", "") == "+X"
                _locs_swapxy!(locs)
                eeglab_axes = true
            end
        end
    else
        locs = _initialize_locs()
    end

    # markers
    markers = DataFrame(
        :type => String[],
        :start => Float64[],
        :length => Float64[],
        :value => String[],
        :channel => Vector{String}[],
    )

    # event list of ERPLAB: names of the bins, bins of the events
    elist = _set_elist(dataset, sampling_rate)
    if "event" in keys(dataset)
        events = dataset["event"]
        if length(keys(events)) > 0
            # EEGLAB latencies are 1-based (fractional) sample numbers of the concatenated data
            start = (Float64.(events["latency"][:]) .- 1) ./ sampling_rate
            # durations are in samples (optional field)
            len = if haskey(events, "duration")
                [
                    d isa Real && isfinite(d) ? d / sampling_rate : 0.0 for
                    d in events["duration"][:]
                ]
            else
                zeros(length(start))
            end
            # event types may be strings or numbers
            desc = [_set_id(t) for t in vec(events["type"])]
            isnothing(elist) || (desc = _elist_codes.(desc))
            # ERPLAB: numeric code of the "boundary" events
            isempty(_ft_items(get(dataset, "EVENTLIST", nothing))) ||
                replace!(desc, "-99" => "boundary")
            # EEGLAB "boundary" events mark discontinuities (e.g. removed segments)
            id = [d == "boundary" ? "boundary" : "stim" for d in desc]
            # event channels: channel numbers (0 or empty: all channels) → labels
            chn = if haskey(events, "channel")
                [_set_event_channels(c, clabels) for c in vec(events["channel"])]
            else
                [String[] for _ = 1:length(start)]
            end
            markers = DataFrame(
                :type => id,
                :start => start,
                :length => len,
                :value => desc,
                :channel => chn,
            )
            # other event fields: extra marker columns (EEGLAB indices of the original
            # events and of the epochs are not kept); `value` → `event_value`
            for k in sort(collect(keys(events)))
                k in ("type", "latency", "duration", "channel", "urevent", "epoch") &&
                    continue
                # (columns `bins` and `flag`)
                isnothing(elist) || !(k in ("bini", "binlabel", "flag")) || continue
                col = _set_event_column(vec(events[k]))
                isnothing(col) && continue
                nm = k in ("value", "start", "length") ? "event_$k" : k
                markers[!, nm] = col
            end
            if !isnothing(elist)
                names_b = _elist_names(elist.descr, elist.bini, desc)
                markers[!, "bins"] = [join(names_b[b], ";") for b in elist.bini]
                markers[!, "flag"] = elist.flag
            end
        end
    end

    time_pts = _time_axis(size(data, 2) * size(data, 3), sampling_rate)
    # epoch time axis starts at EEG.xmin (in seconds; EEG.times is the same axis in ms; also
    # one epoch or an average; 0 in continuous datasets)
    t0 = get(dataset, "xmin", 0.0)
    t0 = t0 isa Real ? Float64(t0) : 0.0
    epoch_time = _time_axis(size(data, 2), sampling_rate; t0 = t0)

    # start of the recording: EEG.etc.T0 ([year month day hour minute second], EDF/BDF files
    # imported by EEGLAB) or EEG.etc.recordingtime (MATLAB date number, EGI MFF files)
    rec_date, rec_time = _set_recording_time(dataset)

    # EPOCHS: conditions (time-locking events) and onsets in the original recording
    ep_cond, ep_onset = _set_epochs(dataset, ep_n, sampling_rate, t0)
    ep_desc = _set_strings(get(dataset, "epochdescription", String[]))
    ev_desc = _set_descriptions(get(dataset, "eventdescription", String[]))

    # channel information: locations file, removed channels and channels without data
    ci = get(dataset, "chaninfo", nothing)
    ci isa AbstractDict || (ci = Dict{String, Any}())
    locs_file = _set_id(get(ci, "filename", ""))
    isempty(locs_file) || (locs_file = basename(replace(locs_file, '\\' => '/')))
    removed = _set_chanlabels(get(ci, "removedchans", nothing))
    nodat = _set_nodatchans(dataset)
    nodat_str = Base.join(
        [isempty(c.type) ? c.label : "$(c.label) ($(c.type))" for c in nodat], ", ",
    )

    # ICA decomposition: not stored in the object
    ica = try
        _set_ica(dataset)
    catch err
        err isa ArgumentError || rethrow()
        nothing
    end
    ica_note =
        isnothing(ica) ? "" :
        "$(size(ica.ic_mw, 2)) components, $(length(ica.ch)) channels (use import_set_ica())"
    isempty(ica_note) || _info("ICA decomposition found: $ica_note")

    data_type = "eeg"

    s = _create_subject(;
        id = subject_id,
        first_name = "",
        middle_name = "",
        last_name = "",
        head_circumference = -1,
        nasion_inion = -1,
        tragus_tragus = -1,
        handedness = "",
        weight = -1,
        height = -1,
    )
    r = _create_recording_eeg(;
        data_type = data_type,
        file_name = file_name,
        file_type = file_type,
        recording = "",
        recording_date = rec_date,
        recording_time = rec_time,
        channel_type = ch_type,
        channel_order = _sort_channels(ch_type),
        reference = ref,
        clabels = clabels,
        transducers = repeat([""], ch_n),
        units = units,
        prefiltering = repeat([""], ch_n),
        line_frequency = line_frequency,
        sampling_rate = sampling_rate,
        gain = gain,
        bad_channels = zeros(Bool, ch_n),
    )

    hdr = _create_header(;
        subject = s,
        recording = r,
        notes = _header_notes(
            "Set name" => _set_id(get(dataset, "setname", "")),
            "Epoch description" => Base.join(ep_desc, "; "),
            "Event fields" => Base.join(ev_desc, "; "),
            "Channel locations file" => locs_file,
            "Removed channels" => Base.join(removed, ", "),
            "Channels without data" => nodat_str,
            "ICA decomposition" => ica_note,
            "" => note,
        ),
    )

    isempty(group) || (hdr.subject[:group] = group)
    isempty(session) || (hdr.recording[:session] = session)
    isempty(run) || (hdr.recording[:run] = run)
    isempty(condition) || (hdr.recording[:condition] = condition)

    obj = NA.NEURO(hdr, history, markers, locs, time_pts, epoch_time, data)
    if ep_n > 1
        obj.epochs[!, :condition] = isnothing(elist) ? ep_cond : _elist_codes.(ep_cond)
        isnothing(ep_onset) || (obj.epochs[!, :onset] = ep_onset)
        # bins and flags of the time-locking events
        if !isnothing(elist)
            b, f, o = _elist_epochs(elist, markers, ep_n, size(data, 2), sampling_rate, t0)
            obj.epochs[!, :bins], obj.epochs[!, :flag] = b, f
            isnothing(ep_onset) && all(isfinite, o) && (obj.epochs[!, :onset] = o)
        end
    end
    # rejection marks: rejected epochs and channels in epochs (BAD markers)
    if ep_n > 1
        rej_ep, rej_ch, rej_n = _set_reject(dataset, ep_n, ch_n)
        if any(rej_ep)
            obj.epochs[!, :reject] = obj.epochs.reject .| rej_ep
            _info(
                "Rejected epochs: $(Base.join(findall(rej_ep), ", ")) ($(Base.join(["$k: $v" for (k, v) in rej_n], ", ")))",
            )
        end
        if any(rej_ch)
            ep_dur = size(data, 2) / sampling_rate
            for ep_idx in findall(vec(any(rej_ch; dims = 1)))
                push!(
                    obj.markers,
                    Dict{Symbol, Any}(
                        :type => "BAD",
                        :start => (ep_idx - 1) * ep_dur,
                        :length => ep_dur,
                        :value => "rejected (EEGLAB)",
                        :channel => clabels[rej_ch[:, ep_idx]],
                    );
                    cols = :subset,
                    promote = true,
                )
            end
            sort!(obj.markers, :start)
        end
        # artifact flags of ERPLAB: usually the same epochs as the rejection marks
        if !isnothing(elist)
            n = count(((obj.epochs.flag .& 0xff) .!= 0) .& .!obj.epochs.reject)
            n > 0 && _warn(
                "$n epoch$(_pl(n)) with artifact flags of ERPLAB (obj.epochs.flag) not marked as rejected in the dataset",
            )
        end
    end

    # condition of the dataset: epochs without a condition
    isempty(condition) ||
        (
            obj.epochs[!, :condition] =
                [isempty(c) ? condition : c for c in obj.epochs.condition]
        )
    ep_c = epoch_conditions(obj)
    isempty(ep_c) || _info("Epoch conditions: $(Base.join(ep_c, ", "))")
    ep_n == 1 && "bins" in names(obj.markers) &&
        _info("Bins: $(Base.join(_bin_names(obj.markers), "; "))")
    # chanlocs in the EEGLAB coordinate system (x towards the nose, rotated on import); the
    # unit is not stored in the file (guessed by locs_coord())
    DataFrames.nrow(obj.locs) > 0 && _set_locs_coord!(obj, eeglab_axes ? "EEGLAB" : "", "")
    DataFrames.nrow(locs) == 0 && _initialize_locs!(obj)

    _imported(obj)

    return obj
end

# EEGLAB dataset (the EEG structure) of a .set file
function _set_read(file_name::String)::AbstractDict
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    detect_format(file_name) === :set ||
        throw(ArgumentError("$file_name is not SET file."))
    dataset = _matread(file_name)
    "EEG" in keys(dataset) && length(keys(dataset)) == 1 && (dataset = dataset["EEG"])
    # structures with one element (one channel, event or epoch) are read as dictionaries of
    # scalars → vectors with one element, as structures with several elements
    for k in ("chanlocs", "event", "urevent", "epoch")
        haskey(dataset, k) && (dataset[k] = _set_struct(dataset[k]))
    end
    return dataset
end

# structure with one element (a dictionary of scalars) → vectors with one element
function _set_struct(d)
    d isa AbstractDict{String} && !isempty(d) || return d
    any(v -> v isa AbstractVector{Any}, values(d)) && return d
    return Dict{String, Any}(f => Any[v] for (f, v) in d)
end

# positions of the channels of an EEGLAB dataset (EEG.chanlocs), axes as in the file; channels
# without a position are skipped
function _set_locs(chanlocs, clabels::Vector{String})::DataFrame
    ch_n = length(clabels)
    x = zeros(ch_n)
    y = zeros(ch_n)
    z = zeros(ch_n)
    theta = zeros(ch_n)
    radius = zeros(ch_n)
    phi_sph = zeros(ch_n)
    radius_sph = zeros(ch_n)
    theta_sph = zeros(ch_n)
    val(k, idx) =
        haskey(chanlocs, k) && chanlocs[k][idx] isa Real ?
        Float64(chanlocs[k][idx]) : nothing
    has_loc = falses(ch_n)
    for idx = 1:ch_n
        p = (val("X", idx), val("Y", idx), val("Z", idx))
        t, r = val("theta", idx), val("radius", idx)
        if any(isnothing, p) && !isnothing(t) && !isnothing(r)
            # polar coordinates only (theta: degrees clockwise from the nose, radius: 0.5
            # at the equator) → position on the unit sphere, EEGLAB axes
            ph = (0.5 - r) * 180
            p = (cosd(ph) * cosd(-t), cosd(ph) * sind(-t), sind(ph))
        end
        any(isnothing, p) && continue
        has_loc[idx] = true
        x[idx], y[idx], z[idx] = p
        # (EEGLAB: degrees clockwise from the x axis)
        theta[idx], radius[idx] = mod(-something(t, 0.0), 360), something(r, 0.0)
        phi_sph[idx] = something(val("sph_phi", idx), 0.0)
        radius_sph[idx] = something(val("sph_radius", idx), 0.0)
        theta_sph[idx] = something(val("sph_theta", idx), 0.0)
    end
    radius_sph == zeros(ch_n) && (radius_sph = radius)
    locs = DataFrame(
        :label => clabels,
        :loc_theta => theta,
        :loc_radius => radius,
        :loc_x => x,
        :loc_y => y,
        :loc_z => z,
        :loc_radius_sph => radius_sph,
        :loc_theta_sph => theta_sph,
        :loc_phi_sph => phi_sph,
    )
    return locs[has_loc, :]
end

# channel labels of an EEGLAB dataset as stored in the file; ch_1, ch_2, … if not available
function _set_labels(dataset::AbstractDict)::Vector{String}
    ch_n = Int64(dataset["nbchan"])
    if length(dataset["chanlocs"]) > 0 && length(dataset["chanlocs"]["labels"][:]) == ch_n
        return String.(dataset["chanlocs"]["labels"][:])
    end
    return ["ch_$idx" for idx = 1:ch_n]
end

# values of a field of a MATLAB struct element: a scalar (one value) or an array (several
# values, empty: none) as a vector
_set_vec(v)::Vector{Any} = v isa AbstractArray ? Any[x for x in vec(v)] : Any[v]

# a text or numeric field of an EEGLAB dataset as a string: `""` if empty (`[]`), integers
# without the decimal part (session 1, not 1.0), several values joined with a space
function _set_id(v)::String
    v isa AbstractString && return String(strip(v))
    v isa Real && return isinteger(v) ? string(Int64(v)) : string(v)
    v isa AbstractArray || return ""
    return Base.join(Base.filter(!isempty, [_set_id(x) for x in vec(v)]), " ")
end

# strings of a char/cell array (empty strings removed)
function _set_strings(v)::Vector{String}
    v isa AbstractString && return isempty(strip(v)) ? String[] : [String(strip(v))]
    v isa AbstractArray || return String[]
    return [String(strip(string(x))) for x in vec(v) if !isempty(strip(string(x)))]
end

"""
    _set_epochs(dataset, ep_n, fs, xmin)

Epoch metadata of an EEGLAB dataset (`EEG.epoch`): the condition of each epoch (type(s) of the event(s) at latency 0, joined with `/`) and its onset in seconds in the original continuous recording (latency of the time-locking event in `EEG.urevent` + `xmin`).

# Returns

Tuple:

- `Vector{String}`: conditions (empty: no event at latency 0)
- `Union{Nothing, Vector{Float64}}`: onsets; `nothing` if not available for all epochs
"""
function _set_epochs(
    dataset::AbstractDict,
    ep_n::Int64,
    fs::Int64,
    xmin::Float64,
)::Tuple{Vector{String}, Union{Nothing, Vector{Float64}}}
    cond = fill("", ep_n)
    ep = get(dataset, "epoch", nothing)
    (ep_n > 1 && !isnothing(ep) && !(ep isa AbstractArray && isempty(ep))) ||
        return cond, nothing
    fields = try
        collect(keys(ep))
    catch
        return cond, nothing
    end
    ("eventtype" in fields && "eventlatency" in fields) || return cond, nothing
    etype = vec(ep["eventtype"])
    elat = vec(ep["eventlatency"])
    length(etype) == ep_n || return cond, nothing
    eur = "eventurevent" in fields ? vec(ep["eventurevent"]) : nothing

    # latencies of the original events (1-based samples of the continuous recording)
    ur_lat = nothing
    ur = get(dataset, "urevent", nothing)
    if !isnothing(ur) && !(ur isa AbstractArray && isempty(ur))
        try
            ur_lat = _set_vec(ur["latency"])
        catch
            ur_lat = nothing
        end
    end

    onset = Vector{Float64}(undef, ep_n)
    onset_ok = !isnothing(eur) && !isnothing(ur_lat)
    # latency 0 within half a sample (latencies are in ms)
    tol = 500 / fs
    for idx = 1:ep_n
        t = _set_vec(etype[idx])
        l = _set_vec(elat[idx])
        length(t) == length(l) || (onset_ok = false; continue)
        lock_idx = findall(x -> x isa Real && abs(x) <= tol, l)
        cond[idx] = Base.join(unique(string.(t[lock_idx])), "/")
        # onset of the epoch in the original recording
        if onset_ok
            u = _set_vec(eur[idx])
            if !isempty(lock_idx) && length(u) == length(l) && u[lock_idx[1]] isa Real
                u_idx = round(Int64, u[lock_idx[1]])
                if 1 <= u_idx <= length(ur_lat) && ur_lat[u_idx] isa Real
                    onset[idx] = (ur_lat[u_idx] - 1) / fs + xmin
                else
                    onset_ok = false
                end
            else
                onset_ok = false
            end
        end
    end

    return cond, onset_ok ? onset : nothing
end

# reference of an EEGLAB dataset: EEG.ref ("average"/"averef": average reference; a label:
# reference electrode(s)); if it is "common" (unspecified common reference) or empty, the
# reference of the channels (EEG.chanlocs.ref, the same for all channels)
function _set_ref(dataset::AbstractDict)::String
    kw(r) =
        lowercase(r) in ("average", "averef", "avg") ? "average" :
        lowercase(r) == "common" ? "common" : "common ($(Base.join(split(r), ", ")))"
    r = _set_id(get(dataset, "ref", ""))
    (isempty(r) || lowercase(r) == "common") || return kw(r)
    cl = get(dataset, "chanlocs", nothing)
    cr = String[]
    try
        cr = unique(Base.filter(!isempty, [_set_id(x) for x in vec(cl["ref"])]))
    catch
    end
    length(cr) == 1 && return kw(cr[1])
    return r
end

# descriptions of the event fields (EEG.eventdescription): one description per field, each a
# string or a char matrix / cell of lines (joined with a space)
function _set_descriptions(v)::Vector{String}
    v isa AbstractString && return _set_strings(v)
    v isa AbstractArray || return String[]
    d = String[]
    for x in vec(v)
        t =
            x isa AbstractString ? String(strip(x)) :
            Base.join(_set_strings(x isa AbstractArray ? x : string(x)), " ")
        isempty(t) || push!(d, t)
    end
    return d
end

# labels of a channel structure (e.g. EEG.chaninfo.removedchans): empty if none
function _set_chanlabels(v)::Vector{String}
    isnothing(v) && return String[]
    v isa AbstractArray && isempty(v) && return String[]
    try
        return Base.filter(!isempty, [_set_id(x) for x in vec(v["labels"])])
    catch
        return String[]
    end
end

# channels without data (EEG.chaninfo.nodatchans: reference electrodes, fiducials): label,
# type and position (EEGLAB coordinates; `nothing` if not given)
function _set_nodatchans(
    dataset::AbstractDict,
)::Vector{@NamedTuple{label::String, type::String, pos::Union{Nothing, Vector{Float64}}}}
    out = @NamedTuple{label::String, type::String, pos::Union{Nothing, Vector{Float64}}}[]
    ci = get(dataset, "chaninfo", nothing)
    ci isa AbstractDict || return out
    nd = get(ci, "nodatchans", nothing)
    (isnothing(nd) || (nd isa AbstractArray && isempty(nd))) && return out
    try
        lbl = vec(nd["labels"])
        n = length(lbl)
        fld(k) = haskey(nd, k) ? vec(nd[k]) : fill(nothing, n)
        typ = fld("type")
        x, y, z = fld("X"), fld("Y"), fld("Z")
        for i = 1:n
            p =
                x[i] isa Real && y[i] isa Real && z[i] isa Real ?
                Float64[x[i], y[i], z[i]] : nothing
            push!(out, (; label = _set_id(lbl[i]), type = _set_id(typ[i]), pos = p))
        end
    catch
    end
    return out
end

# channels of an EEGLAB event: channel number(s) (1-based; 0 or empty: all channels) → labels
function _set_event_channels(c, clabels::Vector{String})::Vector{String}
    v = c isa AbstractArray ? vec(c) : [c]
    idx = [round(Int64, x) for x in v if x isa Real && isfinite(x)]
    return [clabels[i] for i in idx if 1 <= i <= length(clabels)]
end

# values of an EEGLAB event field as a marker column: numbers (`missing` for empty values;
# integers as Int64) or strings (`""` for empty values); `nothing` if all values are empty
function _set_event_column(v::AbstractVector)
    # (`""`, two quotation marks: empty text of ERPLAB)
    isempt(x) =
        x isa AbstractArray && isempty(x) ||
        x isa AbstractString && (isempty(strip(x)) || x == "\"\"")
    vals = [x isa AbstractArray && length(x) == 1 ? only(x) : x for x in v]
    all(isempt, vals) && return nothing
    if all(x -> isempt(x) || x isa Real, vals)
        num = [isempt(x) ? missing : x for x in vals]
        if all(x -> ismissing(x) || (isfinite(x) && isinteger(x)), num)
            return Union{Missing, Int64}[ismissing(x) ? missing : Int64(x) for x in num]
        end
        return Union{Missing, Float64}[ismissing(x) ? missing : Float64(x) for x in num]
    end
    return String[isempt(x) ? "" : _set_id(x) for x in vals]
end

# recording date ("dd.mm.yyyy") and time ("HH:MM:SS") of an EEGLAB dataset: EEG.etc.T0
# ([year month day hour minute second]) or EEG.etc.recordingtime (MATLAB date number: days
# since 0000-01-00); ("", "") if not available
function _set_recording_time(dataset::AbstractDict)::Tuple{String, String}
    etc = get(dataset, "etc", nothing)
    etc isa AbstractDict || return "", ""
    dt = nothing
    t0 = get(etc, "T0", nothing)
    rt = get(etc, "recordingtime", nothing)
    try
        if t0 isa AbstractArray{<:Real} && length(t0) == 6 && all(isfinite, t0)
            v = vec(t0)
            sec = floor(Int64, v[6])
            dt =
                Dates.DateTime(Int64.(v[1:5])..., sec) +
                Dates.Millisecond(round(Int64, (v[6] - sec) * 1000))
        elseif rt isa Real && isfinite(rt) && rt > 0
            dt =
                Dates.DateTime(0, 1, 1) +
                Dates.Millisecond(round(Int64, (rt - 1) * 86_400_000))
        end
    catch
        dt = nothing
    end
    isnothing(dt) && return "", ""
    return Dates.format(dt, "dd.mm.yyyy"), Dates.format(dt, "HH:MM:SS")
end

# rejection marks of an epoched EEGLAB dataset (EEG.reject): rejected epochs (any mark of the
# epoch-level fields), channels marked in epochs (channel-level fields `…E`, channels ×
# epochs; the marks of ICA components are not channels) and the number of epochs marked by
# each field
function _set_reject(
    dataset::AbstractDict,
    ep_n::Int64,
    ch_n::Int64,
)::Tuple{BitVector, BitMatrix, Vector{Pair{String, Int64}}}
    rej_ep = falses(ep_n)
    rej_ch = falses(ch_n, ep_n)
    rej_n = Pair{String, Int64}[]
    r = get(dataset, "reject", nothing)
    r isa AbstractDict || return rej_ep, rej_ch, rej_n
    flag(v) = v isa Real ? v != 0 && isfinite(v) : false
    ep_fields = [
        "rejmanual", "rejjp", "rejkurt", "rejthresh", "rejconst", "rejfreq",
        "rejglobal",
        "icarejmanual", "icarejjp", "icarejkurt", "icarejthresh", "icarejconst",
        "icarejfreq",
    ]
    for k in ep_fields
        v = get(r, k, nothing)
        (v isa AbstractArray && length(v) == ep_n) || continue
        m = BitVector(flag.(vec(v)))
        any(m) || continue
        rej_ep .|= m
        push!(rej_n, k => count(m))
    end
    # channel marks (rejglobalE: channels unless it holds the marks of the components)
    ch_fields = ["rejmanualE", "rejjpE", "rejkurtE", "rejthreshE", "rejconstE", "rejfreqE"]
    any(
        k -> any(flag, vec(something(get(r, k, nothing), Any[]))),
        Base.filter(startswith("icarej"), collect(keys(r))),
    ) ||
        push!(ch_fields, "rejglobalE")
    for k in ch_fields
        v = get(r, k, nothing)
        (v isa AbstractMatrix && size(v) == (ch_n, ep_n)) || continue
        rej_ch .|= BitMatrix(flag.(v))
    end
    return rej_ep, rej_ch, rej_n
end

"""
    _set_elist(dataset, fs)

Event list of ERPLAB (`EEG.EVENTLIST`) of an EEGLAB dataset: bins and flags of the events of the dataset (`EEG.event`). The bins are copied to the events by ERPLAB; if not (they were assigned only in the event list), those of the event list are used.

# Returns

- `Nothing`: no event list or no bins
- `NamedTuple`: `descr::Vector{String}`: descriptions of the bins, `bini::Vector{Vector{Int64}}`: numbers of the bins of each event, `flag::Vector{Int64}`: flags of each event, `time::Vector{Float64}`: time of each event in the original recording in seconds (`NaN`: not known)
"""
function _set_elist(dataset::AbstractDict, fs::Int64)::Union{Nothing, NamedTuple}
    el = _ft_items(get(dataset, "EVENTLIST", nothing))
    ev = get(dataset, "event", nothing)
    (isempty(el) || isnothing(ev) || isempty(keys(ev))) && return nothing
    info = _set_struct(get(el[1], "eventinfo", nothing))
    (isnothing(info) || isempty(keys(info))) && (info = Dict{String, Any}())
    n = length(ev["latency"])
    idx = _elist_index(info, ev, fs)
    for (src, k) in ((ev, 1:n), (info, idx))
        (isempty(k) || !haskey(src, "bini")) && continue
        bini = [
            sort!(unique(Int64[x for x in _set_vec(b) if x isa Real && x > 0])) for
            b in vec(src["bini"])[k]
        ]
        all(isempty, bini) && continue
        # flags: set by the artifact detection in the event list, not in the events
        num(f) = f isa Real && isfinite(f) ? Int64(f) : 0
        flag = haskey(ev, "flag") ? num.(vec(ev["flag"])) : zeros(Int64, n)
        !isempty(idx) && haskey(info, "flag") && (flag .|= num.(vec(info["flag"])[idx]))
        bdf = _ft_items(get(el[1], "bdf", nothing))
        time = isempty(idx) ? fill(NaN, n) : Float64.(vec(info["time"])[idx])
        return (;
            descr = [_set_id(get(b, "description", "")) for b in bdf],
            bini,
            flag,
            time,
        )
    end
    return nothing
end

# numbers of the events of the dataset (`ev`) in the event list (`info`): their field `item`, or the
# same number if both contain the same events; empty: not known
function _elist_index(info, ev, fs::Int64)::Vector{Int64}
    n = length(ev["latency"])
    (haskey(info, "code") && haskey(info, "time")) || return Int64[]
    codes, m = _set_id.(vec(info["code"])), length(info["code"])
    types = _elist_codes.(_set_id.(vec(ev["type"])))
    # (text labels of the events have other codes in the event list)
    ok(k) = all(
        isnothing(tryparse(Int64, t)) || isnothing(tryparse(Int64, c)) || t == c for
        (t, c) in zip(types, codes[k])
    )
    if haskey(ev, "item")
        k = [x isa Real && x in 1:m ? Int64(x) : 0 for x in vec(ev["item"])]
        !any(iszero, k) && ok(k) && return k
    end
    m == n || return Int64[]
    lat = Float64.(vec(ev["latency"]))
    t = Float64.(vec(info["time"]))
    return all(abs.(t .* fs .+ 1 .- lat) .< 1) && ok(1:n) ? collect(1:n) : Int64[]
end

# event codes instead of the labels that ERPLAB gives to the events in bins ("B2(79)", "B1,3(79)")
_elist_codes(x::String)::String = replace(x, r"\bB\d+(?:,\d+)*\(([^()]*)\)" => s"\1")

# names of the bins 1, 2, … from their descriptions, as in import_bins(); `codes`: marker values
# (a bin cannot have the name of an event code: `condition` would select both)
function _elist_names(
    descr::Vector{String},
    bini::Vector{Vector{Int64}},
    codes::Vector{String} = String[],
)::Vector{String}
    nm = String[]
    for k = 1:max(length(descr), maximum(b -> maximum(b; init = 0), bini; init = 0))
        d = k <= length(descr) ? _elist_text(descr[k]) : ""
        isempty(d) && (d = "bin $k")
        (d in nm || d in codes) && (d = "$d (bin $k)")
        push!(nm, d)
    end
    return nm
end

# text of ERPLAB: `""` (two quotation marks) is an empty text, ";" separates the names of bins
function _elist_text(x::AbstractString)::String
    t = String(strip(replace(x, ";" => ",", r"\s+" => " ")))
    return t == "\"\"" ? "" : t
end

# bins and flags of the time-locking events (at time 0) of the epochs of `n` samples starting at
# `t0`, onsets of the epochs in the original recording (`NaN`: not known)
function _elist_epochs(
    elist::NamedTuple, markers::DataFrame, ep_n::Int64, n::Int64, fs::Int64, t0::Float64,
)::Tuple{Vector{String}, Vector{Int64}, Vector{Float64}}
    bins = [String[] for _ = 1:ep_n]
    flag = zeros(Int64, ep_n)
    onset = fill(NaN, ep_n)
    for (t, b, f, o) in zip(markers.start, _bins(markers), markers.flag, elist.time)
        s = t * fs
        # (the event may be the first sample of the epoch: rounding errors)
        ep = clamp(floor(Int64, (s + 1e-6) / n) + 1, 1, ep_n)
        abs(s - (ep - 1) * n + t0 * fs) <= 0.5 || continue
        union!(bins[ep], b)
        flag[ep] |= f
        onset[ep] = o + t0
    end
    return join.(bins, ";"), flag, onset
end
