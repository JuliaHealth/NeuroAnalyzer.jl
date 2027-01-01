export import_ft

"""
    import_ft(file_name; <keyword arguments>)

Load a FieldTrip MATLAB (`.mat`) file and return a `NeuroAnalyzer.NEURO` object or a markers `DataFrame`.

FieldTrip stores EEG, MEG, fNIRS data and event tables in separate `.mat` files. The `type` argument selects which data type to import. Markers are always stored separately in FieldTrip and must be imported with `type = :events`, then added with `add_marker()`.

- continuous data (`ft_preprocessing()`; one trial): one continuous signal
- trials of the same length (also `ft_timelockanalysis()` with `cfg.keeptrials = 'yes'`): epochs; the epoch time is the time of the trials (relative to the trigger). The first column of `trialinfo` is the condition of the epochs, its other columns are added to the epochs table (`trialinfo_2`, …); `sampleinfo` gives the onsets of the epochs in the original recording
- trials of different lengths: joined into one continuous signal; the start of each trial is marked with a `boundary` marker (unless it directly follows the previous trial in the recording) and its time 0 with a `stim` marker (value: the first column of `trialinfo`)
- averages (`ft_timelockanalysis()`, `ft_timelockgrandaverage()`): an object of data type `avg` with the average as its only epoch; the number of averaged trials is stored in the header notes

Channel types and units are taken from the file header (`hdr`). Files without it: types from the sensor structures (`elec`, `grad`) and the channel labels; the EEG signal is assumed to be in V if its amplitude is that of a signal in V, otherwise in μV; planar gradiometers in T/m, other MEG sensors in T. Sensor positions are matched by channel label.

# Arguments

- `file_name::String`: path to the `.mat` file
- `type::Symbol`: data type to import; one of `:eeg`, `:ecog`, `:seeg`, `:ieeg`, `:meg`, `:nirs`, `:events`
- `variable::String=""`: name of the variable with the data; `""`: the only variable that contains FieldTrip data of this type
- `item::Int64=1`: data structure to import if the variable is a cell array or a structure array of several of them (e.g. subjects or conditions)
- `detect_type::Bool=false`: infer channel type from channel label
- `clean_labels::Bool=true`: normalize channel labels (see `import_recording()`)
- `line_frequency::Real=50`: power line frequency in Hz (50 or 60; not stored in the file), saved in the header (`obj.header.recording[:line_frequency]`)

# Returns

- `NeuroAnalyzer.NEURO` for EEG, MEG, and fNIRS data
- `DataFrame` for event tables

# See also

`import_ft_surf()`, `import_recording()`

# Examples

```julia
eeg = import_ft("data.mat"; type = :eeg)
m = import_ft("events.mat"; type = :events)
```
"""
function import_ft(
    file_name::String;
    type::Symbol,
    variable::String = "",
    item::Int64 = 1,
    detect_type::Bool = false,
    clean_labels::Bool = true,
    line_frequency::Real = 50,
)::Union{NA.NEURO, DataFrame}
    # validate
    line_frequency > 0 || throw(ArgumentError("line_frequency must be > 0."))
    _check_var(type, [:eeg, :ecog, :seeg, :ieeg, :meg, :nirs, :events], "type")
    isfile(file_name) ||
        throw(ArgumentError("File $file_name cannot be loaded."))
    detect_format(file_name) === :ft ||
        throw(ArgumentError("$file_name is not FieldTrip file."))

    file_type = "FT"
    data_type = String(type)

    dataset = _ft_dataset(_matread(file_name), file_name, type, variable, item)

    # ------------------------------------------------------------------ #
    # events branch                                                       #
    # ------------------------------------------------------------------ #
    if data_type == "events"
        for f in ("type", "duration", "offset", "sample", "value")
            f in keys(dataset) ||
                throw(ArgumentError("Dataset does not contain '$f' field."))
        end

        # (one event: a structure, not a structure array)
        id = _ft_vec(dataset["type"])
        duration = _ft_vec(dataset["duration"])
        offset = _ft_vec(dataset["offset"])
        start = _ft_vec(dataset["sample"])
        value = _ft_vec(dataset["value"])

        # replace empty MATLAB cells (0×0 matrices) with 0.0
        for idx in eachindex(duration)
            size(duration[idx]) == (0, 0) && (duration[idx] = 0.0)
            size(offset[idx]) == (0, 0) && (offset[idx] = 0.0)
        end

        # remove records with empty value fields
        keep = findall(x -> length(x) != 0, value)
        id = id[keep]
        duration = duration[keep]
        offset = offset[keep]
        start = start[keep]
        value = value[keep]

        markers = DataFrame(
            # FieldTrip event types (e.g. "trigger", "Stimulus", or the name of a trigger channel)
            :type => [_marker_type(string(t); default = "stim") for t in id],
            :start => Float64.(start),
            :length => Float64.(duration),
            :value => strip.(string.(value)),
            :channel => [String[] for _ = 1:length(id)],
        )
        _info(
            "Imported: $(DataFrames.nrow(markers)) events; " *
            "start and length are in samples - use `markers_s2t()` to convert.",
        )
        return markers
    end

    # ------------------------------------------------------------------ #
    # signal branches (EEG / MEG / NIRS)                                 #
    # ------------------------------------------------------------------ #
    # the configuration and the header are optional
    cfg = _ft_dict(dataset, "cfg")
    hdr = _ft_dict(dataset, "hdr")
    # original file header
    hdr_orig = _ft_dict(hdr, "orig")
    # sensors
    sens = Dict(
        k => haskey(dataset, k) ? _ft_dict(dataset, k) : _ft_dict(hdr, k) for
        k in ("elec", "grad", "opto")
    )

    trials, trial_time, fsample, averaged, nave = _ft_trials(dataset, hdr)
    ch_n = size(trials[1], 1)

    # ------------------------------------------------------------------ #
    # channel labels, types, units                                       #
    # ------------------------------------------------------------------ #
    # the header describes all channels of the recording, the data may contain some of them
    hdr_labels = _ft_strings(get(hdr, "label", Any[]))
    ft_labels = _ft_strings(get(dataset, "label", Any[]))
    length(ft_labels) == ch_n || (ft_labels = hdr_labels)
    length(ft_labels) == ch_n || (ft_labels = ["ch_$idx" for idx = 1:ch_n])
    hdr_idx = indexin(ft_labels, hdr_labels)
    clabels = copy(ft_labels)
    # values of a header field for the channels of the data
    function hdr_get(h, field, default)
        v = _ft_vec(get(h, field, Any[]))
        (isempty(v) || length(v) != length(hdr_labels)) && return fill(default, ch_n)
        return [isnothing(k) ? default : v[k] for k in hdr_idx]
    end
    ch_type = string.(hdr_get(hdr, "chantype", ""))
    units = replace.(strip.(string.(hdr_get(hdr, "chanunit", ""))), "uV" => "μV")
    if detect_type
        ch_type = _set_channel_types(clabels, data_type)
        k = findall(isempty, units)
        units[k] = _ch_units.(ch_type[k])
    else
        _ft_channel_types!(ch_type, units, ft_labels, trials, sens, data_type)
    end

    # normalize channel-type labels to NeuroAnalyzer conventions
    ch_type = replace.(
        ch_type,
        "nirs" => "nirs_od",
        "aux" => "other",
        "stimulus" => "mrk",
        "analog trigger" => "mrk",
        "digital trigger" => "mrk",
        "unknown" => "other",
        # reference sensors of CTF and 4D/BTi systems, as in FIFF files
        "refmag" => "meg_ref",
        "refgrad" => "meg_ref",
    )

    # ------------------------------------------------------------------ #
    # signal data (trials)                                                #
    # ------------------------------------------------------------------ #
    ep_n = length(trials)
    ep_len = size.(trials, 2)
    t0 = [isempty(t) ? 0.0 : Float64(t[1]) for t in trial_time]
    cond, trialinfo = _ft_trialinfo(dataset, ep_n)
    # first and last samples of the trials in the recording
    sampleinfo = get(dataset, "sampleinfo", nothing)
    sampleinfo isa AbstractMatrix{<:Real} && size(sampleinfo) == (ep_n, 2) ||
        (sampleinfo = nothing)
    # trials of different lengths: one continuous signal
    joined = !allequal(ep_len)
    data = if joined
        _warn(
            "Trials of different lengths ($(minimum(ep_len))-$(maximum(ep_len)) samples) joined into one continuous signal.",
        )
        reshape(reduce(hcat, trials), ch_n, :, 1)
    else
        _ft_stack(trials)
    end

    # non-integer sampling rate (e.g. NIRS): exact upsampling or resampling to an integer rate, as in
    # the other importers (marker channels by nearest sample)
    data, sampling_rate =
        _integer_rate(data, fsample; nearest = findall(==("mrk"), ch_type))

    # ------------------------------------------------------------------ #
    # time axes                                                            #
    # ------------------------------------------------------------------ #
    # continuous data start at 0; trials and averages keep the FieldTrip time (relative to the
    # trigger)
    is_ep = !joined && (ep_n > 1 || averaged || !isnothing(trialinfo) || t0[1] < 0)
    ep_t0 = is_ep ? t0[1] : 0.0
    if is_ep && any(t -> abs(t - t0[1]) > 0.5 / fsample, t0)
        _warn(
            "The trials have different times of the first sample; the epochs start at 0 s.",
        )
        ep_t0 = 0.0
    end
    epoch_time = _time_axis(size(data, 2), sampling_rate; t0 = ep_t0)
    time_pts = _time_axis(size(data, 2) * size(data, 3), sampling_rate)

    _info(
        "FieldTrip markers are stored separately; import with " *
        "`import_ft(file_name, type=:events)` and add with `add_marker()`.",
    )
    markers = DataFrame(
        :type => String[], :start => Float64[],
        :length => Float64[], :value => String[], :channel => Vector{String}[],
    )
    if joined
        s0 = 0
        for k = 1:ep_n
            contiguous =
                k > 1 && !isnothing(sampleinfo) &&
                sampleinfo[k, 1] == sampleinfo[k - 1, 2] + 1
            k > 1 && !contiguous &&
                push!(markers, ("boundary", s0 / fsample, 0.0, "trial $k", String[]))
            t = trial_time[k]
            if !isempty(t) && t[1] <= 0 <= t[end] && (t[1] < 0 || !isnothing(trialinfo))
                v = isempty(cond[k]) ? "trial $k" : cond[k]
                push!(markers, ("stim", s0 / fsample - t[1], 0.0, v, String[]))
            end
            s0 += ep_len[k]
        end
        sort!(markers, :start)
    end

    locs = _initialize_locs()
    # coordinate systems and units of the sensor structures (grad, elec, opto)
    coords = Tuple{String, String}[]

    r = nothing # will be assigned in each branch below

    if data_type in ("eeg", "ecog", "seeg", "ieeg")
        clean_labels && (clabels = _clean_labels(clabels))

        ref = if get(cfg, "reref", "no") != "no"
            _info(
                "Embedded referencing is not supported; " *
                "please send this file to adam.wysokinski@neuroanalyzer.org",
            )
            "" # safe fallback
        else
            _detect_montage(clabels, ch_type, data_type)
        end

        # convert all epochs, not only the first one
        gain = ones(ch_n)
        for ch_idx = 1:ch_n
            if units[ch_idx] == "V" &&
               ch_type[ch_idx] in
               ("eeg", "ecog", "seeg", "ieeg", "emg", "eog", "ecg", "ref")
                gain[ch_idx] = 1.0e6
                units[ch_idx] = "μV"
            end
        end
        _scale_channels!(data, gain)

        # electrode positions (elec), matched by label
        locs = _ft_match_locs(sens["elec"], ft_labels, clabels)
        DataFrames.nrow(locs) > 0 && push!(coords, _ft_coord(sens["elec"]))

        r = _create_recording_eeg(;
            data_type = data_type,
            file_name = file_name,
            file_type = file_type,
            recording = "RID" in keys(hdr_orig) ? string(hdr_orig["RID"]) : "",
            recording_date = "", recording_time = "",
            channel_type = ch_type,
            channel_order = _sort_channels(ch_type),
            reference = ref,
            clabels = clabels,
            transducers = string.(strip.(string.(hdr_get(hdr_orig, "Transducer", "")))),
            units = units,
            prefiltering = string.(strip.(string.(hdr_get(hdr_orig, "PreFilt", "")))),
            line_frequency = line_frequency,
            sampling_rate = sampling_rate,
            gain = ones(ch_n),
            impedance = _ft_impedance(hdr_orig, hdr_idx),
            bad_channels = zeros(Bool, ch_n),
        )

    elseif data_type == "meg"
        clean_labels && (clabels = _clean_labels(clabels))

        # (reference sensors are not magnetometers or gradiometers of the array)
        ch_type[ch_type .== "meggrad"] .= "axial grad"
        coil_type = repeat([""], ch_n)
        mag_idx = occursin.(r".*mag.*", lowercase.(ch_type))
        grad_idx = occursin.(r".*grad.*", lowercase.(ch_type))
        pgrad_idx = occursin.(r".*planar.*", lowercase.(ch_type))
        agrad_idx =
            occursin.(r".*axial.*", lowercase.(ch_type)) .|
            occursin.(r".*ctf.*", lowercase.(ch_type))

        combined_grad_idx = grad_idx .| pgrad_idx .| agrad_idx
        coil_type[mag_idx] .= "mag"
        coil_type[pgrad_idx] .= "pgrad"
        coil_type[agrad_idx] .= "agrad"
        coil_type[grad_idx .& .!pgrad_idx .& .!agrad_idx] .= "grad"

        magnetometers = findall(mag_idx)
        gradiometers = findall(combined_grad_idx)
        ch_type[magnetometers] .= "mag"
        ch_type[gradiometers] .= "grad"
        ch_type[occursin.("ias", lowercase.(clabels))] .= "other"
        ch_type[occursin.("sti", lowercase.(clabels))] .= "mrk"
        ch_type[occursin.("sys", lowercase.(clabels))] .= "other"

        # convert all epochs, not only the first one
        gain = ones(ch_n)
        for ch_idx = 1:ch_n
            if units[ch_idx] == "T"
                gain[ch_idx] = 1.0e15
                units[ch_idx] = "fT"
            elseif units[ch_idx] == "T/m"
                gain[ch_idx] = 1.0e15 / 100
                units[ch_idx] = "fT/cm"
            elseif units[ch_idx] == "T/cm"
                gain[ch_idx] = 1.0e15
                units[ch_idx] = "fT/cm"
            elseif units[ch_idx] == "V" &&
                   ch_type[ch_idx] in ("eeg", "emg", "eog", "ecg", "ref")
                gain[ch_idx] = 1.0e6
                units[ch_idx] = "μV"
            end
        end
        _scale_channels!(data, gain)

        locs = _ft_match_locs(sens["grad"], ft_labels, clabels)
        if DataFrames.nrow(locs) > 0
            push!(coords, _ft_coord(sens["grad"]))
        else
            # bundled layout of the Vectorview / TRIUX sensors
            locs = _import_locs_csv(joinpath(NA.res_path, "meg_306flattened.csv"))
            locs[!, :label] = _match_labels(locs[!, :label], clabels)
            locs = locs[in(clabels).(locs.label), :]
        end
        eeg_locs = _ft_match_locs(sens["elec"], ft_labels, clabels)
        if DataFrames.nrow(eeg_locs) > 0
            locs = vcat(locs, eeg_locs)
            push!(coords, _ft_coord(sens["elec"]))
        end

        ref = if get(cfg, "reref", "no") != "no"
            _info(
                "Embedded referencing is not supported; " *
                "please send this file to adam.wysokinski@neuroanalyzer.org",
            )
            ""
        else
            _detect_montage(clabels, ch_type, data_type)
        end

        # SSP projectors
        ssp_labels = String[]
        ssp_channels = zeros(Bool, ch_n)
        ssp_data = Matrix{Float64}(undef, 0, 0)
        if "projs" in keys(hdr_orig)
            projs = hdr_orig["projs"]
            # one projector: a structure, not a structure array
            projs isa AbstractDict && (projs = Dict(k => Any[v] for (k, v) in projs))
            if !isempty(get(projs, "desc", ""))
                # full-length (ch_n) vectors
                ssp_rows = Vector{Float64}[]
                for (desc, p) in zip(projs["desc"], projs["data"])
                    # vectors × channels, matched to the recording by the channel names
                    vecs = p["data"]
                    ssp_ch_names = string.(p["col_names"][:])
                    clean_labels && (ssp_ch_names = _clean_labels(ssp_ch_names))
                    if size(vecs, 2) != length(ssp_ch_names)
                        _warn(
                            "SSP projector $desc: $(size(vecs, 2)) vector elements but $(length(ssp_ch_names)) channel names; ignored.",
                        )
                        continue
                    end
                    ssp_idx = [findfirst(isequal(l), clabels) for l in ssp_ch_names]
                    found = findall(!isnothing, ssp_idx)
                    length(found) < length(ssp_idx) && _warn(
                        "SSP projector $desc: $(length(ssp_idx) - length(found)) channel(s) not found in the recording; their weights are dropped.",
                    )
                    ssp_idx = Int64.(ssp_idx[found])
                    ssp_channels[ssp_idx] .= true
                    for row in axes(vecs, 1)
                        full = zeros(ch_n)
                        full[ssp_idx] = vecs[row, found]
                        push!(ssp_rows, full)
                        push!(ssp_labels, size(vecs, 1) > 1 ? "$desc-$row" : string(desc))
                    end
                end
                # columns = SSP channels in recording order
                isempty(ssp_rows) ||
                    (ssp_data = permutedims(reduce(hcat, ssp_rows))[:, ssp_channels])
            end
        end

        lp =
            "lowpass" in keys(hdr_orig) ?
            string(round(hdr_orig["lowpass"][1]; digits = 1)) : "?"
        hp =
            "highpass" in keys(hdr_orig) ?
            string(round(hdr_orig["highpass"][1]; digits = 1)) : "?"

        r = _create_recording_meg(;
            data_type = data_type,
            file_name = file_name,
            file_type = "FT",
            recording = "dataformat" in keys(cfg) ? string(cfg["dataformat"]) : "",
            recording_date = "", recording_time = "",
            channel_type = ch_type,
            channel_order = _sort_channels(ch_type),
            reference = ref,
            clabels = clabels,
            units = units,
            prefiltering = repeat(["LP: $lp Hz; HP: $hp Hz"], ch_n),
            line_frequency = line_frequency,
            sampling_rate = sampling_rate,
            magnetometers = magnetometers,
            gradiometers = gradiometers,
            coil_type = coil_type,
            bad_channels = zeros(Bool, ch_n),
            ssp_labels = ssp_labels,
            ssp_channels = ssp_channels,
            ssp_data = ssp_data,
        )

    elseif data_type == "nirs"
        clabels = replace.(clabels, ".0" => "", " [" => " ", "nm]" => "")

        isempty(sens["opto"]) &&
            throw(ArgumentError("Dataset does not contain 'opto' field."))
        opto = sens["opto"]
        wavelengths = opto["wavelength"][:]

        # ("nirs" channel types were renamed to "nirs_od" above)
        wavelength_index = Int64[]
        for idx1 in eachindex(ch_type), idx2 in eachindex(wavelengths)
            if ch_type[idx1] == "nirs_od" &&
               occursin(string(round(Int64, wavelengths[idx2])), clabels[idx1])
                push!(wavelength_index, idx2)
            end
        end

        nirs_count = count(ch_type .== "nirs_od")
        src_mask = opto["optotype"] .== "transmitter"
        det_mask = opto["optotype"] .== "receiver"
        src_labels = string.(opto["optolabel"][:][src_mask])
        det_labels = string.(opto["optolabel"][:][det_mask])
        opt_labels = string.(opto["optolabel"][:])

        opt_pairs = zeros(Int64, nirs_count, 2)
        for (idx, k) in enumerate(findall(==("nirs_od"), ch_type))
            p = match(r"(.+)-(.+) (.*)", ft_labels[k])
            if !isnothing(p)
                opt_pairs[idx, 1] = something(findfirst(isequal(p[1]), src_labels), 0)
                opt_pairs[idx, 2] = something(findfirst(isequal(p[2]), det_labels), 0)
            end
        end

        locs = _ft_sens_locs(opto["optopos"], opt_labels, opto; sph2pol = false)
        push!(coords, _ft_coord(opto))

        r = _create_recording_nirs(;
            data_type = data_type,
            file_name = file_name,
            file_type = file_type,
            recording = "", recording_date = "", recording_time = "",
            wavelengths = wavelengths,
            wavelength_index = wavelength_index,
            optode_pairs = opt_pairs,
            channel_type = ch_type,
            channel_order = _sort_channels(ch_type),
            clabels = clabels,
            units = units,
            src_labels = src_labels,
            det_labels = det_labels,
            opt_labels = opt_labels,
            sampling_rate = sampling_rate,
            bad_channels = zeros(Bool, ch_n),
        )
    end

    s = _create_subject(;
        id = "",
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
    if averaged
        r[:data_type] = "avg"
        r[:nave] = max(0, nave)
    end
    hdr = _create_header(;
        subject = s,
        recording = r,
        notes = _header_notes("Averaged epochs" => nave > 0 ? nave : ""),
    )

    obj = NA.NEURO(hdr, String[], markers, locs, time_pts, epoch_time, data)
    if is_ep
        any(!isempty, cond) && (obj.epochs[!, :condition] = cond)
        if !isnothing(trialinfo)
            for (k, v) in trialinfo
                k in names(obj.epochs) || (obj.epochs[!, k] = v)
            end
        end
        isnothing(sampleinfo) ||
            (obj.epochs[!, :onset] = (sampleinfo[:, 1] .- 1) ./ fsample)
        any(!isempty, cond) && _info("Epoch conditions: $(join(unique(cond), ", "))")
    end
    # EEG without electrode positions: standard positions of known labels
    data_type in ("eeg", "ecog", "seeg", "ieeg") && DataFrames.nrow(obj.locs) == 0 &&
        _initialize_locs!(obj)
    # coordinate system and unit of the sensor positions (if all structures agree)
    if !isempty(coords) && DataFrames.nrow(obj.locs) > 0
        sys = length(unique(first.(coords))) == 1 ? coords[1][1] : ""
        u = length(unique(last.(coords))) == 1 ? coords[1][2] : ""
        _set_locs_coord!(obj, sys, u)
        data_type == "nirs" && !isempty(u) && (obj.header.recording[:length_unit] = u)
    end

    _imported(obj)

    return obj
end

# FieldTrip coordinate systems (coordsys) → BIDS names
const _FT_COORDSYS = Dict(
    "ctf" => "CTF", "bti" => "4DBti", "4d" => "4DBti", "yokogawa" => "KitYokogawa",
    "neuromag" => "ElektaNeuromag", "itab" => "ChietiItab", "acpc" => "ACPC",
    "scanras" => "ScanRAS", "fsaverage" => "fsaverage", "tal" => "Talairach",
    "eeglab" => "EEGLAB",
)

# coordinate system (BIDS name, "": unknown) and unit of a FieldTrip sensor structure
function _ft_coord(sens::AbstractDict)::Tuple{String, String}
    sys = get(_FT_COORDSYS, lowercase(string(get(sens, "coordsys", ""))), "")
    u = _locs_unit_name(string(get(sens, "unit", "")))
    return sys, u
end

# locations of a FieldTrip sensor structure (positions: n × 3); coordinates of the ALS
# systems (CTF, 4D/BTi, Yokogawa, EEGLAB: x towards the nose) are rotated to the
# NeuroAnalyzer orientation (y towards the nose)
function _ft_sens_locs(
    pos::AbstractMatrix, clabels::Vector{String}, sens::AbstractDict; sph2pol::Bool = true,
)::DataFrame
    n = length(clabels)
    x = Float64.(pos[1:n, 1])
    y = Float64.(pos[1:n, 2])
    z = Float64.(pos[1:n, 3])
    x, y = _bids_ras(x, y, _ft_coord(sens)[1])
    locs = DataFrame(
        :label => clabels,
        :loc_radius => zeros(n),
        :loc_theta => zeros(n),
        :loc_x => x,
        :loc_y => y,
        :loc_z => z,
        :loc_radius_sph => zeros(n),
        :loc_theta_sph => zeros(n),
        :loc_phi_sph => zeros(n),
    )
    _locs_convert!(locs; from = :cart, to = :sph)
    # (polar coordinates of MEG and EEG sensors from the spherical ones, of NIRS optodes
    # from the Cartesian ones)
    sph2pol ? _locs_convert!(locs; from = :sph, to = :pol) :
    _locs_convert!(locs; from = :cart, to = :pol)
    return locs
end

# positions of the channels `clabels` (labels of the file: `ft_labels`) in a FieldTrip sensor
# structure, in the order of the channels; channels without a position are skipped
function _ft_match_locs(
    sens::AbstractDict,
    ft_labels::Vector{String},
    clabels::Vector{String},
)::DataFrame
    pos = get(sens, "chanpos", nothing)
    lab = _ft_strings(get(sens, "label", Any[]))
    # files of old FieldTrip versions have the positions of the electrodes in `pnt`
    isnothing(pos) && (pos = get(sens, "pnt", nothing))
    (pos isa AbstractMatrix{<:Real} && size(pos) == (length(lab), 3)) ||
        return _initialize_locs()
    idx = indexin(ft_labels, lab)
    keep = [
        i for i in eachindex(idx) if !isnothing(idx[i]) &&
            all(isfinite, pos[idx[i], :]) && any(!iszero, pos[idx[i], :])
    ]
    isempty(keep) && return _initialize_locs()
    return _ft_sens_locs(pos[Int64.(idx[keep]), :], clabels[keep], sens)
end

# impedances of the channels (kΩ) stored by FieldTrip for BrainVision recordings
# (hdr.orig.impedances.channels, in the order of the channels); NaN: unknown
function _ft_impedance(hdr_orig::AbstractDict, hdr_idx::AbstractVector)::Vector{Float64}
    out = fill(NaN, length(hdr_idx))
    v = get(_ft_dict(hdr_orig, "impedances"), "channels", nothing)
    (v isa AbstractArray{<:Real} && !isempty(v)) || return out
    for (i, k) in enumerate(hdr_idx)
        !isnothing(k) && k <= length(v) && (out[i] = v[k])
    end
    return out
end

# MATLAB values as a vector (a cell or numeric array, or a single value)
_ft_vec(x)::Vector = x isa AbstractArray ? vec(x) : [x]

# labels as strings (single characters and strings, a cell array of them)
_ft_strings(x)::Vector{String} = String[string(strip(string(v))) for v in _ft_vec(x)]

# field of a structure that should be a structure (empty if it is not)
function _ft_dict(d, field::String)::AbstractDict
    v = field in keys(d) ? d[field] : nothing
    return v isa AbstractDict ? v : Dict{String, Any}()
end

# elements of a structure array or of a cell array of structures; one structure: itself
function _ft_items(x)::Vector{Any}
    x isa AbstractDict && return Any[x]
    if x isa MAT.MatlabStructArray
        return Any[
            Dict{String, Any}(n => v[i] for (n, v) in zip(x.names, x.values)) for
            i in eachindex(x.values[1])
        ]
    end
    return x isa AbstractArray{Any} ? collect(vec(x)) : Any[]
end

"""
    _ft_dataset(mat, file_name, type, variable, item)

FieldTrip data structure (or events, `type = :events`) of the contents of a MATLAB file: the variable `variable` (`""`: the only one with such data) and its element `item`, if it is a cell array or a structure array.
"""
function _ft_dataset(
    mat::AbstractDict,
    file_name::String,
    type::Symbol,
    variable::String,
    item::Int64,
)
    is_events(x) =
        (x isa AbstractDict || x isa MAT.MatlabStructArray) &&
        all(in(keys(x)), ("sample", "value"))
    is_data(x) =
        x isa AbstractDict && (haskey(x, "label") || haskey(x, "hdr")) &&
        any(k -> haskey(x, k), ("trial", "avg"))
    ok(x) =
        type === :events ? is_events(x) :
        (i = _ft_items(x); !isempty(i) && all(is_data, i))
    vars = sort(collect(String, keys(mat)))
    if isempty(variable)
        found = Base.filter(v -> ok(mat[v]), vars)
        # (a single variable is reported by its missing fields)
        isempty(found) && length(vars) == 1 && type === :events && (found = vars)
        isempty(found) && throw(
            ArgumentError(
                "$file_name: no variable with FieldTrip $(type === :events ? "events" : "data (label and trial or avg)") found (variables: $(join(vars, ", "))).",
            ),
        )
        length(found) > 1 && throw(
            ArgumentError(
                "$file_name contains several datasets ($(join(found, ", "))); choose one with import_ft(file_name; type, variable).",
            ),
        )
        variable = found[1]
    else
        variable in vars || throw(
            ArgumentError(
                "$file_name: variable $variable not found (variables: $(join(vars, ", "))).",
            ),
        )
        ok(mat[variable]) ||
            throw(
                ArgumentError(
                    "$file_name: variable $variable does not contain FieldTrip data.",
                ),
            )
    end
    _info("Reading object: $variable")
    type === :events && return mat[variable]
    items = _ft_items(mat[variable])
    1 <= item <= length(items) ||
        throw(ArgumentError("item must be in [1, $(length(items))]."))
    length(items) > 1 && _info(
        "$variable contains $(length(items)) datasets, reading number $item (see the argument `item`)",
    )
    return items[item]
end

_ft_matrix(x::AbstractMatrix)::Matrix{Float64} =
    x isa Matrix{Float64} ? x : Matrix{Float64}(x)

# trials of the same length → channels × samples × trials (one trial: not copied)
function _ft_stack(trials::Vector{Matrix{Float64}})::Array{Float64, 3}
    sz = size(trials[1])
    length(trials) == 1 && return reshape(trials[1], sz..., 1)
    data = Array{Float64, 3}(undef, sz..., length(trials))
    for (k, x) in enumerate(trials)
        copyto!(view(data, :, :, k), x)
    end
    return data
end

# trials of a FieldTrip data structure: signals (channels × samples), their times, sampling rate,
# are they an average, number of averaged trials (0: unknown)
function _ft_trials(
    dataset::AbstractDict,
    hdr::AbstractDict,
)::Tuple{Vector{Matrix{Float64}}, Vector{Vector{Float64}}, Float64, Bool, Int64}
    tr = get(dataset, "trial", nothing)
    averaged = isnothing(tr)
    trials = if averaged
        haskey(dataset, "avg") ||
            throw(ArgumentError("Dataset does not contain 'trial' or 'avg' field."))
        avg = dataset["avg"]
        avg isa AbstractMatrix{<:Real} ||
            throw(ArgumentError("The average must be a matrix (channels × time)."))
        [_ft_matrix(avg)]
    elseif tr isa AbstractArray{<:Real, 3}
        # ft_timelockanalysis() with keeptrials: trials × channels × time
        [Matrix{Float64}(view(tr, k, :, :)) for k in axes(tr, 1)]
    elseif tr isa AbstractMatrix{<:Real}
        [_ft_matrix(tr)]
    else
        [_ft_matrix(x isa AbstractMatrix ? x : reshape(_ft_vec(x), :, 1)) for x in vec(tr)]
    end
    isempty(trials) && throw(ArgumentError("Dataset does not contain any trials."))
    allequal(size.(trials, 1)) ||
        throw(ArgumentError("The trials have different numbers of channels."))

    # one time axis for each trial (raw data) or one for all (averages, kept trials)
    tm = get(dataset, "time", nothing)
    time = if tm isa AbstractArray{<:Real}
        fill(Float64.(vec(tm)), length(trials))
    elseif tm isa AbstractArray && length(tm) == length(trials)
        [Float64.(_ft_vec(t)) for t in vec(tm)]
    else
        fill(Float64[], length(trials))
    end
    fs = get(dataset, "fsample", get(hdr, "Fs", nothing))
    fs isa AbstractArray && (fs = isempty(fs) ? nothing : fs[1])
    if !(fs isa Real)
        length(time[1]) > 1 || throw(
            ArgumentError(
                "Dataset does not contain the sampling rate ('fsample' or 'time').",
            ),
        )
        fs = (length(time[1]) - 1) / (time[1][end] - time[1][1])
        # (rounding errors of the time axis)
        isapprox(fs, round(fs); rtol = 1e-9) && (fs = round(fs))
    end
    nave = 0
    if averaged
        dof = Base.filter(isfinite, Float64.(_ft_vec(get(dataset, "dof", Float64[]))))
        isempty(dof) || (nave = round(Int64, maximum(dof)))
    end
    return trials, time, Float64(fs), averaged, nave
end

# conditions of the trials (first column of trialinfo, a matrix, a cell array or a table) and
# the other columns (name => values); no trialinfo: empty conditions, nothing
function _ft_trialinfo(
    dataset::AbstractDict,
    n::Int64,
)::Tuple{Vector{String}, Union{Nothing, Vector{Pair{String, Vector}}}}
    ti = get(dataset, "trialinfo", nothing)
    str(v) = v isa Real && isfinite(v) && isinteger(v) ? string(Int64(v)) : string(v)
    none = (fill("", n), nothing)
    cols = Pair{String, Vector}[]
    if ti isa AbstractVecOrMat
        ti = ti isa AbstractVector ? reshape(ti, :, 1) : ti
        # (one column stored as a row)
        size(ti, 1) != n && size(ti) == (1, n) && (ti = permutedims(ti))
        size(ti, 1) == n && size(ti, 2) > 0 || return none
        for k in axes(ti, 2)
            push!(cols, "trialinfo_$k" => [v for v in ti[:, k]])
        end
    elseif ti isa MAT.MatlabTable
        for (nm, v) in zip(ti.names, ti.columns)
            length(v) == n && push!(cols, string(nm) => collect(vec(v)))
        end
    end
    isempty(cols) && return none
    cond = str.(cols[1][2])
    return cond, cols[2:end]
end

# missing types and units of the channels (labels `ft_labels`): from the sensor structures and
# the labels; the units of EEG from the amplitude of the signal
function _ft_channel_types!(
    ch_type::Vector{String},
    units::Vector{String},
    ft_labels::Vector{String},
    trials::Vector{Matrix{Float64}},
    sens::AbstractDict,
    data_type::String,
)::Nothing
    lab = Dict(
        k => _ft_strings(get(sens[k], "label", Any[])) for k in ("elec", "grad", "opto")
    )
    grad_type = _ft_strings(get(sens["grad"], "chantype", Any[]))
    length(grad_type) == length(lab["grad"]) ||
        (grad_type = fill("meg", length(lab["grad"])))
    el_type = data_type in ("ecog", "seeg", "ieeg") ? data_type : "eeg"
    guess =
        _set_channel_types(ft_labels, data_type in ("meg", "nirs") ? "other" : data_type)
    for i in findall(isempty, ch_type)
        l = ft_labels[i]
        k = findfirst(==(l), lab["grad"])
        ch_type[i] = if !isnothing(k)
            grad_type[k]
        elseif l in lab["elec"]
            occursin(r"eog|ecg|ekg|emg"i, l) ? guess[i] : el_type
        elseif l in lab["opto"]
            "nirs"
        elseif startswith(lowercase(l), "eeg")
            "eeg"
        else
            guess[i]
        end
    end
    # the units of the sensor structures are not used: they are not those of the signal (EEG:
    # always V; planar gradiometers: T/cm if the positions are in cm, the signal is in T/m)
    is_el(t) = t in ("eeg", "ecog", "seeg", "ieeg", "eog", "emg", "ecg", "ref")
    el = [i for i in eachindex(units) if units[i] in ("", "unknown") && is_el(ch_type[i])]
    if !isempty(el)
        sd = [
            sqrt(
                sum(var(x[i, :]; corrected = false) * size(x, 2) for x in trials) /
                sum(size.(trials, 2)),
            ) for i in el
        ]
        sd = Base.filter(x -> isfinite(x) && x > 0, sd)
        u = !isempty(sd) && median(sd) < 0.01 ? "V" : "μV"
        units[el] .= u
        _info(
            "Units of the EEG channels are not stored in the file: assumed $u, from the amplitude",
        )
    end
    for i in findall(isempty, units)
        t = ch_type[i]
        units[i] =
            t == "megplanar" ? "T/m" :
            startswith(t, "meg") || startswith(t, "ref") ? "T" :
            ""
    end
    return nothing
end
