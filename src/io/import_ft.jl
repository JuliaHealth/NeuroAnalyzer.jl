export import_ft

"""
    import_ft(file_name; <keyword arguments>)

Load a FieldTrip MATLAB (`.mat`) file and return a `NeuroAnalyzer.NEURO` object or a markers `DataFrame`.

FieldTrip stores EEG, MEG, fNIRS data and event tables in separate `.mat` files. The `type` argument selects which data type to import. Markers are always stored separately in FieldTrip and must be imported with `type = :events`, then added with `add_markers()`.

# Arguments

- `file_name::String`: path to the `.mat` file
- `type::Symbol`: data type to import; one of `:eeg`, `:meg`, `:nirs`, `:events`
- `detect_type::Bool=false`: infer channel type from channel label
- `clean_labels::Bool=true`: normalize channel labels (see `import_recording()`)
- `line_frequency::Real=50`: power line frequency in Hz (50 or 60; not stored in the file), saved in the header (`obj.header.recording[:line_frequency]`)

# Returns

- `NeuroAnalyzer.NEURO` for EEG, MEG, and fNIRS data
- `DataFrame` for event tables
"""
function import_ft(
    file_name::String;
    type::Symbol,
    detect_type::Bool = false,
    clean_labels::Bool = true,
    line_frequency::Real = 50,
)::Union{NeuroAnalyzer.NEURO, DataFrame}
    # validate
    line_frequency > 0 || throw(ArgumentError("line_frequency must be > 0."))
    _check_var(type, [:eeg, :ecog, :seeg, :ieeg, :meg, :nirs, :events], "type")
    isfile(file_name) ||
        throw(ArgumentError("File $file_name cannot be loaded."))
    detect_format(file_name) === :ft ||
        throw(ArgumentError("$file_name is not FieldTrip file."))

    file_type = "FT"
    data_type = String(type)

    dataset = matread(file_name)

    length(keys(dataset)) == 1 ||
        throw(
            ArgumentError(
                "Files with > 1 dataset are not supported; " *
                "please send this file to adam.wysokinski@neuroanalyzer.org",
            ),
        )
    _info("Reading object: $(string.(keys(dataset))[1])")
    dataset = dataset[string.(keys(dataset))[1]]

    # ------------------------------------------------------------------ #
    # events branch                                                       #
    # ------------------------------------------------------------------ #
    if data_type == "events"
        for f in ("type", "duration", "offset", "sample", "value")
            f in keys(dataset) ||
                throw(ArgumentError("Dataset does not contain '$f' field."))
        end

        id = dataset["type"][:]
        duration = dataset["duration"][:]
        offset = dataset["offset"][:]
        start = dataset["sample"][:]
        value = dataset["value"][:]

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
    "cfg" in keys(dataset) ||
        throw(ArgumentError("Dataset does not contain 'cfg' field."))
    "hdr" in keys(dataset) ||
        throw(ArgumentError("Dataset does not contain 'hdr' field."))
    "fsample" in keys(dataset) ||
        throw(ArgumentError("Dataset does not contain 'fsample' field."))
    "nChans" in keys(dataset["hdr"]) ||
        throw(ArgumentError("Dataset header does not contain 'nChans' field."))

    cfg = dataset["cfg"]
    hdr = dataset["hdr"]
    # original file header (optional)
    hdr_orig =
        "orig" in keys(hdr) && hdr["orig"] isa AbstractDict ? hdr["orig"] :
        Dict{String, Any}()
    ch_n = Int64(hdr["nChans"])

    # ------------------------------------------------------------------ #
    # channel labels, types, units                                       #
    # ------------------------------------------------------------------ #
    clabels = if length(hdr["label"][:]) > 0 && length(vec(hdr["label"])) == ch_n
        string.(strip.(string.(hdr["label"])))[:]
    else
        ["ch_$idx" for idx = 1:ch_n]
    end

    ch_type, units = if detect_type
        # FIX: original omitted the required second argument to _set_channel_types
        ct = _set_channel_types(clabels, data_type)
        u =
            "chanunit" in keys(hdr) ?
            replace.(strip.(string.(hdr["chanunit"][:])), "uV" => "μV") :
            [_ch_units(ct[i]) for i = 1:ch_n]
        ct, u
    else
        ct =
            "chantype" in keys(hdr) ?
            string.(hdr["chantype"][:]) : repeat([data_type], ch_n)
        u =
            "chanunit" in keys(hdr) ?
            replace.(string.(hdr["chanunit"][:]), "uV" => "μV") :
            repeat(["μV"], ch_n)
        ct, u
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
    )

    # ------------------------------------------------------------------ #
    # signal data (trials)                                                #
    # ------------------------------------------------------------------ #
    "trial" in keys(dataset) ||
        throw(ArgumentError("Dataset does not contain 'trial' field."))
    ep_n = size(dataset["trial"], 2)
    ep_len = size(dataset["trial"][1], 2)
    data = zeros(ch_n, ep_len, ep_n)
    for idx = 1:ep_n
        data[:, :, idx] = dataset["trial"][idx]
    end

    # non-integer sampling rate (e.g. NIRS): exact upsampling or resampling to an integer rate, as in
    # the other importers (marker channels by nearest sample)
    data, sampling_rate = _integer_rate(
        data,
        Float64(dataset["fsample"]);
        nearest = findall(==("mrk"), ch_type),
    )

    # ------------------------------------------------------------------ #
    # time axes                                                            #
    # ------------------------------------------------------------------ #
    # continuous data start at 0; trials keep the FieldTrip trial time (relative to the trigger)
    t0 = ("time" in keys(dataset) && ep_n > 1) ? Float64(dataset["time"][1][1]) : 0.0
    epoch_time = _time_axis(size(data, 2), sampling_rate; t0 = t0)
    time_pts = _time_axis(size(data, 2) * size(data, 3), sampling_rate)

    _info(
        "FieldTrip markers are stored separately; import with " *
        "`import_ft(file_name, type=:events)` and add with `add_markers()`.",
    )
    markers = DataFrame(
        :type => String[], :start => Float64[],
        :length => Float64[], :value => String[], :channel => Vector{String}[],
    )

    locs = _initialize_locs()
    # coordinate systems and units of the sensor structures (grad, elec, opto)
    coords = Tuple{String, String}[]

    r = nothing # will be assigned in each branch below

    if data_type in ("eeg", "ecog", "seeg", "ieeg")
        clean_labels && (clabels = _clean_labels(clabels))

        ref = if "reref" in keys(cfg) && cfg["reref"] != "no"
            _info(
                "Embedded referencing is not supported; " *
                "please send this file to adam.wysokinski@neuroanalyzer.org",
            )
            "" # safe fallback
        else
            _detect_montage(clabels, ch_type, data_type)
        end

        # convert all epochs, not only the first one
        @inbounds for ch_idx = 1:ch_n
            if units[ch_idx] == "V" &&
               ch_type[ch_idx] in ("eeg", "ecog", "seeg", "ieeg", "emg", "eog", "ref")
                data[ch_idx, :, :] .*= 1.0e6
                units[ch_idx] = "μV"
            end
        end

        # electrode positions (elec), matched by label
        if "elec" in keys(dataset) && dataset["elec"] isa AbstractDict &&
           "chanpos" in keys(dataset["elec"]) && "label" in keys(dataset["elec"])
            el = dataset["elec"]
            el_labels = string.(vec(el["label"]))
            clean_labels && (el_labels = _clean_labels(el_labels))
            el_locs = _ft_sens_locs(el["chanpos"], el_labels, el)
            locs = el_locs[in(clabels).(el_locs.label), :]
            locs = locs[sortperm(indexin(locs.label, clabels)), :]
            DataFrames.nrow(locs) > 0 && push!(coords, _ft_coord(el))
        end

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
            transducers = "Transducer" in keys(hdr_orig) ?
                          string.(strip.(vec(string.(hdr_orig["Transducer"])))) :
                          repeat([""], ch_n),
            units = units,
            prefiltering = "PreFilt" in keys(hdr_orig) ?
                           string.(strip.(vec(string.(hdr_orig["PreFilt"])))) :
                           repeat([""], ch_n),
            line_frequency = line_frequency,
            sampling_rate = sampling_rate,
            gain = ones(ch_n),
            impedance = _ft_impedance(hdr_orig, ch_n),
            bad_channels = zeros(Bool, ch_n),
        )

    elseif data_type == "meg"
        clean_labels && (clabels = _clean_labels(clabels))

        "grad" in keys(dataset) ||
            throw(ArgumentError("Dataset does not contain 'grad' field."))
        "chantype" in keys(dataset["grad"]) ||
            throw(ArgumentError("grad does not contain 'chantype' field."))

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
        @inbounds for ch_idx = 1:ch_n
            if units[ch_idx] == "T"
                data[ch_idx, :, :] .*= 1.0e15
                units[ch_idx] = "fT"
            elseif units[ch_idx] == "T/m"
                data[ch_idx, :, :] .*= (1.0e15 / 100)
                units[ch_idx] = "fT/cm"
            elseif units[ch_idx] == "T/cm"
                data[ch_idx, :, :] .*= 1.0e15
                units[ch_idx] = "fT/cm"
            elseif units[ch_idx] == "V" && ch_type[ch_idx] in ("eeg", "emg", "eog", "ref")
                data[ch_idx, :, :] .*= 1.0e6
                units[ch_idx] = "μV"
            end
        end

        if "chanpos" in keys(dataset["grad"])
            sig_mask = ch_type .∈ Ref(["meg", "mag", "grad"])
            meg_labels = clabels[sig_mask]
            meg_locs =
                _ft_sens_locs(dataset["grad"]["chanpos"], meg_labels, dataset["grad"])
            locs = meg_locs
            push!(coords, _ft_coord(dataset["grad"]))
        else
            locs = import_locs_csv(joinpath(NeuroAnalyzer.res_path, "meg_306flattened.csv"))
            locs[!, :label] = _match_labels(locs[!, :label], clabels)
        end

        if "elec" in keys(dataset)
            eeg_mask = ch_type .== "eeg"
            eeg_labels = clabels[eeg_mask]
            eeg_locs =
                _ft_sens_locs(dataset["elec"]["chanpos"], eeg_labels, dataset["elec"])
            locs = vcat(locs, eeg_locs)
            push!(coords, _ft_coord(dataset["elec"]))
        end

        ref = if "reref" in keys(cfg) && cfg["reref"] != "no"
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
            if length(projs["desc"]) != 0
                ssp_labels = string.(projs["desc"][:])
                ssp_ch_names = string.(projs["data"][1]["col_names"][:])
                clean_labels && (ssp_ch_names = _clean_labels(ssp_ch_names))
                ssp_sort_idx = [findfirst(isequal(l), clabels) for l in ssp_ch_names]
                ssp_channels[Base.filter(!isnothing, ssp_sort_idx)] .= true
                ssp_data = zeros(length(ssp_labels), projs["data"][1]["ncol"])
                for idx in axes(ssp_data, 1)
                    ssp_data[idx, :] = projs["data"][idx]["data"][:]
                end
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

        "opto" in keys(dataset) ||
            throw(ArgumentError("Dataset does not contain 'opto' field."))
        opto = dataset["opto"]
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
        for (idx, pair) in enumerate(opto["label"][:])
            p = match(r"(.+)-(.+) (.*)", pair)
            if !isnothing(p)
                opt_pairs[idx, 1] = findfirst(isequal(p[1]), src_labels)
                opt_pairs[idx, 2] = findfirst(isequal(p[2]), det_labels)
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
    hdr = _create_header(; subject = s, recording = r)

    obj = NeuroAnalyzer.NEURO(hdr, String[], markers, locs, time_pts, epoch_time, data)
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
    locs_cart2sph!(locs)
    # (polar coordinates of MEG and EEG sensors from the spherical ones, of NIRS optodes
    # from the Cartesian ones)
    sph2pol ? locs_sph2pol!(locs) : locs_cart2pol!(locs)
    return locs
end

# impedances of the channels (kΩ) stored by FieldTrip for BrainVision recordings
# (hdr.orig.impedances.channels, in the order of the channels); NaN: unknown
function _ft_impedance(hdr_orig::AbstractDict, ch_n::Int64)::Vector{Float64}
    out = fill(NaN, ch_n)
    imp = get(hdr_orig, "impedances", nothing)
    imp isa AbstractDict || return out
    v = get(imp, "channels", nothing)
    v isa AbstractArray{<:Real} && length(v) == ch_n || return out
    return Vector{Float64}(vec(v))
end
