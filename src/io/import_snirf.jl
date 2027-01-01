export import_snirf

"""
    import_snirf(file_name; <keyword arguments>)

Load Shared Near Infrared Spectroscopy Format (SNIRF) file and return `NeuroAnalyzer.NEURO` object.

- channel types: from the data type (`dataType`) and, for processed data, its label (`dOD`, `HbO`, …). Raw amplitudes are `nirs_int`; time domain moments: order 0 is `nirs_int`, orders 1, 2 and 3 are `nirs_dmean` (mean time of flight), `nirs_dvar` (variance) and `nirs_dskew` (skewness); frequency domain: the phase is `nirs_ph`, the AC amplitude is `nirs_ac` if the file also contains the continuous wave amplitude; channels without an equivalent are `other`
- repeated channel labels (e.g. the time bins of gated data) are numbered (`S1_D1 690 #2`)
- averaged data (hemodynamic response functions, labels `HRF …`): the conditions (`dataTypeIndex`) are imported as epochs, the epoch time is the time of the data, the condition is the name of the stimulus; the stimuli are not imported; data of one condition are an average (data type `avg`)
- a label used by both a source and a detector is followed by `-S` (source) and `-D` (detector), e.g. `TP7-S_TP7-D 760`
- stimuli: markers of type `stim`, times relative to the first sample
- Cortivision (CortiView): samples lost during the transmission are interpolated by the recording program; their number is saved in the header notes
- locations: 3-D positions of the optodes, otherwise 2-D; coordinate system: `coordinateSystem`

# Arguments

- `file_name::String`: name of the file to load
- `n::Int64=0`: subject number to extract in case of multi-subject file
- `block::Int64=1`: number of the data block to import; a file may have several (e.g. raw and processed data, or data with different sampling rates), each with its own channels and time

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`export_snirf()`, `import_nirs()`, `import_nirx()`, `intensity2od()`

# References

1. https://github.com/fNIRS/snirf/blob/v1.1/snirf_specification.md
"""
function import_snirf(file_name::String; n::Int64 = 0, block::Int64 = 1)::NA.NEURO
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    detect_format(file_name) === :snirf ||
        throw(ArgumentError("$file_name is not SNIRF file."))

    nirs = try
        _h5_load_flat(file_name)
    catch err
        throw(ArgumentError("File $file_name cannot be loaded: $err"))
    end

    file_type = "SNIRF"

    # text field (stored as a string or a vector with one string)
    txt(k, default = "") =
        !haskey(nirs, k) ? default :
        !(nirs[k] isa AbstractArray) ? string(nirs[k]) :
        isempty(nirs[k]) ? default : string(nirs[k][1])

    ver = tryparse(Float64, txt("formatVersion"))
    !isnothing(ver) && ver > 1.0 && _info("SNIRF version >1.0 detected")

    # check for multi-subject recordings
    n_id = "nirs"
    if n != 0
        any(occursin.("nirs$n", keys(nirs))) ||
            throw(ArgumentError("No data for subject $n found in the recording."))
    end
    if any(occursin.("nirs1", keys(nirs)))
        n != 0 ||
            throw(
                ArgumentError(
                    "This is a multi-subject SNIRF file. Subject number must be specified via 'n' parameter.",
                ),
            )
        n_id = "nirs$n"
    end

    # read metadata
    tag(k, default = "") = txt("$n_id/metaDataTags/$k", default)
    # ("unknown": value of the specification)
    known(v) = lowercase(v) == "unknown" ? "" : v
    subject_id = tag("SubjectID")
    recording_date = known(tag("MeasurementDate"))
    recording_time = known(tag("MeasurementTime"))
    # without the fraction of a second and the time zone, e.g. "14:19:51.25+01"
    m = match(r"^\s*(\d{1,2}:\d{2}:\d{2})", recording_time)
    isnothing(m) || (recording_time = lpad(m[1], 8, '0'))
    # Cortivision (CortiView): samples lost during the transmission, filled with linear interpolation
    # by the recording program (1: filled)
    k = "$n_id/metaDataTags/missing_sample"
    n_lost =
        haskey(nirs, k) && nirs[k] isa AbstractArray{<:Real} ? count(!iszero, nirs[k]) : 0
    lost = if n_lost > 0
        "$n_lost of $(length(nirs[k])) ($(round(100 * n_lost / length(nirs[k]); digits = 1))%)"
    else
        ""
    end
    n_lost > 0 && _info("Lost samples interpolated by the recording program: $lost")
    length_unit = tag("LengthUnit")
    time_unit = tag("TimeUnit", "s")

    # probes

    # List of wavelengths (in nm)
    wavelengths = Float64.(vec(collect(nirs["$n_id/probe/wavelengths"])))

    wavelengths_emission = nothing
    src_pos2d = nothing
    src_pos3d = nothing
    detector_pos2d = nothing
    detector_pos3d = nothing
    frequencies = nothing
    t_delay = nothing
    t_delay_width = nothing
    moment_orders = nothing
    t_cor_delay = nothing
    t_cor_delay_width = nothing
    src_labels = nothing
    det_labels = nothing
    landmark_pos2d = nothing
    landmark_pos3d = nothing
    landmark_labels = nothing
    coord_system = nothing
    coord_system_desc = nothing
    local_index = nothing

    # List of emission wavelengths (in nm)
    k = "$n_id/probe/wavelengthsEmission"
    k in keys(nirs) && (wavelengths_emission = nirs[k])

    # Source 2-D positions in LengthUnit
    k = "$n_id/probe/sourcePos2D"
    k in keys(nirs) && (src_pos2d = nirs[k])

    # Source 3-D positions in LengthUnit
    k = "$n_id/probe/sourcePos3D"
    k in keys(nirs) && (src_pos3d = nirs[k])

    # Detector 2-D positions in LengthUnit
    k = "$n_id/probe/detectorPos2D"
    k in keys(nirs) && (detector_pos2d = nirs[k])

    # Detector 3-D positions in LengthUnit
    k = "$n_id/probe/detectorPos3D"
    k in keys(nirs) && (detector_pos3d = nirs[k])

    # Modulation frequency list
    k = "$n_id/probe/frequencies"
    k in keys(nirs) && (frequencies = nirs[k])

    # Time delays for gated time-domain data
    k = "$n_id/probe/timeDelays"
    k in keys(nirs) && (t_delay = nirs[k])

    # Time delay width for gated time-domain data
    k = "$n_id/probe/timeDelaysWidths"
    k in keys(nirs) && (t_delay_width = nirs[k])

    # Moment orders of the moment TD data
    k = "$n_id/probe/momentOrders"
    k in keys(nirs) && (moment_orders = nirs[k])

    # Time delays for DCS measurements
    k = "$n_id/probe/correlationTimeDelays"
    k in keys(nirs) && (t_cor_delay = nirs[k])

    # Time delay width for DCS measurements
    k = "$n_id/probe/correlationTimeDelayWidths"
    k in keys(nirs) && (t_cor_delay_width = nirs[k])

    # String arrays specifying source names
    k = "$n_id/probe/sourceLabels"
    k in keys(nirs) && (src_labels = _snirf_labels(nirs[k], wavelengths))

    # String arrays specifying detector names
    k = "$n_id/probe/detectorLabels"
    k in keys(nirs) && (det_labels = _snirf_labels(nirs[k], wavelengths))

    # optodes are found by their labels: labels used by a source and by a detector must differ
    if !isnothing(src_labels) && !isnothing(det_labels)
        both = intersect(src_labels, det_labels)
        src_labels = [l in both ? "$l-S" : l for l in src_labels]
        det_labels = [l in both ? "$l-D" : l for l in det_labels]
    end

    # Anatomical landmark 2-D positions
    k = "$n_id/probe/landmarkPos2D"
    k in keys(nirs) && (landmark_pos2d = nirs[k])

    # Anatomical landmark 3-D positions
    k = "$n_id/probe/landmarkPos3D"
    k in keys(nirs) && (landmark_pos3d = nirs[k])

    # String arrays specifying landmark names
    k = "$n_id/probe/landmarkLabels"
    k in keys(nirs) && (landmark_labels = nirs[k])

    # Coordinate system used in probe description
    k = "$n_id/probe/coordinateSystem"
    k in keys(nirs) && (coord_system = txt(k))

    # Description of coordinate system
    k = "$n_id/probe/coordinateSystemDescription"
    k in keys(nirs) && (coord_system_desc = txt(k))

    # If source/detector index is within a module
    k = "$n_id/probe/useLocalIndex"
    k in keys(nirs) && (local_index = nirs[k][1])

    # measurements
    data_n = 0
    while true
        data_n += 1
        if "$n_id/data$data_n/dataTimeSeries" in keys(nirs)
            continue
        else
            break
        end
    end
    data_n -= 1
    data_n > 0 || throw(ArgumentError("$file_name contains no data."))
    1 <= block <= data_n ||
        throw(ArgumentError("block must be in [1, $data_n]."))
    data_n > 1 && _info(
        "$data_n data blocks; importing block $block (use `block` to choose another one)",
    )

    d_id = "data$block"

    data = nirs["$n_id/$d_id/dataTimeSeries"]

    # time: one time point per sample, or [start, step] (2 elements) for regular sampling
    t_raw = Float64.(vec(nirs["$n_id/$d_id/time"]))
    # TimeUnit is "s" (default) or "ms"
    t_scale = lowercase(string(time_unit)) == "ms" ? 1.0e-3 : 1.0
    # time of the first sample (s)
    t0 = isempty(t_raw) ? 0.0 : t_raw[1] * t_scale
    if length(t_raw) == 2 && size(data, 2) != 2
        sampling_rate = 1 / (t_raw[2] * t_scale)
    else
        length(t_raw) == size(data, 2) ||
            throw(ArgumentError("$file_name: time vector length does not match the data."))
        # mean step is more robust than the first step alone
        sampling_rate = (length(t_raw) - 1) / ((t_raw[end] - t_raw[1]) * t_scale)
    end

    ch_n = size(data, 1)

    source_index = Int64[]
    detector_index = Int64[]
    wavelength_index = Int64[]
    wavelength_actual = Float64[]
    wavelength_emission_actual = Float64[]
    data_type = Int64[]
    data_unit = String[]
    data_type_label = String[]
    data_type_index = Int64[]
    source_power = Float64[]
    detector_gain = Float64[]
    module_index = Int64[]
    src_module_index = Int64[]
    detector_module_index = Int64[]

    for ch_idx = 1:ch_n
        # source index for a given channel
        k = "$n_id/$d_id/measurementList$ch_idx/sourceIndex"
        k in keys(nirs) && push!(source_index, Int.(nirs[k][1]))

        # detector index for a given channel
        k = "$n_id/$d_id/measurementList$ch_idx/detectorIndex"
        k in keys(nirs) && push!(detector_index, Int.(nirs[k][1]))

        # wavelength index for a given channel
        k = "$n_id/$d_id/measurementList$ch_idx/wavelengthIndex"
        k in keys(nirs) && push!(wavelength_index, Int.(nirs[k][1]))

        # actual wavelength for a given channel
        k = "$n_id/$d_id/measurementList$ch_idx/wavelengthActual"
        k in keys(nirs) && push!(wavelength_actual, nirs[k][1])

        # actual emission wavelength for a channel
        k = "$n_id/$d_id/measurementList$ch_idx/wavelengthEmissionActual"
        k in keys(nirs) && push!(wavelength_emission_actual, nirs[k][1])

        # Data type for a given channel
        k = "$n_id/$d_id/measurementList$ch_idx/dataType"
        if k in keys(nirs)
            if ndims(nirs[k]) == 1
                push!(data_type, Int.(nirs[k][1]))
            else
                push!(data_type, Int.(nirs[k]))
            end
        end

        # SI unit for a given channel
        k = "$n_id/$d_id/measurementList$ch_idx/dataUnit"
        push!(data_unit, txt(k))

        # data type name for a given channel
        k = "$n_id/$d_id/measurementList$ch_idx/dataTypeLabel"
        # no data type label: raw data (intensity)
        push!(data_type_label, txt(k))

        # Data type index for a given channel
        k = "$n_id/$d_id/measurementList$ch_idx/dataTypeIndex"
        k in keys(nirs) && (push!(data_type_index, Int.(nirs[k][1])))

        # Source power for a given channel
        k = "$n_id/$d_id/measurementList$ch_idx/sourcePower"
        k in keys(nirs) && (push!(source_power, nirs[k][1]))

        # Detector gain for a given channel
        k = "$n_id/$d_id/measurementList$ch_idx/detectorGain"
        k in keys(nirs) && (push!(detector_gain, nirs[k][1]))

        # Index of the parent module (if modular)
        k = "$n_id/$d_id/measurementList$ch_idx/moduleIndex"
        k in keys(nirs) && (push!(module_index, Int.(nirs[k][1])))

        # Index of the source's parent module
        k = "$n_id/$d_id/measurementList$ch_idx/sourceModuleIndex"
        k in keys(nirs) && (push!(src_module_index, Int.(nirs[k][1])))

        # Index of the detector's parent module
        k = "$n_id/$d_id/measurementList$ch_idx/detectorModuleIndex"
        k in keys(nirs) && (push!(detector_module_index, Int.(nirs[k][1])))
    end

    # channel types
    orders = isnothing(moment_orders) ? Int64[] : round.(Int64, vec(collect(moment_orders)))
    has_dt, has_dti = length(data_type) == ch_n, length(data_type_index) == ch_n
    data_type_label = [
        _snirf_type(
            has_dt ? data_type[idx] : 0, data_type_label[idx],
            has_dti ? get(orders, data_type_index[idx], -1) : -1,
        ) for idx = 1:ch_n
    ]
    # frequency domain AC amplitude next to the continuous wave amplitude of the same pairs
    has_dt && 1 in data_type && (data_type_label[data_type .== 101] .= "nirs_ac")
    unknown = count(==("other"), data_type_label)
    unknown > 0 &&
        _warn("$unknown channel(s) have no NIRS channel type: imported as other.")

    # missing units: intensity in V, other data unitless
    data_unit = [
        u != "" ? u :
        _ch_units(
            data_type_label[idx] in ("nirs_int", "nirs_ph") ? data_type_label[idx] : "",
        ) for
        (idx, u) in enumerate(data_unit)
    ]

    # collect channels
    opt_pairs = zeros(Int64, ch_n, 2)
    clabels = repeat([""], ch_n)
    for idx = 1:ch_n
        opt_pairs[idx, :] = hcat(source_index[idx], detector_index[idx])
        # pair label from the optode labels of the probe (if present), e.g. "Tx3_Rx2"
        pair =
            (
                src_labels === nothing ? "S" * string(source_index[idx]) :
                string(src_labels[source_index[idx]])
            ) * "_" *
            (
                det_labels === nothing ? "D" * string(detector_index[idx]) :
                string(det_labels[detector_index[idx]])
            )
        wl_i = length(wavelength_index) == ch_n ? wavelength_index[idx] : 0
        clabels[idx] = if wl_i > 0 && data_type_label[idx] in ("nirs_int", "nirs_od")
            # intensity: "S1_D1 760", OD: "S1_D1 760 OD" (as created by intensity2od())
            pair * " " * string(wavelengths[wl_i]) *
            (data_type_label[idx] == "nirs_od" ? " OD" : "")
        elseif haskey(_SNIRF_LABELS, data_type_label[idx])
            # e.g. "S1_D1 HbO" (as created by od2conc())
            pair * " " * _SNIRF_LABELS[data_type_label[idx]] *
            (
                wl_i > 0 && !(data_type_label[idx] in _SNIRF_NO_WL) ?
                " " * string(wavelengths[wl_i]) : ""
            )
        elseif wl_i > 0
            pair * " " * string(wavelengths[wl_i])
        else
            pair
        end
    end
    clabels = replace.(clabels, ".0" => "")

    # averaged data (HRF): one epoch per condition (dataTypeIndex)
    hrf = has_dti && all(startswith("nirs_hrf_"), data_type_label)
    hrf_cond = Int64[]
    if hrf
        hrf_cond = sort(unique(data_type_index))
        rows = [findall(==(c), data_type_index) for c in hrf_cond]
        if all(r -> clabels[r] == clabels[rows[1]], rows)
            data = cat((data[r, :] for r in rows)...; dims = 3)
            k = rows[1]
            ch_n = length(k)
            opt_pairs, clabels = opt_pairs[k, :], clabels[k]
            data_type_label, data_unit = data_type_label[k], data_unit[k]
            length(wavelength_index) == size(data, 1) * length(rows) &&
                (wavelength_index = wavelength_index[k])
        else
            _warn("The conditions have different channels: imported as separate channels.")
            hrf_cond = [0]
        end
    end
    # repeated labels are numbered
    if !allunique(clabels)
        seen = Dict{String, Int64}()
        rep = Set(l for l in unique(clabels) if count(==(l), clabels) > 1)
        clabels = map(clabels) do l
            l in rep || return l
            seen[l] = get(seen, l, 0) + 1
            return "$l #$(seen[l])"
        end
    end

    # source and detector names
    if src_labels === nothing
        s = sort(unique(source_index))
        src_labels = String[]
        for idx in eachindex(s)
            push!(src_labels, "S" * string(s[idx]))
        end
    end
    if det_labels === nothing
        d = sort(unique(detector_index))
        det_labels = String[]
        for idx in eachindex(d)
            push!(det_labels, "D" * string(d[idx]))
        end
    end
    opt_labels = vcat(src_labels, det_labels)

    # stimulus measurements
    stim_n = 0
    while true
        stim_n += 1
        if "$n_id/stim$stim_n/name" in keys(nirs)
            continue
        else
            break
        end
    end
    stim_n -= 1

    # stimulus groups (stim1 … stimN): one group per condition; data rows: onset, duration,
    # value (and optional additional columns)
    markers = DataFrame(
        :type => String[],
        :start => Float64[],
        :length => Float64[],
        :value => String[],
        :channel => Vector{String}[],
    )
    for s_idx = 1:(hrf ? 0 : stim_n)
        s_id = "stim$s_idx"
        stim_name = txt("$n_id/$s_id/name")
        k = "$n_id/$s_id/data"
        k in keys(nirs) || continue
        stim_data = nirs[k]
        stim_data isa AbstractVector && (stim_data = reshape(stim_data, :, 1))
        # a single event written as a column (some programs based on MATLAB)
        size(stim_data, 1) == 1 && size(stim_data, 2) >= 3 &&
            (stim_data = permutedims(stim_data))
        # an empty stimulus group (no events)
        (isempty(stim_data) || size(stim_data, 1) < 2) && continue
        for e_idx in axes(stim_data, 2)
            push!(
                markers,
                ("stim", stim_data[1, e_idx], stim_data[2, e_idx], stim_name, String[]),
            )
        end
    end
    if DataFrames.nrow(markers) > 0
        # onsets in TimeUnit; some devices write seconds with other units: if the scaled
        # onsets would be meaningless (all within the first sample)
        if t_scale != 1 && maximum(markers.start) * t_scale > 1 / sampling_rate
            markers.start .*= t_scale
            markers.length .*= t_scale
        end
        # relative to the first sample
        markers.start .-= t0
    end
    sort!(markers, :start)

    # auxiliary measurements
    aux_n = 0
    while true
        aux_n += 1
        if "$n_id/aux$aux_n/name" in keys(nirs)
            continue
        else
            break
        end
    end
    aux_n -= 1

    # every auxiliary stream (aux1 … auxN) is added as channel(s), if it is sampled like the data
    for aux_idx = 1:(hrf ? 0 : aux_n)
        a_id = "aux$aux_idx"
        k = "$n_id/$a_id/dataTimeSeries"
        k in keys(nirs) || continue
        aux_data = nirs[k]
        # one row per auxiliary channel, one column per sample
        aux_data = aux_data isa AbstractVector ? reshape(aux_data, 1, :) : aux_data
        size(aux_data, 2) != size(data, 2) && size(aux_data, 1) == size(data, 2) &&
            (aux_data = permutedims(aux_data))
        if size(aux_data, 2) != size(data, 2)
            _warn(
                "Auxiliary stream $a_id has a different number of samples than the data; skipped.",
            )
            continue
        end
        k = "$n_id/$a_id/name"
        aux_name = txt(k, "AUX$aux_idx")
        aux_unit = txt("$n_id/$a_id/dataUnit")
        data = vcat(data, aux_data)
        for row in axes(aux_data, 1)
            push!(clabels, size(aux_data, 1) == 1 ? aux_name : "$(aux_name)_$row")
            push!(data_type_label, "nirs_aux")
            push!(data_unit, aux_unit)
        end
    end

    data = reshape(data, size(data, 1), size(data, 2), :)
    # NeuroAnalyzer stores integer sampling rates (e.g. 12.5 Hz → upsampled to 25 Hz)
    # (the phase may jump by 360°: no interpolation)
    data, sampling_rate = _integer_rate(
        data, sampling_rate; nearest = findall(==("nirs_ph"), data_type_label),
    )
    time_pts = _time_axis(size(data, 2) * size(data, 3), sampling_rate)
    epoch_time = _time_axis(size(data, 2), sampling_rate; t0 = hrf ? t0 : 0.0)

    # locations
    pos2d = hcat(src_pos2d, detector_pos2d)
    pos3d = hcat(src_pos3d, detector_pos3d)
    if src_pos3d === nothing
        if src_pos2d === nothing
            _warn(
                "The data does not contain 3D nor 2D location information for the optode positions.",
            )
            x = zeros(length(opt_labels))
        else
            _warn(
                "The data only contains 2D location information for the optode positions.",
            )
            x = pos2d[1, :]
        end
    else
        x = pos3d[1, :]
    end
    if src_pos3d === nothing
        if src_pos2d === nothing
            y = zeros(length(opt_labels))
        else
            y = pos2d[2, :]
        end
    else
        y = pos3d[2, :]
    end
    if src_pos3d === nothing
        z = zeros(length(opt_labels))
    else
        z = pos3d[3, :]
    end
    # NeuroAnalyzer orientation (x: right, y: nose); some systems have x towards the nose
    coord_system = isnothing(coord_system) ? "" : coord_system
    lowercase(coord_system) == "other" && (coord_system = "")
    x, y = _bids_ras(Float64.(x), Float64.(y), coord_system)
    radius = zeros(length(opt_labels))
    theta = zeros(length(opt_labels))
    radius_sph = zeros(length(opt_labels))
    theta_sph = zeros(length(opt_labels))
    phi_sph = zeros(length(opt_labels))
    locs = DataFrame(
        :label => opt_labels,
        :loc_radius => radius,
        :loc_theta => theta,
        :loc_x => x,
        :loc_y => y,
        :loc_z => z,
        :loc_radius_sph => radius_sph,
        :loc_theta_sph => theta_sph,
        :loc_phi_sph => phi_sph,
    )
    _locs_convert!(locs; from = :cart, to = [:sph, :pol])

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
    r = _create_recording_nirs(;
        data_type = "nirs",
        file_name = file_name,
        file_type = file_type,
        recording = "",
        recording_date = recording_date,
        recording_time = recording_time,
        wavelengths = wavelengths,
        wavelength_index = wavelength_index,
        optode_pairs = opt_pairs,
        channel_type = data_type_label,
        channel_order = _sort_channels(data_type_label),
        clabels = clabels,
        units = data_unit,
        src_labels = src_labels,
        det_labels = det_labels,
        opt_labels = opt_labels,
        sampling_rate = sampling_rate,
        bad_channels = zeros(Bool, size(data, 1)),
        length_unit = string(length_unit),
    )

    hdr = _create_header(;
        subject = s,
        recording = r,
        notes = _header_notes(
            "Device" => strip(tag("ManufacturerName") * " " * tag("Model")),
            "Coordinate system" =>
                isnothing(coord_system_desc) ? "" : coord_system_desc,
            "Interpolated samples" => lost,
            "Data" => hrf ? "averaged (hemodynamic response functions)" : "",
        ),
    )

    history = String[]

    obj = NA.NEURO(hdr, history, markers, locs, time_pts, epoch_time, data)
    if !isempty(hrf_cond) && size(data, 3) == length(hrf_cond)
        obj.epochs[!, :condition] =
            [txt("$n_id/stim$c/name", string(c)) for c in hrf_cond]
        obj.epochs[!, :onset] .= NaN
        # one condition: an average; several: epochs, each of them is an average
        length(hrf_cond) == 1 && (obj.header.recording[:data_type] = "avg")
    end
    # coordinate system and unit of the optode positions
    DataFrames.nrow(obj.locs) > 0 && _set_locs_coord!(
        obj,
        coord_system,
        _locs_unit_name(string(obj.header.recording[:length_unit])),
    )

    _imported(obj)

    return obj
end

# optode labels: a vector, or a matrix (wavelength × optode) if the labels depend on the
# wavelength (e.g. "N1-A735", "N1-A850" → "N1-A")
function _snirf_labels(l, wavelengths::Vector{Float64})::Vector{String}
    l isa AbstractArray || return [string(l)]
    ndims(l) < 2 && return string.(vec(l))
    size(l, 1) == 1 && return string.(l[1, :])
    nm = [replace(string(w), r"\.0$" => "") for w in wavelengths]
    return map(eachcol(l)) do c
        b = [
            strip(chopsuffix(string(v), get(nm, k, "")), [' ', '_']) for
            (k, v) in enumerate(c)
        ]
        return string(allequal(b) && !isempty(b[1]) ? b[1] : c[1])
    end
end

# SNIRF data type labels → NeuroAnalyzer channel types
const _SNIRF_TYPES = Dict(
    # change in optical density, mean time of flight, variance, skewness
    "dod" => "nirs_od", "dmean" => "nirs_dmean", "dvar" => "nirs_dvar",
    "dskew" => "nirs_dskew",
    # absorption and scattering coefficients
    "mua" => "nirs_mua", "musp" => "nirs_musp",
    # oxy-, deoxy- and total hemoglobin, water, lipid, blood flow index
    "hbo" => "nirs_hbo", "hbr" => "nirs_hbr", "hbt" => "nirs_hbt",
    "h2o" => "nirs_h2o", "lipid" => "nirs_lipid", "bfi" => "nirs_bfi",
    # hemodynamic response functions of the above
    "hrf dod" => "nirs_hrf_dod", "hrf dmean" => "nirs_hrf_dmean",
    "hrf dvar" => "nirs_hrf_dvar", "hrf dskew" => "nirs_hrf_dskew",
    "hrf hbo" => "nirs_hrf_hbo", "hrf hbr" => "nirs_hrf_hbr",
    "hrf hbt" => "nirs_hrf_hbt", "hrf bfi" => "nirs_hrf_bfi",
)

# channel type from the SNIRF data type (0: not given), its label and the moment order (-1:
# not given)
function _snirf_type(dt::Integer, label::AbstractString, order::Integer)::String
    l = replace(lowercase(strip(label)), "_" => " ")
    haskey(_SNIRF_TYPES, l) && return _SNIRF_TYPES[l]
    # raw amplitude: continuous wave, frequency domain (AC), time domain (gated), and
    # their fluorescence
    dt in (1, 51, 101, 151, 201, 251) && return "nirs_int"
    # time domain: moments
    dt in (301, 351) &&
        return get(
            ["nirs_int", "nirs_dmean", "nirs_dvar", "nirs_dskew"],
            order + 1,
            "other",
        )
    # frequency domain: phase
    dt == 102 && return "nirs_ph"
    # diffuse correlation spectroscopy: blood flow index
    dt == 410 && return "nirs_bfi"
    # not given: raw intensity
    dt in (0, 99999) && isempty(l) && return "nirs_int"
    return "other"
end
