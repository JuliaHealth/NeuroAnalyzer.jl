export import_nirs

"""
    import_nirs(file_name)

Load a Homer3-compatible NIRS file and return a `NeuroAnalyzer.NEURO` object.

The NIRS format is a MATLAB `.mat` file containing raw intensity data (`d`), a time vector (`t`), a probe structure (`SD`), stimulus onset matrix (`s`), and optional auxiliary channels (`aux`).

# Arguments

- `file_name::String`: path to the `.nirs` file

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`import_snirf()`, `import_nirx()`, `intensity2od()`

# References

1. https://github.com/BUNPC/Homer3/wiki/HOMER3-file-formats
"""
function import_nirs(file_name::String)::NA.NEURO
    # validate
    isfile(file_name) ||
        throw(ArgumentError("File $file_name cannot be loaded."))
    detect_format(file_name) === :nirs ||
        throw(ArgumentError("$file_name is not an NIRS file."))

    nirs = try
        _matread(file_name)
    catch e
        throw(ArgumentError("File $file_name cannot be loaded: $e"))
    end

    "d" in keys(nirs) || throw(ArgumentError("$file_name is missing required 'd' field."))
    "t" in keys(nirs) || throw(ArgumentError("$file_name is missing required 't' field."))

    file_type = "NIRS"

    # ------------------------------------------------------------------ #
    # time axis                                                          #
    # ------------------------------------------------------------------ #
    # raw time stamps (used for the stimulus onsets); the regular time axis is built below
    time_pts = Float64.(nirs["t"][:])
    length(time_pts) >= 2 ||
        throw(ArgumentError("$file_name must contain at least 2 time points."))
    time_pts .-= time_pts[1]
    # mean step is more robust than the first step alone
    sampling_rate_exact = (length(time_pts) - 1) / time_pts[end]

    # ------------------------------------------------------------------ #
    # probe geometry                                                     #
    # ------------------------------------------------------------------ #
    probes = nirs["SD"]
    meas = Int.(probes["MeasList"]) # ch_n × 4
    ch_n = size(meas, 1)

    # columns: 1=source index, 2=detector index, 3=unused, 4=wavelength index
    opt_pairs = meas[:, 1:2]
    wavelengths = Float64.(probes["Lambda"][:])
    wavelength_index = meas[:, 4]

    # optode labels: sources first, then detectors
    n_src = Int(probes["nSrcs"])
    n_det = Int(probes["nDets"])
    src_labels = ["S$i" for i = 1:n_src]
    det_labels = ["D$i" for i = 1:n_det]
    opt_labels = vcat(src_labels, det_labels)

    # channel labels: "S<src>_D<det> <wavelength_nm>"
    clabels = [
        replace(
            "S$(meas[i, 1])_D$(meas[i, 2]) $(wavelengths[wavelength_index[i]])",
            ".0" => "",
        )
        for i = 1:ch_n
    ]

    # ------------------------------------------------------------------ #
    # signal data (intensity, raw)                                       #
    # ------------------------------------------------------------------ #
    data = Matrix(nirs["d"]') # (ch_n × n_samples)
    ch_type = repeat(["nirs_int"], ch_n)
    data_unit = repeat(["V"], ch_n)

    # ------------------------------------------------------------------ #
    # stimuli → markers                                                   #
    # ------------------------------------------------------------------ #
    stim_raw = nirs["s"]
    markers = if all(iszero, stim_raw)
        DataFrame(
            :type => String[],
            :start => Float64[],
            :length => Float64[],
            :value => String[],
            :channel => Vector{String}[],
        )
    else
        stim = ndims(stim_raw) == 1 ? reshape(stim_raw, :, 1) : Matrix(stim_raw)
        s_n = size(stim, 2)
        df = DataFrame(
            :type => String[],
            :start => Float64[],
            :length => Float64[],
            :value => String[],
            :channel => Vector{String}[],
        )
        for col = 1:s_n
            # onsets (single samples), or blocks of samples of the same value: their duration
            s = stim[:, col]
            i = 1
            while i <= length(s)
                j = i
                while j < length(s) && s[j + 1] == s[i]
                    j += 1
                end
                if !iszero(s[i])
                    len = j == i ? 0.0 : (j - i + 1) / sampling_rate_exact
                    # value: the condition (column of the stimulus matrix)
                    push!(df, ("stim", time_pts[i], len, string(col), String[]))
                end
                i = j + 1
            end
        end
        df
    end

    # ------------------------------------------------------------------ #
    # auxiliary channels                                                 #
    # ------------------------------------------------------------------ #
    # samples × channels (or a vector); Aurora: samples × motion sensors (accelerometer and
    # gyroscope of each device) × axes (x, y, z)
    aux = get(nirs, "aux", zeros(0, 0))
    aux isa Number && (aux = fill(aux, 1, 1))
    aux_labels = ["AUX$i" for i in axes(aux, 2)]
    if ndims(aux) == 3
        aux_labels = ["AUX$(i)_$j" for j in axes(aux, 3) for i in axes(aux, 2)]
        aux = reshape(aux, size(aux, 1), :)
    end
    ndims(aux) == 1 && (aux = reshape(aux, :, 1))
    aux = permutedims(Float64.(aux))
    if length(aux) > 0 && size(aux, 2) != size(data, 2)
        _warn(
            "The auxiliary channels have a different number of samples than the data; skipped.",
        )
    elseif length(aux) > 0
        data = vcat(data, aux)
        for i in axes(aux, 1)
            push!(clabels, aux_labels[i])
            push!(ch_type, "nirs_aux")
            push!(data_unit, "")
        end
    end

    data = reshape(data, size(data, 1), size(data, 2), 1)
    # NeuroAnalyzer stores integer sampling rates (e.g. 12.5 Hz → upsampled to 25 Hz)
    data, sampling_rate = _integer_rate(data, sampling_rate_exact)
    time_pts = _time_axis(size(data, 2), sampling_rate)
    epoch_time = time_pts

    # ------------------------------------------------------------------ #
    # optode locations                                                   #
    # SrcPos/DetPos are (n × 3) in the file; transpose to (3 × n)        #
    # ------------------------------------------------------------------ #
    src_pos = Matrix(probes["SrcPos"]') # 3 × n_src
    det_pos = Matrix(probes["DetPos"]') # 3 × n_det
    pos3d = hcat(src_pos, det_pos) # 3 × (n_src + n_det)
    x = Float64.(pos3d[1, :])
    y = Float64.(pos3d[2, :])
    z = Float64.(pos3d[3, :])

    n_opt = length(opt_labels)
    locs = DataFrame(
        :label => opt_labels,
        :loc_radius => zeros(n_opt),
        :loc_theta => zeros(n_opt),
        :loc_x => x,
        :loc_y => y,
        :loc_z => z,
        :loc_radius_sph => zeros(n_opt),
        :loc_theta_sph => zeros(n_opt),
        :loc_phi_sph => zeros(n_opt),
    )
    _locs_convert!(locs; from = :cart, to = [:sph, :pol])

    # ------------------------------------------------------------------ #
    # assemble NEURO object                                               #
    # ------------------------------------------------------------------ #
    s = _create_subject(;
        id = "", first_name = "",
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
        recording = "", recording_date = "", recording_time = "",
        wavelengths = wavelengths,
        wavelength_index = wavelength_index,
        optode_pairs = opt_pairs,
        channel_type = ch_type,
        channel_order = _sort_channels(ch_type),
        clabels = clabels,
        units = data_unit,
        src_labels = src_labels,
        det_labels = det_labels,
        opt_labels = opt_labels,
        sampling_rate = sampling_rate,
        bad_channels = zeros(Bool, size(data, 1)),
        length_unit = string(get(probes, "SpatialUnit", "")),
    )
    hdr = _create_header(; subject = s, recording = r)

    obj = NA.NEURO(hdr, String[], markers, locs, time_pts, epoch_time, data)
    # unit of the optode positions (system unknown)
    DataFrames.nrow(obj.locs) > 0 && _set_locs_coord!(
        obj,
        "",
        _locs_unit_name(string(obj.header.recording[:length_unit])),
    )

    _imported(obj)

    return obj
end
