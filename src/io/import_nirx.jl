export import_nirx

"""
    import_nirx(file_name)

Load a NIRx recording (NIRStar: NIRScout, NIRSport; Aurora: NIRSport2) and return `NeuroAnalyzer.NEURO` object.

- signal: raw light intensity (`.wl1`, `.wl2`) of the source-detector pairs of the montage (`_probeInfo.mat`; if there is no montage: the channel mask of the header)
- saturated samples (NIRSport, NIRStar 15.3): the values of the `.nosatflags_wl1` and `.nosatflags_wl2` files are imported, the saturated segments are marked (type `BAD`, value `BAD_SATURATED`, channels of the source-detector pair)
- triggers: markers of type `stim` (NIRStar: `Events` of the header or the `.evt` file, Aurora: the `.tri` file)
- optode locations: `_probeInfo.mat` (cm)
- subject: `.inf` (NIRStar) or `_description.json` (Aurora)

# Arguments

- `file_name::String`: name of the file to load, should point to the `.hdr` file (Aurora: `_config.hdr`); the other files of the recording must be in the same folder

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`import_nirs()`, `import_snirf()`, `intensity2od()`

# References

1. https://nirx.net/file-formats
"""
function import_nirx(file_name::String)::NA.NEURO
    # validate
    isfile(file_name) ||
        throw(ArgumentError("File $file_name cannot be loaded."))
    detect_format(file_name) === :nirx ||
        throw(ArgumentError("$file_name is not NIRX file."))

    file_type = "NIRX"
    hdr = _nirx_header(file_name)
    # Aurora: "Version" instead of "NIRStar", other names of the fields
    aurora = !haskey(hdr, "nirstar") && haskey(hdr, "sampling rate")
    base = aurora ? replace(file_name, r"_config\.hdr$"i => "") : splitext(file_name)[1]
    field(k, default = "") = get(hdr, k, default)
    number(k) = tryparse(Float64, field(k))
    numbers(k) = parse.(Float64, split(field(k)))

    software = field(aurora ? "version" : "nirstar")
    device = field(aurora ? "device id" : "device")
    recording_date, recording_time = _nirx_datetime(
        aurora ? field("date") : field("date") * " " * field("time"),
    )
    sources = tryparse(Int64, field("sources"))
    detectors = tryparse(Int64, field("detectors"))
    # exact rate of the recording (converted to an integer rate after reading the data)
    sampling_rate_exact = number(aurora ? "sampling rate" : "samplingrate")
    any(isnothing, (sources, detectors, sampling_rate_exact)) && throw(
        ArgumentError(
            "The number of sources, detectors or the sampling rate is missing in $file_name.",
        ),
    )
    # (Aurora does not store the wavelengths; the devices use 760 and 850 nm)
    wavelengths = haskey(hdr, "wavelengths") ? numbers("wavelengths") : [760.0, 850.0]

    # subject and study
    subject_id = field("subject")
    subject = String[]
    study_type = ["", "", ""]
    if aurora
        subject_id = field("experiment_subject")
        if isfile(base * "_description.json")
            d = JSON.parsefile(base * "_description.json")
            isempty(subject_id) && (subject_id = string(get(d, "subject", "")))
            study_type[1] = string(get(d, "experiment", ""))
            study_type[3] = string(get(d, "remarks", ""))
        end
    elseif isfile(base * ".inf")
        inf = _nirx_header(base * ".inf")
        # "first name\0last name"
        subject = String.(split(get(inf, "name", ""), "\\0"))
        study_type = [
            get(inf, k, "") for
            k in ("study type", "experiment history", "additional notes")
        ]
    end

    # probe: montage and optodes
    probe_file = base * "_probeInfo.mat"
    isfile(probe_file) || throw(ArgumentError("File $probe_file cannot be loaded."))
    probe_info = _matread(probe_file)["probeInfo"]
    probes = probe_info["probes"]

    # source-detector pair of each column of the .wl files
    key_pairs = if aurora
        # "0-0, 0-1, …": pairs of the montage only (0-based)
        [parse.(Int64, split(p, "-")) .+ 1 for p in split(field("channel indices"), ",")]
    else
        # S-D-Key "s-d:column,…": all pairs
        k = [split(p, r"[-:]") for p in split(field("s-d-key"), ","; keepempty = false)]
        k = [parse.(Int64, v) for v in k]
        [v[1:2] for v in sort(k; by = v -> v[3])]
    end
    # columns of the pairs of the montage, in the order of the montage
    montage = get(probes, "index_c", nothing)
    cols = if montage isa AbstractMatrix && size(montage, 2) == 2 && !isempty(montage)
        c = [findfirst(==(Int64.(m)), key_pairs) for m in eachrow(montage)]
        any(isnothing, c) && _warn(
            "$(count(isnothing, c)) channel(s) of the montage are not in the data.",
        )
        Int64[k for k in c if !isnothing(k)]
    elseif haskey(hdr, "s-d-mask")
        mask = [parse.(Int64, split(r)) for r in split(hdr["s-d-mask"], "\n")]
        [k for (k, (sr_idx, dt_idx)) in enumerate(key_pairs) if mask[sr_idx][dt_idx] == 1]
    else
        collect(eachindex(key_pairs))
    end
    isempty(cols) && throw(ArgumentError("No channels of the montage in $file_name."))
    opt_pairs_wl = permutedims(reduce(hcat, key_pairs[cols]))

    # raw light intensity (V): one .wl file per wavelength, rows = time points, columns =
    # source-detector pairs
    read_wl(f) =
        Matrix{Float64}(
            CSV.read(
                f, DataFrame;
                header = false, delim = ' ', ignorerepeated = true, ntasks = 1,
                types = Float64, select = cols,
            ),
        )'
    wl = Matrix{Float64}[]
    saturated = nothing
    for idx in eachindex(wavelengths)
        isfile(base * ".wl$idx") ||
            throw(ArgumentError("File $(base).wl$idx cannot be loaded."))
    end
    # (the files are read in parallel)
    wl_tasks = [Threads.@spawn read_wl(base * ".wl$idx") for idx in eachindex(wavelengths)]
    for idx in eachindex(wavelengths)
        x = fetch(wl_tasks[idx])
        # saturated samples are NaN, their values are in the .nosatflags_wl file
        f = base * ".nosatflags_wl$idx"
        if isfile(f)
            sat = isnan.(x)
            saturated = isnothing(saturated) ? sat : saturated .| sat
            x = read_wl(f)
        end
        push!(wl, x)
    end
    allequal(size.(wl, 2)) ||
        throw(ArgumentError("The .wl files of $file_name have different lengths."))
    nirs_int = reduce(vcat, wl)
    pair_n = length(cols)
    wavelength_index = repeat(eachindex(wavelengths); inner = pair_n)
    opt_pairs = repeat(opt_pairs_wl, length(wavelengths))
    ch_n = size(nirs_int, 1)
    data_type_label = repeat(["nirs_int"], ch_n)
    data_unit = repeat(["V"], ch_n)
    data = reshape(nirs_int, ch_n, size(nirs_int, 2), 1)
    # NeuroAnalyzer stores integer sampling rates (e.g. 12.5 Hz → upsampled to 25 Hz)
    data, sampling_rate = _integer_rate(data, sampling_rate_exact)

    time_pts = _time_axis(size(data, 2), sampling_rate)
    epoch_time = time_pts

    # events (frames are 0-based)
    stim_frame = Int64[]
    stim_id = String[]
    if aurora
        # "time;frame;code" (_lsl.tri) or "time;frame;…;code;…" (.tri)
        tri = Base.filter(isfile, base .* [".tri", "_lsl.tri"])
        for l in (isempty(tri) ? String[] : readlines(tri[1]))
            v = split(strip(l), ";")
            length(v) >= 3 || continue
            push!(stim_frame, parse(Int64, v[2]))
            push!(stim_id, string(length(v) == 3 ? v[3] : v[5]))
        end
    elseif !isempty(field("events"))
        # [Markers] Events: "time  code  frame"
        for l in split(hdr["events"], "\n")
            v = split(l)
            push!(stim_id, string(round(Int64, parse(Float64, v[2]))))
            push!(stim_frame, round(Int64, parse(Float64, v[3])))
        end
    elseif isfile(base * ".evt")
        # "frame  bit1 … bit8": the trigger code is the binary value with bit1 as the lowest bit
        for l in readlines(base * ".evt")
            isempty(strip(l)) && continue
            v = parse.(Int64, split(strip(l)))
            push!(stim_frame, v[1])
            push!(stim_id, string(sum(v[i + 1] * 2^(i - 1) for i = 1:(length(v) - 1))))
        end
    end

    markers = DataFrame(
        # value: the condition (trigger) code, so that epochs can be selected by condition
        :type => repeat(["stim"], length(stim_id)),
        :start => stim_frame ./ sampling_rate_exact,
        :length => zeros(length(stim_id)),
        :value => stim_id,
        :channel => [String[] for _ = 1:length(stim_id)],
    )

    # optode labels from the probe (e.g. 10-20 positions); optodes without a label (e.g. the
    # detectors of short-separation channels) are named as in NIRx: S1, S2, … and D1, D2, …
    _opt_label(l, prefix, idx) =
        l isa AbstractString && !isempty(strip(l)) ? string(strip(l)) : "$prefix$idx"
    det_labels = [
        _opt_label(l, "D", idx) for
        (idx, l) in enumerate(probes["labels_d"][:])
    ]
    src_labels = [
        _opt_label(l, "S", idx) for
        (idx, l) in enumerate(probes["labels_s"][:])
    ]
    opt_labels = vcat(src_labels, det_labels)

    clabels = [
        string(src_labels[opt_pairs[idx, 1]]) *
        "_" *
        string(det_labels[opt_pairs[idx, 2]]) *
        " " *
        string(wavelengths[wavelength_index[idx]]) for idx = 1:ch_n
    ]
    clabels = replace.(clabels, ".0" => "")

    # saturated segments of each source-detector pair
    if !isnothing(saturated)
        for p = 1:pair_n
            sat = vcat(false, saturated[p, :], false)
            on = findall(diff(sat) .== 1)
            off = findall(diff(sat) .== -1)
            for (a, b) in zip(on, off)
                push!(
                    markers,
                    ("BAD", (a - 1) / sampling_rate_exact, (b - a) / sampling_rate_exact,
                        "BAD_SATURATED", clabels[p:pair_n:end]),
                )
            end
        end
        n_sat = count(any(saturated; dims = 1))
        n_sat > 0 && _info(
            "$n_sat samples with a saturated signal are marked (type: BAD).",
        )
        sort!(markers, :start)
    end

    src_pos2d = probes["coords_s2"]'
    src_pos3d = probes["coords_s3"]'
    detector_pos2d = probes["coords_d2"]'
    detector_pos3d = probes["coords_d3"]'

    # locations: 3D coordinates when available, otherwise the 2D layout
    pos2d = Float64.(hcat(src_pos2d, detector_pos2d))
    pos3d = Float64.(hcat(src_pos3d, detector_pos3d))
    if size(pos3d, 1) >= 3 && any(!iszero, pos3d)
        x, y, z = pos3d[1, :], pos3d[2, :], pos3d[3, :]
    elseif size(pos2d, 1) >= 2 && any(!iszero, pos2d)
        _warn("The data only contains 2D location information for the optode positions.")
        x, y = pos2d[1, :], pos2d[2, :]
        z = zeros(length(opt_labels))
    else
        _warn(
            "The data does not contain 3D nor 2D location information for the optode positions.",
        )
        x = zeros(length(opt_labels))
        y = zeros(length(opt_labels))
        z = zeros(length(opt_labels))
    end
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
        id = string(subject_id),
        first_name = isempty(subject) ? "" : subject[1],
        middle_name = "",
        last_name = length(subject) >= 2 ? subject[2] : "",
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
        recording = string(device),
        recording_date = recording_date,
        recording_time = recording_time,
        wavelengths = wavelengths,
        wavelength_index = wavelength_index,
        optode_pairs = opt_pairs,
        channel_type = data_type_label,
        channel_order = _sort_channels(data_type_label),
        clabels = clabels,
        units = data_unit,
        src_labels = string.(src_labels),
        det_labels = string.(det_labels),
        opt_labels = opt_labels,
        sampling_rate = sampling_rate,
        bad_channels = zeros(Bool, size(data, 1)),
        # optode coordinates of NIRx probe files (probeInfo.mat) are in cm
        length_unit = "cm",
    )

    hdr = _create_header(;
        subject = s,
        recording = r,
        notes = _header_notes(
            (aurora ? "Aurora" : "NIRStar") => software,
            "Study type" => study_type[1], "Experiment history" => study_type[2],
            "Notes" => study_type[3], "Experiment notes" => field("notes"),
            "Head model" => string(get(probe_info, "headmodel", "")),
        ),
    )

    history = String[]

    obj = NA.NEURO(hdr, history, markers, locs, time_pts, epoch_time, data)
    # unit of the optode positions (system unknown)
    DataFrames.nrow(obj.locs) > 0 && _set_locs_coord!(
        obj,
        "",
        _locs_unit_name(string(obj.header.recording[:length_unit])),
    )

    _imported(obj)

    return obj
end

"""
    _nirx_header(file_name)

Read a NIRx header file (`.hdr`, `.inf`; UTF-8 or Latin-1): the values of its fields without quotes. Tables (`Name="#` … `#"`) are the rows joined by newlines.

# Returns

- `Dict{String, String}`: keys: field names in lower case
"""
function _nirx_header(file_name::String)::Dict{String, String}
    b = read(file_name)
    txt = String(copy(b))
    isvalid(txt) || (txt = String(Char.(b)))
    lines = split(replace(chopprefix(txt, "\ufeff"), "\r" => ""), "\n")
    out = Dict{String, String}()
    k = 1
    while k <= length(lines)
        m = match(r"^([^=\[\]\"]+)=(.*)$", lines[k])
        k += 1
        isnothing(m) && continue
        key, v = lowercase(strip(m[1])), string(strip(m[2]))
        if startswith(v, "\"") && (length(v) == 1 || !endswith(v, "\""))
            # value in several lines
            while k <= length(lines) && !endswith(rstrip(lines[k]), "\"")
                v *= "\n" * lines[k]
                k += 1
            end
            k <= length(lines) && (v *= "\n" * rstrip(lines[k]))
            k += 1
        elseif isempty(v) && key == "channel indices" && k <= length(lines)
            # (Aurora: the value is in the next line)
            v = string(strip(lines[k]))
            k += 1
        end
        v = strip(v, '"')
        startswith(v, "#") && (v = strip(strip(v, '#')))
        haskey(out, key) || (out[key] = string(v))
    end
    return out
end

# month abbreviations in the languages of NIRStar (English, German, French, Italian,
# Spanish; without accents), first letters
const _NIRX_MONTHS = [
    ("jan", "gen", "ene"), ("feb", "fev"), ("mar", "mae", "mrz"), ("apr", "avr", "abr"),
    ("may", "mai", "mag"), ("jun", "juin", "giu"), ("jul", "juil", "lug"),
    ("aug", "aou", "ago"), ("sep", "set"), ("oct", "okt", "ott"), ("nov",),
    ("dec", "dez", "dic"),
]

# date ("yyyy-mm-dd"; as in the file if it cannot be read) and time ("HH:MM:SS") of a NIRx
# header, e.g. "Sun, Oct 27, 2019 13:53:34.209", "mer. 2 déc. 2020 17:04:21.750",
# "2021-10-01 17:27:02.253134"
function _nirx_datetime(s::AbstractString)::Tuple{String, String}
    m = match(r"(\d{1,2}:\d{2}:\d{2})(\.\d+)?\s*$", s)
    time = isnothing(m) ? "" : string(m[1])
    d = strip(isnothing(m) ? s : s[1:prevind(s, m.offset)])
    iso(y, mo, dd) = join((y, lpad(mo, 2, '0'), lpad(dd, 2, '0')), "-")
    m = match(r"(\d{4})[-年]\s*(\d{1,2})[-月]\s*(\d{1,2})", d)
    isnothing(m) || return (iso(m[1], m[2], m[3]), time)
    y = match(r"\b(\d{4})\b", d)
    dd = match(r"\b(\d{1,2})\b", d)
    if !isnothing(y) && !isnothing(dd)
        t = lowercase(Base.Unicode.normalize(d; stripmark = true))
        for w in reverse(split(t, r"[^a-z]+"; keepempty = false))
            mo = findfirst(a -> any(startswith(w, x) for x in a), _NIRX_MONTHS)
            isnothing(mo) || return (iso(y[1], mo, dd[1]), time)
        end
    end
    return (string(d), time)
end
