export import_boxy

# text files of BOXY, the recording program of the ISS fNIRS systems (Imagent):
# - header: sections "#NAME", the values are before their names ("8  Detector Channels")
# - "#DATA BEGINS", names of the columns, one line per sample (parsed files; columns "A-AC1",
#   "A-DC1", "A-Ph1": detector A, light source 1) or one line per light source ("exmux"; not
#   parsed files; columns "A-AC", "A-DC", "A-Ph", the other columns are only in the first line of
#   the sample), "#DATA ENDS"
# "External MUX channels" are the light sources, switched on one after another.

"""
    import_boxy(file_name; <keyword arguments>)

Load a frequency-domain fNIRS recording of an ISS system (Imagent), saved as text by the BOXY program (`.txt`, versions 0.40 and 0.84), and return a `NeuroAnalyzer.NEURO` object.

- signals of each pair of a light source and a detector: mean intensity (DC; channels of type `nirs_int`, e.g. `S1_D1 830`), amplitude of the modulated light (AC; `nirs_ac`, e.g. `S1_D1 AC 830`) and its phase in degrees (`nirs_ph`, e.g. `S1_D1 Ph 830`); signals excluded from the file are not imported
- both layouts of the file (light sources "parsed" and "not parsed") are supported
- light sources: every light source (external MUX channel) of the system emits one wavelength. The file does not describe which light sources are at the same place, so each one is a separate source, unless `sources` is given; it is necessary for `od2conc()` and `nirs_quality()`
- calibration: the signals are imported as they are in the file; the header notes tell if the file is calibrated
- events of the digital input (`digaux`): markers of type `stim`, the value is the value of the input, the duration is the time for which it did not change; marks: value `mark` and the number of the mark
- analog inputs (`aux-1`, …): channels of type `nirs_aux`
- sampling rates that are not integers: the signals are resampled (e.g. 79.4722 Hz to 79 Hz), the phase by the nearest sample; the duration is kept
- the file contains no optode positions: all positions are 0; the source-detector distances given in the file are saved in the header notes

# Arguments

- `file_name::String`: name of the file to load
- `sources::Vector{Int64}=Int64[]`: number of the source of each light source, e.g. `[1, 1, 2, 2]`: light sources 1 and 2 (two wavelengths) are at the same place
- `wavelengths::Vector{<:Real}=Float64[]`: wavelength of each light source in nm, by default as in the file (not given in the files of version 0.40)

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`import_recording()`, `import_snirf()`, `intensity2od()`, `od2conc()`

# Examples

```julia
nirs = import_boxy("recording.txt")
# 8 light sources at 4 places
nirs = import_boxy("recording.txt"; sources = [1, 1, 2, 2, 3, 3, 4, 4])
```
"""
function import_boxy(
    file_name::String;
    sources::Vector{Int64} = Int64[],
    wavelengths::Vector{<:Real} = Float64[],
)::NA.NEURO
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    _is_boxy(open(io -> read(io, 256), file_name)) ||
        throw(ArgumentError("$file_name is not a text file of the BOXY program."))

    f = _boxy_read(file_name)
    n = size(f.data, 2)
    n > 1 || throw(ArgumentError("$file_name contains less than 2 samples."))
    light_n = maximum(c.light for c in f.columns)
    isempty(sources) || length(sources) == light_n ||
        throw(
            ArgumentError("sources must contain $light_n numbers (one per light source)."),
        )
    all(>(0), sources) || throw(ArgumentError("sources must be > 0."))
    isempty(wavelengths) || length(wavelengths) == light_n ||
        throw(
            ArgumentError(
                "wavelengths must contain $light_n values (one per light source).",
            ),
        )
    all(>(0), wavelengths) || throw(ArgumentError("wavelengths must be > 0."))

    # optodes
    src_of = isempty(sources) ? collect(1:light_n) : sources
    src_no = sort!(unique(src_of))
    src_labels = ["S$k" for k in src_no]
    det_labels = ["D$k" for k = 1:maximum(c.det for c in f.columns)]
    opt_n = length(src_labels) + length(det_labels)

    # wavelength of a channel (0: not known; it may be different for each detector)
    ch_wl = [
        Float64(
            isempty(wavelengths) ? get(f.wl, (c.det, c.light), 0.0) : wavelengths[c.light],
        )
        for c in f.columns
    ]
    wl = sort!(unique(w for w in ch_wl if w > 0))

    # channels: intensity, amplitude and phase, each by detector and light source
    types = ["DC" => "nirs_int", "AC" => "nirs_ac", "PH" => "nirs_ph"]
    p = sortperm(
        f.columns;
        by = c -> (findfirst(==(c.signal), first.(types)), c.det, c.light),
    )
    cols = f.columns[p]
    ch_wl = ch_wl[p]
    ch_type = [Dict(types)[c.signal] for c in cols]
    clabels = map(eachindex(cols)) do k
        c = cols[k]
        l = "S$(src_of[c.light])_$(det_labels[c.det])"
        c.signal == "DC" || (l *= " " * _SNIRF_LABELS[ch_type[k]])
        ch_wl[k] > 0 && (l *= " " * replace(string(ch_wl[k]), r"\.0$" => ""))
        return l
    end
    allunique(clabels) || throw(
        ArgumentError(
            "Light sources of the same wavelength cannot be at the same place, check sources and wavelengths.",
        ),
    )
    opt_pairs =
        [j == 1 ? findfirst(==(src_of[c.light]), src_no) : c.det for c in cols, j = 1:2]
    units = [Dict("DC" => "a.u.", "AC" => "a.u.", "PH" => "°")[c.signal] for c in cols]
    data = vcat(f.data[p, :], f.aux)
    append!(clabels, f.aux_names)
    append!(ch_type, fill("nirs_aux", length(f.aux_names)))
    append!(units, fill("", length(f.aux_names)))
    ch_n = length(clabels)

    # events: values other than 0 that do not change
    markers = DataFrame(
        :type => String[], :start => Float64[], :length => Float64[],
        :value => String[],
        :channel => Vector{String}[],
    )
    for (x, name) in ((f.digaux, ""), (f.mark, "mark "))
        k = 1
        while k <= length(x)
            k2 = something(findnext(!=(x[k]), x, k), length(x) + 1)
            len = k2 - k > 1 ? (k2 - k) / f.fs : 0.0
            x[k] == 0 ||
                push!(markers, ("stim", (k - 1) / f.fs, len, "$name$(x[k])", String[]))
            k = k2
        end
    end
    sort!(markers, :start)

    # (the phase may jump by 360°: no interpolation; kmax: the rate in the file is rounded, large
    # factors would not make it more accurate)
    data, sampling_rate = _integer_rate(
        reshape(data, ch_n, n, 1), f.fs; kmax = 4,
        nearest = findall(==("nirs_ph"), ch_type),
    )

    zero_col() = zeros(opt_n)
    locs = DataFrame(
        :label => vcat(src_labels, det_labels),
        :loc_radius => zero_col(), :loc_theta => zero_col(),
        :loc_x => zero_col(), :loc_y => zero_col(), :loc_z => zero_col(),
        :loc_radius_sph => zero_col(), :loc_theta_sph => zero_col(),
        :loc_phi_sph => zero_col(),
    )

    s = _create_subject(;
        id = "", first_name = "", middle_name = "", last_name = "",
        head_circumference = -1, nasion_inion = -1, tragus_tragus = -1,
        handedness = "", weight = -1, height = -1,
    )
    r = _create_recording_nirs(;
        data_type = "nirs",
        file_name = file_name,
        file_type = "BOXY",
        recording = "",
        recording_date = "",
        recording_time = "",
        wavelengths = wl,
        wavelength_index = [w > 0 ? findfirst(==(w), wl) : 0 for w in ch_wl],
        optode_pairs = opt_pairs,
        channel_type = ch_type,
        channel_order = _sort_channels(ch_type),
        clabels = clabels,
        units = units,
        src_labels = src_labels,
        det_labels = det_labels,
        opt_labels = vcat(src_labels, det_labels),
        sampling_rate = sampling_rate,
        bad_channels = zeros(Bool, ch_n),
        length_unit = "",
    )

    # distances: one value, if it is the same for all pairs
    d = [
        "S$(src_of[l])_D$k" => v for ((k, l), v) in sort!(collect(f.distance); by = first)
    ]
    dist = if isempty(d)
        ""
    elseif allequal(last.(d))
        string(d[1][2])
    else
        join(["$k $v" for (k, v) in unique(d)], ", ")
    end
    obj = NA.NEURO(
        _create_header(;
            subject = s,
            recording = r,
            notes = _header_notes(
                "Program version" => f.version,
                "Calibration" =>
                    isnothing(f.calibrated) ? "" :
                    f.calibrated ? "applied" : "not applied",
                "Source-detector distance (cm)" => dist,
                "Light sources" =>
                    isempty(sources) ? "" :
                    join(["$k: S$v" for (k, v) in enumerate(sources)], ", "),
            ),
        ),
        String[],
        markers,
        locs,
        _time_axis(size(data, 2), sampling_rate),
        _time_axis(size(data, 2), sampling_rate),
        data,
    )
    _set_locs_coord!(obj, "", "")
    _imported(obj)
    return obj
end

# is it a text file of the BOXY program
_is_boxy(b::AbstractVector{UInt8})::Bool = _hasprefix(b, "BOXY.EXE:")

"""
    _boxy_read(file_name)

Contents of a text file of the BOXY program.

# Returns

- `NamedTuple`:
    - `version::String`: version of the program
    - `fs::Float64`: sampling rate in Hz
    - `calibrated::Union{Nothing, Bool}`: is the calibration applied to the signals, `nothing`: not given
    - `columns`: signals: number of the detector `det`, number of the light source `light`, `signal` (`DC`, `AC`, `PH`)
    - `data::Matrix{Float64}`: signals × samples
    - `aux_names::Vector{String}`, `aux::Matrix{Float64}`: analog inputs
    - `digaux::Vector{Int64}`, `mark::Vector{Int64}`: digital input and marks of each sample, empty: not in the file
    - `wl::Dict{Tuple{Int64, Int64}, Float64}`, `distance::Dict{Tuple{Int64, Int64}, Float64}`: wavelength (nm) and distance (cm) of each detector and light source, empty: not given
"""
function _boxy_read(
    file_name::String,
)::@NamedTuple{
    version::String,
    fs::Float64,
    calibrated::Union{Nothing, Bool},
    columns::Vector{@NamedTuple{det::Int64, light::Int64, signal::String}},
    data::Matrix{Float64},
    aux_names::Vector{String},
    aux::Matrix{Float64},
    digaux::Vector{Int64},
    mark::Vector{Int64},
    wl::Dict{Tuple{Int64, Int64}, Float64},
    distance::Dict{Tuple{Int64, Int64}, Float64},
}
    unsupported(x) = throw(
        ArgumentError(
            "BOXY files with $x ($file_name) are not supported; please send this file to adam.wysokinski@neuroanalyzer.org",
        ),
    )
    l = String.(split(replace(read(file_name, String), "\r\n" => "\n"), '\n'))
    c = findfirst(startswith("#DATA BEGINS"), l)
    isnothing(c) && throw(ArgumentError("$file_name contains no signals."))
    hdr = filter(!isempty ∘ strip, l[1:(c - 1)])
    c = findnext(!isempty ∘ strip, l, c + 1)
    e = something(findfirst(startswith("#DATA ENDS"), l), length(l) + 1)
    (isnothing(c) || c >= e) && throw(ArgumentError("$file_name contains no signals."))

    # header: "8  Detector Channels", "FALSE -- Waveform Calibration Values NOT applied."
    function value(name)
        k = findfirst(x -> occursin(name, x), hdr)
        return isnothing(k) ? "" : String(first(split(hdr[k])))
    end
    m = match(r"Version\s+(\S+)", hdr[1])
    version = isnothing(m) ? "" : String(m[1])
    # ("Updata" in version 0.40)
    fs = tryparse(Float64, value(r"Updat[ae] Rate \(Hz\)"))
    (isnothing(fs) || fs <= 0) &&
        throw(ArgumentError("$file_name: the sampling rate is not given."))
    light_n = tryparse(Int64, value("External MUX Channels"))
    cal = value("Waveform Calibration Values")

    # columns
    fields(x) = strip.(split(rstrip(x, '\t'), '\t'))
    names = fields(l[c])
    col(name) = findfirst(==(name), names)
    i_mux = col("exmux")
    det = String[]
    columns = @NamedTuple{det::Int64, light::Int64, signal::String}[]
    idx = Int64[]
    for (k, x) in enumerate(names)
        m = match(r"^([A-Z]+)-(AC|DC|Ph)(\d*)$", x)
        isnothing(m) && continue
        isempty(m[3]) == isnothing(i_mux) && unsupported("the column $x")
        m[1] in det || push!(det, m[1])
        push!(
            columns,
            (
                det = findfirst(==(m[1]), det),
                light = isempty(m[3]) ? 0 : parse(Int64, m[3]),
                signal = uppercase(m[2]),
            ),
        )
        push!(idx, k)
    end
    isempty(columns) && throw(ArgumentError("$file_name contains no signals."))
    i_aux = findall(x -> occursin(r"^aux-\d+$", x), names)
    i_dig, i_mark = col("digaux"), col("mark")

    # table of the signals; the lines after the first line of a sample are shorter
    rows = [k for k = (c + 1):(e - 1) if !isempty(strip(l[k]))]
    extra = vcat(i_aux, [k for k in (i_dig, i_mark) if !isnothing(k)])
    need = vcat(idx, extra, isnothing(i_mux) ? Int64[] : [i_mux])
    x = fill(NaN, length(names), length(rows))
    for (k, r) in enumerate(rows)
        v = fields(l[r])
        for i in need
            i <= length(v) && (x[i, k] = something(tryparse(Float64, v[i]), NaN))
        end
    end

    if isnothing(i_mux)
        first_row = collect(eachindex(rows))
        data = x[idx, :]
    else
        isnothing(light_n) &&
            (light_n = Int64(maximum(filter(!isnan, x[i_mux, :]); init = 1)))
        n = length(rows) ÷ light_n
        n * light_n == length(rows) ||
            _warn("The last sample is not complete: not imported.")
        x[i_mux, 1:(n * light_n)] == repeat(1:light_n, n) ||
            unsupported("missing light sources")
        first_row = collect(1:light_n:(n * light_n))
        # signals of all light sources: columns × light sources
        data = reshape(x[idx, 1:(n * light_n)], length(idx) * light_n, n)
        columns = [
            (det = q.det, light = k, signal = q.signal) for k = 1:light_n for q in columns
        ]
    end
    all(!isnan, data) && all(!isnan, x[extra, first_row]) || throw(
        ArgumentError(
            "$file_name: some lines are not complete or contain values that are not numbers.",
        ),
    )

    # sections of the header with one table per detector: rows of values, one per light source
    function table(section, row)
        local k, m, v
        out = Dict{Tuple{Int64, Int64}, Float64}()
        k = findfirst(startswith(section), hdr)
        d = nothing
        while !isnothing(k) && k < length(hdr)
            k += 1
            startswith(hdr[k], '#') && break
            m = match(r"^([A-Z]+)\s*=\s*Detector Channel", hdr[k])
            if !isnothing(m)
                d = findfirst(==(m[1]), det)
                continue
            end
            v = fields(hdr[k])
            isempty(row) || (v[1] == row ? popfirst!(v) : continue)
            y = tryparse.(Float64, v)
            (isnothing(d) || any(isnothing, y)) && continue
            for (j, a) in enumerate(y)
                out[(d, j)] = a
            end
        end
        return out
    end
    # wavelengths: table "index, wavelength, …"; the light sources give the index (from 0)
    wls = Dict{Int64, Float64}()
    k = findfirst(startswith("Wavelength Index"), hdr)
    while !isnothing(k) && k < length(hdr)
        k += 1
        v = tryparse.(Float64, fields(hdr[k]))
        (length(v) < 2 || isnothing(v[1]) || isnothing(v[2])) && break
        wls[round(Int64, v[1])] = v[2]
    end
    wl = Dict(
        q => get(wls, round(Int64, i) + 1, 0.0) for
        (q, i) in table("#ADDITIONAL SIGNAL INFORMATION", "wavelength ind.")
    )

    ints(i) = isnothing(i) ? Int64[] : round.(Int64, x[i, first_row])
    return (
        version = version,
        fs = fs,
        calibrated = isempty(cal) ? nothing : cal == "TRUE",
        columns = columns,
        data = data,
        aux_names = String.(names[i_aux]),
        aux = x[i_aux, first_row],
        digaux = ints(i_dig),
        mark = ints(i_mark),
        wl = wl,
        distance = table("#DISTANCE SETTINGS", ""),
    )
end
