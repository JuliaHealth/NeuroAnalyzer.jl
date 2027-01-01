export import_hitachi

# text files of the Hitachi optical topography systems (ETG-4000, ETG-7000; "HBA" files):
# - header (missing in files edited by the user): lines "name,value(s)" between "Header" and "Data"
# - names of the columns: "Probe1(Oxy)", CH1, CH2, …, Mark, [Time, BodyMovement, RemovalMark, PreScan]
# - one line per sample
# Signals (Oxy, Deoxy, Total) and probes are saved in separate files, e.g. "x_HBA_Probe1_Oxy.csv".

"""
    import_hitachi(file_name; <keyword arguments>)

Load a hemoglobin recording of a Hitachi optical topography system (ETG-4000, ETG-7000; `.csv`) and return a `NeuroAnalyzer.NEURO` object.

- signals: concentration changes of oxygenated (channels of type `nirs_hbo`), deoxygenated (`nirs_hbr`) and total hemoglobin (`nirs_hbt`), converted from mM·mm to μM·mm (the unit of `od2conc()`)
- the signals and the probes of a recording are in separate files, e.g. `x_HBA_Probe1_Oxy.csv`, `x_HBA_Probe1_Deoxy.csv`, `x_HBA_Probe2_Oxy.csv`: all files of the recording in the same folder are imported, `file_name` may be any of them
- channels: channel `k` of the system is a pair of a source and a detector of the probe (`3x3`, `3x5`, `3x11`, `4x4`), e.g. `S1_D1 HbO`; the numbers of the channels are saved in the header notes. If the probe is not known, channel `k` is named `Sk_Dk`
- optode locations: the grid of the probe (2D, distances of 30 mm; first channel: top left), next to each other if there are several grids. The place of the probe on the head is not in the file: the grid is centered, its orientation is that of the display of the system. No positions if the probe is not known
- marks: markers of type `stim`, the value is the mark
- samples marked by the system as body movement or removed: markers of type `BAD` (values `BAD_MOVEMENT`, `BAD_REMOVED`)
- channels excluded by the user (`Exception Ch`) are marked as bad

Files with the raw light intensity (`MES`) are not supported: export the hemoglobin signals.

# Arguments

- `file_name::String`: name of the file to load
- `probe::String=""`: probe of a file without the header, e.g. `"3x5"` (rows x columns of optodes); by default 22 channels: `3x5`, 52 channels: `3x11`
- `sampling_rate::Real=10`: sampling rate in Hz of a file without the header

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`import_recording()`, `import_snirf()`, `od2conc()`

# Examples

```julia
nirs = import_hitachi("recording_HBA_Probe1_Oxy.csv")
```
"""
function import_hitachi(
    file_name::String;
    probe::String = "",
    sampling_rate::Real = 10,
)::NA.NEURO
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    sampling_rate > 0 || throw(ArgumentError("sampling_rate must be > 0."))
    isempty(probe) || occursin(r"^\d+x\d+$", probe) ||
        throw(ArgumentError("probe must be rows x columns, e.g. \"3x5\"."))
    _is_hitachi(open(io -> read(io, 256), file_name)) ||
        throw(ArgumentError("$file_name is not a file of a Hitachi ETG system."))

    main = _hitachi_read(file_name)
    files = [main]
    for f in _hitachi_files(file_name)
        x = _hitachi_read(f)
        any(y -> (y.probe, y.type) == (x.probe, x.type), files) && continue
        if size(x.data, 2) != size(main.data, 2) || x.mark != main.mark
            _warn("$f has other samples or marks than $file_name: not imported.")
            continue
        end
        push!(files, x)
    end
    order = ["nirs_hbo", "nirs_hbr", "nirs_hbt"]
    sort!(files; by = f -> (findfirst(==(f.type), order), f.probe))
    hdr = main.header
    field(k) = get(hdr, k, "")

    period = tryparse(Float64, field("sampling period[s]"))
    fs = isnothing(period) || period <= 0 ? Float64(sampling_rate) : 1 / period
    isempty(hdr) && _info(
        "The file has no header; sampling rate: $fs Hz (use the sampling_rate argument to change it)",
    )

    # optodes of each probe
    probes = sort!(unique(f.probe for f in files))
    src = NamedTuple{(:x, :y), NTuple{2, Float64}}[]
    det = NamedTuple{(:x, :y), NTuple{2, Float64}}[]
    pairs = Dict{Int64, Matrix{Int64}}()
    known = true
    x0 = 0.0
    names = String[]
    for p in probes
        f = files[findfirst(x -> x.probe == p, files)]
        ch_n = size(f.data, 1)
        mode = get(f.header, "mode", "")
        isempty(mode) && (mode = isempty(probe) ? _hitachi_probe(ch_n) : probe)
        g = _hitachi_grid(mode, ch_n)
        if isnothing(g)
            known = false
            _warn(
                "Probe $p ($ch_n channels, $(isempty(mode) ? "type not known" : mode)): the source-detector pairs are not known.",
            )
            g = (
                src = fill((x = 0.0, y = 0.0), ch_n),
                det = fill((x = 0.0, y = 0.0), ch_n),
                pairs = hcat(1:ch_n, 1:ch_n),
            )
        else
            push!(names, mode)
        end
        pairs[p] = g.pairs .+ [length(src) length(det)]
        shift(o) = (x = o.x + x0, y = o.y)
        x1 = maximum(o.x for o in vcat(g.src, g.det))
        append!(src, shift.(g.src))
        append!(det, shift.(g.det))
        # (the next probe: 60 mm to the right)
        x0 += x1 + 60
    end
    src_labels = ["S$k" for k in eachindex(src)]
    det_labels = ["D$k" for k in eachindex(det)]

    # channels
    data = 1000 .* reduce(vcat, [f.data for f in files])
    ch_type = reduce(vcat, [fill(f.type, size(f.data, 1)) for f in files])
    opt_pairs = reduce(vcat, [pairs[f.probe] for f in files])
    suffix = Dict("nirs_hbo" => "HbO", "nirs_hbr" => "HbR", "nirs_hbt" => "HbT")
    ch_n = length(ch_type)
    clabels = [
        "$(src_labels[opt_pairs[k, 1]])_$(det_labels[opt_pairs[k, 2]]) $(suffix[ch_type[k]])"
        for k = 1:ch_n
    ]
    bad = reduce(vcat, [_hitachi_excluded(f.header, size(f.data, 1)) for f in files])
    ch_no = String[]
    for p in probes
        n1 = size(pairs[p], 1)
        push!(
            ch_no,
            (length(probes) > 1 ? "probe $p: " : "") * join(
                [
                    "CH$k $(src_labels[pairs[p][k, 1]])_$(det_labels[pairs[p][k, 2]])" for
                    k = 1:n1
                ],
                ", ",
            ),
        )
    end

    # marks, rejected samples
    k = findall(m -> !(m in ("", "0")), main.mark)
    markers = DataFrame(
        :type => fill("stim", length(k)),
        :start => (k .- 1) ./ fs,
        :length => zeros(length(k)),
        :value => main.mark[k],
        :channel => [String[] for _ in k],
    )
    for (x, value) in ((main.movement, "BAD_MOVEMENT"), (main.removed, "BAD_REMOVED"))
        d = diff(vcat(false, x, false))
        for (a, b) in zip(findall(==(1), d), findall(==(-1), d))
            push!(markers, ("BAD", (a - 1) / fs, (b - a) / fs, value, String[]))
        end
    end
    sort!(markers, :start)

    n = size(data, 2)
    data, sampling_rate_int = _integer_rate(reshape(data, ch_n, n, 1), fs)

    # origin of the locations: center of the probes
    opt = vcat(src, det)
    cx = sum(extrema(o.x for o in opt)) / 2
    cy = sum(extrema(o.y for o in opt)) / 2
    zero_col() = zeros(length(opt))
    locs = DataFrame(
        :label => vcat(src_labels, det_labels),
        :loc_radius => zero_col(), :loc_theta => zero_col(),
        :loc_x => [known ? o.x - cx : 0.0 for o in opt],
        :loc_y => [known ? o.y - cy : 0.0 for o in opt],
        :loc_z => zero_col(),
        :loc_radius_sph => zero_col(), :loc_theta_sph => zero_col(),
        :loc_phi_sph => zero_col(),
    )
    _locs_convert!(locs; from = :cart, to = [:sph, :pol])

    s = _create_subject(;
        id = field("id"), first_name = "", middle_name = "", last_name = field("name"),
        head_circumference = -1, nasion_inion = -1, tragus_tragus = -1,
        handedness = "", weight = -1, height = -1,
    )
    start = _hitachi_datetime(field("date"), main.time)
    wl = [tryparse(Float64, x) for x in split(field("wave[nm]"), ','; keepempty = false)]
    r = _create_recording_nirs(;
        data_type = "nirs",
        file_name = file_name,
        file_type = "Hitachi",
        recording = "",
        recording_date = start[1],
        recording_time = start[2],
        # (695 and 830 nm: the wavelengths of ETG-4000 and ETG-7000)
        wavelengths = isempty(wl) || any(isnothing, wl) ? [695.0, 830.0] : Float64.(wl),
        wavelength_index = zeros(Int64, ch_n),
        optode_pairs = opt_pairs,
        channel_type = ch_type,
        channel_order = _sort_channels(ch_type),
        clabels = clabels,
        units = fill("μM·mm", ch_n),
        src_labels = src_labels,
        det_labels = det_labels,
        opt_labels = vcat(src_labels, det_labels),
        sampling_rate = sampling_rate_int,
        bad_channels = bad,
        length_unit = known ? "mm" : "",
    )
    # filters used by the system
    hp = tryparse(Float64, field("hpf[hz]"))
    lp = tryparse(Float64, field("lpf[hz]"))
    r[:highpass] = fill(something(hp, 0.0), ch_n)
    r[:lowpass] = fill(something(lp, sampling_rate_int / 2), ch_n)

    obj = NA.NEURO(
        _create_header(;
            subject = s,
            recording = r,
            notes = _header_notes(
                "File version" => field("file version"),
                "Comment" => field("comment"),
                "Age" => field("age"),
                "Sex" => field("sex"),
                "Analysis" => field("analyzemode"),
                "Moving average (s)" => field("moving average[s]"),
                "Probe" => join(names, ", "),
                "Channels" => join(ch_no, "; "),
            ),
        ),
        String[],
        markers,
        locs,
        _time_axis(size(data, 2), sampling_rate_int),
        _time_axis(size(data, 2), sampling_rate_int),
        data,
    )
    _set_locs_coord!(obj, "", known ? "mm" : "")
    _imported(obj)
    return obj
end

# is it a file of a Hitachi system: the header or the names of the columns
function _is_hitachi(b::AbstractVector{UInt8})::Bool
    txt = chopprefix(String(b[1:min(end, 256)]), "\ufeff")
    return occursin(r"^Header[,\t]*\r?\n?File Version[,\t]", txt) ||
           occursin(r"^Probe\d+\((Oxy|Deoxy|Total)\)[,\t]\s*CH1[,\t]"i, txt)
end

# files with the other signals and probes of a recording: names that differ only in the signal and
# in the number of the probe
function _hitachi_files(file_name::String)::Vector{String}
    dir, base = splitdir(abspath(file_name))
    # signal and number of the probe replaced
    key(f) = begin
        m = match(r"^(.*?)(deoxy|oxy|total)(\.\w+)$", lowercase(f))
        isnothing(m) ? nothing : (replace(m[1], r"probe\d+(?=[^\d]*$)" => "probe"), m[3])
    end
    k = key(base)
    isnothing(k) && return String[]
    return [
        joinpath(dir, f) for f in readdir(dir) if
        f != base && key(f) == k && _is_hitachi(open(io -> read(io, 256), joinpath(dir, f)))
    ]
end

"""
    _hitachi_read(file_name)

Contents of one file of a Hitachi system.

# Returns

- `NamedTuple`:
    - `header::Dict{String, String}`: values of the header (names in lower case; several values separated by commas), empty: no header
    - `probe::Int64`: number of the probe
    - `type::String`: type of the channels (`nirs_hbo`, `nirs_hbr`, `nirs_hbt`)
    - `data::Matrix{Float64}`: channels × samples, mM·mm
    - `mark::Vector{String}`: mark of each sample
    - `movement::Vector{Bool}`, `removed::Vector{Bool}`: samples with a body movement, removed samples
    - `time::String`: time of the first sample, empty: not given
"""
function _hitachi_read(
    file_name::String,
)::@NamedTuple{
    header::Dict{String, String},
    probe::Int64,
    type::String,
    data::Matrix{Float64},
    mark::Vector{String},
    movement::Vector{Bool},
    removed::Vector{Bool},
    time::String,
}
    b = read(file_name)
    txt = String(copy(b))
    isvalid(txt) || (txt = String(Char.(b)))
    l = split(replace(chopprefix(txt, "\ufeff"), "\r\n" => "\n", '\r' => '\n'), '\n')
    c = findfirst(x -> occursin(r"^Probe\d+", x), l)
    isnothing(c) && throw(ArgumentError("$file_name contains no signals."))
    m = match(r"^Probe(\d+)\s*\((\w+)\)", l[c])
    isnothing(m) && throw(
        ArgumentError(
            "$file_name contains the raw light intensity, which is not supported; export the hemoglobin signals.",
        ),
    )
    types = Dict("oxy" => "nirs_hbo", "deoxy" => "nirs_hbr", "total" => "nirs_hbt")
    type = get(types, lowercase(m[2]), "")
    isempty(type) && throw(ArgumentError("$file_name: unknown signal $(m[2])."))

    # header: "name,value(s)", padded with separators
    hdr = Dict{String, String}()
    for x in l[1:(c - 1)]
        v = split(rstrip(x, [',', '\t', ' ']), r"[,\t]"; limit = 2)
        length(v) == 2 && (hdr[lowercase(strip(v[1]))] = String(strip(v[2])))
    end

    sep = '\t' in l[c] ? '\t' : ','
    names = strip.(split(l[c], sep))
    ch = findall(x -> occursin(r"^CH\d+$"i, x), names)
    isempty(ch) && throw(ArgumentError("$file_name contains no channels."))
    rows = [x for x in l[(c + 1):end] if !isempty(strip(x, [sep, ' ']))]
    isempty(rows) && throw(ArgumentError("$file_name contains no signals."))
    data = zeros(length(ch), length(rows))
    col(name) = findfirst(==(name), names)
    cols = col.(("Mark", "BodyMovement", "RemovalMark"))
    mark = fill("", length(rows))
    flags = falses(length(rows), 2)
    for (k, x) in enumerate(rows)
        v = split(x, sep)
        length(v) >= last(ch) ||
            throw(ArgumentError("$file_name: line $(c + k) is not complete."))
        for (j, i) in enumerate(ch)
            y = tryparse(Float64, strip(v[i]))
            isnothing(y) && throw(
                ArgumentError("$file_name: $(names[i]) in line $(c + k) is not a number."),
            )
            data[j, k] = y
        end
        val(i) = isnothing(i) || i > length(v) ? "" : String(strip(v[i]))
        mark[k] = val(cols[1])
        for j = 1:2
            flags[k, j] = !(val(cols[j + 1]) in ("", "0"))
        end
    end
    t = col("Time")
    v = split(rows[1], sep)
    return (
        header = hdr, probe = parse(Int64, m[1]), type = type, data = data, mark = mark,
        movement = flags[:, 1], removed = flags[:, 2],
        time = isnothing(t) || t > length(v) ? "" : String(strip(v[t])),
    )
end

# channels excluded by the user ("Exception Ch,0,0,1,…")
function _hitachi_excluded(hdr::Dict{String, String}, n::Int64)::Vector{Bool}
    v = strip.(split(get(hdr, "exception ch", ""), ','))
    return length(v) == n ? [x != "0" && !isempty(x) for x in v] : fill(false, n)
end

# probe of a file without the header, by the number of the channels ("": not known; 24 channels: 3x3
# (two grids) or 4x4)
_hitachi_probe(ch_n::Int64)::String = ch_n == 22 ? "3x5" : ch_n == 52 ? "3x11" : ""

"""
    _hitachi_grid(mode, ch_n)

Optodes and channels of a probe: a grid of optodes, sources and detectors alternate (the first optode is a source). Channels are between neighboring optodes, numbered from the top left one: channels of the first row of optodes, channels between the first and the second row, etc. Some probes have two grids (`3x3`: 24 channels).

# Arguments

- `mode::String`: rows and columns of optodes, e.g. `"3x5"`
- `ch_n::Int64`: number of channels

# Returns

- `Union{Nothing, NamedTuple}`: `nothing`: the number of channels does not fit; otherwise positions (mm) of sources `src` and detectors `det`, `pairs` (channels × source, detector)
"""
function _hitachi_grid(
    mode::String,
    ch_n::Int64,
)::Union{
    Nothing,
    @NamedTuple{
        src::Vector{@NamedTuple{x::Float64, y::Float64}},
        det::Vector{@NamedTuple{x::Float64, y::Float64}},
        pairs::Matrix{Int64},
    },
}
    m = match(r"^\s*(\d+)\s*x\s*(\d+)\s*$"i, mode)
    isnothing(m) && return nothing
    nr, nc = parse.(Int64, (m[1], m[2]))
    n1 = nr * (nc - 1) + (nr - 1) * nc
    n1 > 0 && ch_n % n1 == 0 && ch_n ÷ n1 in (1, 2) || return nothing

    T = @NamedTuple{x::Float64, y::Float64}
    src, det = T[], T[]
    pairs = Vector{Int64}[]
    for g = 1:(ch_n ÷ n1)
        # number of the optode; sources: r + c is even
        no = zeros(Int64, nr, nc)
        for r = 1:nr, c = 1:nc
            v = iseven(r + c) ? src : det
            push!(
                v,
                (
                    x = 30.0 * (c - 1) + (g - 1) * (30.0 * (nc - 1) + 60),
                    y = -30.0 * (r - 1),
                ),
            )
            no[r, c] = length(v)
        end
        pair(a, b) = iseven(sum(Tuple(a))) ? [no[a], no[b]] : [no[b], no[a]]
        for r = 1:nr
            for c = 1:(nc - 1)
                push!(pairs, pair(CartesianIndex(r, c), CartesianIndex(r, c + 1)))
            end
            r < nr || continue
            for c = 1:nc
                push!(pairs, pair(CartesianIndex(r, c), CartesianIndex(r + 1, c)))
            end
        end
    end
    return (src = src, det = det, pairs = permutedims(reduce(hcat, pairs)))
end

# date ("yyyy-mm-dd"; as in the file if the order of the day and month is not known, e.g. 3/4/20) and
# time ("HH:MM:SS"); `time`: time of the first sample, e.g. 15:27:33.35 (files saved again with a
# spreadsheet program may contain only minutes and seconds: the time of the header is used)
function _hitachi_datetime(date::String, time::String)::Tuple{String, String}
    v = split(date)
    d = isempty(v) ? "" : String(v[1])
    t = length(v) > 1 ? String(v[2]) : ""
    occursin(r"^\d{1,2}:\d{2}:\d{2}", time) && (t = time)
    m = match(r"^(\d{1,2}):(\d{2})(?::(\d{2}))?", t)
    t = isnothing(m) ? "" : join((lpad(m[1], 2, '0'), m[2], something(m[3], "00")), ":")
    iso(y, mo, dd) = join((y, lpad(mo, 2, '0'), lpad(dd, 2, '0')), "-")
    m = match(r"^(\d{4})[-/](\d{1,2})[-/](\d{1,2})$", d)
    isnothing(m) || return (iso(m[1], m[2], m[3]), t)
    m = match(r"^(\d{1,2})[-/](\d{1,2})[-/](\d{4}|\d{2})$", d)
    isnothing(m) && return (d, t)
    a, b = parse.(Int64, (m[1], m[2]))
    y = length(m[3]) == 2 ? "20" * m[3] : m[3]
    # day/month/year or month/day/year
    (a > 12 || a == b) && return (iso(y, b, a), t)
    b > 12 && return (iso(y, a, b), t)
    return (d, t)
end
