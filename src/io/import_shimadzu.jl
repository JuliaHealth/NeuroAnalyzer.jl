export import_shimadzu

# text files exported by the Shimadzu fNIRS systems (LABNIRS; checked: versions 5.01 and 11.0):
# - header: lines "name\tvalue[\tname\tvalue…]", the first one is " [File Information]  [Data Line]\t36"
# - pairs of optodes, one per channel: "(source,detector)(source,detector)…"
# - two lines of column names: "ch- 1" and "Time(sec) Task Mark Count oxyHb deoxyHb totalHb Abs780nm …"
# - one line per sample
# The hemoglobin signals are linear functions of the absorbance (relative to the first sample), with
# the coefficients of the decadic extinction in 1/(mM·cm): Abs is log10(I0 / I), Hb is in mM·cm.

"""
    import_shimadzu(file_name)

Load a text file exported by a Shimadzu fNIRS system (LABNIRS; `.txt`) and return a `NeuroAnalyzer.NEURO` object.

- absorbance (`Abs780nm`, …): imported as light intensity (channels of type `nirs_int`, `10^-Abs`, a.u.), e.g. `S2_D1 780`; use `intensity2od()` to get the optical density
- hemoglobin (`oxyHb`, `deoxyHb`, `totalHb`): concentration changes of oxygenated (channels of type `nirs_hbo`), deoxygenated (`nirs_hbr`) and total hemoglobin (`nirs_hbt`), e.g. `S2_D1 HbO`, converted from mM·cm to μM·mm (the unit of `od2conc()`)
- a file may contain one or both kinds of signals; to calculate the concentrations of a file with both kinds using `od2conc()`, delete its hemoglobin channels first (otherwise the channel labels are repeated)
- sources and detectors keep the numbers of the system; the numbers of the channels are saved in the header notes
- events (`Task` other than 0): markers of type `stim`, the value is the number of the task; consecutive samples with the same task are one marker with a duration. Marks without a task: value `mark`
- sampling rates that are not integers (e.g. 25.641 Hz): the signals are resampled to the nearest integer rate (26 Hz), the duration is kept
- the file contains no optode positions: all positions are 0

# Arguments

- `file_name::String`: name of the file to load

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`import_recording()`, `import_snirf()`, `intensity2od()`, `od2conc()`

# Examples

```julia
nirs = import_shimadzu("recording.txt")
```
"""
function import_shimadzu(file_name::String)::NA.NEURO
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    _is_shimadzu(open(io -> read(io, 256), file_name)) ||
        throw(ArgumentError("$file_name is not a text file of a Shimadzu fNIRS system."))

    f = _shimadzu_read(file_name)
    n = length(f.time)
    n > 1 || throw(ArgumentError("$file_name contains less than 2 samples."))
    all(>(0), diff(f.time)) || throw(
        ArgumentError(
            "Shimadzu files whose time is not increasing ($file_name) are not supported; please send this file to adam.wysokinski@neuroanalyzer.org",
        ),
    )
    fs = (n - 1) / (f.time[end] - f.time[1])

    # optodes: only those used by the channels, in the order of their numbers
    src_no = sort!(unique(f.pairs[:, 1]))
    det_no = sort!(unique(f.pairs[:, 2]))
    src_labels = ["S$k" for k in src_no]
    det_labels = ["D$k" for k in det_no]
    opt_n = length(src_no) + length(det_no)

    # channels: intensity by wavelength, then hemoglobin by signal
    wl = sort!(unique(c.wl for c in f.columns if c.wl > 0))
    hb = ["HbO" => "nirs_hbo", "HbR" => "nirs_hbr", "HbT" => "nirs_hbt"]
    order(c) = c.wl > 0 ? findfirst(==(c.wl), wl) : 1000 + findfirst(==(c.type), last.(hb))
    p = sortperm(f.columns; by = c -> (order(c), c.ch))
    cols = f.columns[p]
    data = f.data[p, :]
    ch_n = length(cols)
    is_abs = [c.wl > 0 for c in cols]
    data[is_abs, :] .= exp10.(.-data[is_abs, :])
    # mM·cm → μM·mm
    data[.!is_abs, :] .*= 10^4
    pair_name(k) = "S$(f.pairs[k, 1])_D$(f.pairs[k, 2])"
    suffix = Dict(t => s for (s, t) in hb)
    clabels = [
        pair_name(c.ch) * " " *
        (c.wl > 0 ? replace(string(c.wl), r"\.0$" => "") : suffix[c.type])
        for c in cols
    ]
    allunique(clabels) || throw(
        ArgumentError("$file_name: an optode pair is used by more than one channel."),
    )
    opt_pairs = reduce(
        vcat,
        [
            [
                findfirst(==(f.pairs[c.ch, 1]), src_no) findfirst(
                ==(f.pairs[c.ch, 2]),
                det_no,
            )
            ]
            for c in cols
        ],
    )
    ch_type = [c.type for c in cols]

    # events
    markers = DataFrame(
        :type => String[], :start => Float64[], :length => Float64[],
        :value => String[],
        :channel => Vector{String}[],
    )
    k = 1
    while k <= n
        v = f.task[k]
        if v != 0
            k2 = k
            while k2 < n && f.task[k2 + 1] == v
                k2 += 1
            end
            len = k2 > k ? (k2 - k + 1) / fs : 0.0
            push!(markers, ("stim", (k - 1) / fs, len, string(v), String[]))
            k = k2
        elseif f.mark[k]
            push!(markers, ("stim", (k - 1) / fs, 0.0, "mark", String[]))
        end
        k += 1
    end

    # (kmax: the times are rounded to 1 ms, large factors would not make the rate more accurate)
    data, sampling_rate = _integer_rate(reshape(data, ch_n, n, 1), fs; kmax = 4)

    zero_col() = zeros(opt_n)
    locs = DataFrame(
        :label => vcat(src_labels, det_labels),
        :loc_radius => zero_col(), :loc_theta => zero_col(),
        :loc_x => zero_col(), :loc_y => zero_col(), :loc_z => zero_col(),
        :loc_radius_sph => zero_col(), :loc_theta_sph => zero_col(),
        :loc_phi_sph => zero_col(),
    )

    hdr = f.header
    field(k) = get(hdr, k, "")
    s = _create_subject(;
        id = field("id"), first_name = "", middle_name = "", last_name = field("name"),
        head_circumference = -1, nasion_inion = -1, tragus_tragus = -1,
        handedness = "", weight = -1, height = -1,
    )
    # "yyyy/mm/dd HH:MM:SS"
    m = match(
        r"^(\d{4})/(\d{1,2})/(\d{1,2})\s+(\d{1,2}):(\d{2}):(\d{2})",
        field("measured date"),
    )
    pad(x) = lpad(x, 2, '0')
    r = _create_recording_nirs(;
        data_type = "nirs",
        file_name = file_name,
        file_type = "Shimadzu",
        recording = "",
        recording_date = isnothing(m) ? "" : "$(m[1])-$(pad(m[2]))-$(pad(m[3]))",
        recording_time = isnothing(m) ? "" : "$(pad(m[4])):$(m[5]):$(m[6])",
        # (780, 805 and 830 nm: the wavelengths of the Shimadzu systems)
        wavelengths = isempty(wl) ? [780.0, 805.0, 830.0] : wl,
        wavelength_index = [c.wl > 0 ? findfirst(==(c.wl), wl) : 0 for c in cols],
        optode_pairs = opt_pairs,
        channel_type = ch_type,
        channel_order = _sort_channels(ch_type),
        clabels = clabels,
        units = [x ? "a.u." : "μM·mm" for x in is_abs],
        src_labels = src_labels,
        det_labels = det_labels,
        opt_labels = vcat(src_labels, det_labels),
        sampling_rate = sampling_rate,
        bad_channels = zeros(Bool, ch_n),
        length_unit = "",
    )

    # settings of the system other than "None"
    set(k) = lowercase(field(k)) in ("none", "0") ? "" : field(k)
    ch_no = sort!(unique(c.ch for c in cols))
    obj = NA.NEURO(
        _create_header(;
            subject = s,
            recording = r,
            notes = _header_notes(
                "File version" => field("version"),
                "Comment" => field("comment"),
                "Smoothing" => set("smoothed type"),
                "Baseline" => set("baseline method"),
                "First sample (s)" => f.time[1] == 0 ? "" : string(f.time[1]),
                "Channels" => join(["ch-$k $(pair_name(k))" for k in ch_no], ", "),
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

# is it a text file of a Shimadzu system
_is_shimadzu(b::AbstractVector{UInt8})::Bool = occursin(
    r"^\s*\[File Information\][ \t]*\[Data Line\]",
    chopprefix(String(b[1:min(end, 256)]), "\ufeff"),
)

"""
    _shimadzu_read(file_name)

Contents of a text file of a Shimadzu system.

# Returns

- `NamedTuple`:
    - `header::Dict{String, String}`: values of the header (names in lower case)
    - `pairs::Matrix{Int64}`: numbers of the source and of the detector of each channel
    - `columns`: signals: number of the channel `ch`, type of the channel `type`, wavelength `wl` (0: hemoglobin)
    - `data::Matrix{Float64}`: signals × samples, as in the file
    - `time::Vector{Float64}`: time of the samples in s
    - `task::Vector{Int64}`: number of the task, 0: none
    - `mark::Vector{Bool}`: samples with a mark
"""
function _shimadzu_read(
    file_name::String,
)::@NamedTuple{
    header::Dict{String, String},
    pairs::Matrix{Int64},
    columns::Vector{@NamedTuple{ch::Int64, type::String, wl::Float64}},
    data::Matrix{Float64},
    time::Vector{Float64},
    task::Vector{Int64},
    mark::Vector{Bool},
}
    b = read(file_name)
    txt = String(copy(b))
    isvalid(txt) || (txt = String(Char.(b)))
    l = split(replace(txt, "\r\n" => "\n"), '\n')
    # (the number of the first data line is in the header, but edited files may have fewer lines)
    c = findfirst(x -> occursin(r"^\s*Time\s*\(sec\)\t", x), l)
    (isnothing(c) || c < 3) && throw(ArgumentError("$file_name contains no signals."))

    # header: "name\tvalue", some lines have several names
    hdr = Dict{String, String}()
    for x in l[2:(c - 3)]
        v = strip.(split(x, '\t'))
        for k = 1:2:(length(v) - 1)
            isempty(v[k]) || (hdr[lowercase(v[k])] = String(v[k + 1]))
        end
    end

    pr = [
        parse.(Int64, (m[1], m[2])) for
        m in eachmatch(r"\(\s*(\d+)\s*,\s*(\d+)\s*\)", l[c - 2])
    ]
    isempty(pr) && throw(ArgumentError("$file_name contains no source-detector pairs."))
    pairs = [pr[k][j] for k in eachindex(pr), j = 1:2]

    # columns
    ch_names = strip.(split(l[c - 1], '\t'))
    names = lowercase.(strip.(split(l[c], '\t')))
    col(name) = findfirst(==(name), names)
    i_time, i_task, i_mark = col("time(sec)"), col("task"), col("mark")
    hb = Dict("oxyhb" => "nirs_hbo", "deoxyhb" => "nirs_hbr", "totalhb" => "nirs_hbt")
    columns = @NamedTuple{ch::Int64, type::String, wl::Float64}[]
    idx = Int64[]
    for k in eachindex(names)
        m = match(r"^ch-\s*(\d+)$"i, k <= length(ch_names) ? ch_names[k] : "")
        isnothing(m) && continue
        no = parse(Int64, m[1])
        no in axes(pairs, 1) ||
            throw(ArgumentError("$file_name: no source-detector pair of channel $no."))
        w = match(r"^abs\s*(\d+(?:\.\d+)?)\s*nm$", names[k])
        if !isnothing(w)
            push!(columns, (ch = no, type = "nirs_int", wl = parse(Float64, w[1])))
        elseif haskey(hb, names[k])
            push!(columns, (ch = no, type = hb[names[k]], wl = 0.0))
        else
            _warn("Unknown signal $(names[k]) of channel $no: not imported.")
            continue
        end
        push!(idx, k)
    end
    isempty(columns) && throw(ArgumentError("$file_name contains no signals."))

    rows = [k for k = (c + 1):length(l) if !isempty(strip(l[k]))]
    data = zeros(length(idx), length(rows))
    time = zeros(length(rows))
    task = zeros(Int64, length(rows))
    mark = zeros(Bool, length(rows))
    # the lines are read in parallel; the first line with an error is reported
    bad = zeros(Bool, length(rows))
    last_col = maximum(vcat(idx, i_time))
    Threads.@threads for k in eachindex(rows)
        v = split(l[rows[k]], '\t')
        if length(v) < last_col
            bad[k] = true
            continue
        end
        x = tryparse(Float64, v[i_time])
        isnothing(x) ? (bad[k] = true) : (time[k] = x)
        for (j, i) in enumerate(idx)
            y = tryparse(Float64, v[i])
            isnothing(y) ? (bad[k] = true) : (data[j, k] = y)
        end
        isnothing(i_task) || (task[k] = something(tryparse(Int64, strip(v[i_task])), 0))
        # "0", "1"; "Z": the zero of the hemoglobin signals was set
        isnothing(i_mark) || (mark[k] = startswith(strip(v[i_mark]), "1"))
    end
    k = findfirst(bad)
    isnothing(k) || throw(
        ArgumentError(
            "$file_name: line $(rows[k]) is not complete or contains values that are not numbers.",
        ),
    )
    return (
        header = hdr, pairs = pairs, columns = columns, data = data, time = time,
        task = task, mark = mark,
    )
end
