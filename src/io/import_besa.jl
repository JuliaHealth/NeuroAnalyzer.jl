export import_besa
export import_bsa

"""
    import_besa(file_name; <keyword arguments>)

Load ASCII data exported by BESA and return a `NeuroAnalyzer.NEURO` object of data type `avg`, with the data as its only epoch (epoch 1, as the average of `average_epochs()`):

- `.avr` (averaged data, vectorized: one line per channel): a header line (`Npts=`: number of time points, `TSB=`: time of the first point in ms, `DI=`: sampling interval in ms, `SB=`, `SC=`: baseline and scaling of the display, optionally `Nchan=` and `SegmentName=`), optionally a line with the channel labels, and the data of each channel
- `.mul` (multiplexed: one line per time point, the values of all channels): a header line (`TimePoints=`, `Channels=`, `BeginSweep[ms]=`: time of the first point, `SamplingInterval[ms]=`, `Bins/uV=`, optionally `Time=`: time of day of the first sample of a segment of continuous data, and `SegmentName=`), a line with the channel labels (channels of the recording or of a BESA montage, e.g. source montages: `TAr-L`), and the data of each time point

The values are in μV (`Bins/uV` is stored in `header.recording[:besa]` and not applied, as in FieldTrip). Without the line of labels (`.avr`), the labels are taken from a BESA electrode file with the same name (`.elp`: `[type] label theta phi`, or `.ela`), otherwise the channels are named `ch-1`, `ch-2`, … The epoch time starts at the time of the first point (`TSB`, `BeginSweep`; e.g. negative for a pre-stimulus baseline).

The channel locations are read from a BESA electrode file with the same name in the same folder (`.sfp`: Cartesian coordinates, otherwise `.elp`: spherical coordinates), if there is one.

# Arguments

- `file_name::String`: name of the file to load (`.avr`, `.mul`)
- `detect_type::Bool=true`: detect the channel types from the labels (otherwise all channels are EEG)
- `clean_labels::Bool=true`: normalize the channel labels (see `import_recording()`)
- `line_frequency::Real=50`: power line frequency in Hz (50 or 60; not stored in the file), saved in the header (`obj.header.recording[:line_frequency]`)

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`import_bsa()`, `import_recording()`
"""
function import_besa(
    file_name::String;
    detect_type::Bool = true,
    clean_labels::Bool = true,
    line_frequency::Real = 50,
)::NA.NEURO
    # validate
    line_frequency > 0 || throw(ArgumentError("line_frequency must be > 0."))
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    ext = lowercase(splitext(file_name)[2])
    ext in (".avr", ".mul") ||
        throw(ArgumentError("$file_name is not a BESA ASCII data file (.avr, .mul)."))

    lines = Base.filter(!isempty, strip.(readlines(file_name)))
    isempty(lines) && throw(ArgumentError("$file_name is empty."))
    # header: key= value pairs (keys may contain [], /: BeginSweep[ms], Bins/uV)
    hdr = Dict(
        String(m[1]) => String(m[2]) for m in eachmatch(r"([\w\[\]/]+)=\s*(\S+)", lines[1])
    )
    besa =
        ext == ".avr" ? _besa_avr(file_name, lines, hdr) : _besa_mul(file_name, lines, hdr)
    data, clabels_tmp, t0, di = besa.data, besa.labels, besa.t0, besa.di
    ch_n = size(data, 1)

    # sampling rate (integer, see import_recording()); epoch time from TSB
    data, sampling_rate = _integer_rate(data, 1000 / di)
    n = size(data, 2)
    time_pts = _time_axis(n, sampling_rate)
    epoch_time = _time_axis(n, sampling_rate; t0 = t0 / 1000)

    clabels = clean_labels ? _clean_labels(clabels_tmp) : String.(strip.(clabels_tmp))
    ch_type = detect_type ? _set_channel_types(clabels, "eeg") : repeat(["eeg"], ch_n)
    units = [_ch_units(ch_type[idx]) for idx = 1:ch_n]
    markers = DataFrame(
        :type => String[],
        :start => Float64[],
        :length => Float64[],
        :value => String[],
        :channel => Vector{String}[],
    )

    s = _create_subject(;
        id = "", first_name = "", middle_name = "", last_name = "",
        handedness = "", head_circumference = -1, nasion_inion = -1, tragus_tragus = -1,
        weight = -1, height = -1,
    )
    r = _create_recording_eeg(;
        data_type = "avg",
        file_name = file_name,
        file_type = "BESA",
        recording = get(hdr, "SegmentName", ""),
        recording_date = "",
        recording_time = get(hdr, "Time", ""),
        channel_type = ch_type,
        channel_order = _sort_channels(ch_type),
        reference = _detect_montage(clabels_tmp, ch_type, "eeg"),
        clabels = clabels,
        transducers = repeat([""], ch_n),
        units = units,
        prefiltering = repeat([""], ch_n),
        line_frequency = line_frequency,
        sampling_rate = sampling_rate,
        gain = ones(ch_n),
        bad_channels = zeros(Bool, ch_n),
    )
    obj = NA.NEURO(
        _create_header(; subject = s, recording = r),
        String[],
        markers,
        _initialize_locs(),
        time_pts,
        epoch_time,
        data,
    )
    locs = _besa_locs(file_name, clabels)
    if DataFrames.nrow(locs) > 0
        obj.locs = locs
    else
        _initialize_locs!(obj)
    end
    obj.header.recording[:besa] = hdr
    _info(
        "Imported: ERP ($(nchannels(obj)) × $(epoch_len(obj)) × $(nepochs(obj)); " *
        "$(round(epoch_time[1], digits = 4))–$(round(epoch_time[end], digits = 4)) s)",
    )
    return obj
end

# locations of the channels from the electrode file with the same name (.sfp or .elp; empty:
# no file or no matching labels); labels are compared without BESA apostrophes and case
function _besa_locs(file_name::String, clabels::Vector{String})::DataFrame
    key(l) = lowercase(replace(l, "'" => ""))
    for ext in (".sfp", ".elp", ".SFP", ".ELP")
        f = splitext(file_name)[1] * ext
        isfile(f) || continue
        l = try
            import_locs(f)
        catch err
            _warn("Channel locations cannot be read from $f: $(sprint(showerror, err))")
            continue
        end
        lk, ck = key.(_clean_labels(string.(l.label))), key.(clabels)
        k = [findfirst(==(c), lk) for c in ck]
        ok = findall(!isnothing, k)
        isempty(ok) && continue
        l = l[Int64.(k[ok]), :]
        l.label = clabels[ok]
        _info("Locs for $(length(ok)) channel$(_pl(length(ok))) read from $(basename(f))")
        return l
    end
    return _initialize_locs()
end

# numbers of the lines k:end
_besa_values(lines, k::Int64)::Vector{Float64} =
    [parse(Float64, x) for l in lines[k:end] for x in split(l)]

# .avr (vectorized): data (channels × time points × 1), labels, time of the first point and
# sampling interval (ms)
function _besa_avr(
    file_name::String,
    lines,
    hdr::Dict{String, String},
)::@NamedTuple{
    data::Array{Float64, 3},
    labels::Vector{String},
    t0::Float64,
    di::Float64,
}
    (haskey(hdr, "Npts") && haskey(hdr, "DI")) ||
        throw(
            ArgumentError("$file_name is not a BESA .avr file (Npts= and DI= not found)."),
        )
    npts = parse(Int64, hdr["Npts"])
    di = parse(Float64, hdr["DI"])
    npts > 0 && di > 0 || throw(ArgumentError("$file_name: Npts and DI must be > 0."))
    # labels: line 2 if it starts with a letter
    k = 2
    labels = String[]
    if length(lines) >= 2 && isletter(first(lines[2]))
        labels = [replace(String(l), "'" => "") for l in split(lines[2])]
        k = 3
    end
    v = _besa_values(lines, k)
    length(v) % npts == 0 ||
        throw(
            ArgumentError(
                "$file_name: $(length(v)) values are not a multiple of Npts = $npts.",
            ),
        )
    ch_n = length(v) ÷ npts
    haskey(hdr, "Nchan") && round(Int64, parse(Float64, hdr["Nchan"])) != ch_n &&
        throw(
            ArgumentError(
                "$file_name: $ch_n channels in the data, Nchan = $(hdr["Nchan"]).",
            ),
        )
    isempty(labels) && (labels = _besa_labels(file_name, ch_n))
    length(labels) == ch_n ||
        throw(ArgumentError("$file_name: $(length(labels)) labels for $ch_n channels."))
    # one line per channel
    data = reshape(permutedims(reshape(v, npts, ch_n)), ch_n, npts, 1)
    return (
        data = data,
        labels = labels,
        t0 = parse(Float64, get(hdr, "TSB", "0")),
        di = di,
    )
end

# .mul (multiplexed): as _besa_avr()
function _besa_mul(
    file_name::String,
    lines,
    hdr::Dict{String, String},
)::@NamedTuple{
    data::Array{Float64, 3},
    labels::Vector{String},
    t0::Float64,
    di::Float64,
}
    (
        haskey(hdr, "TimePoints") && haskey(hdr, "Channels") &&
        haskey(hdr, "SamplingInterval[ms]")
    ) ||
        throw(
            ArgumentError(
                "$file_name is not a BESA .mul file (TimePoints=, Channels= and SamplingInterval[ms]= not found).",
            ),
        )
    npts = parse(Int64, hdr["TimePoints"])
    ch_n = parse(Int64, hdr["Channels"])
    di = parse(Float64, hdr["SamplingInterval[ms]"])
    npts > 0 && ch_n > 0 && di > 0 ||
        throw(
            ArgumentError(
                "$file_name: TimePoints, Channels and SamplingInterval must be > 0.",
            ),
        )
    length(lines) >= 2 || throw(ArgumentError("$file_name: channel labels not found."))
    labels = [replace(String(l), "'" => "") for l in split(lines[2])]
    length(labels) == ch_n ||
        throw(ArgumentError("$file_name: $(length(labels)) labels, Channels = $ch_n."))
    v = _besa_values(lines, 3)
    length(v) == npts * ch_n ||
        throw(
            ArgumentError(
                "$file_name: $(length(v)) values, TimePoints × Channels = $(npts * ch_n).",
            ),
        )
    # one line per time point
    data = reshape(reshape(v, ch_n, npts), ch_n, npts, 1)
    return (
        data = data,
        labels = labels,
        t0 = parse(Float64, get(hdr, "BeginSweep[ms]", "0")),
        di = di,
    )
end

# channel labels of a BESA data file without a line of labels: from the BESA electrode file of
# the same name (.elp: [type] label theta phi; .ela: [type] label), as FieldTrip
function _besa_labels(file_name::String, ch_n::Int64)::Vector{String}
    stem = splitext(file_name)[1]
    for ext in (".elp", ".ela", ".ELP", ".ELA")
        f = stem * ext
        isfile(f) || continue
        lbl = String[]
        for l in readlines(f)
            w = split(strip(l))
            isempty(w) && continue
            # type column (EEG, MEG, POL, ...) before the label
            i =
                length(w) >= 2 &&
                uppercase(w[1]) in ("EEG", "MEG", "POL", "ICR", "REF", "MAG", "GRAD") &&
                (ext in (".ela", ".ELA") || length(w) >= 4) ? 2 : 1
            push!(lbl, replace(String(w[i]), "'" => ""))
        end
        length(lbl) == ch_n && return lbl
        _warn("$f: $(length(lbl)) labels for $ch_n channels; not used.")
    end
    return ["ch-$i" for i = 1:ch_n]
end

"""
    import_bsa(file_name)

Load a BESA source configuration (`.bsa`): the sources of a discrete source model (e.g. the dipoles of a BESA dipole fit), with their positions and orientations.

The file contains a version line (`BSA_<version>`), a line of column names and a separator line, then one line per source: the type of the source (`SngDip`: single dipole, `RegSrc`: regional source, …), the position (BESA head coordinates, mm: x towards the right preauricular point, y towards the nasion, z up), the orientation (unit vector), the display color, the state and the size. The moments (source waveforms) are not stored in the file.

# Arguments

- `file_name::String`: name of the file to load (`.bsa`)

# Returns

- `DataFrame`: one row per source: `:type`, `:x`, `:y`, `:z` (mm), `:ori_x`, `:ori_y`, `:ori_z`, `:color`, `:state`, `:size`; the version of the file in the metadata (`metadata(df, "version")`)

# See also

`import_besa()`, `dipole_fit()`, `export_dip()`
"""
function import_bsa(file_name::String)::DataFrame
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    lowercase(splitext(file_name)[2]) == ".bsa" ||
        throw(ArgumentError("$file_name is not a BESA source configuration file (.bsa)."))

    lines = Base.filter(!isempty, strip.(readlines(file_name)))
    (!isempty(lines) && startswith(lines[1], "BSA_")) ||
        throw(
            ArgumentError(
                "$file_name is not a BESA source configuration file (no BSA_ version line).",
            ),
        )
    version = String(split(lines[1][5:end], "|")[1])
    df = DataFrame(
        :type => String[],
        :x => Float64[],
        :y => Float64[],
        :z => Float64[],
        :ori_x => Float64[],
        :ori_y => Float64[],
        :ori_z => Float64[],
        :color => Int64[],
        :state => Int64[],
        :size => Float64[],
    )
    for l in lines[2:end]
        # column names and separator lines
        (startswith(l, "Type") || startswith(l, "=")) && continue
        w = split(l)
        length(w) >= 10 ||
            throw(
                ArgumentError(
                    "$file_name: source line with $(length(w)) fields (10 expected): $l",
                ),
            )
        p = parse.(Float64, w[2:7])
        push!(
            df,
            (
                String(w[1]),
                p...,
                parse(Int64, w[8]),
                parse(Int64, w[9]),
                parse(Float64, w[10]),
            ),
        )
    end
    DataFrames.metadata!(df, "version", version; style = :note)
    _info(
        "Imported: $(DataFrames.nrow(df)) source$(_pl(DataFrames.nrow(df))) (BESA $version)",
    )
    return df
end
