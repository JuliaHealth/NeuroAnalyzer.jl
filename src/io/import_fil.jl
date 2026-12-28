export import_fil

# OPM-MEG recordings of the UCL Functional Imaging Laboratory: <name>_meg.bin (big-endian floating
# point signal without a header) with the BIDS sidecars <name>_channels.tsv, <name>_meg.json,
# <name>_positions.tsv and <name>_coordsystem.json

"""
    import_fil(file_name; <keyword arguments>)

Load an OPM-MEG recording of the UCL Functional Imaging Laboratory (FIL) and return a `NeuroAnalyzer.NEURO` object.

A recording is the signal `*_meg.bin` with the files `*_channels.tsv` (required), `*_meg.json` (required), `*_positions.tsv` (positions and orientations of the sensors) and `*_coordsystem.json` (landmarks).

- channels: optically pumped magnetometers (type `mag`, fT), reference sensors (`meg_ref`, fT), triggers (`mrk`, V: analog signals) and other channels; the status `bad` marks bad channels
- events: pulses of the trigger channels (more than 1.25 V, with a range of the signal above 2.5 V; both polarities) are markers of type `stim`; the value is the label of the trigger channel and the length is the length of the pulse
- sensor positions: in mm, in the head coordinates of the landmarks (x towards the right ear, y towards the nose) if the file has them, otherwise in the coordinates of the file; the geometry of the sensors (`obj.header.recording[:coil_loc]`, m) is in the coordinates of the file, with the transform to the head coordinates (`:dev_head_t`). The unit of the positions is taken from `*_coordsystem.json`, or estimated from their range

Sampling rates that are not integers are converted (see `import_recording()`).

# Arguments

- `file_name::String`: name of the file to load (`*_meg.bin`)
- `precision::DataType=Float32`: format of the samples, `Float32` or `Float64` (some recordings from before September 2019; not stored in the files)
- `clean_labels::Bool=true`: normalize the labels of the channels (see `import_recording()`)

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`import_recording()`
"""
function import_fil(
    file_name::String;
    precision::DataType = Float32,
    clean_labels::Bool = true,
)::NA.NEURO
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    precision in (Float32, Float64) ||
        throw(ArgumentError("precision must be Float32 or Float64."))
    _is_fil(file_name) || throw(
        ArgumentError(
            "$file_name is not a FIL OPM-MEG recording (*_meg.bin with *_channels.tsv and *_meg.json).",
        ),
    )
    base = file_name[1:(end - length("_meg.bin"))]
    ch = _fil_table(base * "_channels.tsv")
    all(c -> haskey(ch, c), ("name", "type", "units")) ||
        throw(
            ArgumentError(
                "$(base)_channels.tsv must have the columns name, type and units.",
            ),
        )
    js = JSON.parsefile(base * "_meg.json"; dicttype = Dict{String, Any})
    fs = get(js, "SamplingFrequency", nothing)
    fs isa Real && fs > 0 ||
        throw(ArgumentError("$(base)_meg.json has no SamplingFrequency."))

    # signal
    names = ch["name"]
    ch_n = length(names)
    ch_n > 0 || throw(ArgumentError("$(base)_channels.tsv has no channels."))
    n, rest = divrem(filesize(file_name), sizeof(precision) * ch_n)
    n > 0 || throw(ArgumentError("$file_name has no complete sample."))
    rest == 0 || _warn(
        "The size of $file_name is not a multiple of the number of channels: the end is skipped (or the samples are not $precision).",
    )
    x = Matrix{precision}(undef, ch_n, n)
    open(io -> read!(io, x), file_name)

    # types and units
    ch_type = map(uppercase.(ch["type"])) do t
        return t in ("MEGMAG", "MEGOTHER", "MAG", "MEG") ? "meg" :
               startswith(t, "MEGREF") ? "meg_ref" :
               t in ("TRIG", "STIM") ? "mrk" :
               t in ("EEG", "EOG", "ECG", "EMG") ? lowercase(t) : "other"
    end
    units = replace.(ch["units"], "n/a" => "")
    gain = ones(ch_n)
    for i = 1:ch_n
        ch_type[i] in ("meg", "meg_ref") || continue
        g = get(_CURRY_MEG_UNITS, units[i], nothing)
        isnothing(g) &&
            throw(ArgumentError("Channel $(names[i]): unknown unit \"$(units[i])\"."))
        gain[i] = g
        units[i] = "fT"
    end
    data = zeros(ch_n, n, 1)
    _scale_samples!(data, x, ntoh, gain)

    # geometry
    cs_f = base * "_coordsystem.json"
    cs =
        isfile(cs_f) ? JSON.parsefile(cs_f; dicttype = Dict{String, Any}) :
        Dict{String, Any}()
    coil_loc = fill(NaN, ch_n, 12)
    f = base * "_positions.tsv"
    if isfile(f)
        p = _fil_table(f)
        all(c -> haskey(p, c), ("name", "Px", "Py", "Pz", "Ox", "Oy", "Oz")) ||
            throw(
                ArgumentError("$f must have the columns name, Px, Py, Pz, Ox, Oy and Oz."),
            )
        v = [
            something(tryparse(Float64, p[c][k]), NaN) for
            k in eachindex(p["name"]), c in ("Px", "Py", "Pz", "Ox", "Oy", "Oz")
        ]
        ok = [all(isfinite, r) && any(!iszero, r[4:6]) for r in eachrow(v)]
        s =
            any(ok) ?
            _fil_scale(
                cs,
                "MEGCoordinateUnits",
                LinearAlgebra.norm([
                    -(quantile(c, [0.1, 0.9])...) for c in eachcol(v[ok, 1:3])
                ]),
            ) : 1.0
        for k in findall(ok)
            i = findfirst(==(p["name"][k]), names)
            isnothing(i) && continue
            ez = LinearAlgebra.normalize(v[k, 4:6])
            coil_loc[i, :] = [v[k, 1:3] .* s; _meg_plane(ez)...; ez]
        end
    else
        _info("Positions of the sensors not found ($(basename(f)))")
    end

    # landmarks: device → head transform
    dev_head = nothing
    hc = get(cs, "HeadCoilCoordinates", nothing)
    if hc isa AbstractDict
        lm = Dict(
            lowercase(k)[1:min(3, end)] => Float64.(x) for (k, x) in hc if
            x isa AbstractVector && length(x) == 3 && all(y -> y isa Real, x)
        )
        if all(k -> haskey(lm, k), ("nas", "lpa", "rpa"))
            s = _fil_scale(
                cs,
                "HeadCoilCoordinateUnits",
                LinearAlgebra.norm(lm["nas"] .- lm["rpa"]),
            )
            dev_head = head_frame(s .* lm["nas"], s .* lm["lpa"], s .* lm["rpa"])
        else
            _warn(
                "$cs_f has no nasion, LPA and RPA: the position of the head is not known.",
            )
        end
    end

    markers = _egi_markers()
    for i in findall(==("mrk"), ch_type),
        e in _analog_trigger_events(vec(@view data[i, :, :]))

        push!(markers, ("stim", e.start / fs, e.len / fs, names[i], String[]))
    end
    lf = get(js, "PowerLineFrequency", 50)
    return _meg_object(;
        file_name = file_name, file_type = "FIL OPM", data = data, fs = Float64(fs),
        clabels = names, ch_type = ch_type, units = units,
        coil_id = [t in ("meg", "meg_ref") ? 8002 : t == "eeg" ? 1 : 0 for t in ch_type],
        coil_loc = coil_loc, dev_head = dev_head, markers = markers,
        bad_channels = haskey(ch, "status") ?
                       Bool[lowercase(s) == "bad" for s in ch["status"]] :
                       zeros(Bool, ch_n),
        clean_labels = clean_labels, line_frequency = lf isa Real && lf > 0 ? lf : 50,
        recording = string(get(js, "TaskName", "")),
        notes = [
            k => string(get(js, k, "")) for
            k in ("InstitutionName", "Manufacturer", "Instructions") if
            get(js, k, "") != "n/a"
        ],
    )
end

# FIL recording: *_meg.bin with *_channels.tsv and *_meg.json
_is_fil(file_name::String)::Bool =
    endswith(file_name, "_meg.bin") &&
    all(
        s -> isfile(file_name[1:(end - length("_meg.bin"))] * s),
        ("_channels.tsv", "_meg.json"),
    )

# columns of a tab-separated file (text)
function _fil_table(file_name::String)::Dict{String, Vector{String}}
    lines =
        [String.(strip.(split(l, '\t'))) for l in eachline(file_name) if !isempty(strip(l))]
    isempty(lines) && throw(ArgumentError("$file_name is empty."))
    lines[1][1] = chopprefix(lines[1][1], "\ufeff")
    all(l -> length(l) == length(lines[1]), lines) ||
        throw(ArgumentError("$file_name: the rows have different numbers of columns."))
    return Dict(c => [l[k] for l in lines[2:end]] for (k, c) in enumerate(lines[1]))
end

# factor converting positions to m: from the unit `key` of the coordinate system or from the size
# of the set of points (a head: 5–50 cm)
function _fil_scale(cs::AbstractDict, key::String, d::Float64)::Float64
    u = get(Dict("m" => 1.0, "cm" => 0.01, "mm" => 0.001), get(cs, key, ""), nothing)
    isnothing(u) || return u
    0.05 <= d < 0.5 && return 1.0
    0.5 <= d < 5 && return 0.1
    5 <= d < 50 && return 0.01
    50 <= d < 500 && return 0.001
    _warn("The unit of the positions of the sensors is not known; m assumed.")
    return 1.0
end
