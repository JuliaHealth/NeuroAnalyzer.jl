export import_artemis123

# ARTEMIS123 (Tristan Technologies) infant MEG recordings: <name>.bin (big-endian Float32 signal)
# and <name>.txt (header)

"""
    import_artemis123(file_name; <keyword arguments>)

Load an ARTEMIS123 (Tristan Technologies) infant MEG recording and return a `NeuroAnalyzer.NEURO` object.

A recording is the signal `<name>.bin` with the header `<name>.txt`.

- channels: MEG sensors (axial gradiometers: type `grad`, fT), reference sensors (`REF_001`–`REF_012`: `meg_ref`, fT), triggers (`TRG`: `mrk`, V: analog signals) and other channels (`other`, V)
- bad channels: channels with a locked reset or a scale of 0 and the reference channels that are not connected
- events: pulses of the trigger channels (more than 1.25 V, with a range of the signal above 2.5 V; both polarities) are markers of type `stim`; the value is the label of the trigger channel and the length is the length of the pulse
- sensor positions: in mm, in the coordinates of the device (from the drawings of the system, not stored in the files); the position of the head is not known: it would have to be calculated from the signals of the head coils, which is not supported
- the date and time are read from the name of the file (`Artemis_Data_<yyyy-mm-dd>-<HH>h-<MM>m-<SS>s_…`)

# Arguments

- `file_name::String`: name of the file to load (`.bin` or `.txt`)
- `clean_labels::Bool=true`: normalize the labels of the channels (see `import_recording()`)
- `line_frequency::Real=60`: power line frequency in Hz (50 or 60; not stored in the file), saved in the header (`obj.header.recording[:line_frequency]`)

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`import_recording()`
"""
function import_artemis123(
    file_name::String;
    clean_labels::Bool = true,
    line_frequency::Real = 60,
)::NA.NEURO
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    line_frequency > 0 || throw(ArgumentError("line_frequency must be > 0."))
    lowercase(splitext(file_name)[2]) in (".bin", ".txt") && _is_artemis123(file_name) ||
        throw(
            ArgumentError(
                "$file_name is not an ARTEMIS123 recording (.bin with a .txt header).",
            ),
        )
    bin = _companion_file(file_name, ".bin")
    isempty(bin) && throw(ArgumentError("The signal of $file_name (.bin) is missing."))
    h = _artemis123_header(_companion_file(file_name, ".txt"))

    # signal
    ch_n = length(h.ch)
    n = filesize(bin) ÷ (4 * ch_n)
    n > 0 || throw(ArgumentError("$bin has no complete sample."))
    n_h = h.n > 0 ? h.n : n
    n < n_h && _warn("The signal is truncated: $n of $n_h samples imported.")
    n = min(n, n_h)
    x = Matrix{Float32}(undef, ch_n, n)
    open(io -> read!(io, x), bin)
    data = zeros(ch_n, n, 1)
    _scale_samples!(data, x, ntoh, Float64[c.scale for c in h.ch])

    # types, geometry
    names = [c.name for c in h.ch]
    is_ref = [occursin(r"^REF_0(0[1-9]|1[0-2])$", l) for l in names]
    ch_type = [
        startswith(l, "MEG") ? "meg" :
        r ? "meg_ref" : startswith(l, "TRG") ? "mrk" : "other" for
        (l, r) in zip(names, is_ref)
    ]
    units = [t in ("meg", "meg_ref") ? "fT" : "V" for t in ch_type]
    coil_id = zeros(Int64, ch_n)
    coil_loc = fill(NaN, ch_n, 12)
    for (i, l) in enumerate(names)
        ch_type[i] in ("meg", "meg_ref") || continue
        coil_id[i] = ch_type[i] == "meg" ? 7501 : l <= "REF_006" ? 7502 : 7503
        haskey(_ARTEMIS123_COILS, l) || continue
        # inner and outer coil (inch → m); axes: rotation of the z axis to the direction of the coils
        p = collect(_ARTEMIS123_COILS[l]) ./ 39.370078
        z = LinearAlgebra.normalize(p[4:6] .- p[1:3])
        f = 1 / (1 + z[3])
        ex, ey =
            z[3] < -1 + 1.0e-12 ? ([1.0, 0, 0], [0.0, -1, 0]) :
            (
                [1 - f * z[1]^2, -f * z[1] * z[2], -z[1]],
                [-f * z[1] * z[2], 1 - f * z[2]^2, -z[2]],
            )
        coil_loc[i, :] = [p[1:3]; ex; ey; z]
    end

    markers = _egi_markers()
    for i in findall(==("mrk"), ch_type),
        e in _analog_trigger_events(vec(@view data[i, :, :]))

        push!(markers, ("stim", e.start / h.fs, e.len / h.fs, names[i], String[]))
    end
    m = match(r"_(\d{4}-\d\d-\d\d)-(\d\d)h-(\d\d)m(?:-(\d\d)s)?", basename(bin))
    get_par(k) = get(h.par, k, "")
    flt(k) =
        get_par("Temporal Filter Active?") == "TRUE" ?
        something(tryparse(Float64, get_par(k)), 0.0) : 0.0
    return _meg_object(;
        file_name = bin, file_type = "ARTEMIS123", data = data, fs = h.fs,
        clabels = names, ch_type = ch_type, units = units,
        coil_id = coil_id, coil_loc = coil_loc, markers = markers,
        bad_channels = [
            c.locked || c.scale == 0 || (startswith(c.name, "REF") && !r) for
            (c, r) in zip(h.ch, is_ref)
        ],
        clean_labels = clean_labels, line_frequency = line_frequency,
        lowpass = flt("Temporal Filter High Cutoff Freq"),
        highpass = flt("Temporal Filter Low Cutoff Freq"),
        recording = get_par("Project Name"),
        recording_date = isnothing(m) ? "" : String(m[1]),
        recording_time = isnothing(m) ? "" : "$(m[2]):$(m[3]):$(something(m[4], "00"))",
        subject_id = get_par("Subject ID"),
        notes = [
            "Purpose" => get_par("Purpose"),
            "Notes" => get_par("Notes"),
            "Comments" => h.comments,
        ],
    )
end

# ARTEMIS123 recording: the .txt file starts with the main header
function _is_artemis123(file_name::String)::Bool
    lowercase(splitext(file_name)[2]) in (".bin", ".txt") || return false
    f = _companion_file(file_name, ".txt")
    return !isempty(f) &&
           startswith(String(open(io -> read(io, 19), f)), "<start main header>")
end

# header: parameters, channels (name, scale, locked reset), number of samples and comments
function _artemis123_header(
    file_name::String,
)::@NamedTuple{
    par::Dict{String, String},
    ch::Vector{@NamedTuple{name::String, scale::Float64, locked::Bool}},
    n::Int64,
    comments::String,
    fs::Float64,
}
    par = Dict{String, String}()
    ch = NamedTuple{(:name, :scale, :locked), Tuple{String, Float64, Bool}}[]
    n = 0
    comments = String[]
    section = ""
    for l in eachline(file_name)
        isempty(strip(l)) && continue
        m = match(r"^<(start|end) ?(.*)>", l)
        if !isnothing(m)
            section = m[1] == "start" ? String(m[2]) : ""
        elseif section == "main header"
            w = split(l, '\t')
            par[strip(w[1])] = length(w) > 1 ? strip(w[2]) : ""
        elseif section == "per channel header"
            startswith(l, "DAQ Map") && continue
            w = strip.(split(l, '\t'))
            s = length(w) >= 7 ? tryparse(Float64, w[2]) : nothing
            isnothing(s) && throw(ArgumentError("$file_name: invalid channel \"$l\"."))
            push!(ch, (name = w[1], scale = s, locked = w[7] == "TRUE"))
        elseif section == "comments"
            push!(comments, strip(l))
        elseif section == "length"
            n = something(tryparse(Int64, strip(l)), 0)
        end
    end
    fs = something(tryparse(Float64, get(par, "DAQ Sample Rate", "")), 0.0)
    fs > 0 || throw(ArgumentError("$file_name: the sampling rate is not defined."))
    isempty(ch) && throw(ArgumentError("$file_name has no channels."))
    return (par = par, ch = ch, n = n, comments = Base.join(comments, " "), fs = fs)
end

# positions of the inner and the outer coil of the sensors (inch; channel map of the system,
# as distributed with MNE-Python, BSD-3-Clause)
const _ARTEMIS123_COILS = Dict{String, NTuple{6, Float64}}(
    "MEG_001" => (0.0, 0.0, 4.0, 0.0, 0.0, 7.46),
    "MEG_002" => (0.0, 1.80611, 3.59215, 0.0, 2.82922, 6.89743),
    "MEG_003" => (0.0, 3.44805, 2.77097, 0.0, 5.81508, 5.29461),
    "MEG_004" => (0.0, 4.3528, 1.03622, 0.0, 7.77696, 1.53295),
    "MEG_005" => (0.0, -1.86073, 3.41137, 0.0, -3.85068, 6.24186),
    "MEG_006" => (0.0, -3.0105, 1.94967, 0.0, -6.23006, 3.21696),
    "MEG_007" => (0.0, -3.27147, 0.25764, 0.0, -6.63351, 1.0751),
    "MEG_008" => (0.48824, 4.32904, 0.13976, 1.05817, 7.74156, 0.10133),
    "MEG_009" => (-0.48824, 4.32904, 0.13976, -1.05817, 7.74156, 0.10133),
    "MEG_010" => (0.51257, 3.97032, 2.03007, 1.11147, 6.94759, 3.68802),
    "MEG_011" => (-0.51257, 3.97032, 2.03007, -1.11147, 6.94759, 3.68802),
    "MEG_012" => (0.51257, 2.67525, 3.24478, 1.11147, 4.13933, 6.32201),
    "MEG_013" => (-0.51257, 2.67525, 3.24478, -1.11147, 4.13933, 6.32201),
    "MEG_014" => (0.50538, 0.87535, 3.83752, 0.89368, 1.5479, 7.20924),
    "MEG_015" => (-0.50538, 0.87535, 3.83752, -0.89368, 1.5479, 7.20924),
    "MEG_016" => (0.50538, -0.87535, 3.83752, 0.89368, -1.5479, 7.20924),
    "MEG_017" => (-0.50538, -0.87535, 3.83752, -0.89368, -1.5479, 7.20924),
    "MEG_018" => (0.44157, -2.50427, 2.76491, 0.91381, -5.18245, 4.90406),
    "MEG_019" => (-0.44157, -2.50427, 2.76491, -0.91381, -5.18245, 4.90406),
    "MEG_020" => (0.56022, -3.16809, 1.10519, 1.13604, -6.39578, 2.21066),
    "MEG_021" => (-0.56074, -3.168, 1.10519, -1.13708, -6.39559, 2.21066),
    "MEG_022" => (0.56022, -3.27709, -0.59609, 1.14872, -6.58771, 0.21942),
    "MEG_023" => (-0.576, -3.27431, -0.5962, -1.16503, -6.58484, 0.21931),
    "MEG_024" => (0.92333, 4.17235, 1.20548, 2.00217, 7.38566, 1.89996),
    "MEG_025" => (-0.92333, 4.17235, 1.20548, -2.00217, 7.38566, 1.89996),
    "MEG_026" => (1.02514, 3.32279, 2.63742, 2.22293, 5.54346, 5.00502),
    "MEG_027" => (-1.02514, 3.32279, 2.63742, -2.22293, 5.54346, 5.00502),
    "MEG_028" => (0.90968, 1.7238, 3.47337, 1.93358, 2.72985, 6.62156),
    "MEG_029" => (-0.91075, 1.72387, 3.473, -1.93587, 2.72988, 6.62081),
    "MEG_030" => (1.01076, 0.0, 3.83752, 1.78736, 0.0, 7.20924),
    "MEG_031" => (-1.01076, 0.0, 3.83752, -1.78736, 0.0, 7.20924),
    "MEG_032" => (0.93037, -1.61144, 3.41137, 1.92534, -3.33479, 6.24186),
    "MEG_033" => (-0.93037, -1.61144, 3.41137, -1.92534, -3.33479, 6.24186),
    "MEG_034" => (1.02965, -2.82894, 1.94967, 2.13081, -5.85434, 3.21696),
    "MEG_035" => (-1.02965, -2.82894, 1.94967, -2.13081, -5.85434, 3.21696),
    "MEG_036" => (1.11155, -3.07561, 0.25023, 2.27119, -6.23333, 1.05996),
    "MEG_037" => (-1.11155, -3.07561, 0.25023, -2.27119, -6.23333, 1.05996),
    "MEG_038" => (1.37821, 4.03301, 0.38766, 2.98972, 7.09471, 0.3625),
    "MEG_039" => (-1.37821, 4.03301, 0.38766, -2.98972, 7.09471, 0.3625),
    "MEG_040" => (1.59926, 3.67934, 1.66789, 3.46787, 6.31662, 2.90266),
    "MEG_041" => (-1.59926, 3.67934, 1.66789, -3.46787, 6.31662, 2.90266),
    "MEG_042" => (1.59926, 2.33243, 2.93122, 3.46787, 3.39595, 5.64209),
    "MEG_043" => (-1.59926, 2.33243, 2.93122, -3.46787, 3.39595, 5.64209),
    "MEG_044" => (1.61144, 0.93037, 3.41137, 3.33479, 1.92534, 6.24186),
    "MEG_045" => (-1.61144, 0.93037, 3.41137, -3.33479, 1.92534, 6.24186),
    "MEG_046" => (1.61144, -0.93037, 3.41137, 3.33479, -1.92534, 6.24186),
    "MEG_047" => (-1.61144, -0.93037, 3.41137, -3.33479, -1.92534, 6.24186),
    "MEG_048" => (1.27145, -2.20222, 2.76491, 2.6312, -4.55737, 4.90406),
    "MEG_049" => (-1.27145, -2.20222, 2.76491, -2.6312, -4.55737, 4.90406),
    "MEG_050" => (1.61362, -2.78506, 1.09071, 3.27214, -5.61905, 2.18129),
    "MEG_051" => (-1.61407, -2.7848, 1.0907, -3.27306, -5.61852, 2.18127),
    "MEG_052" => (1.62888, -2.89137, -0.61068, 3.32391, -5.79963, 0.18962),
    "MEG_053" => (-1.64275, -2.88336, -0.61098, -3.33826, -5.79135, 0.1893),
    "MEG_054" => (2.06278, 3.53364, 0.8475, 4.47296, 6.00069, 1.12372),
    "MEG_055" => (-2.06278, 3.53364, 0.8475, -4.47296, 6.00069, 1.12372),
    "MEG_056" => (1.84667, 3.00588, 2.29955, 4.00435, 4.85628, 4.27238),
    "MEG_057" => (-1.84667, 3.00588, 2.29955, -4.00435, 4.85628, 4.27238),
    "MEG_058" => (2.00892, 1.56358, 2.88668, 4.25593, 2.49543, 5.34722),
    "MEG_059" => (-1.97677, 1.56552, 2.91489, -4.18768, 2.50074, 5.40664),
    "MEG_060" => (1.8607, 0.0, 3.41137, 3.85068, 0.0, 6.24186),
    "MEG_061" => (-1.86073, 0.0, 3.41137, -3.85068, 0.0, 6.24186),
    "MEG_062" => (1.94798, -1.63455, 2.76491, 4.03123, -3.38261, 4.90406),
    "MEG_063" => (-1.94798, -1.63455, 2.76491, -4.03123, -3.38261, 4.90406),
    "MEG_064" => (1.93511, -2.30617, 1.94967, 4.00461, -4.7725, 3.21696),
    "MEG_065" => (-1.93511, -2.30617, 1.94967, -4.00461, -4.7725, 3.21696),
    "MEG_066" => (2.08904, -2.51166, 0.2289, 4.26844, -5.08104, 1.01638),
    "MEG_067" => (-2.08904, -2.51166, 0.2289, -4.26844, -5.08104, 1.01638),
    "MEG_068" => (2.43321, 2.88136, 1.45931, 5.27622, 4.58626, 2.45038),
    "MEG_069" => (-2.43321, 2.88136, 1.45931, -5.27622, 4.58626, 2.45038),
    "MEG_070" => (2.43321, 2.17533, 2.12153, 5.27622, 3.05529, 3.88634),
    "MEG_071" => (-2.43321, 2.17533, 2.12153, -5.27622, 3.05529, 3.88634),
    "MEG_072" => (2.38955, 0.86972, 2.76491, 4.94504, 1.79985, 4.90406),
    "MEG_073" => (-2.38955, 0.86972, 2.76491, -4.94504, 1.79985, 4.90406),
    "MEG_074" => (2.38955, -0.86972, 2.76491, 4.94504, -1.79985, 4.90406),
    "MEG_075" => (-2.38955, -0.86972, 2.76491, -4.94504, -1.79985, 4.90406),
    "MEG_076" => (2.47238, -2.0651, 1.06348, 5.01358, -4.1591, 2.12607),
    "MEG_077" => (-2.47272, -2.0647, 1.06346, -5.01426, -4.15829, 2.12604),
    "MEG_078" => (2.50107, -2.16367, -0.6382, 5.0982, -4.31565, 0.13349),
    "MEG_079" => (-2.51137, -2.1514, -0.63867, -5.10885, -4.30296, 0.13301),
    "MEG_080" => (2.54021, 2.92425, 0.68688, 5.5195, 4.68347, 0.71098),
    "MEG_081" => (-2.54021, 2.92425, 0.68688, -5.5195, 4.68347, 0.71098),
    "MEG_082" => (2.81067, 2.32514, 1.52142, 6.13327, 3.15736, 2.01067),
    "MEG_083" => (-2.81067, 2.32514, 1.52142, -6.13327, 3.15736, 2.01067),
    "MEG_084" => (2.78632, 1.40783, 1.84839, 5.89386, 2.21359, 3.13893),
    "MEG_085" => (-2.78631, 1.40783, 1.84839, -5.89386, 2.21359, 3.13893),
    "MEG_086" => (2.5429, 0.0, 2.76491, 5.2624, 0.0, 4.90406),
    "MEG_087" => (-2.5429, 0.0, 2.76491, -5.2624, 0.0, 4.90406),
    "MEG_088" => (2.60717, -1.50525, 1.94967, 5.39539, -3.11503, 3.21696),
    "MEG_089" => (-2.60717, -1.50525, 1.94967, -5.39539, -3.11503, 3.21696),
    "MEG_090" => (2.81455, -1.64764, 0.19622, 5.75085, -3.31563, 0.94961),
    "MEG_091" => (-2.81455, -1.64764, 0.19622, -5.75085, -3.31563, 0.94961),
    "MEG_092" => (2.8532, -1.73435, -1.50591, 5.7542, -3.37531, -0.57691),
    "MEG_093" => (-2.8532, -1.73435, -1.50591, -5.7542, -3.37531, -0.57691),
    "MEG_094" => (2.85632, 2.16654, 0.82155, 6.24599, 2.85761, 0.88605),
    "MEG_095" => (-2.85632, 2.16654, 0.82155, -6.24599, 2.85761, 0.88605),
    "MEG_096" => (3.04326, 1.22292, 1.10768, 6.3884, 1.94226, 1.62169),
    "MEG_097" => (-3.04326, 1.22292, 1.10768, -6.3884, 1.94226, 1.62169),
    "MEG_098" => (2.96476, 0.52277, 1.94967, 6.13541, 1.08184, 3.21696),
    "MEG_099" => (-2.96476, 0.52277, 1.94967, -6.13541, 1.08184, 3.21696),
    "MEG_100" => (2.96476, -0.52277, 1.94967, 6.13541, -1.08184, 3.21696),
    "MEG_101" => (-2.96476, -0.52277, 1.94967, -6.13541, -1.08184, 3.21696),
    "MEG_102" => (3.03294, -1.09506, 1.02679, 6.1503, -2.19202, 2.05167),
    "MEG_103" => (-3.03312, -1.09456, 1.02677, -6.15066, -2.19102, 2.05164),
    "MEG_104" => (3.07159, -1.18176, -0.67534, 6.25756, -2.31475, 0.05782),
    "MEG_105" => (-3.07707, -1.16672, -0.67591, -6.26323, -2.29919, 0.05723),
    "MEG_106" => (2.7791, 2.44789, 0.19401, 6.01824, 3.66345, 0.23867),
    "MEG_107" => (-2.7791, 2.44789, 0.19401, -6.01824, 3.66345, 0.23867),
    "MEG_108" => (3.0226, 1.3925, 0.37679, 6.41227, 2.08357, 0.44129),
    "MEG_109" => (-3.0226, 1.3925, 0.37679, -6.41227, 2.08357, 0.44129),
    "MEG_110" => (3.20059, 0.54013, 0.11348, 6.53962, 1.15454, 0.78055),
    "MEG_111" => (-3.20059, 0.54013, 0.11348, -6.53962, 1.15454, 0.78055),
    "MEG_112" => (3.22769, 0.00807, 0.98507, 6.5452, 0.04494, 1.96707),
    "MEG_113" => (-3.22769, 0.0086, 0.98505, -6.5452, 0.046, 1.96703),
    "MEG_114" => (3.20059, -0.58777, 0.15614, 6.53962, -1.15004, 0.86771),
    "MEG_115" => (-3.20059, -0.58777, 0.15614, -6.53962, -1.15004, 0.86771),
    "MEG_116" => (3.14455, 0.87829, -0.52294, 6.53422, 1.56936, -0.45844),
    "MEG_117" => (-3.14455, 0.87829, -0.52294, -6.53422, 1.56936, -0.45844),
    "MEG_118" => (3.27163, -0.06408, -0.71761, 6.66217, -0.03828, -0.02828),
    "MEG_119" => (-3.27163, -0.04807, -0.71822, -6.66217, -0.02172, -0.02891),
    "MEG_120" => (3.24454, 0.48346, -1.58979, 6.63007, 1.0948, -1.22094),
    "MEG_121" => (-3.24454, 0.48346, -1.58979, -6.63007, 1.0948, -1.22095),
    "MEG_122" => (3.24454, -0.65992, -1.54654, 6.63007, -1.24165, -1.13258),
    "MEG_123" => (-3.24454, -0.65992, -1.54654, -6.63007, -1.24165, -1.13258),
    "REF_001" =>
        (-2.26079604, 3.98626183, 5.04439808, -2.20703425, 3.92437924, 4.93090704),
    "REF_002" =>
        (1.93013445, 4.03046866, 5.17689263, 1.8763992, 3.96852956, 5.06341985),
    "REF_003" =>
        (-2.73073962, 4.07852721, 5.1569653, -2.8596759, 4.06162797, 5.1051015),
    "REF_004" =>
        (1.70031266, 4.21202221, 5.57217923, 1.57144014, 4.22797498, 5.62449924),
    "REF_005" =>
        (-2.4058382, 3.78665997, 5.47001894, -2.41506358, 3.66222139, 5.53350068),
    "REF_006" => (2.07781, 3.83073028, 5.60154279, 2.08802749, 3.70619491, 5.66468189),
    "REF_007" => (-4.50056, 0.78066, 1.76423, -5.88573, 0.92199, 1.96135),
    "REF_008" => (4.50056, 0.78066, 1.76423, 5.88573, 0.92199, 1.96135),
    "REF_009" => (-4.31926, 2.18698, -0.37055, -5.69806, 2.46181, -0.34022),
    "REF_010" => (4.31926, 2.18698, -0.37055, 5.69806, 2.46181, -0.34022),
    "REF_011" => (-4.64675, -0.89642, -0.43802, -6.03162, -1.01804, -0.22614),
    "REF_012" => (4.64675, -0.89642, -0.43802, 6.03162, -1.01804, -0.22614),
)
