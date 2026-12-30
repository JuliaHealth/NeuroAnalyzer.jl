export import_ctf

# CTF MEG datasets: folder <name>.ds with <name>.res4 (header), <name>.meg4 (signal; the next
# parts: <name>.1_meg4, …), <name>.hc (head coils), MarkerFile.mrk, ClassFile.cls, BadChannels,
# bad.segments and <name>.eeg (positions of the electrodes); all binary values are big-endian

"""
    import_ctf(file_name; <keyword arguments>)

Load a CTF MEG dataset (`.ds` folder) and return a `NeuroAnalyzer.NEURO` object.

- channels: MEG sensors (axial gradiometers: type `grad`, fT), reference sensors (`meg_ref`, fT), EEG (μV), triggers (`mrk`) and other channels (type from the label or `other`)
- gradient compensation: the signals are imported as stored; the order of the software gradiometer (0–3) is in the header notes and in the upper 16 bits of the coil types (as in FIFF files)
- trials: consecutive trials without a break (system clock channel; without it: trials with no pre-trigger time) are joined into a continuous recording, otherwise each trial is an epoch, with the epoch time relative to the trigger (`continuous`). The classes of the trials (`ClassFile.cls`) are the conditions of the epochs; trials of the class `BAD` are marked as rejected
- averaged datasets: one class is imported (`category`, e.g. `Average`, `PlusMinus`) as an object of data type `erf`; the number of averaged trials is in the header notes
- unfinished recordings: the empty end of the signal (system clock of 0) is skipped
- events: markers of `MarkerFile.mrk` (type `stim`, the value is the name of the marker); without markers: changes of the trigger channels to a value other than 0 (the value is the code)
- bad channels (`BadChannels`) and bad segments (`bad.segments`: markers of type `BAD`)
- sensor positions: in mm, in the head coordinates of the landmarks (x towards the right ear, y towards the nose), if the head coils were measured (`.hc`), otherwise in the coordinates of the device; the geometry of the sensors (`obj.header.recording[:coil_loc]`, m) is in the coordinates of the device: the CTF dewar coordinates rotated by 45° around the z axis and shifted by 190 mm along it, as in FIFF files, with the device → head transform (`:dev_head_t`)

Sampling rates that are not integers are converted (see `import_recording()`).

# Arguments

- `file_name::String`: name of the `.ds` folder or of its `.meg4` or `.res4` file
- `continuous::Union{Nothing, Bool}=nothing`: import the trials as a continuous recording (`true`; the breaks are marked as `boundary`) or as epochs (`false`); `nothing`: detect
- `category::Union{Nothing, String, Int64}=nothing`: class of the trials of epoched and averaged datasets to import, its name or number (in the order of the first occurrence); `nothing`: all epochs, or the first class of an averaged dataset
- `detect_type::Bool=true`: infer the types of the other channels from their labels
- `clean_labels::Bool=true`: normalize the labels of the channels (see `import_recording()`) and remove the number of the system (`MLC11-1706` → `MLC11`)
- `line_frequency::Real=50`: power line frequency in Hz (50 or 60; not stored in the file), saved in the header (`obj.header.recording[:line_frequency]`)

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`import_recording()`
"""
function import_ctf(
    file_name::String;
    continuous::Union{Nothing, Bool} = nothing,
    category::Union{Nothing, String, Int64} = nothing,
    detect_type::Bool = true,
    clean_labels::Bool = true,
    line_frequency::Real = 50,
)::NA.NEURO
    # validate
    ispath(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    line_frequency > 0 || throw(ArgumentError("line_frequency must be > 0."))
    ds = _ctf_dataset(file_name)
    isnothing(ds) && throw(
        ArgumentError(
            "$file_name is not a CTF dataset (.ds folder with .res4 and .meg4 files).",
        ),
    )

    h = _ctf_res4(ds.res4)
    data = _ctf_meg4(ds.meg4, h)
    ch_n = length(h.ch)
    name = [first(split(c.name, '-')) for c in h.ch]

    # end of the recording: the clock is 0
    clk = findfirst(==("SCLK01"), name)
    n = size(data, 2)
    keep = size(data, 3)
    n_end = n
    if !isnothing(clk)
        z = findfirst(iszero, vec(@view data[clk, :, :]))
        if !isnothing(z) && z > 1
            keep, n_end = fldmod1(z - 1, n)
            _info(
                "The recording was stopped after $(z - 1) of $(n * size(data, 3)) samples",
            )
        end
    end

    # time of the first sample of the recording
    clk0 = isnothing(clk) ? 0.0 : data[clk, 1, 1]
    # trials: continuous signal or epochs
    ep_n = size(data, 3)
    averaged = h.nave > 0
    joined =
        isnothing(clk) ? fill(h.pre == 0, ep_n - 1) :
        [
            abs(data[clk, 1, t + 1] - data[clk, n, t] - 1 / h.fs) < 0.5 / h.fs for
            t = 1:(ep_n - 1)
        ]
    is_cont =
        averaged ? false :
        something(continuous, all(joined[1:max(0, keep - 1)]) && isnothing(category))
    averaged && continuous === true &&
        throw(
            ArgumentError("$file_name is an averaged dataset, not a continuous recording."),
        )
    is_cont && !isnothing(category) &&
        throw(ArgumentError("category cannot be used for a continuous recording."))

    cls = _ctf_classes(joinpath(ds.dir, "ClassFile.cls"))
    mrk = _ctf_classes(joinpath(ds.dir, "MarkerFile.mrk"))
    t0 = -h.pre / h.fs
    epochs = nothing
    sel = collect(1:ep_n)
    if is_cont
        data = reshape(data, ch_n, :, 1)
        # (`data` are not copied if all samples are used)
        n_all = (keep - 1) * n + n_end
        n_all == size(data, 2) || (data = data[:, 1:n_all, :])
        sel = collect(1:keep)
    else
        if n_end < n
            keep -= 1
            keep > 0 || throw(ArgumentError("$file_name has no complete trial."))
            _info("The incomplete last trial is skipped")
        end
        cond = map(1:ep_n) do t
            l = [c.name for c in cls if c.name != "BAD" && any(r -> r[1] == t - 1, c.rows)]
            return isempty(l) ? (averaged ? "trial $t" : "") : Base.join(l, "+")
        end
        bad = [
            any(c -> c.name == "BAD" && any(r -> r[1] == t - 1, c.rows), cls) for
            t = 1:ep_n
        ]
        sel = collect(1:keep)
        cats = unique(cond[sel])
        if averaged && isnothing(category)
            category = 1
            length(cats) > 1 && _info(
                "Averaged dataset with $(length(cats)) classes: $(Base.join(cats, ", ")); importing \"$(cats[1])\" (use `category` to choose another one)",
            )
        end
        isnothing(category) || (sel = _egi_category(file_name, cond[sel], cats, category))
        sel == axes(data, 3) || (data = data[:, :, sel])
        epochs = (
            t0 = t0, condition = cond[sel], averaged = averaged, nave = h.nave,
            extra = Pair{Symbol, Any}[:reject => bad[sel]],
        )
        # onsets of the trials (system clock), with the breaks between them
        isnothing(clk) || averaged ||
            push!(epochs.extra, :onset => data[clk, 1, :] .- clk0)
    end

    # types of the channels
    kind = [c.kind for c in h.ch]
    ch_type = map(1:ch_n) do i
        k = kind[i]
        k == 5 && return "meg"
        k in (0, 1) && return "meg_ref"
        k == 9 && return "eeg"
        k == 11 && return "mrk"
        t = detect_type ? _set_channel_types([String(name[i])], "other")[1] : "other"
        return t in ("eog", "ecg", "emg") ? t : "other"
    end

    # markers: time (s) from the start of the imported signal
    markers = _ctf_markers(mrk, h, sel, size(data, 2) * size(data, 3), false)
    if DataFrames.nrow(markers) == 0 && !averaged
        for c in findall(==("mrk"), ch_type), e in _trigger_events(vec(@view data[c, :, :]))
            push!(markers, ("stim", e.start / h.fs, e.len / h.fs, string(e.code), String[]))
        end
    end
    append!(
        markers,
        _ctf_markers(
            _ctf_bad_segments(ds.dir),
            h,
            sel,
            size(data, 2) * size(data, 3),
            true,
        ),
    )
    if is_cont
        b = [t for t = 1:(length(sel) - 1) if !joined[t]]
        gap = [
            isnothing(clk) ? "gap" :
            "gap: $(round(data[clk, t * n + 1, 1] - data[clk, t * n, 1]; digits = 3)) s"
            for t in b
        ]
        append!(markers, _boundary_markers(b .* n ./ h.fs, gap))
    end

    # head coordinates of the landmarks, device coordinates
    hc = _ctf_head_coils(ds.dir, ds.name)
    dewar_dev = [sqrt(0.5) -sqrt(0.5) 0 0; sqrt(0.5) sqrt(0.5) 0 0; 0 0 1 0.19; 0 0 0 1]
    dev_head = isnothing(hc) ? nothing : hc.ctf_head * hc.dewar_ctf * inv(dewar_dev)
    coil_loc = fill(NaN, ch_n, 12)
    coil_id = zeros(Int64, ch_n)
    elec = _ctf_electrodes(ds.dir, ds.name)
    for (i, c) in enumerate(h.ch)
        if kind[i] in (0, 1, 5)
            if sum(abs2, c.pos[1]) < 1.0e-6 || sum(abs2, c.nrm[1]) < 1.0e-6
                _warn(
                    "MEG channel $(c.name) has no position: imported as a channel of type `other`.",
                )
                ch_type[i] = "other"
                continue
            end
            # a positive gain: the normal points in the opposite direction
            ez = LinearAlgebra.normalize(c.nrm[1]) .* (c.proper_gain > 0 ? -1 : 1)
            r = c.pos[1]
            ex, ey = _meg_plane(ez)
            coil_id[i] = kind[i] == 0 ? 5002 : kind[i] == 1 ? 5003 : 5001
            if kind[i] == 1
                d = c.pos[1] .- c.pos[2]
                len = LinearAlgebra.norm(d)
                len > 0 && (d ./= len)
                if abs(LinearAlgebra.dot(d, ez)) < 1.0e-3
                    # off-diagonal gradiometer: ex is the direction of the gradient
                    coil_id[i] = 5004
                    r = r .- len / 2 .* d
                    ex, ey = d, LinearAlgebra.cross(ez, d)
                end
            end
            coil_loc[i, :] = _meg_loc(dewar_dev, r, ex, ey, ez)
            coil_id[i] |= c.grad_order << 16
        elseif kind[i] == 9
            coil_id[i] = 1
            p = something(get(elec, lowercase(name[i]), nothing), c.pos[1])
            isnothing(hc) || sum(abs2, p) < 1.0e-8 ||
                (coil_loc[i, 1:3] = hc.ctf_head[1:3, 1:3] * p .+ hc.ctf_head[1:3, 4])
        end
    end
    order = unique(c.grad_order for c in h.ch if c.kind == 5)

    # labels without the number of the system
    clabels = clean_labels && allunique(name) ? String.(name) : [c.name for c in h.ch]
    f = joinpath(ds.dir, "BadChannels")
    bads = isfile(f) ? strip.(readlines(f)) : SubString{String}[]
    lp = [f.freq for f in h.filters if f.type == 1]
    hp = [f.freq for f in h.filters if f.type == 2]
    return _meg_object(;
        file_name = ds.dir, file_type = "CTF", data = data, fs = h.fs,
        clabels = clabels, ch_type = ch_type,
        units = [
            k in (0, 1, 5) ? "T" : k in (9, 10) ? "V" : k == 13 ? "m" : "" for k in kind
        ],
        coil_id = coil_id, coil_loc = coil_loc, dev_head = dev_head, markers = markers,
        bad_channels = [first(split(c.name, '-')) in bads || c.name in bads for c in h.ch],
        clean_labels = clean_labels, line_frequency = line_frequency,
        lowpass = isempty(lp) ? 0.0 : minimum(lp),
        highpass = isempty(hp) ? 0.0 : maximum(hp),
        recording = h.title, recording_date = h.date, recording_time = h.time,
        subject_id = h.subject,
        notes = [
            "Averaged trials" => averaged ? h.nave : "",
            "Gradient compensation (order)" => Base.join(order, ", "),
            "Run description" => h.desc,
        ],
        epochs = epochs,
    )
end

# files of the dataset `file_name` (the folder or its .res4 / .meg4 file) belongs to; `nothing`
# if this is not a CTF dataset
function _ctf_dataset(
    file_name::String,
)::Union{
    Nothing,
    @NamedTuple{
        dir::String,
        name::String,
        res4::String,
        meg4::Vector{String},
    },
}
    dir = rstrip(isdir(file_name) ? file_name : dirname(abspath(file_name)), ['/', '\\'])
    lowercase(splitext(dir)[2]) == ".ds" || return nothing
    isdir(file_name) || lowercase(splitext(file_name)[2]) in (".res4", ".meg4") ||
        occursin(r"\.\d+_meg4$", file_name) || return nothing
    files = readdir(dir)
    # (the folder may have been renamed)
    k = findall(f -> endswith(f, ".res4"), files)
    isempty(k) && return nothing
    name = basename(dir)[1:(end - 3)]
    r = "$name.res4" in files ? "$name.res4" : files[k[1]]
    name = r[1:(end - 5)]
    m = [
        "$name.meg4";
        ["$name.$(i)_meg4" for i = 1:count(f -> endswith(f, "_meg4"), files)]
    ]
    m[1] in files || return nothing
    return (
        dir = String(dir), name = name, res4 = joinpath(dir, r),
        meg4 = [joinpath(dir, f) for f in m if f in files],
    )
end

# header (.res4)
function _ctf_res4(
    file_name::String,
)::@NamedTuple{
    nave::Int64,
    fs::Float64,
    n::Int64,
    ep_n::Int64,
    pre::Int64,
    title::String,
    subject::String,
    desc::String,
    date::String,
    time::String,
    filters::Vector{@NamedTuple{freq::Float64, type::Int64}},
    ch::Vector{
        @NamedTuple{
            name::String,
            kind::Int64,
            proper_gain::Float64,
            gain::Float64,
            grad_order::Int64,
            pos::Vector{Vector{Float64}},
            nrm::Vector{Vector{Float64}},
        },
    },
}
    io = IOBuffer(read(file_name))
    startswith(String(read(io, 8)), "MEG4") ||
        throw(ArgumentError("$file_name is not a CTF header file."))
    io.size > 1844 || throw(ArgumentError("$file_name is truncated."))
    int(o, T) = (seek(io, o); Int64(_be_read(io, T)))
    txt(o, n) = (seek(io, o); _text_read(io, n))
    nave = int(776, Int16)
    time, date = txt(778, 255), txt(1033, 255)
    # (the fields may be swapped)
    occursin('/', time) && occursin(':', date) && ((time, date) = (date, time))
    n, ch_n = int(1288, Int32), int(1292, Int16)
    seek(io, 1296)
    fs = _be_read(io, Float64)
    ep_n, pre = int(1312, Int16), int(1316, Int32)
    title, subject = txt(1392, 256), txt(1712, 32)
    len = int(1836, Int32)
    (n > 0 && ch_n > 0 && ep_n > 0 && fs > 0 && len >= 0) ||
        throw(ArgumentError("$file_name: invalid header."))
    seek(io, 1844)
    desc = _text_read(io, len)
    filters = map(1:_be_read(io, Int16)) do _
        freq = _be_read(io, Float64)
        _, type, par = _be_read(io, Int32), _be_read(io, Int32), _be_read(io, Int16)
        skip(io, 8 * par)
        return (freq = freq, type = Int64(type))
    end
    names = [_text_read(io, 32) for _ = 1:ch_n]
    ch = map(names) do l
        o = position(io)
        kind = Int64(_be_read(io, Int16))
        skip(io, 6)
        proper_gain, q_gain = _be_read(io, Float64), _be_read(io, Float64)
        order = int(o + 42, Int16)
        # the first two coils: position (cm, converted to m) and normal, dewar coordinates
        pos, nrm = Vector{Float64}[], Vector{Float64}[]
        for k = 0:1
            seek(io, o + 48 + 80 * k)
            push!(pos, _be_read(io, Float64, 3) ./ 100)
            skip(io, 8)
            push!(nrm, _be_read(io, Float64, 3))
        end
        seek(io, o + 1328)
        return (name = l, kind = kind, proper_gain = proper_gain,
            gain = 1 / (proper_gain * q_gain),
            grad_order = order, pos = pos, nrm = nrm)
    end
    return (
        nave = nave, fs = fs, n = n, ep_n = ep_n, pre = pre, title = title,
        subject = subject,
        desc = desc, date = _ctf_date(date),
        time = occursin(r"^\d+:\d+(:\d+)?$", time) ? time : "",
        filters = filters, ch = ch,
    )
end

# ISO date from the formats of the CTF software ("" if not recognized)
function _ctf_date(s::String)::String
    for f in ("d/m/yyyy", "d-u-yyyy", "e, u d, yyyy", "yyyy/m/d")
        d = tryparse(Date, s, Dates.DateFormat(f))
        isnothing(d) || Dates.year(d) < 1900 || return Dates.format(d, "yyyy-mm-dd")
    end
    return ""
end

# signal: channels × samples × trials (T, V, …); stored trial by trial and channel by channel
function _ctf_meg4(files::Vector{String}, h::NamedTuple)::Array{Float64, 3}
    ch_n = length(h.ch)
    len = 4 * ch_n * h.n
    ep = Int64[]
    for f in files
        s = filesize(f) - 8
        s % len == 0 || _warn("$f is truncated: only complete trials are imported.")
        push!(ep, max(0, s ÷ len))
    end
    sum(ep) > 0 || throw(ArgumentError("$(files[1]) has no complete trial."))
    sum(ep) == h.ep_n || _info("$(sum(ep)) trials found ($(h.ep_n) in the header)")
    data = Array{Float64}(undef, ch_n, h.n, sum(ep))
    buf = Matrix{Int32}(undef, h.n, ch_n)
    gain = Float64[c.gain for c in h.ch]
    t = 0
    for (f, k) in zip(files, ep)
        open(f) do io
            startswith(String(read(io, 8)), "MEG4") ||
                throw(ArgumentError("$f is not a CTF signal file."))
            for _ = 1:k
                read!(io, buf)
                t += 1
                _transpose_samples!(@view(data[:, :, t]), buf, ntoh, gain)
            end
        end
    end
    return data
end

# marker or class file: name and the rows (number of the trial, from 0, and time in s) of each
# marker / class
function _ctf_classes(
    file_name::String,
)::Vector{@NamedTuple{
    name::String,
    rows::Vector{Vector{Float64}},
}}
    out = NamedTuple{(:name, :rows), Tuple{String, Vector{Vector{Float64}}}}[]
    isfile(file_name) || return out
    lines = strip.(readlines(file_name))
    i = 1
    while i <= length(lines)
        if lines[i] == "NAME:" && i < length(lines)
            push!(out, (name = String(lines[i + 1]), rows = Vector{Float64}[]))
            i += 1
        elseif startswith(lines[i], "TRIAL NUMBER") && !isempty(out)
            while i < length(lines) && !isempty(lines[i + 1])
                v = tryparse.(Float64, split(lines[i + 1]))
                any(isnothing, v) && break
                push!(out[end].rows, Float64.(v))
                i += 1
            end
        end
        i += 1
    end
    return out
end

# bad segments (trial from 1, start and end in s) as one class with the rows trial (from 0), start, length
function _ctf_bad_segments(
    dir::String,
)::Vector{@NamedTuple{
    name::String,
    rows::Vector{Vector{Float64}},
}}
    f = joinpath(dir, "bad.segments")
    rows = Vector{Float64}[]
    for l in (isfile(f) ? readlines(f) : String[])
        v = tryparse.(Float64, split(l))
        (length(v) >= 3 && !any(isnothing, v[1:3])) || continue
        push!(rows, [v[1] - 1, v[2], v[3] - v[2]])
    end
    return [(name = "BAD", rows = rows)]
end

# markers of the imported trials `sel`; time relative to the trigger → from the start of the signal
function _ctf_markers(
    cls::Vector{<:NamedTuple},
    h::NamedTuple,
    sel::Vector{Int64},
    n::Int64,
    bad::Bool,
)::DataFrame
    markers = _egi_markers()
    n_out = 0
    for c in cls, r in c.rows
        e = findfirst(==(round(Int64, r[1]) + 1), sel)
        isnothing(e) && continue
        t = ((e - 1) * h.n + h.pre) / h.fs + (length(r) > 1 ? r[2] : 0.0)
        if !(-0.5 / h.fs <= t < n / h.fs)
            n_out += 1
            continue
        end
        push!(
            markers,
            (bad ? "BAD" : "stim", max(0.0, t), bad ? r[3] : 0.0, c.name, String[]),
        )
    end
    n_out > 0 && _info("$n_out event$(_pl(n_out)) outside the signal skipped")
    return markers
end

# head coils: transforms dewar → CTF head coordinates → head coordinates of the landmarks (m);
# `nothing` if they were not measured
function _ctf_head_coils(
    dir::String,
    name::String,
)::Union{Nothing, @NamedTuple{
    dewar_ctf::Matrix{Float64},
    ctf_head::Matrix{Float64},
}}
    f = joinpath(dir, "$name.hc")
    isfile(f) || return nothing
    pts = Dict{Tuple{String, String}, Vector{Float64}}()
    lines = readlines(f)
    for (i, l) in enumerate(lines)
        m = match(r"^measured\s+(.+?)\s+coil position relative to (dewar|head)"i, strip(l))
        (isnothing(m) || i + 3 > length(lines)) && continue
        v = [tryparse(Float64, strip(last(split(lines[i + k], '=')))) for k = 1:3]
        any(isnothing, v) && continue
        k = lowercase(m[1])
        k = k == "left ear" ? "lpa" : k == "right ear" ? "rpa" : k
        get!(pts, (k, lowercase(m[2])), Float64.(v) ./ 100)
    end
    coils = [
        k for k in ("nasion", "lpa", "rpa", "spare") if
        haskey(pts, (k, "dewar")) && haskey(pts, (k, "head"))
    ]
    if length(setdiff(coils, ["spare"])) < 3
        _info("The positions of the head coils are not in $f")
        return nothing
    end
    p(w) = permutedims(reduce(hcat, [pts[(k, w)] for k in coils]))
    T = _coreg_fit(p("dewar"), p("head"), ones(length(coils)))
    err =
        maximum(LinearAlgebra.norm.(eachrow(_apply_transform(T, p("dewar")) .- p("head"))))
    err > 0.005 && _warn(
        "The positions of the head coils in the dewar and head coordinates differ by up to $(round(1000 * err; digits = 1)) mm.",
    )
    return (
        dewar_ctf = T,
        ctf_head = head_frame(
            pts[("nasion", "head")],
            pts[("lpa", "head")],
            pts[("rpa", "head")],
        ),
    )
end

# positions of the electrodes (.eeg: number, label, x, y, z in cm; CTF head coordinates; m)
function _ctf_electrodes(dir::String, name::String)::Dict{String, Vector{Float64}}
    f = joinpath(dir, "$name.eeg")
    d = Dict{String, Vector{Float64}}()
    for l in (isfile(f) ? readlines(f) : String[])
        w = split(l)
        length(w) == 5 || continue
        p = tryparse.(Float64, w[3:5])
        any(isnothing, p) || (d[lowercase(w[2])] = Float64.(p) ./ 100)
    end
    return d
end
