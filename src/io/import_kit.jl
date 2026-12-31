export import_kit

# KIT / Yokogawa / Ricoh MEG recordings (.con, .sqd): one little-endian file, a table of
# directories (offset, size, maximum number and number of the items) followed by the sections

"""
    import_kit(file_name; <keyword arguments>)

Load a KIT / Yokogawa / Ricoh MEG recording (`.con`, `.sqd`) and return a `NeuroAnalyzer.NEURO` object.

- continuous recordings and recordings with raw epochs
- averaged files (also marker measurements, `.mrk`): an object of data type `avg` with the average as its only epoch; the number of averaged epochs is stored in the header (`obj.header.recording[:nave]`)
- files older than version 2.003 are read only for the systems with a known scaling (NYU 2008–2010, UMD 2004), with a warning
- channels: MEG sensors (axial gradiometers: type `grad`, fT), reference sensors (`meg_ref`, fT), EEG and ECG (μV), triggers (`mrk`, V: analog signals) and other channels (`other`, V)
- events: pulses of the trigger channels (more than 1.25 V, with a range of the signal above 2.5 V; both polarities) are markers of type `stim`; the value is the label of the trigger channel and the length is the length of the pulse
- sensor positions: in mm, in the head coordinates of the landmarks (x towards the right ear, y towards the nose), if the position of the head is known, otherwise in the coordinates of the device; the geometry of the sensors (`obj.header.recording[:coil_loc]`, m) is in the coordinates of the device, with the device → head transform (`:dev_head_t`)
- position of the head: from the coregistration stored in the file, or from the marker coils (`mrk`) and their digitized positions (`elp`)

Sampling rates that are not integers are converted (see `import_recording()`).

# Arguments

- `file_name::String`: name of the file to load
- `mrk::String=""`: marker measurement of the head coils (`.mrk`, `.sqd`)
- `elp::String=""`: Polhemus file with the landmarks and the digitized head coils (`.elp`); needed with `mrk`
- `clean_labels::Bool=true`: normalize the labels of the channels (see `import_recording()`)
- `line_frequency::Real=50`: power line frequency in Hz (50 or 60; not stored in the file), saved in the header (`obj.header.recording[:line_frequency]`)

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`import_recording()`
"""
function import_kit(
    file_name::String;
    mrk::String = "",
    elp::String = "",
    clean_labels::Bool = true,
    line_frequency::Real = 50,
)::NA.NEURO
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    line_frequency > 0 || throw(ArgumentError("line_frequency must be > 0."))
    isempty(mrk) == isempty(elp) ||
        throw(ArgumentError("mrk and elp must be used together."))
    for f in (mrk, elp)
        isempty(f) || isfile(f) || throw(ArgumentError("File $f cannot be loaded."))
    end
    _is_kit(file_name) ||
        throw(ArgumentError("$file_name is not a KIT / Yokogawa / Ricoh file."))

    h = _kit_header(file_name)
    data = _kit_read(file_name, h)
    ch_n, n, ep_n = size(data)

    # device → head transform (m)
    head = isempty(mrk) ? h.dig : _kit_dig(mrk, elp)
    dev_head = nothing
    T = nothing
    if !isnothing(head)
        T = head_frame(head.nasion, head.lpa, head.rpa)
        q = _apply_transform(T, head.coils)
        dev_head = _coreg_fit(head.dev, q, ones(size(q, 1)))
        err =
            maximum(LinearAlgebra.norm.(eachrow(_apply_transform(dev_head, head.dev) .- q)))
        err > 0.005 && _warn(
            "The measured head coils do not match the digitized coils (up to $(round(1000 * err; digits = 1)) mm): the positions of the MEG sensors relative to the head are not accurate.",
        )
    end

    # labels, types and geometry
    count_l = Dict{String, Int64}()
    clabels = String[]
    ch_type = String[]
    coil_id = zeros(Int64, ch_n)
    coil_class = fill("", ch_n)
    coil_loc = fill(NaN, ch_n, 12)
    for (i, c) in enumerate(h.ch)
        l = c.name
        if c.type in _KIT_MEG
            isempty(l) && (l = "MEG " * lpad(i, 3, '0'))
            push!(ch_type, c.type > 0x100 ? "meg_ref" : "meg")
            coil_id[i] =
                c.type == 0x101 ? 6002 : c.type == 2 ? 6001 : c.type == 1 ? 2000 : 0
            coil_class[i] = c.type == 1 ? "mag" : c.type == 3 ? "pgrad" : "agrad"
            θ, φ = deg2rad(c.loc[4]), deg2rad(c.loc[5])
            ez = [sin(θ) * cos(φ), sin(θ) * sin(φ), cos(θ)]
            coil_loc[i, :] = _meg_loc(_KIT_RAS, c.loc[1:3], _meg_plane(ez)..., ez)
        else
            t, p = get(_KIT_OTHER, c.type, ("other", "MISC"))
            count_l[p] = get(count_l, p, 0) + 1
            l in ("", "EEG") && (l = p * " " * lpad(count_l[p], 3, '0'))
            push!(ch_type, t)
            if t == "eeg"
                coil_id[i] = 1
                q = get(h.electrodes, lowercase(c.name), nothing)
                isnothing(q) || isnothing(h.dig) ||
                    (
                        coil_loc[i, 1:3] = _apply_transform(
                            head_frame(h.dig.nasion, h.dig.lpa, h.dig.rpa),
                            permutedims(q),
                        )
                    )
            end
        end
        push!(clabels, l)
    end

    markers = _egi_markers()
    for i in findall(==("mrk"), ch_type),
        e in _analog_trigger_events(vec(@view data[i, :, :]))

        push!(markers, ("stim", e.start / h.fs, e.len / h.fs, clabels[i], String[]))
    end

    date, time = _unix_date_time(h.time)
    return _meg_object(;
        file_name = file_name, file_type = "KIT", data = data, fs = h.fs,
        clabels = clabels, ch_type = ch_type,
        units = [t in ("meg", "meg_ref") ? "T" : "V" for t in ch_type],
        coil_id = coil_id, coil_loc = coil_loc, coil_class = coil_class,
        dev_head = dev_head,
        markers = markers, clean_labels = clean_labels, line_frequency = line_frequency,
        lowpass = h.lowpass, highpass = h.highpass, notch = h.notch,
        recording_date = date, recording_time = time,
        notes = [
            "System" => h.system, "Comment" => h.comment,
            "Averaged epochs" => h.nave > 0 ? h.nave : "",
        ],
        epochs = h.epoched ?
                 (
            t0 = -h.pre / h.fs,
            condition = fill("", ep_n),
            extra = Pair{Symbol, Any}[],
            averaged = h.nave > 0,
            nave = h.nave,
        ) : nothing,
    )
end

# types of the MEG sensors (+ 0x100: reference sensors): magnetometer, axial gradiometer, planar
# gradiometer, 2nd order axial gradiometer
const _KIT_MEG = (1, 2, 3, 4, 0x101, 0x102, 0x103, 0x104)
# other channels: type and the prefix of the label if the channel has no name
const _KIT_OTHER = Dict(
    -1 => ("mrk", "TRIGGER"),
    -2 => ("eeg", "EEG"),
    -3 => ("ecg", "ECG"),
    -4 => ("other", "MISC"),
)
# coordinates of the KIT device (x to the front, y to the left) → x to the right, y to the front
const _KIT_RAS = [0.0 -1 0 0; 1 0 0 0; 0 0 1 0; 0 0 0 1]
# gains and filters of the amplifiers
const _KIT_GAIN = (1, 2, 5, 10, 20, 50, 100, 200)
const _KIT_HP = (
    (0, 1, 3, 3),
    (0, 0.03, 0.1, 0.3, 1, 3, 10, 30),
    (0, 0.03, 0.1, 0.3, 1, 3, 10, 30),
    (0, 1, 3, 10, 30, 100, 200, 500),
)
const _KIT_LP = (
    (10, 20, 50, 100, 200, 500, 1000, 2000), (10, 20, 50, 100, 200, 500, 1000, 2000),
    (10, 20, 50, 100, 200, 500, 1000, 10000),
    (10, 30, 100, 300, 1000, 2000, 5000, 10000),
)
const _KIT_NOTCH = ((0, 50, 60, 60), (0, 0, 0), (0, 60, 50, 50))
# type of the electronics → rows of the tables above
const _KIT_FLL = Dict(
    0 => (1, 1, 1), 10 => (1, 1, 1), 20 => (1, 1, 1), 50 => (2, 1, 1), 60 => (2, 1, 1),
    100 => (3, 3, 3), 101 => (1, 3, 2), 120 => (3, 3, 3), 200 => (4, 4, 3),
    300 => (2, 2, 2),
)
# systems with a known scaling of the files older than version 2.003
const _KIT_OLD = (32, 33, 34, 51)

# KIT file: the first directory describes the table of the directories itself (at the start of
# the file, 16 bytes per item)
_is_kit(b::Vector{UInt8})::Bool =
    length(b) >= 32 && (d = Int64.(ltoh.(reinterpret(Int32, b[1:32])));
        d[1] == 0 && d[2] == 16 && 9 < d[4] <= d[3] <= 1024 && d[5] >= 16 * d[4])
_is_kit(file_name::String)::Bool = _is_kit(open(io -> read(io, 32), file_name))

# directories: offset, size and number of the items; section `i` is counted from 0
function _kit_dirs(io::IO)::Vector{NamedTuple{(:offset, :size, :count), NTuple{3, Int64}}}
    rd() = (
        o = _le_read(io, UInt32);
        v = _le_read(io, Int32, 3);
        (offset = Int64(o), size = Int64(v[1]), count = Int64(v[3]))
    )
    seekstart(io)
    d = [rd()]
    append!(d, [rd() for _ = 2:d[1].count])
    return d
end

# landmarks and head coils (digitized, measured), see _kit_file_dig() and _kit_dig()
const _KIT_DIG = @NamedTuple{
    nasion::Vector{Float64},
    lpa::Vector{Float64},
    rpa::Vector{Float64},
    coils::Matrix{Float64},
    dev::Matrix{Float64},
}

function _kit_header(
    file_name::String,
)::@NamedTuple{
    ch::Vector{@NamedTuple{type::Int64, name::String, loc::Vector{Float64}, gain::Float64}},
    scale::Vector{Float64},
    fs::Float64,
    n::Int64,
    ep_n::Int64,
    pre::Int64,
    epoched::Bool,
    nave::Int64,
    offset::Int64,
    bits::Int64,
    time::Int64,
    comment::String,
    system::String,
    highpass::Float64,
    lowpass::Float64,
    notch::Float64,
    dig::Union{Nothing, _KIT_DIG},
    electrodes::Dict{String, Vector{Float64}},
}
    return open(file_name) do io
        d = _kit_dirs(io)
        i32() = Int64(_le_read(io, Int32))
        f64() = _le_read(io, Float64)
        go(k) = seek(io, d[k + 1].offset)

        # system
        go(1)
        ver, rev, sys = i32(), i32(), i32()
        names = [_text_read(io, 128) for _ = 1:2]
        ch_n = i32()
        comment = _text_read(io, 256)
        time = i32()
        skip(io, 4 * 5)
        fll = (skip(io, 4 * 3); i32())
        # (trigger type, type of the A/D board, reserved)
        skip(io, 4 * (3 + 1 + 3 + 1 + 29))
        old = (ver, rev) < (2, 3)
        range = (ver, rev) <= (2, 3) ? Float64(i32()) : f64()
        skip(io, 4)
        bits, stored = i32(), Float64(i32())
        ch_n > 0 || throw(ArgumentError("$file_name: invalid number of channels."))
        bits in (16, 32) ||
            throw(ArgumentError("$file_name: signals of $bits bits are not supported."))
        if old
            sys in _KIT_OLD || throw(
                ArgumentError(
                    "$file_name: files of version $ver.$(lpad(rev, 3, '0')) are not supported; open the file in MEG160 and save it in the current format.",
                ),
            )
            _warn(
                "File of an old version ($ver.$(lpad(rev, 3, '0'))): the known scaling of the system $sys is used; check the amplitudes.",
            )
            range, stored = 5.0, 11.0
        end
        if !haskey(_KIT_FLL, fll)
            k = maximum(filter(<(fll), collect(keys(_KIT_FLL))); init = 0)
            _warn(
                "Unknown type of the electronics ($fll): the settings of the type $k are used; check the amplitudes and the filters.",
            )
            fll = k
        end

        # channels
        ch = map(0:(ch_n - 1)) do i
            seek(io, d[5].offset + i * d[5].size)
            type = i32()
            # reference sensors of the system 52 are marked as unused channels
            sys == 52 && i < 160 && type == 0 && (type = 0x101)
            loc = Float64[]
            name = ""
            gain = 0.0
            if type in _KIT_MEG
                loc = _le_read(io, Float64, 5)
                type in (1, 2) && (skip(io, 16); name = _text_read(io, 6))
            elseif haskey(_KIT_OTHER, type)
                skip(io, 8)
                name = _text_read(io, type == -2 ? 8 : 32)
                type == -2 && (skip(io, 6); gain = f64())
                type == -3 && (skip(io, 8); gain = f64())
            elseif type != 0
                throw(
                    ArgumentError(
                        "$file_name: unknown type of the channel $(i + 1) ($type).",
                    ),
                )
            end
            return (type = type, name = name, loc = loc, gain = gain)
        end

        # sensitivity (offset, V; gain, T/V), gain and filters of the amplifier
        go(5)
        sens = reshape(_le_read(io, Float64, 2 * ch_n), 2, ch_n)
        all(iszero, sens[1, :]) || _warn("The offsets of the channels are not used.")
        go(7)
        amp = i32() & 0xffffffff
        bit(o, n) = ((amp >> o) & (2^n - 1)) + 1
        if fll >= 100
            gain = _KIT_GAIN[bit(12, 3)] * _KIT_GAIN[bit(28, 3)] * _KIT_GAIN[bit(24, 3)]
            hp, lp, bs = bit(8, 3), bit(16, 3), bit(0, 2)
        else
            gain = _KIT_GAIN[bit(11, 2)] * _KIT_GAIN[bit(0, 3)]
            hp, lp, bs = bit(4, 3), bit(8, 3), bit(14, 2)
        end
        row = _KIT_FLL[fll]
        opt(t, k) = Float64(t[min(k, length(t))])

        # factors: digital values → T, V
        volt = range / 2.0^stored
        scale = map(1:ch_n) do i
            ch[i].type in _KIT_MEG && return volt / gain * sens[2, i]
            ch[i].type in (-2, -3) && ch[i].gain != 0 &&
                return ch[i].gain / 2.0^(stored - 14)
            return volt
        end

        # acquisition: continuous (1), averaged (2), epochs (3)
        go(8)
        acq, fs = i32(), f64()
        acq in (1, 2, 3) ||
            throw(ArgumentError("$file_name: unknown type of the acquisition ($acq)."))
        fs > 0 || throw(ArgumentError("$file_name: invalid sampling rate."))
        n, pre, ep_n, nave = if acq == 1
            skip(io, 4)
            i32(), 0, 1, 0
        else
            # samples of an epoch, samples before the trigger, planned and recorded epochs
            v = [i32() for _ = 1:4]
            acq == 2 ? (v[1], v[2], 1, max(1, v[4])) : (v[1], v[2], v[4], 0)
        end
        # section of the signal: raw data (digital values) or the average (64-bit numbers, means
        # of the digital values)
        sec = d[acq == 2 ? 11 : 10]
        acq == 2 && sec.size != 8 &&
            throw(ArgumentError("$file_name: unknown format of the averaged signal."))
        (n > 0 && ep_n > 0) || throw(ArgumentError("$file_name has no signal."))

        dig, electrodes = _kit_file_dig(io, d)
        return (
            ch = ch, scale = scale, fs = fs, n = n, ep_n = ep_n, pre = pre,
            epoched = acq != 1, nave = nave,
            offset = sec.offset, bits = bits, time = time, comment = comment,
            system = Base.join(filter(!isempty, replace.(names, '\n' => '/')), ", ") *
                     " ($sys)",
            highpass = opt(_KIT_HP[row[1]], hp), lowpass = opt(_KIT_LP[row[2]], lp),
            notch = opt(_KIT_NOTCH[row[3]], bs), dig = dig, electrodes = electrodes,
        )
    end
end

# signal: channels × samples × epochs (T, V)
function _kit_read(file_name::String, h::NamedTuple)::Array{Float64, 3}
    ch_n = length(h.ch)
    T = h.nave > 0 ? Float64 : h.bits == 16 ? Int16 : Int32
    n, ep_n = h.n, h.ep_n
    k = max(0, filesize(file_name) - h.offset) ÷ (sizeof(T) * ch_n)
    if k < n * ep_n
        h.epoched ? (ep_n = k ÷ n) : (n = k)
        n * ep_n > 0 || throw(ArgumentError("$file_name has no signal."))
        _warn(
            "The signal is truncated: $(h.epoched ? "$ep_n of $(h.ep_n) epochs" : "$n of $(h.n) samples") imported.",
        )
    end
    x = Array{T}(undef, ch_n, n, ep_n)
    open(io -> (seek(io, h.offset); read!(io, x)), file_name)
    data = Array{Float64}(undef, ch_n, n, ep_n)
    _scale_samples!(data, x, ltoh, Vector{Float64}(h.scale))
    return data
end

# coregistration items: measured positions of the head coils (m, device; `nothing`: not measured)
# of the last item (`all`: also of an item whose coregistration was not completed)
function _kit_coils(
    io::IO,
    dir::NamedTuple;
    all::Bool = false,
)::Vector{Union{Nothing, Vector{Float64}}}
    coils = Union{Nothing, Vector{Float64}}[]
    seek(io, dir.offset)
    for _ = 1:dir.count
        done = _le_read(io, Int32)
        skip(io, 2 * 16 * 8)
        m = _le_read(io, Int32)
        p = map(1:m) do _
            f = _le_read(io, Int32, 4)
            skip(io, 3 * 8)
            x = _le_read(io, Float64, 3)
            return f[4] != 0 ? _apply_transform(_KIT_RAS, permutedims(x))[1, :] : nothing
        end
        (all || done != 0) && (coils = p)
        skip(io, 256)
    end
    return coils
end

# digitized points stored in the file: landmarks, digitized and measured head coils (m;
# `nothing`: not stored) and the positions of the electrodes
function _kit_file_dig(
    io::IO,
    d::Vector{<:NamedTuple},
)::Tuple{Union{Nothing, _KIT_DIG}, Dict{String, Vector{Float64}}}
    pts = Dict{String, Vector{Float64}}()
    (length(d) > 26 && d[27].count > 0 && d[13].count > 0) || return nothing, pts
    seek(io, d[27].offset)
    for _ = 1:d[27].count
        l = lowercase(_text_read(io, 8))
        p = _le_read(io, Float64, 3)
        isempty(l) || !all(isfinite, p) || (pts[l] = p)
    end
    coils = _kit_coils(io, d[13])
    lm = [pop!(pts, k, nothing) for k in ("fidnz", "fidt9", "fidt10")]
    hpi = [pop!(pts, "hpi_$k", nothing) for k = 1:5]
    k = [i for i = 1:min(5, length(coils)) if !isnothing(hpi[i]) && !isnothing(coils[i])]
    if any(isnothing, lm) || length(k) < 3
        _info(
            "The coregistration of the file is not complete: the position of the head is not used",
        )
        return nothing, pts
    end
    m(v) = permutedims(reduce(hcat, v[k]))
    return (nasion = lm[1], lpa = lm[2], rpa = lm[3], coils = m(hpi), dev = m(coils)), pts
end

# landmarks and head coils from a marker measurement (.mrk) and a Polhemus file (.elp)
function _kit_dig(mrk::String, elp::String)::_KIT_DIG
    _is_kit(mrk) || throw(ArgumentError("$mrk is not a KIT marker file."))
    coils = open(io -> (d = _kit_dirs(io); _kit_coils(io, d[13]; all = true)), mrk)
    # %F: nasion, left, right; other lines with 3 numbers: head coils (m)
    num(w) = length(w) == 3 ? tryparse.(Float64, w) : [nothing]
    fid = Vector{Float64}[]
    pts = Vector{Float64}[]
    for l in eachline(elp)
        f = startswith(l, "%F")
        v = num(split(f ? l[3:end] : l))
        any(isnothing, v) || push!(f ? fid : pts, Float64.(v))
    end
    length(fid) == 3 || throw(ArgumentError("$elp does not contain the 3 landmarks."))
    k = [i for i = 1:min(length(pts), length(coils)) if !isnothing(coils[i])]
    (length(pts) == length(coils) && length(k) >= 3) ||
        throw(
            ArgumentError(
                "The head coils of $mrk ($(length(coils))) and $elp ($(length(pts))) do not match.",
            ),
        )
    m(v) = permutedims(reduce(hcat, v[k]))
    return (nasion = fid[1], lpa = fid[2], rpa = fid[3], coils = m(pts), dev = m(coils))
end
