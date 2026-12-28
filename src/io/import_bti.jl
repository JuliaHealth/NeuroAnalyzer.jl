export import_bti

# BTi / 4D Neuroimaging MEG recordings: folder with the signal ("processed data file", e.g.
# c,rfDC; its header is at the end of the file), config (system and channels) and hs_file
# (digitized head shape); all values are big-endian

"""
    import_bti(file_name; <keyword arguments>)

Load a BTi / 4D Neuroimaging MEG recording (Magnes 2500 WH, 3600 WH) and return a `NeuroAnalyzer.NEURO` object.

A recording is a folder with the signal (e.g. `c,rfDC`), the file `config` and, optionally, the digitized head shape `hs_file`.

- channels: MEG sensors (magnetometers: type `mag`; axial gradiometers: type `grad`; fT), sorted by their number, reference sensors (`meg_ref`, fT), EEG (μV; `eog`, `ecg`, `emg` from the label), triggers (`mrk`) and other channels
- weights of the reference sensors are not applied
- recordings with several epochs of the same length: each stored epoch is an epoch, with the epoch time relative to the trigger; otherwise the epochs are joined into a continuous signal
- events: changes of the channel `TRIGGER` to a value other than 0 are markers of type `stim` (the value is the code), of the channel `RESPONSE` markers of type `response`
- sensor positions: in mm, in the head coordinates of the landmarks (x towards the right ear, y towards the nose) if `hs_file` is found, otherwise in the coordinates of the device; the geometry of the sensors (`obj.header.recording[:coil_loc]`, m) is in the coordinates of the device (x to the right, y to the front, origin near the center of the head, as in FIFF files), with the device → head transform (`:dev_head_t`)

The sampling rates of these systems are not integers (e.g. 678.17 Hz): the signals are resampled to the nearest integer rate.

# Arguments

- `file_name::String`: name of the signal file or of the folder (if it contains one signal file)
- `config::String=""`: name of the `config` file; `""`: in the folder of the signal
- `head_shape::String=""`: name of the head shape file; `""`: `hs_file` in the folder of the signal, if it exists
- `detect_type::Bool=true`: infer the types of the electrodes and of the other channels from their labels
- `clean_labels::Bool=true`: normalize the labels of the channels (see `import_recording()`)
- `line_frequency::Real=0`: power line frequency in Hz, saved in the header (`obj.header.recording[:line_frequency]`); 0: from `config`

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`import_recording()`
"""
function import_bti(
    file_name::String;
    config::String = "",
    head_shape::String = "",
    detect_type::Bool = true,
    clean_labels::Bool = true,
    line_frequency::Real = 0,
)::NA.NEURO
    # validate
    ispath(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    line_frequency >= 0 || throw(ArgumentError("line_frequency must be ≥ 0."))
    if isdir(file_name)
        f = _bti_files(file_name)
        length(f) == 1 || throw(
            ArgumentError(
                isempty(f) ? "$file_name does not contain a BTi / 4D recording." :
                "$file_name contains several signals ($(Base.join(basename.(f), "; "))): use the name of one of them.",
            ),
        )
        file_name = f[1]
    end
    dir = dirname(abspath(file_name))
    isempty(config) && (config = joinpath(dir, "config"))
    isfile(config) || throw(ArgumentError("File $config cannot be loaded."))
    if isempty(head_shape)
        head_shape = joinpath(dir, "hs_file")
        isfile(head_shape) || (head_shape = "")
    elseif !isfile(head_shape)
        throw(ArgumentError("File $head_shape cannot be loaded."))
    end

    h = _bti_header(file_name)
    isnothing(h) && throw(ArgumentError("$file_name is not a BTi / 4D signal file."))
    cfg = _bti_config(config)
    ch = map(h.ch) do c
        i = findfirst(x -> x.no == c.no, cfg.ch)
        isnothing(i) && throw(
            ArgumentError("Channel $(c.label) (number $(c.no)) is not in $config."),
        )
        x = cfg.ch[i]
        return (; x..., label = x.type == 1 || isempty(c.label) ? x.name : c.label,
            cal = h.format <= 2 ? c.scale * x.units_per_bit / x.gain : c.scale * x.gain)
    end
    # MEG sensors by their number (A1, A2, …), then the other channels in the order of the file
    num(c) = something(tryparse(Int64, c.label[2:end]), typemax(Int64))
    ix = sortperm(ch; by = c -> c.type == 1 ? (0, num(c)) : (1, 0))
    data = _bti_read(file_name, h, Float64[c.cal for c in ch], ix)
    ch = ch[ix]
    ch_n = length(ch)

    # epochs of the same length; the time of the trigger is the start of the fixed event
    fs = 1 / h.period
    is_ep = size(data, 3) > 1
    epochs =
        is_ep ?
        (
            t0 = -h.trigger,
            condition = fill("", size(data, 3)),
            extra = Pair{Symbol, Any}[],
            averaged = false,
        ) : nothing

    # types and units
    ch_type = map(ch) do c
        c.type == 1 && return "meg"
        c.type == 3 && return "meg_ref"
        c.type == 5 && return "mrk"
        t = detect_type ? _set_channel_types([c.label], "other")[1] : "other"
        return t in ("eog", "ecg", "emg") ? t : c.type == 2 ? "eeg" : "other"
    end
    units = [
        t in ("meg", "meg_ref") ? "T" : t == "mrk" ? "" : "V" for
        (t, c) in zip(ch_type, ch)
    ]

    markers = _egi_markers()
    for i in findall(==("mrk"), ch_type)
        type = ch[i].label == "RESPONSE" ? "response" : "stim"
        for e in _trigger_events(vec(@view data[i, :, :]))
            push!(markers, (type, e.start / fs, e.len / fs, string(e.code), String[]))
        end
    end

    # geometry: the file has the sensors in the coordinates of the head (landmarks of 4D: x to
    # the front, y to the left) → device of the file → device with x to the right, y to the front
    dewar_dev = [0.0 -1 0 0; 1 0 0 0.02; 0 0 1 0.11; 0 0 0 1]
    head_dev = dewar_dev * inv(cfg.dewar_head)
    lm = isempty(head_shape) ? nothing : _bti_landmarks(head_shape)
    head = isnothing(lm) ? nothing : head_frame(lm.nasion, lm.lpa, lm.rpa)
    dev_head = isnothing(head) ? nothing : head * inv(head_dev)
    coil_id = zeros(Int64, ch_n)
    coil_loc = fill(NaN, ch_n, 12)
    for (i, c) in enumerate(ch)
        if ch_type[i] in ("meg", "meg_ref")
            T = c.loc
            coil_loc[i, :] = _meg_loc(head_dev, T[1:3, 4], T[1:3, 1], T[1:3, 2], T[1:3, 3])
            coil_id[i] =
                c.type == 1 ? (c.loops > 1 ? 4002 : 4001) :
                c.loops < 2 ? 4003 : c.name in ("GxxA", "GyyA") ? 4004 : 4005
        elseif c.type == 2
            coil_id[i] = 1
            p = get(cfg.electrodes, c.label, get(cfg.electrodes, c.name, nothing))
            isnothing(p) || isnothing(head) ||
                (coil_loc[i, 1:3] = head[1:3, 1:3] * p .+ head[1:3, 4])
        end
    end

    date, time = _unix_date_time(h.time)
    return _meg_object(;
        file_name = file_name, file_type = "BTi/4D", data = data, fs = fs, kmax = 1,
        clabels = [c.label for c in ch], ch_type = ch_type, units = units,
        coil_id = coil_id, coil_loc = coil_loc, dev_head = dev_head, markers = markers,
        clean_labels = clean_labels,
        line_frequency = line_frequency > 0 ? line_frequency :
                         cfg.line_frequency > 0 ? cfg.line_frequency : 50,
        lowpass = h.lowpass, highpass = h.highpass,
        recording_date = date, recording_time = time,
        notes = ["Site" => cfg.site], epochs = epochs,
    )
end

# signal files of a folder with a BTi / 4D recording
function _bti_files(dir::String)::Vector{String}
    isfile(joinpath(dir, "config")) || return String[]
    return [f for f in readdir(dir; join = true) if isfile(f) && _is_bti(f)]
end

# signal file: a valid header at the end of the file and `config` in the same folder
function _is_bti(file_name::String)::Bool
    basename(file_name) != "config" || return false
    isfile(joinpath(dirname(abspath(file_name)), "config")) || return false
    return !isnothing(_bti_header(file_name))
end

# skip to the next multiple of 8 bytes
_bti_align(io::IO) = skip(io, mod(-position(io), 8))

# header of the signal file (`nothing`: not a signal file)
function _bti_header(
    file_name::String,
)::Union{
    Nothing,
    @NamedTuple{
        format::Int64,
        pts::Vector{Int64},
        period::Float64,
        ch::Vector{
            @NamedTuple{
                label::String,
                no::Int64,
                scale::Float64,
                unit::String,
                index::Int64,
            },
        },
        trigger::Float64,
        time::Int64,
        highpass::Float64,
        lowpass::Float64,
    },
}
    size = filesize(file_name)
    size > 128 || return nothing
    return open(file_name) do io
        seek(io, size - 8)
        p = _be_read(io, Int64)
        # (positions above 2 GB may be stored in 31 bits)
        q = p & 0x7fffffff
        size - q <= 0x7fffffff && (p = q)
        p += mod(-p, 8)
        # (header of 104 bytes)
        0 < p <= size - 104 || return nothing
        seek(io, p + 8)
        format = Int64(_be_read(io, Int16))
        skip(io, 2)
        ep_n = Int64(_be_read(io, Int32))
        skip(io, 4)
        ev_n = Int64(_be_read(io, Int32))
        skip(io, 4)
        period = Float64(_be_read(io, Float32))
        skip(io, 16)
        proc_n = Int64(_be_read(io, Int32))
        ch_n = Int64(_be_read(io, Int16))
        (
            format in 1:4 && ep_n > 0 && ch_n > 0 && ev_n >= 0 && proc_n >= 0 &&
            0 < period < 10 &&
            p + 56 * ep_n + 104 * ch_n < size
        ) || return nothing
        skip(io, 38)
        _bti_align(io)
        pts = map(1:ep_n) do _
            n = Int64(_be_read(io, Int32))
            skip(io, 52)
            return n
        end
        w = (2, 4, 4, 8)[format]
        (all(>(0), pts) && sum(pts) * ch_n * w <= p) || return nothing
        ch = map(1:ch_n) do _
            label = _text_read(io, 16)
            no = Int64(_be_read(io, Int16))
            skip(io, 2)
            scale = Float64(_be_read(io, Float32))
            unit = _text_read(io, 16)
            skip(io, 24)
            index = Int64(_be_read(io, Int32))
            skip(io, 36)
            return (label = label, no = no, scale = scale, unit = unit, index = index)
        end
        # (the signals are stored in the order of the indices)
        sort!([c.index for c in ch]) == 0:(ch_n - 1) || return nothing
        ch = ch[sortperm([c.index for c in ch])]
        trigger = 0.0
        for _ = 1:ev_n
            l = _text_read(io, 16)
            t = Float64(_be_read(io, Float32))
            skip(io, 8)
            fixed = _be_read(io, Int16)
            skip(io, 36)
            _bti_align(io)
            fixed != 0 && l == "Trigger" && (trigger = t)
        end
        time, hp, lp = _bti_processes(io, proc_n, size - 8)
        return (format = format, pts = pts, period = period, ch = ch, trigger = trigger,
            time = time,
            highpass = hp, lowpass = lp)
    end
end

# processing history: time of the first process and the filters
function _bti_processes(io::IO, n::Int64, stop::Int64)::Tuple{Int64, Float64, Float64}
    time = 0
    hp = lp = 0.0
    for k = 1:n
        position(io) + 360 <= stop || break
        skip(io, 4)
        type = _text_read(io, 20)
        skip(io, 36)
        t = _be_read(io, Int32)
        k == 1 && (time = Int64(t))
        skip(io, 256)
        steps = _be_read(io, Int32)
        skip(io, 32)
        _bti_align(io)
        for _ = 1:steps
            position(io) + 32 <= stop || break
            skip(io, 4)
            s = _text_read(io, 20)
            skip(io, 4)
            if s == "BTi_defaults"
                skip(io, 4 + 4 + 8 + 4 + 2 + 2 + 32)
            elseif s in ("b_filt_hp", "b_filt_lp", "b_filt_notch")
                f = Float64(_be_read(io, Float32))
                skip(io, 32)
                occursin("filt", type) && s == "b_filt_hp" && (hp = f)
                occursin("filt", type) && s == "b_filt_lp" && (lp = f)
            elseif s in ("b_filt_b_pass", "b_filt_b_reject")
                hi, lo = Float64.(_be_read(io, Float32, 2))
                occursin("filt", type) && s == "b_filt_b_pass" &&
                    ((hp, lp) = (min(hi, lo), max(hi, lo)))
            else
                m = _be_read(io, Int32)
                skip(io, 32 + max(0, m))
            end
            _bti_align(io)
        end
    end
    return time, hp, lp
end

# signal: channels (in the order `order`) × samples × epochs, multiplied by `cal`; epochs of
# different lengths are joined
function _bti_read(
    file_name::String,
    h::NamedTuple,
    cal::Vector{Float64},
    order::Vector{Int64},
)::Array{Float64, 3}
    T = (Int16, Int32, Float32, Float64)[h.format]
    ch_n = length(cal)
    same = allequal(h.pts)
    n, ep_n = same ? (h.pts[1], length(h.pts)) : (sum(h.pts), 1)
    same || _info("The epochs have different lengths: imported as a continuous signal")
    x = Array{T}(undef, ch_n, n, ep_n)
    open(io -> read!(io, x), file_name)
    data = Array{Float64}(undef, ch_n, n, ep_n)
    _scale_samples!(data, x, ntoh, cal[order]; rows = order)
    return data
end

# config: site, line frequency, transform dewar → head coordinates of 4D, positions of the
# electrodes and the channels
function _bti_config(
    file_name::String,
)::@NamedTuple{
    site::String,
    line_frequency::Int64,
    dewar_head::Matrix{Float64},
    electrodes::Dict{String, Vector{Float64}},
    ch::Vector{
        @NamedTuple{
            name::String,
            no::Int64,
            type::Int64,
            gain::Float64,
            units_per_bit::Float64,
            loc::Matrix{Float64},
            loops::Int64,
        },
    },
}
    io = IOBuffer(read(file_name))
    try
        skip(io, 2)
        site = _text_read(io, 32)
        skip(io, 16 + 2 + 4)
        line = Int64(_be_read(io, Int16))
        ch_n = Int64(_be_read(io, Int16))
        skip(io, 8)
        sens_n, blk_n = Int64.(_be_read(io, Int16, 2))
        skip(io, 4 + 4 + 32)
        T = [_bti_transform(io) for _ = 1:sens_n]
        dewar_head =
            isempty(T) || any(isnan, T[1]) ? Matrix{Float64}(LinearAlgebra.I, 4, 4) : T[1]
        electrodes = Dict{String, Vector{Float64}}()
        for _ = 1:blk_n
            skip(io, 4)
            kind = _text_read(io, 20)
            skip(io, 4 + 32 + 4)
            size = Int64(_be_read(io, UInt32))
            skip(io, 32)
            _bti_align(io)
            stop = position(io) + size
            if kind == "b_eeg_elec_locs"
                while position(io) + 40 <= stop
                    l = _text_read(io, 16)
                    isempty(l) && break
                    p = _be_read(io, Float64, 3)
                    all(isfinite, p) && any(!iszero, p) && (electrodes[l] = p)
                end
            end
            seek(io, stop)
            _bti_align(io)
        end
        ch = map(1:ch_n) do _
            name = _text_read(io, 16)
            no = Int64(_be_read(io, Int16))
            type = Int64(_be_read(io, UInt16))
            skip(io, 4)
            gain, upb = Float64.(_be_read(io, Float32, 2))
            skip(io, 16 + 8 + 4 + 32)
            _bti_align(io)
            loc = zeros(4, 4)
            loops = 0
            # (header of a device: 40 bytes)
            if type in (1, 3)
                skip(io, 40 + 4 + 4)
                loc = _bti_transform(io)
                skip(io, 2)
                loops = Int64(_be_read(io, Int16))
                skip(io, 4 + 32 + loops * 104)
            elseif type == 2
                skip(io, 40 + 4 + 4 + 128 + 32)
            elseif type in (4, 6, 7)
                skip(io, 40 + 4 + 32)
            elseif type == 5
                skip(io, 40 + 4 + 2 + 32)
            elseif type == 8
                skip(io, 40 + 32)
            else
                throw(ArgumentError("$file_name: unknown type of the channel $name ($type)."))
            end
            _bti_align(io)
            return (
                name = name,
                no = no,
                type = type,
                gain = gain,
                units_per_bit = upb,
                loc = loc,
                loops = loops,
            )
        end
        return (
            site = site,
            line_frequency = line,
            dewar_head = dewar_head,
            electrodes = electrodes,
            ch = ch,
        )
    catch e
        e isa EOFError ?
        throw(
            ArgumentError(
                "$file_name is not a config file of a BTi / 4D recording, or it is truncated.",
            ),
        ) : rethrow()
    end
end

# 4 × 4 transform (stored by rows; the last row are the scales of the axes)
function _bti_transform(io::IO)::Matrix{Float64}
    T = permutedims(reshape(_be_read(io, Float64, 16), 4, 4))
    T[1:3, 1:3] .*= T[4, 1:3]
    T[4, :] = [0, 0, 0, 1]
    return T
end

# landmarks of the head shape file (m, head coordinates of 4D)
function _bti_landmarks(
    file_name::String,
)::@NamedTuple{
    lpa::Vector{Float64},
    rpa::Vector{Float64},
    nasion::Vector{Float64},
}
    filesize(file_name) >= 20 + 5 * 24 ||
        throw(ArgumentError("$file_name is not a head shape file."))
    p = open(io -> (seek(io, 16); _be_read(io, Float64, 9)), file_name)
    return (lpa = p[1:3], rpa = p[4:6], nasion = p[7:9])
end
