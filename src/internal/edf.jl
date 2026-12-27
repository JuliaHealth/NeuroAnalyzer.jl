# ------------------------------------------------------------------------------
# shared helpers for record-based formats (EDF/EDF+, BDF/BDF+, Alice 4 EDF, GDF),
# for channel units read from file headers (also used by BrainVision) and for
# converting non-integer sampling rates (NeuroAnalyzer stores integer rates)
# ------------------------------------------------------------------------------

# relative tolerance below which a sampling rate is treated as an integer
# (rates estimated from time stamps, e.g. 256.0016 Hz, are not resampled)
const _RATE_RTOL = 1.0e-4

_is_int_rate(fs::Real)::Bool = abs(fs - round(fs)) <= _RATE_RTOL * fs

# buffers and FFT plans of `_resample_mirror!()`: signals of `n` samples resampled to `m` samples
struct _MirrorResampler{F, B}
    n::Int64
    m::Int64
    x::Vector{Float64}     # signal followed by its mirror image (2n)
    f::Vector{ComplexF64}  # spectrum
    y::Vector{Float64}     # resampled signal and its mirror image (2m)
    fwd::F
    bwd::B
end

function _MirrorResampler(n::Int64, m::Int64)
    x, y = zeros(2 * n), zeros(2 * m)
    f = zeros(ComplexF64, max(n, m) + 1)
    fwd = FFTW.plan_rfft(x; flags = FFTW.ESTIMATE)
    bwd = FFTW.plan_brfft(@view(f[1:(m + 1)]), 2 * m; flags = FFTW.ESTIMATE)
    return _MirrorResampler(n, m, x, f, y, fwd, bwd)
end

"""
    _resample_mirror!(r, x)

Fourier-resample `x` to `r.m` samples (see [`_resample_mirror`](@ref)); returns a view of a buffer of `r` (valid until the next call).
"""
function _resample_mirror!(r::_MirrorResampler, x::AbstractVector{<:Real})
    n, m = r.n, r.m
    length(x) == n || throw(DimensionMismatch("x must have $n samples."))
    @inbounds for (i, k) in enumerate(eachindex(x))
        v = Float64(x[k])
        r.x[i] = v
        r.x[2 * n + 1 - i] = v
    end
    LinearAlgebra.mul!(@view(r.f[1:(n + 1)]), r.fwd, r.x)
    # both signals have an even length: the Nyquist component of the shorter one stands for its
    # positive and negative frequency
    if m > n
        r.f[n + 1] *= 0.5
        r.f[(n + 2):(m + 1)] .= 0
    elseif m < n
        r.f[m + 1] *= 2
    end
    LinearAlgebra.mul!(r.y, r.bwd, @view(r.f[1:(m + 1)]))
    y = @view r.y[1:m]
    y .= y .* (1 / (2 * m)) .* (m / n)
    return y
end

"""
    _resample_mirror(x, m)

Fourier-resample `x` to `m` samples. The signal is mirrored before the FFT, so that its periodic extension has no jump between the last and the first sample (which would ring at both edges). Upsampling by an integer factor keeps the original samples.
"""
function _resample_mirror(x::AbstractVector{<:Real}, m::Int64)::Vector{Float64}
    n = length(x)
    n == m && return Float64.(x)
    n == 1 && return fill(Float64(x[1]), m)
    return Vector{Float64}(_resample_mirror!(_MirrorResampler(n, m), x))
end

"""
    _resample_nearest!(y, x)

Resample `x` to the length of `y` by taking the nearest original sample (see [`_resample_nearest`](@ref)).
"""
function _resample_nearest!(y::AbstractVector{Float64}, x::AbstractVector{<:Real})::Nothing
    n, m = length(x), length(y)
    # sample-and-hold (floor, in integer arithmetic): new sample j takes the last original sample at or
    # before its time, so a trigger onset stays at its original time (rounding would move it up to
    # half an original sample earlier)
    for j = 1:m
        y[j] = x[clamp((j - 1) * n ÷ m + 1, 1, n)]
    end
    return nothing
end

"""
    _resample_nearest(x, m)

Resample `x` to `m` samples by taking the nearest original sample (for trigger / marker channels, whose codes must not be interpolated).
"""
function _resample_nearest(x::AbstractVector{<:Real}, m::Int64)::Vector{Float64}
    y = Vector{Float64}(undef, m)
    _resample_nearest!(y, x)
    return y
end

"""
    _resample_signals!(signal!, out, jobs, len; nearest)

Resample signals in parallel: for each job `(ch, ep)`, `signal!(x, ch, ep)` fills the vector `x` with the `len(ch)` samples of the signal, which are resampled to the length of `out[ch, :, ep]`. Channels in `nearest` are resampled by nearest sample.
"""
function _resample_signals!(
    signal!::F,
    out::Array{Float64, 3},
    jobs::Vector{Tuple{Int64, Int64}},
    len::G;
    nearest::Vector{Int64} = Int64[],
)::Nothing where {F, G}
    isempty(jobs) && return nothing
    m = size(out, 2)
    # the buffers of a task take up to 8 signals: long signals are resampled by a few tasks
    bytes = 8 * sizeof(Float64) * max(m, maximum(len(ch) for (ch, _) in jobs))
    n_tasks =
        clamp(max(sizeof(out) ÷ 2, 2^28) ÷ bytes, 1, min(Threads.nthreads(), length(jobs)))
    next = Threads.Atomic{Int64}(1)
    @sync for _ = 1:n_tasks
        Threads.@spawn begin
            r = nothing
            x = Float64[]
            while (k = Threads.atomic_add!(next, 1)) <= length(jobs)
                ch, ep = jobs[k]
                n = len(ch)
                resize!(x, n)
                signal!(x, ch, ep)
                y = @view out[ch, :, ep]
                if ch in nearest
                    _resample_nearest!(y, x)
                elseif n == 1
                    y .= x[1]
                else
                    (isnothing(r) || r.n != n) && (r = _MirrorResampler(n, m))
                    copyto!(y, _resample_mirror!(r, x))
                end
            end
        end
    end
    return nothing
end

"""
    _integer_rate(data, fs; <keyword arguments>)

Convert data sampled at `fs` Hz to an integer sampling rate.

- `fs` within 0.01% of an integer: data unchanged, rate rounded
- otherwise, if `k × fs` is an integer for some `k ≤ kmax` (e.g. 12.5 Hz × 2 = 25 Hz): exact upsampling by the smallest such `k`; the original samples are kept
- otherwise: resampling to the nearest integer rate (approximate)

Signals are Fourier-resampled (see [`_resample_mirror`](@ref)); channels in `nearest` (trigger / marker channels) are resampled by nearest sample.

# Arguments

- `data::AbstractArray{<:Real, 3}`: channels × samples × epochs
- `fs::Real`: sampling rate in Hz; must be > 0
- `kmax::Int64=16`: largest upsampling factor tried for exact upsampling
- `nearest::Vector{Int64}=Int64[]`: channels resampled by nearest sample

# Returns

- `Array{Float64, 3}`: data at the integer rate
- `Int64`: integer sampling rate
"""
function _integer_rate(
    data::AbstractArray{<:Real, 3},
    fs::Real;
    kmax::Int64 = 16,
    nearest::Vector{Int64} = Int64[],
)::Tuple{Array{Float64, 3}, Int64}
    fs > 0 || throw(ArgumentError("Sampling rate must be > 0."))
    # (`data` are not copied)
    _is_int_rate(fs) && return convert(Array{Float64, 3}, data), round(Int64, fs)

    n = size(data, 2)
    ks = 2:kmax
    k_idx = findfirst(k -> _is_int_rate(k * fs), ks)
    if !isnothing(k_idx)
        k = ks[k_idx]
        new_fs = round(Int64, k * fs)
        m = n * k
        _info(
            "Sampling rate $fs Hz is not an integer: data upsampled ×$k to $new_fs Hz (exact)",
        )
    else
        new_fs = max(1, round(Int64, fs))
        m = round(Int64, n * new_fs / fs)
        _warn(
            "Sampling rate $fs Hz is not an integer: data resampled to $new_fs Hz (approximate).",
        )
    end

    out = zeros(size(data, 1), m, size(data, 3))
    if m == n
        out .= data
    else
        jobs = [(ch, ep) for ep in axes(data, 3) for ch in axes(data, 1)]
        _resample_signals!(out, jobs, _ -> n; nearest = nearest) do x, ch, ep
            return copyto!(x, @view(data[ch, :, ep]))
        end
    end

    return out, new_fs
end

"""
    _normalize_unit(u)

Normalise a physical unit string read from a file header (e.g. `"uV"`, `"µV"` → `"μV"`).
"""
function _normalize_unit(u::AbstractString)::String
    s = strip(replace(u, '\0' => ""))
    l = lowercase(s)
    l in ("uv", "µv", "μv") && return "μV"
    l == "mv" && return "mV"
    l == "nv" && return "nV"
    l == "v" && return "V"
    return String(s)
end

"""
    _resolve_units(units, ch_type)

Resolve channel units from the units stored in a file header.

- channels whose NeuroAnalyzer unit is μV (EEG, EOG, EMG, …) stored in V, mV or nV are converted to μV
- empty units fall back to the default unit of the channel type; marker channels are unitless
- any other unit is kept as stored in the file (e.g. an ECG channel recorded in μV stays in μV)

# Returns

- `Vector{String}`: channel units
- `Vector{Float64}`: factor by which the data of each channel must be multiplied
"""
function _resolve_units(
    units::AbstractVector{<:AbstractString},
    ch_type::AbstractVector{<:AbstractString},
)::Tuple{Vector{String}, Vector{Float64}}
    length(units) == length(ch_type) ||
        throw(ArgumentError("units and ch_type must have the same length."))
    to_uv = Dict("V" => 1.0e6, "mV" => 1.0e3, "μV" => 1.0, "nV" => 1.0e-3)
    u_out = Vector{String}(undef, length(units))
    scale = ones(length(units))
    for idx in eachindex(units)
        def = _ch_units(ch_type[idx])
        u = _normalize_unit(units[idx])
        if ch_type[idx] == "mrk" || isempty(u)
            u_out[idx] = def
        elseif def == "μV" && haskey(to_uv, u)
            scale[idx] = to_uv[u]
            u_out[idx] = "μV"
        else
            u_out[idx] = u
        end
    end
    return u_out, scale
end

"""
    _phys_scale!(x, dmin, dmax, pmin, pmax)

Convert digital values to physical values in place: `(x - dmin) × gain + pmin`, with `gain = (pmax - pmin) / (dmax - dmin)`.

# Returns

- `Float64`: gain
"""
function _phys_scale!(
    x::AbstractVector{Float64},
    dmin::Real,
    dmax::Real,
    pmin::Real,
    pmax::Real,
)::Float64
    # a degenerate digital range cannot be scaled; keep the raw values
    dmax == dmin && return 1.0
    gain = (pmax - pmin) / (dmax - dmin)
    @. x = (x - dmin) * gain + pmin
    return gain
end

"""
    _record_count(data_records, available_bytes, record_bytes, file_name)

Number of complete data records to read. A negative header value (unknown, e.g. Alice 4 or a recording that was not closed properly) is replaced by the number of records present in the file; a header value larger than that (truncated file) is reduced with a warning.
"""
function _record_count(
    data_records::Integer,
    available_bytes::Integer,
    record_bytes::Integer,
    file_name::String,
)::Int64
    record_bytes > 0 || throw(ArgumentError("$file_name: data record size is 0."))
    n_avail = available_bytes ÷ record_bytes
    data_records < 0 && return n_avail
    if data_records > n_avail
        _warn(
            "$file_name is truncated: header declares $data_records data records, $n_avail found.",
        )
        return n_avail
    end
    return data_records
end

# 24-bit little-endian two's-complement → signed integer
@inline _int24(b0::UInt8, b1::UInt8, b2::UInt8)::Int32 =
    reinterpret(Int32, (UInt32(b0) << 8) | (UInt32(b1) << 16) | (UInt32(b2) << 24)) >> 8

# types of the samples of record-based files without a Julia type: 24-bit integers (BDF) and
# their lower 16 bits (trigger inputs of the BDF Status channel; bits 16-23: status flags)
struct _Int24 end
struct _Trigger24 end

_sample_size(::Type{T}) where {T <: Real} = sizeof(T)
_sample_size(::Type{_Int24}) = 3
_sample_size(::Type{_Trigger24}) = 3

# little-endian sample at the byte position `o` (from 1); the caller checks the bounds
Base.@propagate_inbounds _raw_sample(b::Vector{UInt8}, o::Int64, ::Type{_Int24})::Float64 =
    Float64(_int24(b[o], b[o + 1], b[o + 2]))
Base.@propagate_inbounds _raw_sample(
    b::Vector{UInt8},
    o::Int64,
    ::Type{_Trigger24},
)::Float64 =
    Float64(UInt16(b[o]) | (UInt16(b[o + 1]) << 8))
@inline function _raw_sample(
    b::Vector{UInt8},
    o::Int64,
    ::Type{T},
)::Float64 where {T <: Real}
    @boundscheck checkbounds(b, o:(o + sizeof(T) - 1))
    return GC.@preserve b Float64(ltoh(unsafe_load(Ptr{T}(pointer(b, o)))))
end

# calibration of a channel: physical value = ((digital value - offset) × gain + base) × scale
const _Calibration =
    @NamedTuple{offset::Float64, gain::Float64, base::Float64, scale::Float64}

const _NO_CALIBRATION = (offset = 0.0, gain = 1.0, base = 0.0, scale = 1.0)

"""
    _calibration(dmin, dmax, pmin, pmax, scale)

Calibration of a channel from its digital and physical range (see [`_phys_scale!`](@ref)) and the factor `scale` converting the unit of the file. A degenerate digital range cannot be scaled: raw values, multiplied by `scale`.
"""
function _calibration(
    dmin::Real, dmax::Real, pmin::Real, pmax::Real, scale::Real = 1.0,
)::_Calibration
    dmax == dmin && return (; _NO_CALIBRATION..., scale = Float64(scale))
    return (
        offset = Float64(dmin), gain = Float64((pmax - pmin) / (dmax - dmin)),
        base = Float64(pmin), scale = Float64(scale),
    )
end

# samples of one channel of the records `recs` → row `row` of `dst`; `first_rec`: record of its
# first column, `at`: position of the channel in a record of `rec_bytes` bytes
function _decode_records!(
    dst::AbstractMatrix{Float64},
    row::Int64,
    raw::Vector{UInt8},
    ::Type{T},
    recs::UnitRange{Int64},
    rec_bytes::Int64,
    at::Int64,
    n::Int64,
    cal::_Calibration,
)::Nothing where {T}
    sz = _sample_size(T)
    (isempty(recs) || n == 0) && return nothing
    checkbounds(
        raw,
        (first(recs) * rec_bytes + at + 1):(last(recs) * rec_bytes + at + n * sz),
    )
    checkbounds(dst, row, (first(recs) * n + 1):((last(recs) + 1) * n))
    @inbounds for rec in recs
        o = rec * rec_bytes + at + 1
        for i = 1:n
            x = _raw_sample(raw, o + (i - 1) * sz, T)
            dst[row, rec * n + i] = ((x - cal.offset) * cal.gain + cal.base) * cal.scale
        end
    end
    return nothing
end

"""
    _read_records(raw, spr, n_rec, types; <keyword arguments>)

Decode the data block of a record-based file (EDF, BDF, GDF) into a `(channels × samples × 1)` array of physical values. Each data record holds, for every channel in turn, `spr[ch]` little-endian samples of the type `types[ch]`.

Channels with fewer samples than the longest one are upsampled to its length: Fourier resampling of the whole channel (see [`_resample_mirror`](@ref)), channels in `nearest` (e.g. trigger channels) by nearest sample.

# Arguments

- `raw::Vector{UInt8}`: data block (`n_rec` complete records)
- `spr::Vector{Int64}`: samples per data record for each channel
- `n_rec::Int64`: number of data records
- `types::Vector{DataType}`: type of the samples of each channel (`_Int24`: 24-bit integers, `_Trigger24`: their lower 16 bits)
- `chs::Vector{Int64}=collect(eachindex(spr))`: channels to decode, e.g. without the annotation channels
- `cal::Vector{_Calibration}=fill(_NO_CALIBRATION, length(spr))`: calibration of each channel
- `nearest::Vector{Int64}=Int64[]`: channels resampled by nearest sample

# Returns

- `Array{Float64, 3}`: signals of the channels `chs`
- `Bool`: `true` if any channel was resampled
"""
function _read_records(
    raw::Vector{UInt8},
    spr::Vector{Int64},
    n_rec::Int64,
    types::Vector{DataType};
    chs::Vector{Int64} = collect(eachindex(spr)),
    cal::Vector{_Calibration} = fill(_NO_CALIBRATION, length(spr)),
    nearest::Vector{Int64} = Int64[],
)::Tuple{Array{Float64, 3}, Bool}
    isempty(chs) && throw(ArgumentError("No signal channels found."))
    # position of each channel in a record
    sz = spr .* _sample_size.(types)
    at = cumsum(sz) .- sz
    rec_bytes = sum(sz)
    length(raw) >= n_rec * rec_bytes || throw(
        ArgumentError(
            "The data block has $(length(raw)) bytes, $(n_rec * rec_bytes) expected ($n_rec records).",
        ),
    )

    n = maximum(spr[chs])
    data = zeros(length(chs), n * n_rec, 1)
    out = @view data[:, :, 1]
    # channels stored at the highest rate: blocks of records that fit in the CPU cache
    full = [(row, ch) for (row, ch) in enumerate(chs) if spr[ch] == n]
    len = max(1, 1024 ÷ max(n, 1))
    Threads.@threads for first_rec = 0:len:(n_rec - 1)
        recs = first_rec:min(first_rec + len - 1, n_rec - 1)
        for (row, ch) in full
            _decode_records!(out, row, raw, types[ch], recs, rec_bytes, at[ch], n, cal[ch])
        end
    end
    # other channels
    jobs = [(row, 1) for (row, ch) in enumerate(chs) if spr[ch] != n && spr[ch] * n_rec > 0]
    _resample_signals!(
        data, jobs, row -> spr[chs[row]] * n_rec; nearest = findall(in(nearest), chs),
    ) do x, row, _
        ch = chs[row]
        return _decode_records!(
            reshape(x, 1, :), 1, raw, types[ch], 0:(n_rec - 1), rec_bytes, at[ch], spr[ch],
            cal[ch],
        )
    end
    return data, length(full) < length(chs)
end

"""
    _scale_samples!(data, x, swap, gain; <keyword arguments>)

Convert multiplexed samples of a binary file (`x`: channels × samples) to `Float64` values: `data[ch, s] = (swap(x[rows[ch], s]) - offset[ch]) × gain[ch]`.

# Arguments

- `data::AbstractArray{Float64}`: channels × samples (× epochs)
- `x::AbstractArray{<:Real}`: samples as stored in the file, in the order of `data`
- `swap::Function`: byte order of the file: `ltoh` (little-endian) or `ntoh` (big-endian)
- `gain::Vector{Float64}`: gain of each channel
- `offset::Vector{Float64}=zeros(length(gain))`: value subtracted from the samples of each channel
- `rows::AbstractVector{Int64}=1:length(gain)`: row of each channel in `x`
"""
function _scale_samples!(
    data::AbstractArray{Float64},
    x::AbstractArray{T},
    swap::F,
    gain::Vector{Float64};
    offset::Vector{Float64} = zeros(length(gain)),
    rows::R = 1:length(gain),
)::Nothing where {T <: Real, F, R <: AbstractVector{Int64}}
    ch_n, ch_x = length(gain), size(x, 1)
    n = ch_n == 0 ? 0 : length(data) ÷ ch_n
    (size(data, 1) == ch_n == length(offset) == length(rows) && length(x) == ch_x * n) ||
        throw(DimensionMismatch("The sizes of the signal and of the samples do not match."))
    all(in(1:ch_x), rows) || throw(ArgumentError("rows must be in [1, $ch_x]."))
    Threads.@threads for s = 1:n
        o, o_x = (s - 1) * ch_n, (s - 1) * ch_x
        @inbounds @simd for ch = 1:ch_n
            data[o + ch] = (Float64(swap(x[o_x + rows[ch]])) - offset[ch]) * gain[ch]
        end
    end
    return nothing
end

"""
    _transpose_samples!(data, x, swap, gain)

As `_scale_samples!()`, for samples stored channel after channel (`x`: samples × channels, `data`: channels × samples).
"""
function _transpose_samples!(
    data::AbstractMatrix{Float64},
    x::AbstractMatrix{T},
    swap::F,
    gain::Vector{Float64},
)::Nothing where {T <: Real, F}
    n, ch_n = size(x, 1), length(gain)
    (size(data) == (ch_n, n) && size(x, 2) >= ch_n) ||
        throw(DimensionMismatch("The sizes of the signal and of the samples do not match."))
    # blocks of samples that fit in the CPU cache
    Threads.@threads for s0 = 1:64:n
        for ch = 1:ch_n
            g = gain[ch]
            @inbounds for s = s0:min(s0 + 63, n)
                data[ch, s] = Float64(swap(x[s, ch])) * g
            end
        end
    end
    return nothing
end

"""
    _read_annotations(raw, spr, n_rec, bps, chs)

Text of the annotation channels `chs` (TAL) of a record-based file with samples of `bps` bytes: one string for each record and annotation channel.
"""
function _read_annotations(
    raw::Vector{UInt8},
    spr::Vector{Int64},
    n_rec::Int64,
    bps::Int64,
    chs::Vector{Int64},
)::Vector{String}
    sz = spr .* bps
    at = cumsum(sz) .- sz
    rec_bytes = sum(sz)
    return String[
        _tal_string(
            @view(raw[(rec * rec_bytes + at[ch] + 1):(rec * rec_bytes + at[ch] + sz[ch])]),
        )
        for rec = 0:(n_rec - 1) for ch in chs
    ]
end

# text of an annotation channel: UTF-8 (EDF+ specification); Latin-1 if it is not valid UTF-8
function _tal_string(bytes::AbstractVector{UInt8})::String
    s = String(Vector{UInt8}(bytes))
    return isvalid(s) ? s : String(Char.(bytes))
end

"""
    _edf_record_starts(annotations, n_rec)

Start times of the `n_rec` data records of an EDF+/BDF+ file, in s from the start time of the header, from their time-keeping annotations (the first annotation of the first annotation channel of each record: an onset without a text). `annotations`: the text of each record and annotation channel (`_read_annotations()`).

# Returns

- `Vector{Float64}`: start times, empty if the time-keeping annotation of any record is missing
"""
function _edf_record_starts(annotations::Vector{String}, n_rec::Int64)::Vector{Float64}
    (n_rec > 0 && !isempty(annotations) && length(annotations) % n_rec == 0) ||
        return Float64[]
    starts = zeros(n_rec)
    for (k, a) in enumerate(annotations[1:(length(annotations) ÷ n_rec):end])
        m = match(r"^\s*([+-]\d+(?:\.\d*)?)\x14(?:\x14|\0|$)", a)
        isnothing(m) && return Float64[]
        starts[k] = parse(Float64, m[1])
    end
    return starts
end

"""
    _edf_markers(annotations, n_rec, dur, fs, interrupted)

Markers of an EDF+/BDF+ file with `n_rec` data records of `dur` s, sampled at `fs` Hz. The onsets of the file are relative to the start time of the header, which has no fractions of a second: the start of the first record is subtracted. In an interrupted file (EDF+D, BDF+D) the records are imported one after another: the markers are moved to their samples and each gap between records gets a marker of type `"boundary"` (value: `gap: <duration> s`).
"""
function _edf_markers(
    annotations::Vector{String},
    n_rec::Int64,
    dur::Float64,
    fs::Real,
    interrupted::Bool,
)::DataFrame
    markers = _a2df(annotations)
    starts = _edf_record_starts(annotations, n_rec)
    if isempty(starts)
        interrupted && _warn(
            "The time of the data records is missing; the gaps of the recording are unknown.",
        )
        return markers
    end
    if !interrupted
        markers[!, :start] .-= starts[1]
        return markers
    end

    # time of the file → time of the joined records (times in a gap → the end of the record)
    function joined(t)
        k = clamp(searchsortedlast(starts, t), 1, n_rec)
        return (k - 1) * dur + min(t - starts[k], dur)
    end
    if issorted(starts)
        for m in eachrow(markers)
            t1 = joined(m.start)
            m.length = max(0.0, joined(m.start + m.length) - t1)
            m.start = t1
        end
    else
        _warn(
            "The data records are not in the order of time; the markers may be misplaced.",
        )
        markers[!, :start] .-= starts[1]
    end
    gaps = diff(starts) .- dur
    idx = findall(g -> abs(g) > 0.5 / fs, gaps)
    if !isempty(idx)
        _info("Interrupted recording: $(length(idx)) gap(s), marked with boundary markers")
        append!(
            markers,
            _boundary_markers(
                idx .* dur,
                ["gap: $(round(gaps[k]; digits = 6)) s" for k in idx],
            ),
        )
        sort!(markers, :start)
    end
    return markers
end

"""
    _merge_channels(sig, skip)

Assemble per-channel sample vectors into a `(channels × samples × 1)` array. Channels in `skip` (e.g. annotation channels) are left as zeros; signal channels with fewer samples than the longest one are upsampled to its length (Fourier resampling of the whole channel, see [`_resample_mirror`](@ref); channels in `nearest`, e.g. trigger channels, by nearest sample).

# Returns

- `Array{Float64, 3}`: data
- `Bool`: `true` if any channel was resampled
"""
function _merge_channels(
    sig::Vector{Vector{Float64}},
    skip::Vector{Int64} = Int64[];
    nearest::Vector{Int64} = Int64[],
)::Tuple{Array{Float64, 3}, Bool}
    chs = setdiff(eachindex(sig), skip)
    isempty(chs) && throw(ArgumentError("No signal channels found."))
    n = maximum(length(sig[ch]) for ch in chs)
    d = zeros(length(sig), n, 1)
    jobs = Tuple{Int64, Int64}[]
    for ch in chs
        length(sig[ch]) == n ? (d[ch, :, 1] = sig[ch]) : push!(jobs, (ch, 1))
    end
    _resample_signals!(d, jobs, ch -> length(sig[ch]); nearest = nearest) do x, ch, _
        return copyto!(x, sig[ch])
    end
    return d, !isempty(jobs)
end

"""
    _scale_channels!(data, g)
    _scale_channels!(data, g1, g2)

Multiply the channels of `data` (channels × samples × epochs) by their gains `g` (or by `g1`, then by `g2`), in place.
"""
function _scale_channels!(
    data::Array{Float64, 3},
    g1::Vector{Float64},
    g2::Vector{Float64} = ones(length(g1)),
)::Nothing
    ch_n = size(data, 1)
    length(g1) == length(g2) == ch_n ||
        throw(DimensionMismatch("One gain for each channel expected."))
    x = reshape(data, ch_n, :)
    Threads.@threads for j in axes(x, 2)
        @inbounds @simd for i = 1:ch_n
            x[i, j] = (x[i, j] * g1[i]) * g2[i]
        end
    end
    return nothing
end
