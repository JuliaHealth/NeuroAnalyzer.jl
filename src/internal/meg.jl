# ------------------------------------------------------------------------------
# importers of MEG recordings (CTF, KIT, BTi/4D, FIL OPM, ARTEMIS123): coil classes, geometry
# of the sensors, trigger channels and the NEURO object
# ------------------------------------------------------------------------------

# classes of the MEG coils (names of `fiff_coil_type`)
const _MEG_PLANAR = (
    "nm_122", "vv_planar_w", "vv_planar_t1", "vv_planar_t2", "vv_planar_t3",
    "vv_planar_t4",
)
const _MEG_AXIAL = (
    "axial_grad_5cm", "ctf_grad", "magnes_grad", "kit_grad", "baby_grad",
    "artemis123_grad",
    "kriss_grad", "compumedics_adult_grad", "compumedics_pediatric_grad",
)
const _MEG_MAG = (
    "point_magnetometer", "nm_24", "vv_mag_w", "vv_mag_t1", "vv_mag_t2", "vv_mag_t3",
    "vv_mag_t4", "magnes_mag", "baby_mag", "quspin_zfopm_mag", "quspin_zfopm_mag2",
    "fieldline_opm_mag_gen1", "kernel_opm_mag_gen1",
)

# class of a MEG coil from its FIFF name: planar ("pgrad") or axial ("agrad") gradiometer,
# magnetometer ("mag"); "": not known
_meg_coil_class(name::String)::String =
    name in _MEG_PLANAR ? "pgrad" :
    name in _MEG_AXIAL ? "agrad" : name in _MEG_MAG ? "mag" : ""

# two unit vectors orthogonal to the normal `ez` of a coil and to each other (their direction in
# the plane of the coil is arbitrary)
function _meg_plane(ez::AbstractVector{<:Real})::Tuple{Vector{Float64}, Vector{Float64}}
    n = LinearAlgebra.norm(ez)
    n > 0 || throw(ArgumentError("The normal of a coil must not be zero."))
    ex = zeros(3)
    if abs(n - abs(ez[3])) < 1.0e-5
        ex[1] = 1
    elseif ez[2] < ez[3]
        ex[ez[1] < ez[2] ? 1 : 2] = 1
    else
        ex[ez[1] < ez[3] ? 1 : 3] = 1
    end
    ez = ez ./ n
    ex = LinearAlgebra.normalize(ex .- LinearAlgebra.dot(ez, ex) .* ez)
    return ex, LinearAlgebra.cross(ez, ex)
end

# row of the `coil_loc` table (position, m, and the axes of the coil) transformed with the 4×4
# matrix `T`
function _meg_loc(
    T::AbstractMatrix{<:Real},
    r::AbstractVector{<:Real},
    ex::AbstractVector{<:Real},
    ey::AbstractVector{<:Real},
    ez::AbstractVector{<:Real},
)::Vector{Float64}
    R = T[1:3, 1:3]
    return [R * r .+ T[1:3, 4]; R * ex; R * ey; R * ez]
end

# binary files: a value, a vector of values, a text field of `n` bytes (up to the first NUL;
# UTF-8 or Latin-1)
_be_read(io::IO, ::Type{T}) where {T} = ntoh(read(io, T))
_be_read(io::IO, ::Type{T}, n::Integer) where {T} = T[ntoh(read(io, T)) for _ = 1:n]
_le_read(io::IO, ::Type{T}) where {T} = ltoh(read(io, T))
_le_read(io::IO, ::Type{T}, n::Integer) where {T} = T[ltoh(read(io, T)) for _ = 1:n]
function _text_read(io::IO, n::Integer)::String
    b = read(io, n)
    k = findfirst(iszero, b)
    b = isnothing(k) ? b : b[1:(k - 1)]
    s = String(copy(b))
    return String(strip(isvalid(s) ? s : String(Char.(b))))
end

# events of a trigger channel: start (samples from 0), length (samples) and code of each
# change of the signal to a value other than 0 (a trigger active at the start is an event)
function _trigger_events(
    x::AbstractVector{<:Real},
)::Vector{NamedTuple{(:start, :len, :code), NTuple{3, Int64}}}
    ev = NamedTuple{(:start, :len, :code), NTuple{3, Int64}}[]
    s = 1
    for i = 2:(length(x) + 1)
        i <= length(x) && x[i] == x[s] && continue
        iszero(x[s]) || push!(ev, (start = s - 1, len = i - s, code = round(Int64, x[s])))
        s = i
    end
    return ev
end

# ISO date and time of a time stamp (seconds since 1970, UTC); "" if it is not set
function _unix_date_time(t::Integer)::Tuple{String, String}
    t > 0 || return "", ""
    d = Dates.unix2datetime(t)
    return Dates.format(d, "yyyy-mm-dd"), Dates.format(d, "HH:MM:SS")
end

"""
    _meg_object(; <keyword arguments>)

Create the NEURO object of a MEG recording.

# Arguments

- `file_name::String`, `file_type::String`
- `data::Array{Float64, 3}`: signals in the units `units`
- `fs::Float64`: sampling rate (Hz; converted to an integer rate with the data and the markers)
- `clabels::Vector{String}`: labels of the channels
- `ch_type::Vector{String}`: types of the channels; `"meg"`: `"mag"` or `"grad"`, from the coil
- `units::Vector{String}`: T, T/m (converted to fT, fT/cm), V (converted to μV for electrodes), …
- `coil_id::Vector{Int64}`: FIFF coil types (the order of the software gradiometer is allowed in the upper 16 bits)
- `coil_loc::Matrix{Float64}`: position (m) and axes of the sensors, one row per channel; MEG: device coordinates, electrodes: head coordinates; `NaN`: not known
- `dev_head::Union{Nothing, Matrix{Float64}}=nothing`: device → head transform (m), `nothing`: not known
- `coil_class::Vector{String}=String[]`: `"pgrad"`, `"agrad"` or `"mag"` for the coils without a FIFF type
- `markers::DataFrame`: markers; `:start` and `:length` in seconds of the file (samples / `fs`)
- `epochs::Union{Nothing, NamedTuple}=nothing`: `t0` (time of the first sample, s), `condition` (one per epoch), `extra` (pairs column => values), `averaged`, `nave` (number of averaged epochs; optional)

# Returns

- `NeuroAnalyzer.NEURO`
"""
function _meg_object(;
    file_name::String,
    file_type::String,
    data::Array{Float64, 3},
    fs::Float64,
    kmax::Int64 = 16,
    clabels::Vector{String},
    ch_type::Vector{String},
    units::Vector{String},
    coil_id::Vector{Int64},
    coil_loc::Matrix{Float64},
    coil_class::Vector{String} = String[],
    dev_head::Union{Nothing, Matrix{Float64}} = nothing,
    markers::DataFrame = _egi_markers(),
    bad_channels::Vector{Bool} = zeros(Bool, length(clabels)),
    clean_labels::Bool = true,
    line_frequency::Real = 50,
    lowpass::Real = 0,
    highpass::Real = 0,
    notch::Real = 0,
    recording::String = "",
    recording_date::String = "",
    recording_time::String = "",
    subject_id::String = "",
    notes::Vector{<:Pair} = Pair{String, String}[],
    epochs::Union{Nothing, NamedTuple} = nothing,
)::NA.NEURO
    ch_n, n, _ = size(data)
    clean_labels && (clabels = _clean_labels(clabels))
    ch_type = copy(ch_type)

    # classes of the MEG sensors
    is_meg = ch_type .== "meg"
    coil_type = map(1:ch_n) do i
        c = _find_fiff_coiltype(coil_id[i])
        is_meg[i] || return c
        k = _meg_coil_class(c)
        return isempty(k) && !isempty(coil_class) ? coil_class[i] : k
    end
    for i in findall(is_meg)
        ch_type[i] = coil_type[i] == "mag" ? "mag" : "grad"
    end

    # units
    is_field = is_meg .| (ch_type .== "meg_ref")
    units, gain = _resolve_units(units, ch_type)
    for i in findall(is_field)
        if units[i] == "T"
            units[i], gain[i] = "fT", 1.0e15
        elseif units[i] == "T/m"
            units[i], gain[i] = "fT/cm", 1.0e13
        end
    end
    for i in findall(in(("eog", "ecg", "emg")), ch_type)
        units[i] == "V" && ((units[i], gain[i]) = ("μV", 1.0e6))
    end
    all(isone, gain) || (data .*= gain)

    lowpass = lowpass > 0 ? min(lowpass, fs / 2) : 0.0
    nyquist = fs / 2
    # integer sampling rate; the markers stay at their samples
    data, sampling_rate =
        _integer_rate(data, fs; kmax, nearest = findall(==("mrk"), ch_type))
    if sampling_rate != fs
        k = size(data, 2) / n * fs / sampling_rate
        markers[!, :start] .*= k
        markers[!, :length] .*= k
    end

    # positions (mm): electrodes and MEG sensors (without the reference sensors)
    ok = [all(isfinite, r[1:3]) && any(!iszero, r[1:3]) for r in eachrow(coil_loc)]
    pos = map(1:ch_n) do i
        p =
            ok[i] && (is_meg[i] || ch_type[i] in ("eeg", "ecog", "seeg", "dbs")) ?
            coil_loc[i, 1:3] : fill(NaN, 3)
        is_meg[i] && !isnothing(dev_head) &&
            (p = dev_head[1:3, 1:3] * p .+ dev_head[1:3, 4])
        return Tuple(1000 .* p)
    end
    coil_loc = replace(coil_loc, NaN => 0.0)

    is_avg = !isnothing(epochs) && epochs.averaged
    flt = String[]
    lowpass > 0 && push!(flt, "LP: $(round(lowpass; digits = 2)) Hz")
    highpass > 0 && push!(flt, "HP: $(round(highpass; digits = 3)) Hz")
    r = _create_recording_meg(;
        data_type = is_avg ? "erf" : "meg",
        file_name, file_type, recording, recording_date, recording_time,
        channel_type = ch_type,
        channel_order = _sort_channels(ch_type),
        reference = "",
        clabels, units,
        prefiltering = fill(Base.join(flt, "; "), ch_n),
        line_frequency, sampling_rate,
        magnetometers = findall(==("mag"), ch_type),
        gradiometers = findall(==("grad"), ch_type),
        coil_type, bad_channels,
        ssp_labels = String[],
        ssp_channels = zeros(Bool, ch_n),
        ssp_data = Matrix{Float64}(undef, 0, 0),
        coil_loc, coil_id,
        dev_head_t = isnothing(dev_head) ? zeros(0, 0) : dev_head,
    )
    is_avg && (r[:nave] = Int64(get(epochs, :nave, 0)))
    # (not known: the Nyquist frequency of the file)
    r[:lowpass] =
        fill(min(lowpass > 0 ? Float64(lowpass) : nyquist, sampling_rate / 2), ch_n)
    r[:highpass] = fill(Float64(highpass), ch_n)
    notch > 0 && (r[:notch] = [[Float64(notch)] for _ = 1:ch_n])

    s = _create_subject(;
        id = subject_id, first_name = "", middle_name = "", last_name = "",
        head_circumference = -1, nasion_inion = -1, tragus_tragus = -1,
        handedness = "", weight = -1, height = -1,
    )
    locs = _mff_locs_table(clabels, pos)
    obj = NA.NEURO(
        _create_header(; subject = s, recording = r, notes = _header_notes(notes...)),
        String[],
        sort(markers, :start),
        locs,
        _time_axis(size(data, 2) * size(data, 3), sampling_rate),
        _time_axis(size(data, 2), sampling_rate; t0 = isnothing(epochs) ? 0.0 : epochs.t0),
        data,
    )
    if DataFrames.nrow(locs) > 0
        _set_locs_coord!(obj, "", "mm")
        _info("Locs for $(DataFrames.nrow(locs)) channels found")
        any(is_meg) && isnothing(dev_head) &&
            _info(
                "The position of the head is not known: MEG sensors are in the coordinates of the device",
            )
    else
        _initialize_locs!(obj)
    end
    if !isnothing(epochs)
        obj.epochs[!, :condition] = epochs.condition
        for (c, v) in epochs.extra
            obj.epochs[!, c] = v
        end
        _info("Epoch conditions: $(Base.join(unique(epochs.condition), ", "))")
    end
    _imported(obj)
    return obj
end

# events of an analog trigger channel (V): pulses of more than 1.25 V from the median of the
# signal, detected at a half of their height; signals with a range below 2.5 V have no events
function _analog_trigger_events(
    x::AbstractVector{<:Real},
)::Vector{NamedTuple{(:start, :len, :code), NTuple{3, Int64}}}
    lo, hi = extrema(x)
    hi - lo > 2.5 || return NamedTuple{(:start, :len, :code), NTuple{3, Int64}}[]
    m = Statistics.median(x)
    d = max(hi - m, m - lo) / 2
    return _trigger_events(abs.(x .- m) .> d)
end
