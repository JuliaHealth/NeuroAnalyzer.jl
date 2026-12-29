export export_fiff

# NeuroAnalyzer channel type → FIFF channel kind (FIFFV_*_CH); other types → misc (502)
const _FIFF_EXPORT_KIND = Dict{String, Int64}(
    "eeg" => 2, "ref" => 2, "csd" => 2,
    "meg" => 1, "mag" => 1, "grad" => 1, "meg_ref" => 301,
    "stim" => 3, "mrk" => 3,
    "eog" => 202, "emg" => 302, "ecg" => 402, "resp" => 602, "bio" => 102,
    "seeg" => 802, "ieeg" => 802, "dbs" => 803, "ecog" => 902,
)

# NeuroAnalyzer unit → (FIFF unit code, factor to SI)
const _FIFF_EXPORT_UNIT = Dict{String, Tuple{Int64, Float64}}(
    "fT" => (112, 1e-15), "pT" => (112, 1e-12), "nT" => (112, 1e-9),
    "μT" => (112, 1e-6),
    "T" => (112, 1.0),
    "fT/cm" => (201, 1e-13), "fT/m" => (201, 1e-15), "T/m" => (201, 1.0),
    "nV" => (107, 1e-9), "μV" => (107, 1e-6), "mV" => (107, 1e-3), "V" => (107, 1.0),
    "μV/m²" => (117, 1e-6), "V/m²" => (117, 1.0),
    "" => (-1, 1.0),
)

# electrode-like FIFF kinds: EEG, sEEG, DBS, ECoG
const _FIFF_ELECTRODE_KINDS = (2, 802, 803, 902)

# NeuroAnalyzer MEG coil class → FIFF coil type, used only when no FIFF coil id is stored
const _FIFF_DEFAULT_COIL = Dict{String, Int64}(
    "mag" => 3022,    # vv_mag_t1
    "pgrad" => 3012,  # vv_planar_t1
    "agrad" => 2001,  # axial_grad_5cm
)

# measurement date (UTC, Unix seconds) from NeuroAnalyzer date and time strings; nothing if not parseable
function _fiff_meas_date(d::AbstractString, t::AbstractString)::Union{Nothing, Int64}
    d = strip(d)
    t = strip(t)
    isempty(d) && return nothing
    m = match(r"^(\d{1,4})[-./](\d{1,2})[-./](\d{1,4})$", d)
    isnothing(m) && return nothing
    a, b, c = parse.(Int64, m.captures)
    # yyyy-mm-dd or dd-mm-yyyy / dd.mm.yy (EDF: yy 85-99 → 19yy, otherwise 20yy)
    y, mo, dd = length(m.captures[1]) == 4 ? (a, b, c) : (c, b, a)
    y < 100 && (y += y >= 85 ? 1900 : 2000)
    hh, mm, ss = 0, 0, 0
    mt = match(r"^(\d{1,2})[:.](\d{1,2})[:.](\d{1,2})", t)
    !isnothing(mt) && ((hh, mm, ss) = parse.(Int64, mt.captures))
    dt = try
        DateTime(y, mo, dd, hh, mm, ss)
    catch
        return nothing
    end
    return round(Int64, datetime2unix(dt))
end

# factor converting NeuroAnalyzer locs coordinates to meters
function _fiff_locs_scale(xyz::AbstractMatrix{<:Real}, unit::Symbol)::Float64
    unit === :m && return 1.0
    unit === :cm && return 1e-2
    unit === :mm && return 1e-3
    r = median([sqrt(sum(abs2, row)) for row in eachrow(xyz)])
    if r < 0.5
        return 1.0
    elseif r <= 1.5
        _info(
            "Channel locations look normalized (unit sphere); scaled to a 95 mm head radius",
        )
        return 0.095 / r
    elseif r < 30
        _info("Channel locations look like centimeters; converted to meters")
        return 1e-2
    else
        _info("Channel locations look like millimeters; converted to meters")
        return 1e-3
    end
end

"""
    export_fiff(obj; <keyword arguments>)
    export_fiff(objs; <keyword arguments>)

Export an EEG, ECoG, sEEG, iEEG, CSD, MEG, ERP (as EEG) or ERF (as MEG) object to a FIFF file (Elekta/MEGIN Neuromag Functional Image File Format), readable by MNE-Python, Brainstorm, FieldTrip and `import_fiff()`. The type of the file depends on the object:

| Object                              | `type`     | File name        | MNE-Python               |
| ----------------------------------- | ---------- | ---------------- | ------------------------ |
| continuous (one epoch)              | `:raw`     | `*_raw.fif`      | `mne.io.read_raw_fif()`  |
| ERP, ERF: the average (epoch 1)     | `:average` | `*-ave.fif`      | `mne.read_evokeds()`     |
| epoched; ERP, ERF: single epochs    | `:epochs`  | `*-epo.fif`      | `mne.read_epochs()`      |

Several ERP/ERF objects (`objs`, e.g. one for each condition) are exported to one file of averages.

All files:

- signals as 32-bit floats in SI units (V, T, T/m)
- channel information: FIFF channel kind (from channel type), coil type, unit and the 12-element `loc` vector (sensor position and orientation); channel names longer than 15 characters are stored as short unique names in `ch_info` + full names in per-channel blocks)
- MEG geometry stored by `import_fiff()` (`:coil_loc`, `:coil_id`, `:dev_head_t`): MEG sensors in the device frame, EEG electrodes in the head frame; without it, positions come from `OBJ.locs` (head frame, meters; positions imported by `import_fiff()` are moved back from the head sphere to the head frame, see `locs_head_frame()`) and MEG sensors get default coil types and orientations
- EEG/sEEG/ECoG electrode positions also as digitization points; cHPI coil frequencies and digitized positions
- SSP projectors (inactive), bad channels, sampling rate, line frequency, low-pass/high-pass frequency (the lowest `:lowpass` and the highest `:highpass` of the channels), measurement date, subject (ID, names, handedness, weight, height), recording description and project name (the `Project: ` line of the header notes)

Raw data:

- markers as MNE annotations (onset relative to the first sample, duration, description = marker value, or the type if the value is empty; `BAD` markers are written as `BAD_<value>` and `boundary` markers as `BAD boundary`, which MNE-Python treats as bad segments); marker channels as the channels of the annotations (`ch_names` in MNE-Python); marker types, values and extra marker columns as the annotation extras (`extras` in MNE-Python), read back by `import_fiff()`
- MEG `first_time` as `first_samp`; IAS (MaxShield) objects as MaxShield raw data

Averages:

- the average (epoch 1), its condition (the name of the average, `comment` in MNE-Python), the epoch time and the number of averaged epochs (`nave`, `obj.header.recording[:nave]`)
- the standard error of the average (`se = true`), as a separate entry of the file (`kind = "standard_error"` in MNE-Python)
- markers and the baseline are not written

Epochs:

- the epochs (of ERP and ERF objects: without the average), except for the rejected ones (`rejected`; they are listed in the `drop_log` of MNE-Python), and the epoch time
- one event for each epoch: its sample is that of the time 0 of the epoch in the recording (from the onsets of the epochs; if they are not known, not unique or of several recordings: the position in the exported object), its name (`event_id` in MNE-Python) is the condition of the epoch
- the epochs table (`obj.epochs`) as the metadata of the epochs
- markers within the epochs, as MNE annotations (see above)

Recordings and epochs larger than `split_size` are split into `name_raw.fif`, `name_raw-1.fif`, `name_raw-2.fif`, … (each part links to the next one; `import_fiff()` and MNE-Python read them as one recording).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `objs::Vector{NeuroAnalyzer.NEURO}`: ERP or ERF objects with the same channels and sampling rate; the channel information is that of the first object, a channel marked as bad in any object is marked as bad
- `file_name::String`: file name (`.fif` or `.fiff`; MNE-Python expects raw files to end with `raw.fif`, `_meg.fif` or `_eeg.fif`, averages with `-ave.fif` and epochs with `-epo.fif`)
- `type::Symbol=:auto`: what to export: `:raw`, `:average` or `:epochs` (see the table); `:auto`: ERP and ERF objects: `:average`, other objects: `:raw` (one epoch) or `:epochs`
- `se::Bool=false`: averages: if `true`, also write the standard error of the average (SD / √n of the single epochs of the object; the SD with n - 1, MNE-Python calculates it with n)
- `rejected::Bool=false`: epochs: if `true`, also write the epochs marked as rejected (`obj.epochs.reject`)
- `locs_unit::Symbol=:auto`: unit of `OBJ.locs` coordinates, used when no FIFF geometry is stored:
    - `:auto`: guessed from the median distance from the origin (< 0.5 → m, 0.5-1.5 → unit sphere scaled to a 95 mm head radius, < 30 → cm, otherwise mm)
    - `:m`, `:cm`, `:mm`
- `split_size::Real=2.0`: maximum size of one file of raw data or epochs in GB (at most 2 GB)
- `overwrite::Bool=false`: if `true`, overwrite existing files

# Returns

- `Vector{String}`: names of the written files (one per split part)

# See also

`export_edf()`, `export_bdf()`, `export_bv()`, `export_csv()`, `export_recording()`, `export_bids()`, `import_fiff()`, `average_epochs()`

# Examples

```julia
export_fiff(eeg; file_name = "eeg_raw.fif")
e = epoch(eeg; marker_value = ["s70", "s71"], offset = 0.2, ep_len = 1)
export_fiff(e; file_name = "eeg-epo.fif")
# averages of two conditions in one file
erps = [average_epochs(e; condition = c, bl = (-0.2, 0)) for c in ["s70", "s71"]]
export_fiff(erps; file_name = "eeg-ave.fif")
```

# References

1. Elekta Neuromag: Functional Image File Format Description. FIFF v1.3, 2011.
2. MNE-Python FIFF writer (mne/_fiff/write.py, mne/io/base.py, mne/evoked.py, mne/epochs.py), used as the reference implementation.
"""
function export_fiff(
    obj::NA.NEURO;
    file_name::String,
    type::Symbol = :auto,
    se::Bool = false,
    rejected::Bool = false,
    locs_unit::Symbol = :auto,
    split_size::Real = 2.0,
    overwrite::Bool = false,
)::Vector{String}
    # validate
    _check_export_datatype(obj, :fiff)
    _check_var(type, [:auto, :raw, :average, :epochs], "type")
    _fiff_check_file(file_name, locs_unit)
    0 < split_size <= 2.0 || throw(ArgumentError("split_size must be in (0, 2] GB."))
    averaged = datatype(obj) in ("erp", "erf")
    if type === :auto
        type = averaged ? :average : nepochs(obj) == 1 ? :raw : :epochs
        type === :average && nepochs(obj) > 1 &&
            _info(
                "The average (epoch 1) is exported; use `type = :epochs` to export the single epochs",
            )
    end
    se && type !== :average &&
        throw(ArgumentError("se = true requires an ERP or ERF object and type = :average."))

    type === :average &&
        return _fiff_export_averages([obj]; file_name, se, locs_unit, overwrite)
    type === :epochs && return _fiff_export_epochs(
        obj; file_name, rejected, locs_unit, split_size, overwrite,
    )
    nepochs(obj) == 1 || throw(
        ArgumentError(
            "type = :raw requires a continuous object (one epoch)" *
            (averaged ? "; the average is exported with type = :average." : "."),
        ),
    )
    return _fiff_export_raw(obj; file_name, locs_unit, split_size, overwrite)
end

function export_fiff(
    objs::Vector{NA.NEURO};
    file_name::String,
    se::Bool = false,
    locs_unit::Symbol = :auto,
    overwrite::Bool = false,
)::Vector{String}
    isempty(objs) && throw(ArgumentError("objs must not be empty."))
    foreach(o -> _check_export_datatype(o, :fiff), objs)
    _fiff_check_file(file_name, locs_unit)
    return _fiff_export_averages(objs; file_name, se, locs_unit, overwrite)
end

# check the arguments of export_fiff()
function _fiff_check_file(file_name::String, locs_unit::Symbol)::Nothing
    lowercase(splitext(file_name)[2]) in (".fif", ".fiff") ||
        throw(ArgumentError("File name extension must be .fif or .fiff"))
    locs_unit in (:auto, :m, :cm, :mm) ||
        throw(ArgumentError("locs_unit must be :auto, :m, :cm or :mm."))
    return nothing
end

# names of the parts of a FIFF file; existing files are not overwritten
function _fiff_part_names(file_name::String, n_parts::Int64, overwrite::Bool)
    base, ext = splitext(file_name)
    part_names = [i == 1 ? file_name : base * "-$(i - 1)" * ext for i = 1:n_parts]
    for f in part_names
        isfile(f) && !overwrite &&
            throw(
                ArgumentError("File $f cannot be saved, to overwrite use overwrite=true."),
            )
    end
    n_parts > 1 && _info("Data are split into $n_parts files")
    return part_names
end

# value of a JSON field: missing and non-finite numbers → null
_fiff_json_val(x) =
    ismissing(x) || isnothing(x) || (x isa AbstractFloat && !isfinite(x)) ? nothing :
    (x isa Union{AbstractString, Real} ? x : string(x))

"""
    _fiff_export_info(obj, locs_unit; bads)

Channel and recording information of `obj` as written to FIFF files, see `_fiff_write_meas_info()`.

# Arguments

- `obj::NeuroAnalyzer.NEURO`
- `locs_unit::Symbol`: unit of the channel locations, see `export_fiff()`
- `bads::Vector{Bool}`: bad channels

# Returns

Named tuple with the fields used by `_fiff_write_meas_info()` and:
- `scale::Vector{Float64}`: factors of the units of the channels to SI units
- `first_samp::Int64`: first sample of the recording from the start of the acquisition
- `maxshield::Bool`: MaxShield data
- `est_size::Int64`: the largest size of the measurement information in bytes
"""
function _fiff_export_info(
    obj::NA.NEURO,
    locs_unit::Symbol;
    bads::AbstractVector{Bool} = get(
        obj.header.recording, :bad_channel, falses(nchannels(obj)),
    ),
)::NamedTuple
    rec = obj.header.recording
    ch_n = nchannels(obj)
    sr = rec[:sampling_rate]
    clabels = String.(labels(obj))
    ch_type = String.(rec[:channel_type])
    units = String.(rec[:unit])

    # ------------------------------------------------------------------ #
    # channel kinds, units, coil types                                   #
    # ------------------------------------------------------------------ #
    kinds = [get(_FIFF_EXPORT_KIND, t, 502) for t in ch_type]
    others = unique(ch_type[kinds .== 502])
    isempty(others) ||
        _info("Channels of type $(join(others, ", ")) are exported as FIFF misc channels")

    unit_code = Vector{Int64}(undef, ch_n)
    scale = Vector{Float64}(undef, ch_n)
    for idx = 1:ch_n
        u = get(_FIFF_EXPORT_UNIT, units[idx], nothing)
        if isnothing(u)
            _warn(
                "Channel $(clabels[idx]): unit $(units[idx]) has no FIFF equivalent; exported without unit and scaling.",
            )
            u = (-1, 1.0)
        end
        unit_code[idx], scale[idx] = u
    end

    has_geom = haskey(rec, :coil_loc) && size(rec[:coil_loc]) == (ch_n, 12)
    coil_id_ok = haskey(rec, :coil_id) && length(rec[:coil_id]) == ch_n
    coil_cls =
        haskey(rec, :coil_type) && length(rec[:coil_type]) == ch_n ?
        String.(rec[:coil_type]) : fill("", ch_n)

    coil = zeros(Int64, ch_n)
    meg_default = false
    for idx = 1:ch_n
        k = kinds[idx]
        if k in (1, 301)
            if coil_id_ok && rec[:coil_id][idx] != 0
                coil[idx] = rec[:coil_id][idx]
            else
                cls =
                    ch_type[idx] == "mag" ? "mag" :
                    coil_cls[idx] in keys(_FIFF_DEFAULT_COIL) ? coil_cls[idx] : "pgrad"
                coil[idx] = _FIFF_DEFAULT_COIL[cls]
                meg_default = true
            end
        elseif coil_id_ok
            # FIFF coil type stored by import_fiff()
            coil[idx] = rec[:coil_id][idx]
        elseif k in _FIFF_ELECTRODE_KINDS
            coil[idx] = ch_type[idx] == "csd" ? 6 : 1
        end
    end
    meg_default && _warn(
        "No FIFF coil types stored for some MEG channels; Vectorview coil types are assumed.",
    )

    # ------------------------------------------------------------------ #
    # sensor geometry (loc: r0, ex, ey, ez)                              #
    # ------------------------------------------------------------------ #
    loc = zeros(Float64, ch_n, 12)
    if has_geom
        loc .= rec[:coil_loc]
    elseif DataFrames.nrow(obj.locs) > 0
        l = obj.locs
        # import_fiff(): positions centered on the head sphere → head frame of the landmarks
        t_hf = _locs_head_frame_t(obj)
        t_hf isa Matrix && (l = locs_transform(l, t_hf; unit = locs_coord(obj).unit))
        xyz = Matrix{Float64}(l[:, [:loc_x, :loc_y, :loc_z]])
        nz = [any(!iszero, r) for r in eachrow(xyz)]
        if any(nz)
            f = _fiff_locs_scale(xyz[nz, :], locs_unit)
            for idx = 1:ch_n
                j = findfirst(isequal(clabels[idx]), l[!, :label])
                (isnothing(j) || !nz[j]) && continue
                loc[idx, 1:3] .= xyz[j, :] .* f
                if kinds[idx] in (1, 301)
                    # unknown orientation: radial coil normal, tangential ex/ey
                    ez = normalize(loc[idx, 1:3])
                    ex = normalize(
                        cross(abs(ez[3]) < 0.9 ? [0.0, 0.0, 1.0] : [1.0, 0.0, 0.0], ez),
                    )
                    loc[idx, 4:12] .= vcat(ex, cross(ez, ex), ez)
                end
            end
            any(in((1, 301)), kinds) && _warn(
                "No FIFF sensor geometry stored; MEG sensor positions taken from OBJ.locs (head frame) with radial orientations - not suitable for source modeling.",
            )
        end
    end

    # ------------------------------------------------------------------ #
    # names                                                              #
    # ------------------------------------------------------------------ #
    short = _fiff_short_names(clabels)
    long_names = short != clabels
    name_map = Dict(zip(clabels, short))

    # ------------------------------------------------------------------ #
    # metadata                                                           #
    # ------------------------------------------------------------------ #
    meas_date = _fiff_meas_date(
        string(get(rec, :recording_date, "")),
        string(get(rec, :recording_time, "")),
    )
    # FIFF stores one low-pass and one high-pass frequency: the lowest low-pass and the
    # highest high-pass frequency of the channels (as MNE-Python merges channel information)
    rec_f = Dict(
        k => rec[k] for
        k in (:label, :sampling_rate, :lowpass, :highpass, :prefiltering) if haskey(rec, k)
    )
    _rec_filters!(rec_f)
    lp = isempty(rec_f[:lowpass]) ? nothing : minimum(rec_f[:lowpass])
    hp = isempty(rec_f[:highpass]) ? nothing : maximum(rec_f[:highpass])
    line_freq = get(rec, :line_frequency, 0)
    first_samp = round(Int64, get(rec, :first_time, 0.0) * sr)
    maxshield = get(rec, :maxshield, false) === true
    dev_head_t = get(rec, :dev_head_t, Matrix{Float64}(undef, 0, 0))
    bad_labels = clabels[bads]
    hpi = get(rec, :hpi, Dict{Symbol, Any}())

    subj = obj.header.subject
    hand = Dict("right" => 1, "left" => 2, "ambidextrous" => 3)

    # SSP projectors: rows of ssp_data, columns = channels marked in ssp_channels
    ssp = Tuple{String, Vector{String}, Vector{Float64}}[]
    if haskey(rec, :ssp_data) && !isempty(rec[:ssp_data]) &&
       length(get(rec, :ssp_channels, Bool[])) == ch_n
        sch = clabels[rec[:ssp_channels]]
        if size(rec[:ssp_data], 2) == length(sch)
            for row in axes(rec[:ssp_data], 1)
                push!(ssp, (string(rec[:ssp_labels][row]), sch, rec[:ssp_data][row, :]))
            end
        else
            _warn("SSP projectors do not match the SSP channels; not exported.")
        end
    end
    est_size =
        3072 + ch_n * (112 + (long_names ? 300 : 0)) +
        sum(x -> 4 * length(x[3]) + 32 * length(x[2]), ssp; init = 0)

    return (;
        ch_n, sr, clabels, kinds, unit_code, scale, coil, loc, short, long_names, name_map,
        meas_date, lp, hp, line_freq, first_samp, maxshield, dev_head_t, bad_labels, hpi,
        hand, ssp, est_size,
    )
end

"""
    _fiff_export_annotations(mrk, clabels; onset)

Markers as MNE annotations.

# Arguments

- `mrk::DataFrame`: markers
- `clabels::Vector{String}`: channel labels of the object
- `onset::Vector{Float64}=mrk[!, :start]`: onsets of the annotations (s)

# Returns

Named tuple:
- `onset::Vector{Float64}`, `stop::Vector{Float64}`: start and end of the annotations (s)
- `desc::Vector{String}`: descriptions
- `ch::String`: channels (JSON); empty: no marker refers to channels
- `extra::String`: extras (JSON): type, value and extra columns of the markers
- `est_size::Int64`: the largest size in bytes
"""
function _fiff_export_annotations(
    mrk::DataFrame,
    clabels::Vector{String};
    onset::Vector{Float64} = Float64.(mrk[!, :start]),
)::NamedTuple
    # description = value (or type, if the value is empty); bad segments are written as
    # "BAD_…" and discontinuities as "BAD boundary", which MNE-Python treats as bad segments
    an_desc = [
        _fiff_an_desc(t, v) for
        (t, v) in zip(string.(mrk[!, :type]), string.(mrk[!, :value]))
    ]
    # marker channels (MNE: JSON list of channel name lists, empty: all channels); written only
    # if a marker refers to some channels, as MNE-Python does
    an_ch = ""
    if any(!isempty, mrk[!, :channel])
        lbl_set = Set(clabels)
        mch = [String[c for c in ch if c in lbl_set] for ch in mrk[!, :channel]]
        any(length.(mch) .!= length.(mrk[!, :channel])) &&
            _warn("Marker channels that are not in the object are not exported.")
        an_ch = JSON.json(mch)
    end
    # marker type and value as the annotation extras of MNE-Python (FIFF free list), so that
    # import_fiff() restores the markers exactly (the description may have a BAD_ prefix)
    # (with the extra marker columns; names reserved by MNE-Python are skipped)
    ex_cols = Base.filter(
        c -> !(c in ("onset", "duration", "description", "ch_names", "hed_string")),
        _marker_extra_cols(mrk),
    )
    length(ex_cols) < length(_marker_extra_cols(mrk)) &&
        _warn("Extra marker columns with names reserved by MNE-Python are not exported.")
    an_extra = JSON.json([
        merge(
            Dict{String, Any}(
                "type" => string(mrk[i, :type]),
                "value" => string(mrk[i, :value]),
            ),
            Dict{String, Any}(c => _fiff_json_val(mrk[i, c]) for c in ex_cols),
        ) for i = 1:DataFrames.nrow(mrk)
    ])
    est_size =
        256 + 8 * length(onset) + sum(x -> 6 * ncodeunits(x) + 1, an_desc; init = 0) +
        ncodeunits(an_ch) + ncodeunits(an_extra)

    return (;
        onset, stop = onset .+ mrk[!, :length], desc = an_desc, ch = an_ch,
        extra = an_extra, est_size,
    )
end

# MNE annotations block, see _fiff_export_annotations()
function _fiff_write_annotations(io::IO, an::NamedTuple)::Nothing
    isempty(an.onset) && return nothing
    tag(s) = _find_fiff_tag(s)
    _fiff_start_block(io, _find_fiff_block("mne_annotations"))
    _fiff_write_float(io, tag("mne_baseline_min"), an.onset)
    _fiff_write_float(io, tag("mne_baseline_max"), an.stop)
    _fiff_write_name_list(io, tag("description"), an.desc)
    isempty(an.ch) || _fiff_write_string(io, tag("mne_epochs_drop_log"), an.ch)
    _fiff_write_string(io, tag("free_list"), an.extra)
    _fiff_end_block(io, _find_fiff_block("mne_annotations"))
    return nothing
end

# link to another part of split data (role: 1: previous file, 2: next file)
function _fiff_write_ref(io::IO, role::Int64, file_name::String, num::Int64)::Nothing
    _fiff_start_block(io, _find_fiff_block("ref"))
    _fiff_write_int(io, _find_fiff_tag("ref_role"), role)
    _fiff_write_string(io, _find_fiff_tag("ref_file_name"), basename(file_name))
    _fiff_write_int(io, _find_fiff_tag("ref_file_num"), num)
    _fiff_end_block(io, _find_fiff_block("ref"))
    return nothing
end

# FIFF file with a measurement: the measurement information of `obj` (`p`: see
# _fiff_export_info()) and the data written by `f(io)`; `ids`: _fiff_new_ids()
function _fiff_write_measurement(
    f::Function,
    file_name::String,
    obj::NA.NEURO,
    p::NamedTuple,
    ids::NTuple{2, NTuple{2, Int32}},
)::Nothing
    open(file_name, "w") do io
        _fiff_start_file(io, ids...)
        _fiff_start_block(io, _find_fiff_block("meas"))
        _fiff_write_id(io, _find_fiff_tag("block_id"), ids...)
        _fiff_write_meas_info(io, obj, p)
        f(io)
        _fiff_end_block(io, _find_fiff_block("meas"))
        return _fiff_end_file(io)
    end
    return nothing
end

# machine ID and time of the files of a measurement
_fiff_new_ids()::NTuple{2, NTuple{2, Int32}} = (
    (rand(Int32), rand(Int32)),
    (Int32(round(Int64, datetime2unix(Dates.now(Dates.UTC)))), Int32(0)),
)

# measurement information block; `p`: see _fiff_export_info()
function _fiff_write_meas_info(io::IO, obj::NA.NEURO, p::NamedTuple)::Nothing
    (;
        ch_n, sr, clabels, kinds, unit_code, coil, loc, short, long_names, name_map,
        meas_date, lp, hp, line_freq, dev_head_t, bad_labels, hpi, hand, ssp,
    ) = p
    rec = obj.header.recording
    subj = obj.header.subject
    tag(s) = _find_fiff_tag(s)
    blk(s) = _find_fiff_block(s)

    _fiff_start_block(io, blk("meas_info"))

    # cHPI coils
    if !isempty(hpi) && haskey(hpi, :freqs)
        _fiff_start_block(io, blk("hpi_meas"))
        _fiff_write_int(io, tag("hpi_ncoil"), length(hpi[:freqs]))
        for (c, fr) in enumerate(hpi[:freqs])
            _fiff_start_block(io, blk("hpi_coil"))
            _fiff_write_int(io, tag("hpi_coil_no"), hpi[:coil_no][c])
            _fiff_write_float(io, tag("hpi_coil_freq"), fr)
            _fiff_end_block(io, blk("hpi_coil"))
        end
        _fiff_end_block(io, blk("hpi_meas"))
    end

    # digitization (head frame): HPI coils, EEG electrodes
    dig_hpi = !isempty(hpi) && haskey(hpi, :dig) ? hpi[:dig] : zeros(0, 3)
    el = [
        idx for idx = 1:ch_n if
        kinds[idx] in _FIFF_ELECTRODE_KINDS && any(!iszero, loc[idx, 1:3])
    ]
    if size(dig_hpi, 1) > 0 || !isempty(el)
        _fiff_start_block(io, blk("isotrak"))
        for c in axes(dig_hpi, 1)
            _fiff_write_dig_point(io, 2, hpi[:coil_no][c], dig_hpi[c, :])
        end
        for (n, idx) in enumerate(el)
            _fiff_write_dig_point(io, 3, n, loc[idx, 1:3])
        end
        _fiff_end_block(io, blk("isotrak"))
    end

    # device → head transform (FIFFV_COORD_DEVICE = 1, FIFFV_COORD_HEAD = 4)
    size(dev_head_t) == (4, 4) && _fiff_write_coord_trans(io, 1, 4, dev_head_t)

    r = string(get(rec, :recording, ""))
    isempty(r) || _fiff_write_string(io, tag("description"), r)
    # project name: the "Project: " line of the header notes (see import_fiff())
    pl = findfirst(startswith("Project: "), split(obj.header.notes, "\n"))
    pn = isnothing(pl) ? "" : strip(split(obj.header.notes, "\n")[pl][10:end])
    isempty(pn) || _fiff_write_string(io, tag("proj_name"), pn)
    isnothing(meas_date) || _fiff_write_int(io, tag("meas_date"), [meas_date, 0])
    _fiff_write_int(io, tag("nchan"), ch_n)
    _fiff_write_float(io, tag("sfreq"), sr)
    isnothing(lp) || _fiff_write_float(io, tag("lowpass"), lp)
    isnothing(hp) || _fiff_write_float(io, tag("highpass"), hp)
    line_freq isa Real && line_freq > 0 &&
        _fiff_write_float(io, tag("line_freq"), line_freq)
    _fiff_write_int(io, tag("data_pack"), _FIFFT_FLOAT)
    # re-referenced EEG: stops MNE-Python from adding an average reference projector
    isempty(string(get(rec, :reference, ""))) ||
        _fiff_write_int(io, tag("mne_custom_ref"), 1)

    # subject
    sid = string(get(subj, :id, ""))
    fields = [
        ("subj_his_id", string(get(subj, :id, ""))),
        ("subj_last_name", string(get(subj, :last_name, ""))),
        ("subj_first_name", string(get(subj, :first_name, ""))),
        ("subj_middle_name", string(get(subj, :middle_name, ""))),
    ]
    h = get(hand, lowercase(string(get(subj, :handedness, ""))), nothing)
    w = get(subj, :weight, -1)
    ht = get(subj, :height, -1)
    if any(!isempty(last(x)) for x in fields) || !isnothing(h) ||
       (w isa Real && w > 0) || (ht isa Real && ht > 0)
        _fiff_start_block(io, blk("subject"))
        id_int = tryparse(Int32, sid)
        isnothing(id_int) || _fiff_write_int(io, tag("subj_id"), id_int)
        for (t, v) in fields
            isempty(v) || _fiff_write_string(io, tag(t), v)
        end
        isnothing(h) || _fiff_write_int(io, tag("subj_hand"), h)
        w isa Real && w > 0 && _fiff_write_float(io, tag("subj_weight"), w)
        ht isa Real && ht > 0 && _fiff_write_float(io, tag("subj_height"), ht)
        _fiff_end_block(io, blk("subject"))
    end

    # SSP projectors (FIFFB_PROJ = 313, FIFFB_PROJ_ITEM = 314)
    if !isempty(ssp)
        _fiff_start_block(io, blk("xfit_proj"))
        for (desc, names, v) in ssp
            _fiff_start_block(io, blk("xfit_proj_item"))
            _fiff_write_name_list(
                io,
                tag("proj_item_ch_name_list"),
                [name_map[n] for n in names],
            )
            _fiff_write_string(io, tag("name"), desc)
            _fiff_write_int(io, tag("nchan"), length(names))
            # FIFFV_PROJ_ITEM_FIELD
            _fiff_write_int(io, tag("proj_item_kind"), 1)
            _fiff_write_float(io, tag("proj_item_time"), 0.0)
            _fiff_write_int(io, tag("proj_item_nvec"), 1)
            _fiff_write_int(io, tag("mne_proj_item_active"), 0)
            _fiff_write_float_matrix(io, tag("proj_item_vectors"), reshape(v, 1, :))
            _fiff_end_block(io, blk("xfit_proj_item"))
        end
        _fiff_end_block(io, blk("xfit_proj"))
    end

    # channels
    for idx = 1:ch_n
        _fiff_write_ch_info(
            io;
            scan_no = idx, log_no = idx, kind = kinds[idx], range = 1.0, cal = 1.0,
            coil_type = coil[idx], loc = loc[idx, :], unit = unit_code[idx],
            unit_mul = 0, ch_name = short[idx],
        )
    end
    if long_names
        for idx = 1:ch_n
            _fiff_start_block(io, blk("ch_info"))
            _fiff_write_int(io, tag("ch_scan_no"), idx)
            _fiff_write_int(io, tag("ch_logical_no"), idx)
            _fiff_write_int(io, tag("ch_kind"), kinds[idx])
            _fiff_write_float(io, tag("ch_range"), 1.0)
            _fiff_write_float(io, tag("ch_cal"), 1.0)
            _fiff_write_int(io, tag("ch_coil_type"), coil[idx])
            _fiff_write_float(io, tag("ch_pos"), loc[idx, :])
            _fiff_write_int(io, tag("ch_unit"), unit_code[idx])
            _fiff_write_int(io, tag("ch_unit_mul"), 0)
            _fiff_write_string(io, tag("ch_dacq_name"), clabels[idx])
            # FIFFV_COORD_DEVICE (MEG) / FIFFV_COORD_HEAD
            _fiff_write_int(
                io,
                tag("ch_coord_frame"),
                kinds[idx] in (1, 301) ? 1 : 4,
            )
            _fiff_end_block(io, blk("ch_info"))
        end
    end

    # bad channels
    if !isempty(bad_labels)
        _fiff_start_block(io, blk("bad_channels"))
        _fiff_write_name_list(
            io,
            tag("mne_ch_name_list"),
            [name_map[b] for b in bad_labels],
        )
        _fiff_end_block(io, blk("bad_channels"))
    end

    _fiff_end_block(io, blk("meas_info"))

    return nothing
end

# raw data file(s) of a continuous object, see export_fiff()
function _fiff_export_raw(
    obj::NA.NEURO;
    file_name::String,
    locs_unit::Symbol,
    split_size::Real,
    overwrite::Bool,
)::Vector{String}
    p = _fiff_export_info(obj, locs_unit)
    # markers → annotations (onsets relative to the first sample, as MNE-Python reads them
    # when the annotations block stores no meas_date)
    an = _fiff_export_annotations(obj.markers, p.clabels)

    n_samples = size(obj.data, 2)
    buf_len = p.sr
    bytes_per_buf = 16 + 4 * p.ch_n * buf_len
    limit = floor(Int64, split_size * 1024^3) - 4096
    max_bufs = max(1, (limit - p.est_size - an.est_size) ÷ bytes_per_buf)
    n_bufs = cld(n_samples, buf_len)
    n_parts = cld(n_bufs, max_bufs)
    part_names = _fiff_part_names(file_name, n_parts, overwrite)
    ids = _fiff_new_ids()
    k_buf = _find_fiff_tag("data_buffer")
    raw_blk = _find_fiff_block(p.maxshield ? "maxshield_raw_data" : "raw_data")

    for part = 1:n_parts
        s1 = (part - 1) * max_bufs * buf_len + 1
        s2 = min(part * max_bufs * buf_len, n_samples)
        _fiff_write_measurement(part_names[part], obj, p, ids) do io
            _fiff_write_annotations(io, an)
            _fiff_start_block(io, raw_blk)
            fs = p.first_samp + s1 - 1
            fs != 0 && _fiff_write_int(io, _find_fiff_tag("first_sample"), fs)
            part > 1 && _fiff_write_ref(io, 1, part_names[part - 1], part - 2)
            for s = s1:buf_len:s2
                e = min(s + buf_len - 1, s2)
                # sample-major: all channels of sample 1, then sample 2, ...
                b = Float32.(view(obj.data, :, s:e, 1) .* p.scale)
                _fiff_write_tag(io, k_buf, _FIFFT_FLOAT, _fiff_be_bytes(vec(b)))
            end
            part < n_parts && _fiff_write_ref(io, 2, part_names[part + 1], part)
            return _fiff_end_block(io, raw_blk)
        end
    end

    return part_names
end

# file with the averages of ERP/ERF objects, see export_fiff()
function _fiff_export_averages(
    objs::Vector{NA.NEURO};
    file_name::String,
    se::Bool,
    locs_unit::Symbol,
    overwrite::Bool,
)::Vector{String}
    for o in objs
        datatype(o) in ("erp", "erf") || throw(
            ArgumentError(
                "Averages are exported from ERP and ERF objects (see average_epochs()), not $(uppercase(datatype(o))).",
            ),
        )
        se && nepochs(o) < 3 &&
            throw(
                ArgumentError(
                    "The standard error requires an average with at least 2 single epochs.",
                ),
            )
        o === objs[1] && continue
        _check_compatible(objs[1], o)
        o.header.recording[:unit] == objs[1].header.recording[:unit] ||
            throw(ArgumentError("The objects must have the same channel units."))
    end
    # names of the averages (MNE-Python selects them by name)
    cond = [string(_epochs_table(o)[1, :condition]) for o in objs]
    length(objs) > 1 && !allunique(cond) &&
        _warn("Conditions of the averages are not unique: $(join(cond, ", ")).")

    bads = reduce(
        .|,
        [
            Vector{Bool}(get(o.header.recording, :bad_channel, falses(nchannels(o))))
            for
            o in objs
        ],
    )
    p = _fiff_export_info(objs[1], locs_unit; bads)
    _fiff_part_names(file_name, 1, overwrite)
    tag(s) = _find_fiff_tag(s)
    blk(s) = _find_fiff_block(s)
    aspect = blk(p.maxshield ? "maxshield_aspect" : "aspect")

    _fiff_write_measurement(file_name, objs[1], p, _fiff_new_ids()) do io
        _fiff_start_block(io, blk("processed_data"))
        for (o, c) in zip(objs, cond)
            n = epoch_len(o)
            first_samp = round(Int64, o.epoch_time[1] * p.sr)
            # aspects: 100: average, 101: standard error
            out = [(100, view(o.data, :, :, 1))]
            if se
                x = view(o.data, :, :, 2:nepochs(o))
                push!(
                    out,
                    (101, view(std(x; dims = 3) ./ sqrt(size(x, 3)), :, :, 1)),
                )
            end
            for (kind, x) in out
                _fiff_start_block(io, blk("evoked"))
                isempty(c) || _fiff_write_string(io, tag("description"), c)
                _fiff_write_float(io, tag("first_time"), first_samp / p.sr)
                _fiff_write_int(io, tag("no_samples"), n)
                _fiff_write_int(io, tag("first_sample"), first_samp)
                _fiff_write_int(io, tag("last_sample"), first_samp + n - 1)
                _fiff_start_block(io, aspect)
                _fiff_write_int(io, tag("aspect_kind"), kind)
                _fiff_write_int(io, tag("nave"), _nave(o))
                _fiff_write_float_matrix(io, tag("epoch"), x .* p.scale)
                _fiff_end_block(io, aspect)
                _fiff_end_block(io, blk("evoked"))
            end
        end
        return _fiff_end_block(io, blk("processed_data"))
    end

    return [file_name]
end

"""
    _fiff_epoch_events(tbl, fs, l, first_samp, rec_samp)

Events of the epochs for FIFF files.

# Arguments

- `tbl::DataFrame`: epochs table
- `fs::Int64`: sampling rate
- `l::Int64`: epoch length in samples
- `first_samp::Int64`: first sample of the epochs, relative to their time 0
- `rec_samp::Int64`: first sample of the recording from the start of the acquisition

# Returns

Named tuple:
- `sample::Vector{Int64}`: sample of the time 0 of each epoch, unique: in the recording, or (epochs of several recordings, unknown or repeated onsets) in the consecutive epochs
- `id::Vector{Int64}`: event ID of each epoch
- `event_id::Vector{Pair{String, Int64}}`: names of the IDs (conditions); conditions that are all positive integers are their own IDs
"""
function _fiff_epoch_events(
    tbl::DataFrame,
    fs::Int64,
    l::Int64,
    first_samp::Int64,
    rec_samp::Int64,
)::NamedTuple
    ok = all(isfinite, tbl[!, :onset]) && length(unique(tbl[!, :source])) == 1
    sample = Int64[]
    if ok
        sample = round.(Int64, tbl[!, :onset] .* fs) .+ rec_samp .- first_samp
        ok = allunique(sample) && all(s -> 0 <= s <= typemax(Int32), sample)
    end
    if !ok
        _info(
            "The onsets of the epochs in one recording are not known or not unique: the events are placed in consecutive epochs",
        )
        sample = [(k - 1) * l + max(0, -first_samp) for k = 1:DataFrames.nrow(tbl)]
    end

    # (";" separates the names in the file)
    cond =
        [isempty(c) ? "epoch" : replace(c, ';' => ',') for c in string.(tbl[!, :condition])]
    names_ = unique(cond)
    codes = [occursin(r"^[1-9]\d{0,8}$", c) ? parse(Int64, c) : 0 for c in names_]
    all(>(0), codes) || (codes = collect(1:length(names_)))
    d = Dict(zip(names_, codes))
    return (; sample, id = [d[c] for c in cond], event_id = names_ .=> codes)
end

# file(s) with the epochs of an object, see export_fiff()
function _fiff_export_epochs(
    obj::NA.NEURO;
    file_name::String,
    rejected::Bool,
    locs_unit::Symbol,
    split_size::Real,
    overwrite::Bool,
)::Vector{String}
    # epochs without the average (epoch 1 of ERP/ERF)
    single = (datatype(obj) in ("erp", "erf") ? 2 : 1):nepochs(obj)
    isempty(single) && throw(
        ArgumentError("OBJ contains only the average, no single epochs."),
    )
    tbl = _epochs_table(obj)
    drop = rejected ? falses(length(single)) : Vector{Bool}(tbl[single, :reject])
    ep = single[.!drop]
    isempty(ep) && throw(
        ArgumentError("All epochs are rejected; to export them use rejected = true."),
    )
    any(drop) && _info("$(count(drop)) rejected epoch$(_pl(count(drop))) not exported")
    tbl = tbl[ep, :]

    p = _fiff_export_info(obj, locs_unit)
    fs = p.sr
    l = epoch_len(obj)
    first_samp = round(Int64, obj.epoch_time[1] * fs)
    ev = _fiff_epoch_events(tbl, fs, l, first_samp, p.first_samp)
    event_id = join(["$k:$v" for (k, v) in ev.event_id], ";")

    # epochs table as metadata; onsets from the start of the acquisition, as the events
    md = copy(tbl)
    md[!, :onset] = md[!, :onset] .+ p.first_samp / fs
    metadata = JSON.json([
        NamedTuple(Symbol(c) => _fiff_json_val(r[c]) for c in names(md)) for
        r in eachrow(md)
    ])

    # markers of the exported epochs: at the times of the events; markers in the shared part
    # of overlapping epochs are written once
    mrk = obj.markers
    pos = Dict(e => k for (k, e) in enumerate(ep))
    m_ep = [t2s(t, fs) for t in mrk[!, :start]]
    m_ep = (m_ep .- 1) .÷ l .+ 1
    m_idx = Int64[]
    onset = Float64[]
    seen = Set{Any}()
    for i in axes(mrk, 1)
        haskey(pos, m_ep[i]) || continue
        k = pos[m_ep[i]]
        t =
            (ev.sample[k] + first_samp) / fs + mrk[i, :start] - (m_ep[i] - 1) * l / fs
        key = (
            round(Int64, t * fs),
            [string(mrk[i, c]) for c in names(mrk) if c != "start"],
        )
        key in seen && continue
        push!(seen, key)
        push!(m_idx, i)
        push!(onset, t)
    end
    ord = sortperm(onset)
    an = _fiff_export_annotations(mrk[m_idx[ord], :], p.clabels; onset = onset[ord])

    # numbers of the exported epochs and reasons for dropping the others (MNE-Python; epochs
    # in the other parts of a split file: "IGNORED")
    selection = findall(!, drop) .- 1
    drop_log(idx) = JSON.json([
        drop[k] ? ["REJECTED"] : (k - 1) in selection[idx] ? String[] : ["IGNORED"] for
        k in eachindex(drop)
    ])

    bytes_per_ep = 4 * p.ch_n * l
    limit = floor(Int64, split_size * 1024^3) - 4096
    est =
        p.est_size + an.est_size + ncodeunits(event_id) + ncodeunits(metadata) +
        16 * length(drop) + 16 * length(ep) + 1024
    max_ep = max(1, (limit - est) ÷ bytes_per_ep)
    max_ep * bytes_per_ep < typemax(Int32) - 1024 ||
        throw(ArgumentError("The epochs are too long for a FIFF file (over 2 GB)."))
    n_parts = cld(length(ep), max_ep)
    part_names = _fiff_part_names(file_name, n_parts, overwrite)
    ids = _fiff_new_ids()
    tag(s) = _find_fiff_tag(s)
    blk(s) = _find_fiff_block(s)

    for part = 1:n_parts
        idx = ((part - 1) * max_ep + 1):min(part * max_ep, length(ep))
        md_part =
            n_parts == 1 ? metadata :
            JSON.json([
                NamedTuple(Symbol(c) => _fiff_json_val(r[c]) for c in names(md)) for
                r in eachrow(md[idx, :])
            ])
        _fiff_write_measurement(part_names[part], obj, p, ids) do io
            _fiff_start_block(io, blk("processed_data"))
            _fiff_start_block(io, blk("mne_epochs"))
            _fiff_write_annotations(io, an)

            # events: sample, previous value, ID
            _fiff_start_block(io, blk("mne_events"))
            _fiff_write_int(
                io,
                tag("mne_event_list"),
                reduce(vcat, [[ev.sample[k], 0, ev.id[k]] for k in idx]),
            )
            _fiff_write_string(io, tag("description"), event_id)
            _fiff_end_block(io, blk("mne_events"))

            _fiff_start_block(io, blk("mne_metadata"))
            _fiff_write_string(io, tag("description"), md_part)
            _fiff_end_block(io, blk("mne_metadata"))

            _fiff_write_int(io, tag("first_sample"), first_samp)
            _fiff_write_int(io, tag("last_sample"), first_samp + l - 1)
            _fiff_write_float(io, tag("mne_epochs_raw_sfreq"), fs)
            _fiff_write_epochs(io, tag("epoch"), obj.data, ep[idx], p.scale)
            _fiff_write_string(io, tag("mne_epochs_drop_log"), drop_log(idx))
            _fiff_write_int(io, tag("mne_epochs_selection"), selection[idx])
            part < n_parts && _fiff_write_ref(io, 2, part_names[part + 1], part)

            _fiff_end_block(io, blk("mne_epochs"))
            return _fiff_end_block(io, blk("processed_data"))
        end
    end

    return part_names
end
