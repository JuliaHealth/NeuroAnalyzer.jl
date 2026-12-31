export info

# ------------------------------------------------------------------------------
# info(): summaries of NEURO objects, of their elements and of the other structures
# ------------------------------------------------------------------------------

# elements of a NEURO object described by info(obj, element)
const _INFO_ELEMENTS =
    [:header, :channels, :epochs, :markers, :locs, :data, :stats, :history]

# markers of the same type and value are one row of info(obj, :markers); at most this number
const _INFO_ROWS = 50

# names of the NIRS channel types
const _INFO_NIRS_TYPES = Dict(
    "nirs_int" => "intensity",
    "nirs_ac" => "AC amplitude",
    "nirs_ph" => "phase",
    "nirs_od" => "optical density",
    "nirs_hbo" => "HbO",
    "nirs_hbr" => "HbR",
    "nirs_hbt" => "HbT",
    "nirs_aux" => "auxiliary",
)

# structures other than NEURO and HEADER
const _INFO_STRUCTS = Union{
    NA.STUDY, NA.DIPOLE, NA.MRI, NA.SURFACE, NA.BEM, NA.SOURCESPACE, NA.NOISECOV,
    NA.FORWARD, NA.SOURCEESTIMATE, NA.INVERSE, NA.NIBSMONTAGE, NA.NIBSCOIL,
    NA.NIBSPROTOCOL, NA.RECORDER, NA.EXPERIMENT, NA.TESTWINDOW, NA.TESTSOUND,
    NA.TESTCONTROL, NA.BIN,
}

# ------------------------------------------------------------------------------
# formatting
# ------------------------------------------------------------------------------

# line "label: value", labels aligned to the right; next lines of the value are indented
_info_line(label::AbstractString, value) =
    println(lpad(label, 23), ": ", replace(string(value), "\n" => "\n" * " "^25))

_info_r(x::Real)::String =
    x isa Integer ? string(x) :
    isinteger(x) && abs(x) < 1e9 ? string(Int64(x)) :
    string(round(x; sigdigits = 4))

# range of finite values, e.g. "0.1 – 40"; one value if they are the same
function _info_range(x)::String
    v = Base.filter(isfinite, x)
    isempty(v) && return "unknown"
    lo, hi = extrema(v)
    return lo == hi ? _info_r(lo) : "$(_info_r(lo)) – $(_info_r(hi))"
end

# numbers of the values in the order of their appearance, e.g. "EEG: 19, EOG: 2"
_info_counts(x)::String = join(["$v: $(count(==(v), x))" for v in unique(x)], ", ")

# table without the types of the columns; missing values and NaN are empty
function _info_table(df::DataFrame)::Nothing
    d = DataFrame([
        c => [
            (ismissing(x) || (x isa AbstractFloat && isnan(x))) ? "" : x for x in df[!, c]
        ] for
        c in names(df)
    ])
    println(
        sprint(
            (io, x) -> show(
                io, x;
                summary = false, eltypes = false, show_row_number = false,
                allrows = true,
                allcols = true, truncate = 200,
            ), d,
        ),
    )
    return nothing
end

# value of a header field: long arrays are described by their size; "": not shown
function _info_value(v)::String
    v isa Bool && return v ? "yes" : "no"
    (isnothing(v) || ismissing(v) || v isa Function || v isa Ptr) && return ""
    v isa AbstractFloat && return _info_r(v)
    v isa DataFrame && return "table, $(DataFrames.nrow(v)) × $(DataFrames.ncol(v))"
    if v isa AbstractDict
        isempty(v) && return ""
        k = sort!(string.(collect(keys(v))))
        return length(k) > 8 ? "$(length(k)) fields" : "fields $(join(k, ", "))"
    end
    if v isa AbstractArray || v isa Tuple
        isempty(v) && return ""
        if (v isa Tuple || v isa AbstractVector) && length(v) <= 6 &&
           all(x -> x isa Union{Number, AbstractString, Symbol}, v)
            return join([x isa Bool ? string(x) : _info_value(x) for x in v], ", ")
        end
        return v isa Tuple ? "$(length(v)) values" : "$(join(size(v), " × ")) values"
    end
    s = v isa AbstractString ? strip(v) : sprint(show, v)
    return length(s) > 200 ? first(s, 200) * "…" : String(s)
end

# all fields of a header dictionary that are not empty
function _info_dict(d::AbstractDict; skip = Symbol[])::Nothing
    for k in sort!(collect(keys(d)); by = string)
        Symbol(k) in skip && continue
        v = _info_value(d[k])
        isempty(v) || _info_line(string(k), v)
    end
    return nothing
end

# numbered steps of the history
function _info_history(h::Vector{String})::Nothing
    isempty(h) && println("History: none")
    isempty(h) || println("History:")
    n = ndigits(length(h)) + 1
    for (i, s) in enumerate(h)
        println(lpad(i, n), ". ", replace(s, "\n" => "\n" * " "^(n + 2)))
    end
    return nothing
end

# ------------------------------------------------------------------------------
# header
# ------------------------------------------------------------------------------

function _info_header(h::NA.HEADER)::Nothing
    println("Subject:")
    s = h.subject
    for (k, l) in (
        (:id, "ID"), (:first_name, "First name"), (:middle_name, "Middle name"),
        (:last_name, "Last name"), (:group, "Group"), (:handedness, "Handedness"),
        (:head_circumference, "Head circumference"),
        (:nasion_inion, "Nasion-inion"), (:tragus_tragus, "Tragus-tragus"),
        (:weight, "Weight"), (:height, "Height"),
    )
        v = get(s, k, "")
        # (-1: not known)
        v isa Real && v < 0 && continue
        t = _info_value(v)
        isempty(t) && continue
        u = k in (:head_circumference, :nasion_inion, :tragus_tragus) ? " cm" : ""
        _info_line(l, t * u)
    end
    println()
    println("Recording:")
    _info_dict(h.recording)
    isempty(h.notes) || println("\nNotes:\n", h.notes)
    return nothing
end

Base.show(io::IO, h::NA.HEADER) = print(
    io,
    "HEADER($(uppercase(string(get(h.recording, :data_type, "?")))), " *
    "$(length(get(h.recording, :label, []))) ch)",
)

# the subject is described by the ID only (no personal data)
function Base.show(io::IO, ::MIME"text/plain", h::NA.HEADER)
    rec = h.recording
    println(io, "NeuroAnalyzer HEADER ($(uppercase(string(get(rec, :data_type, "?")))))")
    id = string(get(h.subject, :id, ""))
    println(io, "  subject: $(isempty(id) ? "unknown" : id)")
    println(io, "  channels: $(length(get(rec, :label, [])))")
    print(io, "  recording: $(length(rec)) fields")
    isempty(h.notes) ||
        print(io, "\n  notes: $(replace(h.notes, "\n" => "\n" * " "^9))")
    return nothing
end

# general part of info(obj): the parameters of the data types are in their own sections
function _print_header(obj::NA.NEURO)::Nothing
    rec = obj.header.recording
    subj = obj.header.subject
    _info_line("Data type", _datatype_label(obj))
    _info_line("File format", rec[:file_type])
    _info_line("Source file", rec[:file_name])
    _info_line("Memory size [MB]", round(Base.summarysize(obj) / 1024^2; digits = 2))

    name = strip("$(subj[:first_name]) $(subj[:last_name])")
    id = string(subj[:id])
    _info_line("Subject", isempty(id) ? name : isempty(name) ? id : "$id: $name")
    for (d, k, l) in
        ((subj, :group, "Group"), (rec, :session, "Session"), (rec, :run, "Run"))
        v = string(get(d, k, ""))
        isempty(v) || _info_line(l, v)
    end

    _info_line("Recording", rec[:recording])
    _info_line("Recording date", rec[:recording_date])
    _info_line("Recording time", rec[:recording_time])
    isempty(obj.header.notes) || _info_line("Notes", obj.header.notes)
    _info_line("Sampling rate (Hz)", sr(obj))
    _info_line("Signal length [samples]", signal_len(obj))
    _info_line("Signal length [seconds]", round(signal_len(obj) / sr(obj); digits = 4))
    _info_line("Number of channels", nchannels(obj))
    _info_line("Channel types", _info_counts(uppercase.(rec[:channel_type])))

    if !(datatype(obj) in ["sensors", "eda"])
        cond = epoch_conditions(obj)
        _info_line("Epoch conditions", isempty(cond) ? "none" : join(cond, ", "))
        _info_line("Number of epochs", nepochs(obj))
        _info_line("Epoch length [samples]", epoch_len(obj))
        _info_line("Epoch length [seconds]", round(epoch_len(obj) / sr(obj); digits = 4))
        _info_line("Markers", _has_markers(obj) ? "yes" : "no")
        _info_line("Channel locations", _info_locs_coord(obj))
    end
    return nothing
end

# are the locations known? (importers add rows of zeros for channels without locations)
_locs_known(obj::NA.NEURO)::Bool = any(
    c -> any(x -> !ismissing(x) && isfinite(x) && x != 0, obj.locs[!, c]),
    (:loc_radius, :loc_x, :loc_y, :loc_z),
)

# channels with a location; NIRS optical channels: locations of the source and the detector
function _ch_has_loc(obj::NA.NEURO)::Vector{Bool}
    _locs_known(obj) || return fill(false, nchannels(obj))
    rec = obj.header.recording
    ll = Set(string.(obj.locs[!, :label]))
    k = Bool[l in ll for l in labels(obj)]
    n_opt = _nirs_n_opt(rec)
    for c = 1:n_opt
        s, d = rec[:optode_pairs][c, :]
        k[c] = s > 0 && d > 0 && rec[:src_labels][s] in ll && rec[:det_labels][d] in ll
    end
    return k
end

# locations: "no" or "yes" with the coordinate system and the unit
function _info_locs_coord(obj::NA.NEURO)::String
    _locs_known(obj) || return "no"
    lc = locs_coord(obj)
    u = isempty(lc.unit) ? "unit unknown" : lc.guessed ? "$(lc.unit) (guessed)" : lc.unit
    return "yes ($(isempty(lc.system) ? u : "$(lc.system), $u"))"
end

# ------------------------------------------------------------------------------
# channels
# ------------------------------------------------------------------------------

# table of the channels `ch`; `full`: also filters and the parameters of the sensors
function _channels_df(obj::NA.NEURO, ch::Vector{Int64}; full::Bool = false)::DataFrame
    rec = obj.header.recording
    n = nchannels(obj)
    df = DataFrame(
        :ch => ch,
        :label => rec[:label][ch],
        :type => uppercase.(rec[:channel_type][ch]),
        :unit => rec[:unit][ch],
        :bad => Vector{Bool}(rec[:bad_channel][ch]),
    )
    # NIRS optical channels (the first channels, described by optode pairs)
    n_opt = _nirs_n_opt(rec)
    n_opt > 0 && (df[!, "wavelength [nm]"] = [_ch_wavelength(rec, c) for c in ch])
    imp = _ch_impedance(obj)
    any(!isnan, imp) && (df[!, "impedance [kΩ]"] = round.(imp[ch]; digits = 1))
    full || return df

    for (k, l) in ((:highpass, "high-pass [Hz]"), (:lowpass, "low-pass [Hz]"))
        haskey(rec, k) && length(rec[k]) == n && (df[!, l] = Float64.(rec[k][ch]))
    end
    haskey(rec, :notch) && length(rec[:notch]) == n &&
        (df[!, "notch [Hz]"] = [join(_info_r.(x), ", ") for x in rec[:notch][ch]])
    for (k, l, d) in (
        (:transducers, "transducer", ""), (:gain, "gain", 1.0), (:coil_type, "coil", ""),
    )
        _rec_has_ch_field(rec, k, n) && any(!=(d), rec[k]) && (df[!, l] = rec[k][ch])
    end
    df[!, "location"] = _ch_has_loc(obj)[ch]
    return df
end

# wavelength of a NIRS optical channel; NaN: none
_ch_wavelength(rec::Dict, ch::Int64)::Float64 =
    ch <= _nirs_n_opt(rec) && rec[:wavelength_index][ch] > 0 ?
    Float64(rec[:wavelengths][rec[:wavelength_index][ch]]) : NaN

# one line about a channel, e.g. for a click on its label in a plot
function _channel_info(obj::NA.NEURO, ch::Int64)::String
    rec = obj.header.recording
    s =
        " ch: $(rpad(string(ch), 4))" *
        " label: $(rpad(rec[:label][ch], 8))" *
        " type: $(rpad(uppercase(rec[:channel_type][ch]), 8))" *
        " unit: $(rpad(rec[:unit][ch], 8))" *
        " bad: $(rec[:bad_channel][ch])"
    wl = _ch_wavelength(rec, ch)
    isnan(wl) || (s *= " wavelength: $wl nm")
    imp = _ch_impedance(obj)[ch]
    isnan(imp) || (s *= " impedance: $(round(imp; digits = 1)) kΩ")
    return s
end

function _info_channels(obj::NA.NEURO, ch::Vector{Int64}, full::Bool)::Nothing
    rec = obj.header.recording
    bad = ch[Vector{Bool}(rec[:bad_channel][ch])]
    _info_line("Number of channels", length(ch))
    _info_line("Channel types", _info_counts(uppercase.(rec[:channel_type][ch])))
    _info_line("Bad channels", isempty(bad) ? "none" : join(labels(obj)[bad], ", "))
    println()
    return _info_table(_channels_df(obj, ch; full = full))
end

# ------------------------------------------------------------------------------
# epochs, markers, locations, data
# ------------------------------------------------------------------------------

_info_window(obj::NA.NEURO)::String =
    "$(_info_r(round(obj.epoch_time[1]; digits = 4))) to " *
    "$(_info_r(round(obj.epoch_time[end]; digits = 4)))"

# epoch metadata with the numbers of the epochs
_epochs_df(obj::NA.NEURO)::DataFrame =
    DataFrames.insertcols(_epochs_table(obj), 1, :epoch => 1:nepochs(obj); copycols = true)

function _info_epochs(obj::NA.NEURO, full::Bool)::Nothing
    n = nepochs(obj)
    avg = _is_avg(obj)
    _info_line(
        "Number of epochs",
        avg ? "$n (epoch 1: average, single epochs: $(n - 1))" : n,
    )
    _info_line("Epoch length [samples]", epoch_len(obj))
    _info_line("Epoch length [seconds]", round(epoch_len(obj) / sr(obj); digits = 4))
    _info_line("Epoch time [seconds]", _info_window(obj))
    tbl = _epochs_table(obj)
    avg && (tbl = tbl[2:end, :])
    DataFrames.nrow(tbl) == 0 && return nothing

    n > 1 && _info_line("Rejected epochs", count(tbl[!, :reject]))
    src = Base.filter(!isempty, unique(string.(tbl[!, :source])))
    isempty(src) || _info_line("Source", join(src, ", "))
    on = Base.filter(!isnan, Float64.(tbl[!, :onset]))
    isempty(on) || _info_line("Onsets [seconds]", _info_range(on))
    ex = setdiff(names(tbl), ["condition", "source", "reject", "onset"])
    isempty(ex) || _info_line("Other columns", join(ex, ", "))
    # rejected epochs and their artifacts: by condition
    if n > 1 && (any(tbl[!, :reject]) || _conditions(tbl) != [""])
        println()
        df = _artifacts_by_condition(tbl)
        df[!, :condition] = [isempty(c) ? "(none)" : c for c in df.condition]
        _info_table(df)
    end
    if full
        println()
        _info_table(_epochs_df(obj))
    end
    return nothing
end

# markers with their numbers
_markers_df(obj::NA.NEURO)::DataFrame = DataFrames.insertcols(
    obj.markers, 1, :n => 1:DataFrames.nrow(obj.markers); copycols = true,
)

function _info_markers(obj::NA.NEURO, full::Bool)::Nothing
    m = obj.markers
    n = DataFrames.nrow(m)
    _info_line("Number of markers", n)
    n == 0 && return nothing
    ex = _marker_extra_cols(m)
    isempty(ex) || _info_line("Other columns", join(string.(ex), ", "))
    df = DataFrames.combine(
        DataFrames.groupby(m, [:type, :value]; sort = false),
        DataFrames.nrow => :n,
        :start => (x -> round(minimum(x); digits = 3)) => "first [s]",
        :start => (x -> round(maximum(x); digits = 3)) => "last [s]",
        :length => (x -> _info_range(round.(x; digits = 3))) => "length [s]",
    )
    println()
    _info_table(first(df, _INFO_ROWS))
    k = DataFrames.nrow(df) - _INFO_ROWS
    k > 0 && println("… and $k more; list of all markers: full = true")
    if full
        println()
        d = _markers_df(obj)
        d[!, :start] = round.(d.start; digits = 3)
        d[!, :length] = round.(d.length; digits = 3)
        d[!, :channel] = [isempty(c) ? "all" : _mrk_ch_str(c) for c in d.channel]
        _info_table(DataFrames.rename!(d, :start => "start [s]", :length => "length [s]"))
    end
    return nothing
end

# locations of the channels `ch`
function _locs_df(obj::NA.NEURO, ch::Union{String, Vector{String}, Regex})::DataFrame
    ch == "all" && return copy(obj.locs)
    l = lowercase.(labels(obj)[get_channel(obj; ch = ch)])
    d = obj.locs[in(l).(lowercase.(obj.locs[!, :label])), :]
    DataFrames.nrow(d) > 0 || throw(ArgumentError("The channels have no locations."))
    return d
end

function _info_locs(obj::NA.NEURO, full::Bool)::Nothing
    _info_line("Channel locations", _info_locs_coord(obj))
    _locs_known(obj) || return nothing
    rec = obj.header.recording
    _info_line("Number of locations", DataFrames.nrow(obj.locs))
    # NIRS: the locations are those of the optodes
    _nirs_n_opt(rec) > 0 && _info_line(
        "Optodes",
        "$(count(in(rec[:optode_labels]), obj.locs[!, :label])) of $(length(rec[:optode_labels]))",
    )
    ch = findall(in(_SIGNAL_CH_TYPES), rec[:channel_type])
    if !isempty(ch)
        no = labels(obj)[ch[.!_ch_has_loc(obj)[ch]]]
        _info_line("Signal channels", "$(length(ch) - length(no)) of $(length(ch))")
        isempty(no) || _info_line("Without a location", join(no, ", "))
    end
    for (c, l) in ((:loc_x, "x (left – right)"), (:loc_y, "y (back – front)"),
        (:loc_z, "z (bottom – top)"))
        _info_line(l, _info_range(obj.locs[!, c]))
    end
    if full
        println()
        _info_table(obj.locs)
    end
    return nothing
end

# signals of the channels `ch`: samples of all epochs (rows), time and channels (columns)
function _signals_df(obj::NA.NEURO, ch::Vector{Int64})::DataFrame
    # (channels × samples × epochs) → (samples of all epochs × channels)
    data = permutedims(reshape(@view(obj.data[ch, :, :]), length(ch), :))
    return DataFrame(hcat(obj.time_pts, data), ["time"; labels(obj)[ch]])
end

# statistics of the samples `x` and the differences `d` of consecutive samples (finite values
# only; NaN: no such values), the number of samples that are not finite is the last one; the
# deviation from the mean, which needs the other channels or epochs, is added later
const _SIGNAL_STATS = (
    :mean, :sd, :min, :Q1, :median, :Q3, :max, :range, :rms, :skewness, :kurtosis,
    :mean_diff, :max_diff, :dev_mean,
)

function _signal_stats(x::AbstractArray{Float64}, d::AbstractArray{Float64})
    xf = Base.filter(isfinite, vec(x))
    df = Base.filter!(isfinite, abs.(vec(d)))
    rms = isempty(xf) ? NaN : sqrt(mean(abs2, xf))
    s = _descriptives!(xf)
    md, xd = isempty(df) ? (NaN, NaN) : (mean(df), maximum(df))
    return (
        s.mean, s.sd, s.min, s.Q1, s.median, s.Q3, s.max, s.max - s.min, rms, s.skewness,
        s.kurtosis, md, xd, NaN, length(x) - length(xf),
    )
end

# mean of the finite values
_mean_finite(x)::Float64 = (y = Base.filter(isfinite, vec(x)); isempty(y) ? NaN : mean(y))

# statistics of the channels `ch`: of each channel over all epochs (`by = :channel`), of each
# epoch over all channels (`:epoch`) or of each channel in each epoch (`:both`; the channels
# vary fastest)
function _stats_df(
    obj::NA.NEURO,
    ch::Vector{Int64};
    by::Symbol = :channel,
    exclude_bad_segments::Bool = false,
)::DataFrame
    x = _seg_data(obj, ch, exclude_bad_segments)
    d = _seg_diff(obj, ch, exclude_bad_segments)
    nch, nep = length(ch), nepochs(obj)

    # channels (positions in `ch`) and epochs of each row
    rows = if by === :channel
        [(i, Colon()) for i = 1:nch]
    elseif by === :epoch
        [(Colon(), i) for i = 1:nep]
    else
        vec([(i, j) for i = 1:nch, j = 1:nep])
    end
    st = zeros(length(rows), length(_SIGNAL_STATS) + 1)
    Threads.@threads for i in eachindex(rows)
        c, e = rows[i]
        st[i, :] .= _signal_stats(@view(x[c, :, e]), @view(d[c, :, e]))
    end

    # channels and epochs
    df = DataFrame()
    by === :channel || (df[!, :epoch] = by === :epoch ? collect(1:nep) : last.(rows))
    if by !== :epoch
        rec = obj.header.recording
        k = ch[first.(rows)]
        df[!, :ch] = k
        df[!, :label] = labels(obj)[k]
        df[!, :type] = uppercase.(rec[:channel_type][k])
        df[!, :unit] = rec[:unit][k]
    end
    for (i, k) in enumerate(_SIGNAL_STATS)
        df[!, k] = st[:, i]
    end
    df[!, :nan] = Int64.(st[:, end])

    # deviation from the mean of all epochs, or of the channels of the same type (in the same
    # epoch)
    if by === :epoch
        df[!, :dev_mean] = df.mean .- _mean_finite(x)
    else
        g = by === :both ? [:epoch, :type, :unit] : [:type, :unit]
        for r in DataFrames.groupby(df, g)
            r[!, :dev_mean] = r.mean .- _mean_finite(r.mean)
        end
    end
    return df
end

function _info_data(obj::NA.NEURO, ch::Vector{Int64})::Nothing
    _info_line("Size", "$(join(size(obj.data), " × ")) (channels × samples × epochs)")
    _info_line("Memory size [MB]", round(sizeof(obj.data) / 1024^2; digits = 2))
    df = _stats_df(obj, ch)
    nn = df[df.nan .> 0, :]
    _info_line(
        "NaN or Inf values",
        isempty(nn) ? "none" : "$(sum(nn.nan)) (channels: $(join(nn.label, ", ")))",
    )
    flat = df[df.range .== 0, :label]
    _info_line("Flat channels", isempty(flat) ? "none" : join(flat, ", "))
    println()
    lim(f, x) = (v = Base.filter(!isnan, x); isempty(v) ? NaN : round(f(v); sigdigits = 4))
    return _info_table(
        DataFrames.combine(
            DataFrames.groupby(df, [:type, :unit]; sort = false),
            DataFrames.nrow => :channels,
            :min => (x -> lim(minimum, x)) => :min,
            :max => (x -> lim(maximum, x)) => :max,
        ),
    )
end

function _info_stats(
    obj::NA.NEURO,
    ch::Vector{Int64};
    by::Symbol,
    exclude_bad_segments::Bool,
    full::Bool,
)::Nothing
    df = _stats_df(obj, ch; by, exclude_bad_segments)
    full || DataFrames.select!(df, DataFrames.Not([:mean_diff, :max_diff, :dev_mean]))
    for k in intersect(_SIGNAL_STATS, propertynames(df))
        df[!, k] = round.(df[!, k]; sigdigits = 4)
    end
    return _info_table(df)
end

# ------------------------------------------------------------------------------
# parameters of the data types
# ------------------------------------------------------------------------------

# channels described in the section of the data type
function _info_type_ch(obj::NA.NEURO, type::String)::Vector{Int64}
    ct = obj.header.recording[:channel_type]
    dt = datatype(obj)
    # the average, and recordings of sensors: all channels
    type in ("avg", "tpt") && return dt == type ? collect(eachindex(ct)) : Int64[]
    type == "sensors" && dt == "sensors" && return collect(eachindex(ct))
    # (sensors of a TPT recording are described there)
    type == "sensors" && dt == "tpt" && return Int64[]
    type == "nirs" && return findall(startswith("nirs"), ct)
    return findall(in([_ch_types_expand(type); type]), ct)
end

# data types with a section: the average first
_info_types(obj::NA.NEURO)::Vector{String} = [
    t for t in ["avg"; Base.filter(!=("avg"), _DATA_TYPES)] if
    !isempty(_info_type_ch(obj, t))
]

# filters of the channels
function _info_filters(rec::Dict, ch::Vector{Int64})::Nothing
    n = length(rec[:label])
    all(k -> haskey(rec, k) && length(rec[k]) == n, (:lowpass, :highpass, :notch)) ||
        return nothing
    nyq = rec[:sampling_rate] / 2
    s = String[]
    hp, lp = rec[:highpass][ch], rec[:lowpass][ch]
    any(>(0), hp) && push!(s, "high-pass $(_info_range(hp)) Hz")
    any(<(nyq), lp) && push!(s, "low-pass $(_info_range(lp)) Hz")
    nt = sort!(unique(reduce(vcat, rec[:notch][ch]; init = Float64[])))
    isempty(nt) || push!(s, "notch $(join(_info_r.(nt), ", ")) Hz")
    _info_line("Filters", isempty(s) ? "none" : join(s, ", "))
    return nothing
end

function _info_nbad(rec::Dict, ch::Vector{Int64})::String
    b = count(rec[:bad_channel][ch])
    return "$(length(ch))$(b > 0 ? " ($b bad)" : "")"
end

# EEG, ECoG, sEEG, iEEG, CSD
function _info_eeg(obj::NA.NEURO, ch::Vector{Int64}, type::String)::Nothing
    rec = obj.header.recording
    _info_line("Channels", _info_nbad(rec, ch))
    if type in ("ecog", "seeg", "ieeg")
        # contacts of each electrode: labels without the number, e.g. "LA1" (also "LA1-LA2")
        m = [match(r"^(.*?[^\d\s_-])[\s_-]*\d+", l) for l in rec[:label][ch]]
        e = String[x[1] for x in m if !isnothing(x)]
        Base.filter!(x -> count(==(x), e) > 1, e)
        isempty(e) || _info_line("Electrodes (contacts)", _info_counts(e))
    end
    ref = string(get(rec, :reference, ""))
    _info_line("Reference type", isempty(ref) ? "unknown" : ref)
    if _rec_has_ch_field(rec, :transducers, nchannels(obj))
        t = Base.filter(!isempty, unique(strip.(string.(rec[:transducers][ch]))))
        isempty(t) || _info_line("Transducers", join(t, ", "))
    end
    imp = Base.filter(!isnan, _ch_impedance(obj)[ch])
    isempty(imp) || _info_line(
        "Impedance [kΩ]",
        "median $(_info_r(median(imp))), range $(_info_range(imp)) ($(length(imp)) of $(length(ch)) channels)",
    )
    haskey(rec, :line_frequency) && _info_line("Line frequency", _info_line_frq(rec))
    return _info_filters(rec, ch)
end

_info_line_frq(rec::Dict)::String =
    rec[:line_frequency] > 0 ? "$(_info_r(rec[:line_frequency])) Hz" : "unknown"

function _info_meg(obj::NA.NEURO, ch::Vector{Int64})::Nothing
    rec = obj.header.recording
    ct = rec[:channel_type]
    mag = ch[ct[ch] .== "mag"]
    grad = ch[ct[ch] .== "grad"]
    isempty(mag) || _info_line("Magnetometers", _info_nbad(rec, mag))
    if !isempty(grad)
        s = _info_nbad(rec, grad)
        if _rec_has_ch_field(rec, :coil_type, nchannels(obj))
            k = [
                c == "pgrad" ? "planar" : c == "agrad" ? "axial" : "" for
                c in rec[:coil_type][grad]
            ]
            any(!isempty, k) &&
                (s *= ", $(join(Base.filter(!isempty, unique(k)), " and "))")
        end
        _info_line("Gradiometers", s)
    end
    _info_line(
        "Sensor geometry",
        _rec_has_ch_field(rec, :coil_loc, nchannels(obj)) ? "yes" : "no",
    )
    _info_line(
        "Head position",
        isempty(get(rec, :dev_head_t, [])) ? "unknown" : "known (device → head transform)",
    )
    o = get(rec, :head_origin, Float64[])
    isempty(o) || _info_line("Head origin [mm]", join(_info_r.(1000 .* o), ", "))
    fr = get(get(rec, :hpi, Dict()), :freqs, Float64[])
    isempty(fr) ||
        _info_line("HPI coils", "$(length(fr)) ($(join(_info_r.(fr), ", ")) Hz)")
    ssp = get(rec, :ssp_labels, String[])
    _info_line("SSP projections", isempty(ssp) ? "none" : join(ssp, ", "))
    get(rec, :maxshield, false) &&
        _info_line("MaxShield", "yes (Maxwell filtering is required)")
    sss = get(rec, :tsss, false) ? "tSSS" : get(rec, :sss, false) ? "SSS" : "no"
    si = get(rec, :sss_info, Dict())
    if sss != "no" && !isempty(si)
        haskey(si, :rank) && (sss *= ", rank $(si[:rank])")
        get(si, :movement_compensation, false) && (sss *= ", movement compensation")
    end
    _info_line("Maxwell filtering", sss)
    t0 = get(rec, :first_time, 0.0)
    t0 > 0 && _info_line("First sample [seconds]", "$(_info_r(t0)) after the start")
    haskey(rec, :line_frequency) && _info_line("Line frequency", _info_line_frq(rec))
    return _info_filters(rec, ch)
end

function _info_nirs(obj::NA.NEURO, ch::Vector{Int64})::Nothing
    rec = obj.header.recording
    ct = rec[:channel_type][ch]
    _info_line("Channels", _info_nbad(rec, ch))
    _info_line(
        "Signals",
        _info_counts([
            get(_INFO_NIRS_TYPES, t, replace(t, r"^nirs_" => "", "_" => " ")) for t in ct
        ]),
    )
    wl = get(rec, :wavelengths, Float64[])
    isempty(wl) || _info_line("Wavelengths [nm]", join(_info_r.(wl), ", "))
    _nirs_n_opt(rec) == 0 && return nothing
    _info_line("Sources", length(rec[:src_labels]))
    _info_line("Detectors", length(rec[:det_labels]))
    p = rec[:optode_pairs]
    pairs = unique(Tuple(r) for r in eachrow(p) if all(>(0), r))
    _info_line("Source-detector pairs", length(pairs))
    d, known = _nirs_distance(obj)
    # one value for each pair
    x = [d[findfirst(r -> Tuple(r) == k, collect(eachrow(p)))] for k in pairs]
    Base.filter!(isfinite, x)
    if isempty(x)
        _info_line("Distance", "unknown (no optode locations)")
    else
        u = known ? "mm" : "unit unknown"
        _info_line("Distance", "median $(_info_r(median(x))), range $(_info_range(x)) ($u)")
        known && _info_line("Short pairs (< 15 mm)", count(<(15), x))
    end
    return nothing
end

function _info_mep(obj::NA.NEURO, ch::Vector{Int64})::Nothing
    rec = obj.header.recording
    _info_line("Channels", "$(_info_nbad(rec, ch)): $(join(rec[:label][ch], ", "))")
    tbl = _epochs_table(obj)
    _is_avg(obj) && DataFrames.nrow(tbl) > 1 && (tbl = tbl[2:end, :])
    _is_avg(obj) || _info_line("Pulses", nepochs(obj))
    if "stimulation_intensity" in names(tbl)
        x = collect(skipmissing(tbl[!, :stimulation_intensity]))
        isempty(x) || _info_line(
            "Intensity (pulses)",
            join(["$(_info_r(v))% ($(count(==(v), x)))" for v in sort!(unique(x))], ", "),
        )
    end
    if "coil_type" in names(tbl)
        c = Base.filter(!isempty, unique(string.(skipmissing(tbl[!, :coil_type]))))
        isempty(c) || _info_line("Stimulation coil", join(c, ", "))
    end
    _info_line("Time from pulse [s]", _info_window(obj))
    m = obj.markers
    n = count(==("peak"), m.type)
    n > 0 && _info_line("Peaks in the markers", _info_counts(m.value[m.type .== "peak"]))
    return _info_filters(rec, ch)
end

# EDA, TPT and sensors: channels and units of each type of sensor
function _info_sensors(obj::NA.NEURO, ch::Vector{Int64})::Nothing
    rec = obj.header.recording
    names_ = Dict(
        "accel" => "Accelerometer", "magfld" => "Magnetometer",
        "orient" => "Orientation", "angvel" => "Gyroscope",
        "eda" => "Electrodermal", "sensors" => "Sensors",
    )
    for t in unique(rec[:channel_type][ch])
        c = ch[rec[:channel_type][ch] .== t]
        u = Base.filter(!isempty, unique(rec[:unit][c]))
        l = length(c) > 12 ? "$(length(c)) channels" : join(rec[:label][c], ", ")
        _info_line(
            get(names_, t, uppercase(t)), l * (isempty(u) ? "" : " [$(join(u, ", "))]"),
        )
        if t == "eda"
            x = Base.filter(isfinite, vec(obj.data[c, :, :]))
            isempty(x) || _info_line(
                "Level", "median $(_info_r(median(x))), range $(_info_range(x))",
            )
        end
    end
    return _info_filters(rec, ch)
end

function _info_avg(obj::NA.NEURO)::Nothing
    n = _nave(obj)
    _info_line("Averaged signal", uppercase(_modality(obj)))
    _info_line("Averaged epochs", n > 1 ? n : "unknown")
    tbl = _epochs_table(obj)
    c = string(tbl[1, :condition])
    isempty(c) || _info_line("Condition", c)
    k = nepochs(obj) - 1
    _info_line("Single epochs", k == 0 ? "not in the object" : k)
    if k > 0
        s = tbl[2:end, :]
        cs = Base.filter(!isempty, _conditions(s))
        isempty(cs) || _info_line(
            "Conditions (epochs)",
            join(["$x ($(count(_in_condition(s, x))))" for x in cs], ", "),
        )
        r = count(s[!, :reject])
        r > 0 && _info_line("Rejected epochs", r)
    end
    _info_line("Epoch time [seconds]", _info_window(obj))
    return nothing
end

# parameters of the data type; `title`: with the name of the section
function _info_type(obj::NA.NEURO, type::String; title::Bool = false)::Nothing
    ch = _info_type_ch(obj, type)
    isempty(ch) && throw(
        ArgumentError(
            "OBJ has no $(uppercase(type)) signals (data types: $(join(uppercase.(_info_types(obj)), ", "))).",
        ),
    )
    title && println("$(uppercase(type)):")
    type == "avg" && return _info_avg(obj)
    type == "meg" && return _info_meg(obj, ch)
    type == "nirs" && return _info_nirs(obj, ch)
    type == "mep" && return _info_mep(obj, ch)
    type in _EEG_LIKE_TYPES && return _info_eeg(obj, ch, type)
    return _info_sensors(obj, ch)
end

# ------------------------------------------------------------------------------
# info()
# ------------------------------------------------------------------------------

"""
    info(obj; <keyword arguments>)

Print the summary of a NEURO object: metadata, parameters of its data types and the list of channels.

The object may contain signals of several data types (e.g. MEG and EEG): each of them has its own section (see `info(obj, element)`).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `full::Bool=false`: if `true`, print a detailed report: all channels with their filters and sensors, epochs, markers, channel locations, statistics of the signals and history

# Returns

- `Nothing`

# See also

`info(obj, element)`
"""
function info(obj::NA.NEURO; full::Bool = false)::Nothing
    _print_header(obj)
    for t in _info_types(obj)
        println()
        _info_type(obj, t; title = true)
    end
    println()
    println("Channels:")
    _info_table(_channels_df(obj, collect(1:nchannels(obj)); full = full))
    full || return nothing
    for (e, l) in (
        (:epochs, "Epochs"), (:markers, "Markers"), (:locs, "Channel locations"),
        (:data, "Data"), (:stats, "Statistics"),
    )
        println("\n$l:")
        info(obj, e; full = true)
    end
    println()
    return _info_history(obj.history)
end

"""
    info(obj, element; <keyword arguments>)

Print the summary or the full list of an element of a NEURO object, or the parameters of a data type.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `element::Symbol`: element of the object:
    - `:header`: all fields of the header that are not empty: subject, recording, notes (contains personal data, see `anonymize()`)
    - `:channels`: number of channels of each type, bad channels, list of the channels; `full`: also their filters, transducers, gain and coils, and whether they have a location
    - `:epochs`: number and length of the epochs, conditions or bins, rejected epochs and their artifacts; `full`: also the metadata of each epoch
    - `:markers`: number, first and last time and length of the markers of each type and value; `full`: also the list of all markers
    - `:locs`: coordinate system and unit, channels without a location, extent; `full`: also the location of each channel; `ch`: only the locations of these channels
    - `:data`: size of the signals, NaN values, flat channels, lowest and highest value of each channel type; `df`: the signals, one row per sample (epochs are concatenated), columns `time` (from the start of the recording) and the channels
    - `:stats`: statistics of the samples (see below) of each channel, each epoch or each channel in each epoch (`by`)
    - `:history`: processing steps

  or a data type; the object must contain signals of this type:
    - `:eeg`, `:ecog`, `:seeg`, `:ieeg`, `:csd`: reference, transducers, impedances, line frequency, filters; intracranial recordings: contacts of each electrode
    - `:meg`: magnetometers and gradiometers, sensor geometry, head position, HPI coils, SSP projections, Maxwell filtering, line frequency, filters
    - `:nirs`: signals (e.g. intensity, HbO), wavelengths, sources and detectors, source-detector distances, short pairs
    - `:avg`: averaged signal, number of averaged epochs, single epochs and their conditions, epoch time
    - `:mep`: pulses, stimulation intensities, coil, time from the pulse, peaks in the markers, filters
    - `:eda`, `:tpt`, `:sensors`: channels and units of each type of sensor, level of the electrodermal activity, filters
- `ch::Union{String, Vector{String}, Regex}="all"`: channels (`:channels`, `:locs`, `:data` and `:stats`)
- `by::Symbol=:channel`: rows of `:stats`:
    - `:channel`: each channel, over all epochs
    - `:epoch`: each epoch, over all channels `ch` (they should have the same unit)
    - `:both`: each channel in each epoch (all channels of the first epoch, then of the second one, etc.: `reshape(s.sd, :, nepochs(obj))` is a matrix of channels × epochs)
- `exclude_bad_segments::Bool=NeuroAnalyzer.exclude_bad_segments`: used for `:stats`; if `true`, bad segments (markers of type `"BAD"`) of a continuous signal are not used: their samples are removed, the differences between consecutive samples are computed within the good parts only (default: the `exclude_bad_segments` preference, see `set_exclude_bad_segments()`)
- `full::Bool=false`: if `true`, print also the full list (`:channels`, `:epochs`, `:markers` and `:locs`) or all statistics (`:stats`: also `mean_diff`, `max_diff` and `dev_mean`)
- `df::Bool=false`: if `true`, print nothing and return a data frame: the full list (`:channels`, `:epochs`, `:markers`, `:locs`), the signals (`:data`) or the statistics (`:stats`)

# Returns

- `Nothing`, or `DataFrame` if `df = true`

# Statistics

- `mean`, `sd`, `min`, `Q1`, `median`, `Q3`, `max`: mean, standard deviation, minimum, quartiles and maximum
- `range`: peak-to-peak amplitude (maximum − minimum)
- `rms`: root mean square
- `skewness`, `kurtosis`: skewness (0: symmetric distribution) and excess kurtosis (0: normal distribution)
- `mean_diff`, `max_diff`: mean and largest absolute difference between consecutive samples (large mean: high-frequency noise, large maximum: jumps of the signal)
- `dev_mean`: deviation of the mean from the mean of all channels of the same type (in the same epoch if `by = :both`) or, if `by = :epoch`, of all epochs
- `nan`: number of samples that are NaN or infinite; they are not used

The standard error and the confidence interval of the mean are not calculated: consecutive samples of a signal are correlated, so that they would be much too small.

# See also

`extract_data()`, `export_csv()`, `artifact_table()`, `locs_coord()`, `summary_stats()`

# Examples

```julia
info(eeg, :markers)                 # summary
info(eeg, :markers; full = true)    # all markers
info(eeg, :channels; ch = "Fp1", full = true)
info(eeg, :locs; ch = "Fp1")        # location of a channel
s = info(eeg, :stats; df = true)    # statistics of each channel
s = info(eeg, :stats; ch = "eeg", by = :epoch, df = true) # of each epoch
x = info(eeg, :data; ch = ["Fp1", "Fp2"], df = true) # signals
```
"""
function info(
    obj::NA.NEURO,
    element::Symbol;
    ch::Union{String, Vector{String}, Regex} = "all",
    by::Symbol = :channel,
    exclude_bad_segments::Bool = _exclude_bad_segments(),
    full::Bool = false,
    df::Bool = false,
)::Union{Nothing, DataFrame}
    _check_var(element, [_INFO_ELEMENTS; Symbol.(_DATA_TYPES)], "element")
    sel = element in (:channels, :data, :stats)
    ch == "all" || sel || element === :locs ||
        throw(ArgumentError("ch is used only for :channels, :locs, :data and :stats."))
    _check_var(by, [:channel, :epoch, :both], "by")
    by === :channel || element === :stats ||
        throw(ArgumentError("by is used only for :stats."))
    if sel
        chs = get_channel(obj; ch = ch)
        isempty(chs) && throw(ArgumentError("No channels selected."))
        if element === :stats
            by === :epoch && !allequal(obj.header.recording[:unit][chs]) &&
                _warn(
                    "The channels have different units; use ch to select channels of one type.",
                )
            return df ? _stats_df(obj, chs; by, exclude_bad_segments) :
                   _info_stats(obj, chs; by, exclude_bad_segments, full)
        end
        element === :channels && return df ? _channels_df(obj, chs; full = true) :
               _info_channels(obj, chs, full)
        return df ? _signals_df(obj, chs) : _info_data(obj, chs)
    end
    if df
        element === :epochs && return _epochs_df(obj)
        element === :markers && return _markers_df(obj)
        element === :locs && return _locs_df(obj, ch)
        throw(
            ArgumentError(
                "df may be true for :channels, :epochs, :markers, :locs, :data and :stats only.",
            ),
        )
    end
    element === :header && return _info_header(obj.header)
    element === :epochs && return _info_epochs(obj, full)
    element === :markers && return _info_markers(obj, full)
    element === :locs &&
        return ch == "all" ? _info_locs(obj, full) : _info_table(_locs_df(obj, ch))
    element === :history && return _info_history(obj.history)
    return _info_type(obj, string(element))
end

"""
    info(x; <keyword arguments>)

Print the summary of a NeuroAnalyzer structure: the header of a NEURO object, a study, an MRI, a surface, a head model, a source space, a noise covariance, a forward or inverse solution, source estimates, a dipole, a stimulation montage, coil or protocol, a recorder, an experiment, a test window, sound or control, or a bin.

It contains the summary shown in the REPL, further details, the parameters stored in the header of the structure and its history.

# Arguments

- `x`: `NeuroAnalyzer.HEADER`, `STUDY`, `MRI`, `SURFACE`, `BEM`, `SOURCESPACE`, `NOISECOV`, `FORWARD`, `INVERSE`, `SOURCEESTIMATE`, `DIPOLE`, `NIBSMONTAGE`, `NIBSCOIL`, `NIBSPROTOCOL`, `RECORDER`, `EXPERIMENT`, `TESTWINDOW`, `TESTSOUND`, `TESTCONTROL` or `BIN`
- `full::Bool=false`: if `true`, print also the tables: design of a study, stimuli and conditions of an experiment, trials of a test window

# Returns

- `Nothing`

# See also

`study_overview()`
"""
info(x::NA.HEADER; full::Bool = false)::Nothing = _info_header(x)
function info(x::_INFO_STRUCTS; full::Bool = false)::Nothing
    println(sprint(show, MIME("text/plain"), x))
    _info_details(x)
    if hasfield(typeof(x), :header) &&
       any(k -> k !== :file_name && !isempty(_info_value(x.header[k])), keys(x.header))
        println("\nHeader:")
        _info_dict(x.header; skip = [:file_name])
    end
    full && _info_full(x)
    if hasfield(typeof(x), :history)
        println()
        _info_history(x.history)
    end
    return nothing
end

# ------------------------------------------------------------------------------
# details of the other structures
# ------------------------------------------------------------------------------

_info_details(x)::Nothing = nothing

# tables printed if `full` is true
_info_full(x)::Nothing = nothing

function _info_full(study::NA.STUDY)::Nothing
    println("\nDesign:")
    return _info_table(study.design)
end

function _info_full(w::NA.TESTWINDOW)::Nothing
    DataFrames.nrow(w.trials) == 0 && return nothing
    println("\nTrials:")
    return _info_table(w.trials)
end

function _info_full(e::NA.EXPERIMENT)::Nothing
    for k in sort!(collect(keys(e.stimuli)))
        println("\nStimulus $k:")
        _info_dict(e.stimuli[k])
    end
    for k in sort!(collect(keys(e.conditions)))
        println("\nConditions $k:")
        _info_table(e.conditions[k])
    end
    return nothing
end

function _info_details(study::NA.STUDY)::Nothing
    d = study.design
    DataFrames.nrow(d) == 0 && return nothing
    println()
    _info_table(
        DataFrames.combine(
            DataFrames.groupby(d, [:group, :session]; sort = false),
            :subject => length ∘ unique => :subjects,
            DataFrames.nrow => :recordings,
            :include => count => :included,
        ),
    )
    miss = count(!isfile, study_files(study; all = true))
    miss > 0 && println("\nMissing files: $miss of $(DataFrames.nrow(d))")
    ms = sort!(collect(keys(study.measures)); by = string)
    isempty(ms) && return nothing
    println("\nMeasures:")
    for k in ms
        m = study.measures[k]
        _info_line(
            string(k),
            "$(uppercase(string(m.data_type))), $(length(m.labels)) " *
            (haskey(m, :pairs) ? "pairs" : "channels") *
            ", $(size(m.data, 1)) recordings, conditions: " *
            join([isempty(c) ? "(none)" : c for c in m.conditions], ", "),
        )
    end
    return nothing
end

function _info_details(mri::NA.MRI)::Nothing
    vs = voxel_size(mri)
    println(
        "  field of view: ",
        join(_info_r.(round.(vs .* size(mri.data)[1:3]; digits = 1)), " × "), " mm",
    )
    # direction of each voxel axis
    if mri.frame !== :unknown
        a = mri.affine[1:3, 1:3]
        o = join(
            begin
                k = argmax(abs.(a[:, i]))
                a[k, i] > 0 ? "RAS"[k] : "LPI"[k]
            end for i = 1:3
        )
        println("  orientation: $o")
    end
    println("  values: ", _info_range(mri.data))
    return nothing
end

_info_extent(v::AbstractMatrix)::String =
    join(
        ["$l $(_info_range(round.(v[:, i]; digits = 1)))" for (i, l) in enumerate("xyz")],
        ", ",
    )

function _info_details(srf::NA.SURFACE)::Nothing
    println("  extent [mm]: ", _info_extent(srf.vertices))
    for k in sort!(collect(keys(srf.values)))
        println("  range of $k: ", _info_range(srf.values[k]))
    end
    return nothing
end

function _info_details(bem::NA.BEM)::Nothing
    for (i, s) in enumerate(bem.surfaces)
        println("  extent of layer $i [mm]: ", _info_extent(s.vertices))
    end
    return nothing
end

function _info_details(src::NA.SOURCESPACE)::Nothing
    println("  extent [mm]: ", _info_extent(src.pos))
    return nothing
end

function _info_details(nc::NA.NOISECOV)::Nothing
    sd = sqrt.(max.(LinearAlgebra.diag(nc.cov), 0))
    for t in unique(nc.channel_type)
        i = findall(==(t), nc.channel_type)
        println(
            "  noise SD ($t): median $(_info_r(median(sd[i]))), range $(_info_range(sd[i])) ",
            join(unique(nc.units[i]), ", "),
        )
    end
    return nothing
end

function _info_details(stc::NA.SOURCEESTIMATE)::Nothing
    # magnitude (length of the vector)
    m =
        size(stc.data, 2) == 1 ? abs.(stc.data[:, 1, :]) :
        sqrt.(sum(abs2, stc.data; dims = 2)[:, 1, :])
    all(isnan, m) && return nothing
    v, k = findmax(x -> isnan(x) ? -Inf : x, m)
    println(
        "  largest magnitude: $(_info_r(v))$(isempty(stc.units) ? "" : " $(stc.units)") at ",
        "$(_info_r(stc.time[k[2]])) s, source $(k[1]) $(_show_v(stc.src.pos[k[1], :])) mm",
    )
    return nothing
end

function _info_details(inv::NA.INVERSE)::Nothing
    println("  noise covariance: ", sprint(show, inv.noise_cov))
    println("  singular values: ", _info_range(inv.sing))
    return nothing
end

function _info_details(m::NA.NIBSMONTAGE)::Nothing
    m.type === :tes || return nothing
    i = m.elements.current
    println("  injected current: $(_info_r(sum(x for x in i if x > 0; init = 0.0))) mA")
    println("  sum of the currents: $(_info_r(round(sum(i); digits = 6))) mA")
    return nothing
end

function _info_details(p::NA.NIBSPROTOCOL)::Nothing
    println("\n", sprint(show, MIME("text/plain"), p.montage))
    return _info_details(p.montage)
end

function _info_details(r::NA.RECORDER)::Nothing
    println("  data type: $(uppercase(r.data_type))")
    isempty(r.date) || println("  start: $(r.date)")
    println("  length: ", r.n_max == 0 ? "until stopped" : "$(_info_r(r.n_max / r.fs)) s")
    println("  markers: ", @lock(r.lock, length(r.markers)))
    isempty(r.file_name) || println("  file: $(r.file_name)")
    println()
    _info_table(DataFrame(:label => r.label, :type => uppercase.(r.type), :unit => r.unit))
    return nothing
end

# --- tester ---

Base.show(io::IO, e::NA.EXPERIMENT) =
    print(io, "EXPERIMENT($(repr(e.name)), $(length(e.blocks)) blocks)")

function Base.show(io::IO, ::MIME"text/plain", e::NA.EXPERIMENT)
    println(io, "NeuroAnalyzer EXPERIMENT: $(e.name)")
    println(io, "  blocks: $(length(e.blocks))")
    println(io, "  kinds of trials: $(join(sort!(collect(keys(e.trials))), ", "))")
    println(io, "  stimuli: $(length(e.stimuli))")
    println(io, "  random seed: $(something(e.seed, "new for each run"))")
    print(io, "  file: $(e.file_name)")
    return nothing
end

function _info_details(e::NA.EXPERIMENT)::Nothing
    println("\nBlocks:")
    for (i, b) in enumerate(e.blocks)
        println(
            lpad(i, 3), ". ",
            join(
                [
                    "$k = $(_info_value(b[k]))" for
                    k in sort!(collect(keys(b))) if !isempty(_info_value(b[k]))
                ], ", ",
            ),
        )
    end
    if !isempty(e.stimuli)
        println("\nStimuli:")
        for k in sort!(collect(keys(e.stimuli)))
            _info_line(k, get(e.stimuli[k], "type", "?"))
        end
    end
    if !isempty(e.conditions)
        println("\nConditions:")
        for k in sort!(collect(keys(e.conditions)))
            c = e.conditions[k]
            _info_line(k, "$(DataFrames.nrow(c)) rows: $(join(names(c), ", "))")
        end
    end
    return nothing
end

Base.show(io::IO, w::NA.TESTWINDOW) = print(
    io,
    "TESTWINDOW($(isnothing(w.screen) ? "closed" : "open"), " *
    "$(_info_r(w.refresh_rate)) Hz, $(DataFrames.nrow(w.trials)) trials)",
)

function Base.show(io::IO, ::MIME"text/plain", w::NA.TESTWINDOW)
    println(
        io,
        "NeuroAnalyzer TESTWINDOW ($(isnothing(w.screen) ? "closed" : "open")$(w.aborted ? ", aborted" : ""))",
    )
    println(io, "  refresh rate: $(_info_r(w.refresh_rate)) Hz, flip times: $(w.sync)")
    println(io, "  flips: $(length(w.flips)), dropped frames: $(sum(w.dropped; init = 0))")
    n = DataFrames.nrow
    println(io, "  stimuli: $(n(w.events)), sounds: $(n(w.sounds)), trials: $(n(w.trials))")
    print(io, "  pressed keys: $(n(w.keys)), clicks: $(n(w.clicks))")
    isempty(w.file_name) || print(io, "\n  file: $(w.file_name)")
    return nothing
end

Base.show(io::IO, s::NA.TESTSOUND) = print(
    io,
    "TESTSOUND($(repr(s.label)), $(_info_r(size(s.data, 2) / s.rate)) s)",
)

function Base.show(io::IO, ::MIME"text/plain", s::NA.TESTSOUND)
    println(io, "NeuroAnalyzer TESTSOUND: $(s.label)")
    println(io, "  duration: $(_info_r(size(s.data, 2) / s.rate)) s")
    println(io, "  sampling rate: $(_info_r(s.rate)) Hz")
    pk = [_info_r(Float64(maximum(abs, r; init = 0.0f0))) for r in eachrow(s.data)]
    print(io, "  peak (left, right): $(join(pk, ", "))")
    return nothing
end

function _info_details(s::NA.TESTSOUND)::Nothing
    isempty(s.fields) && return nothing
    println("\nParameters:")
    return _info_dict(s.fields)
end

Base.show(io::IO, c::NA.TESTCONTROL) =
    print(io, "TESTCONTROL($(c.type), $(repr(c.label)))")

function Base.show(io::IO, ::MIME"text/plain", c::NA.TESTCONTROL)
    println(io, "NeuroAnalyzer TESTCONTROL ($(c.type)): $(c.label)")
    isempty(c.options) || println(io, "  options: $(join(c.options, ", "))")
    if c.type === :choice
        s = c.selected in eachindex(c.options) ? c.options[c.selected] : "none"
        println(io, "  selected: $s")
    elseif c.type === :scale
        println(
            io,
            "  scale: $(_info_r(c.range[1])) – $(_info_r(c.range[2]))" *
            (c.range[3] > 0 ? ", step $(_info_r(c.range[3]))" : ""),
        )
        println(io, "  value: $(isnan(c.value) ? "none" : _info_r(c.value))")
    elseif c.type === :input
        println(io, "  text: $(repr(c.text))")
    end
    print(io, "  enabled: $(c.enabled ? "yes" : "no")")
    return nothing
end
