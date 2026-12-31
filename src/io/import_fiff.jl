export load_fiff
export import_fiff
export import_locs_fiff

# ------------------------------------------------------------------------------
# internal helpers
# ------------------------------------------------------------------------------

# all decoded values of a tag, optionally restricted to a block type and/or block instance
# fiff_object entries: (index, tag, block, data, instance)
function _fiff_getall(
    fo::Vector{Any},
    tag::String;
    block::Union{Nothing, String} = nothing,
    inst::Union{Nothing, Int64} = nothing,
)::Vector{Any}
    return Any[
        x[4] for x in fo if x[2] == tag &&
            (isnothing(block) || x[3] == block) &&
            (isnothing(inst) || x[5] == inst)
    ]
end

function _fiff_get(
    fo::Vector{Any},
    tag::String;
    block::Union{Nothing, String} = nothing,
    inst::Union{Nothing, Int64} = nothing,
)
    v = _fiff_getall(fo, tag; block = block, inst = inst)
    return isempty(v) ? nothing : v[1]
end

# instance numbers of all occurrences of a block type, in file order
_fiff_instances(fo::Vector{Any}, block::String)::Vector{Int64} =
    unique(Int64[x[5] for x in fo if x[3] == block])

# colon-separated FIFF name list; MNE escapes literal colons as {COLON}
_fiff_name_list(s)::Vector{String} =
    (isnothing(s) || isempty(s)) ? String[] :
    [replace(String(v), "{COLON}" => ":") for v in split(s, ':')]

# software gradient compensation matrices of a FIFF measurement (CTF): order (1-3; other
# compensations: the kind stored in the file), rows: channels, cols: reference sensors (indices
# of mi[:ch_info], nothing: not in the file), data: weights of the reference signals (T)
function _fiff_ctf_comps(fo::Vector{Any}, mi::Dict{Symbol, Any})
    # kinds of CTF: "G1BR", "G2BR", "G3BR"
    ctf_kind = Dict(0x47314252 => 1, 0x47324252 => 2, 0x47334252 => 3)
    chs = mi[:ch_info]
    function ch_idx(n)
        i = findfirst(==(n), mi[:ch_names])
        return isnothing(i) ? findfirst(ch -> ch.ch_name == n, chs) : i
    end
    cal(i) = isnothing(i) ? 1.0 : Float64(chs[i].range) * Float64(chs[i].cal)
    comps = @NamedTuple{
        order::Int64,
        rows::Vector{Union{Nothing, Int64}},
        cols::Vector{Union{Nothing, Int64}},
        data::Matrix{Float64},
    }[]
    insts = _fiff_instances(fo, "mne_ctf_comp_data")
    # the weights are in a named matrix block inside each block of compensation data
    mats = unique(
        Int64[
            x[5] for x in fo if x[3] == "mne_named_matrix" && x[2] == "mne_ctf_comp_data"
        ],
    )
    length(insts) == length(mats) ||
        throw(ArgumentError("Corrupted gradient compensation data."))
    for (i, j) in zip(insts, mats)
        kind = _fiff_get(fo, "mne_ctf_comp_kind"; block = "mne_ctf_comp_data", inst = i)
        isnothing(kind) &&
            throw(ArgumentError("Gradient compensation data without the order."))
        kind = Int64(first(kind))
        m(t) = _fiff_get(fo, t; block = "mne_named_matrix", inst = j)
        rows = Union{Nothing, Int64}[ch_idx(n) for n in _fiff_name_list(m("mne_row_names"))]
        cols = Union{Nothing, Int64}[ch_idx(n) for n in _fiff_name_list(m("mne_col_names"))]
        data = Matrix{Float64}(m("mne_ctf_comp_data"))
        size(data) == (length(rows), length(cols)) ||
            throw(
                ArgumentError("Gradient compensation matrix does not match its channels."),
            )
        # weights of the raw (not calibrated) signals → weights of the signals in T
        calibrated =
            _fiff_get(fo, "mne_ctf_comp_calibrated"; block = "mne_ctf_comp_data", inst = i)
        (isnothing(calibrated) || first(calibrated) == 0) &&
            (data = cal.(rows) .* data ./ cal.(cols)')
        push!(
            comps,
            (order = get(ctf_kind, kind, kind), rows = rows, cols = cols, data = data),
        )
    end
    return comps
end

_fiff_vec(x) = isnothing(x) ? Any[] : (x isa AbstractVector ? x : [x])

_fiff_nan2nothing(x) = (x isa Real && isnan(x)) ? nothing : x

# channel labels as used in NEURO objects: ch_name (or kind + logical number when empty)
# normalized with _clean_labels() if clean = true
function _fiff_labels(mi::Dict{Symbol, Any}; clean::Bool = true)::Vector{String}
    labels = [
        isempty(n) ? uppercase(_find_fiff_chtype(ch.kind)) * " " * string(ch.log_no) : n for
        (n, ch) in zip(mi[:ch_names], mi[:ch_info])
    ]
    return clean ? _clean_labels(labels) : labels
end

# least-squares sphere fit to points (n × 3); returns center and radius
function _fiff_fit_sphere(p::AbstractMatrix{<:Real})::Tuple{Vector{Float64}, Float64}
    size(p, 1) >= 4 ||
        throw(ArgumentError("At least 4 points are required to fit a sphere."))
    a = hcat(2 .* p, ones(size(p, 1)))
    b = vec(sum(p .^ 2; dims = 2))
    sol = a \ b
    c = Vector{Float64}(sol[1:3])
    return c, sqrt(sol[4] + sum(abs2, c))
end

# head-shape digitization points (head frame, m):
# EEG (kind 3) and extra (kind 4) points, nose/face region (z < 0, y > 0) excluded as in MNE-Python
_fiff_hsp(mi::Dict{Symbol, Any})::Vector{Vector{Float64}} = [
    [d[3], d[4], d[5]] for
    d in mi[:dig] if d isa Tuple && d[1] in (3, 4) && !(d[5] < 0 && d[4] > 0)
]

# head origin (center of a sphere fitted to head-shape points, head frame, m);
# empty if fewer than 10 points are available
function _fiff_head_origin(mi::Dict{Symbol, Any})::Vector{Float64}
    hsp = _fiff_hsp(mi)
    length(hsp) >= 10 || return Float64[]
    return first(_fiff_fit_sphere(permutedims(reduce(hcat, hsp))))
end

# cHPI coil frequencies (Hz) and digitized coil positions (head frame, m): coils sorted by
# number; digitized points sorted by identifier and matched by the HPI digitization order
# (as in MNE-Python), otherwise by coil number
function _fiff_hpi(mi::Dict{Symbol, Any})::Dict{Symbol, Any}
    # (coil number, frequency)
    coils = mi[:hpi_coils]
    dig = [(d[2], [d[3], d[4], d[5]]) for d in mi[:dig] if d isa Tuple && d[1] == 2]
    (isempty(coils) || isempty(dig)) && return Dict{Symbol, Any}()
    sort!(coils; by = first)
    sort!(dig; by = first)
    order = get(mi, :hpi_dig_order, Int64[])
    pos = Vector{Vector{Float64}}()
    if length(order) == length(coils) && all(in(1:length(dig)), order)
        pos = [dig[o][2] for o in order]
    else
        for (no, _) in coils
            i = findfirst(d -> d[1] == no, dig)
            isnothing(i) && break
            push!(pos, dig[i][2])
        end
    end
    if length(pos) != length(coils)
        # coil numbers do not match digitization identifiers: fall back to order
        length(dig) == length(coils) || begin
            _warn(
                "Number of digitized HPI coils ($(length(dig))) differs from cHPI coils ($(length(coils))); cHPI information not stored.",
            )
            return Dict{Symbol, Any}()
        end
        _warn(
            "HPI coil numbers do not match digitization identifiers; coils matched by order.",
        )
        pos = [d[2] for d in dig]
    end
    return Dict{Symbol, Any}(
        :coil_no => [first(c) for c in coils],
        :freqs => Float64[last(c) for c in coils],
        :dig => permutedims(reduce(hcat, pos)),
    )
end

# device → head rigid transform (rotation, translation) or nothing
function _fiff_dev_head_t(mi::Dict{Symbol, Any})
    candidates = Any[mi[:dev_head_t]]
    hr = mi[:hpi][:hpi_result]
    for (k, v) in hr
        startswith(string(k), "coord_trans") && push!(candidates, v)
    end
    for t in candidates
        t isa Tuple && length(t) == 6 || continue
        # FIFFV_COORD_DEVICE = 1, FIFFV_COORD_HEAD = 4
        t[1] == 1 && t[2] == 4 && return (t[3], t[4])
        t[1] == 4 && t[2] == 1 && return (t[5], t[6])
    end
    return nothing
end

"""
    _fiff_locs(mi, labels)

Build a NeuroAnalyzer `locs` DataFrame from FIFF channel information.

- MEG sensor positions (`ch_info.loc[1:3]`, device frame) are transformed to the head frame using the device → head transform; without it (e.g. empty-room data) they stay in the device frame.
- EEG/sEEG/ECoG/DBS electrode positions are stored in the head frame.
- Reference MEG sensors and channels without a position (stim, misc, ...) are skipped.
- Coordinates are kept in meters. With at least 10 head-shape digitisation points (extra and EEG points, nose region excluded), they are centred on the fitted head sphere; otherwise on a sphere fitted to the channel positions. Functions that need coordinates on the unit sphere (plots, topographic interpolation) scale them internally. The center is stored by `import_fiff()` in the header (`:locs_origin`) and restored by `locs_head_frame()`.

Both FIFF head and device frames are RAS (x → right, y → anterior, z → superior).
"""
function _fiff_locs(mi::Dict{Symbol, Any}, labels::Vector{String})::DataFrame
    return first(_fiff_locs_origin(mi, labels))
end

# _fiff_locs() and the center subtracted from the positions (head frame, m; empty if the
# positions are not in the head frame: MEG sensors without the device → head transform)
function _fiff_locs_origin(
    mi::Dict{Symbol, Any},
    labels::Vector{String},
)::Tuple{DataFrame, Vector{Float64}}
    chs = mi[:ch_info]
    t = _fiff_dev_head_t(mi)
    meg_kinds = ("meg",)
    el_kinds = ("eeg", "seeg", "ecog", "dbs")
    has_meg = any(ch -> _find_fiff_chtype(ch.kind) in meg_kinds, chs)
    has_meg && isnothing(t) &&
        _info(
            "No device → head transform found; MEG sensor locations are given in the device frame.",
        )

    idx = Int64[]
    pos = Vector{Vector{Float64}}()
    for (i, ch) in enumerate(chs)
        r0 = ch.loc[1:3]
        (all(isfinite, r0) && !all(iszero, r0)) || continue
        k = _find_fiff_chtype(ch.kind)
        if k in meg_kinds
            !isnothing(t) && (r0 = t[1] * r0 .+ t[2])
        elseif !(k in el_kinds)
            continue
        end
        push!(idx, i)
        push!(pos, r0)
    end

    l = DataFrame(
        :label => String[],
        :loc_radius => Float64[],
        :loc_theta => Float64[],
        :loc_x => Float64[],
        :loc_y => Float64[],
        :loc_z => Float64[],
        :loc_radius_sph => Float64[],
        :loc_theta_sph => Float64[],
        :loc_phi_sph => Float64[],
    )
    if isempty(idx)
        _info("FIFF data contain no channel positions")
        return l, Float64[]
    end
    # n × 3
    p = permutedims(reduce(hcat, pos))

    # head-shape points: kind 3 = EEG, 4 = extra; exclude nose/face (z < 0, y > 0)
    hsp = _fiff_hsp(mi)
    # center on the head sphere (or, without a usable head shape, on the channels); keep meters
    c = if length(hsp) >= 10 && (!has_meg || !isnothing(t))
        first(_fiff_fit_sphere(permutedims(reduce(hcat, hsp))))
    else
        size(p, 1) >= 4 ? first(_fiff_fit_sphere(p)) : zeros(3)
    end
    p = p .- c'

    for (j, i) in enumerate(idx)
        push!(l, (labels[i], 0.0, 0.0, p[j, 1], p[j, 2], p[j, 3], 0.0, 0.0, 0.0))
    end
    locs_cart2sph!(l)
    locs_cart2pol!(l)

    return l, (has_meg && isnothing(t)) ? Float64[] : Vector{Float64}(c)
end

"""
    _fiff_raw_data(buf, fb, insts, raw_inst, nchan)

Assemble the continuous data matrix (channels × samples) from the data buffers of one raw-data block. Handles `first_sample`, `data_skip` (in buffers) and `data_skip_samp` (in samples). Skips before the first buffer advance `first_samp`; later skips are filled with zeros, their positions are returned.

Data are returned uncalibrated (raw ADC units).
"""
function _fiff_raw_data(
    buf::Vector{Vector{UInt8}},
    fb::Matrix{Int64},
    insts::Vector{Int64},
    raw_inst::Int64,
    nchan::Int64,
)::Tuple{Matrix{Float64}, Int64, String, Vector{Tuple{Int64, Int64}}}
    k_first = _find_fiff_tag("first_sample")
    k_skip = _find_fiff_tag("data_skip")
    k_skip_samp = _find_fiff_tag("data_skip_samp")
    k_buf = _find_fiff_tag("data_buffer")

    first_samp = 0
    pending_skip = 0
    seen_buffer = false
    orig_format = ""
    # (tag index or 0 = zeros, n samples)
    segs = Tuple{Int64, Int64}[]

    for i in findall(isequal(raw_inst), insts)
        kind = fb[i, 2]
        if kind == k_first && !seen_buffer
            first_samp = _i32i64(buf[i][1:4])
        elseif kind == k_skip
            pending_skip += _i32i64(buf[i][1:4])
        elseif kind == k_skip_samp
            n = _i32i64(buf[i][1:4])
            n > 0 && push!(segs, (0, n))
        elseif kind == k_buf
            (fb[i, 3] & 0xFFFF0000) != 0 &&
                throw(ArgumentError("Matrix-coded FIFF data buffers are not supported."))
            t = fb[i, 3] & 0x0000FFFF
            nb = t in (2, 16) ? 2 : t in (3, 4) ? 4 : t == 5 ? 8 : 0
            nb == 0 && throw(
                ArgumentError(
                    "FIFF data buffers of type $(_find_fiff_dt(t)) are not supported; please send this file to adam.wysokinski@neuroanalyzer.org",
                ),
            )
            isempty(orig_format) && (orig_format = _find_fiff_dt(t))
            sz = length(buf[i])
            sz % (nb * nchan) == 0 || throw(
                ArgumentError(
                    "FIFF data buffer size ($sz bytes) is not a multiple of $nchan channels × $nb bytes.",
                ),
            )
            ns = sz ÷ (nb * nchan)
            if pending_skip > 0
                if seen_buffer
                    push!(segs, (0, pending_skip * ns))
                else
                    first_samp += pending_skip * ns
                end
                pending_skip = 0
            end
            push!(segs, (i, ns))
            seen_buffer = true
        end
    end

    seen_buffer || throw(ArgumentError("FIFF raw data block contains no data buffers."))

    data = zeros(Float64, nchan, sum(last, segs))
    col = 0
    # (samples before the skip, its length)
    skips = Tuple{Int64, Int64}[]
    for (i, ns) in segs
        if i > 0
            t = fb[i, 3] & 0x0000FFFF
            T = t in (2, 16) ? Int16 : t == 3 ? Int32 : t == 4 ? Float32 : Float64
            # each buffer is sample-major: all channels of sample 1, then sample 2, ...
            _fiff_buffer!(data, col * nchan, T, buf[i])
        elseif !isempty(skips) && sum(skips[end]) == col
            # consecutive skips
            skips[end] = (skips[end][1], skips[end][2] + ns)
        else
            push!(skips, (col, ns))
        end
        col += ns
    end

    return data, first_samp, orig_format, skips
end

# values of a data buffer → data, from the element o + 1
function _fiff_buffer!(
    data::Matrix{Float64},
    o::Int64,
    ::Type{T},
    b::Vector{UInt8},
)::Nothing where {T}
    x = reinterpret(T, b)
    checkbounds(data, (o + 1):(o + length(x)))
    @inbounds for k in eachindex(x)
        data[o + k] = _fiff_value(x[k])
    end
    return nothing
end

# path of the next part of a split FIFF file (or nothing)
function _fiff_next_file(fo::Vector{Any}, file_name::String)::Union{Nothing, String}
    for inst in _fiff_instances(fo, "ref")
        role = _fiff_get(fo, "ref_role"; inst = inst)
        # FIFFV_ROLE_NEXT_FILE
        role == 2 || continue
        name = _fiff_get(fo, "ref_file_name"; inst = inst)
        num = _fiff_get(fo, "ref_file_num"; inst = inst)
        if !isnothing(name) && !isempty(name)
            next_file = joinpath(dirname(file_name), basename(name))
            # parts compressed or decompressed after they were saved
            isfile(next_file) && return next_file
            alt =
                endswith(lowercase(next_file), ".gz") ? next_file[1:(end - 3)] :
                next_file * ".gz"
            return isfile(alt) ? alt : next_file
        elseif !isnothing(num)
            # MNE default naming: xxx_raw.fif → xxx_raw-1.fif → xxx_raw-2.fif ...
            m = match(r"^(.*?)(-\d+)?(\.fiff?(?:\.gz)?)$"i, file_name)
            isnothing(m) && return nothing
            return m.captures[1] * "-$num" * m.captures[3]
        end
    end
    return nothing
end

# read and decode all tags of a FIFF file (data buffers are not decoded): raw tag buffers,
# blocks (see load_fiff()), block instances and the FIFF object; the tags `skip` are not read
# (their data in the FIFF object: nothing)
function _fiff_read_tags(
    file_name::String;
    skip::Vector{String} = String[],
)::Tuple{Vector{Vector{UInt8}}, Matrix{Int64}, Vector{Int64}, Vector{Any}}
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))

    skip_kinds = Int64[_find_fiff_tag(t) for t in skip]
    buf, fiff_blocks, insts = _fiff_open(file_name) do fid
        # the first tag must be file_id (id_t, 20 bytes)
        tag_kind, tag_type, tag_size, _, _ = try
            _read_fiff_tag(fid)
        catch
            throw(ArgumentError("$file_name: first FIFF tag cannot be read."))
        end
        tag_kind == _find_fiff_tag("file_id") ||
            throw(ArgumentError("$file_name is not a FIFF file."))
        (tag_type == 31 && tag_size == 20) ||
            throw(ArgumentError("$file_name is not a valid FIFF file (malformed file_id)."))
        return _create_fiff_block(fid, skip_kinds)
    end

    # ------------------------------------------------------------------ #
    # decode all tags (by data type)                                     #
    # ------------------------------------------------------------------ #
    k_buf = _find_fiff_tag("data_buffer")
    fiff_object = Any[]
    for idx in eachindex(buf)
        kind = fiff_blocks[idx, 2]
        dtype = fiff_blocks[idx, 3]
        d = (kind == k_buf || kind in skip_kinds) ? nothing : _fiff_decode(dtype, buf[idx])
        # code → name conversions for enumerated tags
        if d isa Integer
            if kind == 210
                d = _find_fiff_aspect(d)
            elseif kind == 264
                d = _find_fiff_sss_job(d)
            elseif kind == 252
                d = _find_fiff_chtype(d)
            elseif kind == 256
                d = _find_fiff_unit(d)
            elseif kind == 3411
                d = _find_fiff_proj_item(d)
            elseif kind == 280
                d = _find_fiff_gantry_type(d)
            end
        end
        push!(
            fiff_object,
            (
                idx,
                _find_fiff_tag(kind),
                _find_fiff_block(fiff_blocks[idx, 6]),
                d,
                insts[idx],
            ),
        )
    end

    return buf, fiff_blocks, insts, fiff_object
end

# averages of a FIFF file (`evoked` blocks, each with one or more `aspect` blocks: average,
# standard error); see load_fiff()
function _fiff_evoked(fo::Vector{Any}, nchan::Int64)::Vector{Dict{Symbol, Any}}
    out = Dict{Symbol, Any}[]
    ev = _fiff_instances(fo, "evoked")
    aspects = sort(
        vcat(_fiff_instances(fo, "aspect"), _fiff_instances(fo, "maxshield_aspect")),
    )
    for (k, e) in enumerate(ev)
        g = tag -> _fiff_get(fo, tag; inst = e)
        n_local = g("nchan")
        (isnothing(n_local) || n_local == nchan) || throw(
            ArgumentError("Averages with their own channel information are not supported."),
        )
        first_samp = g("first_sample")
        isnothing(first_samp) && (first_samp = 0)
        bl = (g("mne_baseline_min"), g("mne_baseline_max"))
        comment = g("description")
        # the aspect blocks inside this evoked block (blocks are numbered in the file order)
        stop = k < length(ev) ? ev[k + 1] : typemax(Int64)
        for a in Base.filter(x -> e < x < stop, aspects)
            d = _fiff_getall(fo, "epoch"; inst = a)
            isempty(d) && continue
            any(x -> eltype(x) <: Complex, d) &&
                throw(ArgumentError("Complex averages are not supported."))
            data = if length(d) == 1
                x = d[1] isa AbstractMatrix ? d[1] : reshape(d[1], 1, :)
                size(x, 1) != nchan && size(x, 2) == nchan == 1 ? permutedims(x) : x
            else
                # one vector for each channel (Elekta software)
                permutedims(reduce(hcat, vec.(d)))
            end
            size(data, 1) == nchan || throw(
                ArgumentError(
                    "The average has $(size(data, 1)) channels, expected $nchan.",
                ),
            )
            c = _fiff_get(fo, "description"; inst = a)
            nave = _fiff_get(fo, "nave"; inst = a)
            push!(
                out,
                Dict{Symbol, Any}(
                    :comment => string(something(c, comment, "")),
                    :kind => string(
                        something(_fiff_get(fo, "aspect_kind"; inst = a), "average"),
                    ),
                    :nave => isnothing(nave) ? 0 : Int64(nave),
                    :first_samp => Int64(first_samp),
                    :baseline => any(isnothing, bl) ? nothing : Float64.(bl),
                    :data => Matrix{Float64}(data),
                ),
            )
        end
    end
    return out
end

# epochs of a FIFF file saved by MNE-Python (`mne_epochs` block; `nothing`: none); see load_fiff()
function _fiff_epochs(fo::Vector{Any}, nchan::Int64)::Union{Nothing, Dict{Symbol, Any}}
    insts = _fiff_instances(fo, "mne_epochs")
    isempty(insts) && return nothing
    g = tag -> _fiff_get(fo, tag; inst = insts[1])
    d = g("epoch")
    isnothing(d) && return nothing
    eltype(d) <: Complex && throw(ArgumentError("Complex epochs are not supported."))
    (d isa AbstractArray{<:Real, 3} && size(d, 2) == nchan) ||
        throw(ArgumentError("Epochs data must be epochs × channels ($nchan) × samples."))
    ep_n = size(d, 1)

    # events: (sample, previous value, ID) of each epoch; names of the IDs: "name:ID;..."
    events = zeros(Int64, 0, 3)
    event_id = Dict{Int64, String}()
    for inst in _fiff_instances(fo, "mne_events")
        l = _fiff_vec(_fiff_get(fo, "mne_event_list"; inst = inst))
        length(l) == 3 * ep_n || continue
        events = permutedims(reshape(Int64.(l), 3, :))
        for x in
            split(string(something(_fiff_get(fo, "description"; inst = inst), "")), ';')
            m = match(r"^(.*):(-?\d+)$"s, x)
            isnothing(m) || (event_id[parse(Int64, m[2])] = String(m[1]))
        end
        break
    end

    # metadata: JSON list of one dictionary for each epoch
    metadata = nothing
    for inst in _fiff_instances(fo, "mne_metadata")
        x = _fiff_get(fo, "description"; inst = inst)
        isnothing(x) && continue
        p = try
            JSON.parse(string(x))
        catch
            nothing
        end
        if p isa AbstractVector && length(p) == ep_n && all(v -> v isa AbstractDict, p)
            metadata = p
        else
            _warn("Invalid metadata of the epochs; ignored.")
        end
        break
    end
    bl = (g("mne_baseline_min"), g("mne_baseline_max"))
    return Dict{Symbol, Any}(
        :events => events,
        :event_id => event_id,
        :first_samp => Int64(something(g("first_sample"), 0)),
        :raw_sfreq => (
            f = g("mne_epochs_raw_sfreq"); isnothing(f) ? nothing : Float64(only(f))
        ),
        :baseline => any(isnothing, bl) ? nothing : Float64.(bl),
        :metadata => metadata,
        :data => permutedims(d isa Array{Float64} ? d : Float64.(d), (2, 3, 1)),
    )
end

"""
    load_fiff(file_name; <keyword arguments>)

Load an Elekta/MEGIN Neuromag FIFF (Functional Image File Format) file and return the parsed FIFF structure.

Tags are decoded according to their data type, so unknown tag kinds do not abort reading. Raw data are read from `raw_data`, `continuous_data` or MaxShield (`maxshield_raw_data`) blocks; skips and `first_sample` are handled. 

Gzip-compressed files (`.fif.gz`) are decompressed in memory.

# Arguments

- `file_name::String`: path to the `.fif` or `.fiff` file (or gzip-compressed: `.fif.gz`, `.fiff.gz`)
- `read_data::Bool=true`: read raw data buffers; if `false`, only measurement info is read (`:raw_data` is `nothing`) and files without any data are accepted

# Returns

- `Dict{Symbol, Any}`: FIFF structure: `:meas_info`; `:raw_data` (`nothing` if the file contains no raw data); `:evoked`: averages, one `Dict` for each (`:comment`, `:kind`: e.g. `"average"` or `"std_err"`, `:nave`: number of averaged epochs, `:first_samp`: first sample relative to the trigger, `:baseline`, `:data`: channels × samples); `:epochs`: epochs of MNE-Python (`nothing` or a `Dict` with `:events`: sample, previous value, event ID; `:event_id`: names of the event IDs, `:first_samp`, `:raw_sfreq`: sampling rate of the recording (of the samples of the events), `:baseline`, `:metadata`: a vector of `Dict`s or `nothing`, `:data`: channels × samples × epochs). The data are not calibrated
- `Vector{Any}`: FIFF object (one `(index, tag, block, data, block_instance)` tuple per tag; data buffers are not decoded here)
- `Matrix{Int64}`: FIFF blocks (tag position, kind, data type, size, block level, block type)

# See also

`import_fiff()`

# References

1. Elekta Neuromag: Functional Image File Format Description. FIFF v1.3, 2011.
2. MNE-Python FIFF reader (mne/_fiff), used as the reference implementation.
"""
function load_fiff(
    file_name::String;
    read_data::Bool = true,
)::Tuple{Dict{Symbol, Any}, Vector{Any}, Matrix{Int64}}
    buf, fiff_blocks, insts, fiff_object =
        _fiff_read_tags(file_name; skip = read_data ? String[] : ["data_buffer"])

    # ------------------------------------------------------------------ #
    # measurement info                                                   #
    # ------------------------------------------------------------------ #
    # main meas_info block = first one that defines nchan (processing
    # history records may contain other blocks of the same type)
    mi_inst = nothing
    for inst in _fiff_instances(fiff_object, "meas_info")
        if !isnothing(_fiff_get(fiff_object, "nchan"; inst = inst))
            mi_inst = inst
            break
        end
    end
    isnothing(mi_inst) &&
        throw(
            ArgumentError(
                "$file_name: no measurement info (meas_info block with nchan) found.",
            ),
        )
    mi(tag) = _fiff_get(fiff_object, tag; inst = mi_inst)

    nchan = mi("nchan")
    ch_info = _fiff_getall(fiff_object, "ch_info"; inst = mi_inst)
    length(ch_info) == nchan ||
        throw(
            ArgumentError(
                "$file_name: nchan = $nchan but $(length(ch_info)) ch_info records found.",
            ),
        )

    # channel names: ch_info struct holds max. 15 characters
    # MNE stores longer names in per-channel ch_info blocks (FIFF_NAME tag)
    ch_names = String[ch.ch_name for ch in ch_info]
    # MNE-Python stores the full name as ch_dacq_name (older files: name)
    ext_names = _fiff_getall(fiff_object, "ch_dacq_name"; block = "ch_info")
    length(ext_names) == nchan ||
        (ext_names = _fiff_getall(fiff_object, "name"; block = "ch_info"))
    # bad channel and SSP name lists use the short (ch_info) names
    short2long = Dict{String, String}()
    if length(ext_names) == nchan && all(x -> x isa String && !isempty(x), ext_names)
        short2long = Dict(zip(ch_names, String.(ext_names)))
        ch_names = String.(ext_names)
    end

    meas_date = mi("meas_date")
    if !isnothing(meas_date)
        md = _fiff_vec(meas_date)
        secs = Int64(md[1])
        usecs = length(md) > 1 ? Int64(md[2]) : 0
        # (0, 2^31 - 1) is MNE's "no date" sentinel
        meas_date =
            (secs == 0 && usecs == typemax(Int32)) ? nothing :
            unix2datetime(secs + usecs / 1e6)
    end

    meas_info = Dict{Symbol, Any}(
        :nchan => nchan,
        :sfreq => mi("sfreq"),
        :lowpass => _fiff_nan2nothing(mi("lowpass")),
        :highpass => _fiff_nan2nothing(mi("highpass")),
        :line_freq => _fiff_nan2nothing(mi("line_freq")),
        :gantry_angle => mi("gantry_angle"),
        :data_pack => mi("data_pack"),
        :meas_date => meas_date,
        :experimenter => mi("experimenter"),
        :description => mi("description"),
        :ch_info => ch_info,
        :ch_names => ch_names,
        :bad_chs => _fiff_get(fiff_object, "bad_chs"; block = "meas_info"),
        :custom_ref => _fiff_get(fiff_object, "mne_custom_ref"),
    )
    isnothing(meas_info[:sfreq]) &&
        throw(ArgumentError("$file_name: sampling frequency not found."))

    # bad channels (MNE convention: bad_channels block, colon-separated names)
    bads = String[]
    for s in _fiff_getall(fiff_object, "mne_ch_name_list"; block = "bad_channels")
        append!(bads, _fiff_name_list(s))
    end
    meas_info[:bads] = unique([get(short2long, b, b) for b in bads])

    meas_info[:subject_info] = _pack_fiff_blocks(
        fiff_object,
        "subject",
        [
            "subj_id", "subj_his_id", "subj_last_name", "subj_first_name",
            "subj_middle_name", "subj_birth_day", "subj_sex", "subj_hand",
            "subj_weight", "subj_height", "subj_comment",
        ],
    )
    meas_info[:project_info] = Dict{Symbol, Any}(
        Symbol(f) => _fiff_get(fiff_object, f; block = "project") for
        f in ["proj_id", "proj_name", "proj_aim", "proj_persons", "proj_comment"]
    )

    # digitization / HPI
    meas_info[:dig] = _fiff_getall(fiff_object, "dig_point"; block = "isotrak")
    meas_info[:hpi] = Dict(
        :hpi_result => _pack_fiff_blocks(
            fiff_object,
            "hpi_result",
            [
                "dig_point", "hpi_digitization_order", "hpi_coils_used",
                "hpi_coil_moments", "hpi_fit_goodness", "hpi_fit_good_limit",
                "hpi_fit_dist_limit", "hpi_fit_accept", "coord_trans",
            ],
        ),
        :hpi_coil => _pack_fiff_blocks(
            fiff_object,
            "hpi_coil",
            [
                "hpi_coil_no",
                "epoch",
                "hpi_slopes",
                "hpi_corr_coeff",
                "hpi_coil_freq",
                "event_bits",
            ],
        ),
        :hpi_subsystem =>
            _pack_fiff_blocks(fiff_object, "hpi_subsystem", ["hpi_ncoil", "event_channel"]),
    )
    meas_info[:dev_head_t] = _fiff_get(fiff_object, "coord_trans"; inst = mi_inst)

    # cHPI coils: (coil number, frequency) from hpi_coil blocks that define a frequency
    hpi_coils = Tuple{Int64, Float64}[]
    for inst in _fiff_instances(fiff_object, "hpi_coil")
        f = _fiff_get(fiff_object, "hpi_coil_freq"; inst = inst)
        f isa Real || continue
        no = _fiff_get(fiff_object, "hpi_coil_no"; inst = inst)
        push!(hpi_coils, (no isa Integer ? Int64(no) : length(hpi_coils) + 1, Float64(f)))
    end
    # the same coils may be described in several hpi_meas blocks; keep the first
    meas_info[:hpi_coils] = unique(first, hpi_coils)
    # digitization order of the coils (last initial HPI fit, as in MNE-Python): coil i (in
    # coil number order) is the order[i]-th digitized HPI point
    meas_info[:hpi_dig_order] = Int64[]
    for inst in _fiff_instances(fiff_object, "hpi_result")
        o = _fiff_get(fiff_object, "hpi_digitization_order"; inst = inst)
        isnothing(o) || (meas_info[:hpi_dig_order] = Int64.(vec(collect(o))))
    end

    # SSP projectors - one entry per projection item block
    ssp = Dict{Symbol, Any}[]
    for inst in _fiff_instances(fiff_object, "xfit_proj_item")
        g = tag -> _fiff_get(fiff_object, tag; inst = inst)
        desc = g("description")
        isnothing(desc) && (desc = g("name"))
        vecs = g("proj_item_vectors")
        vecs isa AbstractVector && (vecs = reshape(vecs, 1, :))
        push!(
            ssp,
            Dict{Symbol, Any}(
                :description => isnothing(desc) ? "" : desc,
                :kind => g("proj_item_kind"),
                :nvec => g("proj_item_nvec"),
                :active => g("mne_proj_item_active"),
                :ch_names => [
                    get(short2long, n, n) for
                    n in _fiff_name_list(g("proj_item_ch_name_list"))
                ],
                :vectors => vecs,
            ),
        )
    end
    meas_info[:ssp] = ssp

    # DACQ events table
    events = Dict{Symbol, Any}[]
    for inst in _fiff_instances(fiff_object, "events")
        push!(
            events,
            Dict{Symbol, Any}(
                :channels => _fiff_get(fiff_object, "event_channels"; inst = inst),
                :list => _fiff_get(fiff_object, "event_list"; inst = inst),
            ),
        )
    end
    meas_info[:events] = events

    # MNE annotations
    annotations = Dict{Symbol, Any}[]
    for inst in _fiff_instances(fiff_object, "mne_annotations")
        g = tag -> _fiff_get(fiff_object, tag; inst = inst)
        onset = Float64.(_fiff_vec(g("mne_baseline_min")))
        offset = Float64.(_fiff_vec(g("mne_baseline_max")))
        desc = _fiff_name_list(g("description"))
        (length(onset) == length(offset) == length(desc)) || begin
            _warn("Inconsistent MNE annotations block; ignored.")
            continue
        end
        # channels of each annotation (MNE: JSON list of channel name lists; empty: all channels)
        ch_names = nothing
        chn = g("mne_epochs_drop_log")
        if !isnothing(chn)
            p = try
                JSON.parse(string(chn))
            catch
                nothing
            end
            if p isa AbstractVector && length(p) == length(desc) &&
               all(x -> x isa AbstractVector, p)
                ch_names = [String[string(n) for n in x] for x in p]
            else
                _warn("Invalid channel list of MNE annotations; ignored.")
            end
        end
        # annotation extras of MNE-Python (dicts or null): marker type and value of files
        # written by export_fiff()
        extras = nothing
        ext = g("free_list")
        if !isnothing(ext)
            p = try
                JSON.parse(string(ext))
            catch
                nothing
            end
            if p isa AbstractVector && length(p) == length(desc)
                extras = [x isa AbstractDict ? x : nothing for x in p]
            end
        end
        push!(
            annotations,
            Dict{Symbol, Any}(
                :onset => onset,
                :duration => offset .- onset,
                :description => desc,
                :ch_names => ch_names,
                :extras => extras,
                :has_orig_time => !isnothing(g("meas_date")),
            ),
        )
    end
    meas_info[:annotations] = annotations

    dacq_pars = _pack_fiff_blocks(fiff_object, "dacq_pars", ["dacq_pars", "dacq_stim"])
    if dacq_pars[:dacq_pars] isa AbstractString
        lines = rstrip.(split(dacq_pars[:dacq_pars], '\n'))
        dacq_pars[:dacq_pars] = split.(Base.filter(!isempty, lines), ' ')
    end
    meas_info[:dacq_pars] = dacq_pars

    # ------------------------------------------------------------------ #
    # raw data                                                           #
    # ------------------------------------------------------------------ #
    maxshield = false
    raw_inst = nothing
    for b in ("raw_data", "continuous_data", "maxshield_raw_data")
        i = _fiff_instances(fiff_object, b)
        if !isempty(i)
            raw_inst = i[1]
            maxshield = b == "maxshield_raw_data"
            length(i) > 1 && _warn(
                "$file_name contains $(length(i)) $b blocks; only the first one is read.",
            )
            break
        end
    end
    # averages and epochs
    evoked = read_data ? _fiff_evoked(fiff_object, nchan) : Dict{Symbol, Any}[]
    epochs = read_data ? _fiff_epochs(fiff_object, nchan) : nothing
    isnothing(epochs) || (epochs[:next_file] = _fiff_next_file(fiff_object, file_name))
    read_data && isnothing(raw_inst) && isempty(evoked) && isnothing(epochs) &&
        throw(ArgumentError("$file_name contains no raw data, averages or epochs."))
    # IAS (MaxShield) raw data are flagged here; import_fiff() decides whether to accept them
    meas_info[:maxshield] = maxshield

    raw_data = if read_data && !isnothing(raw_inst)
        data, first_samp, orig_format, skips =
            _fiff_raw_data(buf, fiff_blocks, insts, raw_inst, nchan)
        Dict{Symbol, Any}(
            :data => data,
            :first_samp => first_samp,
            :first_time => first_samp / meas_info[:sfreq],
            :orig_format => orig_format,
            :skips => skips,
            :next_file => _fiff_next_file(fiff_object, file_name),
        )
    else
        nothing
    end

    fiff = Dict{Symbol, Any}(
        :meas_info => meas_info, :raw_data => raw_data, :evoked => evoked,
        :epochs => epochs,
    )

    return fiff, fiff_object, fiff_blocks
end

"""
    import_fiff(file_name; <keyword arguments>)

Load an Elekta/MEGIN Neuromag FIFF file (MEG and/or EEG) and return a `NeuroAnalyzer.NEURO` object.

- raw files: one continuous signal
- averages (`*-ave.fif`): one condition is imported (`category`) as an object of data type `avg` with the average as its only epoch; the number of averaged epochs is stored in the header (`obj.header.recording[:nave]`), also with the baseline in the header notes
- epochs (`*-epo.fif`, MNE-Python): the names of the events are the conditions of the epochs, the metadata of the epochs are added to the epochs table (`obj.epochs`); the event of each epoch is a marker (type `stim`); annotations within the epochs are markers. The onsets of the epochs are times from the start of the acquisition. The epochs table and the markers of epochs written by `export_fiff()` are restored

The epoch time is relative to the event (trigger).

Supports Vectorview/TRIUX raw and MaxFilter-processed files, MNE-Python-saved raw files (including long channel names, bad channels and annotations) and split files (`*_raw.fif`, `*_raw-1.fif`, ...).

Skips of the acquisition are filled with zeros; they are marked as bad segments (markers of type `BAD`, value `BAD_ACQ_SKIP`) with `boundary` markers at both ends.

Signals are calibrated as `raw × range × cal` and converted to fT, fT/cm and μV.

Files recorded with internal active shielding (IAS, "MaxShield") are refused by default: the compensation coils distort the measured field and the data must be processed with SSS (e.g. MaxFilter) before analysis. 

When accepted with `allow_maxshield = true`, the recording header contains `:maxshield => true`.

# Arguments

- `file_name::String`: path to the `.fif` or `.fiff` file (or gzip-compressed: `.fif.gz`, `.fiff.gz`; first part of a split recording)
- `category::Union{Nothing, String, Int64}=nothing`: condition of averages and epochs to import: its name or number (in the order of the file); `nothing`: the first average, or all epochs
- `allow_maxshield::Bool=false`: import IAS (MaxShield) raw data instead of throwing an error
- `clean_labels::Bool=true`: normalize channel labels (see `import_recording()`)
- `channel_locs::Symbol=:fiff`: source of channel locations in `OBJ.locs`:
    - `:fiff`: sensor/electrode positions stored in the file (see `import_locs_fiff()`); falls back to the bundled 306-channel layout if the file has no positions; the positions are centered on the head sphere, `locs_head_frame()` moves them back to the head frame of the digitized landmarks
    - `:layout`: bundled flattened 306-channel Vectorview/TRIUX layout (`meg_306flattened.csv`)
    - `:none`: no locations

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`load_fiff()`, `import_locs_fiff()`, `import_hpi()`, `maxwell_filter()`, `export_fiff()`, `import_recording()`
"""
function import_fiff(
    file_name::String;
    category::Union{Nothing, String, Int64} = nothing,
    allow_maxshield::Bool = false,
    clean_labels::Bool = true,
    channel_locs::Symbol = :fiff,
)::NA.NEURO
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    detect_format(file_name) === :fiff ||
        throw(ArgumentError("$file_name is not FIFF file."))
    channel_locs in (:fiff, :layout, :none) ||
        throw(ArgumentError("channel_locs must be :fiff, :layout or :none."))

    fiff, _, _ = load_fiff(file_name)
    mi = fiff[:meas_info]
    maxshield = mi[:maxshield]
    raw = fiff[:raw_data]
    isnothing(raw) || isnothing(category) ||
        throw(
            ArgumentError("$file_name contains continuous data (no categories)."),
        )
    # averages or epochs: signal, first sample relative to the trigger, conditions, …
    ep = isnothing(raw) ? _fiff_segments(fiff, file_name, category) : nothing
    data = isnothing(raw) ? ep.data : raw[:data]
    first_samp = isnothing(raw) ? 0 : raw[:first_samp]
    # skips (samples before the skip, its length) and gaps between the parts of a split file
    skips = isnothing(raw) ? Tuple{Int64, Int64}[] : copy(raw[:skips])
    joints = Int64[]

    # ------------------------------------------------------------------ #
    # split files                                                        #
    # ------------------------------------------------------------------ #
    next_file = isnothing(raw) ? nothing : raw[:next_file]
    n_data = size(data, 2)
    expected = first_samp + n_data
    parts = isnothing(raw) ? Matrix{Float64}[] : [data]
    visited = Set([abspath(file_name)])
    while !isnothing(next_file)
        if abspath(next_file) in visited
            _warn("Circular split-file reference to $next_file; stopping.")
            break
        end
        if !isfile(next_file)
            _warn(
                "Next part of split FIFF file not found: $next_file; data are incomplete.",
            )
            break
        end
        push!(visited, abspath(next_file))
        part, _, _ = load_fiff(next_file)
        (
            part[:meas_info][:nchan] == mi[:nchan] &&
            part[:meas_info][:sfreq] == mi[:sfreq] &&
            part[:meas_info][:ch_names] == mi[:ch_names]
        ) || throw(
            ArgumentError(
                "$next_file does not match channels / sampling rate of $file_name.",
            ),
        )
        part[:raw_data][:first_samp] != expected && _warn(
            "$next_file starts at sample $(part[:raw_data][:first_samp]), expected $expected; parts are concatenated without gap filling.",
        )
        maxshield |= part[:meas_info][:maxshield]
        append!(skips, [(s + n_data, n) for (s, n) in part[:raw_data][:skips]])
        part[:raw_data][:first_samp] > expected && push!(joints, n_data)
        push!(parts, part[:raw_data][:data])
        n_data += size(parts[end], 2)
        expected = part[:raw_data][:first_samp] + size(parts[end], 2)
        next_file = part[:raw_data][:next_file]
    end
    length(parts) > 1 && (data = reduce(hcat, parts))

    # ------------------------------------------------------------------ #
    # IAS (MaxShield)                                                    #
    # ------------------------------------------------------------------ #
    if maxshield
        allow_maxshield || throw(
            ArgumentError(
                "$file_name contains raw MaxShield data (internal active shielding was on). These data must be processed with SSS (e.g. MaxFilter) before analysis. Use allow_maxshield = true to import them anyway.",
            ),
        )
        _warn(
            "$file_name contains raw MaxShield data (internal active shielding was on); without SSS processing these data are not suitable for analysis.",
        )
    end

    # ------------------------------------------------------------------ #
    # sampling rate                                                      #
    # ------------------------------------------------------------------ #
    sfreq = mi[:sfreq]
    sampling_rate = round(Int64, sfreq)
    isapprox(sfreq, sampling_rate; atol = 1e-6) || _warn(
        "Sampling rate $sfreq Hz is not an integer; stored as $sampling_rate Hz - the time axis is slightly off (markers are kept at their samples).",
    )

    # ------------------------------------------------------------------ #
    # channels                                                           #
    # ------------------------------------------------------------------ #
    chs = mi[:ch_info]
    ch_n = mi[:nchan]
    data = reshape(data, ch_n, size(data, 2), :)

    units = Vector{String}(undef, ch_n)
    ch_type = Vector{String}(undef, ch_n)
    fiff_kind = Vector{String}(undef, ch_n)
    coil_type = Vector{String}(undef, ch_n)
    clabels = _fiff_labels(mi; clean = clean_labels)

    any(ch -> ch.unit_mul != 0, chs) && _info(
        "Some channels define a non-zero unit multiplier; as in MNE-Python it is not applied to the data.",
    )

    # gains of the channels: calibration and conversion to standard units
    g_cal = Vector{Float64}(undef, ch_n)
    g_unit = ones(ch_n)
    for (idx, ch) in enumerate(chs)
        fiff_kind[idx] = _find_fiff_chtype(ch.kind)
        ch_type[idx] = fiff_kind[idx]
        ch_type[idx] == "stim" && (ch_type[idx] = "mrk")
        ch_type[idx] in (
            "ias", "syst", "exci", "quat0", "quat1", "quat2", "quat3", "quat4",
            "quat5", "quat6", "hpi_goodness", "hpi_error", "hpi_movement",
            "dipole_wave", "goodness_fit",
        ) && (ch_type[idx] = "other")
        startswith(ch_type[idx], "unknown_") && (ch_type[idx] = "other")
        coil_type[idx] = _find_fiff_coiltype(ch.coil_type)
        units[idx] = _find_fiff_unit(ch.unit)
        # FIFF "none" / "unitless" → no unit
        units[idx] in ("none", "unitless") && (units[idx] = "")
        # calibration: physical value = raw × range × cal; averages and epochs: value × cal
        g_cal[idx] = isnothing(raw) ? ch.cal : ch.range * ch.cal
    end

    # convert to standard units
    for idx = 1:ch_n
        if units[idx] == "T"
            g_unit[idx] = 1.0e15
            units[idx] = "fT"
        elseif units[idx] == "T/m"
            g_unit[idx] = 1.0e15 / 100
            units[idx] = "fT/cm"
        elseif units[idx] == "V" &&
               ch_type[idx] in ("eeg", "emg", "eog", "ecg", "ref", "seeg", "ecog", "dbs")
            g_unit[idx] = 1.0e6
            units[idx] = "μV"
        end
    end
    _scale_channels!(data, g_cal, g_unit)

    # classify MEG sensors (reference sensors are not counted)
    magnetometers = Int64[]
    gradiometers = Int64[]
    eeg_chs = Int64[]
    for idx = 1:ch_n
        ct = coil_type[idx]
        if fiff_kind[idx] == "meg"
            cls = _meg_coil_class(ct)
            if isempty(cls)
                _warn("Channel $(clabels[idx]): unknown MEG coil type $ct.")
            else
                coil_type[idx] = cls
                ch_type[idx] = cls == "mag" ? "mag" : "grad"
                push!(cls == "mag" ? magnetometers : gradiometers, idx)
            end
        elseif fiff_kind[idx] == "eeg"
            push!(eeg_chs, idx)
        end
    end

    # bad channels
    bad_channels = zeros(Bool, ch_n)
    for b in mi[:bads]
        i = findfirst(isequal(b), mi[:ch_names])
        isnothing(i) ? _warn("Bad channel $b not found in channel list.") :
        (bad_channels[i] = true)
    end
    !isnothing(mi[:bad_chs]) && _warn(
        "Legacy bad_chs tag found and ignored (as in MNE-Python); please send this file to adam.wysokinski@neuroanalyzer.org",
    )

    # ------------------------------------------------------------------ #
    # markers                                                            #
    # ------------------------------------------------------------------ #
    m_id = String[]
    m_start = Float64[]
    m_len = Float64[]
    m_val = String[]
    m_ch = Vector{String}[]
    # other keys of the annotation extras → extra marker columns (missing for other markers)
    m_extra = Dict{String, Any}[]
    ex_order = String[]

    # DACQ event table: (sample, before, after) triplets
    # (those of averages and epochs refer to the raw recording)
    for ev in mi[:events]
        (isnothing(ev[:list]) || isnothing(raw)) && continue
        lst = _fiff_vec(ev[:list])
        length(lst) % 3 == 0 || (_warn("Malformed FIFF event list; ignored."); continue)
        evts = permutedims(reshape(Int64.(lst), 3, :))
        # sample numbers are absolute (include first_samp); the list of a cropped file may also hold
        # events from before the crop, so absolute numbering is assumed if any event lies after first_samp
        offset = any(>=(first_samp), evts[:, 1]) ? first_samp : 0
        for row in axes(evts, 1)
            # (sample, value before, value after): a change to 0 is the end of an event, not an event;
            # events outside the recording are dropped
            evts[row, 3] == 0 && continue
            0 <= evts[row, 1] - offset < size(data, 2) || continue
            push!(m_id, "stim")
            push!(m_start, (evts[row, 1] - offset) / sfreq)
            # an event lasts until the next change of the trigger channel (0: end not known)
            len =
                row < size(evts, 1) && evts[row + 1, 2] == evts[row, 3] ?
                max(evts[row + 1, 1] - evts[row, 1], 0) : 0
            push!(m_len, len / sfreq)
            push!(m_val, string(evts[row, 3]))
            push!(m_ch, String[])
            push!(m_extra, Dict{String, Any}())
        end
    end

    # MNE annotations: onsets are relative to meas_date when it is stored, i.e. they include first_samp / sfreq
    # (FIFF channel names → channel labels, by channel position)
    name2lbl = Dict(zip(mi[:ch_names], clabels))
    n_skip = 0
    for an in mi[:annotations]
        # (the annotations of averages refer to the raw recording)
        isnothing(raw) && ep.averaged && break
        # (epochs: from the start of the acquisition, as their events)
        t0 = isnothing(raw) || !an[:has_orig_time] ? 0.0 : first_samp / sfreq
        for k in eachindex(an[:onset])
            an_ch = String[]
            if !isnothing(an[:ch_names]) && !isempty(an[:ch_names][k])
                an_ch = unique(
                    String[name2lbl[n] for n in an[:ch_names][k] if haskey(name2lbl, n)],
                )
                # an annotation of channels that are not in the recording
                isempty(an_ch) && (n_skip += 1; continue)
            end
            # MNE: BAD_* annotations are bad segments, "EDGE boundary" / "BAD boundary" mark the
            # junctions of concatenated recordings
            desc = an[:description][k]
            ex = isnothing(an[:extras]) ? nothing : an[:extras][k]
            ex_type = isnothing(ex) ? nothing : get(ex, "type", nothing)
            ex_value = isnothing(ex) ? nothing : get(ex, "value", nothing)
            # type and value from the extras (export_fiff()), unless the description was
            # changed afterwards (e.g. in MNE-Python)
            use_ex =
                ex_type isa AbstractString && ex_value isa AbstractString &&
                !isempty(ex_type) &&
                _fiff_an_desc(String(ex_type), String(ex_value)) == desc
            push!(
                m_id,
                use_ex ? String(ex_type) : _marker_type(desc; default = "annotation"),
            )
            push!(m_start, an[:onset][k] - t0)
            push!(m_len, an[:duration][k])
            push!(m_val, use_ex ? String(ex_value) : desc)
            d = Dict{String, Any}()
            if !isnothing(ex)
                for (k, v) in ex
                    k = String(k)
                    k in ("type", "value") && continue
                    d[k] = v
                    k in ex_order || push!(ex_order, k)
                end
            end
            push!(m_extra, d)
            push!(m_ch, an_ch)
        end
    end
    n_skip > 0 && _warn("$n_skip annotation(s) of channels not in the recording skipped.")

    markers = DataFrame(
        :type => m_id,
        :start => m_start,
        :length => m_len,
        :value => m_val,
        :channel => m_ch,
    )
    for k in ex_order
        k in names(markers) && continue
        markers[!, k] = [isnothing(get(d, k, nothing)) ? missing : d[k] for d in m_extra]
    end
    isnothing(ep) || (markers = _fiff_epoch_markers(markers, ep, size(data, 2), sfreq))
    # skips of the acquisition (filled with zeros): bad segments, with discontinuities at both
    # ends (unless the file has them as annotations)
    n_an = DataFrames.nrow(markers)
    for (s, n) in skips
        any(
            k ->
                markers.type[k] == "BAD" && abs(markers.start[k] * sfreq - s) <= 1 &&
                abs(markers.length[k] * sfreq - n) <= 1,
            1:n_an,
        ) || push!(
            markers,
            (; type = "BAD", start = s / sfreq, length = n / sfreq,
                value = "BAD_ACQ_SKIP", channel = String[]);
            cols = :subset, promote = true,
        )
        append!(joints, [s, s + n])
    end
    for s in joints
        0 < s < size(data, 2) &&
            push!(
                markers,
                (; type = "boundary", start = s / sfreq, length = 0.0, value = "gap",
                    channel = String[]);
                cols = :subset, promote = true,
            )
    end
    isempty(skips) || _info(
        "$(length(skips)) skip(s) of the acquisition filled with zeros and marked as bad segments (BAD_ACQ_SKIP)",
    )
    sort!(markers, :start)
    # non-integer sampling rate (stored rounded): place the markers on the stored time axis, so that a
    # marker at sample s of the file stays at sample s of the data
    sfreq == sampling_rate || (
        markers[!, :start] .*= sfreq / sampling_rate;
        markers[!, :length] .*= sfreq / sampling_rate
    )

    # ------------------------------------------------------------------ #
    # SSP projectors                                                    #
    # ------------------------------------------------------------------ #
    ssp_labels = String[]
    ssp_channels = zeros(Bool, ch_n)
    # full-length (ch_n) vectors
    ssp_rows = Vector{Vector{Float64}}()

    for (item_idx, item) in enumerate(mi[:ssp])
        vecs = item[:vectors]
        isnothing(vecs) && continue
        names = clean_labels ? _clean_labels(item[:ch_names]) : item[:ch_names]
        if size(vecs, 2) != length(names)
            _warn(
                "SSP item $item_idx: $(size(vecs, 2)) vector elements but $(length(names)) channel names; ignored.",
            )
            continue
        end
        ch_idx = [findfirst(isequal(l), clabels) for l in names]
        any(isnothing, ch_idx) && _warn(
            "SSP item $item_idx: $(count(isnothing, ch_idx)) channel(s) not found in the recording; their weights are dropped.",
        )
        for row in axes(vecs, 1)
            full = zeros(Float64, ch_n)
            for (j, ci) in enumerate(ch_idx)
                isnothing(ci) && continue
                full[ci] = real(vecs[row, j])
                ssp_channels[ci] = true
            end
            push!(ssp_rows, full)
            label =
                isempty(item[:description]) ? "PCA-v$(lpad(length(ssp_rows), 2, '0'))" :
                item[:description]
            size(vecs, 1) > 1 && (label *= "-$row")
            push!(ssp_labels, label)
        end
    end
    ssp_data = if isempty(ssp_rows)
        Matrix{Float64}(undef, 0, 0)
    else
        # rows = projection vectors, columns = SSP channels in recording order
        permutedims(reduce(hcat, ssp_rows))[:, ssp_channels]
    end

    # ------------------------------------------------------------------ #
    # sensor geometry                                                    #
    # ------------------------------------------------------------------ #
    # ch_info.loc: r0, ex, ey, ez (12 values, metres / unit vectors);
    # MEG in the device frame, EEG in the head frame
    coil_loc = Matrix{Float64}(permutedims(reduce(hcat, [ch.loc for ch in chs])))
    t = _fiff_dev_head_t(mi)
    dev_head_t = if isnothing(t)
        Matrix{Float64}(undef, 0, 0)
    else
        [t[1] t[2]; 0.0 0.0 0.0 1.0]
    end
    coil_id = Int64[ch.coil_type for ch in chs]
    head_origin = _fiff_head_origin(mi)
    hpi_info = _fiff_hpi(mi)

    # ------------------------------------------------------------------ #
    # data type                                                          #
    # ------------------------------------------------------------------ #
    data_type = if !isempty(magnetometers) || !isempty(gradiometers)
        "meg"
    elseif !isempty(eeg_chs)
        "eeg"
    else
        _warn("Cannot determine data type from channel list; defaulting to \"meg\".")
        "meg"
    end

    # ------------------------------------------------------------------ #
    # time axes                                                          #
    # ------------------------------------------------------------------ #
    n_samples = size(data, 2) * size(data, 3)
    time_pts = _time_axis(n_samples, sampling_rate)
    epoch_time = _time_axis(
        size(data, 2),
        sampling_rate;
        t0 = isnothing(ep) ? 0.0 : ep.first_samp / sampling_rate,
    )

    # ------------------------------------------------------------------ #
    # subject / recording metadata                                       #
    # ------------------------------------------------------------------ #
    get_field(d, k) = (v = get(d, k, nothing); isnothing(v) ? "" : string(v))
    get_num(d, k) = (v = get(d, k, nothing); v isa Real ? v : -1)
    si = mi[:subject_info]

    hand = get(si, :subj_hand, nothing)
    handedness =
        hand == 1 ? "right" :
        hand == 2 ? "left" :
        hand == 3 ? "ambidextrous" :
        isnothing(hand) ? "" : string(hand)

    subj_id = get_field(si, :subj_id)
    isempty(subj_id) && (subj_id = get_field(si, :subj_his_id))

    date = mi[:meas_date]
    rec_d, rec_t = if isnothing(date)
        "", ""
    else
        Dates.format(date, "yyyy-mm-dd"), Dates.format(date, "HH:MM:SS")
    end

    lp = isnothing(mi[:lowpass]) ? 0 : round(mi[:lowpass]; digits = 1)
    hp = isnothing(mi[:highpass]) ? 0 : round(mi[:highpass]; digits = 1)
    lf = isnothing(mi[:line_freq]) ? 0 : round(mi[:line_freq]; digits = 1)

    # ------------------------------------------------------------------ #
    # assemble NEURO object                                              #
    # ------------------------------------------------------------------ #
    s = _create_subject(;
        id = subj_id,
        first_name = get_field(si, :subj_first_name),
        middle_name = get_field(si, :subj_middle_name),
        last_name = get_field(si, :subj_last_name),
        head_circumference = -1,
        nasion_inion = -1,
        tragus_tragus = -1,
        handedness = handedness,
        weight = get_num(si, :subj_weight),
        height = get_num(si, :subj_height),
    )

    recording = isnothing(mi[:description]) ? "" : string(mi[:description])
    prefiltering = repeat(["LP: $lp Hz; HP: $hp Hz"], ch_n)
    reference = "eeg" in ch_type ? _fiff_reference(mi[:ssp], mi[:custom_ref]) : ""

    r = if data_type == "meg"
        _create_recording_meg(;
            data_type = data_type,
            file_name = file_name,
            file_type = "FIFF",
            recording = recording,
            recording_date = rec_d,
            recording_time = rec_t,
            channel_type = ch_type,
            channel_order = _sort_channels(ch_type),
            reference = reference,
            clabels = clabels,
            units = units,
            prefiltering = prefiltering,
            line_frequency = lf,
            sampling_rate = sampling_rate,
            magnetometers = magnetometers,
            gradiometers = gradiometers,
            coil_type = coil_type,
            bad_channels = bad_channels,
            ssp_labels = ssp_labels,
            ssp_channels = ssp_channels,
            ssp_data = ssp_data,
            maxshield = maxshield,
            coil_loc = coil_loc,
            dev_head_t = dev_head_t,
            coil_id = coil_id,
            head_origin = head_origin,
            hpi = hpi_info,
            first_time = first_samp / sampling_rate,
        )
    else
        isempty(ssp_rows) ||
            _info(
                "SSP projectors (e.g. EEG average reference) are not stored for EEG-only data",
            )
        # (EEG objects have no field for the time between the start of the acquisition and the first
        # sample, `first_time` of MEG objects)
        rec_d, rec_t = _shift_date_time(rec_d, rec_t, first_samp / sampling_rate)
        _create_recording_eeg(;
            data_type = data_type,
            file_name = file_name,
            file_type = "FIFF",
            recording = recording,
            recording_date = rec_d,
            recording_time = rec_t,
            channel_type = ch_type,
            channel_order = _sort_channels(ch_type),
            reference = reference,
            clabels = clabels,
            transducers = repeat([""], ch_n),
            units = units,
            prefiltering = prefiltering,
            line_frequency = lf,
            sampling_rate = sampling_rate,
            gain = ones(ch_n),
            bad_channels = bad_channels,
        )
    end

    # low-pass and high-pass frequencies of the recording as stored in the file (Hz, not
    # rounded; not stored: Nyquist frequency and 0), the same for all channels
    r[:lowpass] = fill(
        isnothing(mi[:lowpass]) ? sampling_rate / 2 :
        min(Float64(mi[:lowpass]), sampling_rate / 2),
        ch_n,
    )
    r[:highpass] = fill(isnothing(mi[:highpass]) ? 0.0 : Float64(mi[:highpass]), ch_n)

    hdr = _create_header(;
        subject = s,
        recording = r,
        notes = _header_notes(
            "Project" => get_field(mi[:project_info], :proj_name),
            (isnothing(ep) ? Pair{String, String}[] : ep.notes)...,
        ),
    )
    if !isnothing(ep) && ep.averaged
        r[:data_type] = "avg"
        r[:nave] = ep.nave
    end

    locs = _initialize_locs()
    obj = NA.NEURO(hdr, String[], markers, locs, time_pts, epoch_time, data)
    if !isnothing(ep)
        obj.epochs[!, :condition] = ep.condition
        isempty(ep.t_event) ||
            (obj.epochs[!, :onset] = ep.t_event .+ ep.first_samp / sfreq)
        for (k, v) in ep.metadata
            (ep.native || !(k in names(obj.epochs))) && (obj.epochs[!, k] = v)
        end
        _info("Epoch conditions: $(join(unique(ep.condition), ", "))")
    end
    _initialize_locs!(obj)
    is_306 = length(magnetometers) == 102 && length(gradiometers) == 204
    l, l_origin =
        channel_locs === :fiff ? _fiff_locs_origin(mi, clabels) : (nothing, Float64[])
    if !isnothing(l) && nrow(l) > 0
        add_locs!(obj; locs = l)
        # head coordinates in meters (re-centered on the fitted head sphere)
        _set_locs_coord!(obj, "", "m")
        # center subtracted from the head coordinates (m), for locs_head_frame()
        isempty(l_origin) || (obj.header.recording[:locs_origin] = l_origin)
    elseif channel_locs !== :none && is_306
        # the bundled layout describes the 306-channel Vectorview/TRIUX helmet only
        channel_locs === :fiff &&
            _info("Using the bundled 306-channel Vectorview/TRIUX layout")
        lay = import_locs_csv(joinpath(NA.res_path, "meg_306flattened.csv"))
        lay[!, :label] = _match_labels(lay[!, :label], clabels)
        add_locs!(obj; locs = lay)
    elseif channel_locs !== :none
        _info("No channel locations available; OBJ.locs left empty")
    end

    _imported(obj)

    return obj
end

"""
    _fiff_segments(fiff, file_name, category)

Averages or epochs of a FIFF file without raw data (`fiff`: see `load_fiff()`): the average or the epochs of the condition `category` (name, number or `nothing`).

# Returns

Named tuple:
- `data::Array{Float64, 3}`: channels × samples × epochs, not calibrated
- `first_samp::Int64`: first sample relative to the trigger
- `averaged::Bool`: is it an average
- `condition::Vector{String}`: condition of each epoch
- `t_event::Vector{Float64}`: time of the event of each epoch from the start of the acquisition (s; empty: unknown)
- `nave::Int64`: number of averaged epochs (0: not averaged or not known)
- `native::Bool`: are the metadata the epochs table of an object, written by `export_fiff()`
- `metadata`: `name => values` of the metadata of the epochs
- `notes`: header notes
"""
function _fiff_segments(
    fiff::Dict{Symbol, Any},
    file_name::String,
    category::Union{Nothing, String, Int64},
)
    # number of the category in the list of their names
    function find_cat(cats)
        i = category isa Int64 ? category : findfirst(==(category), cats)
        (isnothing(i) || !(1 <= i <= length(cats))) && throw(
            ArgumentError(
                "Category $(repr(category)) not found in $file_name; categories: $(join(cats, ", ")).",
            ),
        )
        return i
    end
    bl_note(b) =
        "Baseline" =>
            isnothing(b) ? "" : "$(round(b[1]; digits = 4)) to $(round(b[2]; digits = 4)) s"
    none = Pair{String, Vector}[]

    ep = fiff[:epochs]
    if isnothing(ep)
        ev = fiff[:evoked]
        # averages, not their standard errors (unless there is nothing else)
        ave = Base.filter(x -> x[:kind] == "average", ev)
        isempty(ave) && (ave = ev)
        cats = [x[:comment] for x in ave]
        k = isnothing(category) ? 1 : find_cat(cats)
        isnothing(category) && length(cats) > 1 &&
            _info(
                "$file_name contains $(length(cats)) averages ($(join(cats, ", "))): importing $(cats[1]) (see the argument `category`)",
            )
        a = ave[k]
        return (;
            data = reshape(a[:data], size(a[:data])..., 1),
            first_samp = a[:first_samp],
            averaged = true,
            condition = [a[:comment]],
            t_event = Float64[],
            nave = max(0, a[:nave]),
            native = false,
            metadata = none,
            notes = [
                "Averaged epochs" => a[:nave] > 0 ? string(a[:nave]) : "",
                bl_note(a[:baseline]),
                "Type of the average" => a[:kind] == "average" ? "" : a[:kind],
            ],
        )
    end

    # epochs, with the next parts of split files
    parts = [ep]
    visited = Set([abspath(file_name)])
    next_file = ep[:next_file]
    while !isnothing(next_file) && !(abspath(next_file) in visited)
        if !isfile(next_file)
            _warn(
                "Next part of split FIFF file not found: $next_file; data are incomplete.",
            )
            break
        end
        push!(visited, abspath(next_file))
        part = first(load_fiff(next_file))
        (
            part[:meas_info][:ch_names] == fiff[:meas_info][:ch_names] &&
            !isnothing(part[:epochs])
        ) ||
            throw(ArgumentError("$next_file does not match the channels of $file_name."))
        push!(parts, part[:epochs])
        next_file = part[:epochs][:next_file]
    end
    data = length(parts) == 1 ? ep[:data] : cat([p[:data] for p in parts]...; dims = 3)
    n = size(data, 3)
    events = reduce(vcat, [p[:events] for p in parts])
    event_id = merge([p[:event_id] for p in parts]...)
    has_events = size(events, 1) == n
    condition =
        has_events ? [get(event_id, id, string(id)) for id in events[:, 3]] : fill("", n)
    # the samples of the events are those of the recording (its sampling rate may be higher)
    raw_sfreq = something(ep[:raw_sfreq], fiff[:meas_info][:sfreq])
    t_event = has_events ? events[:, 1] ./ raw_sfreq : Float64[]
    md =
        all(p -> !isnothing(p[:metadata]), parts) ?
        reduce(vcat, [p[:metadata] for p in parts]) : []

    idx = collect(1:n)
    if !isnothing(category)
        cats = unique(condition)
        idx = findall(==(cats[find_cat(cats)]), condition)
    end
    metadata = copy(none)
    if !isempty(md)
        for k in unique(reduce(vcat, [collect(String, keys(d)) for d in md]))
            v = [(x = get(d, k, nothing); isnothing(x) ? missing : x) for d in md[idx]]
            push!(metadata, k => identity.(v))
        end
    end
    # epochs table written by export_fiff()
    cols = first.(metadata)
    native = all(in(cols), ("condition", "source", "reject", "onset"))
    if native
        num(x) = x isa Real ? Float64(x) : NaN
        v = Dict(metadata)
        # (the conditions are those of the events, which may have been changed)
        cond0 = v["condition"]
        for (k, i) in enumerate(idx)
            isequal(cond0[k], "") && condition[i] == "epoch" && (condition[i] = "")
        end
        metadata = Pair{String, Vector}[
            k == "source" ? k => String[ismissing(y) ? "" : string(y) for y in x] :
            k == "reject" ? k => Bool[isequal(y, true) for y in x] :
            k == "onset" ? k => num.(x) : k => x for
            (k, x) in metadata if k != "condition"
        ]
    end
    return (;
        data = length(idx) == n ? data : data[:, :, idx],
        first_samp = ep[:first_samp],
        averaged = false,
        condition = condition[idx],
        t_event = has_events ? t_event[idx] : Float64[],
        nave = 0,
        native,
        metadata,
        notes = [bl_note(ep[:baseline])],
    )
end

"""
    _fiff_epoch_markers(mrk, ep, l, fs)

Markers of epochs of a FIFF file.

# Arguments

- `mrk::DataFrame`: annotations, `:start` from the start of the acquisition (s)
- `ep::NamedTuple`: see `_fiff_segments()`
- `l::Int64`: epoch length in samples
- `fs::Real`: sampling rate

# Returns

- `DataFrame`: the parts of the annotations within each epoch, and the event of each epoch (type `stim`, value: condition), unless there is such an annotation or the file was written by `export_fiff()` (all markers are annotations); `:start` from the start of the first epoch (s)
"""
function _fiff_epoch_markers(
    mrk::DataFrame,
    ep::NamedTuple,
    l::Int64,
    fs::Real,
)::DataFrame
    out = mrk[1:0, :]
    ep.averaged && return out
    # time of the first sample relative to the event, epoch duration, half a sample
    t1, dur, h = ep.first_samp / fs, l / fs, 0.5 / fs
    for k in axes(ep.condition, 1)
        has_event = false
        for i in (isempty(ep.t_event) ? (1:0) : axes(mrk, 1))
            a = mrk[i, :start] - ep.t_event[k] - t1
            b = a + mrk[i, :length]
            # starts within the epoch, or continues from before it (not in files written by
            # export_fiff(): each marker of the object belongs to the epoch where it starts)
            (-h <= a < dur - h || (!ep.native && a < -h && b > h)) || continue
            s = max(a, 0.0)
            push!(out, mrk[i, :])
            out[end, :start] = (k - 1) * dur + s
            a < -h && (out[end, :length] = b - s)
            has_event |= abs(a + t1) <= h && mrk[i, :value] == ep.condition[k]
        end
        (ep.native || has_event || !(0 <= -t1 < dur)) && continue
        push!(
            out,
            (; type = "stim", start = (k - 1) * dur - t1, length = 0.0,
                value = ep.condition[k], channel = String[]);
            cols = :subset, promote = true,
        )
    end
    return out
end

"""
    import_locs_fiff(file_name; <keyword arguments>)

Load channel locations from a FIFF file (raw, evoked or any file with measurement info).

MEG sensor positions are transformed from the device to the head frame (when the device → head transform is present), EEG electrode positions are taken from the head frame.

Coordinates are kept in meters, centered on a sphere fitted to the head-shape digitization (or to the channel positions). Functions that need coordinates on the unit sphere (plots, topographic interpolation) scale them internally (`locs_head_frame()` restores the head frame of the positions imported with the signals by `import_fiff()`). Reference MEG sensors and channels without positions are omitted.

Sensor orientations (coil normals) are not stored.

# Arguments

- `file_name::String`: path to the `.fif` or `.fiff` file (or gzip-compressed: `.fif.gz`, `.fiff.gz`)
- `clean_labels::Bool=true`: normalize channel labels (as in `import_fiff()`)

# Returns

- `DataFrame`: channel locations (`label`, `loc_radius`, `loc_theta`, `loc_x`, `loc_y`, `loc_z`, `loc_radius_sph`, `loc_theta_sph`, `loc_phi_sph`); labels match those created by `import_fiff()`

# See also

`import_locs()`, `import_dig()`
"""
function import_locs_fiff(file_name::String; clean_labels::Bool = true)::DataFrame
    detect_format(file_name) === :fiff ||
        throw(ArgumentError("$file_name is not FIFF file."))
    fiff, _, _ = load_fiff(file_name; read_data = false)
    mi = fiff[:meas_info]
    return _fiff_locs(mi, _fiff_labels(mi; clean = clean_labels))
end

# EEG reference: "average" if the projector of the average reference (kind 10) has been applied to
# the signals, "custom" if the signals were re-referenced (the reference is not stored), "": unknown
function _fiff_reference(ssp::Vector{Dict{Symbol, Any}}, custom_ref)::String
    on(x) = !isnothing(x) && any(!iszero, x)
    any(p -> !isnothing(p[:kind]) && 10 in p[:kind] && on(p[:active]), ssp) &&
        return "average"
    return on(custom_ref) ? "custom" : ""
end
