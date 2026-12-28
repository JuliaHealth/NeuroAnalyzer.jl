export import_fwd

# FIFF included methods of forward solutions (FIFFV_MNE_MEG, FIFFV_MNE_EEG) and orientations
const _FIFF_FWD_METHOD = Dict(1 => "MEG", 2 => "EEG")
const _FIFF_FWD_ORI = Dict(1 => :fixed, 2 => :free)
# units of the lead field per channel type (per A·m); axial gradiometers (CTF, Magnes, KIT)
# measure the field difference in T, see _fwd_channel_unit()
const _FWD_UNITS = Dict("eeg" => "V/Am", "mag" => "T/Am", "grad" => "T/m/Am")
# factor from the units of the lead field to the units of NeuroAnalyzer signals (μV, fT, fT/cm)
const _FWD_TO_NA = Dict("V/Am" => 1e6, "T/Am" => 1e15, "T/m/Am" => 1e13)

"""
    import_fwd(file_name)

Load a forward solution (lead field) of MNE-Python (`*-fwd.fif`, made by `make_forward_solution()` or MNE-C `mne_forward_solution`) and return a `NeuroAnalyzer.FORWARD` object. MNE-Python saves forward solutions with free orientation; fixed orientation files are written by MNE-C (`--fixed`).

The gain matrix has one row per channel (MEG channels first, then EEG, as in the file) and one column per source (fixed orientation: dipole along the normal of the cortex) or three columns per source (free orientation: dipoles along x, y, z of the frame of the forward solution, usually the head frame). Units (per A·m of the dipole moment): V for EEG, T for magnetometers and axial gradiometers (e.g. CTF), T/m for planar gradiometers (`header[:units]`); NeuroAnalyzer signals are in μV, fT and fT/cm.

The sources (the source spaces stored in the file, `import_src()`) are transformed to the frame of the forward solution with the MRI → head transform of the file (`header[:mri_head_t]`, mm).

# Arguments

- `file_name::String`: name of the file to load (`.fif`, `.fif.gz`)

# Returns

- `NeuroAnalyzer.FORWARD`

# See also

`export_fwd()`, `forward()`, `inverse_operator()`
"""
function import_fwd(file_name::String)::NA.FORWARD
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    _is_fiff_name(file_name) ||
        throw(ArgumentError("$file_name is not a FIFF file (.fif, .fif.gz)."))

    _, _, _, fo = _fiff_read_tags(file_name; skip = _FIFF_SRC_SKIP)
    fwd_insts = _fiff_instances(fo, "mne_forward_solution")
    nm_insts = _fiff_instances(fo, "mne_named_matrix")
    isempty(fwd_insts) && throw(ArgumentError("$file_name contains no forward solution."))
    length(nm_insts) == length(fwd_insts) ||
        throw(ArgumentError("$file_name: one gain matrix per forward solution expected."))

    # gain matrices of the forward solution blocks (MEG, EEG)
    gains = Matrix{Float64}[]
    labels = String[]
    oris = Symbol[]
    frames = Int64[]
    npts = Int64[]
    methods = String[]
    for (fi, ni) in zip(fwd_insts, nm_insts)
        g(t) = _fiff_get(fo, t; block = "mne_forward_solution", inst = fi)
        m = g("mne_included_methods")
        push!(methods, get(_FIFF_FWD_METHOD, Int(first(something(m, 0))), "unknown"))
        o = g("mne_source_orientation")
        push!(oris, get(_FIFF_FWD_ORI, Int(first(something(o, 2))), :free))
        push!(frames, Int(first(something(g("mne_coord_frame"), 4))))
        push!(npts, Int(first(something(g("mne_source_space_npoints"), 0))))
        sol = _fiff_get(fo, "mne_forward_solution"; block = "mne_named_matrix", inst = ni)
        sol isa AbstractMatrix ||
            throw(ArgumentError("$file_name: forward solution without a gain matrix."))
        # stored transposed: (sources × orientations) × channels
        push!(gains, permutedims(_f64(sol)))
        cn = _fiff_get(fo, "mne_col_names"; block = "mne_named_matrix", inst = ni)
        names = _fiff_name_list(cn)
        length(names) == size(sol, 2) ||
            throw(ArgumentError("$file_name: channel names do not match the gain matrix."))
        append!(labels, names)
    end
    allequal(oris) && allequal(frames) && allequal(npts) ||
        throw(
            ArgumentError(
                "$file_name: forward solutions with different orientations, frames or sources.",
            ),
        )
    gain = length(gains) == 1 ? gains[1] : reduce(vcat, gains)
    frame = get(_FIFF_FRAMES, frames[1], :unknown)

    # channel types: ch_info of the measurement (EEG, magnetometer, gradiometer)
    chs = Dict{String, Any}()
    for ch in _fiff_getall(fo, "ch_info")
        hasproperty(ch, :ch_name) && (chs[String(ch.ch_name)] = ch)
    end
    ch_type = [_fwd_channel_type(get(chs, l, nothing), l) for l in labels]

    # transforms (m → mm): MRI → head, device → head
    mri_head = nothing
    dev_head = nothing
    for t in _fiff_getall(fo, "coord_trans")
        t isa Tuple && length(t) == 6 || continue
        T = [t[3] 1000 .* t[4]; 0 0 0 1]
        (t[1], t[2]) == (5, 4) && (mri_head = T)
        (t[1], t[2]) == (4, 5) && (mri_head = inv(T))
        (t[1], t[2]) == (1, 4) && (dev_head = T)
    end

    # sources: in the MRI frame in the file → frame of the forward solution
    src = _fiff_src(fo, file_name)
    size(src.pos, 1) == npts[1] ||
        throw(
            ArgumentError(
                "$file_name: $(size(src.pos, 1)) sources in the source spaces, $(npts[1]) in the forward solution.",
            ),
        )
    if src.frame !== frame
        (src.frame === :tkr && frame === :head && !isnothing(mri_head)) ||
            throw(
                ArgumentError(
                    "$file_name: sources cannot be transformed from :$(src.frame) to :$frame.",
                ),
            )
        R = mri_head[1:3, 1:3]
        src = NA.SOURCESPACE(
            _apply_transform(mri_head, src.pos),
            src.normals * permutedims(R),
            src.space,
            src.vertices,
            src.spaces,
            src.kind,
            src.triangles,
            frame,
            _src_header_rotated(src.header, R),
            src.history,
        )
    end

    bads = _fiff_name_list(_fiff_get(fo, "mne_ch_name_list"; block = "bad_channels"))
    _info(
        "Imported: forward solution ($(join(methods, " + "))), $(length(labels)) channels, " *
        "$(size(src.pos, 1)) sources, $(oris[1]) orientation, frame: $frame",
    )
    header = Dict{Symbol, Any}(
        :file_name => file_name,
        :file_type => "FIFF",
        :ch_info => [get(chs, l, nothing) for l in labels],
        :methods => methods,
        :units => [
            _fwd_channel_unit(get(chs, l, nothing), t) for (l, t) in zip(labels, ch_type)
        ],
        :mri_head_t => mri_head,
        :dev_head_t => dev_head,
        :bads => bads,
    )
    return NA.FORWARD(gain, labels, ch_type, src, oris[1], frame, header, String[])
end

# channel type of a forward solution row: "eeg", "mag", "grad" (from ch_info; by name if missing)
function _fwd_channel_type(ch, label::String)::String
    if isnothing(ch)
        startswith(uppercase(label), "EEG") && return "eeg"
        return "meg"
    end
    _find_fiff_chtype(ch.kind) == "eeg" && return "eeg"
    _find_fiff_chtype(ch.kind) == "meg" || return _find_fiff_chtype(ch.kind)
    return _meg_coil_class(_find_fiff_coiltype(ch.coil_type)) in ("pgrad", "agrad") ?
           "grad" : "mag"
end

# units of a forward solution row: from the unit of the channel (ch_info; gradiometers: T or T/m),
# otherwise from the channel type
function _fwd_channel_unit(ch, type::String)::String
    !isnothing(ch) && type == "grad" && ch.unit == 112 && return _FWD_UNITS["mag"]
    return get(_FWD_UNITS, type, "")
end

# factors from the units of the rows of a forward solution to the units of NeuroAnalyzer signals
function _fwd_to_na(fwd::NA.FORWARD)::Vector{Float64}
    u = get(fwd.header, :units, nothing)
    (isnothing(u) || length(u) != length(fwd.labels)) &&
        (u = [get(_FWD_UNITS, t, "") for t in fwd.channel_type])
    return [_FWD_TO_NA[x] for x in u]
end
