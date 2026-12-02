export export_bem
export export_src
export export_fwd

# FIFF codes of NeuroAnalyzer frames
const _FRAME_FIFF = Dict(:head => 4, :tkr => 5)

function _check_export(file_name::String, overwrite::Bool, ext::Tuple)::Nothing
    any(e -> endswith(lowercase(file_name), e), ext) ||
        throw(ArgumentError("file_name must end with $(join(ext, " or "))."))
    !overwrite && isfile(file_name) &&
        throw(ArgumentError("File $file_name cannot be saved, to overwrite use overwrite=true."))
    return nothing
end

"""
    export_bem(file_name, bem; <keyword arguments>)

Save a boundary element model as a FIFF file of MNE-Python: BEM surfaces (`*-bem.fif`, `mne.read_bem_surfaces()`) or, if the model has a solution, a BEM solution (`*-bem-sol.fif`, `mne.read_bem_solution()`, `make_forward_solution()`). The surfaces are stored outermost first and the blocks of the solution matrix are reordered accordingly (as MNE-Python); coordinates are converted from mm to m.

# Arguments

- `file_name::String`: name of the file to save (`.fif`)
- `bem::NeuroAnalyzer.BEM`
- `overwrite::Bool=false`: overwrite an existing file

# Returns

- `Nothing`
"""
function export_bem(file_name::String, bem::NeuroAnalyzer.BEM; overwrite::Bool = false)::Nothing
    _check_export(file_name, overwrite, (".fif", ".fiff"))
    haskey(_FRAME_FIFF, bem.frame) || throw(ArgumentError("bem must be in the :tkr or :head frame."))
    !isempty(bem.solution) && bem.method !== :linear &&
        throw(ArgumentError("Only linear collocation solutions can be saved."))
    cf = _FRAME_FIFF[bem.frame]
    ns = length(bem.surfaces)
    # surface identifiers: from the names, otherwise by position (1: brain, 3: skull, 4: head)
    ids = Dict("inner_skull" => 1, "csf" => 2, "outer_skull" => 3, "scalp" => 4)
    default = ns == 1 ? [1] : ns == 3 ? [1, 3, 4] : collect(1:ns)
    sid = [get(ids, string(get(s.header, :surface, "")), default[i]) for (i, s) in enumerate(bem.surfaces)]
    order = ns:-1:1                              # outermost first
    tag(x) = _find_fiff_tag(x)
    blk(x) = _find_fiff_block(x)
    _fiff_new_file(file_name) do io
        _fiff_start_block(io, blk("bem"))
        _fiff_write_int(io, tag("bem_coord_frame"), cf)
        for i in order
            s = bem.surfaces[i]
            nn = haskey(s.values, :normals) && size(s.values[:normals], 2) == 3 ? s.values[:normals] :
                 _vertex_normals(s.vertices, s.faces)
            _fiff_start_block(io, blk("bem_surf"))
            _fiff_write_float(io, tag("bem_sigma"), bem.conductivity[i])
            _fiff_write_int(io, tag("bem_surf_id"), sid[i])
            _fiff_write_int(io, tag("mne_coord_frame"), cf)
            _fiff_write_int(io, tag("bem_surf_nnode"), size(s.vertices, 1))
            _fiff_write_int(io, tag("bem_surf_ntri"), size(s.faces, 1))
            _fiff_write_float_matrix(io, tag("bem_surf_nodes"), s.vertices ./ 1000)
            _fiff_write_int_matrix(io, tag("bem_surf_triangles"), s.faces)
            _fiff_write_float_matrix(io, tag("bem_surf_normals"), nn)
            _fiff_end_block(io, blk("bem_surf"))
        end
        if !isempty(bem.solution)
            n = [size(s.vertices, 1) for s in bem.surfaces]
            off = cumsum([0; n])
            idx = reduce(vcat, [collect((off[i] + 1):off[i + 1]) for i in order])
            _fiff_write_int(io, tag("bem_approx"), 2)
            _fiff_write_float_matrix(io, tag("bem_pot_solution"), bem.solution[idx, idx])
        end
        _fiff_end_block(io, blk("bem"))
    end
    _info("Saved: BEM ($ns layer$(ns == 1 ? "" : "s")$(isempty(bem.solution) ? "" : ", solution")) to $file_name")
    return nothing
end

# source spaces of a SOURCESPACE (frame of the source space; mm → m)
function _write_src(io::IO, src::NeuroAnalyzer.SOURCESPACE, T::Union{Nothing, AbstractMatrix{<:Real}} = nothing)
    tag(x) = _find_fiff_tag(x)
    blk(x) = _find_fiff_block(x)
    pos = isnothing(T) ? src.pos : _apply_transform(T, src.pos)
    nn = isnothing(T) ? src.normals : src.normals * permutedims(T[1:3, 1:3])
    frame = isnothing(T) ? src.frame : :tkr
    cf = _FRAME_FIFF[frame]
    types = Dict(:surface => 1, :volume => 2, :discrete => 3)
    hemi = Dict(:lh => 101, :rh => 102)
    for k in eachindex(src.spaces)
        sel = findall(==(k), src.space)
        kind = src.kind[k]
        info = get(get(src.header, :spaces, Dict{Symbol, Any}[]), k, Dict{Symbol, Any}())
        _fiff_start_block(io, blk("mne_source_space"))
        _fiff_write_int(io, tag("mne_source_space_type"), types[kind])
        _fiff_write_int(io, tag("mne_source_space_id"), get(hemi, src.spaces[k], -1))
        haskey(src.header, :subject) && !isempty(src.header[:subject]) &&
            _fiff_write_string(io, tag("subj_his_id"), src.header[:subject])
        _fiff_write_int(io, tag("mne_coord_frame"), cf)
        if kind === :volume && haskey(info, :shape) && haskey(info, :vox2mm)
            # full grid: all points, sources in use selected
            shape = info[:shape]
            V = info[:vox2mm]
            grid = [Float64[i, j, l] for l in 0:(shape[3] - 1) for j in 0:(shape[2] - 1) for i in 0:(shape[1] - 1)]
            g = _apply_transform(V, permutedims(reduce(hcat, grid)))
            isnothing(T) || (g = _apply_transform(T, g))
            inuse = zeros(Int64, size(g, 1))
            inuse[src.vertices[sel]] .= 1
            gn = repeat([0.0 0.0 1.0], size(g, 1))
            _fiff_write_int(io, tag("mne_source_space_npoints"), size(g, 1))
            _fiff_write_float_matrix(io, tag("mne_source_space_points"), g ./ 1000)
            _fiff_write_float_matrix(io, tag("mne_source_space_normals"), gn)
            _fiff_write_int(io, tag("mne_source_space_selection"), inuse)
            _fiff_write_int(io, tag("mne_source_space_nuse"), length(sel))
            _fiff_write_int(io, tag("mne_source_space_voxel_dims"), shape)
            Vm = Matrix{Float64}(V)
            isnothing(T) || (Vm = T * Vm)
            Vm[1:3, 4] ./= 1000
            Vm[1:3, 1:3] ./= 1000
            _fiff_write_coord_trans(io, 2001, cf, Vm)
            # parent MRI (required by MNE-Python; no MRI interpolator)
            _fiff_start_block(io, blk("mne_parent_mri_file"))
            _fiff_write_string(io, tag("mne_file_name"), string(get(src.header, :mri_file, "unknown")))
            _fiff_end_block(io, blk("mne_parent_mri_file"))
        else
            # points in use only (surfaces: the triangles between them)
            np = length(sel)
            _fiff_write_int(io, tag("mne_source_space_npoints"), np)
            _fiff_write_float_matrix(io, tag("mne_source_space_points"), pos[sel, :] ./ 1000)
            _fiff_write_float_matrix(io, tag("mne_source_space_normals"), nn[sel, :])
            _fiff_write_int(io, tag("mne_source_space_selection"), ones(Int64, np))
            _fiff_write_int(io, tag("mne_source_space_nuse"), np)
            t = src.triangles[k]
            if !isempty(t)
                _fiff_write_int(io, tag("mne_source_space_ntri"), size(t, 1))
                _fiff_write_int_matrix(io, tag("mne_source_space_triangles"), t)
                _fiff_write_int(io, tag("mne_source_space_nuse_tri"), size(t, 1))
                _fiff_write_int_matrix(io, tag("mne_source_space_use_triangles"), t)
            end
        end
        _fiff_end_block(io, blk("mne_source_space"))
    end
    return nothing
end

"""
    export_src(file_name, src; <keyword arguments>)

Save a source space as a FIFF file of MNE-Python (`*-src.fif`, `mne.read_source_spaces()`). Cortical surfaces and discrete points: the sources in use and the triangles between them (the full surfaces are not stored: the vertex numbers of MNE-Python refer to the sources); volume grids: the full grid with the sources in use. Coordinates are converted from mm to m.

# Arguments

- `file_name::String`: name of the file to save (`*-src.fif`)
- `src::NeuroAnalyzer.SOURCESPACE`: source space in the `:tkr` (MRI) or `:head` frame
- `overwrite::Bool=false`: overwrite an existing file

# Returns

- `Nothing`
"""
function export_src(file_name::String, src::NeuroAnalyzer.SOURCESPACE; overwrite::Bool = false)::Nothing
    _check_export(file_name, overwrite, (".fif", ".fiff"))
    haskey(_FRAME_FIFF, src.frame) || throw(ArgumentError("src must be in the :tkr or :head frame."))
    _fiff_new_file(file_name) do io
        _fiff_start_block(io, _find_fiff_block("mne"))
        _write_src(io, src)
        _fiff_end_block(io, _find_fiff_block("mne"))
    end
    _info("Saved: source space ($(size(src.pos, 1)) sources) to $file_name")
    return nothing
end

"""
    export_fwd(file_name, fwd; <keyword arguments>)

Save a forward solution as a FIFF file of MNE-Python (`*-fwd.fif`, `mne.read_forward_solution()`): the gain matrix (MEG and EEG), the channels (positions, coil types and the device → head transform when known: `forward()`, `import_fwd()`), the source space (in the frame of the MRI, `export_src()`) and the MRI → head transform. Free orientation only.

# Arguments

- `file_name::String`: name of the file to save (`*-fwd.fif`)
- `fwd::NeuroAnalyzer.FORWARD`: forward solution in the head frame, with the MRI → head transform (`header[:mri_head_t]`)
- `overwrite::Bool=false`: overwrite an existing file

# Returns

- `Nothing`
"""
function export_fwd(file_name::String, fwd::NeuroAnalyzer.FORWARD; overwrite::Bool = false)::Nothing
    _check_export(file_name, overwrite, (".fif", ".fiff"))
    fwd.orientation === :free || throw(ArgumentError("Only free orientation forward solutions can be saved."))
    fwd.frame === :head || throw(ArgumentError("fwd must be in the head frame."))
    mh = get(fwd.header, :mri_head_t, nothing)
    isnothing(mh) && throw(ArgumentError("fwd has no MRI → head transform (header[:mri_head_t])."))
    mri_head = Matrix{Float64}(mh)
    tag(x) = _find_fiff_tag(x)
    blk(x) = _find_fiff_block(x)
    nch = length(fwd.labels)
    chs = get(fwd.header, :ch_info, nothing)
    kinds = Dict("eeg" => 2, "mag" => 1, "grad" => 1)
    _fiff_new_file(file_name) do io
        _fiff_start_block(io, blk("mne"))
        # MRI → head transform
        _fiff_start_block(io, blk("mne_parent_mri_file"))
        Tm = copy(mri_head)
        Tm[1:3, 4] ./= 1000
        _fiff_write_coord_trans(io, 5, 4, Tm)
        _fiff_end_block(io, blk("mne_parent_mri_file"))
        # channels
        _fiff_start_block(io, blk("mne_parent_meas_file"))
        dh = get(fwd.header, :dev_head_t, nothing)
        if !isnothing(dh)
            D = Matrix{Float64}(dh)
            D[1:3, 4] ./= 1000
            _fiff_write_coord_trans(io, 1, 4, D)
        end
        _fiff_write_int(io, tag("nchan"), nch)
        for i in 1:nch
            ch = isnothing(chs) ? nothing : chs[i]
            _fiff_write_ch_info(
                io;
                scan_no = i,
                log_no = i,
                kind = isnothing(ch) ? kinds[fwd.channel_type[i]] : ch.kind,
                range = 1.0,
                cal = 1.0,
                coil_type = isnothing(ch) ? (fwd.channel_type[i] == "eeg" ? 1 : 0) : ch.coil_type,
                loc = isnothing(ch) ? zeros(12) : ch.loc,
                unit = isnothing(ch) ? (fwd.channel_type[i] == "eeg" ? 107 : 112) : ch.unit,
                unit_mul = 0,
                ch_name = first(fwd.labels[i], 15),
            )
        end
        bads = String.(get(fwd.header, :bads, String[]))
        if !isempty(bads)
            _fiff_start_block(io, blk("bad_channels"))
            _fiff_write_name_list(io, tag("mne_ch_name_list"), bads)
            _fiff_end_block(io, blk("bad_channels"))
        end
        _fiff_end_block(io, blk("mne_parent_meas_file"))
        # source spaces (frame of the MRI)
        _write_src(io, fwd.src, inv(mri_head))
        # forward solutions: MEG, EEG
        ns = size(fwd.src.pos, 1)
        for (method, sel) in ((1, findall(!=("eeg"), fwd.channel_type)), (2, findall(==("eeg"), fwd.channel_type)))
            isempty(sel) && continue
            _fiff_start_block(io, blk("mne_forward_solution"))
            _fiff_write_int(io, tag("mne_included_methods"), method)
            _fiff_write_int(io, tag("mne_coord_frame"), 4)
            _fiff_write_int(io, tag("mne_source_orientation"), 2)
            _fiff_write_int(io, tag("mne_source_space_npoints"), ns)
            _fiff_write_int(io, tag("nchan"), length(sel))
            _fiff_start_block(io, blk("mne_named_matrix"))
            _fiff_write_int(io, tag("mne_nrow"), 3 * ns)
            _fiff_write_int(io, tag("mne_ncol"), length(sel))
            _fiff_write_name_list(io, tag("mne_col_names"), fwd.labels[sel])
            _fiff_write_float_matrix(io, tag("mne_forward_solution"), permutedims(fwd.gain[sel, :]))
            _fiff_end_block(io, blk("mne_named_matrix"))
            _fiff_end_block(io, blk("mne_forward_solution"))
        end
        _fiff_end_block(io, blk("mne"))
    end
    _info("Saved: forward solution ($nch channels, $(size(fwd.src.pos, 1)) sources) to $file_name")
    return nothing
end
