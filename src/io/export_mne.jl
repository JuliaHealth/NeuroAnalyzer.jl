export export_bem
export export_src
export export_fwd
export export_inv

# FIFF codes of NeuroAnalyzer frames
const _FRAME_FIFF = Dict(:head => 4, :tkr => 5)

function _check_export(file_name::String, overwrite::Bool, ext::Tuple)::Nothing
    any(e -> endswith(lowercase(file_name), e), ext) ||
        throw(ArgumentError("file_name must end with $(join(ext, " or "))."))
    !overwrite && isfile(file_name) &&
        throw(
            ArgumentError(
                "File $file_name cannot be saved, to overwrite use overwrite=true.",
            ),
        )
    return nothing
end

"""
    export_bem(file_name, bem; <keyword arguments>)

Save a boundary element model as a FIFF file of MNE-Python: BEM surfaces (`*-bem.fif`, `mne.read_bem_surfaces()`) or, if the model has a solution, a BEM solution (`*-bem-sol.fif`, `mne.read_bem_solution()`, `make_forward_solution()`). The surfaces are stored outermost first and the blocks of the solution matrix are reordered accordingly; coordinates are converted from mm to m.

# Arguments

- `file_name::String`: name of the file to save (`.fif`)
- `bem::NeuroAnalyzer.BEM`
- `overwrite::Bool=false`: overwrite an existing file

# Returns

- `Nothing`

# See also

`export_fwd()`, `export_inv()`, `export_src()`, `export_stc()`, `export_trans()`, `export_cov()`, `import_bem()`
"""
function export_bem(file_name::String, bem::NA.BEM; overwrite::Bool = false)::Nothing
    _check_export(file_name, overwrite, (".fif", ".fiff"))
    haskey(_FRAME_FIFF, bem.frame) ||
        throw(ArgumentError("bem must be in the :tkr or :head frame."))
    !isempty(bem.solution) && bem.method !== :linear &&
        throw(ArgumentError("Only linear collocation solutions can be saved."))
    cf = _FRAME_FIFF[bem.frame]
    ns = length(bem.surfaces)
    # surface identifiers: from the names, otherwise by position (1: brain, 3: skull, 4: head)
    ids = Dict("inner_skull" => 1, "csf" => 2, "outer_skull" => 3, "scalp" => 4)
    default = ns == 1 ? [1] : ns == 3 ? [1, 3, 4] : collect(1:ns)
    sid = [
        get(ids, string(get(s.header, :surface, "")), default[i]) for
        (i, s) in enumerate(bem.surfaces)
    ]
    order = ns:-1:1                              # outermost first
    tag(x) = _find_fiff_tag(x)
    blk(x) = _find_fiff_block(x)
    _fiff_new_file(file_name) do io
        _fiff_start_block(io, blk("bem"))
        _fiff_write_int(io, tag("bem_coord_frame"), cf)
        for i in order
            s = bem.surfaces[i]
            nn =
                haskey(s.values, :normals) && size(s.values[:normals], 2) == 3 ?
                s.values[:normals] :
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
        return _fiff_end_block(io, blk("bem"))
    end
    _info(
        "Saved: BEM ($ns layer$(ns == 1 ? "" : "s")$(isempty(bem.solution) ? "" : ", solution")) to $file_name",
    )
    return nothing
end

# source spaces of a SOURCESPACE (frame of the source space; mm → m); full = true: cortical
# surfaces with the number of vertices of the full surface (`header[:spaces][k][:npoints]`), the
# sources at their vertex numbers (vertno of MNE-Python kept; the other vertices at the origin,
# not used)
function _write_src(
    io::IO,
    src::NA.SOURCESPACE,
    T::Union{Nothing, AbstractMatrix{<:Real}} = nothing;
    full::Bool = false,
)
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
            grid = [
                Float64[i, j, l] for l = 0:(shape[3] - 1) for j = 0:(shape[2] - 1) for
                i = 0:(shape[1] - 1)
            ]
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
            _fiff_write_string(
                io,
                tag("mne_file_name"),
                string(get(src.header, :mri_file, "unknown")),
            )
            _fiff_end_block(io, blk("mne_parent_mri_file"))
        elseif full && kind === :surface &&
               get(info, :npoints, 0) >= maximum(src.vertices[sel]; init = 0) > 0
            # full surface: sources at their vertex numbers, triangles between them
            npt = info[:npoints]
            v = src.vertices[sel]
            g = zeros(npt, 3)
            g[v, :] = pos[sel, :] ./ 1000
            gn = repeat([0.0 0.0 1.0], npt)
            gn[v, :] = nn[sel, :]
            inuse = zeros(Int64, npt)
            inuse[v] .= 1
            _fiff_write_int(io, tag("mne_source_space_npoints"), npt)
            _fiff_write_float_matrix(io, tag("mne_source_space_points"), g)
            _fiff_write_float_matrix(io, tag("mne_source_space_normals"), gn)
            _fiff_write_int(io, tag("mne_source_space_selection"), inuse)
            _fiff_write_int(io, tag("mne_source_space_nuse"), length(sel))
            t = src.triangles[k]
            if !isempty(t)
                tv = v[t]
                _fiff_write_int(io, tag("mne_source_space_ntri"), size(tv, 1))
                _fiff_write_int_matrix(io, tag("mne_source_space_triangles"), tv)
                _fiff_write_int(io, tag("mne_source_space_nuse_tri"), size(tv, 1))
                _fiff_write_int_matrix(io, tag("mne_source_space_use_triangles"), tv)
            end
        else
            # points in use only (surfaces: the triangles between them)
            np = length(sel)
            _fiff_write_int(io, tag("mne_source_space_npoints"), np)
            _fiff_write_float_matrix(
                io,
                tag("mne_source_space_points"),
                pos[sel, :] ./ 1000,
            )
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

Save a source space as a FIFF file of MNE-Python (`*-src.fif`, `mne.read_source_spaces()`). Cortical surfaces and discrete points: the sources in use and the triangles between them (the full surfaces are not stored: the vertex numbers refer to the sources); volume grids: the full grid with the sources in use. Coordinates are converted from mm to m.

# Arguments

- `file_name::String`: name of the file to save (`*-src.fif`)
- `src::NeuroAnalyzer.SOURCESPACE`: source space in the `:tkr` (MRI) or `:head` frame
- `overwrite::Bool=false`: overwrite an existing file

# Returns

- `Nothing`

# See also

`export_bem()`, `export_fwd()`, `export_inv()`, `export_stc()`, `export_trans()`, `export_cov()`, `import_src()`
"""
function export_src(
    file_name::String,
    src::NA.SOURCESPACE;
    overwrite::Bool = false,
)::Nothing
    _check_export(file_name, overwrite, (".fif", ".fiff"))
    haskey(_FRAME_FIFF, src.frame) ||
        throw(ArgumentError("src must be in the :tkr or :head frame."))
    _fiff_new_file(file_name) do io
        _fiff_start_block(io, _find_fiff_block("mne"))
        _write_src(io, src)
        return _fiff_end_block(io, _find_fiff_block("mne"))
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

# See also

`export_bem()`, `export_inv()`, `export_src()`, `export_stc()`, `export_trans()`, `export_cov()`, `import_fwd()`
"""
function export_fwd(file_name::String, fwd::NA.FORWARD; overwrite::Bool = false)::Nothing
    _check_export(file_name, overwrite, (".fif", ".fiff"))
    fwd.orientation === :free ||
        throw(ArgumentError("Only free orientation forward solutions can be saved."))
    fwd.frame === :head || throw(ArgumentError("fwd must be in the head frame."))
    mh = get(fwd.header, :mri_head_t, nothing)
    isnothing(mh) &&
        throw(ArgumentError("fwd has no MRI → head transform (header[:mri_head_t])."))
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
        for i = 1:nch
            ch = isnothing(chs) ? nothing : chs[i]
            _fiff_write_ch_info(
                io;
                scan_no = i,
                log_no = i,
                kind = isnothing(ch) ? kinds[fwd.channel_type[i]] : ch.kind,
                range = 1.0,
                cal = 1.0,
                coil_type = isnothing(ch) ? (fwd.channel_type[i] == "eeg" ? 1 : 0) :
                            ch.coil_type,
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
        for (method, sel) in (
            (1, findall(!=("eeg"), fwd.channel_type)),
            (2, findall(==("eeg"), fwd.channel_type)),
        )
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
            _fiff_write_float_matrix(
                io,
                tag("mne_forward_solution"),
                permutedims(fwd.gain[sel, :]),
            )
            _fiff_end_block(io, blk("mne_named_matrix"))
            _fiff_end_block(io, blk("mne_forward_solution"))
        end
        return _fiff_end_block(io, blk("mne"))
    end
    _info(
        "Saved: forward solution ($nch channels, $(size(fwd.src.pos, 1)) sources) to $file_name",
    )
    return nothing
end

"""
    export_inv(file_name, inv; <keyword arguments>)

Save an inverse operator as a FIFF file of MNE-Python (`*-inv.fif`, `mne.minimum_norm.read_inverse_operator()`, `import_inv()`), from `inverse_operator()` or `import_inv()`:

- the SVD of the whitened and weighted lead field (eigen fields, singular values, eigen leads), the orientations of the columns, the source covariance and the depth and orientation priors
- the noise covariance of the channels (SI units) with the eigen decomposition that gives the whitener of the inverse operator; it is stored as a full covariance (also for operators imported with a diagonal noise covariance)
- the projectors: those of the imported file, or the projector `proj` of `inverse_operator()` and the EEG average reference
- the channels (positions, coil types and the device → head transform when known: `forward()`, `import_fwd()`, `import_inv()`)
- the source spaces, in the frame of the inverse operator (cortical surfaces: the vertex numbers of the sources are kept when the number of vertices of the surface is known, `import_src()`), and the MRI → head transform

# Arguments

- `file_name::String`: name of the file to save (`*-inv.fif`)
- `inv::NeuroAnalyzer.INVERSE`: inverse operator in the head frame with the MRI → head transform (`header[:mri_head_t]`), or in the MRI frame
- `overwrite::Bool=false`: overwrite an existing file

# Returns

- `Nothing`

# See also

`export_bem()`, `export_fwd()`, `export_src()`, `export_stc()`, `export_trans()`, `export_cov()`, `import_inv()`
"""
function export_inv(file_name::String, inv::NA.INVERSE; overwrite::Bool = false)::Nothing
    _check_export(file_name, overwrite, (".fif", ".fiff"))
    haskey(_FRAME_FIFF, inv.frame) ||
        throw(ArgumentError("inv must be in the :head or :tkr frame."))
    mh = get(inv.header, :mri_head_t, nothing)
    if isnothing(mh)
        inv.frame === :tkr ||
            throw(ArgumentError("inv has no MRI → head transform (header[:mri_head_t])."))
        mh = Matrix{Float64}(LinearAlgebra.I, 4, 4)
    end
    mri_head = Matrix{Float64}(mh)
    tag(x) = _find_fiff_tag(x)
    blk(x) = _find_fiff_block(x)
    labels = inv.labels
    types = inv.channel_type
    nch = length(labels)
    ncol = size(inv.eigen_leads, 1)
    nsrc = size(inv.src.pos, 1)
    scale = [_na_factor(u, t) for (u, t) in zip(inv.noise_cov.units, types)]

    # noise covariance (SI) and its eigen decomposition: the rows of the whitener (SI) are the
    # eigenvectors of the non-zero eigenvalues (1 / ‖row‖²), completed by an orthonormal basis of
    # the null space (eigenvalues 0); eigen fields: zero for the null space
    W = inv.whitener .* scale'
    r = size(W, 1)
    ρ = vec(sqrt.(sum(abs2, W; dims = 2)))
    all(>(0), ρ) || throw(ArgumentError("inv has a whitener with zero rows."))
    E = W ./ ρ
    N = LinearAlgebra.nullspace(E)
    size(N, 2) >= nch - r ||
        throw(ArgumentError("inv has a whitener of rank < its number of rows."))
    eigvec = [permutedims(N[:, 1:(nch - r)]); E]
    eig = [zeros(nch - r); 1 ./ ρ .^ 2]
    fields = [zeros(size(inv.eigen_fields, 1), nch - r) inv.eigen_fields]
    C = inv.noise_cov.cov ./ (scale .* scale')
    size(C) == (nch, nch) ||
        throw(ArgumentError("The noise covariance of inv does not match the channels."))
    projs = _inv_proj_items(inv, scale)

    # channels: ch_info of the forward solution or of the file, otherwise default
    chs = get(inv.header, :ch_info, nothing)
    (isnothing(chs) || length(chs) != nch) && (chs = fill(nothing, nch))
    dkind = Dict("eeg" => 2, "mag" => 1, "grad" => 1)
    dcoil = Dict("eeg" => 1, "mag" => 3022, "grad" => 3012)
    dunit = Dict("eeg" => 107, "mag" => 112, "grad" => 201)
    short = _fiff_short_names(labels)
    long_names = short != labels
    function chinfo(i)
        ch = chs[i]
        isnothing(ch) && return (
            kind = dkind[types[i]],
            coil_type = dcoil[types[i]],
            loc = zeros(12),
            unit = dunit[types[i]],
        )
        return (
            kind = ch.kind,
            coil_type = ch.coil_type,
            loc = Float64.(ch.loc),
            unit = ch.unit,
        )
    end
    methods = (any(in(("mag", "grad")), types) ? 1 : 0) + (any(==("eeg"), types) ? 2 : 0)

    _fiff_new_file(file_name) do io
        _fiff_start_block(io, blk("mne"))
        # channels
        _fiff_start_block(io, blk("mne_parent_meas_file"))
        _fiff_write_string(
            io,
            tag("mne_file_name"),
            string(get(inv.header, :meas_file, "unknown")),
        )
        dh = get(inv.header, :dev_head_t, nothing)
        if !isnothing(dh)
            D = Matrix{Float64}(dh)
            D[1:3, 4] ./= 1000
            _fiff_write_coord_trans(io, 1, 4, D)
        end
        _fiff_write_int(io, tag("nchan"), nch)
        for i = 1:nch
            c = chinfo(i)
            _fiff_write_ch_info(
                io;
                scan_no = i,
                log_no = i,
                kind = c.kind,
                range = 1.0,
                cal = 1.0,
                coil_type = c.coil_type,
                loc = c.loc,
                unit = c.unit,
                unit_mul = 0,
                ch_name = short[i],
            )
        end
        if long_names
            for i = 1:nch
                c = chinfo(i)
                _fiff_start_block(io, blk("ch_info"))
                _fiff_write_int(io, tag("ch_scan_no"), i)
                _fiff_write_int(io, tag("ch_logical_no"), i)
                _fiff_write_int(io, tag("ch_kind"), c.kind)
                _fiff_write_float(io, tag("ch_range"), 1.0)
                _fiff_write_float(io, tag("ch_cal"), 1.0)
                _fiff_write_int(io, tag("ch_coil_type"), c.coil_type)
                _fiff_write_float(io, tag("ch_pos"), c.loc)
                _fiff_write_int(io, tag("ch_unit"), c.unit)
                _fiff_write_int(io, tag("ch_unit_mul"), 0)
                _fiff_write_string(io, tag("ch_dacq_name"), labels[i])
                _fiff_write_int(io, tag("ch_coord_frame"), c.kind == 1 ? 1 : 4)
                _fiff_end_block(io, blk("ch_info"))
            end
        end
        _fiff_end_block(io, blk("mne_parent_meas_file"))
        # MRI → head transform
        _fiff_start_block(io, blk("mne_parent_mri_file"))
        _fiff_write_string(
            io,
            tag("mne_file_name"),
            string(get(inv.src.header, :mri_file, "unknown")),
        )
        Tm = copy(mri_head)
        Tm[1:3, 4] ./= 1000
        _fiff_write_coord_trans(io, 5, 4, Tm)
        _fiff_end_block(io, blk("mne_parent_mri_file"))
        # projectors
        if !isempty(projs)
            _fiff_start_block(io, blk("xfit_proj"))
            for p in projs
                _fiff_start_block(io, blk("xfit_proj_item"))
                _fiff_write_string(io, tag("name"), p.description)
                _fiff_write_int(io, tag("proj_item_kind"), Int(first(something(p.kind, 1))))
                _fiff_write_int(io, tag("nchan"), length(p.ch_names))
                _fiff_write_name_list(io, tag("proj_item_ch_name_list"), p.ch_names)
                _fiff_write_float(io, tag("proj_item_time"), 0.0)
                _fiff_write_int(io, tag("proj_item_nvec"), size(p.vectors, 1))
                _fiff_write_float_matrix(io, tag("proj_item_vectors"), p.vectors)
                _fiff_write_int(io, tag("mne_proj_item_active"), p.active ? 1 : 0)
                _fiff_end_block(io, blk("xfit_proj_item"))
            end
            _fiff_end_block(io, blk("xfit_proj"))
        end
        # source spaces (frame of the inverse operator, as MNE-Python)
        _write_src(io, inv.src; full = true)
        # inverse operator
        _fiff_start_block(io, blk("mne_inverse_solution"))
        _fiff_write_int(io, tag("mne_included_methods"), methods)
        _fiff_write_int(io, tag("mne_coord_frame"), _FRAME_FIFF[inv.frame])
        _fiff_write_int(io, tag("mne_inverse_source_unit"), 202)
        _fiff_write_int(
            io,
            tag("mne_source_orientation"),
            inv.orientation === :fixed ? 1 : 2,
        )
        _fiff_write_int(io, tag("mne_source_space_npoints"), nsrc)
        _fiff_write_int(io, tag("nchan"), nch)
        _fiff_write_float_matrix(io, tag("mne_inverse_source_orientations"), inv.source_nn)
        _fiff_write_float(io, tag("mne_inverse_sing"), inv.sing)
        _write_inv_cov(
            io,
            1,
            C;
            names = labels,
            nfree = inv.noise_cov.nfree,
            eig = eig,
            eigvec = eigvec,
        )
        _write_inv_cov(io, 2, inv.source_cov)
        dp = get(inv.header, :depth_prior, nothing)
        isnothing(dp) || _write_inv_cov(io, 5, dp)
        op = get(inv.header, :orient_prior, nothing)
        isnothing(op) || _write_inv_cov(io, 6, op)
        _write_named_matrix(io, tag("mne_inverse_fields"), fields; col_names = labels)
        _write_named_matrix(io, tag("mne_inverse_leads"), permutedims(inv.eigen_leads))
        _fiff_end_block(io, blk("mne_inverse_solution"))
        return _fiff_end_block(io, blk("mne"))
    end
    _info(
        "Saved: inverse operator ($nch channels, $nsrc sources, $ncol columns, rank $(length(inv.sing))) to $file_name",
    )
    return nothing
end

# covariance block of an inverse operator: kind (1: noise, 2: source, 5: depth prior, 6: orientation
# prior); vector: diagonal; matrix: lower triangle (as MNE-Python), with its eigen decomposition
function _write_inv_cov(
    io::IO,
    kind::Int64,
    data::Union{AbstractVector{<:Real}, AbstractMatrix{<:Real}};
    names::Vector{String} = String[],
    nfree::Int64 = 1,
    eig::Union{Nothing, AbstractVector{<:Real}} = nothing,
    eigvec::Union{Nothing, AbstractMatrix{<:Real}} = nothing,
)::Nothing
    tag(x) = _find_fiff_tag(x)
    blk(x) = _find_fiff_block(x)
    n = data isa AbstractVector ? length(data) : size(data, 1)
    _fiff_start_block(io, blk("mne_cov"))
    _fiff_write_int(io, tag("mne_cov_kind"), kind)
    _fiff_write_int(io, tag("mne_cov_dim"), n)
    nfree > 0 && _fiff_write_int(io, tag("mne_cov_nfree"), nfree)
    isempty(names) || _fiff_write_name_list(io, tag("mne_row_names"), names)
    if data isa AbstractVector
        _fiff_write_double(io, tag("mne_cov_diag"), data)
    else
        _fiff_write_double(io, tag("mne_cov"), [data[r, s] for r = 1:n for s = 1:r])
    end
    if !isnothing(eig) && !isnothing(eigvec)
        _fiff_write_float_matrix(io, tag("mne_cov_eigenvectors"), eigvec)
        _fiff_write_double(io, tag("mne_cov_eigenvalues"), eig)
    end
    _fiff_end_block(io, blk("mne_cov"))
    return nothing
end

# named matrix (block mne_named_matrix): number of rows and columns, names, data
function _write_named_matrix(
    io::IO,
    kind::Integer,
    m::AbstractMatrix{<:Real};
    row_names::Vector{String} = String[],
    col_names::Vector{String} = String[],
)::Nothing
    tag(x) = _find_fiff_tag(x)
    blk(x) = _find_fiff_block(x)
    _fiff_start_block(io, blk("mne_named_matrix"))
    _fiff_write_int(io, tag("mne_nrow"), size(m, 1))
    _fiff_write_int(io, tag("mne_ncol"), size(m, 2))
    isempty(row_names) || _fiff_write_name_list(io, tag("mne_row_names"), row_names)
    isempty(col_names) || _fiff_write_name_list(io, tag("mne_col_names"), col_names)
    _fiff_write_float_matrix(io, kind, m)
    _fiff_end_block(io, blk("mne_named_matrix"))
    return nothing
end

# projection items of an inverse operator: those of the imported file (`header[:proj_items]`), or
# the vectors of the projector `header[:proj]` (units of NeuroAnalyzer → SI) and the EEG average
# reference (applied by `whitener()`), if not among them
function _inv_proj_items(inv::NA.INVERSE, scale::AbstractVector{<:Real})
    items = get(inv.header, :proj_items, nothing)
    isnothing(items) || return items
    T = @NamedTuple{
        description::String,
        kind::Any,
        ch_names::Vector{String},
        vectors::Matrix{Float64},
        active::Bool,
    }
    out = T[]
    nch = length(inv.labels)
    V = zeros(nch, 0)
    P = get(inv.header, :proj, nothing)
    if !isnothing(P)
        Psi = Matrix{Float64}(P) ./ scale .* scale'
        F = LinearAlgebra.svd(Matrix{Float64}(LinearAlgebra.I, nch, nch) .- Psi)
        V = F.U[:, F.S .> 0.5]
        size(V, 2) > 0 && push!(
            out,
            (
                description = "NeuroAnalyzer projector",
                kind = 1,
                ch_names = copy(inv.labels),
                vectors = permutedims(V),
                active = true,
            ),
        )
    end
    eeg = findall(==("eeg"), inv.channel_type)
    if !isempty(eeg)
        a = zeros(nch)
        a[eeg] .= 1 / sqrt(length(eeg))
        if LinearAlgebra.norm(a .- V * (V' * a)) > 1e-3
            push!(
                out,
                (
                    description = "Average EEG reference",
                    kind = 10,
                    ch_names = inv.labels[eeg],
                    vectors = fill(1 / sqrt(length(eeg)), 1, length(eeg)),
                    active = true,
                ),
            )
        end
    end
    return out
end
