export import_inv

# FIFF covariance kinds of inverse operators (FIFFV_MNE_*_COV)
const _FIFF_INV_COV = Dict(1 => :noise, 2 => :source, 3 => :fmri, 5 => :depth, 6 => :orient)

"""
    import_inv(file_name)

Load an inverse operator of MNE-Python or MNE-C (`*-inv.fif`, made by `make_inverse_operator()` or `mne_inverse_operator`) and return a `NeuroAnalyzer.INVERSE` object, to be applied to data with `apply_inverse()`.

The inverse operator contains the SVD of the whitened and weighted lead field (eigen fields, singular values, eigen leads), the source covariance (depth weighting and orientation prior), the noise covariance with its eigenvectors, the projectors (SSP, EEG average reference) and the source spaces (transformed to the frame of the inverse operator, usually the head frame, with the MRI → head transform of the file, `header[:mri_head_t]`, mm). The whitener is computed from the eigen decomposition of the noise covariance stored in the file, with the projectors, and converted to the units of NeuroAnalyzer signals (μV, fT, fT/cm); the minimum-norm estimates of `apply_inverse()` are in A·m.

The exponent of the depth weighting is not stored in the file (`depth`: `NaN` with depth weighting, `0` without); the depth and orientation priors are in `header[:depth_prior]` and `header[:orient_prior]`. Inverse operators with the eigen leads already weighted by the source covariance (MNE-C) are converted.

Inverse operators with a diagonal noise covariance: `apply_inverse()` of MNE-Python (1.13) scales the noise covariance by the number of averages twice (`prepare_inverse_operator()`), so that its estimates are larger by `√nave` than those of NeuroAnalyzer, which scales it once (as for full noise covariances); with `nave = 1`, the estimates are the same.

# Arguments

- `file_name::String`: name of the file to load (`.fif`, `.fif.gz`)

# Returns

- `NeuroAnalyzer.INVERSE`

# See also

`export_inv()`, `inverse_operator()`, `apply_inverse()`
"""
function import_inv(file_name::String)::NA.INVERSE
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    _is_fiff_name(file_name) ||
        throw(ArgumentError("$file_name is not a FIFF file (.fif, .fif.gz)."))

    _, _, _, fo = _fiff_read_tags(file_name; skip = _FIFF_SRC_SKIP)
    isempty(_fiff_instances(fo, "mne_inverse_solution")) &&
        throw(ArgumentError("$file_name contains no inverse operator."))
    g(t) = _fiff_get(fo, t; block = "mne_inverse_solution")
    ori = Int(first(something(g("mne_source_orientation"), 0)))
    ori in (1, 2) || throw(ArgumentError("$file_name: unknown source orientation."))
    orientation = ori == 1 ? :fixed : :free
    frame = get(_FIFF_FRAMES, Int(first(something(g("mne_coord_frame"), 0))), :unknown)
    frame in (:head, :tkr) ||
        throw(
            ArgumentError(
                "$file_name: only inverse operators in the head or MRI frame are supported.",
            ),
        )
    nsrc = Int(first(something(g("mne_source_space_npoints"), 0)))
    source_nn = g("mne_inverse_source_orientations")
    sing = g("mne_inverse_sing")
    (source_nn isa AbstractMatrix && !isnothing(sing)) ||
        throw(
            ArgumentError(
                "$file_name: corrupted inverse operator (source orientations, singular values).",
            ),
        )
    source_nn = Float64.(source_nn)
    sing = Float64.(vec(sing))

    # eigen leads (columns × k) and eigen fields (k × channels): named matrices
    leads = nothing
    weighted = false
    fields = nothing
    field_names = String[]
    for i in _fiff_instances(fo, "mne_named_matrix")
        m(t) = _fiff_get(fo, t; block = "mne_named_matrix", inst = i)
        if !isnothing(m("mne_inverse_leads"))
            leads = permutedims(_f64(m("mne_inverse_leads")))
        elseif !isnothing(m("mne_inverse_leads_weighted"))
            leads = permutedims(_f64(m("mne_inverse_leads_weighted")))
            weighted = true
        elseif !isnothing(m("mne_inverse_fields"))
            fields = _f64(m("mne_inverse_fields"))
            field_names = _fiff_name_list(m("mne_col_names"))
        end
    end
    (isnothing(leads) || isnothing(fields)) &&
        throw(ArgumentError("$file_name: eigen leads or eigen fields not found."))

    # covariances: noise (channels), source, depth and orientation priors (columns)
    covs = Dict{Symbol, Any}()
    for i in _fiff_instances(fo, "mne_cov")
        c(t) = _fiff_get(fo, t; block = "mne_cov", inst = i)
        kind = get(_FIFF_INV_COV, Int(first(something(c("mne_cov_kind"), 0))), :unknown)
        n = Int(first(something(c("mne_cov_dim"), 0)))
        full = c("mne_cov")
        diag = c("mne_cov_diag")
        data = if !isnothing(diag)
            Float64.(vec(diag))
        elseif !isnothing(full)
            v = Float64.(vec(full))
            if length(v) == n * n
                reshape(v, n, n)
            else
                length(v) == n * (n + 1) ÷ 2 ||
                    throw(ArgumentError("$file_name: corrupted covariance."))
                a = zeros(n, n)
                k = 0
                for r = 1:n, s = 1:r
                    k += 1
                    a[r, s] = a[s, r] = v[k]
                end
                a
            end
        else
            nothing
        end
        eig = c("mne_cov_eigenvalues")
        eigvec = c("mne_cov_eigenvectors")
        covs[kind] = (
            data = data,
            names = _fiff_name_list(c("mne_row_names")),
            nfree = Int(first(something(c("mne_cov_nfree"), 0))),
            eig = isnothing(eig) ? nothing : Float64.(vec(eig)),
            eigvec = isnothing(eigvec) ? nothing : Float64.(eigvec),
        )
    end
    (haskey(covs, :noise) && haskey(covs, :source)) ||
        throw(ArgumentError("$file_name: noise or source covariance not found."))
    nz = covs[:noise]
    labels = isempty(nz.names) ? field_names : nz.names
    nch = length(labels)

    # channel types (measurement information of the file) and units
    chs = Dict{String, Any}()
    for ch in _fiff_getall(fo, "ch_info")
        hasproperty(ch, :ch_name) && (chs[String(ch.ch_name)] = ch)
    end
    types =
        [haskey(chs, l) ? _fwd_channel_type(chs[l], l) : _type_from_name(l) for l in labels]
    na = [_na_unit(t, get(chs, l, nothing)) for (l, t) in zip(labels, types)]
    scale = first.(na)
    units = last.(na)

    # noise covariance (SI) and its eigen decomposition (as prepare_inverse_operator() of
    # MNE-Python: a diagonal covariance is its own eigen decomposition)
    C = nz.data isa AbstractVector ? Matrix(LinearAlgebra.Diagonal(nz.data)) : nz.data
    size(C) == (nch, nch) ||
        throw(ArgumentError("$file_name: noise covariance does not match the channels."))
    eig, eigvec = if nz.data isa AbstractVector
        nz.data, Matrix{Float64}(LinearAlgebra.I, nch, nch)
    elseif !isnothing(nz.eig) && !isnothing(nz.eigvec)
        nz.eig, nz.eigvec
    else
        throw(ArgumentError("$file_name: eigenvectors of the noise covariance not found."))
    end

    # projectors (SI) and whitener (compute_whitener() of MNE-Python: rows of eigvec are the
    # eigenvectors), converted to NeuroAnalyzer units: data_SI = data ./ scale
    projs = _fiff_projs(fo)
    P = _fiff_projector(projs, labels)
    nzero = eig .> 0
    W = (eigvec .* (1 ./ sqrt.(max.(eig, 0))))[nzero, :]
    # rank of the inverse operator (compute_rank_inverse() of MNE-Python)
    rank =
        nz.data isa AbstractVector ? nch - _fiff_projector_rank(projs, labels) :
        count(nzero)
    # eigen fields of the whitened channels: columns of the non-zero rows of the whitener (files
    # of MNE-Python: all channels, MNE-C: the non-zero components)
    size(fields, 2) == nch ? (fields = fields[:, nzero]) :
    size(fields, 2) == count(nzero) ||
    throw(ArgumentError("$file_name: eigen fields do not match the noise covariance."))
    k = min(length(sing), rank)
    W = (W * P) ./ scale'

    # source covariance; weighted eigen leads (MNE-C) → unweighted
    source_cov = covs[:source].data
    source_cov isa AbstractVector || (source_cov = LinearAlgebra.diag(source_cov))
    weighted && (leads = leads ./ sqrt.(source_cov))
    ncol = size(leads, 1)
    ncol == length(source_cov) == size(source_nn, 1) ||
        throw(
            ArgumentError(
                "$file_name: eigen leads, source covariance and orientations do not match.",
            ),
        )

    # source spaces, in the frame of the inverse operator
    mri_head = nothing
    dev_head = nothing
    for t in _fiff_getall(fo, "coord_trans")
        t isa Tuple && length(t) == 6 || continue
        T = [t[3] 1000 .* t[4]; 0 0 0 1]
        (t[1], t[2]) == (5, 4) && (mri_head = T)
        (t[1], t[2]) == (4, 5) && (mri_head = inv(T))
        (t[1], t[2]) == (1, 4) && (dev_head = T)
    end
    src = _src_to_frame(_fiff_src(fo, file_name), frame, mri_head, file_name)
    # as MNE-Python: source spaces of inverse operators without patch statistics
    if haskey(src.header, :patch_normals)
        src.header = copy(src.header)
        delete!(src.header, :patch_normals)
    end
    size(src.pos, 1) == nsrc ||
        throw(
            ArgumentError(
                "$file_name: $(size(src.pos, 1)) sources in the source spaces, $nsrc in the inverse operator.",
            ),
        )
    # source orientations: rotated with the sources when the file is in the MRI frame (head
    # frame: as stored)
    depth_prior = haskey(covs, :depth) ? covs[:depth].data : nothing
    orient_prior = haskey(covs, :orient) ? covs[:orient].data : nothing
    loose = if orientation === :fixed
        0.0
    elseif isnothing(orient_prior)
        1.0
    else
        Float64(orient_prior[1])
    end

    noise = NA.NOISECOV(
        C .* scale .* scale',
        labels,
        types,
        units,
        nz.nfree,
        :imported,
        0.0,
        0.0,
        Dict{Symbol, Any}(:file_name => file_name),
        String[],
    )
    methods = Int(first(something(g("mne_included_methods"), 0)))
    _info(
        "Imported: inverse operator, $nch channels, $nsrc sources, $orientation orientation" *
        (orientation === :free && loose < 1 ? " (loose $(round(loose; digits = 3)))" : "") *
        ", rank $k, frame: $frame",
    )
    header = Dict{Symbol, Any}(
        :file_name => file_name,
        :file_type => "FIFF",
        :methods => get(
            Dict(1 => ["MEG"], 2 => ["EEG"], 3 => ["MEG", "EEG"]),
            methods,
            String[],
        ),
        :depth_prior => depth_prior,
        :orient_prior => orient_prior,
        :projs => [p.description for p in projs],
        :proj_items => projs,
        :proj => P .* scale ./ scale',
        :rank => k,
        :n_nzero => rank,
        :mri_head_t => mri_head,
        :dev_head_t => dev_head,
        :ch_info => [get(chs, l, nothing) for l in labels],
        :units => "A·m",
    )
    return NA.INVERSE(
        labels,
        types,
        src,
        orientation,
        loose,
        isnothing(depth_prior) ? 0.0 : NaN,
        source_nn,
        Float64.(source_cov),
        W,
        fields[1:k, :],
        sing[1:k],
        leads[:, 1:k],
        noise,
        frame,
        header,
        String[],
    )
end

# projection items of a FIFF file (SSP, EEG average reference): description, kind, channels,
# vectors (vectors × channels, SI), active
function _fiff_projs(
    fo::Vector{Any},
)::Vector{
    @NamedTuple{
        description::String,
        kind::Any,
        ch_names::Vector{String},
        vectors::Matrix{Float64},
        active::Bool,
    },
}
    projs = @NamedTuple{
        description::String,
        kind::Any,
        ch_names::Vector{String},
        vectors::Matrix{Float64},
        active::Bool,
    }[]
    for inst in _fiff_instances(fo, "xfit_proj_item")
        p(t) = _fiff_get(fo, t; block = "xfit_proj_item", inst = inst)
        desc = something(p("description"), p("name"), "")
        v = p("proj_item_vectors")
        isnothing(v) && continue
        v isa AbstractVector && (v = reshape(v, 1, :))
        push!(
            projs,
            (
                description = String(desc),
                kind = p("proj_item_kind"),
                ch_names = _fiff_name_list(p("proj_item_ch_name_list")),
                vectors = Float64.(v),
                active = Int(first(something(p("mne_proj_item_active"), 0))) != 0,
            ),
        )
    end
    return projs
end

# vectors of the projection items for the channels `ch` (channels × vectors), normalized
function _fiff_proj_vectors(projs, ch::Vector{String})::Matrix{Float64}
    vecs = Vector{Float64}[]
    for p in projs
        idx = Dict(n => i for (i, n) in enumerate(p.ch_names))
        for r in axes(p.vectors, 1)
            v = [haskey(idx, c) ? p.vectors[r, idx[c]] : 0.0 for c in ch]
            n = LinearAlgebra.norm(v)
            n > 0 && push!(vecs, v ./ n)
        end
    end
    return isempty(vecs) ? zeros(length(ch), 0) : reduce(hcat, vecs)
end

# projector of the projection items for the channels `ch` (as make_projector() of MNE-Python:
# all items, active or not; vectors orthogonalized, singular values < 1% of the largest
# dropped), in the units of the vectors (SI)
function _fiff_projector(projs, ch::Vector{String})::Matrix{Float64}
    n = length(ch)
    V = _fiff_proj_vectors(projs, ch)
    size(V, 2) == 0 && return Matrix{Float64}(LinearAlgebra.I, n, n)
    F = LinearAlgebra.svd(V)
    U = F.U[:, (F.S ./ F.S[1]) .> 1e-2]
    size(U, 2) < n || throw(ArgumentError("The projectors remove all channels."))
    return Matrix{Float64}(LinearAlgebra.I, n, n) .- U * U'
end

# number of projection vectors for the channels `ch`
function _fiff_projector_rank(projs, ch::Vector{String})::Int64
    V = _fiff_proj_vectors(projs, ch)
    size(V, 2) == 0 && return 0
    S = LinearAlgebra.svdvals(V)
    return count((S ./ S[1]) .> 1e-2)
end

# source space moved to `frame` (MRI → head transform of the file)
function _src_to_frame(
    src::NA.SOURCESPACE,
    frame::Symbol,
    mri_head::Union{Nothing, AbstractMatrix},
    file_name::String,
)::NA.SOURCESPACE
    src.frame === frame && return src
    T = if src.frame === :tkr && frame === :head && !isnothing(mri_head)
        mri_head
    elseif src.frame === :head && frame === :tkr && !isnothing(mri_head)
        inv(mri_head)
    else
        throw(
            ArgumentError(
                "$file_name: sources cannot be transformed from :$(src.frame) to :$frame.",
            ),
        )
    end
    return NA.SOURCESPACE(
        _apply_transform(T, src.pos),
        src.normals * permutedims(T[1:3, 1:3]),
        src.space,
        src.vertices,
        src.spaces,
        src.kind,
        src.triangles,
        frame,
        _src_header_rotated(src.header, T[1:3, 1:3]),
        src.history,
    )
end
