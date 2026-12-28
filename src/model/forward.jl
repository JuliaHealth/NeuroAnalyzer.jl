export forward
export forward_eeg

"""
    forward_eeg(eeg, src, bem, head_mri; <keyword arguments>)
    forward_eeg(dig, head; <keyword arguments>)

Compute the EEG forward solution (lead field) with a boundary element model (linear collocation, BEM solution of `bem_solve()` or `import_bem()`):

1. sources outside the inner skull or closer than `mindist` to it are omitted
2. the potential of a unit dipole (x, y, z of the head frame) at each source is computed at the vertices of the BEM surfaces in an infinite homogeneous medium
3. the BEM solution matrix turns these potentials into the potentials on the scalp surface
4. the potential at each electrode is interpolated in the scalp triangle onto which the electrode projects

With the head model of `run_freesurfer()` (`head`) and the digitized points of the recording (`dig`), the head is coregistered with the MRI first (`coregister()`: landmarks, then the head shape points and electrodes fitted to the scalp); the electrodes are the points of the kind `"eeg"`, without the reference (`"eeg_0"`). The automatic coregistration is less exact than a manual one (electrodes shifted by several mm); for the best accuracy check it (`coreg_error()`) and give a corrected transform as `head_mri`.

# Arguments

- `eeg::DataFrame`: electrodes: `:label` and positions `:x`, `:y`, `:z` (mm, head frame), e.g. the `"eeg"` points of `import_dig()` or EEG positions moved to the head frame (`locs_head_frame()`)
- `src::NeuroAnalyzer.SOURCESPACE`: source space in the frame of the MRI (`:tkr`, `import_src()`, `source_space()`, `source_space_volume()`)
- `bem::NeuroAnalyzer.BEM`: BEM model with its solution (`bem_solve()`, `import_bem()` of a `*-bem-sol.fif` file), frame of the MRI
- `head_mri::AbstractMatrix{<:Real}`: 4×4 transform (mm) from the head frame to the MRI (`coregister()`, `import_trans()`)
- `dig::DataFrame`: digitized points in the head frame: electrodes, landmarks and, for a better fit, head shape points (`import_dig()`)
- `head::NamedTuple`: head model of the subject (`run_freesurfer()`) with the fields `bem`, `src`, `scalp` and `landmarks`
- `mindist::Real=5.0`: minimum distance of the sources to the inner skull (mm)
- `ref::Union{Nothing, AbstractVector{<:Real}}=nothing`: position (x, y, z, mm, head frame) of the reference electrode of the recording: the potential at the reference is subtracted (when the FIFF channels store the position of the reference); `nothing`: potentials against infinity (re-referencing, e.g. to the average, can be applied to the gain matrix)
- `omit::Union{Nothing, Real}=nothing`: with `head`: omit head shape points farther than `omit` mm from the scalp, see `coregister()`

# Returns

- `NeuroAnalyzer.FORWARD`: free orientation, head frame; gain in V per A·m

# See also

`forward()`, `inverse_operator()`, `noise_cov()`
"""
function forward_eeg(
    eeg::DataFrame,
    src::NA.SOURCESPACE,
    bem::NA.BEM,
    head_mri::AbstractMatrix{<:Real};
    mindist::Real = 5.0,
    ref::Union{Nothing, AbstractVector{<:Real}} = nothing,
)::NA.FORWARD
    # validate
    isnothing(ref) || length(ref) == 3 ||
        throw(ArgumentError("ref must be a position (x, y, z)."))
    all(c -> c in names(eeg), ("label", "x", "y", "z")) ||
        throw(ArgumentError("eeg must have the columns label, x, y, z (mm, head frame)."))
    DataFrames.nrow(eeg) > 0 || throw(ArgumentError("eeg has no electrodes."))
    isempty(bem.solution) && throw(ArgumentError("bem has no solution (bem_solve())."))
    bem.method === :linear ||
        throw(ArgumentError("Only linear collocation BEM solutions are supported."))
    src.frame === bem.frame ||
        throw(
            ArgumentError(
                "src (:$(src.frame)) and bem (:$(bem.frame)) must be in the same frame.",
            ),
        )
    _check_transform(head_mri)
    mindist >= 0 || throw(ArgumentError("mindist must be ≥ 0."))

    # sources inside the inner skull, at least mindist away
    src = _src_inside(src, bem.surfaces[1], mindist)
    n = size(src.pos, 1)
    model = _fwd_model_eeg(
        Float64.(Matrix(eeg[:, [:x, :y, :z]])),
        String.(eeg.label),
        bem,
        head_mri;
        ref = ref,
    )
    gain = _fwd_gain(model, src.pos ./ 1000)
    nel = length(model.labels)

    # sources in the head frame
    mri_head = inv(Matrix{Float64}(head_mri))
    src_head = NA.SOURCESPACE(
        _apply_transform(mri_head, src.pos),
        src.normals * permutedims(mri_head[1:3, 1:3]),
        src.space,
        src.vertices,
        src.spaces,
        src.kind,
        src.triangles,
        :head,
        src.header,
        String[],
    )
    _info(
        "EEG forward solution: $(nel) electrodes, $n sources ($(length(bem.surfaces))-layer BEM)",
    )
    return NA.FORWARD(
        gain,
        String.(eeg.label),
        fill("eeg", nel),
        src_head,
        :free,
        :head,
        Dict{Symbol, Any}(
            :methods => ["EEG"],
            :units => fill("V/Am", nel),
            :mri_head_t => mri_head,
            :mindist => mindist,
            :ref => isnothing(ref) ? nothing : Float64.(collect(ref)),
        ),
        String[],
    )
end

function forward_eeg(
    dig::DataFrame,
    head::NamedTuple;
    mindist::Real = 5.0,
    ref::Union{Nothing, AbstractVector{<:Real}} = nothing,
    omit::Union{Nothing, Real} = nothing,
)::NA.FORWARD
    T = _head_coregister(dig, head, omit)
    eeg = dig[(dig.kind .== "eeg") .& (dig.label .!= "eeg_0"), :]
    DataFrames.nrow(eeg) > 0 ||
        throw(ArgumentError("dig has no EEG electrodes (kind \"eeg\")."))
    return forward_eeg(eeg, head.src, head.bem, T; mindist = mindist, ref = ref)
end

# head → MRI transform for the head model of run_freesurfer()
function _head_coregister(
    dig::DataFrame,
    head::NamedTuple,
    omit::Union{Nothing, Real},
)::Matrix{Float64}
    for (k, how) in (
        (:bem, "steps = [:cortex, :bem]"),
        (:src, "steps = [:cortex, :bem]"),
        (:scalp, ""),
        (:landmarks, "marked on the MRI"),
    )
        isnothing(get(head, k, nothing)) &&
            throw(
                ArgumentError(
                    "head has no $k" * (isempty(how) ? "" : " ($how)") *
                    ", see run_freesurfer().",
                ),
            )
    end
    return coregister(head.scalp, head.landmarks, dig; omit = omit)
end

# sources inside a closed surface and at least mindist (mm) from its vertices (as MNE-Python);
# triangles with omitted sources are dropped
function _src_inside(
    src::NA.SOURCESPACE,
    srf::NA.SURFACE,
    mindist::Real,
)::NA.SOURCESPACE
    keep = _inside_surface(src.pos, srf)
    if mindist > 0
        idx = findall(keep)
        d = zeros(length(idx))
        Threads.@threads for i in eachindex(idx)
            d[i] = _vertex_dist(
                src.pos[idx[i], 1],
                src.pos[idx[i], 2],
                src.pos[idx[i], 3],
                srf.vertices,
            )
        end
        keep[idx[d .< mindist]] .= false
    end
    all(keep) && return src
    any(keep) || throw(ArgumentError("No sources inside the inner skull."))
    _info(
        "$(count(!, keep)) sources outside the inner skull or closer than $mindist mm omitted",
    )
    return _src_subset(src, keep)
end

# sources of `src` with `keep` (in the order of `src`): triangles renumbered, triangles with
# omitted sources dropped, spaces without sources dropped
function _src_subset(src::NA.SOURCESPACE, keep::AbstractVector{Bool})::NA.SOURCESPACE
    length(keep) == size(src.pos, 1) ||
        throw(ArgumentError("keep must have one value per source."))
    any(keep) || throw(ArgumentError("No sources selected."))
    all(keep) && return src
    used = [k for k in eachindex(src.spaces) if any(keep[src.space .== k])]
    tris = Matrix{Int64}[]
    for k in used
        sk = findall(==(k), src.space)
        remap = zeros(Int64, length(sk))
        remap[keep[sk]] = 1:count(keep[sk])
        t = src.triangles[k]
        t2 = isempty(t) ? t : remap[t]
        push!(tris, isempty(t2) ? t2 : t2[vec(all(!=(0), t2; dims = 2)), :])
    end
    newspace = zeros(Int64, length(src.spaces))
    newspace[used] = 1:length(used)
    header = copy(src.header)
    haskey(header, :spaces) && length(header[:spaces]) == length(src.spaces) &&
        (header[:spaces] = header[:spaces][used])
    haskey(header, :patch_normals) && size(header[:patch_normals], 1) == length(keep) &&
        (header[:patch_normals] = header[:patch_normals][keep, :])
    return NA.SOURCESPACE(
        src.pos[keep, :],
        src.normals[keep, :],
        newspace[src.space[keep]],
        src.vertices[keep],
        src.spaces[used],
        src.kind[used],
        tris,
        src.frame,
        header,
        copy(src.history),
    )
end

# projection of points onto a triangle mesh, as MNE-Python _project_onto_surface (accurate,
# reproject): triangle with the smallest distance (inside the triangle: to its plane; otherwise
# to its edges) and the barycentric coordinates of the point projected on its plane
function _project_tri(
    p::AbstractMatrix{<:Real},
    v::AbstractMatrix{<:Real},
    f::AbstractMatrix{<:Integer},
)::Tuple{Matrix{Float64}, Vector{Int64}}
    nt = size(f, 1)
    vt(i) = (Float64(v[i, 1]), Float64(v[i, 2]), Float64(v[i, 3]))
    r1 = [vt(f[t, 1]) for t = 1:nt]
    r12 = [vt(f[t, 2]) .- r1[t] for t = 1:nt]
    r13 = [vt(f[t, 3]) .- r1[t] for t = 1:nt]
    a = [_dot3(x, x) for x in r12]
    b = [_dot3(x, x) for x in r13]
    c = [_dot3(x, y) for (x, y) in zip(r12, r13)]
    det = a .* b .- c .^ 2
    det[det .== 0] .= 1
    nn = [_cross3(x, y) for (x, y) in zip(r12, r13)]
    for t = 1:nt
        l = sqrt(_dot3(nn[t], nn[t]))
        nn[t] = nn[t] ./ l
    end
    w = zeros(size(p, 1), 3)
    tri = zeros(Int64, size(p, 1))
    trid(pp, qq, p0, q0, aa, bb, cc, dist) =
        sqrt((pp - p0)^2 * aa + (qq - q0)^2 * bb + (pp - p0) * (qq - q0) * cc + dist^2)
    Threads.@threads for i in axes(p, 1)
        x = (Float64(p[i, 1]), Float64(p[i, 2]), Float64(p[i, 3]))
        best = Inf
        bt = 1
        @inbounds for t = 1:nt
            dr = x .- r1[t]
            v1 = _dot3(r12[t], dr)
            v2 = _dot3(r13[t], dr)
            pp = (b[t] * v1 - c[t] * v2) / det[t]
            qq = (a[t] * v2 - c[t] * v1) / det[t]
            dist = _dot3(dr, nn[t])
            if pp >= 0 && qq >= 0 && pp <= 1 && qq <= 1 && pp + qq < 1
                d = abs(dist)
            else
                # nearest point of the edges
                p0 = clamp(pp + 0.5 * (qq * c[t]) / a[t], 0.0, 1.0)
                d0 = trid(pp, qq, p0, 0.0, a[t], b[t], c[t], dist)
                t1 = clamp(
                    0.5 * ((2a[t] - c[t]) * (1 - pp) + (2b[t] - c[t]) * qq) /
                    (a[t] + b[t] - c[t]),
                    0.0,
                    1.0,
                )
                d1 = trid(pp, qq, 1 - t1, t1, a[t], b[t], c[t], dist)
                q2 = clamp(qq + 0.5 * (pp * c[t]) / b[t], 0.0, 1.0)
                d2 = trid(pp, qq, 0.0, q2, a[t], b[t], c[t], dist)
                d = min(abs(d0), abs(d1), abs(d2))
            end
            d < best && (best = d; bt = t)
        end
        # barycentric coordinates of the projection on the plane of the triangle
        dr = x .- r1[bt]
        v1 = _dot3(dr, r12[bt])
        v2 = _dot3(dr, r13[bt])
        xx = (b[bt] * v1 - c[bt] * v2) / det[bt]
        yy = (a[bt] * v2 - c[bt] * v1) / det[bt]
        w[i, 1], w[i, 2], w[i, 3] = 1 - xx - yy, xx, yy
        tri[i] = bt
    end
    return w, tri
end

# definition of a coil, see _coil_defs()
const _COIL_DEF = @NamedTuple{
    class::Int64,
    base::Float64,
    w::Vector{Float64},
    rr::Matrix{Float64},
    nn::Matrix{Float64},
}

# MEG coil definitions (MNE coil_def.dat): (coil type, accuracy) => (class, base, w, rr (m), nn)
function _coil_defs(file_name::String)::Dict{Tuple{Int64, Int64}, _COIL_DEF}
    isfile(file_name) || throw(ArgumentError("Coil definition file $file_name not found."))
    defs = Dict{Tuple{Int64, Int64}, _COIL_DEF}()
    lines = [
        l for l in readlines(file_name) if !isempty(strip(l)) && !startswith(strip(l), "#")
    ]
    i = 1
    while i <= length(lines)
        h = split(lines[i])
        cls, id, acc, np = parse.(Int64, h[1:4])
        base = parse(Float64, h[6])
        pts = [parse.(Float64, split(lines[i + k])[1:7]) for k = 1:np]
        m = permutedims(reduce(hcat, pts))
        defs[(id, acc)] =
            (class = cls, base = base, w = m[:, 1], rr = m[:, 2:4], nn = m[:, 5:7])
        i += np + 1
    end
    return defs
end

"""
    forward(file_name, src, bem, head_mri; <keyword arguments>)
    forward(file_name, head; <keyword arguments>)

Compute the MEG and EEG forward solution (lead field) of a FIFF measurement (Neuromag/MEGIN, MNE-Python; channel positions, MEG coil types and the device → head transform of the file) with a boundary element model (`forward_eeg()` for EEG electrodes given as positions).

- MEG: the magnetic field at the integration points of each coil (coil definitions of MNE-Python, `"accurate"`) of the primary currents (dipoles) and of the volume currents (potentials on the BEM surfaces, linear collocation; the 1-layer inner skull model is sufficient for MEG); units: T per A·m (magnetometers and axial gradiometers), T/m per A·m (planar gradiometers)
- MEG with software gradient compensation (CTF, orders 1–3): the compensation of the recording (its order is stored in the coil types of the file) is applied to the lead field: the field at the reference sensors is computed as well and subtracted with the weights of the compensation matrix of the file, as from the data; without the reference sensors or the matrix in the file, the lead field is not compensated (with a warning)
- EEG: the potentials at the electrodes against the reference electrode stored in the file (`forward_eeg()`); units: V per A·m

Rows: MEG channels, then EEG channels, in the order of the file.

With the head model of `run_freesurfer()` (`head`), the head is coregistered with the MRI first (`coregister()`), using the digitized points of the file (`import_dig()`).

# Arguments

- `file_name::String`: FIFF file with the measurement information (raw, epochs, evoked, `*-info.fif`)
- `src::NeuroAnalyzer.SOURCESPACE`: source space in the frame of the MRI (`:tkr`)
- `bem::NeuroAnalyzer.BEM`: BEM model with its solution (`bem_solve()`, `import_bem()`), frame of the MRI
- `head_mri::AbstractMatrix{<:Real}`: 4×4 transform (mm) from the head frame to the MRI (`coregister()`, `import_trans()`)
- `head::NamedTuple`: head model of the subject (`run_freesurfer()`) with the fields `bem`, `src`, `scalp` and `landmarks`
- `meg::Bool=true`: MEG channels
- `eeg::Bool=true`: EEG channels (requires a 3-layer BEM model)
- `mindist::Real=5.0`: minimum distance of the sources to the inner skull (mm)
- `exclude_bads::Bool=false`: omit the bad channels of the file
- `coil_def::String=joinpath(NeuroAnalyzer.res_path, "coil_def.dat")`: MEG coil definitions (file of MNE-Python)
- `omit::Union{Nothing, Real}=nothing`: with `head`: omit head shape points farther than `omit` mm from the scalp, see `coregister()`

# Returns

- `NeuroAnalyzer.FORWARD`: free orientation, head frame

# See also

`forward_eeg()`, `inverse_operator()`, `import_fwd()`, `export_fwd()`

# Examples

```julia
bem = bem_solve(import_bem("bem"))
src = import_src("oct-6-src.fif")
fwd = forward("raw.fif", src, bem, import_trans("trans.fif"))
```
"""
function forward(
    file_name::String,
    src::NA.SOURCESPACE,
    bem::NA.BEM,
    head_mri::AbstractMatrix{<:Real};
    meg::Bool = true,
    eeg::Bool = true,
    mindist::Real = 5.0,
    exclude_bads::Bool = false,
    coil_def::String = joinpath(NA.res_path, "coil_def.dat"),
)::NA.FORWARD
    meg || eeg || throw(ArgumentError("meg and/or eeg must be true."))
    isempty(bem.solution) && throw(ArgumentError("bem has no solution (bem_solve())."))
    bem.method === :linear ||
        throw(ArgumentError("Only linear collocation BEM solutions are supported."))
    src.frame === bem.frame ||
        throw(
            ArgumentError(
                "src (:$(src.frame)) and bem (:$(bem.frame)) must be in the same frame.",
            ),
        )
    _check_transform(head_mri)

    src = _src_inside(src, bem.surfaces[1], mindist)
    n = size(src.pos, 1)
    model = _fwd_model_fiff(
        file_name,
        bem,
        head_mri;
        meg = meg,
        eeg = eeg,
        exclude_bads = exclude_bads,
        coil_def = coil_def,
    )
    gain = _fwd_gain(model, src.pos ./ 1000)
    labels = model.labels
    types = model.types
    units = model.units
    nmeg = model.nmeg
    neeg = length(labels) - nmeg

    mh = inv(Matrix{Float64}(head_mri))
    src_h = NA.SOURCESPACE(
        _apply_transform(mh, src.pos),
        src.normals * permutedims(mh[1:3, 1:3]),
        src.space,
        src.vertices,
        src.spaces,
        src.kind,
        src.triangles,
        :head,
        _src_header_rotated(src.header, mh[1:3, 1:3]),
        String[],
    )
    _info("Forward solution: $nmeg MEG + $neeg EEG channels, $n sources")
    return NA.FORWARD(
        gain,
        labels,
        types,
        src_h,
        :free,
        :head,
        Dict{Symbol, Any}(
            :file_name => file_name,
            :methods => [m for (m, c) in (("MEG", nmeg), ("EEG", neeg)) if c > 0],
            :units => units,
            :mri_head_t => mh,
            :dev_head_t => model.dev_head,
            :ch_info => model.chs,
            :mindist => mindist,
        ),
        String[],
    )
end

function forward(
    file_name::String,
    head::NamedTuple;
    omit::Union{Nothing, Real} = nothing,
    kwargs...,
)::NA.FORWARD
    T = _head_coregister(import_dig(file_name), head, omit)
    return forward(file_name, head.src, head.bem, T; kwargs...)
end

# ------------------------------------------------------------------------------
# forward model: sensors prepared once, gain at any source positions
# ------------------------------------------------------------------------------

# multipliers source_mult / (4π) of the BEM vertices (MNE-Python _add_gamma_multipliers)
function _bem_mults(bem::NA.BEM)::Vector{Float64}
    σ = bem.conductivity
    σ_out = [σ[2:end]; 0.0]
    return reduce(
        vcat,
        [
            fill(2 / (σ[i] + σ_out[i]) / (4π), size(s.vertices, 1)) for
            (i, s) in enumerate(bem.surfaces)
        ],
    )
end

# head → MRI transform in m
function _hm_m(head_mri::AbstractMatrix{<:Real})::Matrix{Float64}
    hm = Matrix{Float64}(head_mri)
    hm[1:3, 4] ./= 1000
    return hm
end

# empty MEG part of a forward model
const _NO_COILS = (
    rmag = zeros(0, 3),
    cosmag = zeros(0, 3),
    ws = Float64[],
    bins = Int64[],
    comp = nothing,
)

# EEG: electrode rows of the BEM solution (interpolated in the scalp triangles; reference
# subtracted), × multipliers
function _fwd_model_eeg(
    pos::AbstractMatrix{<:Real},
    labels::Vector{String},
    bem::NA.BEM,
    head_mri::AbstractMatrix{<:Real};
    ref::Union{Nothing, AbstractVector{<:Real}} = nothing,
)
    length(bem.surfaces) == 3 || throw(ArgumentError("EEG requires a 3-layer BEM model."))
    el = _apply_transform(head_mri, Float64.(pos)) ./ 1000
    scalp = bem.surfaces[end]
    off = sum(size(s.vertices, 1) for s in bem.surfaces[1:(end - 1)]; init = 0)
    pts =
        isnothing(ref) ? el :
        [el; (_apply_transform(head_mri, reshape(Float64.(ref), 1, 3)) ./ 1000)]
    w, tri = _project_tri(pts, scalp.vertices ./ 1000, scalp.faces)
    solp = zeros(size(pts, 1), size(bem.solution, 2))
    for i in axes(pts, 1)
        for j = 1:3
            @views solp[i, :] .+= w[i, j] .* bem.solution[off + scalp.faces[tri[i], j], :]
        end
    end
    sol = isnothing(ref) ? solp : solp[1:(end - 1), :] .- solp[end:end, :]
    sol .*= _bem_mults(bem)'
    hm = _hm_m(head_mri)
    return (
        sol = sol,
        labels = labels,
        types = fill("eeg", length(labels)),
        units = fill("V/Am", length(labels)),
        nmeg = 0,
        coils = _NO_COILS,
        bem_rr = reduce(vcat, [s.vertices for s in bem.surfaces]) ./ 1000,
        hm = hm,
    )
end

# MEG: coil integration points (head frame) and the coil rows of the BEM solution (linear field
# coefficients of the BEM surfaces), × multipliers; comp: compensation matrix (channels × coils
# of chs; the first rows of chs are the channels, followed by the reference sensors)
function _fwd_model_meg(
    chs::AbstractVector,
    names::Vector{String},
    dev_head::AbstractMatrix{<:Real},
    bem::NA.BEM,
    head_mri::AbstractMatrix{<:Real},
    coil_def::String;
    comp::Union{Nothing, Matrix{Float64}} = nothing,
)
    defs = _coil_defs(coil_def)
    rmag = Matrix{Float64}[]
    cosmag = Matrix{Float64}[]
    ws = Float64[]
    bins = Int64[]
    types = String[]
    units = String[]
    for (k, ch) in enumerate(chs)
        # lower 16 bits: coil type, upper 16 bits: order of the gradient compensation
        key = (Int64(ch.coil_type) & 0xFFFF, 2)
        haskey(defs, key) || throw(
            ArgumentError(
                "No coil definition for coil type $(ch.coil_type) ($(names[k])).",
            ),
        )
        d = defs[key]
        l = ch.loc
        T = dev_head * [l[4:6] l[7:9] l[10:12] l[1:3]; 0 0 0 1]
        push!(rmag, _apply_transform(T, d.rr))
        push!(cosmag, d.nn * permutedims(T[1:3, 1:3]))
        append!(ws, d.w)
        append!(bins, fill(k, length(d.w)))
        push!(types, d.class == 1 ? "mag" : "grad")
        # planar gradiometers (class 3): field difference / baseline; axial: field difference
        push!(units, d.class == 3 ? "T/m/Am" : "T/Am")
    end
    rmag = reduce(vcat, rmag)
    cosmag = reduce(vcat, cosmag)
    nc = length(chs)
    hm = _hm_m(head_mri)
    # coils in the frame of the MRI for the BEM coefficients
    rmag_m = _apply_transform(hm, rmag)
    wc = (cosmag * permutedims(hm[1:3, 1:3])) .* ws
    σ = bem.conductivity
    σ_out = [σ[2:end]; 0.0]
    offs = cumsum([0; [size(s.vertices, 1) for s in bem.surfaces]])
    sol = zeros(nc, size(bem.solution, 2))
    for (si, s) in enumerate(bem.surfaces)
        v = s.vertices ./ 1000
        coeff = _bem_field_coefs(rmag_m, wc, bins, nc, v, s.faces)
        LinearAlgebra.mul!(
            sol,
            coeff,
            view(bem.solution, (offs[si] + 1):offs[si + 1], :),
            σ[si] - σ_out[si],
            1,
        )
    end
    sol .*= _bem_mults(bem)'
    # gradient compensation of the volume currents (of the primary currents: _fwd_gain())
    n = isnothing(comp) ? nc : size(comp, 1)
    isnothing(comp) || (sol = comp * sol)
    return (
        sol = sol,
        labels = names[1:n],
        types = types[1:n],
        units = units[1:n],
        nmeg = n,
        coils = (rmag = rmag, cosmag = cosmag, ws = ws, bins = bins, comp = comp),
        bem_rr = reduce(vcat, [s.vertices for s in bem.surfaces]) ./ 1000,
        hm = hm,
    )
end

# software gradient compensation (CTF) of the MEG channels meg_idx of a FIFF measurement:
# compensated = signal - C * reference sensors, C: matrix of the compensation order of the
# recording (upper 16 bits of the coil types); returns the indices of the reference sensors and
# the matrix [I -C] (channels × (channels + reference sensors)), or nothing without compensation
function _fwd_compensation(
    fo::Vector{Any},
    mi::Dict{Symbol, Any},
    meg_idx::Vector{Int64},
)::Union{Nothing, Tuple{Vector{Int64}, Matrix{Float64}}}
    chs = mi[:ch_info]
    orders = unique(Int64(chs[i].coil_type) >> 16 for i in meg_idx)
    length(orders) == 1 ||
        throw(
            ArgumentError(
                "MEG channels with different orders of the gradient compensation ($(join(orders, ", "))) are not supported.",
            ),
        )
    order = orders[1]
    order == 0 && return nothing
    comps = _fiff_ctf_comps(fo, mi)
    k = findfirst(c -> c.order == order, comps)
    if isnothing(k)
        _warn(
            "The recording has gradient compensation of order $order, but the file has no matrix of this order: the lead field is not compensated.",
        )
        return nothing
    end
    c = comps[k]
    # reference sensors used by the selected channels (channels without a row: not compensated)
    rows = [findfirst(==(i), c.rows) for i in meg_idx]
    if any(isnothing, c.cols)
        _warn(
            "The recording has gradient compensation of order $order, but the file does not contain all reference sensors: the lead field is not compensated.",
        )
        return nothing
    end
    n = length(meg_idx)
    C = zeros(n, length(c.cols))
    for (i, r) in enumerate(rows)
        isnothing(r) || (C[i, :] = c.data[r, :])
    end
    _info(
        "Gradient compensation of order $order applied to the lead field ($(length(c.cols)) reference sensors)",
    )
    return Int64.(c.cols), [Matrix{Float64}(LinearAlgebra.I, n, n) -C]
end

# MEG and EEG channels of a FIFF measurement (MEG rows first)
function _fwd_model_fiff(
    file_name::String,
    bem::NA.BEM,
    head_mri::AbstractMatrix{<:Real};
    meg::Bool = true,
    eeg::Bool = true,
    exclude_bads::Bool = false,
    coil_def::String = joinpath(NA.res_path, "coil_def.dat"),
    ch::Union{Nothing, Vector{String}} = nothing,
)
    isempty(bem.solution) && throw(ArgumentError("bem has no solution (bem_solve())."))
    bem.method === :linear ||
        throw(ArgumentError("Only linear collocation BEM solutions are supported."))
    fs, fo, _ = load_fiff(file_name; read_data = false)
    mi = fs[:meas_info]
    chs = mi[:ch_info]
    names = String.(mi[:ch_names])
    bads = exclude_bads ? Set(mi[:bads]) : Set{String}()
    use(i) = !(names[i] in bads) && (isnothing(ch) || names[i] in ch)
    meg_idx =
        meg ?
        [i for i in eachindex(chs) if _find_fiff_chtype(chs[i].kind) == "meg" && use(i)] :
        Int64[]
    eeg_idx =
        eeg ?
        [i for i in eachindex(chs) if _find_fiff_chtype(chs[i].kind) == "eeg" && use(i)] :
        Int64[]
    isempty(meg_idx) && isempty(eeg_idx) &&
        throw(ArgumentError("$file_name has no MEG or EEG channels."))
    parts = []
    if !isempty(meg_idx)
        dh = _fiff_dev_head_t(mi)
        isnothing(dh) && throw(ArgumentError("$file_name has no device → head transform."))
        ref_idx, comp = something(_fwd_compensation(fo, mi, meg_idx), (Int64[], nothing))
        idx = [meg_idx; ref_idx]
        m = _fwd_model_meg(
            chs[idx],
            names[idx],
            [dh[1] dh[2]; 0 0 0 1],
            bem,
            head_mri,
            coil_def;
            comp = comp,
        )
        push!(
            parts,
            merge(m, (chs = chs[meg_idx], dev_head = [dh[1] 1000 .* dh[2]; 0 0 0 1])),
        )
    end
    if !isempty(eeg_idx)
        pos = permutedims(reduce(hcat, [1000 .* chs[i].loc[1:3] for i in eeg_idx]))
        refs = permutedims(reduce(hcat, [1000 .* chs[i].loc[4:6] for i in eeg_idx]))
        has_ref = any(!iszero, refs)
        # one reference electrode for all channels (MNE-Python: per channel)
        has_ref && !all(r -> r ≈ refs[1, :], eachrow(refs)) &&
            throw(
                ArgumentError(
                    "EEG channels with different reference electrodes are not supported.",
                ),
            )
        e = _fwd_model_eeg(
            pos,
            names[eeg_idx],
            bem,
            head_mri;
            ref = has_ref ? refs[1, :] : nothing,
        )
        push!(parts, merge(e, (chs = chs[eeg_idx], dev_head = nothing)))
    end
    length(parts) == 1 && return parts[1]
    m, e = parts
    return (
        sol = [m.sol; e.sol],
        labels = [m.labels; e.labels],
        types = [m.types; e.types],
        units = [m.units; e.units],
        nmeg = m.nmeg,
        coils = m.coils,
        bem_rr = m.bem_rr,
        hm = m.hm,
        chs = [m.chs; e.chs],
        dev_head = m.dev_head,
    )
end

# field at the coils of a linear potential on the triangles: coefficients of the vertices v (nc coils
# × vertices); rr, wc: integration points of the coils and their weighted normals, bins: their coils
function _bem_field_coefs(
    rr::Matrix{Float64},
    wc::Matrix{Float64},
    bins::Vector{Int64},
    nc::Int64,
    v::Matrix{Float64},
    f::AbstractMatrix{<:Integer},
)::Matrix{Float64}
    # sum of the normals × area of the triangles of each vertex
    nv = zeros(3, size(v, 1))
    @inbounds for t in axes(f, 1)
        t1, t2, t3 = f[t, 1], f[t, 2], f[t, 3]
        n = _cross3(
            (v[t2, 1] - v[t1, 1], v[t2, 2] - v[t1, 2], v[t2, 3] - v[t1, 3]),
            (v[t3, 1] - v[t1, 1], v[t3, 2] - v[t1, 2], v[t3, 3] - v[t1, 3]),
        )
        for vi in (t1, t2, t3), k = 1:3
            nv[k, vi] += n[k] / 2
        end
    end
    coeff = zeros(nc, size(v, 1))
    Threads.@threads for vi in axes(v, 1)
        n = (nv[1, vi], nv[2, vi], nv[3, vi])
        @inbounds for p in eachindex(bins)
            d = (rr[p, 1] - v[vi, 1], rr[p, 2] - v[vi, 2], rr[p, 3] - v[vi, 3])
            d2 = _dot3(d, d)
            coeff[bins[p], vi] +=
                _dot3(_cross3(d, n), (wc[p, 1], wc[p, 2], wc[p, 3])) / (3 * d2 * sqrt(d2))
        end
    end
    return coeff
end

# potential of three orthogonal unit dipoles (rows of R') at the position x: at the points rr (m),
# in the columns c + 1 … c + 3 of G, without the factor 1 / 4πσ
function _dipole_potential!(
    G::AbstractMatrix{Float64},
    c::Int64,
    rr::Matrix{Float64},
    x::NTuple{3, Float64},
    R::Matrix{Float64},
)::Nothing
    @inbounds for i in axes(rr, 1)
        d1, d2, d3 = rr[i, 1] - x[1], rr[i, 2] - x[2], rr[i, 3] - x[3]
        dn = d1^2 + d2^2 + d3^2
        dn *= sqrt(dn)
        dn == 0 && (dn = 1.0)
        for o = 1:3
            G[i, c + o] = (d1 * R[1, o] + d2 * R[2, o] + d3 * R[3, o]) / dn
        end
    end
    return nothing
end

# magnetic field of the primary currents of three orthogonal unit dipoles at the position x (head
# frame, m) at the coils: added to the columns k + 1 … k + 3 of G, without the factor 1e-7
function _dipole_field!(
    G::AbstractMatrix{Float64},
    k::Int64,
    c::NamedTuple,
    x::NTuple{3, Float64},
)::Nothing
    rr, nn = c.rmag, c.cosmag
    @inbounds for p in eachindex(c.bins)
        d = (rr[p, 1] - x[1], rr[p, 2] - x[2], rr[p, 3] - x[3])
        d2 = _dot3(d, d)
        dd = d2 * sqrt(d2)
        dd == 0 && (dd = 1.0)
        f = _cross3(d, (nn[p, 1], nn[p, 2], nn[p, 3]))
        for o = 1:3
            G[c.bins[p], k + o] += f[o] / dd * c.ws[p]
        end
    end
    return nothing
end

# gain (channels × 3 sources, SI per A·m, head-frame orientations) of a forward model at source
# positions in the frame of the MRI (m)
function _fwd_gain(model::NamedTuple, pos_mri::AbstractMatrix{<:Real})::Matrix{Float64}
    n = size(pos_mri, 1)
    nm = model.nmeg
    R = model.hm[1:3, 1:3]
    c = model.coils
    gain = zeros(length(model.labels), 3 * n)
    # volume currents (potentials on the BEM surfaces), in blocks of sources
    bl = min(n, 256)
    G = Matrix{Float64}(undef, size(model.bem_rr, 1), 3 * bl)
    for k0 = 0:bl:(n - 1)
        m = min(bl, n - k0)
        Threads.@threads for k = 1:m
            i = k0 + k
            _dipole_potential!(
                G,
                3 * (k - 1),
                model.bem_rr,
                (pos_mri[i, 1], pos_mri[i, 2], pos_mri[i, 3]),
                R,
            )
        end
        LinearAlgebra.mul!(
            view(gain, :, (3 * k0 + 1):(3 * (k0 + m))),
            model.sol,
            view(G, :, 1:(3 * m)),
        )
    end
    if nm > 0
        # MEG: primary currents (head frame)
        pos_head = _apply_transform(inv(model.hm), pos_mri)
        # gradient compensation: field at the channels and the reference sensors
        gp = isnothing(c.comp) ? gain : zeros(size(c.comp, 2), 3 * n)
        Threads.@threads for k = 1:n
            _dipole_field!(
                gp,
                3 * (k - 1),
                c,
                (pos_head[k, 1], pos_head[k, 2], pos_head[k, 3]),
            )
        end
        gm = view(gain, 1:nm, :)
        isnothing(c.comp) || LinearAlgebra.mul!(gm, c.comp, gp, 1, 1)
        gm .*= 1e-7
    end
    return gain
end

# header of a rotated source space: patch normals (cortical patch statistics) rotated as the
# normals
function _src_header_rotated(
    h::Dict{Symbol, Any},
    R::AbstractMatrix{<:Real},
)::Dict{Symbol, Any}
    haskey(h, :patch_normals) || return h
    h2 = copy(h)
    h2[:patch_normals] = h[:patch_normals] * permutedims(R)
    return h2
end
