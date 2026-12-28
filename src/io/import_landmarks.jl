export import_landmarks
export landmarks_frame

# FIFF: cardinal points (kind 1) by identifier, coordinate frames
const _FIFF_CARDINAL = Dict(1 => "lpa", 2 => "nasion", 3 => "rpa", 4 => "inion")
const _FIFF_FRAMES = Dict(4 => :head, 5 => :tkr)
# ASA .elc labels of the landmarks
const _ELC_LANDMARKS = Dict(
    "nz" => "nasion", "nas" => "nasion", "nasion" => "nasion",
    "lpa" => "lpa", "rpa" => "rpa", "iz" => "inion", "inion" => "inion",
)

"""
    import_landmarks(file_name; <keyword arguments>)

Load anatomical landmarks (fiducials) and return them as a DataFrame with columns `:label`, `:x`, `:y`, `:z` (mm). Labels: `"nasion"`, `"lpa"`, `"rpa"` (left and right preauricular points), and if present `"inion"` and (Brainstorm) `"ac"`, `"pc"`, `"ih"` (anterior and posterior commissure, interhemispheric point). The coordinate frame is stored in the metadata of the DataFrame (`landmarks_frame()`).

Supported files:

- FIFF (`.fif`, `.fif.gz`, e.g. MNE-Python `*-fiducials.fif`, raw files): cardinal digitization points; frame of the file (`:tkr`: MRI surface RAS, the frame of `import_surf(file_name; tkr = true)`; `:head`: Neuromag head frame)
- Brainstorm MRI (`subjectimage_*.mat`): fiducials of the subject (`SCS`, `NCS`), converted to the frame of the Brainstorm surfaces of the subject (`import_bst_surf()`): SCS rotated to the NeuroAnalyzer orientation (x towards RPA, y towards the nasion), `:head`
- ASA electrodes (`.elc`, e.g. FieldTrip/MNE-Python `standard_1005.elc`): positions labelled `Nz`, `LPA`, `RPA`, `Iz`; coordinates of the file, `:unknown` (the FieldTrip templates are in MNI space: use `frame = :mni`)
- EEGLAB datasets (`.set`): fiducials among the channels without data (`EEG.chaninfo.nodatchans`, type `FID`), identified by their labels (`Nz`/`FidNz`/`Nasion`, `LPA`/`FidT9`, `RPA`/`FidT10`) or, for three unlabelled fiducials, by their positions (the most anterior: nasion; left: LPA; right: RPA); EEGLAB coordinates (x towards the nose, y to the left) rotated to the NeuroAnalyzer orientation (x to the right, y towards the nose); the unit is not stored in the file and is guessed from the size of the head (m, cm or mm); `:unknown`
- EGI sensor coordinates (`coordinates.xml` of an `.mff` recording): nasion, left and right periauricular points (cm in the file), in the coordinates of the electrodes (`import_locs_egi()`, `import_egi()`); `:unknown`
- Curry recordings (`.dat`, `.cdt` or any other file of the recording, see `import_curry()`): nasion, left and right ear, in the coordinates of the electrodes; `:head` if the landmarks define the coordinates (ears on the x axis, nasion on the y axis), otherwise `:unknown`

# Arguments

- `file_name::String`: name of the file to load
- `frame::Union{Nothing, Symbol}=nothing`: coordinate frame (`:ras`, `:tkr`, `:mni`, `:head`, `:unknown`), overrides the frame of the file (the coordinates are not changed)

# Returns

- `DataFrame`

# See also

`landmarks_frame()`, `landmarks_transform()`, `head_frame()`, `coregister()`
"""
function import_landmarks(
    file_name::String;
    frame::Union{Nothing, Symbol} = nothing,
)::DataFrame
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    isnothing(frame) || frame in _MRI_FRAMES ||
        throw(ArgumentError("frame must be one of $(_MRI_FRAMES)."))
    ext = lowercase(splitext(file_name)[2])

    curry = _curry_files(file_name)
    lbl, pos, f, ftype = if !isnothing(curry)
        d = _curry_dig(curry.lab)
        k = d.kind .== "cardinal"
        _landmarks_sort(d.label[k], d.pos[k])..., d.frame, "Curry"
    elseif _is_fiff_name(file_name)
        _landmarks_fiff(file_name)..., "FIFF"
    elseif ext == ".mat"
        _landmarks_bst(file_name)..., "Brainstorm MRI"
    elseif ext == ".elc"
        _landmarks_elc(file_name)..., "ASA electrodes"
    elseif ext == ".set"
        _landmarks_set(file_name)..., "EEGLAB"
    elseif ext == ".xml"
        _landmarks_egi(file_name)..., "EGI coordinates"
    else
        throw(
            ArgumentError(
                "$file_name: unsupported landmark file (.fif, .fif.gz, .mat, .elc, .set, .xml or a Curry recording).",
            ),
        )
    end
    isempty(lbl) && throw(ArgumentError("$file_name contains no anatomical landmarks."))
    isnothing(frame) || (f = frame)

    df = DataFrame(:label => lbl, :x => pos[:, 1], :y => pos[:, 2], :z => pos[:, 3])
    DataFrames.metadata!(df, "frame", f; style = :note)
    DataFrames.metadata!(df, "file_name", file_name; style = :note)
    DataFrames.metadata!(df, "file_type", ftype; style = :note)
    _info("Imported: $(length(lbl)) landmarks ($(join(lbl, ", "))), frame: $f")
    return df
end

"""
    landmarks_frame(lm)

Return the coordinate frame of landmarks loaded with `import_landmarks()`.

# Arguments

- `lm::DataFrame`: landmarks

# Returns

- `Symbol`: `:ras`, `:tkr`, `:mni`, `:head` or `:unknown`

# See also

`import_landmarks()`, `landmarks_transform()`, `head_frame()`
"""
landmarks_frame(lm::DataFrame)::Symbol = DataFrames.metadata(lm, "frame", :unknown)

# sorted as nasion, lpa, rpa, then the others
function _landmarks_sort(lbl::Vector{String}, pos::Vector{Vector{Float64}})
    order = ["nasion", "lpa", "rpa", "inion", "ac", "pc", "ih"]
    p = sortperm(lbl; by = l -> something(findfirst(==(l), order), length(order) + 1))
    m = isempty(pos) ? zeros(0, 3) : permutedims(reduce(hcat, pos[p]))
    return lbl[p], m
end

# FIFF: cardinal digitization points (m → mm)
function _landmarks_fiff(file_name::String)
    _, _, _, fo = _fiff_read_tags(file_name; skip = ["data_buffer"])
    lbl = String[]
    pos = Vector{Float64}[]
    for d in _fiff_getall(fo, "dig_point")
        (d isa Tuple && d[1] == 1 && haskey(_FIFF_CARDINAL, d[2])) || continue
        l = _FIFF_CARDINAL[d[2]]
        l in lbl && continue
        push!(lbl, l)
        push!(pos, 1000 .* [d[3], d[4], d[5]])
    end
    # frame: MNE stores it with the points (no tag: head frame of a measurement)
    cf = _fiff_get(fo, "mne_coord_frame")
    cf isa AbstractArray && (cf = isempty(cf) ? nothing : first(cf))
    f = isnothing(cf) ? :head : get(_FIFF_FRAMES, Int(cf), :unknown)
    return _landmarks_sort(lbl, pos)..., f
end

# Brainstorm MRI: fiducials in MRI coordinates (mm) → SCS (R * p + T, mm) → RAS orientation
function _landmarks_bst(file_name::String)
    d = try
        MAT.matread(file_name)
    catch err
        throw(ArgumentError("$file_name cannot be read: $(sprint(showerror, err))."))
    end
    scs = get(d, "SCS", nothing)
    (scs isa AbstractDict && all(k -> haskey(scs, k), ("NAS", "LPA", "RPA", "R", "T"))) ||
        throw(
            ArgumentError(
                "$file_name is not a Brainstorm MRI with fiducials (SCS: NAS, LPA, RPA, R, T).",
            ),
        )
    R = scs["R"]
    T = scs["T"]
    (
        R isa AbstractMatrix{<:Real} && size(R) == (3, 3) && T isa AbstractArray{<:Real} &&
        length(T) == 3
    ) ||
        throw(
            ArgumentError(
                "$file_name: the MRI → SCS transform (SCS.R, SCS.T) is not defined.",
            ),
        )
    lbl = String[]
    pos = Vector{Float64}[]
    add!(l, p) =
        p isa AbstractArray{<:Real} && length(p) == 3 &&
        (push!(lbl, l); push!(pos, R * Float64.(vec(p)) .+ Float64.(vec(T))))
    for (k, l) in ("NAS" => "nasion", "LPA" => "lpa", "RPA" => "rpa")
        add!(l, scs[k])
    end
    ncs = get(d, "NCS", nothing)
    if ncs isa AbstractDict
        for (k, l) in ("AC" => "ac", "PC" => "pc", "IH" => "ih")
            add!(l, get(ncs, k, nothing))
        end
    end
    lbl, m = _landmarks_sort(lbl, pos)
    return lbl, _als2ras(m), :head
end

# ASA .elc: positions (unit of the file → mm) labelled as landmarks
function _landmarks_elc(file_name::String)
    lines = strip.(readlines(file_name))
    scale = 1.0
    n = nothing
    ip = nothing
    il = nothing
    for (i, l) in enumerate(lines)
        if startswith(lowercase(l), "unitposition")
            u = lowercase(last(split(l)))
            scale =
                u == "m" ? 1000.0 :
                u == "cm" ? 10.0 :
                u == "mm" ? 1.0 :
                throw(ArgumentError("$file_name: unknown unit $u."))
        elseif startswith(lowercase(l), "numberpositions")
            n = parse(Int64, last(split(l)))
        elseif lowercase(l) == "positions"
            ip = i
        elseif lowercase(l) == "labels"
            il = i
        end
    end
    (isnothing(n) || isnothing(ip) || isnothing(il)) &&
        throw(
            ArgumentError(
                "$file_name is not an ASA electrode file (NumberPositions, Positions, Labels).",
            ),
        )
    # positions may be written as "label: x y z" or "x y z"; labels may be several per line
    pp = [split(last(split(l, ':'))) for l in lines[(ip + 1):(il - 1)] if !isempty(l)]
    labels = reduce(
        vcat,
        [split(l) for l in lines[(il + 1):end] if !isempty(l)];
        init = SubString{String}[],
    )
    (length(pp) >= n && length(labels) >= n) ||
        throw(
            ArgumentError(
                "$file_name: fewer positions or labels than NumberPositions ($n).",
            ),
        )
    lbl = String[]
    pos = Vector{Float64}[]
    for i = 1:n
        l = get(_ELC_LANDMARKS, lowercase(labels[i]), nothing)
        (isnothing(l) || l in lbl) && continue
        push!(lbl, l)
        push!(pos, scale .* parse.(Float64, pp[i][1:3]))
    end
    return _landmarks_sort(lbl, pos)..., :unknown
end

# EGI coordinates.xml: names of the fiducials (sensors of type 2)
const _EGI_LANDMARKS = Dict(
    "nasion" => "nasion",
    "left periauricular point" => "lpa", "right periauricular point" => "rpa",
)

# EGI coordinates.xml: fiducials (cm → mm)
function _landmarks_egi(file_name::String)
    lbl = String[]
    pos = Vector{Float64}[]
    for s in _egi_coordinates(file_name)
        l = s.type == "2" ? get(_EGI_LANDMARKS, lowercase(s.name), nothing) : nothing
        p = 10 .* [s.x, s.y, s.z]
        (isnothing(l) || l in lbl || !all(isfinite, p)) && continue
        push!(lbl, l)
        push!(pos, p)
    end
    return _landmarks_sort(lbl, pos)..., :unknown
end

# EEGLAB labels of the fiducials
const _SET_LANDMARKS = Dict(
    "nz" => "nasion", "nas" => "nasion", "nasion" => "nasion", "fidnz" => "nasion",
    "lpa" => "lpa", "fidt9" => "lpa", "rpa" => "rpa", "fidt10" => "rpa",
    "iz" => "inion", "inion" => "inion",
)

# EEGLAB dataset: fiducials among the channels without data (EEGLAB coordinates → RAS
# orientation, unit guessed → mm)
function _landmarks_set(file_name::String)
    d = try
        MAT.matread(file_name)
    catch err
        throw(ArgumentError("$file_name cannot be read: $(sprint(showerror, err))."))
    end
    haskey(d, "EEG") && (d = d["EEG"])
    return _set_landmarks(_set_nodatchans(d))
end

# fiducials among the channels without data of an EEGLAB dataset (see _set_nodatchans())
function _set_landmarks(nd::AbstractVector)
    nd = Base.filter(c -> !isnothing(c.pos), nd)
    fid = Base.filter(c -> uppercase(c.type) == "FID", nd)
    lbl = String[]
    pos = Vector{Float64}[]
    for c in nd
        l = get(_SET_LANDMARKS, lowercase(c.label), nothing)
        (isnothing(l) || l in lbl) && continue
        push!(lbl, l)
        push!(pos, c.pos)
    end
    # three unlabelled fiducials: by their positions (x: nose, y: left)
    if isempty(lbl) && length(fid) == 3
        p = [c.pos for c in fid]
        n = argmax([q[1] for q in p])
        o = setdiff(1:3, n)
        l, r = p[o[1]][2] >= p[o[2]][2] ? (o[1], o[2]) : (o[2], o[1])
        lbl = ["nasion", "lpa", "rpa"]
        pos = [p[n], p[l], p[r]]
    end
    isempty(lbl) && return lbl, zeros(0, 3), :unknown
    # EEGLAB (x: nose, y: left) → RAS orientation (x: right, y: nose)
    pos = [[-q[2], q[1], q[3]] for q in pos]
    # unit: distance of the fiducials from the origin ~0.1 m, ~10 cm, ~100 mm
    r = median([sqrt(sum(abs2, q)) for q in pos])
    scale = r < 1 ? 1000.0 : r < 30 ? 10.0 : 1.0
    pos = [scale .* q for q in pos]
    return _landmarks_sort(lbl, pos)..., :unknown
end
