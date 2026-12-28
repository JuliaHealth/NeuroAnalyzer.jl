export export_simnibs

# MAT-file version 5 writer (SimNIBS reads sessions with scipy.io.loadmat(), which does not
# read the HDF5-based version 7.3 written by MAT.jl): char arrays, doubles, structs and cells

# struct array 1 × n (elements: values of the fields in the order of names)
struct _Mat5Struct
    names::Vector{String}
    elements::Vector{Vector{Any}}
end

# cell array 1 × n
struct _Mat5Cell
    elements::Vector{Any}
end

# MAT v5 data types and array classes
const _MI_INT8 = UInt32(1)
const _MI_INT32 = UInt32(5)
const _MI_UINT16 = UInt32(4)
const _MI_UINT32 = UInt32(6)
const _MI_DOUBLE = UInt32(9)
const _MI_MATRIX = UInt32(14)
const _MX_CELL = UInt32(1)
const _MX_STRUCT = UInt32(2)
const _MX_CHAR = UInt32(4)
const _MX_DOUBLE = UInt32(6)

# data element: tag (type, number of bytes) and the data padded to 8 bytes
function _mat5_element(io::IO, type::UInt32, data::Vector{UInt8})::Nothing
    write(io, htol(type), htol(UInt32(length(data))), data)
    write(io, zeros(UInt8, mod(-length(data), 8)))
    return nothing
end

_mat5_bytes(x::AbstractArray) = Vector{UInt8}(reinterpret(UInt8, htol.(vec(x))))

# array (miMATRIX) with the name (empty: element of a struct or cell)
function _mat5_matrix(io::IO, name::String, x)::Nothing
    b = IOBuffer()
    # class, dimensions, data
    if x isa _Mat5Struct || x isa _Mat5Cell
        cls = x isa _Mat5Struct ? _MX_STRUCT : _MX_CELL
        dims = (1, length(x.elements))
    elseif x isa AbstractString
        cls = _MX_CHAR
        u = transcode(UInt16, String(x))
        dims = isempty(u) ? (0, 0) : (1, length(u))
    else
        cls = _MX_DOUBLE
        v =
            x isa Real ? fill(Float64(x), 1, 1) :
            x isa AbstractVector ? reshape(Float64.(x), 1, :) : Float64.(x)
        dims = isempty(v) ? (0, 0) : size(v)
    end
    _mat5_element(b, _MI_UINT32, _mat5_bytes(UInt32[cls, 0]))
    _mat5_element(b, _MI_INT32, _mat5_bytes(Int32.(collect(dims))))
    _mat5_element(b, _MI_INT8, Vector{UInt8}(codeunits(name)))
    if cls === _MX_CHAR
        _mat5_element(b, _MI_UINT16, _mat5_bytes(u))
    elseif cls === _MX_DOUBLE
        _mat5_element(b, _MI_DOUBLE, isempty(v) ? UInt8[] : _mat5_bytes(v))
    elseif cls === _MX_STRUCT
        # field names: fixed length (null-terminated)
        len = max(32, maximum(ncodeunits, x.names; init = 0) + 1)
        _mat5_element(b, _MI_INT32, _mat5_bytes(Int32[len]))
        nm = zeros(UInt8, len * length(x.names))
        for (i, n) in enumerate(x.names)
            nm[((i - 1) * len + 1):((i - 1) * len + ncodeunits(n))] .= codeunits(n)
        end
        _mat5_element(b, _MI_INT8, nm)
        for e in x.elements
            length(e) == length(x.names) ||
                throw(ArgumentError("Struct element must have $(length(x.names)) fields."))
            for f in e
                _mat5_matrix(b, "", f)
            end
        end
    else
        for e in x.elements
            _mat5_matrix(b, "", e)
        end
    end
    _mat5_element(io, _MI_MATRIX, take!(b))
    return nothing
end

# MAT v5 file of the variables (name => value)
function _mat5_write(file_name::String, vars::Vector{<:Pair{String}})::Nothing
    open(file_name, "w") do io
        txt = "MATLAB 5.0 MAT-file, written by NeuroAnalyzer, Created on: $(Dates.format(Dates.now(), "e u d HH:MM:SS yyyy"))"
        write(io, rpad(txt, 116)[1:116])
        write(io, zeros(UInt8, 8))
        write(io, htol(UInt16(0x0100)), UInt8('I'), UInt8('M'))
        for (n, v) in vars
            _mat5_matrix(io, n, v)
        end
    end
    return nothing
end

# standard conductivities of SimNIBS (S/m) by tissue tag (simnibs.utils.cond_utils.standard_cond())
const _SIMNIBS_COND = Dict{Int64, Tuple{String, Float64}}(
    1 => ("WM", 0.126),
    2 => ("GM", 0.275),
    3 => ("CSF", 1.654),
    4 => ("Bone", 0.01),
    5 => ("Scalp", 0.465),
    6 => ("Eye_balls", 0.5),
    7 => ("Compact_bone", 0.008),
    8 => ("Spongy_bone", 0.025),
    9 => ("Blood", 0.6),
    10 => ("Muscle", 0.16),
    11 => ("Cartilage", 0.88),
    12 => ("Fat", 0.078),
    100 => ("Electrode_rubber", 29.4),
    500 => ("Saline", 1.0),
)

# SimNIBS field codes of the fields of import_simnibs()
const _SIMNIBS_FIELD_CODES = Dict(
    :v => "v",
    :E => "E",
    :magnE => "e",
    :J => "J",
    :magnJ => "j",
    :conductivity => "s",
)

# conductivities (COND struct array of 1000 tissue tags, as the SimNIBS GUI saves them):
# standard values, replaced by the rows of cond (:tag, :conductivity, optional :tissue)
function _simnibs_cond_struct(cond::Union{Nothing, DataFrame})::_Mat5Struct
    c = Dict{Int64, Tuple{String, Float64}}(_SIMNIBS_COND)
    if !isnothing(cond)
        all(in(names(cond)), ["tag", "conductivity"]) ||
            throw(ArgumentError("cond must have the columns :tag and :conductivity (S/m)."))
        for r in eachrow(cond)
            1 <= r.tag <= 1000 ||
                throw(ArgumentError("Tissue tags of cond must be in [1, 1000]."))
            isfinite(r.conductivity) && r.conductivity > 0 ||
                throw(ArgumentError("Conductivity of tissue $(r.tag) must be > 0 S/m."))
            nm =
                "tissue" in names(cond) ? String(r.tissue) : first(get(c, r.tag, ("", 0.0)))
            c[r.tag] = (nm, Float64(r.conductivity))
        end
    end
    el = [
        haskey(c, t) ? Any["COND", c[t][1], c[t][2], "", Float64[], Float64[]] :
        Any["COND", Float64[], Float64[], "", Float64[], Float64[]] for t = 1:1000
    ]
    return _Mat5Struct(
        [
            "type",
            "name",
            "value",
            "descrip",
            "distribution_type",
            "distribution_parameters",
        ],
        el,
    )
end

# SimNIBS installation: bin/simnibs (the path given: the executable or the installation
# folder; otherwise on the PATH or ~/SimNIBS-<version>, the newest); nothing: not found
function _simnibs_exe(simnibs::String = "")::Union{Nothing, String}
    exe = Sys.iswindows() ? "simnibs.cmd" : "simnibs"
    if !isempty(simnibs)
        p = expanduser(simnibs)
        isdir(p) && (p = joinpath(p, "bin", exe))
        isfile(p) || throw(ArgumentError("SimNIBS not found: $simnibs."))
        return abspath(p)
    end
    p = Sys.which("simnibs")
    isnothing(p) || return p
    homes = filter(
        isdir,
        [homedir(), joinpath(homedir(), "Applications"), get(ENV, "LOCALAPPDATA", "")],
    )
    dirs = String[]
    for h in homes
        append!(dirs, [joinpath(h, d) for d in readdir(h) if occursin(r"^SimNIBS-\d", d)])
    end
    # newest version first
    ver(d) = (
        m = match(r"SimNIBS-(\d+)\.(\d+)", basename(d));
        isnothing(m) ? (0, 0) : parse.(Int64, (m[1], m[2]))
    )
    for d in sort(dirs; by = ver, rev = true)
        isfile(joinpath(d, "bin", exe)) && return joinpath(d, "bin", exe)
    end
    return nothing
end

# coil models folder of a SimNIBS installation (from bin/simnibs); nothing: not found
function _simnibs_coil_dir(exe::Union{Nothing, String})::Union{Nothing, String}
    isnothing(exe) && return nothing
    root = dirname(dirname(exe))
    for (d, _, _) in walkdir(root)
        endswith(d, joinpath("simnibs", "resources", "coil_models")) && return d
    end
    return nothing
end

# coil file of SimNIBS: an existing file (absolute path), a model of the SimNIBS installation
# (path relative to its coil_models folder, e.g. legacy_and_other/Magstim_70mm_Fig8.ccd) or
# the name as given (resolved by SimNIBS)
function _simnibs_coil(coil::String, coil_dir::Union{Nothing, String})::String
    isempty(coil) && throw(
        ArgumentError(
            "Coil model of the TMS montage is not given (coil, e.g. \"Magstim_70mm_Fig8.ccd\").",
        ),
    )
    isfile(expanduser(coil)) && return abspath(expanduser(coil))
    if !isnothing(coil_dir)
        isfile(joinpath(coil_dir, coil)) && return coil
        for (d, _, fs) in walkdir(coil_dir)
            coil in fs && return relpath(joinpath(d, coil), coil_dir)
        end
        throw(ArgumentError("Coil $coil not found in the SimNIBS coil models ($coil_dir)."))
    end
    _warn("SimNIBS installation not found: the coil $coil is written as given")
    return coil
end

# position (label or coordinates, mm) of an element of the montage; nothing: not given
_simnibs_pos(c::Vector{Float64}, lbl::String)::Union{Nothing, String, Vector{Float64}} =
    all(isfinite, c) ? c : isempty(lbl) ? nothing : lbl

# list (poslist) of a montage: TDCSLIST or TMSLISTs (one per coil model)
function _simnibs_lists(
    m::NA.NIBSMONTAGE,
    name::String,
    cond::_Mat5Struct,
    anisotropy::Symbol,
    coil_dir::Union{Nothing, String},
)::Vector{_Mat5Struct}
    df = m.elements
    cl = [
        "cond",
        "anisotropy_type",
        "fn_tensor_nifti",
        "aniso_maxratio",
        "aniso_maxcond",
        "name",
        "solver_options",
        "type",
    ]
    cv(t) = Any[cond, string(anisotropy), "", 10.0, 2.0, name, "", t]
    pos(r) = _simnibs_pos([r.x, r.y, r.z], r.label)
    ydir(r) = _simnibs_pos([r.ydir_x, r.ydir_y, r.ydir_z], r.ydir)
    if m.type === :tes
        # channels 1, 2, …: the same current for all electrodes of a channel
        chs = sort(unique(df.channel))
        chs == collect(1:length(chs)) ||
            throw(
                ArgumentError(
                    "Channels of the montage must be numbered 1, 2, … (SimNIBS channels).",
                ),
            )
        cur = Float64[]
        for c in chs
            i = df.current[df.channel .== c]
            all(≈(i[1]), i) ||
                throw(ArgumentError("Electrodes of channel $c have different currents."))
            push!(cur, i[1])
        end
        abs(sum(cur)) <= 1e-6 * max(1, maximum(abs, cur)) ||
            throw(
                ArgumentError(
                    "Currents of the channels must sum to 0 mA (sum: $(sum(cur)) mA).",
                ),
            )
        el = Vector{Any}[]
        for r in eachrow(df)
            r.shape === :custom && throw(
                ArgumentError(
                    "Electrode $(r.label): custom shapes cannot be exported to SimNIBS.",
                ),
            )
            p = pos(r)
            isnothing(p) && throw(
                ArgumentError(
                    "Electrode $(r.label) has no position (label or coordinates).",
                ),
            )
            push!(
                el,
                Any[
                    "ELECTRODE", r.label, "plane", r.shape === :rect ? "rect" : "ellipse",
                    p,
                    [r.width, r.height], something(ydir(r), Float64[]), Float64[],
                    r.thickness,
                    Float64(r.channel), Float64[], Float64[], Float64[],
                ],
            )
        end
        en = [
            "type", "name", "definition", "shape", "centre", "dimensions", "pos_ydir",
            "vertices",
            "thickness", "channelnr", "holes", "plug", "dimensions_sponge",
        ]
        # mA → A
        return [
            _Mat5Struct(
                [cl; ["currents", "fnamefem", "electrode"]],
                [[cv("TDCSLIST"); Any[cur ./ 1000, "", _Mat5Struct(en, el)]]],
            ),
        ]
    end
    # TMS: one list per coil model
    mtx = get(m.header, :matsimnibs, nothing)
    mtx isa AbstractVector && length(mtx) == DataFrames.nrow(df) ||
        (mtx = fill(nothing, DataFrames.nrow(df)))
    pn = [
        "type",
        "name",
        "date",
        "matsimnibs",
        "didt",
        "fnamefem",
        "centre",
        "pos_ydir",
        "distance",
    ]
    lists = _Mat5Struct[]
    for c in unique(df.coil)
        ps = Vector{Any}[]
        for (k, r) in enumerate(eachrow(df))
            r.coil == c || continue
            M = mtx[k]
            if isnothing(M)
                p = pos(r)
                isnothing(p) && throw(
                    ArgumentError(
                        "Coil position $(r.label) has no position (label or coordinates).",
                    ),
                )
                y = ydir(r)
                isnothing(y) && throw(
                    ArgumentError(
                        "Coil position $(r.label) has no orientation: give ydir (the position the coil handle points to).",
                    ),
                )
            else
                p, y = Float64[], Float64[]
            end
            isfinite(r.didt) && r.didt > 0 ||
                throw(ArgumentError("dI/dt of coil position $(r.label) must be > 0 A/µs."))
            # A/µs → A/s
            push!(
                ps,
                Any["POSITION", r.label, "", isnothing(M) ? Float64[] : M, r.didt * 1e6, "",
                    p, y,
                    isfinite(r.distance) ? r.distance : 4.0],
            )
        end
        push!(
            lists,
            _Mat5Struct(
                [cl; ["fnamecoil", "suppl", "pos"]],
                [
                    [
                        cv("TMSLIST");
                        Any[_simnibs_coil(c, coil_dir), Float64[], _Mat5Struct(pn, ps)]
                    ],
                ],
            ),
        )
    end
    return lists
end

"""
    export_simnibs(file_name, x; <keyword arguments>)

Save a montage (`nibs_montage()`) or a protocol (`nibs_protocol()`) as a SimNIBS session file (`.mat`), to be run with SimNIBS (`simnibs <file_name>`, or `run_simnibs()`) or opened in the SimNIBS GUI.

- TES (tDCS, tACS, tRNS, tPCS): a TDCS list with the electrodes (shape, size, thickness, centre and orientation) and the currents of the channels (tACS, tRNS: amplitudes; the field is linear in the current, so the simulation gives the field at the peak of the waveform)
- TMS: a TMS list per coil model with the coil positions (centre on the scalp, direction of the handle, distance and dI/dt; the 4×4 coil matrices of an imported SimNIBS montage are used as they are)

Positions are labels of the EEG cap of the montage (`subpath/eeg_positions/<cap>.csv`) or coordinates in mm in the space of the subject (scanner RAS of the T1 of the head model, `frame = :ras`). The waveform and timing of a protocol are not part of a SimNIBS simulation.

# Arguments

- `file_name::String`: name of the file to save (`.mat`)
- `x::Union{NeuroAnalyzer.NIBSMONTAGE, NeuroAnalyzer.NIBSPROTOCOL}`: montage or protocol
- `subpath::String`: head model folder of the subject (`m2m_<subject>`, created by SimNIBS `charm`)
- `pathfem::String=""`: output folder of the simulation; `""`: the name of the file without the extension
- `fields::Vector{Symbol}=[:magnE, :E]`: fields to calculate: `:v` (potential, TES), `:E`, `:magnE`, `:J`, `:magnJ`, `:conductivity`
- `space::Symbol=:subject`: volumes of the fields (NIfTI): `:subject` (space of the subject), `:mni`, `:both` or `:none`
- `surface::Bool=true`: map the fields to the middle cortical surface
- `anisotropy::Symbol=:scalar`: conductivity type: `:scalar` (isotropic), `:vn` (volume normalized), `:dir` (direct mapping), `:mc` (mean conductivity); anisotropic types need the diffusion tensors of the head model
- `cond::Union{Nothing, DataFrame}=nothing`: conductivities (S/m) replacing the SimNIBS standard values: columns `:tag` (SimNIBS tissue tag, e.g. 1: WM, 2: GM, 3: CSF, 4: bone, 5: scalp) and `:conductivity` (e.g. `montage.header[:conductivity]` of an imported session); `nothing`: the conductivities of an imported montage (if any), otherwise the standard values
- `simnibs::String=""`: SimNIBS installation (folder or `bin/simnibs`) to find the coil models; `""`: on the PATH or in `~/SimNIBS-<version>`
- `overwrite::Bool=false`: overwrite an existing file

# Returns

- `Nothing`

# See also

`run_simnibs()`, `import_simnibs()`, `nibs_montage()`, `nibs_protocol()`
"""
function export_simnibs(
    file_name::String,
    x::Union{NA.NIBSMONTAGE, NA.NIBSPROTOCOL};
    subpath::String,
    pathfem::String = "",
    fields::Vector{Symbol} = [:magnE, :E],
    space::Symbol = :subject,
    surface::Bool = true,
    anisotropy::Symbol = :scalar,
    cond::Union{Nothing, DataFrame} = nothing,
    simnibs::String = "",
    overwrite::Bool = false,
)::Nothing
    # validate
    lowercase(splitext(file_name)[2]) == ".mat" ||
        throw(ArgumentError("file_name must have the .mat extension."))
    !overwrite && isfile(file_name) &&
        throw(
            ArgumentError(
                "File $file_name cannot be saved, to overwrite use overwrite=true.",
            ),
        )
    _check_var(space, [:subject, :mni, :both, :none], "space")
    _check_var(anisotropy, [:scalar, :vn, :dir, :mc], "anisotropy")
    isempty(fields) && throw(ArgumentError("fields must not be empty."))
    for f in fields
        haskey(_SIMNIBS_FIELD_CODES, f) ||
            throw(
                ArgumentError(
                    "fields must be one or more of $(join(":" .* string.(sort(collect(keys(_SIMNIBS_FIELD_CODES)))), ", ")).",
                ),
            )
    end
    m = x isa NA.NIBSPROTOCOL ? x.montage : x
    m.type === :tms && :v in fields &&
        throw(ArgumentError("The potential (:v) is not calculated for TMS."))
    DataFrames.nrow(m.elements) > 0 ||
        throw(ArgumentError("The montage has no electrodes or coil positions."))
    # coordinates are in the space of the subject
    df = m.elements
    coords = any(
        all(isfinite, (r.x, r.y, r.z)) || all(isfinite, (r.ydir_x, r.ydir_y, r.ydir_z))
        for r in eachrow(df)
    )
    coords && !(m.frame in (:ras, :unknown)) &&
        throw(
            ArgumentError(
                "Coordinates of the montage must be in the space of the subject (frame :ras), not :$(m.frame).",
            ),
        )
    subpath = abspath(expanduser(subpath))
    isdir(subpath) || _warn(
        "Head model folder $subpath not found: the session is written, but it must exist when SimNIBS runs",
    )
    # EEG cap of the labels
    cap = joinpath(
        subpath,
        "eeg_positions",
        (isempty(m.cap) ? "EEG10-10_UI_Jurak_2007" : m.cap) * ".csv",
    )
    labels = any(!all(isfinite, (r.x, r.y, r.z)) for r in eachrow(df))
    isdir(subpath) && labels && !isfile(cap) &&
        throw(
            ArgumentError(
                "EEG cap $(basename(cap)) of the montage not found in $(dirname(cap)).",
            ),
        )
    isnothing(cond) && get(m.header, :conductivity, nothing) isa DataFrame &&
        (cond = m.header[:conductivity])
    nm = x isa NA.NIBSPROTOCOL ? get(x.header, :name, "") : ""
    isempty(nm) && (nm = get(m.header, :name, ""))
    nm isa String || (nm = "")

    lists = _simnibs_lists(
        m,
        nm,
        _simnibs_cond_struct(cond),
        anisotropy,
        _simnibs_coil_dir(_simnibs_exe(simnibs)),
    )
    pathfem = abspath(expanduser(isempty(pathfem) ? splitext(file_name)[1] : pathfem))
    codes = join(unique(_SIMNIBS_FIELD_CODES[f] for f in fields))
    _mat5_write(
        file_name,
        [
            "type" => "SESSION",
            "date" => Dates.format(Dates.now(), "yyyy-mm-dd HH:MM:SS"),
            "subpath" => subpath,
            "eeg_cap" => cap,
            "fnamehead" => "",
            "pathfem" => pathfem,
            "fname_tensor" => "",
            "open_in_gmsh" => 0.0,
            "map_to_vol" => Float64(space in (:subject, :both)),
            "map_to_MNI" => Float64(space in (:mni, :both)),
            "map_to_fsavg" => 0.0,
            "map_to_surf" => Float64(surface),
            "fields" => codes,
            "poslist" => _Mat5Cell(collect(Any, lists)),
        ],
    )
    _info(
        "Saved: SimNIBS session ($(m.type === :tes ? "TDCS" : "TMS"), $(DataFrames.nrow(df)) $(m.type === :tes ? "electrodes" : "coil positions")) to $file_name",
    )
    return nothing
end
