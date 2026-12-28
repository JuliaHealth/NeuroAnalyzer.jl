export import_simnibs

# results of a simulation, see import_simnibs()
const _SIMNIBS_RESULTS = @NamedTuple{
    volumes::Dict{Symbol, NA.MRI},
    surface::Union{Nothing, NA.SURFACE},
    montage::Union{Nothing, NA.NIBSMONTAGE},
    header::Dict{Symbol, Any},
}

# units of the SimNIBS fields (volumes: field name; surface overlays: quantity before the
# first '.', e.g. "E.normal" → E)
const _SIMNIBS_UNITS = Dict{String, String}(
    "v" => "V",
    "E" => "V/m",
    "magnE" => "V/m",
    "J" => "A/m²",
    "magnJ" => "A/m²",
    "D" => "V/m",
    "magnD" => "V/m",
    "conductivity" => "S/m",
)

# one SimNIBS structure or a structure array of a MAT file → vector of dictionaries
function _simnibs_structs(x)::Vector{Dict{String, Any}}
    x isa AbstractDict && return [Dict{String, Any}(x)]
    if x isa MAT.MatlabStructArray
        isempty(x.names) && return Dict{String, Any}[]
        return [
            Dict{String, Any}(n => x[n][i] for n in x.names) for
            i in eachindex(x[x.names[1]])
        ]
    end
    x isa AbstractArray && return reduce(
        vcat,
        [_simnibs_structs(y) for y in vec(x)];
        init = Dict{String, Any}[],
    )
    return Dict{String, Any}[]
end

# value of a MAT field as a vector of Float64 (empty if missing)
_simnibs_vec(d::AbstractDict, k::String)::Vector{Float64} =
    (
        v = get(d, k, nothing);
        v isa AbstractArray{<:Real} || v isa Real ? Float64.(vec([v;])) : Float64[]
    )

# unit of a field or overlay (angles of the overlays: radians)
_simnibs_unit(f::String)::String =
    endswith(f, ".angle") ? "rad" : get(_SIMNIBS_UNITS, split(f, '.')[1], "")

# tissues (SimNIBS tissue tags) and conductivities (S/m) of a list of a SimNIBS session
function _simnibs_cond(p::AbstractDict)::DataFrame
    cond = _simnibs_structs(get(p, "cond", nothing))
    tags = [
        i for i in eachindex(cond) if
        get(cond[i], "name", "") isa String && !isempty(cond[i]["name"])
    ]
    return DataFrame(
        :tag => tags,
        :tissue => [String(cond[i]["name"]) for i in tags],
        :conductivity =>
            [(v = _simnibs_vec(cond[i], "value"); isempty(v) ? NaN : v[1]) for i in tags],
    )
end

# montage of a list (poslist) of a SimNIBS session (MAT file `mat`): electrodes (TDCSLIST) or
# coil positions (TMSLIST; k_pos: one position); nothing: no electrodes or positions
function _simnibs_montage(
    mat::AbstractDict,
    p::AbstractDict,
    k_pos::Union{Nothing, Int64},
    name::String,
)::Union{Nothing, NA.NIBSMONTAGE}
    cap = get(mat, "eeg_cap", "")
    cap = cap isa String && !isempty(cap) ? splitext(basename(cap))[1] : ""
    xyz(e, k) = (c = _simnibs_vec(e, k); length(c) == 3 ? c : fill(NaN, 3))
    # electrodes (TES)
    el = _simnibs_structs(get(p, "electrode", nothing))
    # coil positions (TMS): one simulation (output file) per position
    pos = _simnibs_structs(get(p, "pos", nothing))
    !isnothing(k_pos) && 1 <= k_pos <= length(pos) && (pos = [pos[k_pos]])
    if occursin("TMS", string(get(p, "type", ""))) && !isempty(pos)
        # coil position and orientation (4×4, mm): x, y, z axes of the coil and its
        # centre; z points into the head; position on the scalp: centre + distance × z
        mtx = [
            (m = get(q, "matsimnibs", nothing);
                m isa AbstractMatrix{<:Real} && size(m) == (4, 4) ? Float64.(m) : nothing)
            for q in pos
        ]
        dist = [(d = _simnibs_vec(q, "distance"); isempty(d) ? NaN : d[1]) for q in pos]
        ctr = [
            isnothing(m) ? xyz(q, "centre") :
            m[1:3, 4] .+ (isnan(d) ? 0.0 : d) .* m[1:3, 3]
            for (q, m, d) in zip(pos, mtx, dist)
        ]
        # direction of the coil handle (y axis): a point 10 mm from the position
        ydir = [
            isnothing(m) ? xyz(q, "pos_ydir") : c .+ 10 .* m[1:3, 2]
            for (q, m, c) in zip(pos, mtx, ctr)
        ]
        df = DataFrame(
            :label => [(n = get(q, "name", ""); n isa String ? n : "") for q in pos],
            :x => [c[1] for c in ctr],
            :y => [c[2] for c in ctr],
            :z => [c[3] for c in ctr],
            :ydir => fill("", length(pos)),
            :ydir_x => [c[1] for c in ydir],
            :ydir_y => [c[2] for c in ydir],
            :ydir_z => [c[3] for c in ydir],
            :coil => fill(basename(string(get(p, "fnamecoil", ""))), length(pos)),
            :distance => dist,
            # A/s → A/µs
            :didt => [
                (d = _simnibs_vec(q, "didt"); isempty(d) ? NaN : d[1] / 1e6) for q in pos
            ],
            :intensity => fill(NaN, length(pos)),
        )
        return NA.NIBSMONTAGE(
            :tms, df, cap, :ras,
            Dict{Symbol, Any}(:name => name, :source => "SimNIBS", :matsimnibs => mtx),
        )
    elseif !isempty(el)
        currents = _simnibs_vec(p, "currents")
        ch = [(c = _simnibs_vec(e, "channelnr"); isempty(c) ? 0 : Int64(c[1])) for e in el]
        ctr = [xyz(e, "centre") for e in el]
        ydir = [xyz(e, "pos_ydir") for e in el]
        dims = [_simnibs_vec(e, "dimensions") for e in el]
        # circular electrodes: one dimension (diameter)
        dims = [length(d) == 1 ? [d[1], d[1]] : d for d in dims]
        shp = [(s = get(e, "shape", ""); s isa String ? s : "") for e in el]
        df = DataFrame(
            :label => [(n = get(e, "name", ""); n isa String ? n : "") for e in el],
            :x => [c[1] for c in ctr],
            :y => [c[2] for c in ctr],
            :z => [c[3] for c in ctr],
            :ydir => fill("", length(el)),
            :ydir_x => [c[1] for c in ydir],
            :ydir_y => [c[2] for c in ydir],
            :ydir_z => [c[3] for c in ydir],
            :channel => ch,
            # A → mA
            :current =>
                [1 <= c <= length(currents) ? 1_000 * currents[c] : NaN for c in ch],
            :shape => [
                s in ("rect", "rectangle") ? :rect : s == "ellipse" ? :ellipse : :custom for s in shp
            ],
            :width => [isempty(d) ? NaN : d[1] for d in dims],
            :height => [length(d) < 2 ? NaN : d[2] for d in dims],
            :thickness => [_simnibs_vec(e, "thickness") for e in el],
        )
        return NA.NIBSMONTAGE(
            :tes, df, cap, :ras, Dict{Symbol, Any}(:name => name, :source => "SimNIBS"),
        )
    end
    return nothing
end

# montage of one list (poslist) of a SimNIBS session file (.mat)
function _simnibs_session(file_name::String, list::Union{Nothing, Int64})::NA.NIBSMONTAGE
    lowercase(splitext(file_name)[2]) == ".mat" ||
        throw(ArgumentError("$file_name is not a SimNIBS session file (.mat)."))
    mat = try
        MAT.matread(file_name)
    catch err
        throw(ArgumentError("$file_name cannot be read: $(sprint(showerror, err))."))
    end
    pl = _simnibs_structs(get(mat, "poslist", nothing))
    isempty(pl) && throw(ArgumentError("$file_name contains no stimulation (poslist)."))
    types = [replace(string(get(p, "type", "")), "LIST" => "") for p in pl]
    # lists with electrodes or coil positions (the SimNIBS GUI may save empty lists)
    full = [
        !isempty(_simnibs_structs(get(p, "electrode", nothing))) ||
            !isempty(_simnibs_structs(get(p, "pos", nothing))) for p in pl
    ]
    lists =
        join(["$i: $t$(full[i] ? "" : " (empty)")" for (i, t) in enumerate(types)], ", ")
    if isnothing(list)
        count(full) == 1 ||
            throw(
                ArgumentError(
                    "$file_name contains $(count(full)) lists with electrodes or coil positions ($lists), select one with list.",
                ),
            )
        list = findfirst(full)
    end
    1 <= list <= length(pl) ||
        throw(ArgumentError("list must be in [1, $(length(pl))] ($lists)."))
    p = pl[list]
    n = get(p, "name", "")
    name = n isa String && !isempty(n) ? n : "$(types[list]) $list"
    m = _simnibs_montage(mat, p, nothing, name)
    isnothing(m) && throw(
        ArgumentError("List $list of $file_name has no electrodes or coil positions."),
    )
    sp = get(mat, "subpath", "")
    merge!(
        m.header,
        Dict{Symbol, Any}(
            :file_name => file_name,
            :list => list,
            :type => types[list],
            :subject =>
                sp isa String && !isempty(sp) ? basename(rstrip(sp, ['/', '\\'])) : nothing,
            :date => get(mat, "date", nothing),
            :anisotropy => get(p, "anisotropy_type", nothing),
            :conductivity => _simnibs_cond(p),
        ),
    )
    _info(
        "Imported SimNIBS session $(basename(file_name)), list $list ($(types[list])): $(DataFrames.nrow(m.elements)) $(m.type === :tes ? "electrodes" : "coil positions")",
    )
    return m
end

"""
    import_simnibs(path; <keyword arguments>)

Load the results of a SimNIBS simulation (TES, e.g. tDCS; temporal interference as two TES simulations; TMS: one simulation per coil position) from its output folder: electric field volumes, the electric field on the middle cortical (grey matter) surface and the montage (electrodes or coil position).

`path` may also be a SimNIBS session file (`.mat`, saved by the SimNIBS GUI or `sim_struct.SESSION`): its montage (electrodes of a TDCS list or coil positions of a TMS list) is returned as a `NeuroAnalyzer.NIBSMONTAGE`, e.g. to plan a protocol (`nibs_protocol()`) before running the simulation; `list` selects the list if the session contains several (e.g. a TDCS and a TMS list; empty lists, saved by the SimNIBS GUI, are not counted). The header of the montage contains the session settings: `:file_name`, `:list`, `:type`, `:subject`, `:date`, `:anisotropy`, `:conductivity`.

The simulation must have been run with the volume and surface outputs (SimNIBS options `map_to_vol`, `map_to_MNI`, `map_to_surf`; GUI: "Interpolate to a nifti volume", "Transform to MNI space", "Interpolate to cortical surface"). The full head mesh (`<simulation>.msh`, values per tetrahedron) is not imported: the volumes give the field in 3D. The head model itself (`m2m_<subject>`) is loaded with `import_simnibs_head()`.

- volumes (`subject_volumes/<simulation>_<field>.nii.gz` or `mni_volumes/<simulation>_MNI_<field>.nii.gz`): `NeuroAnalyzer.MRI` objects in the space of the subject (scanner RAS of the T1 of the head model, `frame = :ras`) or in MNI space (`frame = :mni`); vector fields (`E`, `J`) have 3 volumes (x, y, z components); fields: `v` (potential, V), `E`, `magnE` (electric field and its magnitude, V/m), `J`, `magnJ` (current density, A/m²), `conductivity` (S/m)
- surface (`subject_overlays/?h.central` and `?h.<simulation>.central.<field>`): middle cortical surface of both hemispheres (`merge_surfaces()`, the left hemisphere first) in the space of the subject (`frame = :ras`), with the fields as per-vertex values, e.g. `:E_magn`, `:E_normal` (component normal to the surface, positive: into the cortex), `:E_tangent`, `:E_angle` (rad), `:v`, `:J_magn`
- montage (`simnibs_simulation_*.mat`) as a `NeuroAnalyzer.NIBSMONTAGE` (`nibs_montage()`) in the space of the subject (`frame = :ras`): TES: electrodes: labels, centres and orientations (mm), channels, currents (mA), shapes, dimensions and thicknesses (mm); TMS: coil position of the simulation: label, position on the scalp (coil centre + distance along the coil axis) and direction of the handle (mm), coil model, coil–scalp distance (mm), dI/dt (A/µs); the 4×4 coil matrices of SimNIBS (`matsimnibs`: axes and centre of the coil, mm) are in `montage.header[:matsimnibs]`

The field, unit, space and simulation are stored in the header of each volume (`:quantity`, `:unit`, `:space`, `:simulation`) and the units of the surface values in the header of the surface (`:units`).

# Arguments

- `path::String`: output folder of the simulation (`pathfem`) or a SimNIBS session file (`.mat`)
- `fields::Vector{Symbol}=[:magnE, :E]`: fields to load as volumes (`:v`, `:E`, `:magnE`, `:J`, `:magnJ`, `:conductivity`); an empty vector: no volumes
- `space::Symbol=:subject`: space of the volumes: `:subject` or `:mni`
- `surface::Bool=true`: if `true`, load the middle cortical surface with the fields
- `sim::Union{Nothing, String}=nothing`: name of the simulation (output file name without `.msh`, e.g. `"ernie_TDCS_1_scalar"`) if the folder contains several; `nothing`: the only simulation of the folder
- `list::Union{Nothing, Int64}=nothing`: session file: number of the list (poslist) to import; `nothing`: the only list with electrodes or coil positions

# Returns

Session file: `NeuroAnalyzer.NIBSMONTAGE`. Output folder: named tuple:

- `volumes::Dict{Symbol, NeuroAnalyzer.MRI}`: volumes of the fields
- `surface::Union{Nothing, NeuroAnalyzer.SURFACE}`: middle cortical surface with the fields
- `montage::Union{Nothing, NeuroAnalyzer.NIBSMONTAGE}`: electrodes or coil position (`nothing` without the `.mat` file)
- `header::Dict{Symbol, Any}`: simulation: `:program`, `:version`, `:simulation`, `:type` (`"TDCS"`, `"TMS"`), `:subject` (head model folder), `:date`, `:anisotropy`, `:conductivity` (tissues and conductivities, S/m), `:path`

# See also

`run_simnibs()`, `export_simnibs()`, `import_simnibs_head()`, `plot_slices()`
"""
function import_simnibs(
    path::String;
    fields::Vector{Symbol} = [:magnE, :E],
    space::Symbol = :subject,
    surface::Bool = true,
    sim::Union{Nothing, String} = nothing,
    list::Union{Nothing, Int64} = nothing,
)::Union{_SIMNIBS_RESULTS, NA.NIBSMONTAGE}
    # SimNIBS session: montage of one list
    isfile(path) && return _simnibs_session(path, list)
    # validate
    isdir(path) || throw(ArgumentError("Folder or file $path does not exist."))
    _check_var(space, [:subject, :mni], "space")
    fn_ok = [:v, :E, :magnE, :J, :magnJ, :conductivity]
    for f in fields
        f in fn_ok || throw(
            ArgumentError(
                "fields must be one or more of $(join(":" .* string.(fn_ok), ", ")).",
            ),
        )
    end

    # simulations: results (<simulation>.msh) or volumes of the folder
    vol_dir = joinpath(path, space === :subject ? "subject_volumes" : "mni_volumes")
    sims = [splitext(f)[1] for f in readdir(path) if endswith(f, ".msh")]
    if isempty(sims) && isdir(vol_dir)
        sims = unique([
            replace(f, r"(_MNI)?_(v|E|magnE|J|magnJ|conductivity)\.nii(\.gz)?$" => "")
            for f in readdir(vol_dir) if occursin(r"\.nii(\.gz)?$", f)
        ])
    end
    isempty(sims) && throw(ArgumentError("No SimNIBS simulation found in $path."))
    if isnothing(sim)
        length(sims) == 1 || throw(
            ArgumentError(
                "$path contains $(length(sims)) simulations, select one with sim: $(join(sims, ", ")).",
            ),
        )
        sim = sims[1]
    else
        sim in sims || throw(
            ArgumentError(
                "Simulation $sim not found in $path; available: $(join(sims, ", ")).",
            ),
        )
    end

    # settings of the simulation (.mat) and the SimNIBS version (log)
    mats = sort([
        f for f in readdir(path; join = true) if
        occursin(r"^simnibs_simulation_.*\.mat$", basename(f))
    ])
    logs = sort([
        f for f in readdir(path; join = true) if
        occursin(r"^simnibs_simulation_.*\.log$", basename(f))
    ])
    header = Dict{Symbol, Any}(
        :program => "SimNIBS",
        :version => nothing,
        :simulation => sim,
        :type => nothing,
        :subject => nothing,
        :date => nothing,
        :anisotropy => nothing,
        :conductivity => nothing,
        :path => path,
    )
    if !isempty(logs)
        m = match(r"simnibs (\d+\.\d+[\w.+-]*)", read(logs[end], String))
        isnothing(m) || (header[:version] = String(m[1]))
    end
    montage = nothing
    if isempty(mats)
        _info("No simnibs_simulation_*.mat file in $path: the montage is not imported")
    else
        mat = try
            MAT.matread(mats[end])
        catch err
            throw(ArgumentError("$(mats[end]) cannot be read: $(sprint(showerror, err))."))
        end
        header[:date] = get(mat, "date", nothing)
        sp = get(mat, "subpath", "")
        header[:subject] =
            sp isa String && !isempty(sp) ? basename(rstrip(sp, ['/', '\\'])) : nothing
        # simulation of the session (poslist) with this output file
        pl = _simnibs_structs(get(mat, "poslist", nothing))
        # by the output file (fnamefem), or by the numbers of the list and the position in the
        # name of the simulation (<subject>_TDCS_<list>, <subject>_TMS_<list>-<position>_<coil>)
        k = findfirst(p -> splitext(basename(string(get(p, "fnamefem", ""))))[1] == sim, pl)
        k_pos = nothing
        if isnothing(k)
            m = match(r"_(?:TDCS|TMS)_(\d+)(?:-(\d+))?", sim)
            if !isnothing(m)
                k_list = parse(Int64, m[1])
                1 <= k_list <= length(pl) && (k = k_list)
                isnothing(m[2]) || (k_pos = parse(Int64, m[2]))
            end
        end
        isnothing(k) && length(pl) == 1 && (k = 1)
        if isnothing(k)
            _info(
                "Simulation $sim not found in $(basename(mats[end])): the montage is not imported",
            )
        else
            p = pl[k]
            header[:type] = replace(string(get(p, "type", "")), "LIST" => "")
            header[:anisotropy] = get(p, "anisotropy_type", nothing)
            header[:conductivity] = _simnibs_cond(p)
            montage = _simnibs_montage(mat, p, k_pos, sim)
        end
    end

    # volumes
    volumes = Dict{Symbol, NA.MRI}()
    if !isempty(fields)
        isdir(vol_dir) || throw(
            ArgumentError(
                "No $(basename(vol_dir)) folder in $path: run the simulation with the $(space === :subject ? "map_to_vol" : "map_to_MNI") option.",
            ),
        )
        for f in fields
            fn = joinpath(
                vol_dir,
                sim * (space === :mni ? "_MNI_" : "_") * string(f) * ".nii.gz",
            )
            isfile(fn) || (fn = replace(fn, r"\.gz$" => ""))
            isfile(fn) ||
                throw(ArgumentError("Volume of the field $f not found: $fn(.gz)."))
            v = import_nifti(fn; frame = space === :subject ? :ras : :mni)
            merge!(
                v.header,
                Dict{Symbol, Any}(
                    :quantity => f,
                    :unit => _simnibs_unit(string(f)),
                    :space => space,
                    :simulation => sim,
                    :program => "SimNIBS",
                ),
            )
            volumes[f] = v
        end
    end

    # middle cortical surface of both hemispheres with the fields
    srf = nothing
    if surface
        ov_dir = joinpath(path, "subject_overlays")
        isdir(ov_dir) || throw(
            ArgumentError(
                "No subject_overlays folder in $path: run the simulation with the map_to_surf option (or use surface = false).",
            ),
        )
        hemis = NA.SURFACE[]
        units = Dict{Symbol, String}()
        for h in ("lh", "rh")
            fs = joinpath(ov_dir, "$h.central")
            isfile(fs) || throw(ArgumentError("Surface $fs not found."))
            s = import_surf(fs)
            # SimNIBS writes the surfaces in the coordinates of the head model (scanner RAS)
            s.frame = :ras
            pre = "$h.$sim.central."
            for f in sort(readdir(ov_dir))
                startswith(f, pre) || continue
                q = f[(length(pre) + 1):end]
                x = import_curv(joinpath(ov_dir, f))
                length(x) == size(s.vertices, 1) ||
                    throw(
                        ArgumentError(
                            "$f has $(length(x)) values, $(size(s.vertices, 1)) expected (vertices of $h.central).",
                        ),
                    )
                k = Symbol(replace(q, "." => "_"))
                s.values[k] = reshape(x, :, 1)
                units[k] = _simnibs_unit(q)
            end
            s.header[:hemisphere] = h
            push!(hemis, s)
        end
        srf = merge_surfaces(hemis)
        merge!(
            srf.header,
            Dict{Symbol, Any}(
                :file_type => "SimNIBS middle cortical surface",
                :surface_type => "central",
                :units => units,
                :simulation => sim,
                :program => "SimNIBS",
            ),
        )
    end

    _info(
        "Imported SimNIBS simulation $sim: $(length(volumes)) volume$(length(volumes) == 1 ? "" : "s")" *
        (
            isnothing(srf) ? "" :
            ", surface ($(size(srf.vertices, 1)) vertices, $(length(srf.values)) fields)"
        ) *
        (isnothing(montage) ? "" : ", $(DataFrames.nrow(montage.elements)) electrodes"),
    )

    # (not converted to the type of the results automatically: the returned type is a union)
    return convert(
        _SIMNIBS_RESULTS,
        (volumes = volumes, surface = srf, montage = montage, header = header),
    )
end
