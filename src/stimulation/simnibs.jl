export run_simnibs

"""
    run_simnibs(x; <keyword arguments>)

Simulate the electric field of a montage (`nibs_montage()`) or a protocol (`nibs_protocol()`) with SimNIBS and load the results: the session is saved (`export_simnibs()`) as `out_dir/neuroanalyzer_session.mat`, SimNIBS (`simnibs`) runs it in `out_dir` and the results are imported (`import_simnibs()`). SimNIBS must be installed and the head model of the subject created (SimNIBS `charm`).

A simulation of a TES head model takes a few minutes; TMS: one simulation per coil position. The SimNIBS log is in `out_dir` (`simnibs_simulation_*.log`).

# Arguments

- `x::Union{NeuroAnalyzer.NIBSMONTAGE, NeuroAnalyzer.NIBSPROTOCOL}`: montage or protocol
- `subpath::String`: head model folder of the subject (`m2m_<subject>`)
- `out_dir::String`: output folder of the simulation (created)
- `fields::Vector{Symbol}=[:magnE, :E]`: fields to calculate and load: `:v` (potential, TES), `:E`, `:magnE`, `:J`, `:magnJ`, `:conductivity`
- `space::Symbol=:subject`: volumes of the fields: `:subject` (space of the subject), `:mni` or `:none`
- `surface::Bool=true`: map the fields to the middle cortical surface and load it
- `anisotropy::Symbol=:scalar`: conductivity type: `:scalar`, `:vn`, `:dir`, `:mc`
- `cond::Union{Nothing, DataFrame}=nothing`: conductivities (S/m) replacing the SimNIBS standard values (columns `:tag`, `:conductivity`), see `export_simnibs()`
- `simnibs::String=""`: SimNIBS installation (folder or `bin/simnibs`); `""`: on the PATH or in `~/SimNIBS-<version>` (the newest)
- `cpus::Int64=1`: number of processes of SimNIBS (TMS: simulations of the coil positions in parallel)
- `overwrite::Bool=false`: if `out_dir` contains the results of an earlier SimNIBS simulation, delete `out_dir` with all its contents (SimNIBS does not run in a folder with results)

# Returns

Named tuple of `import_simnibs()` (`volumes`, `surface`, `montage`, `header`) of the simulation, or a vector of them if there are several simulations (TMS: one per coil position)

# See also

`export_simnibs()`, `import_simnibs()`, `nibs_montage()`, `nibs_protocol()`, `nibs_model()`

# Examples

```julia
m = nibs_montage(; anode = "C3", cathode = "Fp2", current = 2)
r = run_simnibs(m; subpath = "m2m_ernie", out_dir = "tdcs")
```
"""
function run_simnibs(
    x::Union{NA.NIBSMONTAGE, NA.NIBSPROTOCOL};
    subpath::String,
    out_dir::String,
    fields::Vector{Symbol} = [:magnE, :E],
    space::Symbol = :subject,
    surface::Bool = true,
    anisotropy::Symbol = :scalar,
    cond::Union{Nothing, DataFrame} = nothing,
    simnibs::String = "",
    cpus::Int64 = 1,
    overwrite::Bool = false,
)::Union{_SIMNIBS_RESULTS, Vector{_SIMNIBS_RESULTS}}
    # validate
    _check_var(space, [:subject, :mni, :none], "space")
    cpus >= 1 || throw(ArgumentError("cpus must be ≥ 1."))
    exe = _simnibs_exe(simnibs)
    isnothing(exe) && throw(
        ArgumentError(
            "SimNIBS not found: install it (https://simnibs.github.io) or give its folder with simnibs.",
        ),
    )
    subpath = abspath(expanduser(subpath))
    isdir(subpath) || throw(ArgumentError("Head model folder $subpath not found."))
    out_dir = abspath(expanduser(out_dir))
    # results of an earlier simulation
    if isdir(out_dir) &&
       any(f -> occursin(r"^simnibs_simulation_.*\.mat$", f), readdir(out_dir))
        overwrite || throw(
            ArgumentError(
                "$out_dir contains the results of a SimNIBS simulation, to delete them use overwrite=true.",
            ),
        )
        rm(out_dir; recursive = true)
    end
    mkpath(out_dir)

    session = joinpath(out_dir, "neuroanalyzer_session.mat")
    export_simnibs(
        session, x;
        subpath = subpath,
        pathfem = out_dir,
        fields = fields,
        space = space,
        surface = surface,
        anisotropy = anisotropy,
        cond = cond,
        simnibs = exe,
        overwrite = true,
    )

    _info("Running SimNIBS ($exe) in $out_dir")
    out = _verbose() ? stdout : devnull
    try
        run(
            pipeline(
                Cmd([exe, session, "--cpus", string(cpus)]);
                stdout = out,
                stderr = out,
            ),
        )
    catch err
        err isa ProcessFailedException || rethrow()
        logs = sort([
            f for f in readdir(out_dir; join = true) if
            occursin(r"^simnibs_simulation_.*\.log$", basename(f))
        ])
        msg = isempty(logs) ? "" : "\n" * join(last(readlines(logs[end]), 15), "\n")
        throw(ErrorException("SimNIBS failed (session: $session).$msg"))
    end

    # one simulation per result mesh
    sims = sort([splitext(f)[1] for f in readdir(out_dir) if endswith(f, ".msh")])
    isempty(sims) && throw(ErrorException("SimNIBS did not write results to $out_dir."))
    flds = space === :none ? Symbol[] : fields
    sp = space === :mni ? :mni : :subject
    res = _SIMNIBS_RESULTS[
        import_simnibs(out_dir; fields = flds, space = sp, surface = surface, sim = s)
        for s in sims
    ]

    return length(res) == 1 ? res[1] : res
end
