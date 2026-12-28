export run_freesurfer

# surfaces of each hemisphere that a finished reconstruction has
const _FS_CORTEX_FILES = ("white", "pial", "inflated", "sphere")

# FreeSurfer installation folder: given, FREESURFER_HOME, on the PATH, standard folders; nothing: not found
function _freesurfer_home(freesurfer::String = "")::Union{Nothing, String}
    ok(d) =
        isfile(joinpath(d, "bin", "recon-all")) && isfile(joinpath(d, "SetUpFreeSurfer.sh"))
    if !isempty(freesurfer)
        d = abspath(expanduser(freesurfer))
        ok(d) || throw(ArgumentError("FreeSurfer not found in $freesurfer."))
        return d
    end
    dirs = String[]
    haskey(ENV, "FREESURFER_HOME") && push!(dirs, ENV["FREESURFER_HOME"])
    p = Sys.which("recon-all")
    isnothing(p) || push!(dirs, dirname(dirname(p)))
    for d in ("/usr/local/freesurfer", "/opt/freesurfer", "/Applications/freesurfer")
        isdir(d) || continue
        push!(dirs, d)
        # folders of the versions, the newest first
        v = [x for x in readdir(d) if occursin(r"^\d+(\.\d+)*", x)]
        append!(
            dirs,
            joinpath.(
                d,
                sort(
                    v;
                    by = x -> VersionNumber(match(r"^\d+(\.\d+){0,2}", x).match),
                    rev = true,
                ),
            ),
        )
    end
    i = findfirst(ok, dirs)
    return isnothing(i) ? nothing : abspath(dirs[i])
end

# run a FreeSurfer program in the environment of FreeSurfer; its output is saved to `log`
function _freesurfer_run(
    cmd::Vector{String},
    home::String,
    subjects_dir::String,
    log::String,
)::Nothing
    env = copy(ENV)
    env["FREESURFER_HOME"] = home
    env["SUBJECTS_DIR"] = subjects_dir
    # paths are passed as arguments, not as a part of the script
    sh = "source \"\$FREESURFER_HOME/SetUpFreeSurfer.sh\" > /dev/null; exec \"\$@\""
    c = setenv(Cmd(["bash", "-c", sh, "bash", cmd...]), env)
    ok = open(log, "a") do io
        p = run(pipeline(ignorestatus(c); stdout = io, stderr = io))
        return success(p)
    end
    ok && return nothing
    return throw(
        ErrorException(
            "FreeSurfer ($(cmd[1])) failed, log: $log\n" *
            join(last(readlines(log), 15), "\n"),
        ),
    )
end

# is a FreeSurfer reconstruction running in the subject folder (or was it interrupted)
_freesurfer_running(dir::String)::Bool =
    isdir(joinpath(dir, "scripts")) &&
    any(startswith("IsRunning"), readdir(joinpath(dir, "scripts")))

# landmarks of the MRI estimated from those of the average brain (fsaverage, MNI305) with the Talairach
# transform of the subject (scanner RAS → MNI305); frame :tkr
function _freesurfer_landmarks(dir::String, t1::NA.MRI)::Union{Nothing, DataFrame}
    f = joinpath(dir, "mri", "transforms", "talairach.xfm")
    isfile(f) || return nothing
    m = match(r"Linear_Transform\s*=\s*([^;]+);", read(f, String))
    isnothing(m) && return nothing
    x = tryparse.(Float64, split(m[1]))
    (length(x) == 12 && all(!isnothing, x)) || return nothing
    xfm = [permutedims(reshape(Float64.(x), 4, 3)); 0 0 0 1]
    lm = import_landmarks(joinpath(res_path, "fsaverage", "bem", "fsaverage-fiducials.fif"))
    lm = lm[in(_COREG_FIDUCIALS).(lm.label), :]
    # surface RAS and scanner RAS (= MNI305) of fsaverage are the same
    T = t1.header[:vox2ras_tkr] * inv(t1.header[:vox2ras]) * inv(xfm)
    p = _apply_transform(T, Matrix{Float64}(lm[:, [:x, :y, :z]]))
    lm.x, lm.y, lm.z = p[:, 1], p[:, 2], p[:, 3]
    return lm
end

"""
    run_freesurfer(t1; <keyword arguments>)

Create the head model of a subject from the T1-weighted MRI with FreeSurfer, ready for EEG and MEG forward solutions (`forward_eeg()`, `forward()`):

1. `:cortex`: reconstruction of the cortex (FreeSurfer `recon-all`): white matter, pial and inflated surfaces, atlas regions; source space (`source_space()`)
2. `:bem`: inner skull, outer skull and scalp (FreeSurfer `mri_watershed`), repaired if they cross (`bem_repair()`), with fewer triangles (`bem_decimate()`), and the solution of the boundary element model (`bem_solve()`)

FreeSurfer must be installed with its license file (Linux, macOS; https://surfer.nmr.mgh.harvard.edu). `recon-all` takes from about an hour to several hours and FreeSurfer 8 needs more than 20 GB of memory; without `:cortex` only its first part (about 15 minutes) is run, if the subject has no `mri/T1.mgz` yet.

Steps whose files are already in the folder of the subject are not repeated, so the function may be called again to load the results, and with subjects reconstructed before (e.g. on another computer). To start from the beginning, delete the folder of the subject.

Files saved in the folder of the subject, besides those of `recon-all`: `bem/watershed/` (surfaces of `mri_watershed`), `bem/inner_skull.surf`, `bem/outer_skull.surf`, `bem/outer_skin.surf` (after the repair; if they exist, they are used instead, so they can be corrected by hand) and `bem/<subject>-na-bem-sol.fif` (model with the solution, `import_bem()`). The output of FreeSurfer is in `scripts/run_freesurfer.log`.

`Warning:` check the surfaces on the MRI before using them (`plot_slices()`). The skull is hardly visible in T1-weighted images, so its surfaces are approximate, and wrong where a part of the head is outside the image. The landmarks are estimated from the average head and may be wrong by several mm: replace them with landmarks marked on the MRI if possible.

# Arguments

- `t1::String=""`: T1-weighted MRI of the whole head (any format read by FreeSurfer, e.g. `.nii.gz`, `.mgz`, a DICOM file of the series); not needed (and not used) if the subject has been reconstructed before
- `subject::String`: name of the subject (letters, digits, `_`, `-`, `.`)
- `subjects_dir::String`: folder with the subjects (created); the path must not contain spaces
- `steps::Vector{Symbol}=[:cortex, :bem]`: `:cortex`, `:bem` or both
- `spacing::String="oct6"`: spacing of the source space, see `source_space()`
- `triangles::Int64=5120`: largest number of triangles of a BEM surface
- `mindist::Real=2.0`: minimum distance (mm) between the BEM surfaces, see `bem_repair()`
- `conductivity::AbstractVector{<:Real}=[0.3, 0.006, 0.3]`: conductivities of the brain, skull and scalp (S/m)
- `freesurfer::String=""`: FreeSurfer installation folder; `""`: `FREESURFER_HOME`, on the PATH or in the standard folders
- `threads::Int64=4`: number of threads of FreeSurfer

# Returns

Named tuple, in MRI surface RAS coordinates (`:tkr`):

- `dir::String`: folder of the subject
- `mri::NeuroAnalyzer.MRI`: T1-weighted image (`mri/T1.mgz`)
- `scalp::NeuroAnalyzer.SURFACE`: head shape from the image (`scalp_surface()`), for the coregistration
- `landmarks::Union{Nothing, DataFrame}`: estimated nasion, LPA and RPA (`nothing`: no Talairach transform)
- `bem::Union{Nothing, NeuroAnalyzer.BEM}`: model with its solution (`nothing` without `:bem`)
- `src::Union{Nothing, NeuroAnalyzer.SOURCESPACE}`: cortical source space (`nothing` without `:cortex`)
- `surfaces::Dict{String, NeuroAnalyzer.SURFACE}`: `"lh.white"`, `"lh.pial"`, `"lh.inflated"` and the same of `"rh"`, with the regions of the Desikan-Killiany atlas (`:aparc`)

# See also

`import_simnibs_head()`, `forward()`, `forward_eeg()`, `coregister()`

# Examples

```julia
head = run_freesurfer("anna_T1.nii.gz"; subject = "anna", subjects_dir = "subjects")
# digitized electrodes, landmarks and head shape points: coregistration and lead field
fwd = forward_eeg(import_dig("anna_raw.fif"), head)
```
"""
function run_freesurfer(
    t1::String = "";
    subject::String,
    subjects_dir::String,
    steps::Vector{Symbol} = [:cortex, :bem],
    spacing::String = "oct6",
    triangles::Int64 = 5120,
    mindist::Real = 2.0,
    conductivity::AbstractVector{<:Real} = [0.3, 0.006, 0.3],
    freesurfer::String = "",
    threads::Int64 = 4,
)::@NamedTuple{
    dir::String,
    mri::NA.MRI,
    scalp::NA.SURFACE,
    landmarks::Union{Nothing, DataFrame},
    bem::Union{Nothing, NA.BEM},
    src::Union{Nothing, NA.SOURCESPACE},
    surfaces::Dict{String, NA.SURFACE},
}
    # validate
    isempty(steps) && throw(ArgumentError("steps must not be empty."))
    for s in steps
        _check_var(s, [:cortex, :bem], "steps")
    end
    occursin(r"^[A-Za-z0-9_][A-Za-z0-9_.-]*$", subject) ||
        throw(ArgumentError("subject must contain only letters, digits, _, - and ."))
    threads >= 1 || throw(ArgumentError("threads must be ≥ 1."))
    triangles >= 20 || throw(ArgumentError("triangles must be ≥ 20."))
    mindist > 0 || throw(ArgumentError("mindist must be > 0."))
    length(conductivity) == 3 && all(>(0), conductivity) ||
        throw(ArgumentError("conductivity must have 3 values > 0."))
    occursin(r"^(oct[1-7]|ico[0-6]|all)$", spacing) ||
        throw(ArgumentError("spacing must be \"oct<n>\", \"ico<n>\" or \"all\"."))
    subjects_dir = abspath(expanduser(subjects_dir))
    occursin(r"\s", subjects_dir) &&
        throw(
            ArgumentError(
                "The path of subjects_dir must not contain spaces (FreeSurfer does not support them).",
            ),
        )
    dir = joinpath(subjects_dir, subject)

    # what has to be done
    f_t1 = joinpath(dir, "mri", "T1.mgz")
    ws = joinpath(dir, "bem", "watershed")
    f_ws = [joinpath(ws, "$(subject)_$(n)_surface") for n in _BEM_FILES]
    f_bem = [joinpath(dir, "bem", "$n.surf") for n in _BEM_FILES]
    f_cortex =
        [joinpath(dir, "surf", "$h.$s") for h in ("lh", "rh") for s in _FS_CORTEX_FILES]
    _freesurfer_running(dir) && throw(
        ArgumentError(
            "FreeSurfer is running for the subject $subject, or was interrupted: wait until it is finished, " *
            "or delete $(joinpath(dir, "scripts", "IsRunning"))* and try again.",
        ),
    )
    need_cortex = :cortex in steps && !all(isfile, f_cortex)
    need_t1 = !isfile(f_t1)
    need_ws = :bem in steps && !all(isfile, f_bem) && !all(isfile, f_ws)

    if need_cortex || need_t1 || need_ws
        Sys.iswindows() && throw(ArgumentError("FreeSurfer is not available for Windows."))
        home = _freesurfer_home(freesurfer)
        isnothing(home) && throw(
            ArgumentError(
                "FreeSurfer not found: install it (https://surfer.nmr.mgh.harvard.edu) or give its folder with freesurfer.",
            ),
        )
        any(
            isfile,
            (
                get(ENV, "FS_LICENSE", ""),
                joinpath(home, "license.txt"),
                joinpath(home, ".license"),
            ),
        ) ||
            throw(
                ArgumentError(
                    "FreeSurfer license file not found ($(joinpath(home, "license.txt")) or FS_LICENSE).",
                ),
            )
        log = joinpath(dir, "scripts", "run_freesurfer.log")
        if need_cortex || need_t1
            args = ["recon-all", "-s", subject]
            if !isdir(joinpath(dir, "mri", "orig")) &&
               !isfile(joinpath(dir, "mri", "orig.mgz"))
                isempty(t1) && throw(
                    ArgumentError(
                        "t1 is needed: the subject $subject has not been reconstructed yet.",
                    ),
                )
                t1 = abspath(expanduser(t1))
                isfile(t1) || throw(ArgumentError("File $t1 not found."))
                occursin(r"\s", t1) &&
                    throw(
                        ArgumentError(
                            "The path of t1 must not contain spaces (FreeSurfer does not support them).",
                        ),
                    )
                # an existing folder is not accepted together with a new image
                isdir(dir) && !isempty(setdiff(readdir(dir), ["scripts"])) &&
                    throw(
                        ArgumentError(
                            "$dir exists, but has no MRI: delete it or choose another name of the subject.",
                        ),
                    )
                append!(args, ["-i", t1])
                # recon-all creates the folder itself
                log = joinpath(subjects_dir, "$subject-run_freesurfer.log")
            elseif !isempty(t1)
                _info("The subject $subject exists: its MRI is used, not $t1")
            end
            mkpath(subjects_dir)
            _info(
                "Running recon-all of $home: " *
                (
                    need_cortex ? "this may take several hours" :
                    "this takes about 15 minutes"
                ) * ", log: $log",
            )
            append!(
                args,
                [need_cortex ? "-all" : "-autorecon1", "-threads", string(threads)],
            )
            try
                _freesurfer_run(args, home, subjects_dir, log)
            catch err
                # recon-all -autorecon1 of FreeSurfer 8 ends with an error of a step that needs the results
                # of -autorecon2 (seg2cc: norm.mgz), after T1.mgz has been saved
                (!need_cortex && err isa ErrorException && isfile(f_t1)) || rethrow()
            end
            if dirname(log) == subjects_dir
                mv(log, joinpath(dir, "scripts", "run_freesurfer.log"); force = true)
                log = joinpath(dir, "scripts", "run_freesurfer.log")
            end
        elseif !isempty(t1)
            _info("The subject $subject exists: its MRI is used, not $t1")
        end
        if need_ws
            mkpath(ws)
            mkpath(dirname(log))
            _info("Running mri_watershed of $home")
            _freesurfer_run(
                [
                    "mri_watershed",
                    "-useSRAS",
                    "-surf",
                    joinpath(ws, subject),
                    f_t1,
                    joinpath(ws, "ws.mgz"),
                ],
                home, subjects_dir, log,
            )
            all(isfile, f_ws) || throw(
                ErrorException(
                    "FreeSurfer (mri_watershed) did not write the surfaces, log: $log",
                ),
            )
        end
    elseif !isempty(t1)
        _info("The subject $subject exists: its MRI is used, not $t1")
    end

    # results
    mri = import_mgh(f_t1; tkr = true)
    scalp = scalp_surface(mri)
    lm = _freesurfer_landmarks(dir, mri)

    bem = nothing
    if :bem in steps
        if !all(isfile, f_bem)
            surfs = [import_surf(f; tkr = true) for f in f_ws]
            for (s, n) in zip(surfs, ("inner_skull", "outer_skull", "scalp"))
                s.header[:surface] = n
            end
            m = bem_repair(NA.BEM(surfs, conductivity); mindist = mindist)
            for (f, s) in zip(f_bem, m.surfaces)
                export_surf(f, s; overwrite = true)
            end
        end
        bem = import_bem(f_bem; conductivity = conductivity)
        bem = bem_repair(bem_decimate(bem; triangles = triangles); mindist = mindist)
        bem = bem_solve(bem)
        export_bem(joinpath(dir, "bem", "$subject-na-bem-sol.fif"), bem; overwrite = true)
    end

    src = nothing
    surfaces = Dict{String, NA.SURFACE}()
    if :cortex in steps
        src = source_space(dir; spacing = spacing)
        for h in ("lh", "rh"), s in ("white", "pial", "inflated")
            srf = import_surf(joinpath(dir, "surf", "$h.$s"); tkr = true)
            f = joinpath(dir, "label", "$h.aparc.annot")
            isfile(f) && surface_annot!(srf, f)
            surfaces["$h.$s"] = srf
        end
    end
    return (
        dir = dir,
        mri = mri,
        scalp = scalp,
        landmarks = lm,
        bem = bem,
        src = src,
        surfaces = surfaces,
    )
end
