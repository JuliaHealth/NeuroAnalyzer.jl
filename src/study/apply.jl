export study_apply!

"""
    study_apply!(study, f; <keyword arguments>)

Process the study recordings: each file is loaded, processed by `f` and saved to `out_dir`; the design table then points to the new files. By default the recordings are processed one at a time (the processing functions use all threads), so memory use does not grow with the number of recordings; `ntasks` recordings may be processed in parallel. The processing is recorded in the history of each object (see `export_history()`) and of the study.

`f` takes a NEURO object and either modifies it in-place or returns a new NEURO object, e.g. `obj -> (filter!(obj; ...); reference_avg!(obj))` or `obj -> epoch(obj; marker_value = "stim", ep_offset = 0.2, ep_len = 1.0)`.

An error in one recording does not stop the others: its file is not changed and the error is reported in the returned table.

# Arguments

- `study::NeuroAnalyzer.STUDY`: modified in-place
- `f::Function`: processing function
- `out_dir::String`: output folder (relative to the study folder or absolute); files keep their names (and subfolders, if they are in the study folder)
- `overwrite::Bool=false`: if `true`, overwrite existing output files
- `all::Bool=false`: if `true`, process also the recordings excluded from the analyses
- `ntasks::Int64=1`: number of recordings processed in parallel (Julia must be started with several threads); all of them are kept in the memory

# Returns

- `DataFrame`: one row per processed recording: `subject`, `session`, `file` (output), `ok` and `error`

# Notes

Parallel processing (`ntasks > 1`) is faster if `f` has steps that use one thread (e.g. ICA); there is little to gain for steps that already use all threads (e.g. filtering of many channels). `f` must be safe to call from several threads: it must not modify variables shared by the recordings or make plots. The messages and progress bars of the processing functions are not shown. Random numbers of the default generator differ from those with `ntasks = 1`, but do not depend on the number of tasks above 1.

The cached measures (`study.measures`) of the previous files are kept, but they are out of date: `study_measure!()` recomputes them.

# See also

`study_interpolate!()`, `study_check()`

# Examples

```julia
study_apply!(study, obj -> resample(obj; new_sr = 256); out_dir = "resampled")
```
"""
function study_apply!(
    study::NA.STUDY,
    f::Function;
    out_dir::String,
    overwrite::Bool = false,
    all::Bool = false,
    ntasks::Int64 = 1,
)::DataFrame
    ntasks >= 1 || throw(ArgumentError("ntasks must be ≥ 1."))
    fname = startswith(string(nameof(f)), "#") ? "<anonymous function>" : string(nameof(f))
    return _study_apply!(
        study, (obj, _) -> f(obj);
        out_dir = out_dir, overwrite = overwrite, all = all, ntasks = ntasks,
        history = "study_apply!(study, $fname; out_dir = $(repr(out_dir)), all = $all)",
    ).table
end

# rows of the design to process (included recordings, or all)
function _study_rows(study::NA.STUDY, all::Bool)::Vector{Int64}
    rows = all ? collect(1:DataFrames.nrow(study.design)) : findall(study.design.include)
    isempty(rows) && throw(ArgumentError("No recordings to process."))
    return rows
end

# output files of the recordings `rows`: the same relative path in the output folder, with
# the suffix `suffix` (e.g. "-ica") and the extension `.hdf`
function _study_out_paths(
    study::NA.STUDY,
    rows::Vector{Int64},
    out_dir::String;
    suffix::String = "",
)::Tuple{Vector{String}, Vector{String}}
    od = isabspath(out_dir) ? out_dir : joinpath(study.root, out_dir)
    src = [_study_path(study, study.design.file[r]) for r in rows]
    dst = map(src) do s
        rel = relpath(abspath(s), study.root)
        startswith(rel, "..") && (rel = basename(s))
        return joinpath(od, splitext(rel)[1] * suffix * ".hdf")
    end
    allunique(dst) || throw(
        ArgumentError(
            "Output file names are not unique (files from different folders with the same name).",
        ),
    )
    any(abspath.(dst) .== abspath.(src)) &&
        throw(ArgumentError("out_dir must differ from the folder of the input files."))
    return src, dst
end

# check that the output files do not exist (unless overwrite)
function _study_check_out(dst::Vector{String}, overwrite::Bool)::Nothing
    overwrite && return nothing
    ex = Base.filter(isfile, dst)
    isempty(ex) || throw(
        ArgumentError(
            "Output files exist: $(join(ex, ", ")); to overwrite use overwrite=true.",
        ),
    )
    return nothing
end

# process the recordings: `f(obj, row)` (row: row of the design) modifies the object in-place
# or returns a new one, which is saved to `out_dir`; the design then points to the new files;
# with ntasks > 1, `f` is called from several threads
function _study_apply!(
    study::NA.STUDY,
    f::Function;
    out_dir::String,
    overwrite::Bool,
    all::Bool,
    history::String,
    ntasks::Int64 = 1,
)::@NamedTuple{table::DataFrame, rows::Vector{Int64}}
    rows = _study_rows(study, all)
    src, dst = _study_out_paths(study, rows, out_dir)
    _study_check_out(dst, overwrite)

    # not a BitVector: neighboring elements may be written from several threads
    ok = fill(false, length(rows))
    err = fill("", length(rows))
    function _one(k::Int64)
        try
            obj = _silent(() -> load_neuro(src[k]))
            r = f(obj, rows[k])
            r isa NA.NEURO && (obj = r)
            mkpath(dirname(dst[k]))
            _silent(() -> save_neuro(obj; file_name = dst[k], overwrite = true))
            ok[k] = true
        catch e
            err[k] = sprint(showerror, e)
        end
        return nothing
    end
    p = Progress(length(rows); dt = 1, barlen = 20, color = :white, enabled = progress_bar)
    if ntasks == 1
        # one recording at a time: the processing functions are multi-threaded and the memory
        # use does not grow with the number of recordings
        for k in eachindex(rows)
            _one(k)
            next!(p)
        end
    else
        # messages and progress bars of several recordings would be mixed up; the settings are
        # changed here once, not by the tasks
        pb = NA.progress_bar
        sem = Base.Semaphore(ntasks)
        try
            NA.progress_bar = false
            _silent() do
                _blas_serial() do
                    @sync for k in eachindex(rows)
                        Threads.@spawn Base.acquire(sem) do
                            _one(k)
                            next!(p)
                        end
                    end
                end
            end
        finally
            NA.progress_bar = pb
        end
    end
    finish!(p)

    # the design points to the new files
    for (k, r) in enumerate(rows)
        ok[k] && (study.design.file[r] = _study_rel(study, dst[k]))
    end
    nf = count(.!ok)
    nf > 0 && _warn(
        "$nf of $(length(rows)) recordings could not be processed (see the returned table).",
    )
    push!(study.history, history * (nf > 0 ? " # $nf failed" : ""))

    table = DataFrame(
        :subject => study.design.subject[rows],
        :session => study.design.session[rows],
        :file    => study.design.file[rows],
        :ok      => ok,
        :error   => err,
    )
    return (; table, rows)
end
