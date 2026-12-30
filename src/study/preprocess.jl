export study_interpolate!
export study_ica!
export study_import_ica!
export study_ica
export study_ica_select!
export study_ica_remove!

# ------------------------------------------------------------------------------
# processing steps of the study recordings that need information of each recording:
# - interpolation of bad and missing channels (`study_interpolate!()`)
# - ICA: decomposition of each recording, automatic and manual selection of the components,
#   removal of the selected components (`study_ica!()`, `study_ica()`, `study_ica_select!()`,
#   `study_ica_remove!()`; decompositions of EEGLAB: `study_import_ica!()`)
#
# per-recording lists are kept in String columns of the design table (e.g. "Fp1, T3" or
# "1, 4"), so that they can be edited directly and are saved with the study

# items of a list in a String column of the design ("" or a missing column: none)
function _study_list(study::NA.STUDY, col::Symbol, r::Int64)::Vector{String}
    hasproperty(study.design, col) || return String[]
    v = study.design[r, col]
    (ismissing(v) || isnothing(v)) && return String[]
    return Base.filter(!isempty, strip.(split(string(v), r"[,;\s]+")))
end

# a String column of the design (created with "" if it does not exist)
function _study_col!(study::NA.STUDY, col::Symbol)::Nothing
    n = DataFrames.nrow(study.design)
    if !hasproperty(study.design, col)
        study.design[!, col] = fill("", n)
    elseif !(eltype(study.design[!, col]) <: String)
        study.design[!, col] = [ismissing(v) ? "" : string(v) for v in study.design[!, col]]
    end
    return nothing
end

# component numbers of the design column `col`
function _study_ic_list(study::NA.STUDY, col::Symbol, r::Int64)::Vector{Int64}
    l = _study_list(study, col, r)
    idx = tryparse.(Int64, l)
    any(isnothing, idx) && throw(
        ArgumentError(
            "Column $col of recording $(study.design.file[r]) must contain component numbers, e.g. \"1, 4\".",
        ),
    )
    return Vector{Int64}(idx)
end

# row of the design of a subject (and session)
function _study_row(
    study::NA.STUDY,
    subject::String,
    session::Union{Nothing, String},
)::Int64
    rows = findall(
        r ->
            study.design.subject[r] == subject &&
            (isnothing(session) || string(study.design.session[r]) == session),
        1:DataFrames.nrow(study.design),
    )
    isempty(rows) && throw(
        ArgumentError(
            "No recording of subject $subject" *
            (isnothing(session) ? "" : ", session $session") * ".",
        ),
    )
    length(rows) == 1 || throw(
        ArgumentError(
            "Subject $subject has $(length(rows)) recordings: specify session.",
        ),
    )
    return rows[1]
end

# numbers of the EEG channels (get_channel(; type) returns their labels)
function _study_eeg(obj::NA.NEURO)::Vector{Int64}
    l = get_channel(obj; type = "eeg")
    return isempty(l) ? Int64[] : get_channel(obj; ch = l)
end

# ------------------------------------------------------------------------------
# interpolation of bad and missing channels

# reference EEG channels (labels and locations, in the reference order) for adding missing
# channels: `locs`, or the union of the EEG channels of the recordings (the order of the
# recording with the most EEG channels, then the other channels in the order they are found)
function _study_ref_locs(
    study::NA.STUDY,
    rows::Vector{Int64},
    locs::Union{Nothing, DataFrame},
)::DataFrame
    if !isnothing(locs)
        all(c -> hasproperty(locs, c), [:label, :loc_x, :loc_y, :loc_z]) ||
            throw(
                ArgumentError(
                    "locs must contain the columns label, loc_x, loc_y and loc_z.",
                ),
            )
        return locs
    end
    found = DataFrame[]
    for r in rows
        obj = _silent(() -> load_neuro(_study_path(study, study.design.file[r])))
        eeg = labels(obj)[_study_eeg(obj)]
        l = lowercase.(String.(obj.locs[!, :label]))
        idx = [findfirst(==(lowercase(c)), l) for c in eeg]
        push!(found, obj.locs[Vector{Int64}(Base.filter(!isnothing, idx)), :])
    end
    found = found[sortperm(DataFrames.nrow.(found); rev = true)]
    ref = copy(found[1])
    for d in found[2:end], j = 1:DataFrames.nrow(d)
        lowercase(d.label[j]) in lowercase.(ref.label) && continue
        all(c -> hasproperty(d, c), names(ref)) || throw(
            ArgumentError(
                "The channel locations of the recordings have different columns: use locs.",
            ),
        )
        push!(ref, d[j, names(ref)])
    end
    return ref
end

# median distance of the channel positions from the origin
_study_locs_r(d::DataFrame, idx::AbstractVector{Int64})::Float64 =
    median(sqrt.(d.loc_x[idx] .^ 2 .+ d.loc_y[idx] .^ 2 .+ d.loc_z[idx] .^ 2))

# add the EEG channels of `ref` that are missing in `obj` (zero signals, positions from `ref`
# scaled to the size of the positions of `obj`); returns their labels
function _study_add_missing!(obj::NA.NEURO, ref::DataFrame)::Vector{String}
    have = lowercase.(labels(obj))
    miss = String[String(l) for l in ref.label if !(lowercase(l) in have)]
    isempty(miss) && return miss
    eeg = _study_eeg(obj)
    isempty(eeg) && throw(ArgumentError("The recording has no EEG channels."))
    _has_locs(obj)

    # scale of the positions: the channels of obj and ref with positions in both
    lo = lowercase.(String.(obj.locs.label))
    lr = lowercase.(String.(ref.label))
    common = intersect(lo, lr)
    isempty(common) && throw(
        ArgumentError(
            "The recording has no channel positions in common with the reference.",
        ),
    )
    io = [findfirst(==(c), lo) for c in common]
    ir = [findfirst(==(c), lr) for c in common]
    s = _study_locs_r(obj.locs, io) / _study_locs_r(ref, ir)

    u = obj.header.recording[:unit][eeg[1]]
    n = length(miss)
    append_channel!(
        obj;
        data = zeros(n, epoch_len(obj), nepochs(obj)),
        label = miss,
        type = fill("eeg", n),
        unit = fill(u, n),
    )
    cols = names(obj.locs)
    all(c -> hasproperty(ref, c), cols) || throw(
        ArgumentError(
            "The reference locations must contain the columns $(join(cols, ", ")).",
        ),
    )
    for l in miss
        row = Dict{String, Any}(c => ref[findfirst(==(lowercase(l)), lr), c] for c in cols)
        for c in ("loc_x", "loc_y", "loc_z", "loc_radius_sph")
            haskey(row, c) && (row[c] *= s)
        end
        row["label"] = l
        push!(obj.locs, row)
    end
    return miss
end

"""
    study_interpolate!(study; <keyword arguments>)

Interpolate bad (and missing) EEG channels of the study recordings (spherical splines, see `sphinterpolate_channel()`); each file is loaded, processed and saved to `out_dir`, and the design table then points to the new files (as `study_apply!()`).

The channels to interpolate in each recording are:

- automatic:
    - `marked = true`: the channels marked as bad in the recording (e.g. by `channel_reject!()` or in the signal viewer)
    - `detect`: the channels detected as bad by `channel_reject()` with the methods `detect` (e.g. `[:flat, :p2p, :ransac]`; other keyword arguments are passed to `channel_reject()`)
- manual: the channels listed in the `bad_channels` column of the design table (labels separated by commas, e.g. `"Fp1, T3"`; the column may be added with `study.design.bad_channels = fill("", nrow(study.design))`)

With `add_missing = true`, the EEG channels missing in a recording (compared with the reference channels: `locs` or all EEG channels of the recordings) are added (with the positions of the reference, scaled to the positions of the recording) and interpolated, and the EEG channels are put in the reference order, so that all recordings have the same channels (as required by `study_measure!()`).

The interpolated channels are unmarked as bad.

# Arguments

- `study::NeuroAnalyzer.STUDY`: modified in-place
- `out_dir::String`: output folder (relative to the study folder or absolute)
- `marked::Bool=true`: interpolate the channels marked as bad in the recordings
- `detect::Union{Nothing, Symbol, Vector{Symbol}}=nothing`: methods of `channel_reject()` to detect bad channels; `nothing`: no detection
- `add_missing::Bool=false`: add and interpolate the missing EEG channels
- `locs::Union{Nothing, DataFrame}=nothing`: reference channels and their positions (e.g. from `import_locs()`) for `add_missing`; `nothing`: all EEG channels of the recordings
- `m::Int64=4`, `n::Int64=50`, `lambda::Real=1e-5`: parameters of the spherical splines (see `sphinterpolate_channel()`)
- `overwrite::Bool=false`: if `true`, overwrite existing output files
- `all::Bool=false`: if `true`, process also the recordings excluded from the analyses
- `kwargs`: keyword arguments of `channel_reject()` (`detect`)

# Returns

- `DataFrame`: one row per recording: `subject`, `session`, `file` (output), `interpolated` (labels), `added` (labels of the added missing channels), `ok` and `error`

# See also

`study_apply!()`, `sphinterpolate_channel()`

# Examples

```julia
study_interpolate!(study; out_dir = "interpolated", add_missing = true)
```
"""
function study_interpolate!(
    study::NA.STUDY;
    out_dir::String,
    marked::Bool = true,
    detect::Union{Nothing, Symbol, Vector{Symbol}} = nothing,
    add_missing::Bool = false,
    locs::Union{Nothing, DataFrame} = nothing,
    m::Int64 = 4,
    n::Int64 = 50,
    lambda::Real = 1e-5,
    overwrite::Bool = false,
    all::Bool = false,
    kwargs...,
)::DataFrame
    !isnothing(locs) && !add_missing &&
        throw(ArgumentError("locs is used only with add_missing = true."))
    rows = _study_rows(study, all)
    ref = add_missing ? _study_ref_locs(study, rows, locs) : nothing

    interpolated = Dict{Int64, String}()
    added = Dict{Int64, String}()
    function _int(obj::NA.NEURO, r::Int64)::Nothing
        eeg0 = labels(obj)[_study_eeg(obj)]
        isempty(eeg0) && throw(ArgumentError("The recording has no EEG channels."))
        miss = add_missing ? _study_add_missing!(obj, ref) : String[]

        lbl = labels(obj)
        bad = String[]
        marked && append!(
            bad,
            lbl[intersect(findall(obj.header.recording[:bad_channel]), _study_eeg(obj))],
        )
        if !isnothing(detect)
            mask = channel_reject(obj; ch = eeg0, method = detect, kwargs...)
            append!(bad, eeg0[mask])
        end
        for l in _study_list(study, :bad_channels, r)
            i = findfirst(==(lowercase(l)), lowercase.(lbl))
            isnothing(i) &&
                throw(ArgumentError("Channel $l (column bad_channels) not found."))
            push!(bad, lbl[i])
        end
        ch_int = unique([bad; miss])
        if !isempty(ch_int)
            # the channels to interpolate are not used for the spline
            obj.header.recording[:bad_channel][get_channel(obj; ch = ch_int)] .= true
            sphinterpolate_channel!(
                obj; ch = ch_int, m = m, n = n, lambda = lambda, reset_bads = true,
            )
        end
        add_missing && reorder_channels!(obj; order = String.(ref.label))
        interpolated[r] = join(unique(bad), ", ")
        added[r] = join(miss, ", ")
        return nothing
    end

    res = _study_apply!(
        study, _int;
        out_dir = out_dir, overwrite = overwrite, all = all,
        history = "study_interpolate!(study; out_dir = $(repr(out_dir)), marked = $marked, detect = $(repr(detect)), add_missing = $add_missing, all = $all)",
    )
    t = res.table
    DataFrames.insertcols!(
        t, :file,
        :interpolated => [get(interpolated, r, "") for r in res.rows],
        :added => [get(added, r, "") for r in res.rows];
        after = true,
    )
    return t
end

# ------------------------------------------------------------------------------
# ICA

const _STUDY_ICA_FORMAT = "NeuroAnalyzer study ICA"

# fingerprint of the signal of the decomposition: the decomposition is used only for the
# same signal
function _study_ica_fp(x::AbstractMatrix)::Vector{Float64}
    w = collect(1.0:size(x, 2))'
    return [size(x, 1), size(x, 2), sum(x), sum(abs2, x), sum(x .* w)]
end

function _study_ica_write(
    file::String;
    labels::Vector{String},
    ic_mw::Matrix{Float64},
    ic_uw::Matrix{Float64},
    ic_var::Vector{Float64},
    method::Symbol,
    fp::Vector{Float64},
)::Nothing
    mkpath(dirname(file))
    tmp = file * ".tmp"
    try
        HDF5.h5open(tmp, "w") do f
            HDF5.attributes(f)["format"] = _STUDY_ICA_FORMAT
            f["labels"] = labels
            f["ic_mw"] = ic_mw
            f["ic_uw"] = ic_uw
            f["ic_var"] = ic_var
            f["method"] = string(method)
            f["fingerprint"] = fp
            return nothing
        end
        mv(tmp, file; force = true)
    finally
        rm(tmp; force = true)
    end
    return nothing
end

function _study_ica_read(file::String)
    isfile(file) || throw(ArgumentError("ICA file $file not found (see study_ica!())."))
    return HDF5.h5open(file, "r") do f
        HDF5.read_attribute(f, "format") == _STUDY_ICA_FORMAT ||
            throw(ArgumentError("$file is not an ICA file of a study."))
        return (
            labels = Vector{String}(read(f["labels"])),
            ic_mw = Matrix{Float64}(read(f["ic_mw"])),
            ic_uw = Matrix{Float64}(read(f["ic_uw"])),
            ic_var = Vector{Float64}(read(f["ic_var"])),
            method = Symbol(read(f["method"])),
            fp = Vector{Float64}(read(f["fingerprint"])),
        )
    end
end

# the decomposition of the recording of row r and its components (calculated from the
# signal with the unmixing matrix; epoched recordings: the epochs are joined, the components
# are returned for each epoch)
function _study_ica_load(
    study::NA.STUDY,
    r::Int64,
    obj::NA.NEURO;
    check_signal::Bool = true,
)
    _study_list(study, :ica_file, r) |> isempty && throw(
        ArgumentError(
            "No ICA decomposition of recording $(study.design.file[r]) (see study_ica!()).",
        ),
    )
    d = _study_ica_read(_study_path(study, study.design.ica_file[r]))
    chi = get_channel(obj; ch = d.labels)
    length(chi) == length(d.labels) ||
        throw(
            ArgumentError(
                "Channels of the ICA decomposition not found in $(study.design.file[r]).",
            ),
        )
    x = _ica_signal(obj, chi)
    if check_signal
        isapprox(_study_ica_fp(x), d.fp; rtol = 1e-9) || throw(
            ArgumentError(
                "The signal of $(study.design.file[r]) has changed since the ICA decomposition: run study_ica!() again (or use check_signal = false for another version of the same recording, e.g. filtered differently).",
            ),
        )
    elseif nepochs(obj) == 1
        # an epoched version of the recording may have any number of samples
        size(x, 2) == Int(d.fp[2]) || throw(
            ArgumentError(
                "The number of samples of $(study.design.file[r]) ($(size(x, 2))) differs from that of the ICA decomposition ($(Int(d.fp[2]))).",
            ),
        )
    end
    ic = _ica_split(obj, d.ic_uw * (x .- mean(x; dims = 2)))
    return (; d..., ic)
end

"""
    study_ica!(study; <keyword arguments>)

Decompose the study recordings into independent components (see `ica_decompose()`) and find the components of eye and heart artifacts automatically (see `ica_find_artifacts()`). The recordings are not changed: the decomposition of each recording (mixing and unmixing matrices, variance explained, channels) is saved to a file in `out_dir` and its name is stored in the `ica_file` column of the design table. The components to remove are selected in the `ica_remove` column and removed by `study_ica_remove!()`.

Design columns (lists separated by commas, e.g. `"1, 4"`):

- `ica_file`: file of the decomposition
- `ica_auto`: components found automatically (`auto = true`)
- `ica_remove`: components to remove: set to `ica_auto` (or emptied, `auto = false`) by each new decomposition; edit it with `study_ica_select!()` or directly, after inspecting the components (`study_ica()`, `plot_ica()`, `plot_icatopo()`)

# Arguments

- `study::NeuroAnalyzer.STUDY`: modified in-place (design columns)
- `ch::Union{String, Vector{String}, Regex}="eeg"`: channel name(s) to decompose
- `out_dir::String="ica"`: folder of the decomposition files (relative to the study folder or absolute)
- `method::Symbol=:fastica`: ICA algorithm (`:fastica`, `:infomax`, `:amica`)
- `n::Union{Nothing, Int64}=nothing`: number of components; default: the rank of the signal (lower than the number of channels after interpolation of channels or average reference); must not exceed the rank
- `auto::Bool=true`: find the artifact components automatically
- `eog`, `ecg`, `z`, `r`: reference channels and thresholds of `ica_find_artifacts()`
- `exclude_bad_channels::Bool=true`: if `true`, channels marked as bad are not decomposed (interpolate them before, see `study_interpolate!()`)
- `overwrite::Bool=false`: if `true`, overwrite existing decomposition files
- `all::Bool=false`: if `true`, process also the recordings excluded from the analyses
- `kwargs`: other keyword arguments of `ica_decompose()`

# Returns

- `DataFrame`: one row per recording: `subject`, `session`, `file`, `ica_file`, `n` (number of components), `ica_auto`, `ok` and `error` (`auto_error`: why the automatic selection failed, e.g. no EOG/ECG channels)

# Notes

Decompose a high-pass filtered signal (e.g. 1 Hz), preferably continuous: the decomposition of the continuous recordings can also be applied to their epoched versions (`study_ica_remove!()` with `check_signal = false`). Epoched recordings are decomposed as well (all epochs together, see the notes of `ica_decompose()`).

See also `study_import_ica!()`: decompositions calculated in EEGLAB.

# See also

`study_ica()`, `study_ica_select!()`, `study_ica_remove!()`, `study_import_ica!()`

# Examples

```julia
study_ica!(study; ch = "eeg", eog = "EOG", out_dir = "ica")
# review the components of a subject
i = study_ica(study; subject = "01")
study_ica_select!(study; subject = "01", ic_idx = [1, 3])
study_ica_remove!(study; out_dir = "clean")
```
"""
function study_ica!(
    study::NA.STUDY;
    ch::Union{String, Vector{String}, Regex} = "eeg",
    out_dir::String = "ica",
    method::Symbol = :fastica,
    n::Union{Nothing, Int64} = nothing,
    auto::Bool = true,
    eog::Union{Nothing, String, Vector{String}, Regex} = nothing,
    ecg::Union{Nothing, String, Vector{String}, Regex} = nothing,
    z::Union{Nothing, Real} = 3.0,
    r::Union{Nothing, Real} = nothing,
    exclude_bad_channels::Bool = true,
    overwrite::Bool = false,
    all::Bool = false,
    kwargs...,
)::DataFrame
    rows = _study_rows(study, all)
    src, dst = _study_out_paths(study, rows, out_dir; suffix = "-ica")
    _study_check_out(dst, overwrite)
    foreach(c -> _study_col!(study, c), (:ica_file, :ica_auto, :ica_remove))

    nc = zeros(Int64, length(rows))
    ok = falses(length(rows))
    err = fill("", length(rows))
    aerr = fill("", length(rows))
    p = Progress(
        length(rows); dt = 1, barlen = 20, color = :white, enabled = _progress_bar(),
    )
    for (k, row) in enumerate(rows)
        try
            obj = _silent(() -> load_neuro(src[k]))
            chi = _get_ch(obj, ch, exclude_bad_channels)
            length(chi) >= 2 || throw(ArgumentError("At least 2 channels are needed."))
            lbl = labels(obj)[chi]
            x = _ica_signal(obj, chi)
            _ica_overlap(obj) && _warn(
                "$(study.design.file[row]): epochs overlap, their common samples are used several times.",
            )
            # number of components: at most the rank of the signal (interpolated channels
            # are linear combinations of the other channels)
            rk = LinearAlgebra.rank(x .- mean(x; dims = 2); rtol = 1e-7)
            nk = isnothing(n) ? rk : n
            nk <= rk || throw(
                ArgumentError("n ($nk) must be ≤ the rank of the signal ($rk)."),
            )
            d = _silent(
                () -> ica_decompose(
                    obj; ch = lbl, method = method, n = nk,
                    exclude_bad_channels = false, kwargs...,
                ),
            )
            # unmixing matrix: components = ic_uw × demeaned signal
            ic_uw = _ica_join(obj, d.ic) / (x .- mean(x; dims = 2))
            _study_ica_write(
                dst[k];
                labels = lbl, ic_mw = d.ic_mw, ic_uw = ic_uw, ic_var = d.ic_var,
                method = method, fp = _study_ica_fp(x),
            )
            study.design.ica_file[row] = _study_rel(study, dst[k])
            sel = Int64[]
            if auto
                try
                    sel = _silent(
                        () -> ica_find_artifacts(
                            obj;
                            ic = d.ic,
                            eog = eog,
                            ecg = ecg,
                            z = z,
                            r = r,
                        ),
                    ).ic_idx
                catch e
                    aerr[k] = sprint(showerror, e)
                end
            end
            study.design.ica_auto[row] = join(sel, ", ")
            study.design.ica_remove[row] = join(sel, ", ")
            nc[k] = size(d.ic, 1)
            ok[k] = true
        catch e
            err[k] = sprint(showerror, e)
        end
        next!(p)
    end
    finish!(p)

    nf = count(.!ok)
    nf > 0 && _warn(
        "$nf of $(length(rows)) recordings could not be decomposed (see the returned table).",
    )
    push!(
        study.history,
        "study_ica!(study; ch = $(repr(ch)), out_dir = $(repr(out_dir)), method = :$method, n = $(repr(n)), auto = $auto, all = $all)" *
        (nf > 0 ? " # $nf failed" : ""),
    )

    return DataFrame(
        :subject => study.design.subject[rows],
        :session => study.design.session[rows],
        :file => study.design.file[rows],
        :ica_file => study.design.ica_file[rows],
        :n => nc,
        :ica_auto => study.design.ica_auto[rows],
        :ok => ok,
        :error => err,
        :auto_error => aerr,
    )
end

"""
    study_import_ica!(study; <keyword arguments>)

Import the ICA decompositions stored in the EEGLAB datasets (`.set`) of the study recordings (see `import_set_ica()`), e.g. when the components were calculated and marked for removal in EEGLAB. The recordings are not changed: each decomposition is saved to a file in `out_dir`, as by `study_ica!()`, and the components are then inspected (`study_ica()`), selected (`study_ica_select!()`) and removed (`study_ica_remove!()`) in the same way.

Design columns:

- `ica_file`: file of the decomposition
- `ica_auto`: emptied (no components are searched for)
- `ica_remove`: the components marked for rejection in EEGLAB (`EEG.reject.gcompreject`)

The component numbers are the same as in EEGLAB. The recordings may be continuous or epoched, and may have been processed after the import from the `.set` file (e.g. filtered), but must have the reference of the dataset and the channels of the decomposition.

# Arguments

- `study::NeuroAnalyzer.STUDY`: modified in-place (design columns)
- `set_files::Union{Nothing, Vector{String}}=nothing`: `.set` files, one per row of the design table (relative to the study folder or absolute); `nothing`: the files the recordings were imported from (their names are kept in `obj.epochs.source`) are searched for in `set_dir`
- `set_dir::Union{Nothing, String}=nothing`: folder with the `.set` files, searched with its subfolders; `nothing`: the study folder, or the dataset folder for a study in the `derivatives` folder of a BIDS dataset (see `study_bids()`). If several files of the same name are found, the recording is not processed: use a more specific `set_dir`, or `set_files`
- `out_dir::String="ica"`: folder of the decomposition files (relative to the study folder or absolute)
- `overwrite::Bool=false`: if `true`, overwrite existing decomposition files
- `all::Bool=false`: if `true`, process also the recordings excluded from the analyses

# Returns

- `DataFrame`: one row per recording: `subject`, `session`, `file`, `set_file`, `ica_file`, `n` (number of components), `ica_remove`, `ok` and `error`

# Notes

As in `study_ica!()`, the components are calculated from the signal minus the channel means, so they differ from those of `import_set_ica()` by a constant; the removal of components does not change the channel means.

# See also

`study_ica!()`, `study_ica()`, `study_ica_select!()`, `study_ica_remove!()`

# Examples

```julia
# datasets processed in EEGLAB (ICA), imported from a BIDS dataset
study = study_bids("dataset"; task = "oddball")
study_import_ica!(study)
study_ica_remove!(study; out_dir = "clean")
```
"""
function study_import_ica!(
    study::NA.STUDY;
    set_files::Union{Nothing, Vector{String}} = nothing,
    set_dir::Union{Nothing, String} = nothing,
    out_dir::String = "ica",
    overwrite::Bool = false,
    all::Bool = false,
)::DataFrame
    isnothing(set_files) || length(set_files) == DataFrames.nrow(study.design) ||
        throw(
            ArgumentError(
                "set_files has $(length(set_files)) files, the design table has $(DataFrames.nrow(study.design)) rows.",
            ),
        )
    isnothing(set_files) || isnothing(set_dir) ||
        throw(ArgumentError("Only one of set_files and set_dir can be used."))
    rows = _study_rows(study, all)
    src, dst = _study_out_paths(study, rows, out_dir; suffix = "-ica")
    _study_check_out(dst, overwrite)
    found =
        isnothing(set_files) ? _study_set_files(study, set_dir) :
        Dict{String, Vector{String}}()
    foreach(c -> _study_col!(study, c), (:ica_file, :ica_auto, :ica_remove))

    nc = zeros(Int64, length(rows))
    ok = falses(length(rows))
    err = fill("", length(rows))
    set = fill("", length(rows))
    p = Progress(
        length(rows); dt = 1, barlen = 20, color = :white, enabled = _progress_bar(),
    )
    for (k, row) in enumerate(rows)
        try
            obj = _silent(() -> load_neuro(src[k]))
            set[k] = if isnothing(set_files)
                _study_set_file(obj, found)
            else
                _study_path(study, set_files[row])
            end
            isfile(set[k]) || throw(ArgumentError("File $(set[k]) not found."))
            d = _silent(() -> import_set_ica(obj; file_name = set[k]))
            _study_ica_write(
                dst[k];
                labels = d.ch, ic_mw = d.ic_mw, ic_uw = d.ic_uw, ic_var = d.ic_var,
                method = :eeglab,
                fp = _study_ica_fp(_ica_signal(obj, get_channel(obj; ch = d.ch))),
            )
            study.design.ica_file[row] = _study_rel(study, dst[k])
            study.design.ica_auto[row] = ""
            study.design.ica_remove[row] = join(d.reject, ", ")
            nc[k] = size(d.ic_mw, 2)
            ok[k] = true
        catch e
            err[k] = sprint(showerror, e)
        end
        next!(p)
    end
    finish!(p)

    nf = count(.!ok)
    nf > 0 && _warn(
        "$nf of $(length(rows)) decompositions could not be imported (see the returned table).",
    )
    push!(
        study.history,
        "study_import_ica!(study; set_files = $(repr(set_files)), set_dir = $(repr(set_dir)), out_dir = $(repr(out_dir)), all = $all)" *
        (nf > 0 ? " # $nf failed" : ""),
    )

    return DataFrame(
        :subject => study.design.subject[rows],
        :session => study.design.session[rows],
        :file => study.design.file[rows],
        :set_file => set,
        :ica_file => study.design.ica_file[rows],
        :n => nc,
        :ica_remove => study.design.ica_remove[rows],
        :ok => ok,
        :error => err,
    )
end

# paths of the `.set` files in the folder `dir` and its subfolders, by file name; `nothing`: the
# study folder or, for a study in the `derivatives` folder of a BIDS dataset, the dataset folder
function _study_set_files(
    study::NA.STUDY,
    dir::Union{Nothing, String},
)::Dict{String, Vector{String}}
    if isnothing(dir)
        d = splitpath(abspath(study.root))
        i = findlast(==("derivatives"), d)
        dir = isnothing(i) || i == 1 ? study.root : joinpath(d[1:(i - 1)]...)
    else
        dir = _study_path(study, dir)
        isdir(dir) || throw(ArgumentError("Folder $dir not found."))
    end
    found = Dict{String, Vector{String}}()
    for (path, _, files) in walkdir(dir; onerror = _ -> nothing), f in files
        lowercase(splitext(f)[2]) == ".set" &&
            push!(get!(found, f, String[]), abspath(joinpath(path, f)))
    end
    return found
end

# the EEGLAB dataset the recording `obj` was imported from, among the files `found`
function _study_set_file(
    obj::NA.NEURO,
    found::Dict{String, Vector{String}},
)::String
    f = unique(_epochs_table(obj).source)
    length(f) == 1 && lowercase(splitext(f[1])[2]) == ".set" || throw(
        ArgumentError(
            "The recording was not imported from a .set file (source: $(isempty(join(f)) ? "unknown" : join(f, ", "))); use set_files.",
        ),
    )
    x = get(found, f[1], String[])
    isempty(x) &&
        throw(ArgumentError("The dataset $(f[1]) was not found; use set_dir or set_files."))
    length(x) == 1 || throw(
        ArgumentError(
            "Several datasets $(f[1]) were found ($(join(x, ", "))); use set_dir or set_files.",
        ),
    )
    return x[1]
end

"""
    study_ica(study; <keyword arguments>)

Load a recording of the study with its ICA decomposition (see `study_ica!()` and `study_import_ica!()`), e.g. to inspect the components with `plot_ica()` and `plot_icatopo()` before selecting them with `study_ica_select!()`.

# Arguments

- `study::NeuroAnalyzer.STUDY`
- `subject::String`: subject
- `session::Union{Nothing, String}=nothing`: session; required if the subject has several recordings

# Returns

Named tuple:

- `obj::NeuroAnalyzer.NEURO`: the recording
- `ch::Vector{String}`: decomposed channels
- `ic::Union{Matrix{Float64}, Array{Float64, 3}}`: independent components, shape (n, samples); epoched recordings: (n, samples, epochs)
- `ic_mw::Matrix{Float64}`: mixing matrix, shape (channels, n)
- `ic_var::Vector{Float64}`: variance explained by each component
- `auto::Vector{Int64}`: components found automatically
- `remove::Vector{Int64}`: components selected for removal

# See also

`study_ica!()`, `study_ica_select!()`, `study_ica_remove!()`, `study_import_ica!()`
"""
function study_ica(
    study::NA.STUDY;
    subject::String,
    session::Union{Nothing, String} = nothing,
)::@NamedTuple{
    obj::NA.NEURO,
    ch::Vector{String},
    ic::Union{Matrix{Float64}, Array{Float64, 3}},
    ic_mw::Matrix{Float64},
    ic_var::Vector{Float64},
    auto::Vector{Int64},
    remove::Vector{Int64},
}
    row = _study_row(study, subject, session)
    obj = _silent(() -> load_neuro(_study_path(study, study.design.file[row])))
    d = _study_ica_load(study, row, obj)
    return (
        obj = obj,
        ch = d.labels,
        ic = d.ic,
        ic_mw = d.ic_mw,
        ic_var = d.ic_var,
        auto = _study_ic_list(study, :ica_auto, row),
        remove = _study_ic_list(study, :ica_remove, row),
    )
end

"""
    study_ica_select!(study; <keyword arguments>)

Select the independent components to remove from a recording of the study (the `ica_remove` column of the design table, see `study_ica!()`), replacing the previous selection (e.g. the components found automatically).

# Arguments

- `study::NeuroAnalyzer.STUDY`: modified in-place
- `subject::String`: subject
- `session::Union{Nothing, String}=nothing`: session; required if the subject has several recordings
- `ic_idx::Union{Int64, Vector{Int64}}`: components to remove (`Int64[]`: none)

# Returns

- `Nothing`

# See also

`study_ica!()`, `study_ica()`, `study_ica_remove!()`, `study_import_ica!()`
"""
function study_ica_select!(
    study::NA.STUDY;
    subject::String,
    session::Union{Nothing, String} = nothing,
    ic_idx::Union{Int64, Vector{Int64}},
)::Nothing
    row = _study_row(study, subject, session)
    isempty(_study_list(study, :ica_file, row)) &&
        throw(ArgumentError("No ICA decomposition of subject $subject (see study_ica!())."))
    nc = size(_study_ica_read(_study_path(study, study.design.ica_file[row])).ic_mw, 2)
    idx = sort(unique(_n2v(ic_idx)))
    all(i -> 1 <= i <= nc, idx) || throw(ArgumentError("ic_idx must be in [1, $nc]."))
    _study_col!(study, :ica_remove)
    study.design.ica_remove[row] = join(idx, ", ")
    push!(
        study.history,
        "study_ica_select!(study; subject = $(repr(subject))" *
        (isnothing(session) ? "" : ", session = $(repr(session))") * ", ic_idx = $idx)",
    )
    return nothing
end

"""
    study_ica_remove!(study; <keyword arguments>)

Remove the selected independent components (the `ica_remove` column of the design table, see `study_ica!()` and `study_ica_select!()`) from the study recordings, with the stored decompositions; each file is loaded, processed and saved to `out_dir`, and the design table then points to the new files (as `study_apply!()`). Recordings without selected components are saved unchanged.

# Arguments

- `study::NeuroAnalyzer.STUDY`: modified in-place
- `out_dir::String`: output folder (relative to the study folder or absolute)
- `check_signal::Bool=true`: if `true`, the signal must be the one that was decomposed; if `false`, the components are calculated (with the unmixing matrix) from the current signal, which must have the same channels and (continuous recordings) number of samples, e.g. the decomposition of a 1 Hz high-pass filtered copy is applied to the recording filtered at 0.1 Hz or to its epochs
- `overwrite::Bool=false`: if `true`, overwrite existing output files
- `all::Bool=false`: if `true`, process also the recordings excluded from the analyses

# Returns

- `DataFrame`: one row per recording: `subject`, `session`, `file` (output), `removed` (components), `ok` and `error`

# See also

`study_ica!()`, `study_ica()`, `study_ica_select!()`, `study_import_ica!()`
"""
function study_ica_remove!(
    study::NA.STUDY;
    out_dir::String,
    check_signal::Bool = true,
    overwrite::Bool = false,
    all::Bool = false,
)::DataFrame
    hasproperty(study.design, :ica_file) ||
        throw(ArgumentError("No ICA decompositions (see study_ica!())."))
    removed = Dict{Int64, String}()
    function _rm(obj::NA.NEURO, r::Int64)::Nothing
        idx = _study_ic_list(study, :ica_remove, r)
        if !isempty(idx)
            d = _study_ica_load(study, r, obj; check_signal = check_signal)
            nc = size(d.ic_mw, 2)
            Base.all(i -> 1 <= i <= nc, idx) ||
                throw(ArgumentError("Components in ica_remove must be in [1, $nc]."))
            ica_remove!(
                obj; ch = d.labels, ic = d.ic, ic_mw = d.ic_mw, ic_idx = idx,
                exclude_bad_channels = false,
            )
        end
        removed[r] = join(idx, ", ")
        return nothing
    end
    res = _study_apply!(
        study, _rm;
        out_dir = out_dir, overwrite = overwrite, all = all,
        history = "study_ica_remove!(study; out_dir = $(repr(out_dir)), check_signal = $check_signal, all = $all)",
    )
    t = res.table
    DataFrames.insertcols!(
        t,
        :file,
        :removed => [get(removed, r, "") for r in res.rows];
        after = true,
    )
    return t
end
