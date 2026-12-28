export import_trans

# FIFF coordinate frames of transforms: MEG device, head, MRI (surface RAS)
const _FIFF_TRANS_FRAMES = Dict(1 => :device, 4 => :head, 5 => :tkr)

"""
    import_trans(file_name; <keyword arguments>)

Load a coordinate transform of MNE-Python (`*-trans.fif`, e.g. made by `mne coreg`; or a FIFF file with transforms, e.g. `all-trans.fif`) and return it as a 4×4 affine matrix (mm → mm) from frame `from` to frame `to`. The transform stored in the file is inverted if needed (`-trans.fif` files store the head → MRI transform).

Frames:

- `:head`: head frame of the digitized landmarks (Neuromag/MNE-Python; EEG electrodes and MEG sensors after `locs_head_frame()`)
- `:tkr`: MRI surface RAS of FreeSurfer (`import_surf(file_name; tkr = true)`, `import_mgh(file_name; tkr = true)`, `import_bem()`)
- `:device`: MEG device frame

The matrix is used with `surface_transform()`, `landmarks_transform()` and `locs_transform()`, e.g. `surface_transform(srf, import_trans(file_name; from = :tkr, to = :head))` moves a surface of the MRI to the head frame of the EEG/MEG sensors.

# Arguments

- `file_name::String`: name of the file to load (`.fif`, `.fif.gz`)
- `from::Symbol=:head`: frame of the coordinates to transform (`:head`, `:tkr`, `:device`)
- `to::Symbol=:tkr`: frame of the transformed coordinates (`:head`, `:tkr`, `:device`)

# Returns

- `Matrix{Float64}`: 4×4 affine transform (mm → mm): `[x_to, y_to, z_to, 1] = T * [x_from, y_from, z_from, 1]`

# See also

`export_trans()`, `coregister()`, `head_frame()`
"""
function import_trans(
    file_name::String;
    from::Symbol = :head,
    to::Symbol = :tkr,
)::Matrix{Float64}
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    _is_fiff_name(file_name) ||
        throw(ArgumentError("$file_name is not a FIFF file (.fif, .fif.gz)."))
    frames = collect(values(_FIFF_TRANS_FRAMES))
    from in frames || throw(ArgumentError("from must be one of $(Tuple(frames))."))
    to in frames || throw(ArgumentError("to must be one of $(Tuple(frames))."))
    from === to && throw(ArgumentError("from and to must be different frames."))

    _, _, _, fo = _fiff_read_tags(file_name; skip = ["data_buffer"])
    trans = filter(t -> t isa Tuple && length(t) == 6, _fiff_getall(fo, "coord_trans"))
    isempty(trans) && throw(ArgumentError("$file_name contains no coordinate transforms."))

    # stored transforms: frame → frame, m → mm
    stored = Tuple{Symbol, Symbol, Matrix{Float64}}[]
    for (f, t, rot, move, _, _) in trans
        haskey(_FIFF_TRANS_FRAMES, f) && haskey(_FIFF_TRANS_FRAMES, t) || continue
        push!(
            stored,
            (_FIFF_TRANS_FRAMES[f], _FIFF_TRANS_FRAMES[t], [rot 1000 .* move; 0 0 0 1]),
        )
    end
    for (f, t, T) in stored
        f === from && t === to && return T
    end
    for (f, t, T) in stored
        f === to && t === from && return inv(T)
    end
    avail = join(["$(f) → $(t)" for (f, t, _) in stored], ", ")
    return throw(
        ArgumentError("$file_name has no $from → $to transform (available: $avail)."),
    )
end
