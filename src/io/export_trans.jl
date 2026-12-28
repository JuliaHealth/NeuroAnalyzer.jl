export export_trans

"""
    export_trans(file_name, T; <keyword arguments>)

Save a coordinate transform (4×4 matrix, mm), e.g. the head → MRI transform of `coregister()`, as a FIFF file of MNE-Python (`*-trans.fif`, read by `mne.read_trans()`, `make_forward_solution()` and `import_trans()`). The translation is stored in m; the inverse transform is stored as well (FIFF `coord_trans_t`).

# Arguments

- `file_name::String`: name of the file to save (`*-trans.fif`)
- `T::AbstractMatrix{<:Real}`: 4×4 affine transform (mm → mm, positive determinant)
- `from::Symbol=:head`: frame of the coordinates transformed by `T` (`:head`, `:tkr`, `:device`)
- `to::Symbol=:tkr`: frame of the transformed coordinates (`:head`, `:tkr`, `:device`)
- `overwrite::Bool=false`: overwrite an existing file

# Returns

- `Nothing`

# See also

`export_bem()`, `export_fwd()`, `export_inv()`, `export_src()`, `export_stc()`, `export_cov()`, `import_trans()`
"""
function export_trans(
    file_name::String,
    T::AbstractMatrix{<:Real};
    from::Symbol = :head,
    to::Symbol = :tkr,
    overwrite::Bool = false,
)::Nothing
    # validate
    _check_transform(T)
    codes = Dict(v => k for (k, v) in _FIFF_TRANS_FRAMES)
    haskey(codes, from) ||
        throw(ArgumentError("from must be one of $(Tuple(keys(codes)))."))
    haskey(codes, to) || throw(ArgumentError("to must be one of $(Tuple(keys(codes)))."))
    from === to && throw(ArgumentError("from and to must be different frames."))
    lowercase(splitext(file_name)[2]) in (".fif", ".fiff") ||
        throw(ArgumentError("file_name must have the .fif extension."))
    !overwrite && isfile(file_name) &&
        throw(
            ArgumentError(
                "File $file_name cannot be saved, to overwrite use overwrite=true.",
            ),
        )

    # mm → m
    Tm = Matrix{Float64}(T)
    Tm[1:3, 4] ./= 1000
    machid = (rand(Int32), rand(Int32))
    t_id = (Int32(round(Int64, datetime2unix(Dates.now(Dates.UTC)))), Int32(0))
    open(file_name, "w") do io
        _fiff_start_file(io, machid, t_id)
        _fiff_write_coord_trans(io, codes[from], codes[to], Tm)
        return _fiff_end_file(io)
    end
    _info("Saved: $from → $to transform to $file_name")
    return nothing
end
