export export_dip
export export_nifti
export export_surf

"""
    export_dip(file_name, dip; <keyword arguments>)

Save a dipole fitted in the head frame (`dipole_fit()` with a BEM head model) as a text dipole file of MNE-Python/xfit (`.dip`, `mne.read_dipole()`): one line per time point with the time, position (mm), amplitude and moment (nAm) and the goodness of fit (%). A fixed dipole is saved with its position at every time point.

# Arguments

- `file_name::String`: name of the file to save (`.dip`)
- `dip::NeuroAnalyzer.DIPOLE`: dipole in the head frame
- `times::Union{Nothing, AbstractVector{<:Real}}=nothing`: time points (s); `nothing`: `dip.header[:times]` if present, otherwise 0, 1, 2, … ms
- `overwrite::Bool=false`: overwrite an existing file

# Returns

- `Nothing`

# See also

`dipole_fit()`, `import_bsa()`
"""
function export_dip(
    file_name::String,
    dip::NA.DIPOLE;
    times::Union{Nothing, AbstractVector{<:Real}} = nothing,
    overwrite::Bool = false,
)::Nothing
    _check_export(file_name, overwrite, (".dip",))
    dip.frame === :head || throw(
        ArgumentError(
            "Only dipoles in the head frame (dipole_fit() with a BEM model) can be saved.",
        ),
    )
    nt = size(dip.q, 2)
    isnothing(times) && (times = get(dip.header, :times, (0:(nt - 1)) ./ 1000))
    length(times) == nt || throw(ArgumentError("times must have $nt values."))
    gof = length(dip.gof) == nt ? dip.gof : fill(isempty(dip.gof) ? 0.0 : dip.gof[1], nt)
    open(file_name, "w") do io
        println(io, "# CoordinateSystem \"Head\"")
        println(
            io,
            "#   begin     end   X (mm)   Y (mm)   Z (mm)   Q(nAm)  Qx(nAm)  Qy(nAm)  Qz(nAm)    g/%",
        )
        for t = 1:nt
            p = dip.pos[size(dip.pos, 1) == 1 ? 1 : t, :]
            q = dip.q[:, t]
            ms = 1000 * times[t]
            println(
                io,
                join(
                    [
                        lpad(string(round(ms; digits = 1)), 9),
                        lpad(string(round(ms; digits = 1)), 7),
                        [lpad(string(round(x; digits = 2)), 8) for x in p]...,
                        lpad(string(round(LinearAlgebra.norm(q); digits = 3)), 8),
                        [lpad(string(round(x; digits = 3)), 8) for x in q]...,
                        lpad(string(round(100 * gof[t]; digits = 2)), 6),
                    ], " "),
            )
        end
    end
    _info("Saved: dipole ($nt time points) to $file_name")
    return nothing
end

"""
    export_nifti(file_name, mri; <keyword arguments>)

Save an MRI volume as a NIfTI-1 file (`.nii`, gzip-compressed `.nii.gz`); the affine (0-based voxel indices → mm) is stored as the sform (code: 1 scanner RAS `:ras`, 4 MNI `:mni`, 2 aligned for other frames) and the voxel size in `pixdim`. Data are stored as 32-bit floats.

# Arguments

- `file_name::String`: name of the file to save (`.nii` or `.nii.gz`)
- `mri::NeuroAnalyzer.MRI`
- `overwrite::Bool=false`: overwrite an existing file

# Returns

- `Nothing`

# See also

`import_nifti()`, `import_mgh()`
"""
function export_nifti(file_name::String, mri::NA.MRI; overwrite::Bool = false)::Nothing
    _check_export(file_name, overwrite, (".nii", ".nii.gz"))
    data = size(mri.data, 4) == 1 ? mri.data[:, :, :, 1] : mri.data
    vol = NIfTI.NIVolume(
        data;
        voxel_size = Tuple(Float32.(voxel_size(mri))),
        orientation = Float32.(mri.affine[1:3, :]),
        xyzt_units = Int32(2),
    )
    code = mri.frame === :ras ? 1 : mri.frame === :mni ? 4 : 2
    vol.header.sform_code = Int16(code)
    vol.header.qform_code = Int16(0)
    NIfTI.niwrite(file_name, vol)
    _info("Saved: MRI ($(join(size(mri.data), " × "))) to $file_name")
    return nothing
end

"""
    export_surf(file_name, srf; <keyword arguments>)

Save a triangulated surface as a FreeSurfer triangle surface (e.g. `lh.white`, `outer_skin.surf`; read by FreeSurfer, nibabel, MNE-Python and `import_surf()`). Surfaces in scanner RAS (`:ras`) are flagged with `useRealRAS`; other surfaces are stored as surface RAS (tkr) coordinates. Per-vertex values are not saved.

# Arguments

- `file_name::String`: name of the file to save
- `srf::NeuroAnalyzer.SURFACE`
- `overwrite::Bool=false`: overwrite an existing file

# Returns

- `Nothing`

# See also

`import_surf()`, `import_stl()`
"""
function export_surf(file_name::String, srf::NA.SURFACE; overwrite::Bool = false)::Nothing
    !overwrite && isfile(file_name) &&
        throw(
            ArgumentError(
                "File $file_name cannot be saved, to overwrite use overwrite=true.",
            ),
        )
    open(file_name, "w") do io
        write(io, UInt8[0xff, 0xff, 0xfe])
        write(io, "created by NeuroAnalyzer\n\n")
        write(io, hton(Int32(size(srf.vertices, 1))), hton(Int32(size(srf.faces, 1))))
        for r in eachrow(srf.vertices), x in r
            write(io, hton(Float32(x)))
        end
        for r in eachrow(srf.faces), x in r
            write(io, hton(Int32(x - 1)))
        end
        return srf.frame === :ras &&
               write(io, hton(Int32(_FS_TAG_OLD_USEREALRAS)), hton(Int32(1)))
    end
    _info(
        "Saved: surface ($(size(srf.vertices, 1)) vertices, $(size(srf.faces, 1)) triangles) to $file_name",
    )
    return nothing
end
