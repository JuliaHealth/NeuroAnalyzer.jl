export import_nifti

"""
    import_nifti(file_name; <keyword arguments>)

Load a NIfTI-1 or NIfTI-2 file (`.nii` or gzip-compressed `.nii.gz`) and return a `NeuroAnalyzer.MRI` object.

Voxel data are kept in the orientation of the file (not resampled) and scaled with the slope and intercept of the header (`scl_slope`, `scl_inter`). The affine (0-based voxel indices → mm) is taken, as in the NIfTI standard, from the sform (if `sform_code` > 0), otherwise from the qform (if `qform_code` > 0), otherwise from the voxel size alone (`pixdim`, origin at the first voxel). Coordinates in m or µm (`xyzt_units`) are converted to mm. The coordinate frame is `:ras` for scanner coordinates (code 1), `:mni` for MNI-152 coordinates (code 4) and `:unknown` otherwise (aligned, Talairach and other template spaces). Dimensions 5–7 (e.g. vector or tensor components) are stacked with the volumes (dimension 4).

# Arguments

- `file_name::String`: name of the file to load (`.nii` or `.nii.gz`)
- `frame::Union{Nothing, Symbol}=nothing`: coordinate frame of the volume: `:ras`, `:tkr`, `:mni`, `:head` or `:unknown`; `nothing`: from the sform/qform code of the file

# Returns

- `NeuroAnalyzer.MRI`

# See also

`export_nifti()`, `import_mgh()`, `import_dicom()`, `plot_slices()`
"""
function import_nifti(
    file_name::String;
    frame::Union{Nothing, Symbol} = nothing,
)::NA.MRI
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    fl = lowercase(file_name)
    endswith(fl, ".nii") || endswith(fl, ".nii.gz") ||
        throw(ArgumentError("$file_name is not a NIfTI file (.nii or .nii.gz)."))
    isnothing(frame) || frame in _MRI_FRAMES ||
        throw(ArgumentError("frame must be one of $(_MRI_FRAMES)."))

    vol = try
        NIfTI.niread(file_name)
    catch err
        throw(
            ArgumentError(
                "$file_name cannot be read as a NIfTI file: $(sprint(showerror, err)).",
            ),
        )
    end
    hdr = vol.header
    raw = vol.raw
    nifti2 = hdr isa NIfTI.NIfTI2Header
    # single-file NIfTI ("n+1" / "n+2"); a .hdr/.img pair has its data in another file
    magic = String(UInt8[c for c in hdr.magic[1:3]])
    magic in ("n+1", "n+2") ||
        throw(ArgumentError("$file_name is not a single-file NIfTI (magic: \"$magic\")."))
    eltype(raw) <: Real && !(eltype(raw) <: Bool) ||
        throw(ArgumentError("NIfTI data type $(eltype(raw)) is not supported."))
    isempty(raw) && throw(ArgumentError("$file_name contains no voxels."))

    # spatial and temporal units → mm and s (unknown spatial unit: mm)
    su = Int(hdr.xyzt_units) & 0x07
    sscale = su == 1 ? 1000.0 : su == 3 ? 0.001 : 1.0
    tu = Int(hdr.xyzt_units) & 0x38
    tscale = tu == 8 ? 1.0 : tu == 16 ? 0.001 : tu == 24 ? 1e-6 : nothing

    # affine: sform, qform or voxel size
    sform = hdr.sform_code > 0 ? _nifti_sform(hdr, sscale) : nothing
    qform = hdr.qform_code > 0 ? _nifti_qform(hdr, sscale) : nothing
    if !isnothing(sform) && _nifti_invertible(sform)
        affine, code, source = sform, Int(hdr.sform_code), :sform
    elseif !isnothing(qform) && _nifti_invertible(qform)
        affine, code, source = qform, Int(hdr.qform_code), :qform
    else
        vs = [Float64(hdr.pixdim[i]) for i = 2:4]
        vs = [isfinite(v) && v != 0 ? abs(v) * sscale : 1.0 for v in vs]
        affine = Matrix{Float64}(LinearAlgebra.Diagonal([vs; 1.0]))
        code, source = 0, :pixdim
    end
    if isnothing(frame)
        frame = code == 1 ? :ras : code == 4 ? :mni : :unknown
    end

    # voxels: x × y × z × volumes (dimensions 5–7 stacked with the volumes)
    sz = size(raw)
    sz3 = ntuple(i -> i <= length(sz) ? sz[i] : 1, 3)
    nv = length(raw) ÷ prod(sz3)
    raw = reshape(raw, sz3..., nv)

    # scaling: ignored if the slope is 0 or not finite (as in nibabel)
    slope = Float64(hdr.scl_slope)
    inter = Float64(hdr.scl_inter)
    scaled = isfinite(slope) && slope != 0
    scaled || (slope = 1.0)
    isfinite(inter) && scaled || (inter = 0.0)
    data = Array{Float32, 4}(undef, size(raw))
    if slope == 1 && inter == 0
        data .= raw
    else
        data .= Float32.(raw .* slope .+ inter)
    end

    # repetition time (s), 4D data only
    tr =
        length(sz) >= 4 && !isnothing(tscale) && hdr.pixdim[5] > 0 ?
        Float64(hdr.pixdim[5]) * tscale : nothing

    _info(
        "Imported: $(join(sz3, " × ")) voxels, $nv volume$(nv == 1 ? "" : "s") " *
        "($(nifti2 ? "NIfTI-2" : "NIfTI-1"), $(eltype(raw)), affine from $source)",
    )
    length(sz) > 4 &&
        _info("Dimensions $(join(sz, " × ")) reshaped to $(join(size(data), " × "))")

    header = Dict{Symbol, Any}(
        :file_name => file_name,
        :file_type => nifti2 ? "NIfTI-2" : "NIfTI-1",
        :data_type => string(eltype(raw)),
        :dim => collect(Int64, sz),
        :description => _nifti_string(hdr.descrip),
        :intent_code => Int(hdr.intent_code),
        :intent_name => _nifti_string(hdr.intent_name),
        :affine_source => source,
        :sform_code => Int(hdr.sform_code),
        :sform => sform,
        :qform_code => Int(hdr.qform_code),
        :qform => qform,
        :scl_slope => slope,
        :scl_inter => inter,
        :cal_min => Float64(hdr.cal_min),
        :cal_max => Float64(hdr.cal_max),
        :tr => tr,
        :extensions => length(vol.extensions),
    )
    return NA.MRI(data, affine, frame, header, String[])
end

# string from a NUL-padded header field
_nifti_string(t::NTuple{N, UInt8}) where {N} =
    strip(String(UInt8[c for c in t if c != 0x00]))

_nifti_invertible(a::Matrix{Float64})::Bool =
    all(isfinite, a) && abs(LinearAlgebra.det(a[1:3, 1:3])) > 0

# sform (srow_x, srow_y, srow_z) in mm
function _nifti_sform(hdr, sscale::Float64)::Matrix{Float64}
    a = Matrix{Float64}(LinearAlgebra.I, 4, 4)
    for (r, row) in enumerate((hdr.srow_x, hdr.srow_y, hdr.srow_z))
        a[r, :] .= Float64.(row) .* sscale
    end
    return a
end

# qform (quaternion, offsets and voxel size; NIfTI method 2) in mm
function _nifti_qform(hdr, sscale::Float64)::Matrix{Float64}
    b, c, d = Float64(hdr.quatern_b), Float64(hdr.quatern_c), Float64(hdr.quatern_d)
    a2 = 1 - (b^2 + c^2 + d^2)
    if a2 < 1e-7
        # 180° rotation: normalize (b, c, d)
        n = sqrt(b^2 + c^2 + d^2)
        b, c, d = b / n, c / n, d / n
        a = 0.0
    else
        a = sqrt(a2)
    end
    r = [
        a^2+b^2-c^2-d^2 2(b * c - a * d) 2(b * d + a * c)
        2(b * c + a * d) a^2+c^2-b^2-d^2 2(c * d - a * b)
        2(b * d - a * c) 2(c * d + a * b) a^2+d^2-b^2-c^2
    ]
    qfac = hdr.pixdim[1] < 0 ? -1.0 : 1.0
    vs = [Float64(hdr.pixdim[i]) for i = 2:4]
    vs = [isfinite(v) && v != 0 ? abs(v) : 1.0 for v in vs]
    vs[3] *= qfac
    aff = Matrix{Float64}(LinearAlgebra.I, 4, 4)
    aff[1:3, 1:3] .= r .* vs' .* sscale
    aff[1:3, 4] .=
        [Float64(hdr.qoffset_x), Float64(hdr.qoffset_y), Float64(hdr.qoffset_z)] .* sscale
    return aff
end
