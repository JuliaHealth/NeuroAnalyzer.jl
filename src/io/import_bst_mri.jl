export import_bst_mri

"""
    import_bst_mri(file_name)

Load a Brainstorm MRI volume (`subjectimage_*.mat`, e.g. `subjectimage_T1.mat` of a subject or of the ICBM152 template) and return a `NeuroAnalyzer.MRI` object.

Brainstorm stores the voxels (`Cube`) with their size (`Voxsize`, mm) and the transform from the MRI coordinates (mm, `voxel index × voxel size`) to the subject coordinate system (SCS: `SCS.R`, `SCS.T`; the CTF convention, origin midway between the preauricular points, x towards the nasion, y towards LPA). The affine maps the voxels to the SCS rotated to the NeuroAnalyzer orientation (x towards RPA, y towards the nasion, z upwards), in mm, `frame = :head`: the frame of the surfaces (`import_bst_surf()`) and landmarks (`import_landmarks()`) of the same subject. `head_frame()` of the landmarks moves the volume to the head frame of the anatomical landmarks (Neuromag/MNE-Python), e.g. `mri.affine = head_frame(lm) * mri.affine`.

# Arguments

- `file_name::String`: name of the file to load (`.mat`)

# Returns

- `NeuroAnalyzer.MRI`

# See also

`import_bst_surf()`, `import_nifti()`, `import_landmarks()`, `plot_slices()`
"""
function import_bst_mri(file_name::String)::NA.MRI
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    lowercase(splitext(file_name)[2]) == ".mat" ||
        throw(ArgumentError("$file_name is not a MAT file."))
    d = try
        MAT.matread(file_name)
    catch err
        throw(ArgumentError("$file_name cannot be read: $(sprint(showerror, err))."))
    end
    cube = get(d, "Cube", nothing)
    (cube isa AbstractArray{<:Real} && ndims(cube) in (3, 4) && !isempty(cube)) ||
        throw(ArgumentError("$file_name is not a Brainstorm MRI (no Cube)."))
    vs = get(d, "Voxsize", nothing)
    (vs isa AbstractArray{<:Real} && length(vs) == 3 && all(>(0), vs)) ||
        throw(ArgumentError("$file_name: Voxsize must have 3 positive values."))
    scs = get(d, "SCS", nothing)
    R = scs isa AbstractDict ? get(scs, "R", nothing) : nothing
    T = scs isa AbstractDict ? get(scs, "T", nothing) : nothing
    (
        R isa AbstractMatrix{<:Real} && size(R) == (3, 3) && T isa AbstractArray{<:Real} &&
        length(T) == 3
    ) ||
        throw(
            ArgumentError(
                "$file_name: the MRI → SCS transform (SCS.R, SCS.T) is not defined.",
            ),
        )

    # 0-based voxel index i → MRI mm (i + 1) × voxel size → SCS (mm) → RAS orientation
    vox2mri = [LinearAlgebra.Diagonal(Float64.(vec(vs))) Float64.(vec(vs)); 0 0 0 1]
    mri2scs = [Float64.(R) Float64.(vec(T)); 0 0 0 1]
    als2ras = [0.0 -1 0 0; 1 0 0 0; 0 0 1 0; 0 0 0 1]
    affine = als2ras * mri2scs * vox2mri

    data = ndims(cube) == 3 ? reshape(cube, size(cube)..., 1) : cube
    header = Dict{Symbol, Any}(
        :file_name => file_name,
        :file_type => "Brainstorm MRI",
        :comment => string(get(d, "Comment", "")),
        :voxel_size => Float64.(vec(vs)),
    )
    _info(
        "Imported: $(join(size(data)[1:3], " × ")) voxels, $(size(data, 4)) volume(s) (frame: head)",
    )

    return NA.MRI(data; affine = affine, frame = :head, header = header)
end
