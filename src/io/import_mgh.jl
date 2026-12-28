export import_mgh

# MGH data types: code => (Julia type, name)
const _MGH_TYPES = Dict{Int32, Tuple{DataType, String}}(
    0 => (UInt8, "UCHAR"),
    1 => (Int32, "INT"),
    3 => (Float32, "FLOAT"),
    4 => (Int16, "SHORT"),
    10 => (UInt16, "USHRT"),
)
const _MGH_HEADER_SIZE = 284

"""
    import_mgh(file_name; <keyword arguments>)

Load a FreeSurfer MGH volume (`.mgh` or gzip-compressed `.mgz`) and return a `NeuroAnalyzer.MRI` object.

Voxel data are kept in the orientation of the file (not resampled; FreeSurfer "conformed" volumes, e.g. `T1.mgz`, are 256 × 256 × 256 voxels of 1 mm in the LIA orientation). Frames (e.g. time points of a functional volume) are stored as volumes.

Two affines (0-based voxel indices → mm) are built from the voxel size, the direction cosines and the center of the volume (`c_ras`, the coordinates of voxel `dims / 2`):

- scanner RAS (`frame = :ras`, default): the coordinates of the scanner, as `mri_info --vox2ras`
- surface RAS (`frame = :tkr`, `tkr = true`): as `mri_info --vox2ras-tkr`, the axes of a conformed (LIA) volume with the voxel size of the file and the origin at the center of the volume (the direction cosines are ignored, as in FreeSurfer); FreeSurfer surfaces (`?h.white`, `?h.pial`, BEM surfaces) are stored in these coordinates

Both are kept in the header (`:vox2ras`, `:vox2ras_tkr`). Files without valid orientation (`goodRASFlag` = 0) get FreeSurfer's default: 1 mm voxels, coronal (LIA) orientation, center at the origin and `frame = :unknown`.

# Arguments

- `file_name::String`: name of the file to load (`.mgh` or `.mgz`)
- `tkr::Bool=false`: if `true`, use the surface RAS (tkr) affine instead of the scanner RAS affine

# Returns

- `NeuroAnalyzer.MRI`

# See also

`import_nifti()`, `plot_slices()`
"""
function import_mgh(file_name::String; tkr::Bool = false)::NA.MRI
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    fl = lowercase(file_name)
    gz = endswith(fl, ".mgz") || endswith(fl, ".mgh.gz")
    gz || endswith(fl, ".mgh") ||
        throw(ArgumentError("$file_name is not a FreeSurfer MGH file (.mgh or .mgz)."))

    bytes = try
        if gz
            open(io -> read(CodecZlib.GzipDecompressorStream(io)), file_name)
        else
            read(file_name)
        end
    catch err
        throw(ArgumentError("$file_name cannot be read: $(sprint(showerror, err))."))
    end
    length(bytes) >= _MGH_HEADER_SIZE ||
        throw(ArgumentError("$file_name is too short to be an MGH file."))

    # header: big-endian
    io = IOBuffer(bytes)
    rd(T) = ntoh(read(io, T))
    version = rd(Int32)
    version == 1 ||
        throw(ArgumentError("$file_name is not an MGH file (version $version)."))
    dims = [Int64(rd(Int32)) for _ = 1:4]   # width, height, depth, frames
    type = rd(Int32)
    dof = rd(Int32)
    good_ras = rd(Int16) == 1
    all(>(0), dims) || throw(ArgumentError("$file_name has invalid dimensions $(dims)."))
    haskey(_MGH_TYPES, type) ||
        throw(ArgumentError("MGH data type $type is not supported."))
    T, tname = _MGH_TYPES[type]
    if good_ras
        vs = Float64.([rd(Float32) for _ = 1:3])
        mdc = Float64.(reshape([rd(Float32) for _ = 1:9], 3, 3))  # columns: x, y, z directions
        c_ras = Float64.([rd(Float32) for _ = 1:3])
    else
        vs = ones(3)
        mdc = Float64[-1 0 0; 0 0 1; 0 -1 0]
        c_ras = zeros(3)
    end

    # affines: voxel dims / 2 is at c_ras (scanner RAS) or at the origin (tkr, LIA axes)
    m = mdc * LinearAlgebra.Diagonal(vs)
    vox2ras = [m c_ras .- m * (dims[1:3] ./ 2); 0 0 0 1]
    mt = Float64[-1 0 0; 0 0 1; 0 -1 0] * LinearAlgebra.Diagonal(vs)
    vox2ras_tkr = [mt -mt * (dims[1:3] ./ 2); 0 0 0 1]
    LinearAlgebra.det(m) != 0 ||
        throw(ArgumentError("$file_name has a singular orientation matrix."))

    # voxels: x × y × z × frames, column-major
    n = prod(dims)
    nb = n * sizeof(T)
    length(bytes) >= _MGH_HEADER_SIZE + nb ||
        throw(
            ArgumentError(
                "$file_name is truncated: $(length(bytes) - _MGH_HEADER_SIZE) of $nb data bytes.",
            ),
        )
    raw = reinterpret(T, @view(bytes[(_MGH_HEADER_SIZE + 1):(_MGH_HEADER_SIZE + nb)]))
    data = Array{Float32, 4}(undef, dims...)
    vec(data) .= ntoh.(raw)

    # optional scan parameters after the data: TR (ms), flip angle (rad), TE (ms), TI (ms), FoV (mm)
    seek(io, _MGH_HEADER_SIZE + nb)
    scan = Float64[]
    while length(scan) < 5 && bytesavailable(io) >= 4
        push!(scan, Float64(rd(Float32)))
    end
    ms2s(x) = x > 0 ? x / 1000 : nothing
    tr = length(scan) >= 1 ? ms2s(scan[1]) : nothing
    flip = length(scan) >= 2 && scan[2] > 0 ? rad2deg(scan[2]) : nothing
    te = length(scan) >= 3 ? ms2s(scan[3]) : nothing
    ti = length(scan) >= 4 ? ms2s(scan[4]) : nothing
    fov = length(scan) >= 5 && scan[5] > 0 ? scan[5] : nothing

    frame = tkr ? :tkr : good_ras ? :ras : :unknown
    _info(
        "Imported: $(join(dims[1:3], " × ")) voxels, $(dims[4]) volume$(dims[4] == 1 ? "" : "s") " *
        "(MGH$(gz ? ", compressed" : ""), $tname, $(tkr ? "surface RAS" : "scanner RAS"))",
    )
    good_ras || _info(
        "No orientation in the file (goodRASFlag = 0): default LIA orientation, 1 mm voxels",
    )

    header = Dict{Symbol, Any}(
        :file_name => file_name,
        :file_type => gz ? "MGZ" : "MGH",
        :data_type => tname,
        :dim => dims,
        :dof => Int64(dof),
        :good_ras => good_ras,
        :c_ras => c_ras,
        :vox2ras => vox2ras,
        :vox2ras_tkr => vox2ras_tkr,
        :tr => tr,
        :flip_angle => flip,
        :te => te,
        :ti => ti,
        :fov => fov,
    )
    return NA.MRI(data, tkr ? vox2ras_tkr : vox2ras, frame, header, String[])
end
