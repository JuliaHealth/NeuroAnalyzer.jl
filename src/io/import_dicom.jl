export import_dicom
export dicom_series

# DICOM tags (group, element)
const _DCM_TRANSFER_SYNTAX = (0x0002, 0x0010)
const _DCM_SOP_CLASS = (0x0008, 0x0016)
const _DCM_IMAGE_TYPE = (0x0008, 0x0008)
const _DCM_MODALITY = (0x0008, 0x0060)
const _DCM_MANUFACTURER = (0x0008, 0x0070)
const _DCM_STUDY_DESCRIPTION = (0x0008, 0x1030)
const _DCM_SERIES_DESCRIPTION = (0x0008, 0x103e)
const _DCM_MODEL = (0x0008, 0x1090)
const _DCM_SLICE_THICKNESS = (0x0018, 0x0050)
const _DCM_REPETITION_TIME = (0x0018, 0x0080)
const _DCM_ECHO_TIME = (0x0018, 0x0081)
const _DCM_ECHO_NUMBER = (0x0018, 0x0086)
const _DCM_SLICE_SPACING = (0x0018, 0x0088)
const _DCM_FIELD_STRENGTH = (0x0018, 0x0087)
const _DCM_PROTOCOL = (0x0018, 0x1030)
const _DCM_STUDY_UID = (0x0020, 0x000d)
const _DCM_SERIES_UID = (0x0020, 0x000e)
const _DCM_SERIES_NUMBER = (0x0020, 0x0011)
const _DCM_ACQUISITION_NUMBER = (0x0020, 0x0012)
const _DCM_INSTANCE_NUMBER = (0x0020, 0x0013)
const _DCM_IPP = (0x0020, 0x0032)
const _DCM_IOP = (0x0020, 0x0037)
const _DCM_TEMPORAL_POSITION = (0x0020, 0x0100)
const _DCM_SAMPLES_PER_PIXEL = (0x0028, 0x0002)
const _DCM_FRAMES = (0x0028, 0x0008)
const _DCM_ROWS = (0x0028, 0x0010)
const _DCM_COLUMNS = (0x0028, 0x0011)
const _DCM_PIXEL_SPACING = (0x0028, 0x0030)
const _DCM_BITS_ALLOCATED = (0x0028, 0x0100)
const _DCM_BITS_STORED = (0x0028, 0x0101)
const _DCM_PIXEL_REPRESENTATION = (0x0028, 0x0103)
const _DCM_RESCALE_INTERCEPT = (0x0028, 0x1052)
const _DCM_RESCALE_SLOPE = (0x0028, 0x1053)
const _DCM_PIXEL_DATA = (0x7fe0, 0x0010)
const _DCM_EFFECTIVE_TE = (0x0018, 0x9082)
const _DCM_TEMPORAL_INDEX = (0x0020, 0x9128)
const _DCM_SHARED_FG = (0x5200, 0x9229)
const _DCM_PER_FRAME_FG = (0x5200, 0x9230)
const _DCM_FG_MR_TIMING = (0x0018, 0x9112)
const _DCM_FG_MR_ECHO = (0x0018, 0x9114)
const _DCM_FG_FRAME_CONTENT = (0x0020, 0x9111)
const _DCM_FG_POSITION = (0x0020, 0x9113)
const _DCM_FG_ORIENTATION = (0x0020, 0x9116)
const _DCM_FG_PIXEL_MEASURES = (0x0028, 0x9110)
const _DCM_FG_PIXEL_VALUE = (0x0028, 0x9145)

# uncompressed transfer syntaxes (implicit/explicit VR little endian, explicit VR big endian)
const _DCM_UNCOMPRESSED =
    ("1.2.840.10008.1.2", "1.2.840.10008.1.2.1", "1.2.840.10008.1.2.2")

# value of a tag of the CSA header of Siemens (private element; format 2, "SV10", and format 1):
# texts, empty if there is no such tag
function _dcm_csa(b::Vector{UInt8}, tag::String)::Vector{String}
    i32(o) = Int64(ltoh(reinterpret(Int32, b[(o + 1):(o + 4)])[1]))
    # text up to the first zero byte
    text(o, n) = String(strip(first(split(String(b[(o + 1):(o + n)]), '\0'))))
    v2 = length(b) >= 4 && b[1:4] == b"SV10"
    o = v2 ? 8 : 0
    o + 8 <= length(b) || return String[]
    n = i32(o)
    o += 8
    items_1 = 0
    for k = 1:n
        # name (64 bytes), multiplicity, type (4 bytes), code of the type, number of items, 77
        o + 84 <= length(b) || return String[]
        name = text(o, 64)
        vm = i32(o + 64)
        items = i32(o + 76)
        k == 1 && (items_1 = items)
        o += 84
        v = String[]
        for _ = 1:items
            o + 16 <= length(b) || return String[]
            # format 1: the length is stored with the number of the items of the first tag added
            len = v2 ? i32(o + 4) : i32(o) - items_1
            o += 16
            0 <= len <= length(b) - o || break
            len > 0 && push!(v, text(o, len))
            o += 4 * cld(len, 4)
        end
        name == tag && return vm > 0 ? v[1:min(vm, length(v))] : v
    end
    return String[]
end

# Siemens mosaic: number of the images in the mosaic (0: unknown) and the direction of the slices
# (`nothing`: unknown), from the private elements of the file
function _dcm_mosaic(file_name::String)::Tuple{Int64, Union{Nothing, Vector{Float64}}}
    d = try
        DICOM.dcm_parse(file_name; max_group = 0x0029)
    catch err
        throw(ArgumentError("$file_name cannot be read: $(sprint(showerror, err))."))
    end
    # element of the block reserved by `creator`
    function private(group, creator, element)
        for k = 0x0010:0x00ff
            _dcm_str(d, (group, k)) == creator || continue
            v = get(d, (group, (k << 8) | element), nothing)
            v isa Vector{UInt8} && return v
        end
        return UInt8[]
    end
    csa = private(0x0029, "SIEMENS CSA HEADER", 0x0010)
    n = tryparse(Int64, join(first(_dcm_csa(csa, "NumberOfImagesInMosaic"), 1)))
    if isnothing(n)
        b = private(0x0019, "SIEMENS MR HEADER", 0x000a)
        # 16-bit number < 256, any byte order
        n = length(b) == 2 ? Int64(maximum(b)) : 0
    end
    normal = tryparse.(Float64, _dcm_csa(csa, "SliceNormalVector"))
    ok = length(normal) == 3 && !any(isnothing, normal)
    return n, ok ? Float64.(normal) : nothing
end

# DICOM Part 10 file: "DICM" after the 128-byte preamble
function _is_dicom(file_name::AbstractString)::Bool
    filesize(file_name) >= 132 || return false
    return open(file_name, "r") do io
        seek(io, 128)
        return read(io, 4) == b"DICM"
    end
end

# DICOM files of a directory (searched recursively), of the directory of a DICOMDIR or a
# single file
function _dicom_files(path::AbstractString)::Vector{String}
    ispath(path) || throw(ArgumentError("$path cannot be loaded."))
    if isfile(path) && uppercase(basename(path)) != "DICOMDIR"
        _is_dicom(path) || throw(ArgumentError("$path is not a DICOM file."))
        return [path]
    end
    dir = isdir(path) ? path : dirname(path)
    files = String[]
    for (root, _, fs) in walkdir(dir)
        for f in fs
            p = joinpath(root, f)
            uppercase(f) != "DICOMDIR" && _is_dicom(p) && push!(files, p)
        end
    end
    isempty(files) && throw(ArgumentError("No DICOM files found in $dir."))
    return sort(files)
end

_dcm_str(d, t) = strip(string(something(get(d, t, nothing), "")))
# value of `tag` in the functional group (sequence) `seq` of a frame of an enhanced file:
# per-frame item `pf` first, then the shared item `sh`
function _dcm_fg(pf, sh, seq, tag)
    for it in (pf, sh)
        isnothing(it) && continue
        s = get(it, seq, nothing)
        s isa AbstractVector && !isempty(s) || continue
        v = get(s[1], tag, nothing)
        isnothing(v) || return v
    end
    return nothing
end

_dcm_val(v, default) = isnothing(v) || v isa AbstractString ? default : Float64(first(v))
_dcm_num(d, t, default) = (
    v = get(d, t, nothing);
    isnothing(v) || v isa AbstractString ? default : Float64(first(v))
)

# headers (up to group 0x0028: without the pixel data) of the image files; files that
# cannot be parsed and files without an image are skipped
function _dicom_headers(files::Vector{String})::Tuple{Vector{String}, Vector{Any}}
    fs = String[]
    hs = Any[]
    for f in files
        h = try
            DICOM.dcm_parse(f; max_group = 0x0028)
        catch
            continue
        end
        haskey(h, _DCM_ROWS) && haskey(h, _DCM_SERIES_UID) || continue
        push!(fs, f)
        push!(hs, h)
    end
    isempty(fs) && throw(ArgumentError("No DICOM images found."))
    return fs, hs
end

# positions (LPS) of the slices of a Siemens mosaic: centers of their first voxels
function _dcm_mosaic_positions(file_name::String, h)::Vector{Vector{Float64}}
    n, normal = _dcm_mosaic(file_name)
    n > 0 || throw(
        ArgumentError(
            "$file_name: unknown number of slices of the Siemens mosaic; convert the files " *
            "with e.g. dcm2niix.",
        ),
    )
    tiles = ceil(Int64, sqrt(n))
    nr, nc = Int64(h[_DCM_ROWS]), Int64(h[_DCM_COLUMNS])
    nr % tiles == 0 && nc % tiles == 0 || throw(
        ArgumentError(
            "$file_name: a mosaic of $nc × $nr pixels cannot be split into $n slices.",
        ),
    )
    iop = Float64.(h[_DCM_IOP])
    ps = Float64.(h[_DCM_PIXEL_SPACING])
    rdir, cdir = iop[1:3], iop[4:6]
    isnothing(normal) && (normal = LinearAlgebra.cross(rdir, cdir))
    # the position in the file is the one of an image of the size of the whole mosaic with the same
    # center as the first slice
    p =
        Float64.(h[_DCM_IPP]) .+ rdir .* (ps[2] * (nc - nc ÷ tiles) / 2) .+
        cdir .* (ps[1] * (nr - nr ÷ tiles) / 2)
    sp = _dcm_num(h, _DCM_SLICE_SPACING, _dcm_num(h, _DCM_SLICE_THICKNESS, 1.0))
    return [p .+ normal .* (sp * k) for k = 0:(n - 1)]
end

# images of a file (all its elements: `d`): columns × rows × frames
function _dcm_pixels(d, file_name::String)::Array{<:Real, 3}
    nr, nc = Int64(d[_DCM_ROWS]), Int64(d[_DCM_COLUMNS])
    px = get(d, _DCM_PIXEL_DATA, nothing)
    codec = get(_DCM_COMPRESSED, String(_dcm_str(d, _DCM_TRANSFER_SYNTAX)), nothing)
    if isnothing(codec)
        px isa AbstractArray{<:Real} && size(px, 1) == nr && size(px, 2) == nc ||
            throw(ArgumentError("$file_name: pixel data cannot be read."))
        return permutedims(px[:, :, :], (2, 1, 3))
    end
    px isa AbstractVector && all(v -> v isa AbstractVector, px) ||
        throw(ArgumentError("$file_name: pixel data cannot be read."))
    allocated = Int64(_dcm_num(d, _DCM_BITS_ALLOCATED, 16))
    return try
        _dcm_decompress(
            px,
            codec,
            nc,
            nr,
            Int64(_dcm_num(d, _DCM_FRAMES, 1));
            allocated = allocated,
            stored = Int64(_dcm_num(d, _DCM_BITS_STORED, allocated)),
            signed = _dcm_num(d, _DCM_PIXEL_REPRESENTATION, 0) == 1,
        )
    catch err
        err isa ArgumentError || rethrow()
        throw(ArgumentError("$file_name: pixel data cannot be read: $(err.msg)."))
    end
end

"""
    dicom_series(path)

List the image series of DICOM files.

# Arguments

- `path::String`: directory (searched recursively), `DICOMDIR` file (its directory is searched) or a DICOM file

# Returns

- `DataFrame`: one row per series: `number` (series number), `description`, `modality`, `files`, `frames` (images; enhanced files hold many), `rows`, `columns`, `uid` (series instance UID), sorted by series number

# See also

`import_dicom()`
"""
function dicom_series(path::String)::DataFrame
    _, hs = _dicom_headers(_dicom_files(path))
    uids = [_dcm_str(h, _DCM_SERIES_UID) for h in hs]
    rows = NamedTuple[]
    for u in unique(uids)
        h = hs[findfirst(==(u), uids)]
        push!(
            rows,
            (
                number = Int(_dcm_num(h, _DCM_SERIES_NUMBER, 0)),
                description = String(_dcm_str(h, _DCM_SERIES_DESCRIPTION)),
                modality = String(_dcm_str(h, _DCM_MODALITY)),
                files = count(==(u), uids),
                frames = sum(
                    Int(_dcm_num(hs[i], _DCM_FRAMES, 1)) for i in findall(==(u), uids)
                ),
                rows = Int(h[_DCM_ROWS]),
                columns = Int(get(h, _DCM_COLUMNS, 0)),
                uid = String(u),
            ),
        )
    end
    df = DataFrame(rows)
    return sort!(df, [:number, :description])
end

"""
    import_dicom(path; <keyword arguments>)

Load a DICOM image series (e.g. MRI) and return a `NeuroAnalyzer.MRI` object.

Slices are ordered by their position along the slice normal (`ImagePositionPatient`, `ImageOrientationPatient`), not by the file names or instance numbers; several images at the same position (e.g. echoes, time points of fMRI) are volumes, ordered by `EchoNumbers`, `TemporalPositionIdentifier`, `AcquisitionNumber` and `InstanceNumber` (enhanced files: effective echo time, temporal position index and frame number). Pixel values are scaled with the slope and intercept of each image (`RescaleSlope`, `RescaleIntercept`). The DICOM patient coordinates (LPS) are converted to RAS: the affine maps 0-based voxel indices (column, row, slice) to scanner RAS coordinates in mm (frame `:ras`). Patient data (name, ID, birth date) are not copied to the header.

Classic (one image per file, e.g. MR Image Storage) and enhanced (multi-frame: a whole series in one file, e.g. Enhanced MR Image Storage; position, orientation, pixel spacing and rescaling of each frame from the per-frame and shared functional groups) files are supported, with equally spaced slices. Siemens mosaics (all slices of a volume tiled in one image, e.g. fMRI and DWI) are split into slices; their number and direction are read from the private Siemens header.

Images may be uncompressed or compressed with RLE, JPEG (baseline, extended, lossless), JPEG-LS or JPEG 2000. Color images and other compressed formats (e.g. High-Throughput JPEG 2000) are not supported; such files can be converted with e.g. `dcm2niix` and loaded with `import_nifti()`.

# Arguments

- `path::String`: directory (searched recursively), `DICOMDIR` file (its directory is searched) or a DICOM file (its series is loaded from its directory)
- `series::Union{Nothing, Int64, String}=nothing`: series number or series instance UID (see `dicom_series()`); `nothing`: the only series

# Returns

- `NeuroAnalyzer.MRI`

# See also

`dicom_series()`, `import_nifti()`, `plot_slices()`

# Examples

```julia
dicom_series("DICOM")
mri = import_dicom("DICOM"; series = 2)
```
"""
function import_dicom(
    path::String;
    series::Union{Nothing, Int64, String} = nothing,
)::NA.MRI
    # a file: its series, from its directory
    if isfile(path) && uppercase(basename(path)) != "DICOMDIR"
        _is_dicom(path) || throw(ArgumentError("$path is not a DICOM file."))
        if isnothing(series)
            h = try
                DICOM.dcm_parse(path; max_group = 0x0028)
            catch err
                throw(ArgumentError("$path cannot be read: $(sprint(showerror, err))."))
            end
            series = String(_dcm_str(h, _DCM_SERIES_UID))
        end
        fs, hs = _dicom_headers(_dicom_files(dirname(path)))
    else
        fs, hs = _dicom_headers(_dicom_files(path))
    end

    # select the series
    uids = [String(_dcm_str(h, _DCM_SERIES_UID)) for h in hs]
    nums = [Int(_dcm_num(h, _DCM_SERIES_NUMBER, 0)) for h in hs]
    if isnothing(series)
        length(unique(uids)) == 1 || throw(
            ArgumentError(
                "$(length(unique(uids))) series found, series must be specified: " *
                "series number or UID (see dicom_series()).",
            ),
        )
        sel = trues(length(uids))
    elseif series isa String
        sel = uids .== series
        any(sel) || throw(ArgumentError("Series $series not found."))
    else
        sel = nums .== series
        any(sel) || throw(ArgumentError("Series $series not found."))
        length(unique(uids[sel])) == 1 || throw(
            ArgumentError("Several series have the number $series, use the series UID."),
        )
    end
    fs = fs[sel]
    hs = hs[sel]
    h1 = hs[1]

    # frames: one per classic file, NumberOfFrames per enhanced (multi-frame) file
    frames = NamedTuple[]
    fg = (tr = NaN, te = NaN, thickness = NaN)    # enhanced: from the functional groups
    enhanced = false
    mosaic = 0                                   # mosaics: number of slices in an image
    for (f, h) in zip(fs, hs)
        Int(_dcm_num(h, _DCM_SAMPLES_PER_PIXEL, 1)) == 1 ||
            throw(ArgumentError("Color DICOM images are not supported ($f)."))
        ts = String(_dcm_str(h, _DCM_TRANSFER_SYNTAX))
        ts in _DCM_UNCOMPRESSED || haskey(_DCM_COMPRESSED, ts) ||
            throw(
                ArgumentError(
                    "This type of compression is not supported ($f, transfer syntax $ts); " *
                    "convert the files with e.g. dcm2niix.",
                ),
            )
        h[_DCM_ROWS] == h1[_DCM_ROWS] && h[_DCM_COLUMNS] == h1[_DCM_COLUMNS] ||
            throw(ArgumentError("Images of the series have different sizes."))
        nf = Int(_dcm_num(h, _DCM_FRAMES, 1))
        is_mosaic = occursin("MOSAIC", uppercase(string(get(h, _DCM_IMAGE_TYPE, ""))))
        if nf == 1 && haskey(h, _DCM_IPP)
            # classic: one image per file
            haskey(h, _DCM_IOP) && haskey(h, _DCM_PIXEL_SPACING) || throw(
                ArgumentError("$f has no image orientation or pixel spacing."),
            )
            ipps = [Float64.(h[_DCM_IPP])]
            is_mosaic && (ipps = _dcm_mosaic_positions(f, h))
            isempty(frames) || mosaic == is_mosaic * length(ipps) ||
                throw(
                    ArgumentError(
                        "Mosaics of the series have different numbers of slices.",
                    ),
                )
            mosaic = is_mosaic * length(ipps)
            for (k, p) in enumerate(ipps)
                push!(
                    frames,
                    (
                        file = f,
                        frame = k,
                        ipp = p,
                        iop = Float64.(h[_DCM_IOP]),
                        ps = Float64.(h[_DCM_PIXEL_SPACING]),
                        slope = _dcm_num(h, _DCM_RESCALE_SLOPE, 1.0),
                        inter = _dcm_num(h, _DCM_RESCALE_INTERCEPT, 0.0),
                        key = (
                            _dcm_num(h, _DCM_ECHO_NUMBER, 0.0),
                            _dcm_num(h, _DCM_TEMPORAL_POSITION, 0.0),
                            _dcm_num(h, _DCM_ACQUISITION_NUMBER, 0.0),
                            _dcm_num(h, _DCM_INSTANCE_NUMBER, 0.0),
                        ),
                    ),
                )
            end
        else
            # enhanced: geometry of each frame in the functional groups (per-frame,
            # otherwise shared)
            is_mosaic && throw(
                ArgumentError(
                    "Siemens mosaics in multi-frame files are not supported ($f).",
                ),
            )
            enhanced = true
            e = try
                DICOM.dcm_parse(f; max_group = 0x5200)
            catch err
                throw(ArgumentError("$f cannot be read: $(sprint(showerror, err))."))
            end
            pf = get(e, _DCM_PER_FRAME_FG, nothing)
            pf isa AbstractVector && length(pf) == nf || throw(
                ArgumentError("$f has no image position, orientation or pixel spacing."),
            )
            sh = get(e, _DCM_SHARED_FG, nothing)
            sh = sh isa AbstractVector && !isempty(sh) ? sh[1] : nothing
            for k = 1:nf
                ipp = _dcm_fg(pf[k], sh, _DCM_FG_POSITION, _DCM_IPP)
                iop = _dcm_fg(pf[k], sh, _DCM_FG_ORIENTATION, _DCM_IOP)
                ps = _dcm_fg(pf[k], sh, _DCM_FG_PIXEL_MEASURES, _DCM_PIXEL_SPACING)
                (isnothing(ipp) || isnothing(iop) || isnothing(ps)) && throw(
                    ArgumentError(
                        "$f, frame $k: no image position, orientation or pixel spacing.",
                    ),
                )
                push!(
                    frames,
                    (
                        file = f,
                        frame = k,
                        ipp = Float64.(ipp),
                        iop = Float64.(iop),
                        ps = Float64.(ps),
                        slope = _dcm_val(
                            _dcm_fg(pf[k], sh, _DCM_FG_PIXEL_VALUE, _DCM_RESCALE_SLOPE),
                            1.0,
                        ),
                        inter = _dcm_val(
                            _dcm_fg(pf[k], sh, _DCM_FG_PIXEL_VALUE, _DCM_RESCALE_INTERCEPT),
                            0.0,
                        ),
                        key = (
                            _dcm_val(
                                _dcm_fg(pf[k], sh, _DCM_FG_MR_ECHO, _DCM_EFFECTIVE_TE),
                                0.0,
                            ),
                            _dcm_val(
                                _dcm_fg(
                                    pf[k],
                                    sh,
                                    _DCM_FG_FRAME_CONTENT,
                                    _DCM_TEMPORAL_INDEX,
                                ),
                                0.0,
                            ),
                            0.0,
                            Float64(k),
                        ),
                    ),
                )
            end
            if isnan(fg.tr)
                fg = (
                    tr = _dcm_val(
                        _dcm_fg(pf[1], sh, _DCM_FG_MR_TIMING, _DCM_REPETITION_TIME),
                        NaN,
                    ),
                    te = _dcm_val(
                        _dcm_fg(pf[1], sh, _DCM_FG_MR_ECHO, _DCM_EFFECTIVE_TE),
                        NaN,
                    ),
                    thickness = _dcm_val(
                        _dcm_fg(pf[1], sh, _DCM_FG_PIXEL_MEASURES, _DCM_SLICE_THICKNESS),
                        NaN,
                    ),
                )
            end
        end
    end
    # geometry: all frames of the series must have the same orientation and pixel spacing
    fr1 = frames[1]
    for fr in frames
        isapprox(fr.iop, fr1.iop; atol = 1e-4) ||
            throw(ArgumentError("Images of the series have different orientations."))
        isapprox(fr.ps, fr1.ps; atol = 1e-4) ||
            throw(ArgumentError("Images of the series have different pixel spacings."))
    end
    rdir = fr1.iop[1:3]  # direction along a row (increasing column index)
    cdir = fr1.iop[4:6]  # direction along a column (increasing row index)
    ps = fr1.ps          # row spacing, column spacing
    normal = LinearAlgebra.cross(rdir, cdir)
    ipp = [fr.ipp for fr in frames]
    dist = [LinearAlgebra.dot(p, normal) for p in ipp]
    n = length(frames)

    # slices: unique positions along the normal (tolerance 0.01 mm); frames at the same
    # position are volumes
    order = sortperm(dist)
    pos = Float64[]
    slice_of = zeros(Int64, n)
    for i in order
        if isempty(pos) || dist[i] - pos[end] > 0.01
            push!(pos, dist[i])
        end
        slice_of[i] = length(pos)
    end
    nk = length(pos)
    n % nk == 0 || throw(
        ArgumentError(
            "$n images cannot be split into $nk slices of equal number of volumes.",
        ),
    )
    nv = n ÷ nk
    vol_of = zeros(Int64, n)
    for k = 1:nk
        idx = findall(==(k), slice_of)
        length(idx) == nv || throw(
            ArgumentError(
                "Slices of the series have different numbers of images (volumes).",
            ),
        )
        vol_of[idx[sortperm([frames[i].key for i in idx])]] = 1:nv
    end

    # slice step: from the first to the last position (equal spacing required)
    first_img = findfirst(i -> slice_of[i] == 1 && vol_of[i] == 1, 1:n)
    last_img = findfirst(i -> slice_of[i] == nk && vol_of[i] == 1, 1:n)
    if nk > 1
        gaps = diff(pos)
        sp = (pos[end] - pos[1]) / (nk - 1)
        maximum(abs.(gaps .- sp)) <= 0.01 * sp + 1e-3 || throw(
            ArgumentError(
                "Slices are not equally spaced (spacing $(round(minimum(gaps); digits = 3))–" *
                "$(round(maximum(gaps); digits = 3)) mm).",
            ),
        )
        step = (ipp[last_img] - ipp[first_img]) ./ (nk - 1)
    else
        sp = _dcm_num(h1, _DCM_SLICE_SPACING, _dcm_num(h1, _DCM_SLICE_THICKNESS, 1.0))
        step = normal .* sp
    end

    # affine (LPS → RAS) for voxel (column, row, slice)
    affine = Matrix{Float64}(LinearAlgebra.I, 4, 4)
    affine[1:3, 1] = rdir .* ps[2]
    affine[1:3, 2] = cdir .* ps[1]
    affine[1:3, 3] = step
    affine[1:3, 4] = ipp[first_img]
    affine = LinearAlgebra.Diagonal([-1.0, -1.0, 1.0, 1.0]) * affine

    # voxels: columns × rows × slices × volumes; each file is read once
    tiles = mosaic == 0 ? 1 : ceil(Int64, sqrt(mosaic))    # in a row of a mosaic
    nr = Int(h1[_DCM_ROWS]) ÷ tiles
    nc = Int(h1[_DCM_COLUMNS]) ÷ tiles
    data = Array{Float32, 4}(undef, nc, nr, nk, nv)
    dtype = nothing
    for f in unique(fr.file for fr in frames)
        d = try
            DICOM.dcm_parse(f)
        catch err
            throw(ArgumentError("$f cannot be read: $(sprint(showerror, err))."))
        end
        px = _dcm_pixels(d, f)
        dtype = eltype(px)
        for i in findall(fr -> fr.file == f, frames)
            fr = frames[i]
            # columns, rows and frame of the slice in the images of the file
            col, row =
                mosaic == 0 ? (0, 0) : reverse(divrem(fr.frame - 1, tiles)) .* (nc, nr)
            k = mosaic == 0 ? fr.frame : 1
            k <= size(px, 3) ||
                throw(ArgumentError("$f: pixel data of frame $(fr.frame) missing."))
            slope = fr.slope == 0 ? 1.0 : fr.slope
            @views data[:, :, slice_of[i], vol_of[i]] .=
                Float32.(
                    px[(col + 1):(col + nc), (row + 1):(row + nr), k] .* slope .+ fr.inter,
                )
        end
    end

    tr = _dcm_num(h1, _DCM_REPETITION_TIME, fg.tr)
    te = _dcm_num(h1, _DCM_ECHO_TIME, fg.te)
    _info(
        "Imported: series $(Int(_dcm_num(h1, _DCM_SERIES_NUMBER, 0))) " *
        "\"$(_dcm_str(h1, _DCM_SERIES_DESCRIPTION))\": $nc × $nr × $nk voxels, " *
        "$nv volume$(nv == 1 ? "" : "s") ($(length(fs)) file$(length(fs) == 1 ? "" : "s")" *
        "$(enhanced ? ", enhanced, $n frames" : mosaic > 0 ? ", mosaics" : ""))",
    )

    header = Dict{Symbol, Any}(
        :file_name => path,
        :file_type =>
            enhanced ? "DICOM (enhanced)" : mosaic > 0 ? "DICOM (mosaic)" : "DICOM",
        :data_type => string(dtype),
        :files => length(fs),
        :frames => n,
        :modality => String(_dcm_str(h1, _DCM_MODALITY)),
        :manufacturer => String(_dcm_str(h1, _DCM_MANUFACTURER)),
        :model => String(_dcm_str(h1, _DCM_MODEL)),
        :study_description => String(_dcm_str(h1, _DCM_STUDY_DESCRIPTION)),
        :series_description => String(_dcm_str(h1, _DCM_SERIES_DESCRIPTION)),
        :series_number => Int(_dcm_num(h1, _DCM_SERIES_NUMBER, 0)),
        :series_uid => String(_dcm_str(h1, _DCM_SERIES_UID)),
        :protocol => String(_dcm_str(h1, _DCM_PROTOCOL)),
        :field_strength => _dcm_num(h1, _DCM_FIELD_STRENGTH, NaN),
        :slice_thickness => _dcm_num(h1, _DCM_SLICE_THICKNESS, fg.thickness),
        :te => te / 1000,
        :tr => isnan(tr) ? nothing : tr / 1000,
    )
    return NA.MRI(data, Matrix(affine), :ras, header, String[])
end
