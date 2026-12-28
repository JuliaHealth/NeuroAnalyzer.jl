export import_locs
export import_locs_ced
export import_locs_locs
export import_locs_csd
export import_locs_elc
export import_locs_tsv
export import_locs_sfp
export import_locs_elp
export import_locs_geo
export import_locs_mat
export import_locs_txt
export import_locs_dat
export import_locs_asc
export import_locs_csv
export import_locs_egi

"""
    import_locs(file_name)

Load channel locations from a file. The format is detected from the extension.

Supported formats: CED, ELC, LOCS, TSV, SFP, CSD, GEO, MAT, TXT, DAT, ASC, CSV, ELP (BESA), XML (EGI `coordinates.xml`).

Coordinates are kept in the units of the file (e.g. mm, cm or m); they are only converted to the NeuroAnalyzer head frame (axis orientation). Functions that need coordinates on the unit sphere (plots, topographic interpolation, spherical splines) scale them internally. Use `locs_normalize()` to scale the locations explicitly.

# Arguments

- `file_name::String`: path to the locations file

# Returns

- `DataFrame`

# See also

`load_locs()`, `export_locs()`, `locs_details()`, `plot_locs()`
"""
function import_locs(file_name::String)::DataFrame
    # validate
    isfile(file_name) ||
        throw(ArgumentError("File $file_name cannot be loaded."))

    _info("Send standard locations for your channels to adam.wysokinski@neuroanalyzer.org")
    _info("Nose direction is set at '+Y'")

    # extract extension once; used for dispatch and error message
    ext = lowercase(splitext(file_name)[2])

    # dispatch table - each sub-function handles its own validation.
    # invokelatest(): only the importer of this format is compiled, not all of them
    locs = if ext == ".ced"
        Base.invokelatest(import_locs_ced, file_name)
    elseif ext == ".elc"
        Base.invokelatest(import_locs_elc, file_name)
    elseif ext == ".locs"
        Base.invokelatest(import_locs_locs, file_name)
    elseif ext == ".tsv"
        Base.invokelatest(import_locs_tsv, file_name)
    elseif ext == ".sfp"
        Base.invokelatest(import_locs_sfp, file_name)
    elseif ext == ".elp"
        Base.invokelatest(import_locs_elp, file_name)
    elseif ext == ".csd"
        Base.invokelatest(import_locs_csd, file_name)
    elseif ext == ".geo"
        Base.invokelatest(import_locs_geo, file_name)
    elseif ext == ".mat"
        Base.invokelatest(import_locs_mat, file_name)
    elseif ext == ".txt"
        Base.invokelatest(import_locs_txt, file_name)
    elseif ext == ".dat"
        Base.invokelatest(import_locs_dat, file_name)
    elseif ext == ".asc"
        Base.invokelatest(import_locs_asc, file_name)
    elseif ext == ".csv"
        Base.invokelatest(import_locs_csv, file_name)
    elseif ext == ".xml"
        Base.invokelatest(import_locs_egi, file_name)
    else
        throw(
            ArgumentError(
                "Unknown locations file format \"$ext\". " *
                "Supported: .ced, .elc, .locs, .tsv, .sfp, .elp, .csd, .geo, " *
                ".mat, .txt, .dat, .asc, .csv, .xml",
            ),
        )
    end

    return locs
end

"""
    import_locs_ced(file_name)

Load channel locations from a CED (EEGLAB) file.

# Arguments

- `file_name::String`

# Returns

- `DataFrame`

# See also

`import_locs()`, `load_locs()`
"""
function import_locs_ced(file_name::String)::DataFrame
    # validate
    isfile(file_name) || throw(ArgumentError("$file_name not found."))
    lowercase(splitext(file_name)[2]) == ".ced" ||
        throw(ArgumentError("$file_name is not a CED file."))

    locs_raw = CSV.read(
        file_name,
        DataFrame;
        delim = "\t",
        stringtype = String,
    )
    colnames = lowercase.(names(locs_raw))
    DataFrames.rename!(locs_raw, Symbol.(colnames))

    clabels = if "labels" in colnames
        string.(lstrip.(locs_raw[!, "labels"]))
    elseif "label" in colnames
        string.(lstrip.(locs_raw[!, "label"]))
    elseif "name" in colnames
        string.(lstrip.(locs_raw[!, "name"]))
    else
        throw(
            ArgumentError(
                "$file_name contains no recognized label column (labels/label/name).",
            ),
        )
    end

    n = length(clabels)
    x = "x" in colnames ? Float64.(locs_raw[!, "x"]) : zeros(n)
    y = "y" in colnames ? Float64.(locs_raw[!, "y"]) : zeros(n)
    z = "z" in colnames ? Float64.(locs_raw[!, "z"]) : zeros(n)
    theta = "theta" in colnames ? Float64.(locs_raw[!, "theta"]) : zeros(n)
    radius = "radius" in colnames ? Float64.(locs_raw[!, "radius"]) : zeros(n)
    radius_sph = "sph_radius" in colnames ? Float64.(locs_raw[!, "sph_radius"]) : zeros(n)
    theta_sph = "sph_theta" in colnames ? Float64.(locs_raw[!, "sph_theta"]) : zeros(n)
    phi_sph = "sph_phi" in colnames ? Float64.(locs_raw[!, "sph_phi"]) : zeros(n)

    locs = DataFrame(
        :label => clabels,
        :loc_radius => radius,
        :loc_theta => theta,
        :loc_x => x,
        :loc_y => y,
        :loc_z => z,
        :loc_radius_sph => radius_sph,
        :loc_theta_sph => theta_sph,
        :loc_phi_sph => phi_sph,
    )

    locs_swapxy!(locs; polar = true, cart = true, spherical = true)
    locs_flipx!(locs; polar = true, cart = false, spherical = false)

    return locs
end

"""
    import_locs_locs(file_name)

Load channel locations from an EEGLAB LOCS file.

# Arguments

- `file_name::String`

# Returns

- `DataFrame`

# See also

`import_locs()`, `load_locs()`
"""
function import_locs_locs(file_name::String)::DataFrame
    # validate
    isfile(file_name) || throw(ArgumentError("$file_name not found."))
    lowercase(splitext(file_name)[2]) == ".locs" ||
        throw(ArgumentError("$file_name is not a LOCS file."))

    locs_raw = CSV.read(
        file_name,
        DataFrame;
        header = false,
        delim = "\t",
        stringtype = String,
    )
    DataFrames.rename!(locs_raw, [:number, :theta, :radius, :label])

    clabels = string.(lstrip.(locs_raw[!, :label]))
    n = length(clabels)
    theta = Float64.(locs_raw[!, "theta"])
    radius = Float64.(locs_raw[!, "radius"])

    locs = DataFrame(
        :label => clabels,
        :loc_radius => radius,
        :loc_theta => theta,
        :loc_x => zeros(n),
        :loc_y => zeros(n),
        :loc_z => zeros(n),
        :loc_radius_sph => copy(radius),
        :loc_theta_sph => copy(theta),
        :loc_phi_sph => zeros(n),
    )

    locs_swapxy!(locs; polar = true, cart = false, spherical = false)
    locs_flipx!(locs; polar = true, cart = false, spherical = false)
    # spherical coordinates on the unit sphere: azimuth = polar angle; EEGLAB polar radius 0.5 lies
    # on the equator, i.e. elevation = 90° - 180° × radius
    locs[!, :loc_radius_sph] .= 1.0
    locs[!, :loc_theta_sph] = copy(locs[!, :loc_theta])
    locs[!, :loc_phi_sph] = 90 .- 180 .* radius
    locs_sph2cart!(locs)

    return locs
end

"""
    import_locs_elc(file_name)

Load channel locations from an ELC file.

# Arguments

- `file_name::String`

# Returns

- `DataFrame`

# See also

`import_locs()`, `load_locs()`
"""
function import_locs_elc(file_name::String)::DataFrame
    # validate
    isfile(file_name) || throw(ArgumentError("$file_name not found."))
    lowercase(splitext(file_name)[2]) == ".elc" ||
        throw(ArgumentError("$file_name is not an ELC file."))

    elc_file = readlines(file_name)

    locs_n = 0
    locs_l = 0
    for idx in eachindex(elc_file)
        if occursin("NumberPositions", elc_file[idx])
            locs_n = parse(Int64, replace(elc_file[idx], "NumberPositions=" => ""))
            locs_l = idx + 2
        end
    end

    n = locs_n
    clabels = repeat([""], n)
    x = zeros(n)
    y = zeros(n)
    z = zeros(n)

    for (i, line_idx) in enumerate(locs_l:(locs_l + n - 1))
        # coordinates may be separated by several spaces or tabs
        x[i], y[i], z[i] = parse.(Float64, split(strip(elc_file[line_idx]))[1:3])
    end
    for (i, line_idx) in enumerate((locs_l + 1 + n):(locs_l + 2 * n))
        clabels[i] = strip(elc_file[line_idx])
    end

    locs = DataFrame(
        :label => clabels,
        :loc_radius => zeros(n),
        :loc_theta => zeros(n),
        :loc_x => x,
        :loc_y => y,
        :loc_z => z,
        :loc_radius_sph => zeros(n),
        :loc_theta_sph => zeros(n),
        :loc_phi_sph => zeros(n),
    )

    locs_cart2sph!(locs)
    locs_cart2pol!(locs)

    return locs
end

"""
    import_locs_tsv(file_name)

Load channel locations from a TSV (BIDS-style) file.

# Arguments

- `file_name::String`

# Returns

- `DataFrame`

# See also

`import_locs()`, `load_locs()`
"""
function import_locs_tsv(file_name::String)::DataFrame
    # validate
    isfile(file_name) || throw(ArgumentError("$file_name not found."))
    lowercase(splitext(file_name)[2]) == ".tsv" ||
        throw(ArgumentError("$file_name is not a TSV file."))

    locs_raw = CSV.read(
        file_name,
        DataFrame;
        header = true,
        delim = "\t",
        ignorerepeated = true,
        stringtype = String,
    )
    colnames = lowercase.(names(locs_raw))
    DataFrames.rename!(locs_raw, Symbol.(colnames))

    clabels = if "labels" in colnames
        string.(lstrip.(locs_raw[!, "labels"]))
    elseif "label" in colnames
        string.(lstrip.(locs_raw[!, "label"]))
    elseif "name" in colnames
        string.(lstrip.(locs_raw[!, "name"]))
    elseif "site" in colnames
        string.(lstrip.(locs_raw[!, "site"]))
    else
        throw(
            ArgumentError(
                "$file_name contains no recognized label column (labels/label/name/site).",
            ),
        )
    end

    n = length(clabels)
    x = "x" in colnames ? Float64.(locs_raw[!, "x"]) : zeros(n)
    y = "y" in colnames ? Float64.(locs_raw[!, "y"]) : zeros(n)
    z = "z" in colnames ? Float64.(locs_raw[!, "z"]) : zeros(n)
    theta = "theta" in colnames ? Float64.(locs_raw[!, "theta"]) : zeros(n)
    radius = "radius" in colnames ? Float64.(locs_raw[!, "radius"]) : zeros(n)
    radius_sph =
        "radius_sph" in colnames ? Float64.(locs_raw[!, "radius_sph"]) :
        "radius" in colnames ? Float64.(locs_raw[!, "radius"]) : zeros(n)
    theta_sph =
        "theta_sph" in colnames ? Float64.(locs_raw[!, "theta_sph"]) :
        "theta" in colnames ? Float64.(locs_raw[!, "theta"]) : zeros(n)
    phi_sph =
        "phi_sph" in colnames ? Float64.(locs_raw[!, "phi_sph"]) :
        "phi" in colnames ? Float64.(locs_raw[!, "phi"]) : zeros(n)

    locs = DataFrame(
        :label => clabels,
        :loc_radius => radius,
        :loc_theta => theta,
        :loc_x => x,
        :loc_y => y,
        :loc_z => z,
        :loc_radius_sph => radius_sph,
        :loc_theta_sph => theta_sph,
        :loc_phi_sph => phi_sph,
    )

    locs_cart2sph!(locs)
    locs_cart2pol!(locs)

    return locs
end

"""
    import_locs_sfp(file_name)

Load channel locations from an SFP file.

# Arguments

- `file_name::String`

# Returns

- `DataFrame`

# See also

`import_locs()`, `load_locs()`
"""
function import_locs_sfp(file_name::String)::DataFrame
    # validate
    isfile(file_name) || throw(ArgumentError("$file_name not found."))
    lowercase(splitext(file_name)[2]) == ".sfp" ||
        throw(ArgumentError("$file_name is not an SFP file."))

    # try common delimiters in order; SFP files are inconsistently delimited.
    locs_raw = CSV.read(
        file_name,
        DataFrame;
        header = false,
        stringtype = String,
    )
    if size(locs_raw, 2) != 4
        _info("Checking TAB as delimiter")
        locs_raw = CSV.read(
            file_name,
            DataFrame;
            header = false,
            delim = "\t",
            ignorerepeated = true,
            stringtype = String,
        )
    end
    if size(locs_raw, 2) != 4
        _info("Checking SPACE as delimiter")
        locs_raw = CSV.read(
            file_name,
            DataFrame;
            header = false,
            delim = " ",
            ignorerepeated = true,
            stringtype = String,
        )
    end
    size(locs_raw, 2) == 4 ||
        throw(ArgumentError("$file_name could not be parsed - check delimiters."))

    DataFrames.rename!(locs_raw, [:label, :x, :y, :z])
    clabels = string.(lstrip.(locs_raw[!, "label"]))
    x = Float64.(locs_raw[!, :x])
    y = Float64.(locs_raw[!, :y])
    z = Float64.(locs_raw[!, :z])

    n = length(clabels)
    locs = DataFrame(
        :label => clabels,
        :loc_radius => zeros(n),
        :loc_theta => zeros(n),
        :loc_x => x,
        :loc_y => y,
        :loc_z => z,
        :loc_radius_sph => zeros(n),
        :loc_theta_sph => zeros(n),
        :loc_phi_sph => zeros(n),
    )

    locs_cart2sph!(locs)
    locs_cart2pol!(locs)

    return locs
end

"""
    import_locs_csd(file_name)

Load channel locations from a CSD file.

# Arguments

- `file_name::String`

# Returns

- `DataFrame`

# See also

`import_locs()`, `load_locs()`
"""
function import_locs_csd(file_name::String)::DataFrame
    # validate
    isfile(file_name) || throw(ArgumentError("$file_name not found."))
    lowercase(splitext(file_name)[2]) == ".csd" ||
        throw(ArgumentError("$file_name is not a CSD file."))

    locs_raw = CSV.read(
        file_name,
        DataFrame;
        skipto = 3,
        delim = ' ',
        header = false,
        ignorerepeated = true,
        stringtype = String,
    )
    DataFrames.rename!(
        locs_raw,
        [:label, :theta_sph, :phi_sph, :radius_sph, :x, :y, :z, :surface],
    )

    clabels = string.(lstrip.(locs_raw[!, :label]))
    x = Float64.(locs_raw[!, :x])
    y = Float64.(locs_raw[!, :y])
    z = Float64.(locs_raw[!, :z])
    radius_sph = Float64.(locs_raw[!, :radius_sph])
    theta_sph = Float64.(locs_raw[!, :theta_sph])
    phi_sph = Float64.(locs_raw[!, :phi_sph])
    n = length(x)

    radius = zeros(n)
    theta = zeros(n)
    for idx = 1:n
        radius[idx], theta[idx] = sph2pol(radius_sph[idx], theta_sph[idx], phi_sph[idx])
    end

    locs = DataFrame(
        :label => clabels,
        :loc_radius => radius,
        :loc_theta => theta,
        :loc_x => x,
        :loc_y => y,
        :loc_z => z,
        :loc_radius_sph => radius_sph,
        :loc_theta_sph => theta_sph,
        :loc_phi_sph => phi_sph,
    )

    return locs
end

"""
    import_locs_geo(file_name)

Load channel locations from a GEO file.

# Arguments

- `file_name::String`

# Returns

- `DataFrame`

# See also

`import_locs()`, `load_locs()`
"""
function import_locs_geo(file_name::String)::DataFrame
    # validate
    isfile(file_name) || throw(ArgumentError("$file_name not found."))
    lowercase(splitext(file_name)[2]) == ".geo" ||
        throw(ArgumentError("$file_name is not a GEO file."))

    raw = readlines(file_name)
    l1 = 0
    l2 = 0
    for idx in eachindex(raw)
        raw[idx] == "View\"\"{" && (l1 = idx + 1)
        raw[idx] == "};" && (l2 = idx - 1)
    end
    entries = raw[(l1 + 1):2:l2]
    n = length(entries)

    clabels = repeat([""], n)
    x = zeros(n)
    y = zeros(n)
    z = zeros(n)
    p = r"(.+)(\(.+\)){(.+)}"
    for idx = 1:n
        m = match(p, entries[idx])
        isnothing(m) &&
            throw(ArgumentError("$file_name: cannot parse line \"$(entries[idx])\"."))
        clabels[idx] = replace(m[3], "\"" => "")
        tmp = replace(replace(m[2], "(" => ""), ")" => "")
        x[idx], y[idx], z[idx] = parse.(Float64, split(tmp, ", "))
    end

    cz_idx = findfirst(isequal("Cz"), clabels)
    !isnothing(cz_idx) && (x .-= x[cz_idx])

    locs = DataFrame(
        :label => clabels,
        :loc_radius => zeros(n),
        :loc_theta => zeros(n),
        :loc_x => x,
        :loc_y => y,
        :loc_z => z,
        :loc_radius_sph => zeros(n),
        :loc_theta_sph => zeros(n),
        :loc_phi_sph => zeros(n),
    )

    locs_cart2sph!(locs)
    locs_cart2pol!(locs)

    return locs
end

"""
    import_locs_mat(file_name; <keyword arguments>)

Load channel locations from a MATLAB MAT file.

# Arguments

- `file_name::String`
- `clean_labels::Bool=true`: normalize channel labels (see `import_recording()`)

# Returns

- `DataFrame`

# See also

`import_locs()`, `load_locs()`
"""
function import_locs_mat(file_name::String; clean_labels::Bool = true)::DataFrame
    # validate
    isfile(file_name) || throw(ArgumentError("$file_name not found."))
    lowercase(splitext(file_name)[2]) == ".mat" ||
        throw(ArgumentError("$file_name is not a MAT file."))

    dataset = matread(file_name)
    x = dataset["Cpos"][1, :]
    y = dataset["Cpos"][2, :]
    clabels = string.(vec(dataset["Cnames"]))

    clean_labels && (clabels = _clean_labels(clabels))

    n = length(clabels)
    locs = DataFrame(
        :label => clabels,
        :loc_radius => zeros(n),
        :loc_theta => zeros(n),
        :loc_x => x,
        :loc_y => y,
        :loc_z => zeros(n),
        :loc_radius_sph => zeros(n),
        :loc_theta_sph => zeros(n),
        :loc_phi_sph => zeros(n),
    )

    locs_cart2sph!(locs)
    locs_cart2pol!(locs)

    return locs
end

"""
    import_locs_txt(file_name)

Load channel locations from a TXT file (spherical theta/phi format).

# Arguments

- `file_name::String`

# Returns

- `DataFrame`

# See also

`import_locs()`, `load_locs()`
"""
function import_locs_txt(file_name::String)::DataFrame
    # validate
    isfile(file_name) || throw(ArgumentError("$file_name not found."))
    lowercase(splitext(file_name)[2]) == ".txt" ||
        throw(ArgumentError("$file_name is not a TXT file."))

    locs_raw = CSV.read(
        file_name,
        DataFrame;
        header = true,
        delim = "\t",
        stringtype = String,
    )
    DataFrames.rename!(locs_raw, [:label, :theta, :phi])

    clabels = string.(lstrip.(locs_raw[!, :label]))
    n = length(clabels)
    theta_sph = Float64.(locs_raw[!, "theta"])
    phi_sph = Float64.(locs_raw[!, "phi"])

    locs = DataFrame(
        :label => clabels,
        :loc_radius => ones(n),
        :loc_theta => copy(theta_sph),
        :loc_x => zeros(n),
        :loc_y => zeros(n),
        :loc_z => zeros(n),
        :loc_radius_sph => ones(n),
        :loc_theta_sph => theta_sph,
        :loc_phi_sph => phi_sph,
    )

    locs_sph2cart!(locs)
    locs_swapxy!(locs; polar = false, cart = true, spherical = false)
    locs_rotx!(locs; a = 90, polar = false, cart = true, spherical = false)

    q1 = locs[!, :loc_x] .>= 0 .&& locs[!, :loc_y] .>= 0
    q2 = locs[!, :loc_x] .< 0 .&& locs[!, :loc_y] .>= 0
    q3 = locs[!, :loc_x] .< 0 .&& locs[!, :loc_y] .< 0
    q4 = locs[!, :loc_x] .>= 0 .&& locs[!, :loc_y] .< 0

    locs[q1, :loc_x] .= -locs[q1, :loc_x]
    locs[q2, :loc_x] .= -locs[q2, :loc_x]
    locs[q2, :loc_y] .= -locs[q2, :loc_y]
    locs[q3, :loc_x] .= -locs[q3, :loc_x]
    locs[q3, :loc_y] .= -locs[q3, :loc_y]
    locs[q4, :loc_x] .= -locs[q4, :loc_x]

    locs_cart2sph!(locs)
    locs_sph2pol!(locs)

    return locs
end

"""
    import_locs_dat(file_name)

Load channel locations from a DAT file.

# Arguments

- `file_name::String`

# Returns

- `DataFrame`

# See also

`import_locs()`, `load_locs()`
"""
function import_locs_dat(file_name::String)::DataFrame
    # validate
    isfile(file_name) || throw(ArgumentError("$file_name not found."))
    lowercase(splitext(file_name)[2]) == ".dat" ||
        throw(ArgumentError("$file_name is not a DAT file."))

    locs_raw = CSV.read(
        file_name,
        DataFrame;
        ignorerepeated = true,
        delim = ' ',
        stringtype = String,
        header = 0,
    )

    # detect column layout from number of columns and type of column 2
    colnames = if ncol(locs_raw) == 4
        typeof(locs_raw[!, 2]) == Vector{String} ?
        ["channel", "labels", "x", "y"] : ["channel", "x", "y", "z"]
    elseif ncol(locs_raw) == 5
        ["channel", "labels", "x", "y", "z"]
    else
        throw(
            ArgumentError(
                "$file_name has $(ncol(locs_raw)) columns; expected 4 or 5.",
            ),
        )
    end

    DataFrames.rename!(locs_raw, colnames)
    clabels =
        "labels" in colnames ?
        string.(lstrip.(locs_raw[!, "labels"])) : string.(locs_raw[!, "channel"])

    n = length(clabels)
    x = "x" in colnames ? Float64.(locs_raw[!, "x"]) : zeros(n)
    y = "y" in colnames ? Float64.(locs_raw[!, "y"]) : zeros(n)
    z = "z" in colnames ? Float64.(locs_raw[!, "z"]) : zeros(n)
    theta = "theta" in colnames ? Float64.(locs_raw[!, "theta"]) : zeros(n)
    radius = "radius" in colnames ? Float64.(locs_raw[!, "radius"]) : zeros(n)
    radius_sph = "sph_radius" in colnames ? Float64.(locs_raw[!, "sph_radius"]) : zeros(n)
    theta_sph = "sph_theta" in colnames ? Float64.(locs_raw[!, "sph_theta"]) : zeros(n)
    phi_sph = "sph_phi" in colnames ? Float64.(locs_raw[!, "sph_phi"]) : zeros(n)

    locs = DataFrame(
        :label => clabels,
        :loc_radius => radius,
        :loc_theta => theta,
        :loc_x => x,
        :loc_y => y,
        :loc_z => z,
        :loc_radius_sph => radius_sph,
        :loc_theta_sph => theta_sph,
        :loc_phi_sph => phi_sph,
    )

    locs_center!(locs; polar = false, spherical = false)
    locs_cart2pol!(locs)
    locs_cart2sph!(locs)

    return locs
end

"""
    import_locs_asc(file_name)

Load channel locations from an ASC file.

# Arguments

- `file_name::String`

# Returns

- `DataFrame`

# See also

`import_locs()`, `load_locs()`
"""
function import_locs_asc(file_name::String)::DataFrame
    # validate
    isfile(file_name) || throw(ArgumentError("$file_name not found."))
    lowercase(splitext(file_name)[2]) == ".asc" ||
        throw(ArgumentError("$file_name is not an ASC file."))

    buffer = readlines(file_name)
    Base.filter!(l -> !startswith(l, ';'), buffer) # remove comments

    label_lines = Base.filter(l -> startswith(l, '#'), buffer)
    clabels = [m[1] for m in match.(r"\#.+ (.+)", label_lines)]
    n = length(clabels)

    data_lines = buffer[(n + 1):(2 * n)]
    locs_mat = zeros(n, 4)
    re =
        r"([0-9]+ +)([0-9]+ +)(-?[0-9]+\.[0-9]+ +)(-?[0-9]+\.[0-9]+ +)(-?[0-9]+\.[0-9]+ +)(-?[0-9]+\.[0-9]+)"
    for (idx, m) in enumerate(match.(re, data_lines))
        isnothing(m) &&
            throw(ArgumentError("$file_name: cannot parse line \"$(data_lines[idx])\"."))
        locs_mat[idx, 1] = parse(Float64, strip(m[3]))
        locs_mat[idx, 2] = parse(Float64, strip(m[4]))
        locs_mat[idx, 3] = parse(Float64, strip(m[5]))
        locs_mat[idx, 4] = parse(Float64, strip(m[6]))
    end

    locs = DataFrame(
        :label => clabels,
        :loc_radius => zeros(n),
        :loc_theta => zeros(n),
        :loc_x => locs_mat[:, 1],
        :loc_y => locs_mat[:, 2],
        :loc_z => zeros(n),
        :loc_radius_sph => zeros(n),
        :loc_theta_sph => zeros(n),
        :loc_phi_sph => zeros(n),
    )

    locs_center!(locs; polar = false, spherical = false)
    locs_flipy!(locs)
    locs_cart2pol!(locs)
    locs_cart2sph!(locs)

    return locs
end

"""
    import_locs_csv(file_name)

Load channel locations from a NeuroAnalyzer standard CSV file.

# Arguments

- `file_name::String`

# Returns

- `DataFrame`

# See also

`import_locs()`, `load_locs()`
"""
function import_locs_csv(file_name::String)::DataFrame
    # validate
    isfile(file_name) || throw(ArgumentError("$file_name not found."))
    lowercase(splitext(file_name)[2]) == ".csv" ||
        throw(ArgumentError("$file_name is not a CSV file."))

    locs = CSV.read(
        file_name,
        DataFrame;
        header = true,
        delim = ",",
        stringtype = String,
    )

    expected = [
        "label", "loc_radius", "loc_theta", "loc_x", "loc_y", "loc_z",
        "loc_radius_sph", "loc_theta_sph", "loc_phi_sph",
    ]
    # columns may be in any order (extra columns are ignored)
    all(in(names(locs)), expected) ||
        throw(
            ArgumentError(
                "$file_name is not a NeuroAnalyzer locs CSV file. " *
                "Expected columns: $(Base.join(expected, ", ")).",
            ),
        )
    locs = locs[:, expected]
    locs[!, :label] = string.(locs[!, :label])

    return locs
end

"""
    import_locs_elp(file_name)

Load channel locations from a BESA spherical electrode file (`.elp`).

Each line contains an optional channel type (`EEG`, `MEG`, `POL`, …), the label and the spherical coordinates of BESA in degrees: `theta`, the angle from the vertex (Cz), positive for the right hemisphere and negative for the left one, and `phi`, the angle in the horizontal plane from the right (T8) towards the front (`Fpz`: theta = 90, phi = 90). The positions are on the unit sphere: `x = sin(theta) cos(phi)` (right), `y = sin(theta) sin(phi)` (front), `z = cos(theta)` (up). Apostrophes of BESA labels (e.g. `Fpz'`) are removed. Polhemus/KIT `.elp` files (digitized points) are not BESA files.

# Arguments

- `file_name::String`

# Returns

- `DataFrame`

# See also

`import_locs()`, `load_locs()`
"""
function import_locs_elp(file_name::String)::DataFrame
    # validate
    isfile(file_name) || throw(ArgumentError("$file_name not found."))
    lowercase(splitext(file_name)[2]) == ".elp" ||
        throw(ArgumentError("$file_name is not an ELP file."))

    clabels = String[]
    theta = Float64[]
    phi = Float64[]
    for l in readlines(file_name)
        w = split(strip(l))
        isempty(w) && continue
        (startswith(w[1], "%") || startswith(w[1], "//")) && throw(
            ArgumentError("$file_name is not a BESA .elp file."),
        )
        # optional channel type before the label
        i = length(w) >= 4 && tryparse(Float64, w[2]) === nothing ? 2 : 1
        length(w) >= i + 2 || throw(
            ArgumentError(
                "$file_name is not a BESA .elp file (line \"$l\": label, theta and phi expected).",
            ),
        )
        t = tryparse(Float64, w[i + 1])
        p = tryparse(Float64, w[i + 2])
        (isnothing(t) || isnothing(p)) &&
            throw(ArgumentError("$file_name is not a BESA .elp file (line \"$l\")."))
        push!(clabels, replace(String(w[i]), "'" => ""))
        push!(theta, t)
        push!(phi, p)
    end
    isempty(clabels) && throw(ArgumentError("$file_name contains no channels."))

    n = length(clabels)
    locs = DataFrame(
        :label => clabels,
        :loc_radius => zeros(n),
        :loc_theta => zeros(n),
        :loc_x => sind.(theta) .* cosd.(phi),
        :loc_y => sind.(theta) .* sind.(phi),
        :loc_z => cosd.(theta),
        :loc_radius_sph => zeros(n),
        :loc_theta_sph => zeros(n),
        :loc_phi_sph => zeros(n),
    )
    locs_cart2sph!(locs)
    locs_cart2pol!(locs)

    return locs
end

"""
    import_locs_egi(file_name)

Load channel locations from an EGI sensor coordinates file (`coordinates.xml`, a part of the MFF recordings of Net Station; digitized or average positions of the sensor net).

The positions are in cm, x towards the right ear, y towards the nose, z up. The labels are the same as in `import_egi()`: the names of the sensors or, for sensors without a name, `E1`, `E2`, …; the vertex reference is `VREF`. The fiducials of the file (nasion, left and right periauricular points) are not channels, use `import_landmarks()` to load them. `import_egi()` loads the positions together with the recording.

# Arguments

- `file_name::String`

# Returns

- `DataFrame`

# See also

`import_locs()`, `load_locs()`
"""
function import_locs_egi(file_name::String)::DataFrame
    # validate
    isfile(file_name) || throw(ArgumentError("$file_name not found."))
    lowercase(splitext(file_name)[2]) == ".xml" ||
        throw(ArgumentError("$file_name is not an XML file."))

    # EEG (type 0) and reference (type 1) sensors
    s = Base.filter(c -> c.type in ("0", "1"), _egi_coordinates(file_name))
    clabels = String[_mff_sensor_label(c) for c in s]
    allunique(clabels) ||
        throw(ArgumentError("$file_name: names of the sensors are not unique."))
    locs = _mff_locs_table(clabels, NTuple{3, Float64}[(c.x, c.y, c.z) for c in s])
    DataFrames.nrow(locs) > 0 ||
        throw(ArgumentError("$file_name contains no sensor positions."))
    no_pos = setdiff(clabels, locs[!, :label])
    isempty(no_pos) ||
        _warn("Sensor$(_pl(no_pos)) without a position: $(Base.join(no_pos, ", ")).")

    return locs
end
