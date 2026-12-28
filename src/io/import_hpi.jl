export import_hpi
export hpi_dev_head

"""
    import_hpi(file_name; <keyword arguments>)

Load the head position indicator (HPI) coils of a MEG recording (FIFF, Neuromag/MEGIN; Curry, Compumedics): the positions of the coils digitized on the head (head frame) and fitted from the MEG signals at the start of the recording (device frame), as used by the acquisition software to compute the device → head transform (`hpi_dev_head()`; stored transform of FIFF files: `import_trans(file_name; from = :device, to = :head)`).

Curry recordings (see `import_curry()`) store any number of measurements in the `.hpi` file; the sample of the chosen one is stored in the metadata of the DataFrame (`"sample"`: sample of the original acquisition, which may differ from the samples of a processed file).

# Arguments

- `file_name::String`: name of the file to load (`.fif`, `.fif.gz`, or any file of a Curry recording)
- `measurement::Int64=1`: Curry: number of the measurement

# Returns

- `DataFrame`: one row per fitted coil: `:coil` (number of the fitted coil), `:label` (digitized point, `"hpi_<n>"`, see `import_dig()`), `:x`, `:y`, `:z` (digitized position, head frame, mm), `:dev_x`, `:dev_y`, `:dev_z` (fitted position, device frame, mm), `:goodness` (goodness of fit of the coil, 0-1), `:used` (coil used for the device → head transform); Curry: `:goodness` is `NaN` (not stored) and the additional column `:deviation` is the deviation of the fit, as in the file

# See also

`hpi_dev_head()`, `import_fiff()`

# Examples

```julia
hpi = import_hpi("raw.fif")
# device → head transform and the errors of the coils
d = hpi_dev_head(hpi)
```
"""
function import_hpi(file_name::String; measurement::Int64 = 1)::DataFrame
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    curry = _curry_files(file_name)
    if !isnothing(curry)
        df = _curry_hpi_table(curry, measurement)
        _info(
            "Imported: $(DataFrames.nrow(df)) HPI coils ($(count(df.used)) used), sample: $(DataFrames.metadata(df, "sample"))",
        )
        return df
    end
    _is_fiff_name(file_name) ||
        throw(
            ArgumentError(
                "$file_name is not a FIFF file (.fif, .fif.gz) or a Curry recording.",
            ),
        )
    measurement == 1 || throw(
        ArgumentError(
            "FIFF files store one measurement of the HPI coils (measurement = 1).",
        ),
    )

    _, _, _, fo = _fiff_read_tags(file_name; skip = ["data_buffer"])
    # fitted coils (device frame) and their match with the digitized points
    fitted = filter(
        d -> d isa Tuple && length(d) >= 5 && d[1] == 2,
        _fiff_getall(fo, "dig_point"; block = "hpi_result"),
    )
    isempty(fitted) &&
        throw(ArgumentError("$file_name contains no fitted HPI coils (hpi_result)."))
    order = _fiff_vec(_fiff_get(fo, "hpi_digitization_order"; block = "hpi_result"))
    used = _fiff_vec(_fiff_get(fo, "hpi_coils_used"; block = "hpi_result"))
    good = _fiff_vec(_fiff_get(fo, "hpi_fit_goodness"; block = "hpi_result"))
    # digitized coils (head frame)
    dig = Dict(
        d[2] => 1000 .* [d[3], d[4], d[5]] for
        d in _fiff_getall(fo, "dig_point"; block = "isotrak") if d isa Tuple && d[1] == 2
    )
    isempty(dig) && throw(ArgumentError("$file_name contains no digitized HPI coils."))

    n = length(fitted)
    length(order) == n || (order = [d[2] for d in fitted])
    rows = [
        (
            coil = i,
            label = "hpi_$(order[i])",
            head = get(dig, Int(order[i]), fill(NaN, 3)),
            dev = 1000 .* [fitted[i][3], fitted[i][4], fitted[i][5]],
            goodness = length(good) == n ? Float64(good[i]) : NaN,
            used = isempty(used) || i in used,
        ) for i = 1:n
    ]
    df = DataFrame(
        :coil => [r.coil for r in rows],
        :label => [r.label for r in rows],
        :x => [r.head[1] for r in rows],
        :y => [r.head[2] for r in rows],
        :z => [r.head[3] for r in rows],
        :dev_x => [r.dev[1] for r in rows],
        :dev_y => [r.dev[2] for r in rows],
        :dev_z => [r.dev[3] for r in rows],
        :goodness => [r.goodness for r in rows],
        :used => [r.used for r in rows],
    )
    _info("Imported: $n HPI coils ($(count(df.used)) used)")
    return df
end

"""
    hpi_dev_head(hpi; <keyword arguments>)

Fit the device → head transform of a MEG recording from the HPI coils (`import_hpi()`): the rigid transform that moves the coil positions fitted from the MEG signals (device frame) to their digitized positions (head frame). The transform places the MEG sensors in the head frame of the digitized landmarks (and, with the head → MRI transform of the coregistration, on the MRI).

# Arguments

- `hpi::DataFrame`: HPI coils (`import_hpi()`)
- `used::Bool=true`: use only the coils marked as used (coils with a large fit error were rejected by the acquisition software); `false`: all coils

# Returns

Named tuple:

- `T::Matrix{Float64}`: 4×4 transform (mm) from the device frame to the head frame
- `error::Vector{Float64}`: distance (mm) between the transformed fitted position and the digitized position of each coil (all coils)

# See also

`import_hpi()`
"""
function hpi_dev_head(
    hpi::DataFrame;
    used::Bool = true,
)::@NamedTuple{T::Matrix{Float64}, error::Vector{Float64}}
    all(c -> c in names(hpi), ("x", "y", "z", "dev_x", "dev_y", "dev_z", "used")) ||
        throw(ArgumentError("hpi must have the columns of import_hpi()."))
    sel = used ? hpi.used : trues(DataFrames.nrow(hpi))
    sel = sel .& [all(isfinite, (r.x, r.y, r.z)) for r in eachrow(hpi)]
    count(sel) >= 3 || throw(ArgumentError("At least 3 HPI coils are needed."))
    dev = Float64.(Matrix(hpi[:, [:dev_x, :dev_y, :dev_z]]))
    head = Float64.(Matrix(hpi[:, [:x, :y, :z]]))
    T = _coreg_fit(dev[sel, :], head[sel, :], ones(count(sel)))
    err = LinearAlgebra.norm.(eachrow(_apply_transform(T, dev) .- head))
    _info("HPI coils: device → head fit error $(join(round.(err; digits = 2), ", ")) mm")
    return (T = T, error = err)
end
