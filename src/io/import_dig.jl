export import_dig

# FIFF digitization point kinds (FIFFV_POINT_*)
const _FIFF_DIG_KIND = Dict(1 => "cardinal", 2 => "hpi", 3 => "eeg", 4 => "extra")

"""
    import_dig(file_name)

Load the digitized points of a FIFF file (raw, epochs, evoked or MNE-Python digitization files, e.g. `*-dig.fif`, `*-fiducials.fif`) or of a Curry recording (see `import_curry()`) and return them as a DataFrame with columns:

- `:label`: `"nasion"`, `"lpa"`, `"rpa"` (anatomical landmarks), `"hpi_<n>"` (HPI coils), `"eeg_<n>"` (EEG electrodes; `"eeg_0"`: reference), `"extra_<n>"` (head shape points)
- `:kind`: `"cardinal"`, `"hpi"`, `"eeg"`, `"extra"`
- `:x`, `:y`, `:z`: coordinates (mm)

The coordinate frame is stored in the metadata of the DataFrame (`landmarks_frame()`): `:head` (digitization of a measurement, head frame of the landmarks) or `:tkr` (MRI fiducials, MRI surface RAS); Curry: `:head` or `:unknown` (see `import_landmarks()`). The head shape points (`"hpi"`, `"eeg"`, `"extra"`) and landmarks are used by `coregister()`.

# Arguments

- `file_name::String`: name of the file to load (`.fif`, `.fif.gz`, or any file of a Curry recording)

# Returns

- `DataFrame`

# See also

`coregister()`, `import_landmarks()`, `head_frame()`
"""
function import_dig(file_name::String)::DataFrame
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    curry = _curry_files(file_name)
    isnothing(curry) || return _curry_import_dig(file_name, curry)
    _is_fiff_name(file_name) ||
        throw(
            ArgumentError(
                "$file_name is not a FIFF file (.fif, .fif.gz) or a Curry recording.",
            ),
        )

    _, _, _, fo = _fiff_read_tags(file_name; skip = ["data_buffer"])
    lbl = String[]
    kind = String[]
    pos = Vector{Float64}[]
    # digitization (isotrak block); other blocks hold e.g. fitted HPI coil positions (hpi_result)
    dp = _fiff_getall(fo, "dig_point"; block = "isotrak")
    isempty(dp) && (dp = _fiff_getall(fo, "dig_point"))
    for d in dp
        d isa Tuple && length(d) >= 5 && haskey(_FIFF_DIG_KIND, d[1]) || continue
        k = _FIFF_DIG_KIND[d[1]]
        l = k == "cardinal" ? get(_FIFF_CARDINAL, d[2], "cardinal_$(d[2])") : "$(k)_$(d[2])"
        push!(lbl, l)
        push!(kind, k)
        push!(pos, 1000 .* [d[3], d[4], d[5]])
    end
    isempty(lbl) && throw(ArgumentError("$file_name contains no digitized points."))
    cf = _fiff_get(fo, "mne_coord_frame"; block = "isotrak")
    cf isa AbstractArray && (cf = isempty(cf) ? nothing : first(cf))
    frame = isnothing(cf) ? :head : get(_FIFF_FRAMES, Int(cf), :unknown)

    return _dig_table(file_name, "FIFF", lbl, kind, pos, frame)
end

# table of the digitized points
function _dig_table(
    file_name::String,
    file_type::String,
    lbl::Vector{String},
    kind::Vector{String},
    pos::Vector{Vector{Float64}},
    frame::Symbol,
)::DataFrame
    m = permutedims(reduce(hcat, pos))
    df =
        DataFrame(:label => lbl, :kind => kind, :x => m[:, 1], :y => m[:, 2], :z => m[:, 3])
    DataFrames.metadata!(df, "frame", frame; style = :note)
    DataFrames.metadata!(df, "file_name", file_name; style = :note)
    DataFrames.metadata!(df, "file_type", file_type; style = :note)
    _info(
        "Imported: $(length(lbl)) digitized points (" *
        join(["$k: $(count(==(k), kind))" for k in unique(kind)], ", ") *
        "), frame: $frame",
    )
    return df
end

# Curry: landmarks, HPI coils, head shape points and electrodes
function _curry_import_dig(file_name::String, f::NamedTuple)::DataFrame
    d = _curry_dig(f.lab)
    par = _curry_sections(f.par)
    ch = _curry_channels(
        par,
        f.par == f.lab ? par : _curry_sections(f.lab),
        _curry_parameters(f.par, par).ch_n,
    )
    el = [_curry_ras(c.pos) for c in ch if c.group === :eeg && all(isfinite, c.pos)]
    isempty(d.label) && isempty(el) &&
        throw(ArgumentError("$file_name contains no digitized points."))
    return _dig_table(
        file_name, "Curry",
        [d.label; ["eeg_$i" for i in eachindex(el)]],
        [d.kind; fill("eeg", length(el))],
        [d.pos; el],
        d.frame,
    )
end
