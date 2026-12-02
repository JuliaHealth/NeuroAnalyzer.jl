export import_dig

# FIFF digitization point kinds (FIFFV_POINT_*)
const _FIFF_DIG_KIND = Dict(1 => "cardinal", 2 => "hpi", 3 => "eeg", 4 => "extra")

"""
    import_dig(file_name)

Load the digitized points of a FIFF file (raw, epochs, evoked or MNE-Python digitization files, e.g. `*-dig.fif`, `*-fiducials.fif`) and return them as a DataFrame with columns:

- `:label`: `"nasion"`, `"lpa"`, `"rpa"` (anatomical landmarks), `"hpi_<n>"` (HPI coils), `"eeg_<n>"` (EEG electrodes; `"eeg_0"`: reference), `"extra_<n>"` (head shape points)
- `:kind`: `"cardinal"`, `"hpi"`, `"eeg"`, `"extra"`
- `:x`, `:y`, `:z`: coordinates (mm)

The coordinate frame is stored in the metadata of the DataFrame (`landmarks_frame()`): `:head` (digitization of a measurement, head frame of the landmarks) or `:tkr` (MRI fiducials, MRI surface RAS). The head shape points (`"hpi"`, `"eeg"`, `"extra"`) and landmarks are used by `coregister()`.

# Arguments

- `file_name::String`: name of the file to load (`.fif`)

# Returns

- `DataFrame`
"""
function import_dig(file_name::String)::DataFrame
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    lowercase(splitext(file_name)[2]) in (".fif", ".fiff") ||
        throw(ArgumentError("$file_name is not a FIFF file (.fif)."))

    _, _, _, fo = _fiff_read_tags(file_name)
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

    m = permutedims(reduce(hcat, pos))
    df = DataFrame(:label => lbl, :kind => kind, :x => m[:, 1], :y => m[:, 2], :z => m[:, 3])
    DataFrames.metadata!(df, "frame", frame; style = :note)
    DataFrames.metadata!(df, "file_name", file_name; style = :note)
    DataFrames.metadata!(df, "file_type", "FIFF"; style = :note)
    _info(
        "Imported: $(length(lbl)) digitized points (" *
        join(["$k: $(count(==(k), kind))" for k in unique(kind)], ", ") * "), frame: $frame",
    )
    return df
end
