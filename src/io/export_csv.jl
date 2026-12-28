export export_csv

"""
    export_csv(obj; <keyword arguments>)

Export a `NeuroAnalyzer.NEURO` object to CSV (and optional sidecar files).

The primary signal data is always written to `file_name` (time × channels; the first column is the time in ms, the format read by `import_csv()`). When the corresponding flag is `true`, companion files are created next to it using the same base name:

|       Option      |       Output file       |
| ----------------- | ----------------------- |
| `header=true`     | `<base>_header.txt`     |
| `epoch_time=true` | `<base>_epoch_time.csv` |
| `markers=true`    | `<base>_markers.csv`    |
| `locs=true`       | `<base>_locs.csv`       |
| `history=true`    | `<base>_history.txt`    |

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `file_name::String`: path of the primary output CSV file
- `names::Bool=true`: write channel names as the CSV header row
- `header::Bool=false`: export subject and recording metadata and notes to a sidecar text file
- `epoch_time::Bool=false`: export per-epoch time points to a sidecar CSV
- `markers::Bool=false`: export event markers to a sidecar CSV (skipped when the markers table is empty)
- `locs::Bool=false`: export channel locations to a sidecar CSV (skipped when the locations table is empty)
- `history::Bool=false`: export processing history to a sidecar text file (skipped when history is empty)
- `overwrite::Bool=false`: allow overwriting existing files; throws `ArgumentError` otherwise

# Returns

- `Nothing`

# See also

`export_edf()`, `export_bdf()`, `export_bv()`, `export_fiff()`, `export_recording()`, `export_bids()`, `import_csv()`

# Examples

```julia
export_csv(eeg; file_name = "eeg.csv", header = true, epoch_time = true)
```
"""
function export_csv(
    obj::NA.NEURO;
    file_name::String,
    names::Bool = true,
    header::Bool = false,
    epoch_time::Bool = false,
    markers::Bool = false,
    locs::Bool = false,
    history::Bool = false,
    overwrite::Bool = false,
)::Nothing
    # internal guard: throw if the file already exists and overwriting is not permitted
    # defined once here to avoid repeating the condition
    check_overwrite(path) =
        isfile(path) && !overwrite &&
        throw(
            ArgumentError(
                "File $path already exists; use overwrite=true to overwrite.",
            ),
        )

    # derive ALL companion paths upfront from the original base name
    base = replace(file_name, r"\.csv$"i => "")
    header_file = base * "_header.txt"
    epoch_time_file = base * "_epoch_time.csv"
    markers_file = base * "_markers.csv"
    locs_file = base * "_locs.csv"
    history_file = base * "_history.txt"

    # check every output file before writing anything, so that a refused
    # companion file does not leave a partially exported set behind
    check_overwrite(file_name)
    header && check_overwrite(header_file)
    epoch_time && check_overwrite(epoch_time_file)
    markers && DataFrames.nrow(obj.markers) > 0 && check_overwrite(markers_file)
    locs && DataFrames.nrow(obj.locs) > 0 && check_overwrite(locs_file)
    history && !isempty(obj.history) && check_overwrite(history_file)

    # ------------------------------------------------------------------ #
    # signal data                                                        #
    # ------------------------------------------------------------------ #

    # flatten epochs: (channels × samples × epochs) → (channels × total_samples)
    # `reshape` returns a view here (no copy), so this is allocation-free.
    n_ch, n_s, n_ep = size(obj.data)
    flat = reshape(obj.data, n_ch, n_s * n_ep)

    # prepend the global time axis (in ms, as expected by import_csv()); transpose so rows correspond to time points
    col_names = vcat("time", labels(obj))
    df = DataFrame(
        [[obj.time_pts .* 1000]; [flat[i, :] for i = 1:n_ch]],
        col_names;
        copycols = false,
    )
    CSV.write(file_name, df; header = names)

    # ------------------------------------------------------------------ #
    # metadata header                                                    #
    # ------------------------------------------------------------------ #
    if header
        check_overwrite(header_file)
        open(header_file, "w") do f
            # write key-value pairs from all three metadata sections
            for section in (obj.header.subject, obj.header.recording)
                for (key, value) in section
                    println(f, key, ": ", value)
                end
            end
            return isempty(obj.header.notes) || println(f, "notes: ", obj.header.notes)
        end
    end

    # ------------------------------------------------------------------ #
    # epoch time points                                                  #
    # ------------------------------------------------------------------ #
    if epoch_time
        check_overwrite(epoch_time_file)
        CSV.write(epoch_time_file, DataFrame(; epoch_time = obj.epoch_time))
    end

    # ------------------------------------------------------------------ #
    # event markers                                                      #
    # ------------------------------------------------------------------ #
    if markers && DataFrames.nrow(obj.markers) > 0
        check_overwrite(markers_file)
        CSV.write(markers_file, obj.markers)
    end

    # ------------------------------------------------------------------ #
    # channel locations                                                  #
    # ------------------------------------------------------------------ #
    if locs && DataFrames.nrow(obj.locs) > 0
        check_overwrite(locs_file)
        CSV.write(locs_file, obj.locs)
    end

    # ------------------------------------------------------------------ #
    # processing history                                                 #
    # ------------------------------------------------------------------ #
    if history && !isempty(obj.history)
        check_overwrite(history_file)
        open(history_file, "w") do f
            for entry in obj.history
                println(f, entry)
            end
        end
    end

    return nothing
end
