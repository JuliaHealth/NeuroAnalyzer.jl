export import_erpset

"""
    import_erpset(file_name; <keyword arguments>)

Import an ERPset of ERPLAB (`.erp`): the averages of its bins, each as an averaged object (data type `"avg"`, the average is its only epoch), e.g. for `plot_avg()`, `avg_measures()` or `avg_diff()`.

The name of the bin (its description) is the condition of the average (`obj.epochs.condition`); the number of accepted epochs is stored in the header (`obj.header.recording[:nave]`), also the numbers of rejected and invalid epochs (in the notes). The channel locations, the reference, the subject and the history of the ERPset are imported as from EEGLAB datasets (`import_set()`).

# Arguments

- `file_name::String`: name of the file to load
- `bin::Union{Nothing, Int64, String, Vector{Int64}, Vector{String}}=nothing`: number(s) or name(s) of the bins to import; `nothing`: all bins
- `sem::Bool=false`: if `true`, import the standard errors of the averages (`ERP.binerror`) instead of the averages; ERPLAB does not calculate them for bins made from other bins, e.g. difference waves (such bins are skipped)
- `detect_type::Bool=true`: detect channel type based on its label
- `clean_labels::Bool=true`: normalize channel labels (see `import_recording()`)
- `line_frequency::Real=50`: power line frequency in Hz (50 or 60; not stored in the file), saved in the header (`obj.header.recording[:line_frequency]`)

# Returns

- `Vector{NeuroAnalyzer.NEURO}`: one object for each bin

# Notes

- Bins made from other bins: ERPLAB stores the sum of the numbers of their epochs, also for difference waves (`avg_diff()` calculates the number of epochs of an average with the same noise).
- The names of the bins are the same as in `import_bins()`: `";"` is replaced by `","`, a bin without a description is `"bin 1"` etc., and the number of the bin is added to repeated names.
- ERPsets converted to current source density: the channel type is `"csd"`. Their unit depends on the head radius used in ERPLAB, which is not stored in the file (μV/m² for 1, μV/cm² for 10, the default).
- Not supported: ERPsets with spectra (`ERP.datatype`: `"EFFT"`, `"TFFT"`).

# See also

`import_set()`, `import_bins()`, `import_markers()`, `avg_diff()`, `avg_combine()`, `plot_avg()`

# References

1. https://github.com/ucdavis/erplab/wiki

# Examples

```julia
a = import_erpset("subject1.erp")
# names of the bins
[x.epochs.condition[1] for x in a]
# difference wave
d = avg_diff(a[1], a[2])
# standard errors of the first bin
se = import_erpset("subject1.erp"; bin = 1, sem = true)[1]
```
"""
function import_erpset(
    file_name::String;
    bin::Union{Nothing, Int64, String, Vector{Int64}, Vector{String}} = nothing,
    sem::Bool = false,
    detect_type::Bool = true,
    clean_labels::Bool = true,
    line_frequency::Real = 50,
)::Vector{NA.NEURO}
    # validate
    line_frequency > 0 || throw(ArgumentError("line_frequency must be > 0."))
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    detect_format(file_name) === :erplab ||
        throw(ArgumentError("$file_name is not an ERPset of ERPLAB."))
    erp = _matread(file_name)
    erp = get(erp, "ERP", erp)
    erp isa AbstractDict && all(in(keys(erp)), ("bindata", "srate", "xmin")) ||
        throw(ArgumentError("$file_name does not contain an ERPset (ERP structure)."))
    data_type = uppercase(_set_id(get(erp, "datatype", "")))
    data_type in ("EFFT", "TFFT") && throw(
        ArgumentError("$file_name contains spectra ($data_type), which are not supported."),
    )

    # channels × samples × bins
    data = _erpset_array(erp["bindata"])
    isempty(data) && throw(ArgumentError("$file_name contains no bins."))
    ch_n, n, bin_n = size(data)
    names = _elist_names(
        _erpset_descr(get(erp, "bindescr", nothing), bin_n), [Int64[]],
    )
    sel = _erpset_bins(bin, names, file_name)
    if sem
        data = _erpset_array(get(erp, "binerror", nothing))
        no_se = isempty(data) ? sel : [k for k in sel if all(iszero, @view(data[:, :, k]))]
        sel = setdiff(sel, no_se)
        isempty(sel) &&
            throw(ArgumentError("$file_name contains no standard errors of these bins."))
        isempty(no_se) ||
            _warn("Bins without standard errors skipped: $(join(names[no_se], "; "))")
    end

    sampling_rate = round(Int64, erp["srate"])
    epoch_time = _time_axis(n, sampling_rate; t0 = Float64(erp["xmin"]))
    time_pts = _time_axis(n, sampling_rate)

    # channels
    chanlocs = _set_struct(get(erp, "chanlocs", nothing))
    has_ch =
        !isnothing(chanlocs) && !isempty(keys(chanlocs)) && haskey(chanlocs, "labels") &&
        length(chanlocs["labels"]) == ch_n
    clabels =
        has_ch ? [_set_id(l) for l in vec(chanlocs["labels"])] : ["ch_$k" for k = 1:ch_n]
    clabels = clean_labels ? _clean_labels(clabels) : clabels
    ch_type = detect_type ? _set_channel_types(clabels, "eeg") : fill("eeg", ch_n)
    if data_type == "CSD"
        ch_type[ch_type .== "eeg"] .= "csd"
        _warn(
            "The unit of the current source density is not stored in the file: μV/m² assumed",
        )
    end
    # as in EEGLAB datasets, all channels are in μV
    units, _ = _resolve_units(fill("μV", ch_n), ch_type)
    units[ch_type .== "csd"] .= "μV/m²"
    locs = has_ch ? _set_locs(chanlocs, clabels) : _initialize_locs()
    # (EEGLAB axes: x towards the nose)
    DataFrames.nrow(locs) > 0 && _locs_swapxy!(locs)

    trials = get(erp, "ntrials", nothing)
    count_ep(field, k) = begin
        v = trials isa AbstractDict ? _set_vec(get(trials, field, Any[])) : Any[]
        k <= length(v) && v[k] isa Real && isfinite(v[k]) ? round(Int64, v[k]) : 0
    end
    history = get(erp, "history", "")
    history = history isa AbstractArray ? string.(vec(history)) : [string(history)]
    history = [
        String(strip(l)) for h in history for l in split(h, '\n') if !isempty(strip(l))
    ]

    objs = map(sel) do k
        s = _create_subject(;
            id = _set_id(get(erp, "subject", "")),
            first_name = "", middle_name = "", last_name = "",
            handedness = "", head_circumference = -1, nasion_inion = -1,
            tragus_tragus = -1, weight = -1, height = -1,
        )
        r = _create_recording_eeg(;
            data_type = "avg",
            file_name = file_name,
            file_type = "ERPLAB",
            recording = _set_id(get(erp, "erpname", "")),
            recording_date = "",
            recording_time = "",
            channel_type = copy(ch_type),
            channel_order = _sort_channels(ch_type),
            reference = _set_ref(erp),
            clabels = copy(clabels),
            transducers = fill("", ch_n),
            units = copy(units),
            prefiltering = fill("", ch_n),
            line_frequency = line_frequency,
            sampling_rate = sampling_rate,
            gain = ones(ch_n),
            bad_channels = zeros(Bool, ch_n),
        )
        r[:nave] = count_ep("accepted", k)
        hdr = _create_header(;
            subject = s,
            recording = r,
            notes = _header_notes(
                "Type of the average" => sem ? "standard error" : "",
                "Averaged epochs" => r[:nave] > 0 ? r[:nave] : "",
                "Rejected epochs" => count_ep("rejected", k),
                "Invalid epochs" => count_ep("invalid", k),
            ),
        )
        markers = DataFrame(
            :type => String[], :start => Float64[], :length => Float64[],
            :value => String[], :channel => Vector{String}[],
        )
        obj = NA.NEURO(
            hdr, copy(history), markers, copy(locs), copy(time_pts),
            copy(epoch_time),
            data[:, :, k:k],
        )
        obj.epochs[!, :condition] = [names[k]]
        obj.epochs[!, :onset] .= NaN
        if DataFrames.nrow(locs) > 0
            _set_locs_coord!(obj, "EEGLAB", "")
        else
            _initialize_locs!(obj)
        end
        return obj
    end

    _info(
        "Imported: $(length(objs)) $(sem ? "standard error" : "average")$(_pl(length(objs))) ($ch_n × $n; $(join(names[sel], "; ")))",
    )

    return objs
end

# array of the ERPset: channels × samples × bins (one bin: a matrix)
_erpset_array(x)::Array{Float64, 3} =
    x isa AbstractArray{<:Real} && !isempty(x) ?
    Float64.(reshape(x, size(x, 1), size(x, 2), :)) :
    zeros(0, 0, 0)

# descriptions of the bins (one bin: a string)
function _erpset_descr(x, bin_n::Int64)::Vector{String}
    d = isnothing(x) ? String[] : [_set_id(y) for y in _set_vec(x)]
    return [k <= length(d) ? d[k] : "" for k = 1:bin_n]
end

# numbers of the selected bins
function _erpset_bins(bin, names::Vector{String}, file_name::String)::Vector{Int64}
    isnothing(bin) && return collect(eachindex(names))
    return map(bin isa Vector ? bin : [bin]) do b
        k = b isa Int64 ? b : something(findfirst(==(b), names), 0)
        k in eachindex(names) || throw(
            ArgumentError(
                "Bin $(repr(b)) not found in $file_name; bins: $(join(names, "; ")).",
            ),
        )
        return k
    end
end
