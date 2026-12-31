export import_markers

"""
    import_markers(file_name; <keyword arguments>)

Import markers from a CSV or TSV file or an event list of ERPLAB and return a markers `DataFrame`, which can be added to an object with `add_markers()`.

Four layouts are recognized (the delimiter, comma, tab or semicolon, is detected from the file; `n/a` and empty cells are missing values):

- markers exported by `export_markers()`: columns `type`, `start`, `length`, `value`, `channel` (in any order; `id` instead of `type` in files of NeuroAnalyzer before v0.26.12), other columns are kept as extra marker columns; `channel` holds channel labels separated by `;` (empty: all channels)
- BIDS `events.tsv`: `onset` and `duration` in seconds (or `sample`, 0-based, if there is no `onset`); a `trial_type` that names a marker type (e.g. `stimulus`, `response`, `BAD_…`) gives the marker type and the value is the event code (`value`); a condition (e.g. `face`) gives the type `stim` and the value is the condition; without `trial_type` the type is `stim` and the value is the event code; all other columns are kept as extra marker columns (`value` as `bids_value`)
- BESA event files (`.evt`, first column `Tmu`): time in microseconds from the start of the recording (`Tmu`), event code (`Code`), trigger number (`TriNo`) and an optional comment; code 1 (trigger) gives the type `stim` and the value is the trigger number, code 2 (comment) gives the type `annotation` and the value is the comment, other codes the type `other`; the BESA event code is kept in the extra column `code`
- event lists of ERPLAB (EVENTLIST, `.txt`): the value is the event code and the type is `stim` (the code -99, a pause: value and type `boundary`); extra columns: `bins` (names of the bins of the event: their descriptions, see `assign_bins()`), `flag` (flags of the event, 16 bits: `flag & 0xff`: artifact flags, `flag >> 8`: user flags), `enable` and, if they are used in the file, `codelabel` (text label of the code) and `bepoch` (number of the epoch of this event)

# Arguments

- `file_name::String`: path to the CSV/TSV file, BESA event file or event list of ERPLAB
- `fs::Union{Nothing, Real}=nothing`: sampling rate in Hz; required for BIDS files with `sample` but no `onset`

# Returns

- `DataFrame`: markers (`type`, `start`, `length`, `value`, `channel` and extra columns), sorted by `start`

# Notes

- The columns `type`, `value`, `channel` and `trial_type` are read as text (e.g. the code `001` keeps its zeros); other columns are parsed (numbers, text).
- Event lists of ERPLAB with artifact flags: `epoch()` copies the flags to the epoch metadata, the epochs with artifacts are marked as rejected with `e.epochs.reject[e.epochs.flag .& 0xff .> 0] .= true`.
- The marker channels are checked against the channels of the object by `add_markers()`; channel numbers (`0`: all channels) of old files are also converted by `add_markers()`.

# See also

`export_markers()`, `add_markers()`, `import_bins()`, `import_set()`

# Examples

```julia
m = import_markers("events.tsv")
eeg = add_markers(eeg; markers = m)
```
"""
function import_markers(
    file_name::String;
    fs::Union{Nothing, Real} = nothing,
)::DataFrame
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    isnothing(fs) || fs > 0 || throw(ArgumentError("fs must be > 0."))

    # BESA event file (.evt): header line Tmu Code TriNo [Comnt]
    first_line = something(findfirst(!isempty, strip.(readlines(file_name))), 0)
    first_line > 0 && startswith(strip(readlines(file_name)[first_line]), "Tmu") &&
        return _besa_evt(file_name)
    _is_elist(file_name) && return _erplab_elist(file_name)

    # codes, labels and conditions are read as text (e.g. "001" or channel labels "1", "2")
    txt = (:type, :id, :value, :channel, :trial_type)
    df = CSV.read(
        file_name,
        DataFrame;
        stringtype = String,
        missingstring = ["n/a", ""],
        types = Dict(nm => String for nm in txt),
        validate = false, # not every layout has all of these columns
    )
    cols = names(df)

    # BIDS events.tsv
    if "onset" in cols || ("sample" in cols && !("start" in cols))
        if !("onset" in cols)
            isnothing(fs) && throw(
                ArgumentError(
                    "fs must be given for events with sample numbers but no onset.",
                ),
            )
        end
        "onset" in cols && any(ismissing, df[!, :onset]) &&
            throw(ArgumentError("Column onset contains missing values."))
        return sort!(_bids_events(df, isnothing(fs) ? 1.0 : fs), :start)
    end

    # markers exported by export_markers()
    old_id = "id" in cols && !("type" in cols)
    old_id && DataFrames.rename!(df, :id => :type)
    cols = names(df)
    all(in(cols), _MARKER_FIXED) || throw(
        ArgumentError(
            "$file_name must contain the columns $(_MARKER_FIXED) (markers exported by export_markers()) or onset/sample (BIDS events.tsv); got $cols.",
        ),
    )
    any(ismissing, df[!, :start]) &&
        throw(ArgumentError("Column start contains missing values."))
    # fixed columns first, extra columns after them
    df = DataFrames.select(df, _MARKER_FIXED, :)

    value = String[ismissing(v) ? "" : string(v) for v in df[!, :value]]
    df[!, :type] = if old_id
        String[
            _marker_type_old(ismissing(t) ? "" : string(t), v) for
            (t, v) in zip(df[!, :type], value)
        ]
    else
        String[ismissing(t) ? "" : string(t) for t in df[!, :type]]
    end
    df[!, :value] = value
    df[!, :start] = Float64.(df[!, :start])
    df[!, :length] = Float64[ismissing(l) ? 0.0 : l for l in df[!, :length]]
    # channel labels separated by ";"; files of NeuroAnalyzer before v0.26.12 store channel
    # numbers (0: all channels), converted to labels by add_markers()
    if old_id
        df[!, :channel] = Int64[ismissing(c) ? 0 : parse(Int64, c) for c in df[!, :channel]]
    else
        df[!, :channel] = Vector{String}[
            ismissing(c) ? String[] :
            String[strip(x) for x in split(string(c), ';') if !isempty(strip(x))] for
            c in df[!, :channel]
        ]
    end

    return sort!(df, :start)
end

# BESA event file (.evt): tab-separated, header Tmu Code TriNo [Comnt]; time in microseconds
function _besa_evt(file_name::String)::DataFrame
    lines = Base.filter(l -> !isempty(strip(l)), readlines(file_name))
    hdr = strip.(split(lines[1], '\t'))
    it = findfirst(==("Tmu"), hdr)
    ic = findfirst(==("Code"), hdr)
    itr = findfirst(==("TriNo"), hdr)
    (isnothing(it) || isnothing(ic)) &&
        throw(ArgumentError("$file_name: Tmu and Code columns expected."))
    im = findfirst(
        h -> startswith(lowercase(h), "comn") || startswith(lowercase(h), "comment"),
        hdr,
    )
    df = DataFrame(
        :type => String[],
        :start => Float64[],
        :length => Float64[],
        :value => String[],
        :channel => Vector{String}[],
        :code => Int64[],
    )
    for l in lines[2:end]
        w = strip.(split(l, '\t'))
        f(i) = isnothing(i) || i > length(w) ? "" : String(w[i])
        code = parse(Int64, f(ic))
        tri = f(itr)
        cmt = f(im)
        type = code == 1 ? "stim" : code == 2 ? "annotation" : "other"
        value = code == 1 ? tri : !isempty(cmt) ? cmt : tri
        push!(df, (type, parse(Float64, f(it)) / 1e6, 0.0, value, String[], code))
    end
    return sort!(df, :start)
end

# is it an event list of ERPLAB? (names of the columns; the header may be missing)
_is_elist(file_name::String)::Bool =
    open(file_name) do io
        return any(
            l -> occursin(r"^#\s*item\s+bepoch\s+ecode\s", l),
            Iterators.take(eachline(io), 1000),
        )
    end

# event list of ERPLAB: header (#), bins (bin 1, # 61, description) and events (tab-separated): item,
# bepoch, ecode, label, onset (s), diff (ms), dura (ms), b_flags a_flags (binary), enable, [bins]
function _erplab_elist(file_name::String)::DataFrame
    descr = Dict{Int64, String}()
    df = DataFrame(
        :type => String[], :start => Float64[], :length => Float64[],
        :value => String[],
        :channel => Vector{String}[], :bins => String[], :flag => Int64[],
        :enable => Int64[], :codelabel => String[], :bepoch => Int64[],
    )
    bini = Vector{Int64}[]
    for (k, l) in enumerate(eachline(file_name))
        (isempty(strip(l)) || startswith(lstrip(l), "#")) && continue
        m = match(r"^\s*bin\s*(\d+),\s*#\s*\d+,\s*(.*)$"i, l)
        if !isnothing(m)
            descr[parse(Int64, m[1])] = m[2]
            continue
        end
        try
            w = strip.(split(l, '\t'))
            code, flag = replace(String(w[3]), r"^-99$" => "boundary"), String(w[8])
            lab = _elist_text(w[4])
            push!(
                df,
                (
                    code == "boundary" ? "boundary" : "stim", parse(Float64, w[5]),
                    parse(Float64, w[7]) / 1000, code, String[], "",
                    parse(Int64, replace(flag, " " => ""); base = 2), parse(Int64, w[9]),
                    lab, parse(Int64, w[2]),
                ),
            )
            push!(
                bini,
                parse.(
                    Int64,
                    split(strip(w[10], ['[', ']', ' ']), r"[\s,]+"; keepempty = false),
                ),
            )
        catch e
            e isa Union{ArgumentError, BoundsError} || rethrow()
            throw(ArgumentError("$file_name, line $k: not a valid event of ERPLAB."))
        end
    end
    DataFrames.nrow(df) > 0 || throw(ArgumentError("$file_name contains no events."))
    # (-1: no bin)
    bini = [sort!(unique(filter(>(0), b))) for b in bini]
    d = [get(descr, k, "") for k = 1:maximum(keys(descr); init = 0)]
    nm = _elist_names(d, bini, df.value)
    df.bins = [join(nm[b], ";") for b in bini]
    # columns that are not used
    isempty(nm) && DataFrames.select!(df, DataFrames.Not(:bins))
    all(isempty, df.codelabel) && DataFrames.select!(df, DataFrames.Not(:codelabel))
    all(iszero, df.bepoch) && DataFrames.select!(df, DataFrames.Not(:bepoch))
    return sort!(df, :start)
end
