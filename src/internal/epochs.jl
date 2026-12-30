"""
    _epochs_default(ep_n, ep_dur; <keyword arguments>)

Default epoch metadata table: `ep_n` epochs of `ep_dur` seconds, without conditions, not rejected, onsets of consecutive epochs starting at `onset`.

# Returns

- `DataFrame`: columns `condition::String`, `source::String`, `reject::Bool`, `onset::Float64` (seconds)
"""
function _epochs_default(
    ep_n::Int64,
    ep_dur::Real;
    onset::Real = 0.0,
    source::String = "",
)::DataFrame
    return DataFrame(
        :condition => fill("", ep_n),
        :source    => fill(source, ep_n),
        :reject    => falses(ep_n),
        :onset     => Float64[onset + (idx - 1) * ep_dur for idx = 1:ep_n],
    )
end

# source recording of the epochs: the name of the imported file (without the folder)
_epochs_source(hdr::NA.HEADER)::String =
    basename(string(get(hdr.recording, :file_name, "")))

"""
    _epochs_upgrade!(obj)

Convert an object saved before v0.26.12: the `:epoch_id` header field is removed; the ID of marker-based epochs (the marker value) becomes the epoch condition.

# Returns

- `Nothing`
"""
function _epochs_upgrade!(obj::NA.NEURO)::Nothing
    haskey(obj.header.recording, :epoch_id) || return nothing
    ep_id = string(obj.header.recording[:epoch_id])
    delete!(obj.header.recording, :epoch_id)
    # fixed-length IDs: "length_<s>s", "full"
    (ep_id == "" || ep_id == "full" || startswith(ep_id, "length_")) && return nothing
    obj.epochs = copy(_epochs_table(obj))
    obj.epochs[!, :condition] .= ep_id
    return nothing
end

"""
    _epochs_table(obj)

Epoch metadata of `obj`; if the table does not match the number of epochs (e.g. after the data were replaced directly), the default table is returned.

# Returns

- `DataFrame`
"""
function _epochs_table(obj::NA.NEURO)::DataFrame
    DataFrames.nrow(obj.epochs) == nepochs(obj) && return obj.epochs
    return _epochs_default(
        nepochs(obj), epoch_duration(obj);
        source = _epochs_source(obj.header),
    )
end

"""
    _reject_epochs!(obj, ep, state)

Mark (`state = true`) or unmark the epochs `ep` as rejected in the epoch metadata (`obj.epochs.reject`). Used by the interactive signal plot (`b`, `u`).
"""
function _reject_epochs!(obj::NA.NEURO, ep::Vector{Int64}, state::Bool)::Nothing
    _check_epochs(obj, ep)
    obj.epochs = copy(_epochs_table(obj))
    obj.epochs[ep, :reject] .= state
    _info(
        "$(length(ep)) epoch(s) $(state ? "marked" : "unmarked") as rejected ($(count(obj.epochs.reject)) in total)",
    )
    # (repeated by export_history(), see _hist_script())
    push!(obj.history, "obj.epochs[$ep, :reject] .= $state")
    return nothing
end

# does each epoch continue the previous one in the recording, also after a pause of a known length?
# (unknown onsets, NaN: no)
function _epochs_cont(obj::NA.NEURO)::BitVector
    tbl = _epochs_table(obj)
    l, fs = epoch_len(obj), sr(obj)
    gaps = _boundary_gaps(obj.markers, fs)
    source, onset = tbl[!, :source], tbl[!, :onset]
    cont = falses(DataFrames.nrow(tbl))
    for ep = 2:length(cont)
        # (pauses in the previous epoch and at the joint)
        t = l / fs + _gap_time(gaps, (ep - 2) * l + 1, (ep - 1) * l + 1)
        cont[ep] =
            source[ep] == source[ep - 1] && abs(onset[ep] - onset[ep - 1] - t) < 0.5 / fs
    end
    return cont
end

# do any epochs (`l` samples) of the same source recording share samples? (epoch metadata `tbl`)
function _epochs_overlap(tbl::DataFrame, l::Int64, fs::Int64)::Bool
    source, onset = tbl[!, :source], tbl[!, :onset]
    # (neighbours in time; unknown onsets, NaN: no overlap)
    ord = sortperm(collect(zip(source, onset)))
    return any(
        source[i] == source[j] && onset[j] - onset[i] < (l - 0.5) / fs for
        (i, j) in zip(ord[1:(end - 1)], ord[2:end])
    )
end

function _make_epochs(
    s::AbstractMatrix;
    ep_len::Int64,
)::Array{Float64, 3}
    # validate
    ep_len >= 1 || throw(ArgumentError("ep_len must be ≥ 1."))
    ep_len <= size(s, 2) || throw(ArgumentError("ep_len must be ≤ $(size(s, 2))."))

    ch_n = size(s, 1)
    ep_n = size(s, 2) ÷ ep_len

    # trim trailing samples that don't fill a complete epoch, then reshape
    return reshape(s[:, 1:(ep_len * ep_n)], ch_n, ep_len, ep_n)
end

function _make_epochs(
    s::AbstractArray;
    ep_len::Int64,
)::Array{Float64, 3}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # number of channels
    ch_n = size(s, 1)
    # number of epochs
    ep_n = size(s, 3)

    # validate
    ep_len >= 1 || throw(ArgumentError("ep_len must be ≥ 1."))
    ep_len <= size(s, 2) || throw(ArgumentError("ep_len must be ≤ $(size(s, 2))."))

    n_samp = size(s, 2) * size(s, 3)
    ep_n = n_samp ÷ ep_len

    # flatten epochs dimension, trim, then re-epoch
    s_flat = reshape(s, ch_n, n_samp)
    return reshape(s_flat[:, 1:(ep_len * ep_n)], ch_n, ep_len, ep_n)
end

function _make_epochs_bymarkers(
    s::AbstractArray;
    marker::String,
    markers::DataFrame,
    marker_start::Vector{Int64},
    offset::Int64,
    ep_len::Int64,
    fs::Int64,
)::Tuple{Array{Float64, 3}, DataFrame}
    # validate that the input is a proper 3-D array (channels, samples, epochs)
    _chk3d(s)

    # validate
    # offset = 0 is valid: the epoch starts at the marker
    offset >= 0 || throw(ArgumentError("offset must be ≥ 0."))
    ep_len >= 1 || throw(ArgumentError("ep_len must be ≥ 1."))
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))

    sig_len = size(s, 2)

    # epoch sample boundaries, without the epochs that fall (even partially) outside the signal
    ep_start = filter(s -> s >= 1 && s + ep_len - 1 <= sig_len, marker_start .- offset)
    ep_end = ep_start .+ ep_len .- 1

    mrk_n = length(ep_start)
    mrk_n == 0 || size(s, 3) == 1 ||
        throw(DimensionMismatch("s must have 1 epoch; got $(size(s, 3))."))
    epochs = Array{Float64, 3}(undef, size(s, 1), ep_len, mrk_n)
    Threads.@threads for mrk_idx = 1:mrk_n
        copyto!(
            @view(epochs[:, :, mrk_idx]),
            @view(s[:, ep_start[mrk_idx]:ep_end[mrk_idx], 1]),
        )
    end

    # markers (of any type) inside each extracted epoch, mapped to the epoched timeline:
    # sample m of epoch k (window ep_start[k]:ep_end[k]) becomes (k - 1) * ep_len + m - ep_start[k] + 1
    # (marker :start is in seconds; ep_start / ep_end are 1-based sample numbers); markers in
    # overlapping windows appear in each epoch
    mrk_s = Int64[t2s(t, fs) for t in markers[!, :start]]
    # markers in the order of time: those of an epoch are found by binary search
    ord = sortperm(mrk_s)
    mrk_sorted = mrk_s[ord]
    rows = Int64[]
    new_start = Float64[]
    for ep_idx = 1:mrk_n
        i1 = searchsortedfirst(mrk_sorted, ep_start[ep_idx])
        i2 = searchsortedlast(mrk_sorted, ep_end[ep_idx])
        for idx in sort!(ord[i1:i2])
            push!(rows, idx)
            push!(
                new_start,
                s2t((ep_idx - 1) * ep_len + mrk_s[idx] - ep_start[ep_idx] + 1, fs),
            )
        end
    end
    mrk_tmp = markers[rows, :]
    mrk_tmp[!, :start] = new_start
    return epochs, mrk_tmp
end

# Split long markers (rows `idx` of `markers`) into epochs of `ep_len` s with an overlap (s): the
# first sample of each epoch and the row of its marker. Epochs that do not fit in their marker or in
# the signal (`n` samples) are left out.
function _split_markers(
    markers::DataFrame,
    idx::Vector{Int64},
    ep_len::Real,
    overlap::Real,
    n::Int64,
    fs::Int64,
)::Tuple{Vector{Int64}, Vector{Int64}}
    ep_n = t2n(ep_len, fs)
    ovl_n = round(Int64, overlap * fs)
    ovl_n < ep_n || throw(
        ArgumentError("overlap must be < ep_len ($ep_n samples after rounding)."),
    )
    starts, rows = Int64[], Int64[]
    n_short = 0
    for i in idx
        s1 = t2s(markers[i, :start], fs)
        # last sample of the marker
        s2 = s1 + round(Int64, markers[i, :length] * fs) - 1
        s2 - s1 + 1 < ep_n && (n_short += 1)
        s = collect(s1:(ep_n - ovl_n):(min(s2, n) - ep_n + 1))
        append!(starts, s)
        append!(rows, fill(i, length(s)))
    end
    isempty(starts) && throw(
        ArgumentError("No markers with a length of at least ep_len ($ep_len s)."),
    )
    n_short > 0 && _info("$n_short marker(s) shorter than ep_len skipped")
    return (starts, rows)
end

function _epochs_tps(obj::NA.NEURO)::Matrix{Float64}
    ep_l = epoch_len(obj)
    ep_n = nepochs(obj)
    tps = zeros(2, ep_n)

    # epoch start times: sample indices 1, ep_l+1, 2ep_l+1, …
    tps[1, :] = obj.time_pts[1:ep_l:(ep_n * ep_l - ep_l + 1)]

    # epoch end times: sample indices ep_l, 2ep_l, 3ep_l, …
    tps[2, :] = obj.time_pts[ep_l:ep_l:(ep_n * ep_l)]

    return tps
end

function _markers_epochs(obj::NA.NEURO)::Vector{Int64}
    mrk_start = obj.markers[!, :start]
    mrk_epoch = zeros(Int64, length(mrk_start))
    ep_tps = _epochs_tps(obj)
    ep_end = ep_tps[2, :]

    for (mrk_idx, t) in enumerate(mrk_start)
        # the first epoch that ends at or after the marker; 0: the marker is between epochs
        ep_idx = searchsortedfirst(ep_end, t; lt = <)
        ep_idx <= length(ep_end) && t >= ep_tps[1, ep_idx] && (mrk_epoch[mrk_idx] = ep_idx)
    end

    return mrk_epoch
end

# thresholds per channel type: a number applies to the signal channels of the object, which
# must be of one type (objects with channels of several types, e.g. MEG magnetometers and
# gradiometers or EEG and NIRS, need thresholds per channel type)
function _ptp_thresholds(
    obj::NA.NEURO,
    t::Union{Nothing, Real, AbstractDict},
    name::String,
)::Dict{String, Float64}
    isnothing(t) && return Dict{String, Float64}()
    if t isa Real
        st = unique(Base.filter(in(_SIGNAL_CH_TYPES), obj.header.recording[:channel_type]))
        length(st) == 1 || throw(
            ArgumentError(
                "$name: OBJ has " *
                (
                    isempty(st) ? "no signal channels" :
                    "signal channels of several types ($(join(st, ", ")))"
                ) *
                "; give the thresholds per channel type" *
                (
                    isempty(st) ? "." :
                    ", e.g. Dict(" * join(["\"$t\" => …" for t in st], ", ") * ")."
                ),
            ),
        )
        d = Dict(st[1] => Float64(t))
    else
        d = Dict{String, Float64}(String(k) => Float64(v) for (k, v) in t)
    end
    ct = obj.header.recording[:channel_type]
    for (k, v) in d
        k in ct || throw(
            ArgumentError(
                "$name: no channels of type $k.",
            ),
        )
        v > 0 || throw(ArgumentError("$name thresholds must be > 0."))
    end
    return d
end

# peak-to-peak amplitude of the channels `ch`, shape (channels, epochs); NaN: a sample is NaN
function _ptp(data::Array{Float64, 3}, ch::Vector{Int64})::Matrix{Float64}
    p = Matrix{Float64}(undef, length(ch), size(data, 3))
    Threads.@threads for ep_idx in axes(data, 3)
        lo, hi = fill(Inf, length(ch)), fill(-Inf, length(ch))
        @inbounds for t in axes(data, 2), i in eachindex(ch)
            x = data[ch[i], t, ep_idx]
            lo[i] = min(lo[i], x)
            hi[i] = max(hi[i], x)
        end
        p[:, ep_idx] .= hi .- lo
    end
    return p
end

"""
    _ptp_bad_epochs(obj, reject, flat)

Epochs with a peak-to-peak amplitude above `reject` or below `flat` in at least one channel of the given type(s); channels marked as bad are not checked.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: epoched object
- `reject::Union{Nothing, Real, AbstractDict}`: maximum peak-to-peak amplitude, a number (the signal channels, of one type) or a dictionary of channel types and thresholds (in the units of the channels)
- `flat::Union{Nothing, Real, AbstractDict}`: minimum peak-to-peak amplitude (as `reject`)

# Returns

Named tuple:

- `ep::Vector{Int64}`: epochs to drop
- `n_reject::Int64`: number of epochs above `reject`
- `n_flat::Int64`: number of epochs below `flat` (and not above `reject`)
"""
function _ptp_bad_epochs(
    obj::NA.NEURO,
    reject::Union{Nothing, Real, AbstractDict},
    flat::Union{Nothing, Real, AbstractDict},
)::@NamedTuple{ep::Vector{Int64}, n_reject::Int64, n_flat::Int64}
    rj = _ptp_thresholds(obj, reject, "reject")
    fl = _ptp_thresholds(obj, flat, "flat")
    ct = obj.header.recording[:channel_type]
    bad = obj.header.recording[:bad_channel]
    # peak-to-peak amplitude of the good channels of type k, shape (channels, epochs)
    function p2p(k)
        ch = findall(i -> ct[i] == k && !bad[i], eachindex(ct))
        isempty(ch) && return zeros(0, nepochs(obj))
        return _ptp(obj.data, ch)
    end
    is_rj = falses(nepochs(obj))
    for (k, t) in rj
        is_rj .|= vec(any(p2p(k) .> t; dims = 1))
    end
    is_fl = falses(nepochs(obj))
    for (k, t) in fl
        is_fl .|= vec(any(p2p(k) .< t; dims = 1))
    end
    return (
        ep = findall(is_rj .| is_fl),
        n_reject = count(is_rj),
        n_flat = count(is_fl .& .!is_rj),
    )
end
