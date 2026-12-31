# markers of MEP epochs (one epoch per pulse): the pulse (type "stim", value "TMS") and the
# peaks detected by the stimulator (type "peak", value "positive" or "negative", with the
# channel); `t_pos`, `t_neg`: times of the peaks relative to the pulse (s), shape (channels,
# epochs), NaN: no peak; `t0`: time of the pulse from the start of the epoch, `ep_dur`: epoch
# duration (s)
function _mep_markers(
    t_pos::AbstractMatrix,
    t_neg::AbstractMatrix,
    clabels::Vector{String};
    t0::Real,
    ep_dur::Real,
)::DataFrame
    m = DataFrame(
        :type => String[], :start => Float64[], :length => Float64[],
        :value => String[],
        :channel => Vector{String}[],
    )
    for e in axes(t_pos, 2)
        t_ep = (e - 1) * ep_dur + t0
        push!(m, ("stim", t_ep, 0.0, "TMS", String[]))
        for (v, t) in (("positive", t_pos), ("negative", t_neg)), c in axes(t, 1)
            isnan(t[c, e]) ||
                push!(m, ("peak", t_ep + t[c, e], 0.0, v, [clabels[c]]))
        end
    end
    return sort!(m, :start)
end

# epoch metadata of MEP pulses: condition = stimulation intensity, e.g. "65%"; the times of the
# pulses in the recording are not known
function _mep_epochs(
    intensity::Vector{Int64},
    coil::Vector{String},
    source::String,
)::DataFrame
    n = length(intensity)
    return DataFrame(
        :condition => ["$(i)%" for i in intensity],
        :source => fill(source, n),
        :reject => falses(n),
        :onset => fill(NaN, n),
        :stimulation_intensity => intensity,
        :coil_type => coil,
    )
end

# MEP objects saved before v0.29.0 (one channel per pulse) → one channel, one epoch per pulse
_is_old_mep(rec::Dict)::Bool = rec[:data_type] == "mep" && haskey(rec, :stimulation_sample)

function _migrate_mep!(obj::NA.NEURO)::Nothing
    rec = obj.header.recording
    _is_old_mep(rec) || return nothing

    n = nchannels(obj)
    old = Dict(
        k => pop!(rec, k, Int64[]) for
        k in (:stimulation_sample, :markers_pos, :markers_neg, :stimulation_intensity)
    )
    # (created or edited objects)
    (n > 0 && nepochs(obj) == 1 && all(==("mep"), rec[:channel_type])) || return nothing
    coil = pop!(rec, :coil_type, String[])

    fs = sr(obj)
    # the peaks and the pulse samples were not updated when channels were deleted
    idx = 1:n
    if length(old[:markers_pos]) != n || length(old[:markers_neg]) != n
        k = [match(r"^MEP(\d+)$", l) for l in rec[:label]]
        idx = [isnothing(x) ? 0 : parse(Int64, x[1]) for x in k]
    end
    # peaks imported from .m files: 0-based samples, positive and negative interchanged
    k_pos, k_neg = old[:markers_pos], old[:markers_neg]
    ok(v, i) = 1 <= i <= length(v) && 1 < v[i] < epoch_len(obj)
    both = [c for c = 1:n if ok(k_pos, idx[c]) && ok(k_neg, idx[c])]
    m_file =
        sum(c -> obj.data[c, k_pos[idx[c]], 1], both; init = 0.0) <
        sum(c -> obj.data[c, k_neg[idx[c]], 1], both; init = 0.0)
    m_file && ((k_pos, k_neg) = (k_neg, k_pos))
    # times after the pulse; no peak: at the pulse or not given
    t_peak(v) = [
        ok(v, i) && obj.epoch_time[v[i] + m_file] > 0 ? obj.epoch_time[v[i] + m_file] :
        NaN for _ = 1:1, i in idx
    ]
    t_pos, t_neg = t_peak(k_pos), t_peak(k_neg)

    per_ch(v, d) = length(v) == n ? v : fill(d, n)
    epochs = _mep_epochs(
        Int64.(per_ch(old[:stimulation_intensity], 0)),
        [all(==('-'), c) ? "" : String(c) for c in per_ch(coil, "")],
        String(_epochs_table(obj).source[1]),
    )
    epochs.reject .= rec[:bad_channel]

    data = permutedims(obj.data, (3, 2, 1))
    _select_channels!(obj, [1])
    rec[:label] = ["MEP"]
    rec[:bad_channel] = [false]
    obj.data = data
    obj.epochs = epochs
    obj.time_pts, obj.epoch_time = _get_t(obj)
    obj.markers = _mep_markers(
        t_pos, t_neg, rec[:label]; t0 = -obj.epoch_time[1], ep_dur = epoch_len(obj) / fs,
    )
    return nothing
end
