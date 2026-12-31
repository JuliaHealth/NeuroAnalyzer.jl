# Old names of functions renamed in 0.29: they show a warning and call the new function. Only
# functions whose arguments and results are compatible with the new ones; functions replaced by
# avg_measures() (amp_at(), avgamp_at(), maxamp_at(), minamp_at(), erp_auc()) return the same
# values as before.
#
# The file is not loaded from version 0.30 on (see NeuroAnalyzer.jl).

export add_label
export add_label!
export amp_at
export append_epoch
export append_epoch!
export avgamp_at
export erp_auc
export erp_gfp
export erp_gfp_norm
export erp_peaks
export join_epoch
export join_epoch!
export maxamp_at
export mep_peaks
export minamp_at
export plot_erp
export plot_erp_stack
export plot_erp_topo
export plot_mep
export plot_mep_stack
export plot_study_erp
export study_average
export study_erp
export view_marker

"""
    add_label(obj; <keyword arguments>)

Deprecated, use `add_labels()` (the same arguments).
"""
function add_label(obj::NA.NEURO; kwargs...)::NA.NEURO
    _deprecated("add_label", "add_labels")
    return add_labels(obj; kwargs...)
end

"""
    add_label!(obj; <keyword arguments>)

Deprecated, use `add_labels!()` (the same arguments).
"""
function add_label!(obj::NA.NEURO; kwargs...)::Nothing
    _deprecated("add_label!", "add_labels!")
    return add_labels!(obj; kwargs...)
end

"""
    append_epoch(obj, objs...)

Deprecated, use `append_epochs()` (the same arguments).
"""
function append_epoch(obj::NA.NEURO, objs::NA.NEURO...)::NA.NEURO
    _deprecated("append_epoch", "append_epochs")
    return append_epochs(obj, objs...)
end

"""
    append_epoch!(obj, objs...)

Deprecated, use `append_epochs!()` (the same arguments).
"""
function append_epoch!(obj::NA.NEURO, objs::NA.NEURO...)::Nothing
    _deprecated("append_epoch!", "append_epochs!")
    return append_epochs!(obj, objs...)
end

"""
    join_epoch(obj1, obj2)

Deprecated, use `join_epochs()` (the same arguments).
"""
function join_epoch(obj1::NA.NEURO, obj2::NA.NEURO)::NA.NEURO
    _deprecated("join_epoch", "join_epochs")
    return join_epochs(obj1, obj2)
end

"""
    join_epoch!(obj1, obj2)

Deprecated, use `join_epochs!()` (the same arguments).
"""
function join_epoch!(obj1::NA.NEURO, obj2::NA.NEURO)::Nothing
    _deprecated("join_epoch!", "join_epochs!")
    return join_epochs!(obj1, obj2)
end

"""
    view_marker(obj)

Deprecated, use `view_markers()` (the same arguments).
"""
function view_marker(obj::NA.NEURO)::Nothing
    _deprecated("view_marker", "view_markers")
    return view_markers(obj)
end

"""
    erp_peaks(obj; <keyword arguments>)

Deprecated, use `avg_peaks()` (the same arguments).
"""
function erp_peaks(obj::NA.NEURO; kwargs...)::Matrix{Int64}
    _deprecated("erp_peaks", "avg_peaks")
    return avg_peaks(obj; kwargs...)
end

"""
    erp_auc(obj; <keyword arguments>)

Deprecated, use `avg_measures()` (columns `auc`, `auc_pos` and `auc_neg`; the argument `seg` is `t`).
"""
function erp_auc(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    seg::Tuple{Real, Real} = (obj.epoch_time[1], obj.epoch_time[end]),
    type::Symbol = :all,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::Vector{Float64}
    _deprecated("erp_auc", "avg_measures")
    # validate
    _check_averaged(obj)
    _check_var(type, [:all, :pos, :neg], "type")
    _check_tuple(seg, (obj.epoch_time[1], obj.epoch_time[end]), "seg")

    t_idx = vsearch(seg[1], obj.epoch_time):vsearch(seg[2], obj.epoch_time)
    length(t_idx) > 1 || throw(ArgumentError("seg must span at least 2 samples."))
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    f = type === :all ? identity : type === :pos ? x -> max(x, 0) : x -> min(x, 0)
    return [_auc(f.(obj.data[c, t_idx, 1]), obj.epoch_time[t_idx]) for c in ch]
end

# `f` (e.g. mean) of the samples of each channel and epoch in the time segment `t` (epoch
# time, for continuous objects the time of the recording), shape (channels, epochs)
function _amp_seg(f::Function, obj::NA.NEURO, t::Tuple{Real, Real})::Matrix{Float64}
    # validate
    _check_tuple(t, (obj.epoch_time[1], obj.epoch_time[end]), "t")

    # time point indices
    t_idx = vsearch(t[1], obj.epoch_time):vsearch(t[2], obj.epoch_time)

    # number of channels
    ch_n = size(obj, 1)
    # number of epochs
    ep_n = size(obj, 3)

    # pre-allocate output
    p = zeros(ch_n, ep_n)

    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        p[ch_idx, ep_idx] = f(@view(obj.data[ch_idx, t_idx, ep_idx]))
    end

    return p
end

"""
    amp_at(obj; t)

Deprecated, use `avg_measures()` (column `mean`, `t`: the time point).
"""
function amp_at(obj::NA.NEURO; t::Real)::Matrix{Float64}
    _deprecated("amp_at", "avg_measures")
    # validate
    t >= obj.epoch_time[1] || throw(ArgumentError("t must be ≥ $(obj.epoch_time[1])."))
    t <= obj.epoch_time[end] || throw(ArgumentError("t must be ≤ $(obj.epoch_time[end])."))

    return obj.data[:, vsearch(t, obj.epoch_time), :]
end

"""
    avgamp_at(obj; t)

Deprecated, use `avg_measures()` (column `mean`).
"""
function avgamp_at(obj::NA.NEURO; t::Tuple{Real, Real})::Matrix{Float64}
    _deprecated("avgamp_at", "avg_measures")
    return _amp_seg(mean, obj, t)
end

"""
    maxamp_at(obj; t)

Deprecated, use `avg_measures()` (column `max`).
"""
function maxamp_at(obj::NA.NEURO; t::Tuple{Real, Real})::Matrix{Float64}
    _deprecated("maxamp_at", "avg_measures")
    return _amp_seg(maximum, obj, t)
end

"""
    minamp_at(obj; t)

Deprecated, use `avg_measures()` (column `min`).
"""
function minamp_at(obj::NA.NEURO; t::Tuple{Real, Real})::Matrix{Float64}
    _deprecated("minamp_at", "avg_measures")
    return _amp_seg(minimum, obj, t)
end

"""
    erp_gfp(obj; <keyword arguments>)

Deprecated, use `avg_gfp()` (the same arguments).
"""
function erp_gfp(obj::NA.NEURO; kwargs...)::Union{Vector{Float64}, Matrix{Float64}}
    _deprecated("erp_gfp", "avg_gfp")
    return avg_gfp(obj; kwargs...)
end

"""
    erp_gfp_norm(s)

Deprecated, use `avg_gfp_norm()` (the same arguments).
"""
function erp_gfp_norm(s::AbstractMatrix)::Matrix{Float64}
    _deprecated("erp_gfp_norm", "avg_gfp_norm")
    return avg_gfp_norm(s)
end

"""
    plot_erp(args...; <keyword arguments>)

Deprecated, use `plot_avg()` (the same arguments).
"""
function plot_erp(args...; kwargs...)
    _deprecated("plot_erp", "plot_avg")
    return plot_avg(args...; kwargs...)
end

"""
    plot_erp_stack(args...; <keyword arguments>)

Deprecated, use `plot_avg_stack()` (the same arguments).
"""
function plot_erp_stack(args...; kwargs...)
    _deprecated("plot_erp_stack", "plot_avg_stack")
    return plot_avg_stack(args...; kwargs...)
end

"""
    plot_erp_topo(args...; <keyword arguments>)

Deprecated, use `plot_avg_topo()` (the same arguments).
"""
function plot_erp_topo(args...; kwargs...)
    _deprecated("plot_erp_topo", "plot_avg_topo")
    return plot_avg_topo(args...; kwargs...)
end

"""
    plot_mep(args...; <keyword arguments>)

Deprecated, use `plot_avg()`: MEP pulses are epochs, which are averaged first (`average_epochs()`).
"""
function plot_mep(args...; kwargs...)
    _deprecated("plot_mep", "plot_avg")
    return plot_avg(args...; kwargs...)
end

"""
    plot_mep_stack(t, s; <keyword arguments>)

Deprecated, use `plot_avg_stack()` (the same arguments).
"""
function plot_mep_stack(args...; kwargs...)
    _deprecated("plot_mep_stack", "plot_avg_stack")
    return plot_avg_stack(args...; kwargs...)
end

"""
    mep_peaks(obj)

Deprecated, use `avg_measures()` (columns `max`, `t_max`, `min`, `t_min` and `ptp`): MEP pulses are epochs, this function returns the peaks of their average (`average_epochs()`).
"""
function mep_peaks(obj::NA.NEURO)::Matrix{Int64}
    _deprecated("mep_peaks", "avg_measures")
    _check_chtype(obj, "mep")
    # from 20 samples after the pulse
    t1 = obj.epoch_time[min(vsearch(0, obj.epoch_time) + 20, epoch_len(obj) - 1)]
    return avg_peaks(obj; t = (t1, obj.epoch_time[end]))
end

"""
    plot_study_erp(args...; <keyword arguments>)

Deprecated, use `plot_study_avg()` (the same arguments).
"""
function plot_study_erp(args...; kwargs...)
    _deprecated("plot_study_erp", "plot_study_avg")
    return plot_study_avg(args...; kwargs...)
end

"""
    study_erp(args...; <keyword arguments>)

Deprecated, use `study_avg()` (the same arguments).
"""
function study_erp(args...; kwargs...)
    _deprecated("study_erp", "study_avg")
    return study_avg(args...; kwargs...)
end

"""
    study_average(args...; <keyword arguments>)

Deprecated, use `study_averages()` (the same arguments).
"""
function study_average(args...; kwargs...)
    _deprecated("study_average", "study_averages")
    return study_averages(args...; kwargs...)
end
