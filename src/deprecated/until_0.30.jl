# Old names of functions renamed in 0.29: they show a warning and call the new function. Only
# functions whose arguments and results are compatible with the new ones; functions replaced by
# avg_measures() (amp_at(), avgamp_at(), maxamp_at(), minamp_at(), erp_auc()) and by info()
# (channel_info(), channel_stats(), describe(), epoch_stats()) return the same values as before.
#
# The file is not loaded from version 0.30 on (see NeuroAnalyzer.jl).

export add_label
export add_label!
export amp_at
export append_epoch
export append_epoch!
export avgamp_at
export channel_info
export channel_stats
export describe
export epoch_stats
export erp_auc
export erp_gfp
export erp_gfp_norm
export erp_peaks
export header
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
export to_df
export view_header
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

Deprecated, use `info(obj, :markers; full = true)`.
"""
function view_marker(obj::NA.NEURO)::Nothing
    _deprecated("view_marker", "info(obj, :markers; full = true)")
    return info(obj, :markers; full = true)
end

"""
    header(obj)

Deprecated, use `info(obj)` or `info(obj, :header)`.
"""
function header(obj::NA.NEURO)::Nothing
    _deprecated("header", "info(obj, :header)")
    return info(obj, :header)
end

"""
    view_header(obj)

Deprecated, use `info(obj, :header)`.
"""
function view_header(obj::NA.NEURO)::Nothing
    _deprecated("view_header", "info(obj, :header)")
    return info(obj, :header)
end

"""
    channel_info(obj; <keyword arguments>)

Deprecated, use `info(obj, :channels; ch = ch)`. Prints one line about the channel `ch` or, if `pr = false`, returns it.
"""
function channel_info(
    obj::NA.NEURO;
    ch::String,
    pr::Bool = true,
)::Union{Nothing, String}
    _deprecated("channel_info", "info(obj, :channels; ch = ch)")
    s = _channel_info(obj, _single_channel(obj, ch))
    pr || return s
    return println(s)
end

"""
    to_df(obj)

Deprecated, use `info(obj, :data; df = true)`.
"""
function to_df(obj::NA.NEURO)::DataFrame
    _deprecated("to_df", "info(obj, :data; df = true)")
    return info(obj, :data; df = true)
end

"""
    describe(obj; <keyword arguments>)

Deprecated, use `info(obj, :stats)` or, for a data frame, `info(obj, :stats; df = true)` (the values are not rounded).
"""
function DataFrames.describe(obj::NA.NEURO; df::Bool = false)::Union{Nothing, DataFrame}
    _deprecated("describe", df ? "info(obj, :stats; df = true)" : "info(obj, :stats)")
    df || return info(obj, :stats)
    k_st = [:range, :mean, :sd, :min, :Q1, :median, :Q3, :max]
    d = info(obj, :stats; df = true)[!, [:ch; :label; :type; :unit; k_st]]
    for k in k_st
        d[!, k] = round.(d[!, k]; digits = 2)
    end
    return d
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

"""
    channel_stats(obj; <keyword arguments>)

Deprecated, use `info(obj, :stats; by = :both, df = true)`: one row per channel and epoch; the names of the statistics are different, e.g. `c_std`: `sd`, `c_max_dif`: `range`, and `mean_diff` is the mean absolute difference.
"""
function channel_stats(
    obj::NA.NEURO;
    exclude_bad_segments::Bool = _exclude_bad_segments(),
)::@NamedTuple{
    c_mean::Matrix{Float64},
    c_median::Matrix{Float64},
    c_std::Matrix{Float64},
    c_var::Matrix{Float64},
    c_kurt::Matrix{Float64},
    c_skew::Matrix{Float64},
    c_mean_diff::Matrix{Float64},
    c_median_diff::Matrix{Float64},
    c_max_dif::Matrix{Float64},
    c_dev_mean::Matrix{Float64},
}
    _deprecated("channel_stats", "info(obj, :stats; by = :both, df = true)")
    ch_n = nchannels(obj)
    ep_n = nepochs(obj)
    x = _seg_data(obj, 1:ch_n, exclude_bad_segments)
    d = _seg_diff(obj, 1:ch_n, exclude_bad_segments)

    c_mean = zeros(ch_n, ep_n)
    c_median = zeros(ch_n, ep_n)
    c_std = zeros(ch_n, ep_n)
    c_var = zeros(ch_n, ep_n)
    c_kurt = zeros(ch_n, ep_n)
    c_skew = zeros(ch_n, ep_n)
    c_mean_diff = zeros(ch_n, ep_n)
    c_median_diff = zeros(ch_n, ep_n)
    c_max_dif = zeros(ch_n, ep_n)
    c_dev_mean = zeros(ch_n, ep_n)

    @inbounds Threads.@threads for idx in CartesianIndices((ch_n, ep_n))
        ch_idx, ep_idx = idx[1], idx[2]
        c_mean[ch_idx, ep_idx] = mean(@view(x[ch_idx, :, ep_idx]))
        c_median[ch_idx, ep_idx] = median(@view(x[ch_idx, :, ep_idx]))
        c_std[ch_idx, ep_idx] = std(@view(x[ch_idx, :, ep_idx]))
        c_var[ch_idx, ep_idx] = var(@view(x[ch_idx, :, ep_idx]))
        c_kurt[ch_idx, ep_idx] = kurtosis(@view(x[ch_idx, :, ep_idx]))
        c_skew[ch_idx, ep_idx] = skewness(@view(x[ch_idx, :, ep_idx]))
        c_mean_diff[ch_idx, ep_idx] = mean(@view(d[ch_idx, :, ep_idx]))
        c_median_diff[ch_idx, ep_idx] = median(@view(d[ch_idx, :, ep_idx]))
        c_max_dif[ch_idx, ep_idx] =
            maximum(@view(x[ch_idx, :, ep_idx])) -
            minimum(@view(x[ch_idx, :, ep_idx]))
    end
    # deviation from the mean of all channels in the same epoch
    c_dev_mean .= c_mean .- mean(c_mean; dims = 1)

    return (;
        c_mean,
        c_median,
        c_std,
        c_var,
        c_kurt,
        c_skew,
        c_mean_diff,
        c_median_diff,
        c_max_dif,
        c_dev_mean,
    )
end

"""
    epoch_stats(obj; <keyword arguments>)

Deprecated, use `info(obj, :stats; by = :epoch, df = true)`: one row per epoch; the names of the statistics are different, e.g. `e_std`: `sd`, `e_max_dif`: `range`, and `mean_diff` is the mean absolute difference.
"""
function epoch_stats(
    obj::NA.NEURO;
    exclude_bad_segments::Bool = _exclude_bad_segments(),
)::@NamedTuple{
    e_mean::Vector{Float64},
    e_median::Vector{Float64},
    e_std::Vector{Float64},
    e_var::Vector{Float64},
    e_kurt::Vector{Float64},
    e_skew::Vector{Float64},
    e_mean_diff::Vector{Float64},
    e_median_diff::Vector{Float64},
    e_max_dif::Vector{Float64},
    e_dev_mean::Vector{Float64},
}
    _deprecated("epoch_stats", "info(obj, :stats; by = :epoch, df = true)")
    ep_n = nepochs(obj)
    x = _seg_data(obj, 1:nchannels(obj), exclude_bad_segments)
    d = _seg_diff(obj, 1:nchannels(obj), exclude_bad_segments)

    e_mean = zeros(ep_n)
    e_median = zeros(ep_n)
    e_std = zeros(ep_n)
    e_var = zeros(ep_n)
    e_kurt = zeros(ep_n)
    e_skew = zeros(ep_n)
    e_mean_diff = zeros(ep_n)
    e_median_diff = zeros(ep_n)
    e_max_dif = zeros(ep_n)
    e_dev_mean = zeros(ep_n)

    @inbounds for ep_idx = 1:ep_n
        e_mean[ep_idx] = mean(@view(x[:, :, ep_idx]))
        e_median[ep_idx] = median(@view(x[:, :, ep_idx]))
        e_std[ep_idx] = std(@view(x[:, :, ep_idx]))
        e_var[ep_idx] = var(@view(x[:, :, ep_idx]))
        e_kurt[ep_idx] = kurtosis(@view(x[:, :, ep_idx]))
        e_skew[ep_idx] = skewness(@view(x[:, :, ep_idx]))
        e_mean_diff[ep_idx] = mean(@view(d[:, :, ep_idx]))
        e_median_diff[ep_idx] = median(@view(d[:, :, ep_idx]))
        e_max_dif[ep_idx] =
            maximum(@view(x[:, :, ep_idx])) - minimum(@view(x[:, :, ep_idx]))
    end
    # deviation from the grand mean
    e_dev_mean .= e_mean .- mean(x)

    return (;
        e_mean,
        e_median,
        e_std,
        e_var,
        e_kurt,
        e_skew,
        e_mean_diff,
        e_median_diff,
        e_max_dif,
        e_dev_mean,
    )
end

"""
    summary(x1, x2, xs...; <keyword arguments>)

Deprecated, use `summary_stats()` (the same arguments).
"""
function Base.summary(x1::AbstractArray, x2::AbstractArray, xs::AbstractArray...; kwargs...)
    _deprecated("summary", "summary_stats")
    return summary_stats(x1, x2, xs...; kwargs...)
end
